# BSD 3-Clause License; see https://github.com/scikit-hep/fastjet/blob/main/LICENSE
"""Jet substructure tools from fastjet-contrib, for Awkward Arrays of jets.

The classes here mirror their C++ counterparts in ``fastjet::contrib`` and take
the same arguments. Build one, then call it on jet constituents::

    import fastjet
    from fastjet import contrib

    jetdef = fastjet.JetDefinition(fastjet.antikt_algorithm, 0.8)
    jets = fastjet.ClusterSequence(particles, jetdef).constituents(min_pt=200)

    nsub = contrib.NsubjettinessRatio(
        2, 1, contrib.OnePass_KT_Axes(), contrib.NormalizedMeasure(beta=1.0, R0=0.8)
    )
    tau21 = nsub(jets)
    groomed = contrib.SoftDrop(beta=0.0, symmetry_cut=0.1, R0=0.8)(jets)
    n2 = contrib.EnergyCorrelatorN2(beta=1.0)(groomed.constituents)

The input is any Awkward Array whose innermost lists each hold the constituents
of one jet: records with ``px``, ``py``, ``pz`` and ``E``, as fields or through a
behavior such as vector's ``Momentum4D``. Outer dimensions (events, ...) and
missing jets are kept. Jet functions (N-subjettiness, energy correlators) give
one number per jet; SoftDrop gives one groomed-jet record per jet. A single jet
(a flat array of constituents) gives a single result. For dask-awkward arrays
the computation runs on each partition.

Every object is a frozen dataclass, so it is hashable and can be pickled and
sent to dask workers. Each call builds its own C++ object.
"""

from __future__ import annotations

import dataclasses
import math
import numbers
from dataclasses import KW_ONLY, dataclass
from typing import Any, ClassVar

import awkward as ak
import numpy as np

import fastjet._ext

__all__ = [
    "AntiKT_Axes",
    "AxesDefinition",
    "CA_Axes",
    "Comb_GenET_GenKT_Axes",
    "Comb_GenKT_Axes",
    "Comb_WTA_GenKT_Axes",
    "ConicalGeometricMeasure",
    "ConicalMeasure",
    "EnergyCorrelator",
    "EnergyCorrelatorC1",
    "EnergyCorrelatorC2",
    "EnergyCorrelatorCseries",
    "EnergyCorrelatorD2",
    "EnergyCorrelatorDoubleRatio",
    "EnergyCorrelatorGeneralized",
    "EnergyCorrelatorGeneralizedD2",
    "EnergyCorrelatorM2",
    "EnergyCorrelatorMseries",
    "EnergyCorrelatorN2",
    "EnergyCorrelatorN3",
    "EnergyCorrelatorNseries",
    "EnergyCorrelatorRatio",
    "EnergyCorrelatorU1",
    "EnergyCorrelatorU2",
    "EnergyCorrelatorU3",
    "EnergyCorrelatorUseries",
    "GenET_GenKT_Axes",
    "GenKT_Axes",
    "HalfKT_Axes",
    "KT_Axes",
    "MeasureDefinition",
    "ModifiedGeometricMeasure",
    "MultiPass_Axes",
    "NormalizedCutoffMeasure",
    "NormalizedMeasure",
    "Nsubjettiness",
    "NsubjettinessRatio",
    "OnePass_AntiKT_Axes",
    "OnePass_CA_Axes",
    "OnePass_GenET_GenKT_Axes",
    "OnePass_GenKT_Axes",
    "OnePass_HalfKT_Axes",
    "OnePass_KT_Axes",
    "OnePass_WTA_CA_Axes",
    "OnePass_WTA_GenKT_Axes",
    "OnePass_WTA_HalfKT_Axes",
    "OnePass_WTA_KT_Axes",
    "OriginalGeometricMeasure",
    "SoftDrop",
    "UnnormalizedCutoffMeasure",
    "UnnormalizedMeasure",
    "WTA_CA_Axes",
    "WTA_GenKT_Axes",
    "WTA_HalfKT_Axes",
    "WTA_KT_Axes",
    "XConeMeasure",
]

_NEEDS_MOMENTA = (
    "jet constituents need px, py, pz and E, as record fields or through a "
    "behavior such as vector's Momentum4D"
)


# ---------------------------------------------------------------------------
# Columnar plumbing


def _is_dask(obj: Any) -> bool:
    if not type(obj).__module__.startswith("dask_awkward"):
        return False
    import dask_awkward as dak

    return isinstance(obj, dak.Array)


def _is_jet_list(layout: ak.contents.Content) -> bool:
    """True for a list node whose items are constituent records."""
    if not layout.is_list:
        return False
    content = layout.content
    while content.is_option or content.is_indexed:
        content = content.content
    # records holding lists of their own (jets with constituents) are not constituents
    return content.is_record and content.branch_depth == (False, 1)


class _Jets:
    """The jets of one list node, flattened for the C++ entry points."""

    def __init__(self, layout: ak.contents.Content, behavior, attrs) -> None:
        self.array = ak.Array(layout, behavior=behavior, attrs=attrs)
        try:
            momenta = [getattr(self.array, x) for x in ("px", "py", "pz", "E")]
        except AttributeError:
            raise AttributeError(_NEEDS_MOMENTA) from None
        self.counts = ak.num(self.array, axis=1)
        self.is_typetracer = ak.backend(self.array) == "typetracer"
        if self.is_typetracer:
            # nothing to compute, but record which columns the result needs
            for x in momenta:
                ak.typetracer.touch_data(x)
            self.args: tuple[np.ndarray, ...] = ()
            return
        flat = [
            np.ascontiguousarray(
                ak.to_numpy(ak.flatten(x, axis=1), allow_missing=False),
                dtype=np.float64,
            )
            for x in momenta
        ]
        offsets = np.zeros(len(self.counts) + 1, dtype=np.int64)
        np.cumsum(ak.to_numpy(self.counts), out=offsets[1:])
        self.args = (*flat, offsets)

    def per_jet_placeholder(self) -> ak.Array:
        """A float per jet, standing in for C++ results on a typetracer."""
        return ak.values_astype(self.counts, np.float64)


class _Callable:
    """Base for contrib objects that are applied to jets."""

    def _per_jets(self, jets: _Jets) -> ak.contents.Content:
        raise NotImplementedError

    def __call__(self, jets):
        """Apply to every jet in ``jets``; see the module docstring for the layout."""
        if _is_dask(jets):
            import dask_awkward as dak

            if jets.form.branch_depth == (False, 1):
                raise ValueError(
                    "a dask-awkward array of jets needs at least two dimensions "
                    "(jets, constituents)"
                )
            label = type(self).__name__.lower()
            return dak.map_partitions(self, jets, label=label)

        if not isinstance(jets, ak.Array):
            raise TypeError(
                f"expected an awkward or dask-awkward Array, not {type(jets).__name__}"
            )
        # one jet: a flat list of constituents
        if jets.layout.branch_depth == (False, 1):
            one_jet = ak.contents.ListOffsetArray(
                ak.index.Index64(np.array([0, len(jets)], dtype=np.int64)),
                jets.layout,
            )
            return self(ak.Array(one_jet, behavior=jets.behavior, attrs=jets.attrs))[0]

        found = False

        def action(layout, **kwargs):
            nonlocal found
            if _is_jet_list(layout):
                found = True
                return self._per_jets(_Jets(layout, jets.behavior, jets.attrs))
            return None

        out = ak.transform(action, jets, behavior=jets.behavior, attrs=jets.attrs)
        if not found:
            raise TypeError(f"no lists of jet constituents found: {_NEEDS_MOMENTA}")
        return out


class _JetFunction(_Callable):
    """Computes one number per jet, like fastjet::FunctionOfPseudoJet<double>.

    Jets without constituents give NaN.
    """

    def _evaluate(self, *jets: np.ndarray) -> np.ndarray:
        raise NotImplementedError

    def _per_jets(self, jets: _Jets) -> ak.contents.Content:
        if jets.is_typetracer:
            return jets.per_jet_placeholder().layout
        return ak.contents.NumpyArray(self._evaluate(*jets.args))


# ---------------------------------------------------------------------------
# Parameter objects


class _Spec:
    """Common behavior of the frozen dataclasses in this module."""

    _cpp_name: ClassVar[str]

    def __init_subclass__(cls, **kwargs: Any) -> None:
        super().__init_subclass__(**kwargs)
        if cls.__module__ == __name__:
            cls._cpp_name = cls.__name__

    def __post_init__(self) -> None:
        # C++ takes the int fields as (unsigned) int: a float would be truncated, a negative wrap
        for f in dataclasses.fields(self):
            if f.type == "int":
                minimum = -1 if f.name == "angles" else 0
                _check_int(f.name, getattr(self, f.name), minimum)

    def _positional_values(self) -> list[Any]:
        """Constructor arguments in C++ order, dropping trailing defaults."""
        values = [
            getattr(self, f.name) for f in dataclasses.fields(self) if not f.kw_only
        ]
        while values and values[-1] is None:
            values.pop()
        return values

    def __repr__(self) -> str:
        fields = sorted(dataclasses.fields(self), key=lambda f: f.kw_only)
        args = ", ".join(f"{f.name}={getattr(self, f.name)!r}" for f in fields)
        return f"{type(self).__name__}({args})"


def _check_choice(name: str, value: str, choices: tuple[str, ...]) -> None:
    if value not in choices:
        raise ValueError(f"{name} must be one of {choices}, not {value!r}")


def _check_int(name: str, value: int, minimum: int) -> None:
    if (
        isinstance(value, bool)
        or not isinstance(value, numbers.Integral)
        or value < minimum
    ):
        raise ValueError(f"{name} must be an integer >= {minimum}, not {value!r}")


def _check_positive(name: str, value: int) -> None:
    _check_int(name, value, 1)


# ---------------------------------------------------------------------------
# N-subjettiness: axes definitions


class AxesDefinition(_Spec):
    """Base class of the N-subjettiness axes definitions."""


@dataclass(frozen=True, repr=False)
class KT_Axes(AxesDefinition):
    """Exclusive kT axes."""


@dataclass(frozen=True, repr=False)
class CA_Axes(AxesDefinition):
    """Exclusive Cambridge/Aachen axes."""


@dataclass(frozen=True, repr=False)
class AntiKT_Axes(AxesDefinition):
    """The N hardest anti-kT jets of radius ``R0``."""

    R0: float


@dataclass(frozen=True, repr=False)
class HalfKT_Axes(AxesDefinition):
    """Exclusive generalized-kT axes with p = 1/2."""


@dataclass(frozen=True, repr=False)
class WTA_KT_Axes(AxesDefinition):
    """Exclusive kT axes with winner-take-all recombination."""


@dataclass(frozen=True, repr=False)
class WTA_CA_Axes(AxesDefinition):
    """Exclusive Cambridge/Aachen axes with winner-take-all recombination."""


@dataclass(frozen=True, repr=False)
class WTA_HalfKT_Axes(AxesDefinition):
    """Exclusive generalized-kT (p = 1/2) axes with winner-take-all recombination."""


@dataclass(frozen=True, repr=False)
class GenKT_Axes(AxesDefinition):
    """Exclusive generalized-kT axes; ``R0=None`` is JetDefinition::max_allowable_R."""

    p: float
    R0: float | None = None


@dataclass(frozen=True, repr=False)
class WTA_GenKT_Axes(AxesDefinition):
    """Generalized-kT axes with winner-take-all recombination."""

    p: float
    R0: float | None = None


@dataclass(frozen=True, repr=False)
class GenET_GenKT_Axes(AxesDefinition):
    """Generalized-kT axes with the generalized-E_T recombination scheme."""

    delta: float
    p: float
    R0: float | None = None


@dataclass(frozen=True, repr=False)
class OnePass_KT_Axes(AxesDefinition):
    """kT axes, then one pass of minimization."""


@dataclass(frozen=True, repr=False)
class OnePass_CA_Axes(AxesDefinition):
    """Cambridge/Aachen axes, then one pass of minimization."""


@dataclass(frozen=True, repr=False)
class OnePass_AntiKT_Axes(AxesDefinition):
    """Anti-kT axes of radius ``R0``, then one pass of minimization."""

    R0: float


@dataclass(frozen=True, repr=False)
class OnePass_HalfKT_Axes(AxesDefinition):
    """Generalized-kT (p = 1/2) axes, then one pass of minimization."""


@dataclass(frozen=True, repr=False)
class OnePass_WTA_KT_Axes(AxesDefinition):
    """Winner-take-all kT axes, then one pass of minimization."""


@dataclass(frozen=True, repr=False)
class OnePass_WTA_CA_Axes(AxesDefinition):
    """Winner-take-all Cambridge/Aachen axes, then one pass of minimization."""


@dataclass(frozen=True, repr=False)
class OnePass_WTA_HalfKT_Axes(AxesDefinition):
    """Winner-take-all generalized-kT (p = 1/2) axes, then one pass of minimization."""


@dataclass(frozen=True, repr=False)
class OnePass_GenKT_Axes(AxesDefinition):
    """Generalized-kT axes, then one pass of minimization."""

    p: float
    R0: float | None = None


@dataclass(frozen=True, repr=False)
class OnePass_WTA_GenKT_Axes(AxesDefinition):
    """Winner-take-all generalized-kT axes, then one pass of minimization."""

    p: float
    R0: float | None = None


@dataclass(frozen=True, repr=False)
class OnePass_GenET_GenKT_Axes(AxesDefinition):
    """Generalized-E_T generalized-kT axes, then one pass of minimization."""

    delta: float
    p: float
    R0: float | None = None


@dataclass(frozen=True, repr=False)
class MultiPass_Axes(AxesDefinition):
    """kT axes, then ``Npass`` passes of minimization from random seeds.

    The seeds come from C ``rand()``, a process-wide generator, so results are
    not reproducible from call to call and concurrent calls share its state.
    """

    Npass: int

    def __post_init__(self) -> None:
        _check_positive("Npass", self.Npass)
        super().__post_init__()


@dataclass(frozen=True, repr=False)
class Comb_GenKT_Axes(AxesDefinition):
    """Best combination of N out of N + ``nExtra`` generalized-kT axes."""

    nExtra: int
    p: float
    R0: float | None = None


@dataclass(frozen=True, repr=False)
class Comb_WTA_GenKT_Axes(AxesDefinition):
    """Best combination of N out of N + ``nExtra`` winner-take-all axes."""

    nExtra: int
    p: float
    R0: float | None = None


@dataclass(frozen=True, repr=False)
class Comb_GenET_GenKT_Axes(AxesDefinition):
    """Best combination of N out of N + ``nExtra`` generalized-E_T axes."""

    nExtra: int
    delta: float
    p: float
    R0: float | None = None


# ---------------------------------------------------------------------------
# N-subjettiness: measure definitions

_DEFAULT_MEASURE_TYPES = ("pt_R", "E_theta", "lorentz_dot", "perp_lorentz_dot")


class MeasureDefinition(_Spec):
    """Base class of the N-subjettiness measure definitions."""

    def _measure_type(self) -> str:
        return "pt_R"


class _DefaultMeasure(MeasureDefinition):
    def _measure_type(self) -> str:
        return self.measure_type  # type: ignore[attr-defined,no-any-return]

    def __post_init__(self) -> None:
        _check_choice("measure_type", self.measure_type, _DEFAULT_MEASURE_TYPES)  # type: ignore[attr-defined]


@dataclass(frozen=True, repr=False)
class NormalizedMeasure(_DefaultMeasure):
    """Default measure with angular exponent ``beta``, normalized by jet radius ``R0``."""

    beta: float
    R0: float
    _: KW_ONLY
    measure_type: str = "pt_R"


@dataclass(frozen=True, repr=False)
class UnnormalizedMeasure(_DefaultMeasure):
    """Default measure with angular exponent ``beta``, without normalization."""

    beta: float
    _: KW_ONLY
    measure_type: str = "pt_R"


@dataclass(frozen=True, repr=False)
class NormalizedCutoffMeasure(_DefaultMeasure):
    """Normalized measure with a beam region beyond ``Rcutoff``."""

    beta: float
    R0: float
    Rcutoff: float
    _: KW_ONLY
    measure_type: str = "pt_R"


@dataclass(frozen=True, repr=False)
class UnnormalizedCutoffMeasure(_DefaultMeasure):
    """Unnormalized measure with a beam region beyond ``Rcutoff``."""

    beta: float
    Rcutoff: float
    _: KW_ONLY
    measure_type: str = "pt_R"


@dataclass(frozen=True, repr=False)
class ConicalMeasure(MeasureDefinition):
    """Conical measure with angular exponent ``beta`` and radius ``Rcutoff``."""

    beta: float
    Rcutoff: float


@dataclass(frozen=True, repr=False)
class OriginalGeometricMeasure(MeasureDefinition):
    """Original geometric measure with radius ``Rcutoff``."""

    Rcutoff: float


@dataclass(frozen=True, repr=False)
class ModifiedGeometricMeasure(MeasureDefinition):
    """Modified geometric measure with radius ``Rcutoff``."""

    Rcutoff: float


@dataclass(frozen=True, repr=False)
class ConicalGeometricMeasure(MeasureDefinition):
    """Conical geometric measure (jet exponent ``jet_beta``, beam exponent ``beam_gamma``)."""

    jet_beta: float
    beam_gamma: float
    Rcutoff: float


@dataclass(frozen=True, repr=False)
class XConeMeasure(MeasureDefinition):
    """XCone measure with angular exponent ``jet_beta`` and radius ``R``."""

    jet_beta: float
    R: float


# ---------------------------------------------------------------------------
# N-subjettiness


def _nsubjettiness_args(axes: AxesDefinition, measure: MeasureDefinition) -> tuple:
    if not isinstance(axes, AxesDefinition):
        raise TypeError(f"axes must be an AxesDefinition, not {type(axes).__name__}")
    if not isinstance(measure, MeasureDefinition):
        raise TypeError(
            f"measure must be a MeasureDefinition, not {type(measure).__name__}"
        )
    return (
        axes._cpp_name,
        axes._positional_values(),
        measure._cpp_name,
        measure._positional_values(),
        measure._measure_type(),
    )


@dataclass(frozen=True, repr=False)
class Nsubjettiness(_JetFunction, _Spec):
    """N-subjettiness tau_N of each jet (``fastjet::contrib::Nsubjettiness``).

    Args:
        N: number of subjet axes.
        axes: how the axes are found, e.g. ``OnePass_KT_Axes()``.
        measure: how tau is measured, e.g. ``NormalizedMeasure(beta=1.0, R0=0.8)``.
    """

    N: int
    axes: AxesDefinition
    measure: MeasureDefinition

    def __post_init__(self) -> None:
        _check_positive("N", self.N)
        super().__post_init__()
        _nsubjettiness_args(self.axes, self.measure)

    def _evaluate(self, *jets: np.ndarray) -> np.ndarray:
        return fastjet._ext.contrib_nsubjettiness(  # type: ignore[no-any-return]
            *jets, self.N, 0, *_nsubjettiness_args(self.axes, self.measure)
        )


@dataclass(frozen=True, repr=False)
class NsubjettinessRatio(_JetFunction, _Spec):
    """The ratio tau_N / tau_M of each jet (``fastjet::contrib::NsubjettinessRatio``).

    Args:
        N: number of axes in the numerator.
        M: number of axes in the denominator.
        axes: how the axes are found, e.g. ``OnePass_KT_Axes()``.
        measure: how tau is measured, e.g. ``NormalizedMeasure(beta=1.0, R0=0.8)``.
    """

    N: int
    M: int
    axes: AxesDefinition
    measure: MeasureDefinition

    def __post_init__(self) -> None:
        _check_positive("N", self.N)
        _check_positive("M", self.M)
        super().__post_init__()
        _nsubjettiness_args(self.axes, self.measure)

    def _evaluate(self, *jets: np.ndarray) -> np.ndarray:
        return fastjet._ext.contrib_nsubjettiness(  # type: ignore[no-any-return]
            *jets, self.N, self.M, *_nsubjettiness_args(self.axes, self.measure)
        )


# ---------------------------------------------------------------------------
# Energy correlation functions


@dataclass(frozen=True, repr=False)
class _EnergyCorrelatorBase(_JetFunction, _Spec):
    """Common keyword arguments of the energy correlators.

    ``measure`` is one of ``"pt_R"`` (default), ``"E_theta"`` or ``"E_inv"``;
    ``strategy`` is ``"storage_array"`` (default) or ``"slow"``.
    """

    _: KW_ONLY
    measure: str = "pt_R"
    strategy: str = "storage_array"

    def __post_init__(self) -> None:
        super().__post_init__()
        _check_choice("measure", self.measure, ("pt_R", "E_theta", "E_inv"))
        _check_choice("strategy", self.strategy, ("storage_array", "slow"))

    def _evaluate(self, *jets: np.ndarray) -> np.ndarray:
        return fastjet._ext.contrib_energy_correlator(  # type: ignore[no-any-return]
            *jets,
            self._cpp_name,
            self._positional_values(),
            self.measure,
            self.strategy,
        )


@dataclass(frozen=True, repr=False)
class EnergyCorrelator(_EnergyCorrelatorBase):
    """The N-point energy correlation function ECF(N, beta)."""

    N: int
    beta: float


@dataclass(frozen=True, repr=False)
class EnergyCorrelatorRatio(_EnergyCorrelatorBase):
    """ECF(N+1, beta) / ECF(N, beta)."""

    N: int
    beta: float


@dataclass(frozen=True, repr=False)
class EnergyCorrelatorDoubleRatio(_EnergyCorrelatorBase):
    """ECF(N-1, beta) ECF(N+1, beta) / ECF(N, beta)^2, i.e. C_N."""

    N: int
    beta: float


@dataclass(frozen=True, repr=False)
class EnergyCorrelatorC1(_EnergyCorrelatorBase):
    """C_1 = ECF(2, beta) / ECF(1, beta)^2."""

    beta: float


@dataclass(frozen=True, repr=False)
class EnergyCorrelatorC2(_EnergyCorrelatorBase):
    """C_2 = ECF(3, beta) ECF(1, beta) / ECF(2, beta)^2."""

    beta: float


@dataclass(frozen=True, repr=False)
class EnergyCorrelatorD2(_EnergyCorrelatorBase):
    """D_2 = ECF(3, beta) ECF(1, beta)^3 / ECF(2, beta)^3."""

    beta: float


@dataclass(frozen=True, repr=False)
class EnergyCorrelatorGeneralized(_EnergyCorrelatorBase):
    """The generalized correlator ECFG with ``angles`` pairwise angles.

    ``angles=-1`` takes all N(N-1)/2 angles, i.e. the normalized ECF(N, beta).
    """

    angles: int
    N: int
    beta: float


@dataclass(frozen=True, repr=False)
class EnergyCorrelatorGeneralizedD2(_EnergyCorrelatorBase):
    """D_2^(alpha, beta) = ECFG(3, alpha) / ECFG(2, beta)^(3 alpha / beta)."""

    alpha: float
    beta: float


@dataclass(frozen=True, repr=False)
class EnergyCorrelatorNseries(_EnergyCorrelatorBase):
    """N_n = ECFG(2, n+1, beta) / ECFG(1, n, beta)^2."""

    n: int
    beta: float


@dataclass(frozen=True, repr=False)
class EnergyCorrelatorN2(_EnergyCorrelatorBase):
    """N_2 = ECFG(2, 3, beta) / ECFG(1, 2, beta)^2."""

    beta: float


@dataclass(frozen=True, repr=False)
class EnergyCorrelatorN3(_EnergyCorrelatorBase):
    """N_3 = ECFG(2, 4, beta) / ECFG(1, 3, beta)^2."""

    beta: float


@dataclass(frozen=True, repr=False)
class EnergyCorrelatorMseries(_EnergyCorrelatorBase):
    """M_n = ECFG(1, n+1, beta) / ECFG(1, n, beta)."""

    n: int
    beta: float


@dataclass(frozen=True, repr=False)
class EnergyCorrelatorM2(_EnergyCorrelatorBase):
    """M_2 = ECFG(1, 3, beta) / ECFG(1, 2, beta)."""

    beta: float


@dataclass(frozen=True, repr=False)
class EnergyCorrelatorCseries(_EnergyCorrelatorBase):
    """C_N from the normalized correlators."""

    N: int
    beta: float


@dataclass(frozen=True, repr=False)
class EnergyCorrelatorUseries(_EnergyCorrelatorBase):
    """U_n = ECFG(1, n+1, beta)."""

    n: int
    beta: float


@dataclass(frozen=True, repr=False)
class EnergyCorrelatorU1(_EnergyCorrelatorBase):
    """U_1 = ECFG(1, 2, beta)."""

    beta: float


@dataclass(frozen=True, repr=False)
class EnergyCorrelatorU2(_EnergyCorrelatorBase):
    """U_2 = ECFG(1, 3, beta)."""

    beta: float


@dataclass(frozen=True, repr=False)
class EnergyCorrelatorU3(_EnergyCorrelatorBase):
    """U_3 = ECFG(1, 4, beta)."""

    beta: float


# ---------------------------------------------------------------------------
# Groomers


@dataclass(frozen=True, repr=False)
class SoftDrop(_Callable, _Spec):
    """SoftDrop grooming (``fastjet::contrib::SoftDrop``).

    Each jet is reclustered with Cambridge/Aachen and declustered until two
    branches satisfy min(pt1, pt2) / (pt1 + pt2) > symmetry_cut (Delta R / R0)^beta.

    Args:
        beta: angular exponent.
        symmetry_cut: z_cut.
        R0: jet radius used to normalize Delta R (the C++ default is 1).
        symmetry_measure: ``"scalar_z"`` (default), ``"vector_z"``, ``"y"``,
            ``"theta_E"`` or ``"cos_theta_E"`` (the last two for e+e-).
        mu_cut: optional mass-drop condition (infinite: none).
        recursion_choice: branch to follow: ``"larger_pt"`` (default),
            ``"larger_mt"``, ``"larger_m"`` or ``"larger_E"``.

    Returns one record per jet with the groomed four-momentum (``px``, ``py``,
    ``pz``, ``E``, named ``Momentum4D``), ``delta_R`` (R_g) and ``symmetry``
    (z_g) of the branching that passed, its ``mu``, and the surviving
    ``constituents`` as records of the input, with all their fields. Like in
    C++, ``delta_R``, ``symmetry`` and ``mu`` are -1 when the groomed jet has a
    single constituent; empty jets give NaN.
    """

    beta: float
    symmetry_cut: float
    R0: float = 1.0
    _: KW_ONLY
    symmetry_measure: str = "scalar_z"
    mu_cut: float = math.inf
    recursion_choice: str = "larger_pt"

    def __post_init__(self) -> None:
        _check_choice(
            "symmetry_measure",
            self.symmetry_measure,
            ("scalar_z", "vector_z", "y", "theta_E", "cos_theta_E"),
        )
        _check_choice(
            "recursion_choice",
            self.recursion_choice,
            ("larger_pt", "larger_mt", "larger_m", "larger_E"),
        )

    def _per_jets(self, jets: _Jets) -> ak.contents.Content:
        if jets.is_typetracer:
            per_jet = jets.per_jet_placeholder()
            px = py = pz = E = delta_R = symmetry = mu = per_jet
            counts = jets.counts
            kept = ak.flatten(ak.local_index(jets.array, axis=1), axis=1)
        else:
            px, py, pz, E, delta_R, symmetry, mu, counts, kept = (
                fastjet._ext.contrib_softdrop(
                    *jets.args,
                    self.beta,
                    self.symmetry_cut,
                    self.symmetry_measure,
                    self.R0,
                    self.mu_cut,
                    self.recursion_choice,
                )
            )
        constituents = jets.array[ak.unflatten(kept, counts)]
        return ak.zip(  # type: ignore[no-any-return]
            {
                "px": px,
                "py": py,
                "pz": pz,
                "E": E,
                "delta_R": delta_R,
                "symmetry": symmetry,
                "mu": mu,
                "constituents": constituents,
            },
            depth_limit=1,
            with_name="Momentum4D",
            highlevel=False,
        )
