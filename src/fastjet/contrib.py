# BSD 3-Clause License; see https://github.com/scikit-hep/fastjet/blob/main/LICENSE
"""Jet substructure tools from fastjet-contrib, for Awkward Arrays of jets.

The classes here mirror their C++ counterparts in ``fastjet::contrib``: same
names, and the numerical arguments in the same order. Options that are enums in
C++ are keyword-only strings named after the enum value, such as
``measure="E_theta"`` or ``symmetry_measure="y"``. Build one, then call it on
jet constituents::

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
one number per jet; SoftDrop gives one groomed-jet record per jet. Jets without
constituents give NaN (for SoftDrop, in every number field). A single jet
(a flat array of constituents) gives a single result. For dask-awkward arrays
the computation runs on each partition.

Every list of momentum records is taken as one jet's constituents, so passing a
collection of jets, such as coffea's ``events.Jet`` or the jets of a
``ClusterSequence``, computes over the jets as if they were constituents and
gives one value per event. Pass the jets' constituents instead, such as
``events.Jet.constituents.pf``. The same applies to any other momentum
collection in an input record, such as an ``electrons`` field next to ``jets``.

Every object is a frozen dataclass, so it is hashable and can be pickled and
sent to dask workers. Each call builds its own C++ object.
"""

from __future__ import annotations

import dataclasses
import math
import numbers
from dataclasses import KW_ONLY, dataclass
from typing import Any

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


def _strip(node):
    while node.is_option or node.is_indexed:
        node = node.content
    return node


def _holds_records_list(node) -> bool:
    node = _strip(node)
    if node.is_record:
        return any(_holds_records_list(x) for x in node.contents)
    if node.is_list:
        return _strip(node.content).is_record or _holds_records_list(node.content)
    return False


def _is_constituent(node) -> bool:
    """True for records that are constituents (a layout or a form)."""
    node = _strip(node)
    # records holding lists of records (jets with constituents) are not constituents;
    # lists of numbers (e.g. GenPart.childrenIdxG) are just fields
    return node.is_record and not _holds_records_list(node)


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
            ak.to_numpy(ak.flatten(x, axis=1), allow_missing=False) for x in momenta
        ]
        offsets = np.zeros(len(self.counts) + 1, dtype=np.int64)
        np.cumsum(ak.to_numpy(self.counts), out=offsets[1:])
        self.args = (*flat, offsets)

    def per_jet_placeholder(self) -> ak.Array:
        """A float per jet, standing in for C++ results on a typetracer."""
        return ak.values_astype(self.counts, np.float64)


class _Callable:
    """Base for contrib objects that are applied to jets."""

    def _evaluate(self, *jets: np.ndarray) -> np.ndarray:
        raise NotImplementedError

    def _per_jets(self, jets: _Jets) -> ak.contents.Content:
        """One number per jet; NaN for jets without constituents."""
        if jets.is_typetracer:
            return jets.per_jet_placeholder().layout
        return ak.contents.NumpyArray(self._evaluate(*jets.args))

    def __call__(self, jets):
        """Apply to every jet in ``jets``; see the module docstring for the layout."""
        if _is_dask(jets):
            import dask_awkward as dak

            if _is_constituent(jets.form):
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
        if _is_constituent(jets.layout):
            return self(jets[np.newaxis])[0]

        found = False

        def action(layout, **kwargs):
            nonlocal found
            if layout.is_list and _is_constituent(layout.content):
                found = True
                return self._per_jets(_Jets(layout, jets.behavior, jets.attrs))
            return None

        out = ak.transform(action, jets, behavior=jets.behavior, attrs=jets.attrs)
        if not found:
            raise TypeError(f"no lists of jet constituents found: {_NEEDS_MOMENTA}")
        return out


# ---------------------------------------------------------------------------
# Parameter objects


class _Spec:
    """Common behavior of the frozen dataclasses in this module."""

    def __post_init__(self) -> None:
        # C++ takes the int fields as (unsigned) int: a float would be truncated, a negative wrap
        for f in dataclasses.fields(self):
            if f.type == "int":
                _check_int(f.name, getattr(self, f.name), f.metadata.get("min", 0))
            if f.type == "bool":
                _check_bool(f.name, getattr(self, f.name))
            if "choices" in f.metadata:
                _check_choice(f.name, getattr(self, f.name), f.metadata["choices"])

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


def _check_bool(name: str, value: bool) -> None:
    if not isinstance(value, (bool, np.bool_)):
        raise TypeError(f"{name} must be True or False, not {value!r}")


def _check_int(name: str, value: int, minimum: int) -> None:
    if (
        isinstance(value, bool)
        or not isinstance(value, numbers.Integral)
        or not minimum <= value < 2**31
    ):
        raise ValueError(
            f"{name} must be an integer in [{minimum}, 2**31), not {value!r}"
        )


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

    Npass: int = dataclasses.field(metadata={"min": 1})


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


@dataclass(frozen=True, repr=False)
class _DefaultMeasure(MeasureDefinition):
    _: KW_ONLY
    measure_type: str = dataclasses.field(
        default="pt_R", metadata={"choices": _DEFAULT_MEASURE_TYPES}
    )


@dataclass(frozen=True, repr=False)
class NormalizedMeasure(_DefaultMeasure):
    """Default measure with angular exponent ``beta``, normalized by jet radius ``R0``."""

    beta: float
    R0: float


@dataclass(frozen=True, repr=False)
class UnnormalizedMeasure(_DefaultMeasure):
    """Default measure with angular exponent ``beta``, without normalization."""

    beta: float


@dataclass(frozen=True, repr=False)
class NormalizedCutoffMeasure(_DefaultMeasure):
    """Normalized measure with a beam region beyond ``Rcutoff``."""

    beta: float
    R0: float
    Rcutoff: float


@dataclass(frozen=True, repr=False)
class UnnormalizedCutoffMeasure(_DefaultMeasure):
    """Unnormalized measure with a beam region beyond ``Rcutoff``."""

    beta: float
    Rcutoff: float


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


class _NsubjettinessBase(_Callable, _Spec):
    N: int
    axes: AxesDefinition
    measure: MeasureDefinition

    def __post_init__(self) -> None:
        super().__post_init__()
        if not isinstance(self.axes, AxesDefinition):
            raise TypeError(
                f"axes must be an AxesDefinition, not {type(self.axes).__name__}"
            )
        if not isinstance(self.measure, MeasureDefinition):
            raise TypeError(
                f"measure must be a MeasureDefinition, not {type(self.measure).__name__}"
            )

    def _evaluate(self, *jets: np.ndarray) -> np.ndarray:
        # C++ computes the ratio tau_N / tau_M when M > 0
        return fastjet._ext.contrib_nsubjettiness(  # type: ignore[no-any-return]
            *jets,
            self.N,
            getattr(self, "M", 0),
            type(self.axes).__name__,
            self.axes._positional_values(),
            type(self.measure).__name__,
            self.measure._positional_values(),
            getattr(self.measure, "measure_type", "pt_R"),
        )


@dataclass(frozen=True, repr=False)
class Nsubjettiness(_NsubjettinessBase):
    """N-subjettiness tau_N of each jet (``fastjet::contrib::Nsubjettiness``).

    Args:
        N: number of subjet axes.
        axes: how the axes are found, e.g. ``OnePass_KT_Axes()``.
        measure: how tau is measured, e.g. ``NormalizedMeasure(beta=1.0, R0=0.8)``.
    """

    N: int = dataclasses.field(metadata={"min": 1})
    axes: AxesDefinition
    measure: MeasureDefinition


@dataclass(frozen=True, repr=False)
class NsubjettinessRatio(_NsubjettinessBase):
    """The ratio tau_N / tau_M of each jet (``fastjet::contrib::NsubjettinessRatio``).

    Args:
        N: number of axes in the numerator.
        M: number of axes in the denominator.
        axes: how the axes are found, e.g. ``OnePass_KT_Axes()``.
        measure: how tau is measured, e.g. ``NormalizedMeasure(beta=1.0, R0=0.8)``.
    """

    N: int = dataclasses.field(metadata={"min": 1})
    M: int = dataclasses.field(metadata={"min": 1})
    axes: AxesDefinition
    measure: MeasureDefinition


# ---------------------------------------------------------------------------
# Energy correlation functions


@dataclass(frozen=True, repr=False)
class _EnergyCorrelatorBase(_Callable, _Spec):
    """Common keyword arguments of the energy correlators.

    ``measure`` is one of ``"pt_R"`` (default), ``"E_theta"`` or ``"E_inv"``;
    ``strategy`` is ``"storage_array"`` (default) or ``"slow"``.
    """

    _: KW_ONLY
    measure: str = dataclasses.field(
        default="pt_R", metadata={"choices": ("pt_R", "E_theta", "E_inv")}
    )
    strategy: str = dataclasses.field(
        default="storage_array", metadata={"choices": ("storage_array", "slow")}
    )

    def _evaluate(self, *jets: np.ndarray) -> np.ndarray:
        return fastjet._ext.contrib_energy_correlator(  # type: ignore[no-any-return]
            *jets,
            type(self).__name__,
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

    angles: int = dataclasses.field(metadata={"min": -1})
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
        mode: ``"grooming"`` (default): a jet with no branching that passes
            keeps its last single constituent; ``"tagging"``: such a jet fails.
        verbose_structure: also record the branches grooming dropped (C++
            ``set_verbose_structure``).

    C++'s subtractor and reclustering options are not available: each jet is
    clustered here with Cambridge/Aachen (e+e- generalized kt for the
    energy-based symmetry measures) before SoftDrop runs.

    Returns one record per jet with the groomed four-momentum (``px``, ``py``,
    ``pz``, ``E``, named ``Momentum4D``), ``delta_R`` (R_g) and ``symmetry``
    (z_g) of the branching that passed, its ``mu``, and the surviving
    ``constituents`` as records of the input, with all their fields. Like in
    C++, ``delta_R``, ``symmetry`` and ``mu`` are -1 when the groomed jet has a
    single constituent. An empty jet, or a jet that fails in tagging mode,
    gives NaN in every number field (so a NaN mass) and no constituents.
    With ``verbose_structure=True`` the record also holds ``dropped_delta_R``,
    ``dropped_symmetry`` and ``dropped_mu``: one list per jet with a value for
    each dropped branch, in declustering order (empty for an empty or failed
    jet and, as in C++, for a jet groomed to a single constituent).
    """

    beta: float
    symmetry_cut: float
    R0: float = 1.0
    _: KW_ONLY
    symmetry_measure: str = dataclasses.field(
        default="scalar_z",
        metadata={"choices": ("scalar_z", "vector_z", "y", "theta_E", "cos_theta_E")},
    )
    mu_cut: float = math.inf
    recursion_choice: str = dataclasses.field(
        default="larger_pt",
        metadata={"choices": ("larger_pt", "larger_mt", "larger_m", "larger_E")},
    )
    mode: str = dataclasses.field(
        default="grooming", metadata={"choices": ("grooming", "tagging")}
    )
    verbose_structure: bool = False

    def _per_jets(self, jets: _Jets) -> ak.contents.Content:
        names = ("px", "py", "pz", "E", "delta_R", "symmetry", "mu")
        dropped_names = ("dropped_delta_R", "dropped_symmetry", "dropped_mu")
        if jets.is_typetracer:
            fields = dict.fromkeys(names, jets.per_jet_placeholder())
            counts = jets.counts
            index = ak.local_index(jets.array, axis=1)
            kept = ak.flatten(index, axis=1)
            if self.verbose_structure:
                fields |= dict.fromkeys(
                    dropped_names, ak.values_astype(index, np.float64)
                )
        else:
            *values, counts, kept, n_dropped, dR, z, mu = fastjet._ext.contrib_softdrop(
                *jets.args,
                self.beta,
                self.symmetry_cut,
                self.symmetry_measure,
                self.R0,
                self.mu_cut,
                self.recursion_choice,
                self.mode == "tagging",
                self.verbose_structure,
            )
            fields = dict(zip(names, values))
            if self.verbose_structure:
                fields |= {
                    name: ak.unflatten(flat, n_dropped)
                    for name, flat in zip(dropped_names, (dR, z, mu))
                }
        fields["constituents"] = jets.array[ak.unflatten(kept, counts)]
        return ak.zip(  # type: ignore[no-any-return]
            fields,
            depth_limit=1,
            with_name="Momentum4D",
            highlevel=False,
        )
