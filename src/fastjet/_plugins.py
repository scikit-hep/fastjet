# BSD 3-Clause License; see https://github.com/scikit-hep/fastjet/blob/main/LICENSE
"""The jet algorithms that FastJet provides as plugins.

Each class mirrors the C++ plugin of the same name: the arguments that C++ lets you
give by position are in the same order, and the others are keyword-only. Options that
are enums in C++ are strings named after the enum value. Pass an instance to
``fastjet.JetDefinition``::

    jetdef = fastjet.JetDefinition(fastjet.JadePlugin())

The instances are frozen dataclasses: they only hold the arguments, so they can be
hashed and pickled. Each ``JetDefinition`` builds and owns its C++ plugin.
"""

from __future__ import annotations

import dataclasses
import math
from dataclasses import KW_ONLY, dataclass
from typing import Any

import fastjet._ext
import fastjet._swig
from fastjet._spec import Spec

__all__ = [
    "ATLASConePlugin",
    "CDFJetCluPlugin",
    "CDFMidPointPlugin",
    "CMSIterativeConePlugin",
    "D0RunIConePlugin",
    "D0RunIIConePlugin",
    "D0RunIpre96ConePlugin",
    "EECambridgePlugin",
    "GridJetPlugin",
    "JadePlugin",
    "NestedDefsPlugin",
    "SISConePlugin",
    "SISConeSphericalPlugin",
    "TrackJetPlugin",
]

_SM_SCALES = ("SM_pt", "SM_Et", "SM_mt", "SM_pttilde")
_SCHEMES = tuple(
    value
    for name, value in vars(fastjet._swig).items()
    if name.endswith("_scheme") and name != "external_scheme"
)


def _between(low: float, high: float, default: Any = dataclasses.MISSING) -> Any:
    return dataclasses.field(default=default, metadata={"between": (low, high)})


def _choice(default: Any, choices: tuple[Any, ...]) -> Any:
    return dataclasses.field(default=default, metadata={"choices": choices})


def _at_least(minimum: float, default: float) -> Any:
    return dataclasses.field(default=default, metadata={"min": minimum})


def _copy_jetdef(name: str, value: Any) -> fastjet._swig.JetDefinition:
    """A copy, as C++ plugins make, so that changing ``value`` later has no effect."""
    if not isinstance(value, fastjet._swig.JetDefinition):
        raise TypeError(f"{name} must be a JetDefinition, not {value!r}")
    copy = type(value).__new__(type(value))
    fastjet._swig.JetDefinition.__init__(copy)
    fastjet._ext.plugins.copy_definition(copy, value)
    vars(copy).update({k: v for k, v in vars(value).items() if k != "this"})
    return copy


class Plugin(Spec):
    """Base class of the plugin jet algorithms."""

    def _cpp_values(self) -> list[Any]:
        """The arguments of the function of the same name in ``_ext.plugins``."""
        return [getattr(self, f.name) for f in dataclasses.fields(self)]

    def _set_on(self, jetdef: fastjet._swig.JetDefinition) -> None:
        """Make ``jetdef`` use, and own, a new C++ plugin with these arguments."""
        getattr(fastjet._ext.plugins, type(self).__name__)(jetdef, *self._cpp_values())


# ---------------------------------------------------------------------------
# e+e- algorithms


@dataclass(frozen=True, repr=False)
class JadePlugin(Plugin):
    """The e+e- JADE algorithm, with distance 2 E_i E_j (1 - cos theta_ij).

    Get its jets with ``ClusterSequence.exclusive_jets_ycut`` or the other
    exclusive-jet methods. Particles are combined in the E scheme; the P and E0
    variants of JADE also change the distance, so setting another recombination
    scheme does not reproduce them.

    Args:
        strategy: ``"strategy_NNFJN2Plain"`` (default) or the slower
            ``"strategy_NNH"``. Both give the same jets.
    """

    strategy: str = _choice(
        "strategy_NNFJN2Plain", ("strategy_NNH", "strategy_NNFJN2Plain")
    )


@dataclass(frozen=True, repr=False)
class EECambridgePlugin(Plugin):
    """The e+e- Cambridge algorithm. Get its jets with ``inclusive_jets``.

    Args:
        ycut: the resolution at which clustering stops, relative to the squared total
            energy of the event.
    """

    ycut: float


@dataclass(frozen=True, repr=False)
class SISConeSphericalPlugin(Plugin):
    """SISCone in spherical coordinates, for e+e- collisions.

    C++'s ``caching`` option is not available, see :class:`SISConePlugin`.

    Args:
        cone_radius: the opening angle of the cones, below pi/2.
        overlap_threshold: two cones are merged if they share more than this fraction
            of the energy of the softer one, else split. FastJet recommends 0.75.
        n_pass_max: maximum number of searches for stable cones among the particles
            that are not in one yet (0: no limit).
        protojet_Emin: ignore protojets below this energy when splitting and merging.
        split_merge_scale: ``"SM_Etilde"`` (default) or ``"SM_E"``.
        split_merge_stopping_scale: stop splitting and merging once all protojets are
            below this scale.
    """

    cone_radius: float = _between(0, math.pi / 2)
    overlap_threshold: float = _between(0, 1)
    n_pass_max: int = 0
    protojet_Emin: float = 0.0
    _: KW_ONLY
    split_merge_scale: str = _choice("SM_Etilde", ("SM_E", "SM_Etilde"))
    split_merge_stopping_scale: float = 0.0


# ---------------------------------------------------------------------------
# Cone algorithms for hadron collisions


@dataclass(frozen=True, repr=False)
class SISConePlugin(Plugin):
    """The seedless infrared-safe cone algorithm.

    C++'s ``caching`` option, which speeds up clustering the same event again, is not
    available: its cache is shared by the whole process and, as of FastJet 3.6.0, can
    crash it.

    Args:
        cone_radius: the radius of the cones, below pi/2.
        overlap_threshold: two cones are merged if they share more than this fraction
            of the pt of the softer one, else split. FastJet recommends 0.75.
        n_pass_max: maximum number of searches for stable cones among the particles
            that are not in one yet (0: no limit).
        protojet_ptmin: ignore protojets below this pt when splitting and merging.
        split_merge_scale: ``"SM_pttilde"`` (default), ``"SM_pt"``, ``"SM_mt"`` or
            ``"SM_Et"``. Only the default is always infrared safe.
        split_merge_stopping_scale: stop splitting and merging once all protojets are
            below this scale.
    """

    cone_radius: float = _between(0, math.pi / 2)
    overlap_threshold: float = _between(0, 1)
    n_pass_max: int = 0
    protojet_ptmin: float = 0.0
    _: KW_ONLY
    split_merge_scale: str = _choice("SM_pttilde", _SM_SCALES)
    split_merge_stopping_scale: float = 0.0


@dataclass(frozen=True, repr=False)
class CDFMidPointPlugin(Plugin):
    """The CDF midpoint cone algorithm. It is not infrared safe.

    The arguments are in the order of C++'s compact constructor. ``max_pair_size``,
    ``max_iterations`` and ``split_merge_scale``, which only C++'s full constructor
    takes, are keyword-only.

    Args:
        cone_radius: the radius of the cones.
        overlap_threshold: two cones are merged if they share more than this fraction
            of the pt of the softer one, else split. FastJet recommends 0.75.
        seed_threshold: minimum pt of the particles used as seeds.
        cone_area_fraction: search for stable cones with this fraction of the area of
            the final ones.
        max_pair_size: add midpoints between up to this many stable cones (0: no limit,
            which can take very long).
        max_iterations: maximum number of iterations to find a stable cone.
        split_merge_scale: ``"SM_pt"`` (default), ``"SM_Et"``, ``"SM_mt"`` or
            ``"SM_pttilde"``.
    """

    cone_radius: float = _between(0, math.inf)
    overlap_threshold: float = _between(0, 1)
    seed_threshold: float = 1.0
    cone_area_fraction: float = 1.0
    _: KW_ONLY
    max_pair_size: int = 2
    max_iterations: int = 100
    split_merge_scale: str = _choice("SM_pt", _SM_SCALES)


@dataclass(frozen=True, repr=False)
class CDFJetCluPlugin(Plugin):
    """The CDF JetClu cone algorithm. It is not infrared safe.

    The arguments are in the order of C++'s compact constructor. ``adjacency_cut`` and
    ``max_iterations``, which only C++'s full constructor takes, are keyword-only.

    Args:
        cone_radius: the radius of the cones.
        overlap_threshold: two cones are merged if they share more than this fraction
            of the transverse energy of the softer one, else split.
        seed_threshold: minimum transverse energy of the seeds.
        iratch: 1 to keep the original towers in a cone while it moves
            ("ratcheting"), 0 not to, which needs a ``cone_radius`` of at least 0.4.
        adjacency_cut: maximum distance, in towers, between the seeds of a precluster.
        max_iterations: maximum number of iterations to find a stable cone.
    """

    cone_radius: float = _between(0, math.inf)
    overlap_threshold: float
    seed_threshold: float = _at_least(0, default=1.0)
    iratch: int = 1
    _: KW_ONLY
    adjacency_cut: int = 2
    max_iterations: int = _at_least(1, default=100)

    def __post_init__(self) -> None:
        super().__post_init__()
        # JetClu crashes on a cone without particles, which a cone not much wider than half
        # the largest CDF tower can be when its seeds are centroids of distant particles
        if self.iratch == 0 and self.cone_radius < 0.4:
            raise ValueError(
                f"cone_radius must be at least 0.4 if iratch is 0, not {self.cone_radius!r}"
            )


@dataclass(frozen=True, repr=False)
class D0RunIConePlugin(Plugin):
    """The D0 Run I cone algorithm. It is not infrared safe.

    Args:
        CONErad: the radius of the cones.
        JETmne: drop cones whose transverse energy falls below half of this during
            the iteration. It must be above 0; D0 used 8 GeV.
        SPLifr: the shared fraction of transverse energy above which jets are merged.
    """

    CONErad: float = _between(0, math.inf)
    JETmne: float = _between(0, math.inf)
    SPLifr: float = 0.5


@dataclass(frozen=True, repr=False)
class D0RunIpre96ConePlugin(Plugin):
    """The D0 Run I cone algorithm as used before 1996, with another recombination.

    It is not infrared safe. The arguments are those of :class:`D0RunIConePlugin`.
    """

    CONErad: float = _between(0, math.inf)
    JETmne: float = _between(0, math.inf)
    SPLifr: float = 0.5


@dataclass(frozen=True, repr=False)
class D0RunIIConePlugin(Plugin):
    """The D0 Run II midpoint cone algorithm. It is not infrared safe.

    Args:
        cone_radius: the radius of the cones.
        min_jet_Et: drop cones whose pt falls below half of this during the
            iteration. D0 used 8 GeV, and later 6 GeV.
        split_ratio: the overlap threshold for splitting and merging.
    """

    cone_radius: float = _between(0, math.inf)
    min_jet_Et: float
    split_ratio: float = 0.5


@dataclass(frozen=True, repr=False)
class ATLASConePlugin(Plugin):
    """The ATLAS iterative cone algorithm. It is not infrared safe.

    Args:
        radius: the radius of the cones.
        seedPt: minimum pt of the particles used as seeds.
        f: the overlap threshold for splitting and merging.
    """

    radius: float = _between(0, math.inf)
    seedPt: float = 2.0
    f: float = _between(0, 1, default=0.5)


@dataclass(frozen=True, repr=False)
class CMSIterativeConePlugin(Plugin):
    """The CMS iterative cone algorithm. It is not collinear safe.

    Args:
        ConeRadius: the radius of the cones.
        SeedThreshold: minimum transverse energy of the seeds.
    """

    ConeRadius: float = _between(0, math.inf)
    SeedThreshold: float = 1.0


@dataclass(frozen=True, repr=False)
class TrackJetPlugin(Plugin):
    """The TrackJet algorithm, which adds particles to jets in order of decreasing pt.

    Args:
        radius: add a particle to the nearest jet if it is closer than this.
        jet_recombination_scheme: the scheme that gives the momentum of the jets, such
            as ``fastjet.E_scheme``. The default is ``fastjet.pt_scheme``.
        track_recombination_scheme: the scheme that gives the jet axis while particles
            are being added.
    """

    radius: float = _between(0, math.inf)
    jet_recombination_scheme: int = _choice(fastjet._swig.pt_scheme, _SCHEMES)
    track_recombination_scheme: int = _choice(fastjet._swig.pt_scheme, _SCHEMES)


# ---------------------------------------------------------------------------
# Tools


@dataclass(frozen=True, repr=False)
class GridJetPlugin(Plugin):
    """Combines the particles in each cell of a grid in rapidity and phi.

    This is meant for comparisons with ``GridMedianBackgroundEstimator``, not as a
    regular jet algorithm.

    Args:
        ymax: the grid covers rapidities from ``-ymax`` to ``ymax``.
        requested_grid_spacing: the size of the cells, which is adjusted to fit a whole
            number of them.
        post_jet_def: a ``JetDefinition`` to cluster the cells with, if any.
    """

    ymax: float = _between(0, math.inf)
    # C++ needs at least one cell in phi
    requested_grid_spacing: float = _between(0, 4 * math.pi)
    post_jet_def: fastjet._swig.JetDefinition | None = None

    def __post_init__(self) -> None:
        super().__post_init__()
        spacing = self.requested_grid_spacing
        # C++ counts the cells with an int
        if (2 * self.ymax / spacing + 1) * (2 * math.pi / spacing + 1) >= 2**31:
            raise ValueError(
                f"requested_grid_spacing={spacing!r} is too small for ymax={self.ymax!r}"
            )
        if self.post_jet_def is not None:
            jetdef = _copy_jetdef("post_jet_def", self.post_jet_def)
            object.__setattr__(self, "post_jet_def", jetdef)


@dataclass(frozen=True, repr=False)
class NestedDefsPlugin(Plugin):
    """Applies several jet definitions, each one to the jets of the one before.

    Args:
        defs: the ``JetDefinition`` objects, in order.
    """

    defs: tuple[fastjet._swig.JetDefinition, ...]

    def __post_init__(self) -> None:
        super().__post_init__()
        defs = tuple(_copy_jetdef("every item of defs", d) for d in self.defs)
        object.__setattr__(self, "defs", defs)
        if not self.defs:
            raise ValueError("defs must hold at least one JetDefinition")
