import math
import pickle
import warnings

import awkward as ak
import numpy as np
import pytest

import fastjet
from fastjet import contrib

vector = pytest.importorskip("vector")

EVENT = [
    (8.70, 7.46, 4.60, 12.35),
    (17.07, 6.48, -0.06, 18.26),
    (3.74, 0.43, -0.65, 3.83),
    (0.36, 0.17, -0.06, 0.43),
    (16.39, 10.77, 0.39, 19.62),
    (3.45, 1.64, 1.76, 4.21),
    (2.88, 1.01, -1.11, 3.26),
    (-5.63, -5.42, -4.77, 9.16),
    (-4.25, -3.01, -6.65, 8.45),
    (-0.39, -0.07, -0.24, 0.49),
    (-7.87, -5.23, 0.00, 9.46),
    (-13.79, -5.52, -16.54, 22.24),
    (-2.09, -0.65, -0.96, 2.40),
    (-5.12, -1.80, -2.20, 5.86),
    (-2.53, 8.47, 6.73, 11.12),
    (-1.32, 1.27, 3.00, 3.52),
    (-0.74, 2.14, 4.87, 5.38),
    (-0.38, 1.02, 1.62, 1.96),
    (-0.28, 0.91, 2.68, 2.85),
    (-3.97, 6.70, 11.88, 14.21),
    (-0.81, 2.08, 3.64, 4.28),
    (-4.00, 2.51, -2.44, 5.32),
    (0.68, -0.67, -2.94, 3.10),
    (-0.44, 0.90, 0.19, 1.03),
    (-3.06, 3.18, -14.41, 15.08),
    (0.43, -0.09, -0.94, 1.05),
]

J = fastjet.JetDefinition
A, B, C = range(7), range(7, 14), range(14, 21)  # the three hard jets of EVENT

# The jets of EVENT (the particles in each), from a C++ program that uses the plugins of
# FastJet 3.6.0 and fastjet-contrib directly.
INCLUSIVE = [
    (fastjet.ATLASConePlugin(0.7), [A, B, C, [21], [24]]),
    (fastjet.CDFJetCluPlugin(0.7, 0.75), [A, B, [*C, 23], [21], [24]]),
    (fastjet.CDFMidPointPlugin(0.7, 0.75), [A, B, C, [21], [24]]),
    (
        fastjet.CMSIterativeConePlugin(0.5),
        [A, [7, 10, 12, 13], [8, 9, 11], [14, 17], [15, 16, 19, 20], [21], [23], [24]],
    ),
    (
        fastjet.D0RunIConePlugin(0.7, 8.0),
        [[0, 1, 2, 4, 5, 6], [7, 8, 10, 11, 12, 13], [14, 15, 16, 17, 19, 20]],
    ),
    (
        fastjet.D0RunIpre96ConePlugin(0.7, 8.0),
        [[0, 1, 2, 4, 5, 6], [7, 8, 10, 11, 12, 13], [14, 15, 16, 17, 19, 20]],
    ),
    (fastjet.D0RunIIConePlugin(0.7, 6.0), [A, B, C, [21], [24]]),
    (fastjet.EECambridgePlugin(0.02), [A, [*B, 21, 22, 24, 25], [*C, 23]]),
    (
        fastjet.GridJetPlugin(2.0, 1.0),
        [
            [0, 4, 5],
            [1, 2, 3, 6],
            [7, 9, 11, 12, 13],
            [8],
            [10],
            [14, 23],
            [15, 19],
            [16, 17, 18, 20],
            [21],
            [22, 25],
            [24],
        ],
    ),
    (
        fastjet.GridJetPlugin(2.0, 0.5, J(fastjet.antikt_algorithm, 0.8)),
        [A, B, C, [21], [22, 25], [23], [24]],
    ),
    (
        fastjet.NestedDefsPlugin(
            [J(fastjet.cambridge_algorithm, 0.3), J(fastjet.antikt_algorithm, 0.7)]
        ),
        [A, [7, 8, 9, 11, 12, 13], [10], C, [21], [22, 25], [23], [24]],
    ),
    (fastjet.SISConePlugin(0.7, 0.75), [A, B, C, [21], [22, 25], [23], [24]]),
    (
        fastjet.SISConeSphericalPlugin(0.7, 0.75),
        [A, [*B, 24], C, [21], [22, 25], [23]],
    ),
    (
        fastjet.TrackJetPlugin(0.5),
        [
            [0, 1, 3, 4, 5],
            [2, 6],
            [7, 10, 12, 13],
            [8, 9, 11],
            [14, 17],
            [15, 16, 19, 20],
            *([i] for i in (18, 21, 22, 23, 24, 25)),
        ],
    ),
    (
        fastjet.TrackJetPlugin(0.5, fastjet.E_scheme, fastjet.pt2_scheme),
        [
            A,
            [7],
            [8, 9, 11],
            [10, 12, 13],
            [14, 17],
            [15, 16, 19, 20],
            *([i] for i in (18, 21, 22, 23, 24, 25)),
        ],
    ),
    (contrib.ValenciaPlugin(0.8, 1.0, 0.5), [A, B, [*C, 23], [21], [22, 25], [24]]),
]
PLUGINS = [*(plugin for plugin, _ in INCLUSIVE), fastjet.JadePlugin()]


def _name(value):
    return type(value).__name__ if isinstance(value, fastjet._plugins.Plugin) else ""


def _events():
    """EVENT between an event with one particle, an empty one and EVENT mirrored in z."""
    event = np.array(EVENT)
    events = [event[:1], event, event[:0], event * [1, 1, -1, 1]]
    flat = np.concatenate(events)
    records = ak.zip(dict(zip(("px", "py", "pz", "E"), flat.T, strict=True)))
    return ak.with_name(ak.unflatten(records, [len(e) for e in events]), "Momentum4D")


def _pseudojets():
    return [fastjet.PseudoJet(*p) for p in EVENT]


def _partition(jets):
    return sorted(sorted(jet) for jet in jets)


# --- agreement with C++ ------------------------------------------------------


@pytest.mark.parametrize(("plugin", "expected"), INCLUSIVE, ids=_name)
def test_inclusive_jets_match_cpp(plugin, expected):
    cluster = fastjet.ClusterSequence(_events(), J(plugin))
    indices = cluster.constituent_index().to_list()
    assert _partition(indices[1]) == _partition(expected)
    assert indices[2] == []
    assert len(cluster.inclusive_jets()[1]) == len(expected)


@pytest.mark.parametrize(("plugin", "expected"), INCLUSIVE, ids=_name)
def test_classic_interface_matches_cpp(plugin, expected):
    particles = _pseudojets()
    for i, particle in enumerate(particles):
        particle.set_user_index(i)
    cluster = fastjet.ClusterSequence(particles, J(plugin))
    jets = [
        [p.user_index() for p in j.constituents()] for j in cluster.inclusive_jets()
    ]
    assert _partition(jets) == _partition(expected)


@pytest.mark.parametrize("strategy", ["strategy_NNH", "strategy_NNFJN2Plain"])
def test_jade_exclusive_jets_match_cpp(strategy):
    cluster = fastjet.ClusterSequence(_events()[1:2], J(fastjet.JadePlugin(strategy)))
    jets = cluster.exclusive_jets_ycut(0.02)[0]
    assert np.allclose(sorted(jets.E), [24.55, 44.35, 58.06, 61.96])
    jets = cluster.exclusive_jets_constituent_index(njets=3)[0].to_list()
    assert _partition(jets) == _partition([A, [*B, 21, 22, 24, 25], [*C, 23]])
    assert cluster.exclusive_ymerge(3)[0] == pytest.approx(0.0286054858722)


def test_track_jet_recombination_schemes():
    # the leading jet's pt in C++; swapping the two schemes would give neither value
    for args, expected in (
        ((), 53.54894412),
        ((fastjet.E_scheme, fastjet.pt2_scheme), 59.56063885),
    ):
        jets = fastjet.ClusterSequence(
            _events(), J(fastjet.TrackJetPlugin(0.5, *args))
        ).inclusive_jets()[1]
        assert max(np.hypot(jets.px, jets.py)) == pytest.approx(expected)


# --- arguments ---------------------------------------------------------------


@pytest.mark.parametrize(
    ("plugin", "expected"),
    [
        (
            fastjet.ATLASConePlugin(0.6, 1.5, 0.4),
            "R = 0.6, seed threshold = 1.5, overlap threshold f = 0.4",
        ),
        (
            fastjet.CDFJetCluPlugin(
                0.6, 0.7, 1.5, 0, adjacency_cut=3, max_iterations=50
            ),
            (
                "seed_threshold = 1.5, cone_radius = 0.6, adjacency_cut = 3, "
                "max_iterations = 50, iratch = 0, overlap_threshold = 0.7"
            ),
        ),
        (
            fastjet.CDFMidPointPlugin(
                0.6,
                0.7,
                1.5,
                0.25,
                max_pair_size=3,
                max_iterations=50,
                split_merge_scale="SM_mt",
            ),
            (
                "seed_threshold = 1.5, cone_radius = 0.6, cone_area_fraction = 0.25, "
                "max_pair_size = 3, max_iterations = 50, overlap_threshold  = 0.7, "
                "split-merge uses mt"
            ),
        ),
        (
            fastjet.CMSIterativeConePlugin(0.6, 1.5),
            "R = 0.6 and seed threshold = 1.5",
        ),
        (
            fastjet.D0RunIConePlugin(0.6, 7.0, 0.4),
            (
                "D0 Run I cone jet algorithm, with cone_radius = 0.6, min_jet_Et = 7, "
                "split_fraction = 0.4"
            ),
        ),
        (
            fastjet.D0RunIpre96ConePlugin(0.6, 7.0, 0.4),
            (
                "D0 Run I (pre 96) cone jet algorithm, with cone_radius = 0.6, "
                "min_jet_Et = 7, split_fraction = 0.4"
            ),
        ),
        (
            fastjet.D0RunIIConePlugin(0.6, 7.0, 0.4),
            "cone_radius = 0.6, min_jet_Et = 7, split_ratio = 0.4",
        ),
        (fastjet.EECambridgePlugin(0.03), "ycut = 0.03"),
        (fastjet.JadePlugin("strategy_NNH"), "NNH strategy"),
        (
            fastjet.SISConePlugin(
                0.6,
                0.7,
                2,
                1.5,
                split_merge_scale="SM_mt",
                split_merge_stopping_scale=0.5,
            ),
            (
                "cone_radius = 0.6, overlap_threshold = 0.7, n_pass_max = 2, "
                "protojet_ptmin = 1.5, split-merge uses mt"
            ),
        ),
        (
            fastjet.SISConeSphericalPlugin(
                0.6,
                0.7,
                2,
                1.5,
                split_merge_scale="SM_E",
                split_merge_stopping_scale=0.5,
            ),
            (
                "cone_radius = 0.6, overlap_threshold = 0.7, n_pass_max = 2, "
                "protojet_Emin = 1.5, split-merge uses E"
            ),
        ),
        (
            contrib.ValenciaPlugin(0.6, 1.5, 0.4),
            "R = 0.6, beta = 1.5 and gamma = 0.4",
        ),
        (contrib.ValenciaPlugin(0.6, 1.5), "R = 0.6, beta = 1.5 and gamma = 1.5"),
    ],
    ids=_name,
)
def test_arguments_reach_cpp(plugin, expected):
    assert expected in J(plugin).description()


@pytest.mark.parametrize("plugin", ["SISConePlugin", "SISConeSphericalPlugin"])
def test_siscone_stopping_scale_and_no_caching(plugin):
    plugin = getattr(fastjet, plugin)
    description = J(plugin(0.6, 0.7, split_merge_stopping_scale=0.5)).description()
    assert "SM stop scale = 0.5" in description
    assert "caching turned off" in description
    with pytest.raises(TypeError, match="caching"):
        plugin(0.6, 0.7, caching=True)


# SISCone's own exceptions would end the process in the classic interface, as would the
# asserts of GridJetPlugin and the exit() of CDFMidPointPlugin. The others would
# crash or never return.
@pytest.mark.parametrize(
    ("name", "args", "kwargs", "match"),
    [
        ("SISConePlugin", (math.pi / 2, 0.75), {}, "cone_radius"),
        ("SISConePlugin", (0.7, 1.0), {}, "overlap_threshold"),
        ("SISConeSphericalPlugin", (math.nan, 0.75), {}, "cone_radius"),
        ("SISConeSphericalPlugin", (0.7, 0.0), {}, "overlap_threshold"),
        ("SISConePlugin", (0.7, 0.75, 1.5), {}, "n_pass_max"),
        ("CDFMidPointPlugin", (0.7, 0.75), {"split_merge_scale": "pt"}, "SM_pt"),
        ("JadePlugin", ("NNH",), {}, "strategy_NNH"),
        ("GridJetPlugin", (-2.0, 0.5), {}, "ymax"),
        ("GridJetPlugin", (2.0, 0.0), {}, "requested_grid_spacing"),
        ("GridJetPlugin", (2.0, 1e-6), {}, "too small"),
        ("GridJetPlugin", (2.0, 1e-300), {}, "too small"),
        ("CDFJetCluPlugin", (0.7, 0.75, -1.0), {}, "seed_threshold"),
        ("CDFJetCluPlugin", (0.7, 0.75), {"max_iterations": 0}, "max_iterations"),
        ("CDFJetCluPlugin", (0.36, 0.75, 1.0, 0), {}, "cone_radius"),
        ("CDFMidPointPlugin", (0.7, 1.0), {}, "overlap_threshold"),
        ("ATLASConePlugin", (0.7, 2.0, math.nan), {}, "f must be"),
        ("ATLASConePlugin", (0.7, 2.0, 1.0), {}, "f must be"),
        ("D0RunIConePlugin", (0.7, 0.0), {}, "JETmne"),
        ("D0RunIpre96ConePlugin", (0.7, 0.0), {}, "JETmne"),
        ("TrackJetPlugin", (0.5, fastjet.external_scheme), {}, "jet_recombination"),
        ("NestedDefsPlugin", ([],), {}, "at least one"),
    ],
)
def test_bad_values_are_refused(name, args, kwargs, match):
    with pytest.raises(ValueError, match=match):
        getattr(fastjet, name)(*args, **kwargs)


def test_wrong_types_are_refused():
    with pytest.raises(TypeError, match="JetDefinition"):
        fastjet.NestedDefsPlugin([fastjet.antikt_algorithm])
    with pytest.raises(TypeError, match="JetDefinition"):
        fastjet.GridJetPlugin(2.0, 0.5, fastjet.antikt_algorithm)
    for args, kwargs in (((0.4,), {}), ((), {"recomb_scheme_in": fastjet.pt_scheme})):
        with pytest.raises(TypeError, match="after a plugin"):
            J(fastjet.JadePlugin(), *args, **kwargs)
    with pytest.warns(DeprecationWarning, match="R_in"):
        J(fastjet.JadePlugin(), R_in=0.4)


# --- JetDefinition -----------------------------------------------------------


@pytest.mark.parametrize("plugin", PLUGINS, ids=_name)
def test_definitions_survive_pickling(plugin):
    jetdef = J(plugin)
    jetdef.set_recombination_scheme(fastjet.pt_scheme)
    loaded = pickle.loads(pickle.dumps(jetdef))
    assert loaded.jet_algorithm() == fastjet.plugin_algorithm
    assert loaded.description() == jetdef.description()
    assert repr(loaded) == repr(jetdef)
    assert loaded.recombination_scheme() == fastjet.pt_scheme


def test_pickling_keeps_a_recombination_scheme_set_later():
    jetdef = J(fastjet.antikt_algorithm, 0.4)
    jetdef.set_recombination_scheme(fastjet.WTA_pt_scheme)
    loaded = pickle.loads(pickle.dumps(jetdef))
    assert loaded.description() == jetdef.description()


@pytest.mark.parametrize(
    "make",
    [
        lambda inner: fastjet.GridJetPlugin(2.0, 0.2, inner),
        lambda inner: fastjet.NestedDefsPlugin([inner]),
    ],
)
def test_changing_an_inner_definition_later_has_no_effect(make):
    inner = J(fastjet.genkt_algorithm, 0.4, 0.5)
    inner.set_extra_param(1.0)
    plugin = make(inner)
    before = J(plugin)
    assert inner.description() in before.description()
    shown = repr(before)
    inner.set_recombination_scheme(fastjet.WTA_pt_scheme)
    assert repr(before) == shown
    assert J(plugin).description() == before.description()


@pytest.mark.parametrize("plugin", PLUGINS, ids=_name)
def test_plugins_outlive_their_definition(plugin):
    cluster = fastjet.ClusterSequence(_events(), J(plugin))
    assert len(cluster.inclusive_jets()) == 4
    for _ in range(3):  # the jets own the ClusterSequence they came from
        jets = J(plugin)(_pseudojets())
        assert sum(len(jet.constituents()) for jet in jets) > 0


# --- exclusive jets ----------------------------------------------------------


def _exclusive_warnings(jetdef):
    """The number of input kinds, out of three, for which exclusive jets warn."""
    event = _events()[1].to_list()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        for data in (event, [event], [[event]]):  # single, multi and general events
            events = ak.Array(data, with_name="Momentum4D")
            fastjet.ClusterSequence(events, jetdef).exclusive_jets(n_jets=2)
    return sum("exclusive jets" in str(w.message) for w in caught)


@pytest.mark.parametrize(
    ("args", "expected"),
    [
        ((fastjet.kt_algorithm, 0.4), 0),
        ((fastjet.cambridge_algorithm, 0.4), 0),
        ((fastjet.ee_kt_algorithm,), 0),
        ((fastjet.genkt_algorithm, 0.4, 0.5), 0),
        ((fastjet.ee_genkt_algorithm, 0.4, 1.0), 0),
        ((fastjet.JadePlugin(),), 0),
        ((fastjet.EECambridgePlugin(0.02),), 0),
        ((contrib.ValenciaPlugin(0.8, 1.0),), 0),
        ((fastjet.antikt_algorithm, 0.4), 3),
        ((fastjet.genkt_algorithm, 0.4, -1.0), 3),
        ((fastjet.SISConePlugin(0.7, 0.75),), 3),
    ],
)
def test_exclusive_jets_warn_only_when_not_meaningful(args, expected):
    assert _exclusive_warnings(J(*args)) == expected


# --- deferred arrays ---------------------------------------------------------


def test_dask():
    dak = pytest.importorskip("dask_awkward")
    events = _events()
    jetdef = J(fastjet.TrackJetPlugin(0.5, fastjet.E_scheme))
    lazy = fastjet.ClusterSequence(dak.from_awkward(events, 2), jetdef)
    eager = fastjet.ClusterSequence(events, jetdef)
    jets = lazy.inclusive_jets().compute(scheduler="processes")
    assert jets.to_list() == eager.inclusive_jets().to_list()


def test_graphed_tells_definitions_apart():
    pytest.importorskip("graphed")
    from fastjet._graphed import _payload_descriptor

    def content_hash(plugin, scheme=fastjet.E_scheme):
        jetdef = J(plugin)
        jetdef.set_recombination_scheme(scheme)
        return _payload_descriptor(jetdef).content_hash

    # C++ describes all of these the same way
    track_jets = [
        fastjet.TrackJetPlugin(0.5),
        fastjet.TrackJetPlugin(0.5, fastjet.E_scheme),
        fastjet.TrackJetPlugin(0.5, fastjet.pt_scheme, fastjet.E_scheme),
    ]
    assert len({J(plugin).description() for plugin in track_jets}) == 1
    nested = [fastjet.NestedDefsPlugin([J(plugin)]) for plugin in track_jets]
    hashes = [content_hash(plugin) for plugin in (*track_jets, *nested)]
    hashes.append(content_hash(track_jets[0], fastjet.pt_scheme))
    assert len(set(hashes)) == len(hashes)
    assert content_hash(fastjet.TrackJetPlugin(0.5)) == hashes[0]


class _ScaledRecombiner:
    """The E scheme, with the energy of every combination multiplied by ``scale``."""

    def __init__(self, scale):
        self.scale = scale

    def __str__(self):
        return f"scaled by {self.scale}"

    def preprocess(self, particle):
        pass

    def recombine(self, a, b):
        e = (a.E() + b.E()) * self.scale
        return fastjet.PseudoJet(a.px() + b.px(), a.py() + b.py(), a.pz() + b.pz(), e)


def test_graphed_tells_recombiners_apart():
    graphed = pytest.importorskip("graphed")
    ga = pytest.importorskip("graphed.awkward")
    events = _events()[1:2]
    behavior = vector.backends.awkward.behavior
    session = graphed.Session(ga.AwkwardBackend(behavior=behavior))
    deferred = ga.from_awkward(session, "events", events)
    recorded, expected = [], []
    for scale in (1.0, 1.5):
        jetdef = J(fastjet.JadePlugin())
        jetdef.set_python_recombiner(_ScaledRecombiner(scale))
        for data, jets in ((deferred, recorded), (events, expected)):
            jets.append(fastjet.ClusterSequence(data, jetdef).exclusive_jets(n_jets=1))
    energies = [jets.E.to_list() for jets in expected]
    assert energies[0] != energies[1]
    assert [session.materialize(jets).E.to_list() for jets in recorded] == energies
