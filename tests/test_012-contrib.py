import dataclasses
import pickle
from concurrent.futures import ThreadPoolExecutor

import awkward as ak
import numpy as np
import pytest

import fastjet
from fastjet import contrib

vector = pytest.importorskip("vector")
vector.register_awkward()

AXES = contrib.OnePass_KT_Axes()
MEASURE = contrib.NormalizedMeasure(beta=1.0, R0=0.8)


def _events(nevents=12, seed=1):
    """Massless particles sprayed around one direction, as px/py/pz/E records."""
    rng = np.random.default_rng(seed)
    counts = rng.integers(4, 30, nevents)
    n = counts.sum()
    p = vector.array(
        {
            "pt": rng.exponential(20.0, n) + 0.5,
            "eta": rng.normal(0.3, 0.3, n),
            "phi": rng.normal(1.0, 0.3, n),
            "mass": np.zeros(n),
        }
    )
    flat = ak.zip(
        {"px": p.px, "py": p.py, "pz": p.pz, "E": p.E, "charge": rng.integers(-1, 2, n)}
    )
    return ak.with_name(ak.unflatten(flat, counts), "Momentum4D")


def _jets(jet_def=None, min_pt=5.0):
    """events -> anti-kT jets -> constituents"""
    jet_def = jet_def or fastjet.JetDefinition(fastjet.antikt_algorithm, 0.8)
    return fastjet.ClusterSequence(_events(), jet_def).constituents(min_pt=min_pt)


def _close(a, b, rtol=1e-12):
    return ak.all(ak.isclose(a, b, rtol=rtol, atol=0, equal_nan=True), axis=None)


# --- agreement with the ClusterSequence methods ------------------------------


def test_nsubjettiness_matches_cluster_sequence_njettiness():
    jets = _jets()
    # the older API clusters the constituents again and computes tau per "event"
    jet_def = fastjet.JetDefinition(fastjet.antikt_algorithm, 0.8)
    expected = fastjet.ClusterSequence(jets, jet_def).njettiness(
        njets=[1, 2, 3], beta=1.0, R0=0.8
    )
    for i, N in enumerate([1, 2, 3]):
        assert _close(contrib.Nsubjettiness(N, AXES, MEASURE)(jets), expected[..., i])


def test_nsubjettiness_reference_values():
    # same input and expected taus as test_002-exclusive_jets.py::test_njettiness
    particles = ak.Array(
        [
            {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5},
            {"px": 1.25, "py": 3.15, "pz": 5.4, "E": 2.4},
            {"px": 1.4, "py": 3.15, "pz": 5.4, "E": 2.0},
            {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12},
            {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56},
        ],
        with_name="Momentum4D",
    )
    jet_def = fastjet.JetDefinition(fastjet.antikt_algorithm, 0.8)
    jets = fastjet.ClusterSequence(particles, jet_def).constituents()
    taus = [contrib.Nsubjettiness(N, AXES, MEASURE)(jets) for N in (1, 2, 3, 4)]
    assert np.allclose(
        np.stack([ak.to_numpy(t) for t in taus], axis=-1),
        [
            [0.041999587156887445, 0.008082162710689409, 0.0, 0.0],
            [0.00921855860347245, 0.0, 0.0, 0.0],
        ],
    )


def test_nsubjettiness_ratio():
    jets = _jets()
    tau1 = contrib.Nsubjettiness(1, AXES, MEASURE)(jets)
    tau2 = contrib.Nsubjettiness(2, AXES, MEASURE)(jets)
    tau21 = contrib.NsubjettinessRatio(2, 1, AXES, MEASURE)(jets)
    assert _close(tau21, tau2 / tau1)


@pytest.mark.parametrize(
    ("kwargs", "function"),
    [
        (
            {"func": "generic", "npoint": 2, "beta": 1.0, "normalized": False},
            contrib.EnergyCorrelator(2, 1.0),
        ),
        (
            {"func": "ratio", "npoint": 2, "beta": 1.0},
            contrib.EnergyCorrelatorRatio(2, 1.0),
        ),
        ({"func": "c2", "beta": 2.0}, contrib.EnergyCorrelatorC2(2.0)),
        ({"func": "d2", "beta": 1.0}, contrib.EnergyCorrelatorD2(1.0)),
        (
            {"func": "generalized", "angles": 2, "npoint": 3, "beta": 1.0},
            contrib.EnergyCorrelatorGeneralized(2, 3, 1.0),
        ),
        (
            {"func": "generalizedd2", "alpha": 1.0, "beta": 2.0},
            contrib.EnergyCorrelatorGeneralizedD2(1.0, 2.0),
        ),
        ({"func": "n2", "beta": 1.0}, contrib.EnergyCorrelatorN2(1.0)),
        ({"func": "m2", "beta": 1.0}, contrib.EnergyCorrelatorM2(1.0)),
        ({"func": "u2", "beta": 1.0}, contrib.EnergyCorrelatorU2(1.0)),
    ],
)
def test_energy_correlators_match_exclusive_jets(kwargs, function):
    events = _events()
    cluster = fastjet.ClusterSequence(
        events, fastjet.JetDefinition(fastjet.cambridge_algorithm, 0.8)
    )
    expected = cluster.exclusive_jets_energy_correlator(njets=2, **kwargs)
    result = function(cluster.exclusive_jets_constituents(2))
    assert _close(ak.flatten(result), expected)


def test_energy_correlator_identities():
    jets = _jets()
    ecf = {n: contrib.EnergyCorrelator(n, 1.0)(jets) for n in (1, 2, 3)}
    assert _close(contrib.EnergyCorrelatorC2(1.0)(jets), ecf[3] * ecf[1] / ecf[2] ** 2)
    assert _close(
        contrib.EnergyCorrelatorD2(1.0)(jets), ecf[3] * ecf[1] ** 3 / ecf[2] ** 3
    )
    ecfg = contrib.EnergyCorrelatorGeneralized
    n2 = ecfg(2, 3, 1.0)(jets) / ecfg(1, 2, 1.0)(jets) ** 2
    assert _close(contrib.EnergyCorrelatorN2(1.0)(jets), n2, rtol=1e-10)


def test_softdrop_matches_exclusive_jets():
    cluster = fastjet.ClusterSequence(
        _events(), fastjet.JetDefinition(fastjet.cambridge_algorithm, 0.8)
    )
    expected = cluster.exclusive_jets_softdrop_grooming(
        beta=1.0, symmetry_cut=0.1, R0=0.8
    )
    groomed = ak.flatten(
        contrib.SoftDrop(beta=1.0, symmetry_cut=0.1, R0=0.8)(
            cluster.exclusive_jets_constituents(1)
        )
    )
    assert _close(groomed.E, expected.Esoftdrop)
    assert _close(groomed.pz, expected.pzsoftdrop)
    assert _close(groomed.delta_R, expected.deltaRsoftdrop)
    assert _close(groomed.symmetry, expected.symmetrysoftdrop)
    assert ak.all(ak.num(groomed.constituents) == ak.num(expected.constituents))


# --- SoftDrop output ---------------------------------------------------------


def test_softdrop_without_cut_keeps_whole_jet():
    jets = _jets()
    groomed = contrib.SoftDrop(beta=0.0, symmetry_cut=0.0)(jets)
    assert ak.all(ak.num(groomed.constituents, axis=-1) == ak.num(jets, axis=-1))
    assert _close(groomed.constituents.px, jets.px)
    assert _close(groomed.E, ak.sum(jets.E, axis=-1), rtol=1e-9)


def test_softdrop_keeps_constituent_records():
    jets = _jets()
    groomed = contrib.SoftDrop(beta=0.0, symmetry_cut=0.1, R0=0.8)(jets)
    assert ak.fields(groomed.constituents) == ak.fields(jets)
    assert ak.all(ak.num(groomed.constituents, axis=-1) <= ak.num(jets, axis=-1))
    # the groomed four-momentum is the sum of the kept constituents
    assert _close(groomed.px, ak.sum(groomed.constituents.px, axis=-1), rtol=1e-9)
    assert _close(groomed.E, ak.sum(groomed.constituents.E, axis=-1), rtol=1e-9)
    # z_g passes the cut whenever there was a branching
    zg, rg = ak.flatten(groomed.symmetry), ak.flatten(groomed.delta_R)
    assert ak.all(zg[rg > 0] > 0.1)
    # and the result chains into jet functions
    n2 = contrib.EnergyCorrelatorN2(1.0)(groomed.constituents)
    assert ak.num(n2, axis=1).tolist() == ak.num(jets, axis=1).tolist()


def test_softdrop_tagging_mode():
    jets = ak.flatten(_jets(), axis=1)
    groomer = contrib.SoftDrop(beta=0.0, symmetry_cut=0.3, R0=0.8)
    groomed = groomer(jets)
    tagged = contrib.SoftDrop(0.0, 0.3, R0=0.8, mode="tagging")(jets)
    # tagging fails exactly the jets that grooming reduced to one constituent
    failed = groomed.delta_R == -1
    assert 0 < ak.sum(failed) < len(jets)
    for x in ("px", "py", "pz", "E", "delta_R", "symmetry", "mu"):
        assert ak.all(np.isnan(tagged[x][failed]))
        assert ak.all(tagged[x][~failed] == groomed[x][~failed])
    assert ak.all(ak.num(tagged.constituents[failed]) == 0)
    assert (
        tagged.constituents[~failed].tolist() == groomed.constituents[~failed].tolist()
    )


DROPPED = ["dropped_delta_R", "dropped_symmetry", "dropped_mu"]


def test_softdrop_verbose_structure():
    jets = ak.concatenate([ak.flatten(_jets(), axis=1), _jets()[:1, 0, :0]])
    for measure in ("scalar_z", "theta_E"):
        plain = contrib.SoftDrop(0.0, 0.3, R0=0.8, symmetry_measure=measure)
        verbose = dataclasses.replace(plain, verbose_structure=True)
        groomed, out = plain(jets), verbose(jets)
        assert ak.fields(out) == [*ak.fields(groomed)[:-1], *DROPPED, "constituents"]
        assert ak.array_equal(
            out[ak.fields(groomed)], groomed, equal_nan=True, check_parameters=False
        )
        n = ak.num(out.dropped_delta_R)
        assert ak.sum(n > 0) > 5
        # beta = 0: a branch is dropped exactly when it fails z > z_cut
        assert ak.all(out.dropped_symmetry <= 0.3)
        kept = groomed.delta_R >= 0
        assert ak.all(groomed.symmetry[kept] > 0.3)
        # Cambridge/Aachen declusters in decreasing angle, ending at the kept branching
        dR = out.dropped_delta_R
        assert ak.all(dR[:, :-1] >= dR[:, 1:])
        assert ak.all(dR[kept] >= groomed.delta_R[kept])
        # an empty jet, a jet groomed to one constituent, or a jet the tagger rejects,
        # has nothing dropped
        assert n[-1] == 0
        single = groomed.delta_R == -1
        assert ak.any(ak.num(jets[single]) > 1)
        assert ak.all(n[single] == 0)
        tagged = dataclasses.replace(verbose, mode="tagging")(jets)
        failed = np.isnan(tagged.E)
        assert ak.sum(failed) > 0
        assert ak.all(ak.num(tagged.dropped_mu[failed]) == 0)
        assert tagged[DROPPED][~failed].tolist() == out[DROPPED][~failed].tolist()
    with pytest.raises(TypeError, match="verbose_structure"):
        contrib.SoftDrop(0.0, 0.1, verbose_structure=1)
    assert contrib.SoftDrop(0.0, 0.1, verbose_structure=np.True_).verbose_structure


# --- input layouts -----------------------------------------------------------


def test_layouts():
    jets = _jets()
    tau2 = contrib.Nsubjettiness(2, AXES, MEASURE)
    expected = tau2(jets)
    assert expected.type.content == ak.types.ListType(ak.types.NumpyType("float64"))

    # jets -> constituents
    assert _close(tau2(ak.flatten(jets, axis=1)), ak.flatten(expected))
    # one jet
    assert tau2(jets[0][0]) == pytest.approx(expected[0][0])
    assert (
        contrib.SoftDrop(0.0, 0.1)(jets[0][0]).constituents.tolist()
        == contrib.SoftDrop(0.0, 0.1)(jets)[0][0].constituents.tolist()
    )
    # extra nesting
    nested = ak.unflatten(jets, [len(jets) - 2, 2])
    assert _close(ak.flatten(tau2(nested), axis=1), expected)
    # jets inside records: events with other fields, and jet records with a constituents field
    events = ak.zip({"jets": jets, "njets": ak.num(jets)}, depth_limit=1)
    assert _close(tau2(events).jets, expected)
    jet_records = ak.zip(
        {x: ak.sum(jets[x], axis=-1) for x in ("px", "py", "pz", "E")}
        | {"constituents": jets},
        depth_limit=2,
    )
    assert _close(tau2(jet_records).constituents, expected)
    # constituents with a list-valued field of numbers, like GenPart.childrenIdxG
    with_lists = ak.with_field(jets, ak.local_index(jets)[..., np.newaxis], "idx")
    assert _close(tau2(with_lists), expected)
    assert tau2(with_lists[0][0]) == pytest.approx(expected[0][0])
    # missing jets stay missing
    masked = ak.mask(jets, ak.num(jets, axis=-1) > 10)
    assert ak.all(ak.is_none(tau2(masked), axis=1) == ak.is_none(masked, axis=1))
    # jets without constituents give NaN
    empty = ak.Array([[[], jets[0][0].tolist()]])
    values = tau2(empty)
    assert np.isnan(values[0][0])
    assert values[0][1] == pytest.approx(expected[0][0])
    groomed = contrib.SoftDrop(0.0, 0.1)(empty)
    for x in ("px", "py", "pz", "E", "delta_R", "symmetry", "mu"):
        assert np.isnan(groomed[x][0][0])
    assert np.isnan(ak.with_name(groomed, "Momentum4D").mass[0][0])
    assert len(groomed.constituents[0][0]) == 0
    # fjcontrib's empty result for a zero-pt jet: zeros when grooming, NaN when tagging
    beam = ak.Array([[{"px": 0.0, "py": 0.0, "pz": z, "E": z} for z in (1.0, 2.0)]])
    assert contrib.SoftDrop(0.0, 0.1)(beam).E[0] == 0.0
    assert np.isnan(contrib.SoftDrop(0.0, 0.1, mode="tagging")(beam).E[0])


def test_vector_coordinates():
    jets = _jets()
    as_ptetaphim = ak.zip(
        {"pt": jets.pt, "eta": jets.eta, "phi": jets.phi, "mass": jets.mass},
        with_name="Momentum4D",
    )
    tau2 = contrib.Nsubjettiness(2, AXES, MEASURE)
    assert _close(tau2(as_ptetaphim), tau2(jets), rtol=1e-9)


# --- objects -----------------------------------------------------------------


@pytest.mark.parametrize(
    "obj",
    [
        contrib.Nsubjettiness(
            2, contrib.GenKT_Axes(p=1.0), contrib.UnnormalizedMeasure(1.0)
        ),
        contrib.NsubjettinessRatio(3, 2, contrib.MultiPass_Axes(10), MEASURE),
        contrib.EnergyCorrelatorGeneralized(-1, 2, 1.0, measure="E_theta"),
        contrib.SoftDrop(1.0, 0.05, R0=0.4, recursion_choice="larger_mt"),
    ],
)
def test_pickle_and_repr(obj):
    assert pickle.loads(pickle.dumps(obj)) == obj
    assert eval(repr(obj), {"inf": float("inf"), **vars(contrib)}) == obj
    jets = _jets()
    result = pickle.loads(pickle.dumps(obj))(jets)
    assert ak.all(ak.num(result, axis=1) == ak.num(jets, axis=1))


@pytest.mark.parametrize(
    "axes",
    [
        contrib.KT_Axes(),
        contrib.WTA_KT_Axes(),
        contrib.AntiKT_Axes(0.2),
        contrib.OnePass_WTA_KT_Axes(),
        contrib.OnePass_GenKT_Axes(0.5, 0.8),
        contrib.Comb_GenKT_Axes(1, 1.0),
    ],
)
@pytest.mark.parametrize(
    "measure",
    [
        contrib.NormalizedMeasure(1.0, 0.8, measure_type="E_theta"),
        contrib.UnnormalizedCutoffMeasure(2.0, 0.8),
        contrib.OriginalGeometricMeasure(0.8),
        contrib.XConeMeasure(2.0, 0.8),
    ],
)
def test_axes_and_measures(axes, measure):
    tau = contrib.Nsubjettiness(2, axes, measure)(_jets())
    assert ak.all(ak.flatten(tau) >= 0)


def test_errors():
    jets = _jets()
    with pytest.raises(ValueError, match="symmetry_measure"):
        contrib.SoftDrop(0.0, 0.1, symmetry_measure="z")
    with pytest.raises(ValueError, match="measure"):
        contrib.EnergyCorrelatorN2(1.0, measure="pt")
    with pytest.raises(ValueError, match="recursion_choice"):
        contrib.SoftDrop(0.0, 0.1, recursion_choice="larger")
    with pytest.raises(ValueError, match="mode"):
        contrib.SoftDrop(0.0, 0.1, mode="tag")
    with pytest.raises(ValueError, match="strategy"):
        contrib.EnergyCorrelatorN2(1.0, strategy="fast")
    with pytest.raises(ValueError, match="measure_type"):
        contrib.NormalizedMeasure(1.0, 0.8, measure_type="pt")
    with pytest.raises(ValueError, match="N must be"):
        contrib.Nsubjettiness(0, AXES, MEASURE)
    with pytest.raises(ValueError, match="N must be"):
        contrib.Nsubjettiness(2.5, AXES, MEASURE)
    with pytest.raises(ValueError, match="N must be"):
        contrib.EnergyCorrelator(-1, 1.0)
    with pytest.raises(ValueError, match="angles must be"):
        contrib.EnergyCorrelatorGeneralized(-2, 3, 1.0)
    with pytest.raises(ValueError, match="nExtra must be"):
        contrib.Comb_GenKT_Axes(2.5, 1.0)
    with pytest.raises(ValueError, match="Npass must be"):
        contrib.MultiPass_Axes(2**32)
    with pytest.raises(TypeError, match="AxesDefinition"):
        contrib.Nsubjettiness(2, "OnePass_KT_Axes", MEASURE)
    with pytest.raises(TypeError, match="awkward"):
        contrib.EnergyCorrelatorN2(1.0)(np.ones((3, 4)))
    with pytest.raises(AttributeError, match="px, py, pz and E"):
        contrib.EnergyCorrelatorN2(1.0)(ak.zip({"x": jets.px}))
    with pytest.raises(TypeError, match="no lists of jet constituents"):
        contrib.EnergyCorrelatorN2(1.0)(jets.px)
    # errors from FastJet itself come back as RuntimeError
    with pytest.raises(RuntimeError, match="beta > 0"):
        contrib.Nsubjettiness(2, AXES, contrib.ConicalMeasure(-1.0, 0.8))(jets)
    # thrown inside the fastjet-contrib shared library, not from a header:
    # needs the default-visibility FastJet includes in _contrib.cpp on macOS
    with pytest.raises(RuntimeError, match="only hard coded for N = 0,1,2,3,4,5"):
        contrib.EnergyCorrelator(6, 1.0, strategy="slow")(jets)


def test_threads():
    jets = ak.flatten(_jets(), axis=1)
    functions = [
        contrib.Nsubjettiness(2, AXES, MEASURE),
        contrib.EnergyCorrelatorD2(1.0),
        lambda x: contrib.SoftDrop(0.0, 0.1, R0=0.8)(x).E,
    ]
    serial = [f(jets) for f in functions]
    with ThreadPoolExecutor(8) as pool:
        parallel = list(pool.map(lambda i: functions[i % 3](jets), range(24)))
    for i, result in enumerate(parallel):
        assert _close(result, serial[i % 3])


def test_dask():
    dak = pytest.importorskip("dask_awkward")
    jets = _jets()
    djets = dak.from_awkward(jets, npartitions=3)
    tau21 = contrib.NsubjettinessRatio(2, 1, AXES, MEASURE)
    sd = contrib.SoftDrop(0.0, 0.1, R0=0.8)

    lazy_tau21 = tau21(djets)
    lazy_charge = ak.sum(sd(djets).constituents.charge, axis=-1)
    (columns,) = dak.report_necessary_columns(lazy_tau21).values()
    assert columns == frozenset({"px", "py", "pz", "E"})
    (columns,) = dak.report_necessary_columns(lazy_charge).values()
    assert columns == frozenset({"px", "py", "pz", "E", "charge"})

    assert _close(lazy_tau21.compute(), tau21(jets))
    devents = dak.from_awkward(
        ak.zip({"jets": jets, "njets": ak.num(jets)}, depth_limit=1), npartitions=3
    )
    assert _close(tau21(devents).jets.compute(), tau21(jets))
    assert ak.all(
        lazy_charge.compute() == ak.sum(sd(jets).constituents.charge, axis=-1)
    )

    verbose = dataclasses.replace(sd, verbose_structure=True)
    lazy_dropped = verbose(djets)[DROPPED]
    (columns,) = dak.report_necessary_columns(lazy_dropped).values()
    assert columns == frozenset({"px", "py", "pz", "E"})
    assert lazy_dropped.compute().tolist() == verbose(jets)[DROPPED].tolist()
    assert lazy_dropped._meta.layout.form == verbose(jets)[DROPPED].layout.form
