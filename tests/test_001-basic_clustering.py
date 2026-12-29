import pickle
import warnings

import awkward as ak
import numpy as np
import pytest

import fastjet._pyjet

vector = pytest.importorskip("vector")


def test_multi():
    array = ak.Array(
        [
            [
                {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
            ],
            [
                {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
            ],
        ]
    )
    jetdef = fastjet.JetDefinition(fastjet.antikt_algorithm, 0.6)
    cluster = fastjet._pyjet.AwkwardClusterSequence(array, jetdef)
    inclusive_jets_out = [
        [
            {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5},
            {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
        ],
        [
            {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5},
            {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
        ],
    ]
    assert inclusive_jets_out == cluster.inclusive_jets().to_list()
    constituents_output = [
        [
            [{"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78}],
            [
                {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
            ],
        ],
        [
            [{"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78}],
            [
                {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
            ],
        ],
    ]
    assert cluster.constituents().to_list() == constituents_output
    constituent_index_out = [[[0], [1, 2]], [[0], [1, 2]]]
    assert constituent_index_out == cluster.constituent_index().to_list()


def test_single():
    array = ak.Array(
        [
            {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
            {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
            {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
        ]
    )
    jetdef = fastjet.JetDefinition(fastjet.antikt_algorithm, 0.6)
    cluster = fastjet._pyjet.AwkwardClusterSequence(array, jetdef)
    inclusive_jets_out = [
        {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5},
        {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
    ]

    assert inclusive_jets_out == cluster.inclusive_jets().to_list()
    constituent_output = [
        [{"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5}],
        [
            {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12},
            {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56},
        ],
    ]
    assert constituent_output == cluster.constituents().to_list()
    constituent_index_output = [[0], [1, 2]]
    assert constituent_index_output == cluster.constituent_index().to_list()


@pytest.mark.parametrize("strategy", ["N2LazyAdaptive", "BestFJ35"])
def test_fastjet_36_strategies(strategy):
    rng = np.random.default_rng(1)
    px, py, pz = rng.normal(0, 10, (3, 300))
    E = np.sqrt(px**2 + py**2 + pz**2) + 0.1
    array = ak.Array([{"px": px, "py": py, "pz": pz, "E": E}])
    array = ak.zip({f: array[f] for f in ("px", "py", "pz", "E")})

    def jets(strat):
        jetdef = fastjet.JetDefinition(
            fastjet.antikt_algorithm, 0.4, fastjet.E_scheme, strat, 1
        )
        assert jetdef.strategy() == strat
        return fastjet.ClusterSequence(array, jetdef).inclusive_jets().to_list()

    assert jets(getattr(fastjet, strategy)) == jets(fastjet.N2Plain)


@pytest.mark.parametrize(
    ("scheme", "strategy"),
    [
        (fastjet.E_scheme, fastjet.N2Tiled),
        (fastjet.pt_scheme, fastjet.N2Plain),
        (fastjet.WTA_pt_scheme, fastjet.NlnN),
    ],
)
def test_jet_definition_keeps_scheme_and_strategy(scheme, strategy):
    for jetdef in (
        fastjet.JetDefinition(fastjet.antikt_algorithm, 0.4, scheme, strategy),
        fastjet.JetDefinition(
            fastjet.antikt_algorithm,
            R_in=0.4,
            recomb_scheme_in=scheme,
            strategy_in=strategy,
        ),
    ):
        for jd in (jetdef, pickle.loads(pickle.dumps(jetdef))):
            assert (jd.R(), jd.recombination_scheme(), jd.strategy()) == (
                0.4,
                scheme,
                strategy,
            )


def _spec(jetdef):
    return (
        jetdef.R(),
        jetdef.extra_param(),
        jetdef.recombination_scheme(),
        jetdef.strategy(),
    )


def test_jet_definition_parameter_counts():
    pt, plain = fastjet.pt_scheme, fastjet.N2Plain
    ee = fastjet.JetDefinition(fastjet.ee_kt_algorithm, pt, plain)
    assert _spec(ee)[2:] == (pt, plain)
    genkt = fastjet.JetDefinition(fastjet.genkt_algorithm, 0.4, -1.0, pt, plain)
    assert _spec(genkt) == (0.4, -1.0, pt, plain)
    genkt = fastjet.JetDefinition(fastjet.genkt_algorithm, 0.4, xtra_param_in=-1)
    assert _spec(genkt) == (0.4, -1.0, fastjet.E_scheme, fastjet.Best)


@pytest.mark.parametrize(
    ("algorithm", "n"),
    [
        (fastjet.antikt_algorithm, 1),
        (fastjet.genkt_algorithm, 2),
        (fastjet.ee_genkt_algorithm, 2),
    ],
)
def test_jet_definition_full_form(algorithm, n):
    jetdef = fastjet.JetDefinition(
        algorithm, 0.4, fastjet.pt_scheme, fastjet.N2Plain, n
    )
    assert _spec(jetdef) == (0.4, 0.0, fastjet.pt_scheme, fastjet.N2Plain)


@pytest.mark.parametrize(
    ("args", "kwargs", "match"),
    [
        ((None,), {}, "None"),
        ((fastjet.ee_kt_algorithm, None), {}, "None"),
        ((fastjet.antikt_algorithm, "0.4"), {}, "R_in should be a real number"),
        ((fastjet.antikt_algorithm, 0.4), {"R_in": 0.5}, "multiple values"),
        ((fastjet.genkt_algorithm, 0.4), {}, "missing.*xtra_param_in"),
        ((fastjet.genkt_algorithm, 0.4, fastjet.E_scheme), {}, "xtra_param_in"),
        ((fastjet.genkt_algorithm, 0.4, fastjet.E_scheme, -1.0), {}, "xtra_param_in"),
        ((fastjet.genkt_algorithm, 0.4, -1.0, 1.0), {}, "recomb_scheme_in"),
        ((fastjet.genkt_algorithm, 0.4, -1.0, 1, 1.0), {}, "strategy_in"),
        (
            (fastjet.antikt_algorithm, 0.4, fastjet.N2Tiled, fastjet.E_scheme),
            {},
            "recomb_scheme_in should be",
        ),
        (
            (fastjet.antikt_algorithm, 0.4, fastjet.Best, fastjet.WTA_pt_scheme),
            {},
            "strategy_in should be",
        ),
    ],
)
def test_jet_definition_rejects(args, kwargs, match):
    with pytest.raises(TypeError, match=match):
        fastjet.JetDefinition(*args, **kwargs)


def test_jet_definition_warns_when_the_order_is_ambiguous():
    antikt, best, scheme = fastjet.antikt_algorithm, fastjet.Best, fastjet.E_scheme
    with pytest.warns(UserWarning, match="other way round"):
        jetdef = fastjet.JetDefinition(antikt, 0.4, scheme, best)
    assert _spec(jetdef)[2:] == (scheme, best)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        pickle.loads(pickle.dumps(jetdef))
        fastjet.JetDefinition(antikt, 0.4, recomb_scheme_in=scheme, strategy_in=best)
        fastjet.JetDefinition(antikt, 0.4, fastjet.WTA_pt_scheme, best)


@pytest.mark.parametrize(
    ("strategy", "scheme"),
    [(fastjet.Best, fastjet.E_scheme), (fastjet.N2Tiled, fastjet.WTA_pt_scheme)],
)
def test_jet_definition_loads_pickles_from_earlier_releases(strategy, scheme):
    # what 3.5.3.0 stores for JetDefinition(antikt_algorithm, 0.4, strategy, scheme)
    state = {"args": (fastjet.antikt_algorithm, 0.4, strategy, scheme), "kwargs": {}}
    jetdef = fastjet.JetDefinition.__new__(fastjet.JetDefinition)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        jetdef.__setstate__(state)
    assert _spec(jetdef) == (0.4, 0.0, scheme, strategy)


def test_jet_definition_ignores_a_radius_for_ee_kt():
    with pytest.warns(DeprecationWarning, match="R_in"):
        ee = fastjet.JetDefinition(fastjet.ee_kt_algorithm, R_in=1.0)
    assert ee.jet_algorithm() == fastjet.ee_kt_algorithm


def test_jet_definition_ignores_a_radius_for_plugins():
    plugin = fastjet.PruningPlugin(
        fastjet.JetDefinition(fastjet.cambridge_algorithm, 0.8), 0.1, 0.5
    )
    try:
        fastjet.JetDefinitionNoCast(plugin)
    except TypeError:
        pytest.skip("this SWIG version does not know PruningPlugin is a Plugin")
    with pytest.warns(DeprecationWarning, match="R_in"):
        pruning = fastjet.JetDefinition(plugin, R_in=0.4)
    assert (pruning.R(), pruning.strategy()) == (0.8, fastjet.plugin_strategy)


def test_jet_definition_takes_a_recombiner():
    recombiner = fastjet.JetDefinition(
        fastjet.antikt_algorithm, 0.4, fastjet.pt_scheme
    ).recombiner()
    for args in (
        (fastjet.antikt_algorithm, 0.4),
        (fastjet.genkt_algorithm, 0.4, -1.0),
        (fastjet.ee_kt_algorithm,),
    ):
        jetdef = fastjet.JetDefinition(*args, recombiner, fastjet.N2Plain)
        assert _spec(jetdef)[2:] == (fastjet.external_scheme, fastjet.N2Plain)
