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
