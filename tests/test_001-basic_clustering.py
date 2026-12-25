import pickle

import awkward as ak
import numpy as np  # noqa: F401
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


def test_jet_definition_parameter_counts():
    ee = fastjet.JetDefinition(
        fastjet.ee_kt_algorithm, fastjet.pt_scheme, fastjet.N2Plain
    )
    assert (ee.recombination_scheme(), ee.strategy()) == (
        fastjet.pt_scheme,
        fastjet.N2Plain,
    )
    genkt = fastjet.JetDefinition(fastjet.genkt_algorithm, 0.4, -1, fastjet.pt_scheme)
    assert (genkt.R(), genkt.extra_param(), genkt.recombination_scheme()) == (
        0.4,
        -1.0,
        fastjet.pt_scheme,
    )
    with pytest.raises(TypeError, match="xtra_param_in"):
        fastjet.JetDefinition(fastjet.genkt_algorithm, 0.4)
    with pytest.raises(TypeError, match="multiple values"):
        fastjet.JetDefinition(fastjet.antikt_algorithm, 0.4, R_in=0.5)
