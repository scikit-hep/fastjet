import awkward as ak
import numpy as np
import pytest

import fastjet._pyjet


def test_listoffset_inclusive():
    array = ak.Array(
        [
            [
                [
                    [
                        {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                    ]
                ]
            ],
            [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                    ]
                ]
            ],
        ],
        with_name="Momentum4D",
    )
    jetdef = fastjet.JetDefinition(fastjet.antikt_algorithm, 0.6)
    cluster = fastjet._pyjet.AwkwardClusterSequence(array, jetdef)
    inclusive_jets_out = [
        [
            [
                [
                    {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                    {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
                ]
            ]
        ],
        [
            [
                [
                    {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                    {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
                ]
            ]
        ],
    ]

    assert inclusive_jets_out == cluster.inclusive_jets().to_list()
    constituent_index_out = [[[[[0], [1, 2]]]], [[[[0], [1, 2]]]]]
    assert constituent_index_out == cluster.constituent_index().to_list()


def test_bytemasked_input():
    inputs = ak.Array(
        [
            [
                [
                    [
                        {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                    ]
                ]
            ],
            [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                    ]
                ]
            ],
            [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.1},
                    ]
                ]
            ],
        ],
        with_name="Momentum4D",
    )
    inputs = inputs.mask[[True, False, True]]
    jetdef = fastjet.JetDefinition(fastjet.antikt_algorithm, 0.6)
    cluster = fastjet.ClusterSequence(inputs, jetdef)
    inclusive_jets = [
        [
            [
                [
                    {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                    {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
                ]
            ]
        ],
        None,
        [
            [
                [
                    {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                    {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
                ]
            ]
        ],
    ]
    assert inclusive_jets == cluster.inclusive_jets().to_list()
    const_idx = [[[[[0], [1, 2]]]], None, [[[[0], [1, 2]]]]]
    assert const_idx == cluster.constituent_index().to_list()


def test_regulararray_input():
    inputs = ak.Array(
        [
            [
                [
                    [
                        {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                    ]
                ]
            ],
            [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                    ]
                ]
            ],
            [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.1},
                    ]
                ]
            ],
        ],
        with_name="Momentum4D",
    )
    inputs = ak.Array(ak.contents.RegularArray(inputs.layout, 1))
    jetdef = fastjet.JetDefinition(fastjet.antikt_algorithm, 0.6)
    cluster = fastjet.ClusterSequence(inputs, jetdef)
    inclusive_jets = [
        [
            [
                [
                    [
                        {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                        {
                            "px": 64.65,
                            "py": 127.41999999999999,
                            "pz": 1086.48,
                            "E": 48.68,
                        },
                    ]
                ]
            ]
        ],
        [
            [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                        {
                            "px": 64.65,
                            "py": 127.41999999999999,
                            "pz": 1086.48,
                            "E": 48.68,
                        },
                    ]
                ]
            ]
        ],
        [
            [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                        {
                            "px": 64.65,
                            "py": 127.41999999999999,
                            "pz": 1086.48,
                            "E": 48.68,
                        },
                    ]
                ]
            ]
        ],
    ]

    assert inclusive_jets == cluster.inclusive_jets().to_list()
    const_idx = [[[[[[0], [1, 2]]]]], [[[[[0], [1, 2]]]]], [[[[[0], [1, 2]]]]]]
    assert const_idx == cluster.constituent_index().to_list()


def test_listarray_input():
    inputs = ak.Array(
        [
            [
                [
                    [
                        {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                    ]
                ]
            ],
            [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                    ]
                ]
            ],
            [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.1},
                    ]
                ]
            ],
        ],
        with_name="Momentum4D",
    )
    inputs = ak.Array(
        ak.contents.ListArray(
            ak.index.Index64([0, 1]), ak.index.Index64([1, 2]), inputs.layout
        )
    )
    jetdef = fastjet.JetDefinition(fastjet.antikt_algorithm, 0.6)
    cluster = fastjet.ClusterSequence(inputs, jetdef)
    inclusive_jets = [
        [
            [
                [
                    [
                        {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                        {
                            "px": 64.65,
                            "py": 127.41999999999999,
                            "pz": 1086.48,
                            "E": 48.68,
                        },
                    ]
                ]
            ]
        ],
        [
            [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                        {
                            "px": 64.65,
                            "py": 127.41999999999999,
                            "pz": 1086.48,
                            "E": 48.68,
                        },
                    ]
                ]
            ]
        ],
    ]

    assert inclusive_jets == cluster.inclusive_jets().to_list()
    const_idx = [[[[[[0], [1, 2]]]]], [[[[[0], [1, 2]]]]]]
    assert const_idx == cluster.constituent_index().to_list()


def test_listarray32_input():
    inputs = ak.Array(
        [
            [
                [
                    [
                        {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                    ]
                ]
            ],
            [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                    ]
                ]
            ],
            [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.1},
                    ]
                ]
            ],
        ],
        with_name="Momentum4D",
    )
    inputs = ak.Array(
        ak.contents.ListArray(
            ak.index.Index32([0, 1]), ak.index.Index32([1, 2]), inputs.layout
        )
    )
    jetdef = fastjet.JetDefinition(fastjet.antikt_algorithm, 0.6)
    cluster = fastjet.ClusterSequence(inputs, jetdef)
    inclusive_jets = [
        [
            [
                [
                    [
                        {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                        {
                            "px": 64.65,
                            "py": 127.41999999999999,
                            "pz": 1086.48,
                            "E": 48.68,
                        },
                    ]
                ]
            ]
        ],
        [
            [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                        {
                            "px": 64.65,
                            "py": 127.41999999999999,
                            "pz": 1086.48,
                            "E": 48.68,
                        },
                    ]
                ]
            ]
        ],
    ]

    assert inclusive_jets == cluster.inclusive_jets().to_list()
    const_idx = [[[[[[0], [1, 2]]]]], [[[[[0], [1, 2]]]]]]
    assert const_idx == cluster.constituent_index().to_list()


def test_listarrayU32_input():
    inputs = ak.Array(
        [
            [
                [
                    [
                        {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                    ]
                ]
            ],
            [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                    ]
                ]
            ],
            [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.1},
                    ]
                ]
            ],
        ],
        with_name="Momentum4D",
    )
    inputs = ak.Array(
        ak.contents.ListArray(
            ak.index.IndexU32([0, 1]), ak.index.IndexU32([1, 2]), inputs.layout
        )
    )
    jetdef = fastjet.JetDefinition(fastjet.antikt_algorithm, 0.6)
    cluster = fastjet.ClusterSequence(inputs, jetdef)
    inclusive_jets = [
        [
            [
                [
                    [
                        {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                        {
                            "px": 64.65,
                            "py": 127.41999999999999,
                            "pz": 1086.48,
                            "E": 48.68,
                        },
                    ]
                ]
            ]
        ],
        [
            [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                        {
                            "px": 64.65,
                            "py": 127.41999999999999,
                            "pz": 1086.48,
                            "E": 48.68,
                        },
                    ]
                ]
            ]
        ],
    ]

    assert inclusive_jets == cluster.inclusive_jets().to_list()
    const_idx = [[[[[[0], [1, 2]]]]], [[[[[0], [1, 2]]]]]]
    assert const_idx == cluster.constituent_index().to_list()


def test_indexedarray_input():
    inputs = ak.Array(
        [
            [
                [
                    [
                        {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                    ]
                ]
            ],
            [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                    ]
                ]
            ],
            [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.1},
                    ]
                ]
            ],
        ],
        with_name="Momentum4D",
    )
    inputs = ak.Array(
        ak.contents.IndexedArray(ak.index.Index64([0, 2, 1]), inputs.layout)
    )
    jetdef = fastjet.JetDefinition(fastjet.antikt_algorithm, 0.6)
    cluster = fastjet.ClusterSequence(inputs, jetdef)
    inclusive_jets = [
        [
            [
                [
                    {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                    {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
                ]
            ]
        ],
        [
            [
                [
                    {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                    {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
                ]
            ]
        ],
        [
            [
                [
                    {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                    {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
                ]
            ]
        ],
    ]

    assert inclusive_jets == cluster.inclusive_jets().to_list()
    const_idx = [[[[[0], [1, 2]]]], [[[[0], [1, 2]]]], [[[[0], [1, 2]]]]]
    assert const_idx == cluster.constituent_index().to_list()


def test_indexedarray32_input():
    inputs = ak.Array(
        [
            [
                [
                    [
                        {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                    ]
                ]
            ],
            [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                    ]
                ]
            ],
            [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.1},
                    ]
                ]
            ],
        ],
        with_name="Momentum4D",
    )
    inputs = ak.Array(
        ak.contents.IndexedArray(ak.index.Index32([0, 2, 1]), inputs.layout)
    )
    jetdef = fastjet.JetDefinition(fastjet.antikt_algorithm, 0.6)
    cluster = fastjet.ClusterSequence(inputs, jetdef)
    inclusive_jets = [
        [
            [
                [
                    {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                    {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
                ]
            ]
        ],
        [
            [
                [
                    {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                    {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
                ]
            ]
        ],
        [
            [
                [
                    {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                    {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
                ]
            ]
        ],
    ]

    assert inclusive_jets == cluster.inclusive_jets().to_list()
    const_idx = [[[[[0], [1, 2]]]], [[[[0], [1, 2]]]], [[[[0], [1, 2]]]]]
    assert const_idx == cluster.constituent_index().to_list()


def test_indexedarrayU32_input():
    inputs = ak.Array(
        [
            [
                [
                    [
                        {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                    ]
                ]
            ],
            [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                    ]
                ]
            ],
            [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.1},
                    ]
                ]
            ],
        ],
        with_name="Momentum4D",
    )
    inputs = ak.Array(
        ak.contents.IndexedArray(ak.index.IndexU32([0, 2, 1]), inputs.layout)
    )
    jetdef = fastjet.JetDefinition(fastjet.antikt_algorithm, 0.6)
    cluster = fastjet.ClusterSequence(inputs, jetdef)
    inclusive_jets = [
        [
            [
                [
                    {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                    {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
                ]
            ]
        ],
        [
            [
                [
                    {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                    {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
                ]
            ]
        ],
        [
            [
                [
                    {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                    {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
                ]
            ]
        ],
    ]

    assert inclusive_jets == cluster.inclusive_jets().to_list()
    const_idx = [[[[[0], [1, 2]]]], [[[[0], [1, 2]]]], [[[[0], [1, 2]]]]]
    assert const_idx == cluster.constituent_index().to_list()


def test_indexedoptionarray32_input():
    inputs = ak.Array(
        [
            [
                [
                    [
                        {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                    ]
                ]
            ],
            [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                    ]
                ]
            ],
            [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.1},
                    ]
                ]
            ],
        ],
        with_name="Momentum4D",
    )
    inputs = ak.Array(
        ak.contents.IndexedOptionArray(ak.index.Index32([0, -2, 1]), inputs.layout)
    )
    jetdef = fastjet.JetDefinition(fastjet.antikt_algorithm, 0.6)
    cluster = fastjet.ClusterSequence(inputs, jetdef)
    inclusive_jets = [
        [
            [
                [
                    {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                    {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
                ]
            ]
        ],
        None,
        [
            [
                [
                    {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                    {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
                ]
            ]
        ],
    ]
    assert inclusive_jets == cluster.inclusive_jets().to_list()
    const_idx = [[[[[0], [1, 2]]]], None, [[[[0], [1, 2]]]]]
    assert const_idx == cluster.constituent_index().to_list()


def test_indexedoptionarray64_input():
    inputs = ak.Array(
        [
            [
                [
                    [
                        {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                    ]
                ]
            ],
            [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                    ]
                ]
            ],
            [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.1},
                    ]
                ]
            ],
        ],
        with_name="Momentum4D",
    )
    inputs = ak.Array(
        ak.contents.IndexedOptionArray(ak.index.Index64([0, -2, 1]), inputs.layout)
    )
    jetdef = fastjet.JetDefinition(fastjet.antikt_algorithm, 0.6)
    cluster = fastjet.ClusterSequence(inputs, jetdef)
    inclusive_jets = [
        [
            [
                [
                    {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                    {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
                ]
            ]
        ],
        None,
        [
            [
                [
                    {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                    {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
                ]
            ]
        ],
    ]
    assert inclusive_jets == cluster.inclusive_jets().to_list()
    const_idx = [[[[[0], [1, 2]]]], None, [[[[0], [1, 2]]]]]
    assert const_idx == cluster.constituent_index().to_list()


def test_unmaskedarray_input():
    inputs = ak.Array(
        [
            [
                [
                    [
                        {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                    ]
                ]
            ],
            [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                    ]
                ]
            ],
            [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.1},
                    ]
                ]
            ],
        ],
        with_name="Momentum4D",
    )
    inputs = ak.Array(ak.contents.UnmaskedArray(inputs.layout))
    jetdef = fastjet.JetDefinition(fastjet.antikt_algorithm, 0.6)
    cluster = fastjet.ClusterSequence(inputs, jetdef)
    inclusive_jets = [
        [
            [
                [
                    {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                    {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
                ]
            ]
        ],
        [
            [
                [
                    {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                    {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
                ]
            ]
        ],
        [
            [
                [
                    {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                    {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
                ]
            ]
        ],
    ]
    assert inclusive_jets == cluster.inclusive_jets().to_list()
    const_idx = [[[[[0], [1, 2]]]], [[[[0], [1, 2]]]], [[[[0], [1, 2]]]]]
    assert const_idx == cluster.constituent_index().to_list()


def test_virtualarray_input_NOT_REALLY():
    def generate():
        inclusive_jets = ak.Array(
            [
                [
                    [
                        [
                            {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                            {
                                "px": 32.2,
                                "py": 64.21,
                                "pz": 543.34,
                                "E": 24.12,
                                "ex": 0.35,
                            },
                            {
                                "px": 32.45,
                                "py": 63.21,
                                "pz": 543.14,
                                "E": 24.56,
                                "ex": 0.0,
                            },
                        ]
                    ]
                ],
                [
                    [
                        [
                            {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                            {
                                "px": 32.2,
                                "py": 64.21,
                                "pz": 543.34,
                                "E": 24.12,
                                "ex": 0.35,
                            },
                            {
                                "px": 32.45,
                                "py": 63.21,
                                "pz": 543.14,
                                "E": 24.56,
                                "ex": 0.0,
                            },
                        ]
                    ]
                ],
                [
                    [
                        [
                            {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                            {
                                "px": 32.2,
                                "py": 64.21,
                                "pz": 543.34,
                                "E": 24.12,
                                "ex": 0.35,
                            },
                            {
                                "px": 32.45,
                                "py": 63.21,
                                "pz": 543.14,
                                "E": 24.56,
                                "ex": 0.1,
                            },
                        ]
                    ]
                ],
            ],
            with_name="Momentum4D",
        )
        inclusive_jets = inclusive_jets.mask[[True, False, True]]
        return inclusive_jets

    inputs = generate()
    jetdef = fastjet.JetDefinition(fastjet.antikt_algorithm, 0.6)
    cluster = fastjet.ClusterSequence(inputs, jetdef)
    inclusive_jets = [
        [
            [
                [
                    {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                    {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
                ]
            ]
        ],
        None,
        [
            [
                [
                    {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                    {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
                ]
            ]
        ],
    ]
    assert inclusive_jets == cluster.inclusive_jets().to_list()
    const_idx = [[[[[0], [1, 2]]]], None, [[[[0], [1, 2]]]]]
    assert const_idx == cluster.constituent_index().to_list()


def test_indexed_subtree_input():
    inputs = ak.Array(
        [
            [
                {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
            ],
            [
                {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
            ],
            [
                {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.1},
            ],
        ],
        with_name="Momentum4D",
    )
    out = ak.Array(
        ak.contents.RecordArray(
            [
                ak.contents.NumpyArray(np.asarray(ak.Array(inputs.layout.content).px)),
                ak.contents.NumpyArray(np.asarray(ak.Array(inputs.layout.content).py)),
                ak.contents.NumpyArray(np.asarray(ak.Array(inputs.layout.content).pz)),
                ak.contents.NumpyArray(np.asarray(ak.Array(inputs.layout.content).E)),
            ],
            ["px", "py", "pz", "E"],
        )
    )
    out = ak.Array(
        ak.contents.IndexedArray(
            ak.index.Index64([7, 2, 3, 1, 0, 5, 4, 6, 8]), out.layout
        )
    )
    out = ak.Array(ak.contents.ListOffsetArray(inputs.layout.offsets, out.layout))
    out = ak.Array(
        ak.contents.ListOffsetArray(ak.index.Index64([0, 1, 2, 3]), out.layout)
    )
    out = ak.Array(
        ak.contents.ListOffsetArray(ak.index.Index64([0, 1, 2, 3]), out.layout)
    )
    out = ak.Array(
        ak.contents.ListOffsetArray(ak.index.Index64([0, 1, 2, 3]), out.layout)
    )
    jetdef = fastjet.JetDefinition(fastjet.antikt_algorithm, 0.6)
    cluster = fastjet.ClusterSequence(out, jetdef)
    inclusive_jets = [
        [
            [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                        {
                            "px": 64.65,
                            "py": 127.41999999999999,
                            "pz": 1086.48,
                            "E": 48.68,
                        },
                    ]
                ]
            ]
        ],
        [
            [
                [
                    [
                        {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                        {
                            "px": 64.65,
                            "py": 127.41999999999999,
                            "pz": 1086.48,
                            "E": 48.68,
                        },
                    ]
                ]
            ]
        ],
        [
            [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                        {
                            "px": 64.65,
                            "py": 127.41999999999999,
                            "pz": 1086.48,
                            "E": 48.68,
                        },
                    ]
                ]
            ]
        ],
    ]
    assert inclusive_jets == cluster.inclusive_jets().to_list()
    const_idx = [[[[[[2], [0, 1]]]]], [[[[[1], [0, 2]]]]], [[[[[1], [0, 2]]]]]]
    assert const_idx == cluster.constituent_index().to_list()


def test_union_8_64_input():
    inputs = ak.Array(
        [
            [
                [
                    {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                    {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                    {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                ]
            ],
            [
                [
                    {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                    {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                    {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                ]
            ],
            [
                [
                    {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                    {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                    {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.1},
                ]
            ],
        ],
        with_name="Momentum4D",
    )
    input2 = ak.Array(
        [
            [
                [
                    [
                        {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                    ]
                ]
            ],
            [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                    ]
                ]
            ],
            [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.1},
                    ]
                ]
            ],
        ],
        with_name="Momentum4D",
    )
    out = ak.concatenate((input2, inputs), axis=0)
    jetdef = fastjet.JetDefinition(fastjet.antikt_algorithm, 0.6)
    cluster = fastjet.ClusterSequence(out, jetdef)
    inclusive_jets = [
        [
            [
                [
                    {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                    {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
                ]
            ]
        ],
        [
            [
                [
                    {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                    {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
                ]
            ]
        ],
        [
            [
                [
                    {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                    {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
                ]
            ]
        ],
        [
            [
                {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
            ]
        ],
        [
            [
                {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
            ]
        ],
        [
            [
                {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
            ]
        ],
    ]
    assert inclusive_jets == cluster.inclusive_jets().to_list()
    const_idx = [
        [[[[0], [1, 2]]]],
        [[[[0], [1, 2]]]],
        [[[[0], [1, 2]]]],
        [[[0], [1, 2]]],
        [[[0], [1, 2]]],
        [[[0], [1, 2]]],
    ]
    assert const_idx == cluster.constituent_index().to_list()


def test_partitioned_input_NOT_REALLY():
    inputs = ak.Array(
        [
            [
                [
                    {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                    {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                    {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                ]
            ],
            [
                [
                    {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                    {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                    {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                ]
            ],
            [
                [
                    {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                    {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                    {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.1},
                ]
            ],
        ],
        with_name="Momentum4D",
    )
    input2 = ak.Array(
        [
            [
                [
                    [
                        {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                    ]
                ]
            ],
            [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                    ]
                ]
            ],
            [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.1},
                    ]
                ]
            ],
        ],
        with_name="Momentum4D",
    )
    out = ak.concatenate((input2, inputs), axis=0, highlevel=True)
    jetdef = fastjet.JetDefinition(fastjet.antikt_algorithm, 0.6)
    cluster = fastjet.ClusterSequence(out, jetdef)
    inclusive_jets = [
        [
            [
                [
                    {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                    {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
                ]
            ]
        ],
        [
            [
                [
                    {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                    {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
                ]
            ]
        ],
        [
            [
                [
                    {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                    {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
                ]
            ]
        ],
        [
            [
                {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
            ]
        ],
        [
            [
                {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
            ]
        ],
        [
            [
                {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
            ]
        ],
    ]
    assert inclusive_jets == cluster.inclusive_jets().to_list()
    const_idx = [
        [[[[0], [1, 2]]]],
        [[[[0], [1, 2]]]],
        [[[[0], [1, 2]]]],
        [[[0], [1, 2]]],
        [[[0], [1, 2]]],
        [[[0], [1, 2]]],
    ]
    assert const_idx == cluster.constituent_index().to_list()


def test_record_input():
    inputs = ak.Array(
        [
            [
                [
                    {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                    {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                    {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                ]
            ],
            [
                [
                    {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                    {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                    {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                ]
            ],
            [
                [
                    {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                    {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                    {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.1},
                ]
            ],
        ],
        with_name="Momentum4D",
    )
    input2 = ak.Array(
        [
            [
                [
                    [
                        {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                    ]
                ]
            ],
            [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                    ]
                ]
            ],
            [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.1},
                    ]
                ]
            ],
        ],
        with_name="Momentum4D",
    )
    out = ak.zip({"a": inputs, "b": input2}, depth_limit=1)
    jetdef = fastjet.JetDefinition(fastjet.antikt_algorithm, 0.6)
    cluster = fastjet.ClusterSequence(out, jetdef)
    inclusive_jets = [
        {
            "a": [
                [
                    {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                    {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
                ]
            ],
            "b": [
                [
                    [
                        {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                        {
                            "px": 64.65,
                            "py": 127.41999999999999,
                            "pz": 1086.48,
                            "E": 48.68,
                        },
                    ]
                ]
            ],
        },
        {
            "a": [
                [
                    {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                    {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
                ]
            ],
            "b": [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                        {
                            "px": 64.65,
                            "py": 127.41999999999999,
                            "pz": 1086.48,
                            "E": 48.68,
                        },
                    ]
                ]
            ],
        },
        {
            "a": [
                [
                    {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                    {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
                ]
            ],
            "b": [
                [
                    [
                        {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 2.5},
                        {
                            "px": 64.65,
                            "py": 127.41999999999999,
                            "pz": 1086.48,
                            "E": 48.68,
                        },
                    ]
                ]
            ],
        },
    ]

    assert inclusive_jets == cluster.inclusive_jets().to_list()
    const_idx = [
        {"a": [[[0], [1, 2]]], "b": [[[[0], [1, 2]]]]},
        {"a": [[[0], [1, 2]]], "b": [[[[0], [1, 2]]]]},
        {"a": [[[0], [1, 2]]], "b": [[[[0], [1, 2]]]]},
    ]

    assert const_idx == cluster.constituent_index().to_list()


def _flat_collections():
    a = ak.Array(
        [
            [
                {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 9.5},
                {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 600.0},
                {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 601.0},
            ],
            [{"px": -3.0, "py": 2.0, "pz": 1.0, "E": 8.0}],
        ],
        with_name="Momentum4D",
    )
    b = ak.Array(
        [
            [{"px": 40.0, "py": 2.0, "pz": 10.0, "E": 42.0}],
            [
                {"px": 5.0, "py": 5.0, "pz": 5.0, "E": 10.0},
                {"px": -20.0, "py": 1.0, "pz": 3.0, "E": 25.0},
            ],
        ],
        with_name="Momentum4D",
    )
    return a, b


@pytest.mark.parametrize(
    ("method", "args"),
    [
        ("inclusive_jets", ()),
        ("jets", ()),
        ("constituents", ()),
        ("constituent_index", ()),
        ("exclusive_jets", (1,)),
        ("exclusive_jets_constituent_index", (1,)),
        ("n_particles", ()),
    ],
)
def test_record_of_flat_collections(method, args):
    a, b = _flat_collections()
    jetdef = fastjet.JetDefinition(fastjet.antikt_algorithm, 0.6)
    cluster = fastjet.ClusterSequence(ak.zip({"a": a, "b": b}, depth_limit=1), jetdef)
    result = getattr(cluster, method)(*args)

    assert result.fields == ["a", "b"]
    for name, collection in [("a", a), ("b", b)]:
        alone = fastjet.ClusterSequence(collection, jetdef)
        assert result[name].to_list() == getattr(alone, method)(*args).to_list()


@pytest.mark.parametrize("index", [slice(None), [1, 0]], ids=["plain", "reordered"])
@pytest.mark.parametrize("method", ["get_parents", "has_parents", "has_child"])
def test_record_of_flat_collections_query(method, index):
    a, b = _flat_collections()
    data = ak.zip({"a": a, "b": b}, depth_limit=1)[index]
    jetdef = fastjet.JetDefinition(fastjet.antikt_algorithm, 0.6)
    cluster = fastjet.ClusterSequence(data, jetdef)
    alone = {
        name: fastjet.ClusterSequence(ak.to_packed(data[name]), jetdef)
        for name in data.fields
    }
    # one jet per event and per collection, still carrying the index of the slice
    query = {name: seq.inclusive_jets()[:, 0] for name, seq in alone.items()}
    result = getattr(cluster, method)(ak.zip(query, depth_limit=1))

    assert result.fields == ["a", "b"]
    for name, seq in alone.items():
        expected = getattr(seq, method)(ak.to_packed(query[name]))
        assert result[name].to_list() == expected.to_list()


@pytest.mark.parametrize(
    "rearrange",
    [
        lambda x: x[1:],
        lambda x: x[[2, 0, 1]],
        lambda x: x[[True, False, True]],
        lambda x: ak.mask(x, [True, False, True]),
    ],
    ids=["sliced", "reordered", "filtered", "masked"],
)
@pytest.mark.parametrize("method", ["get_parents", "has_parents"])
def test_query_of_rearranged_general_event(method, rearrange):
    def p(px):
        return {"px": px, "py": 2.0, "pz": 1.0, "E": 100.0}

    data = rearrange(
        ak.Array(
            [
                [[p(1.0), p(1.1)], [p(-3.0)]],
                [[p(5.0), p(5.2)]],
                [[p(7.0)], [p(-8.0), p(-8.1)]],
            ],
            with_name="Momentum4D",
        )
    )
    jetdef = fastjet.JetDefinition(fastjet.antikt_algorithm, 0.6)
    cluster = fastjet.ClusterSequence(data, jetdef)
    # the same values with nothing left over from the slicing
    fresh = fastjet.ClusterSequence(
        ak.Array(data.to_list(), with_name="Momentum4D"), jetdef
    )
    jets = fresh.inclusive_jets().to_list()
    result = getattr(cluster, method)(cluster.inclusive_jets()[..., 0])

    expected = getattr(fresh, method)(ak.to_packed(fresh.inclusive_jets()[..., 0]))
    assert result.to_list() == expected.to_list()
    assert cluster.inclusive_jets().to_list() == jets


def test_query_not_matching_the_data():
    a, b = _flat_collections()
    jetdef = fastjet.JetDefinition(fastjet.antikt_algorithm, 0.6)
    cluster = fastjet.ClusterSequence(ak.zip({"a": a, "b": b}, depth_limit=1), jetdef)
    jet = fastjet.ClusterSequence(a, jetdef).inclusive_jets()[:, 0]

    with pytest.raises(ValueError, match="does not match"):
        cluster.has_parents(ak.zip({"a": jet, "c": jet}, depth_limit=1))
    with pytest.raises(ValueError, match="one particle for each"):
        cluster.has_parents(ak.zip({"a": jet[:1], "b": jet[:1]}, depth_limit=1))


def test_query_missing_where_the_data_is_not():
    def p(px):
        return {"px": px, "py": 2.0, "pz": 1.0, "E": 100.0}

    events = ak.Array(
        [[[p(1.0), p(1.1)]], [[p(5.0)]], [[p(-7.0), p(7.0)]]], with_name="Momentum4D"
    )
    jetdef = fastjet.JetDefinition(fastjet.antikt_algorithm, 0.6)
    cluster = fastjet.ClusterSequence(ak.mask(events, [True, False, True]), jetdef)
    jets = fastjet.ClusterSequence(events, jetdef).inclusive_jets()[..., 0]

    with pytest.raises(ValueError, match="missing values"):
        cluster.get_parents(ak.mask(jets, [False, True, True]))

    kept = events[[0, 2]]
    alone = fastjet.ClusterSequence(kept, jetdef)
    expected = alone.get_parents(ak.to_packed(alone.inclusive_jets()[..., 0]))
    result = cluster.get_parents(ak.mask(jets, [True, False, True]))
    assert result[[0, 2]].to_list() == expected.to_list()
    assert result[1] is None


def test_record_with_non_collection_fields():
    a, b = _flat_collections()
    data = ak.zip(
        {
            "met": ak.Array([1.0, 2.0]),
            "a": a,
            "weights": ak.Array([[1.0, 2.0], []]),
            "b": b,
        },
        depth_limit=1,
    )
    jetdef = fastjet.JetDefinition(fastjet.antikt_algorithm, 0.6)
    result = fastjet.ClusterSequence(data, jetdef).inclusive_jets()

    assert result.fields == data.fields
    for name, collection in [("a", a), ("b", b)]:
        alone = fastjet.ClusterSequence(collection, jetdef)
        assert result[name].to_list() == alone.inclusive_jets().to_list()
    for name in ["met", "weights"]:
        assert result[name].to_list() == data[name].to_list()


def test_union_of_collections():
    a, b = _flat_collections()
    nested = ak.unflatten(b, ak.num(b), axis=1)
    data = ak.concatenate([a, nested], axis=0)
    assert data.layout.is_union
    jetdef = fastjet.JetDefinition(fastjet.antikt_algorithm, 0.6)
    cluster = fastjet.ClusterSequence(data, jetdef)
    result = cluster.inclusive_jets()

    expected = [
        jets
        for collection in [a, nested]
        for jets in fastjet.ClusterSequence(collection, jetdef)
        .inclusive_jets()
        .to_list()
    ]
    assert result.to_list() == expected

    alone = [fastjet.ClusterSequence(c, jetdef) for c in [a, nested]]
    queries = [alone[0].inclusive_jets()[:, 0], alone[1].inclusive_jets()[:, :, 0]]
    expected = [
        x for seq, q in zip(alone, queries) for x in seq.has_parents(q).to_list()
    ]
    assert cluster.has_parents(ak.concatenate(queries)).to_list() == expected


@pytest.mark.parametrize(
    "data",
    [
        ak.zip({"weights": ak.Array([[[1.0]]])}, depth_limit=1),
        ak.mask(
            ak.Array(
                [[[{"px": 1.0, "py": 2.0, "pz": 1.0, "E": 9.0}]]],
                with_name="Momentum4D",
            ),
            ak.Array([[[True]]]),
        ),
    ],
    ids=["no-particles", "missing-particles"],
)
def test_no_collection_in_input(data):
    jetdef = fastjet.JetDefinition(fastjet.antikt_algorithm, 0.6)
    with pytest.raises(TypeError, match="none of them missing"):
        fastjet.ClusterSequence(data, jetdef)


def test_func_call__input():
    inputs = ak.Array(
        [
            [
                [
                    [
                        {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                    ]
                ]
            ],
            [
                [
                    [
                        {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                    ]
                ]
            ],
            [
                [
                    [
                        {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.1},
                    ]
                ]
            ],
        ],
        with_name="Momentum4D",
    )
    input2 = ak.Array(
        [
            [
                [
                    [
                        {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                    ]
                ]
            ],
            [
                [
                    [
                        {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.0},
                    ]
                ]
            ],
            [
                [
                    [
                        {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12, "ex": 0.35},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56, "ex": 0.1},
                    ]
                ]
            ],
        ],
        with_name="Momentum4D",
    )
    array1 = ak.Array(
        [
            [
                [
                    {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                    {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
                    {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                ]
            ]
        ]
    )
    array2 = ak.Array(
        [
            [
                [
                    {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
                    {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 2.5, "ex": 0.78},
                    {"px": 64.65, "py": 127.41999999999999, "pz": 1086.48, "E": 48.68},
                ]
            ]
        ]
    )
    inn = ak.zip({"a": array1, "b": array2}, depth_limit=1)
    out = ak.zip({"a": inputs, "b": input2}, depth_limit=1)
    jetdef = fastjet.JetDefinition(fastjet.antikt_algorithm, 0.6)
    cluster = fastjet.ClusterSequence(out, jetdef)
    get_parents = [
        {
            "a": [
                [
                    [],
                    [
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56},
                    ],
                    [],
                ]
            ],
            "b": [
                [
                    [
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56},
                    ],
                    [],
                    [
                        {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 24.12},
                        {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 24.56},
                    ],
                ]
            ],
        }
    ]
    assert get_parents == cluster.get_parents(inn).to_list()


def test_record_input_softdrop_grooming():
    a = ak.Array(
        [
            [
                [
                    {"px": 1.2, "py": 3.2, "pz": 5.4, "E": 9.5},
                    {"px": 32.2, "py": 64.21, "pz": 543.34, "E": 600.12},
                    {"px": 32.45, "py": 63.21, "pz": 543.14, "E": 599.56},
                ]
            ],
            [
                [
                    {"px": 11.2, "py": 3.2, "pz": 5.4, "E": 12.5},
                    {"px": 30.2, "py": 60.21, "pz": 500.34, "E": 550.12},
                ]
            ],
        ],
        with_name="Momentum4D",
    )
    b = ak.Array(
        [
            [
                [
                    {"px": 40.0, "py": 2.0, "pz": 10.0, "E": 42.0},
                    {"px": 35.0, "py": 15.0, "pz": 8.0, "E": 40.0},
                ],
                [
                    {"px": -20.0, "py": -30.0, "pz": 50.0, "E": 62.0},
                    {"px": -2.0, "py": -1.0, "pz": 3.0, "E": 4.0},
                    {"px": -25.0, "py": -28.0, "pz": 55.0, "E": 67.0},
                ],
            ],
            [[{"px": 5.0, "py": 50.0, "pz": -20.0, "E": 55.0}]],
        ],
        with_name="Momentum4D",
    )
    data = ak.zip({"a": a, "b": b}, depth_limit=1)
    jetdef = fastjet.JetDefinition(fastjet.cambridge_algorithm, 0.8)
    result = fastjet.ClusterSequence(data, jetdef).exclusive_jets_softdrop_grooming()

    for name, level in (("a", a), ("b", b)):
        alone = fastjet.ClusterSequence(level, jetdef)
        assert result[name].to_list() == (
            alone.exclusive_jets_softdrop_grooming().to_list()
        )
