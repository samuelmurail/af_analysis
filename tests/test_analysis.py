#!/usr/bin/env python3
# coding: utf-8

import glob
import os
import json
import shutil
import numpy as np
import pandas as pd
import pytest

import af_analysis
from af_analysis import analysis
from .data_files import TEST_FILE_PATH


def test_cf_1_5_5_relax():
    data_path = os.path.join(TEST_FILE_PATH, "beta_amyloid_dimer_cf_1.5.5")

    my_data = af_analysis.Data(data_path)

    assert my_data.format == "colabfold_1.5"
    assert len(my_data.df) == 40
    # print(my_data.df.columns)
    assert (
        my_data.df.columns
        == np.array(
            [
                "query",
                "seed",
                "model",
                "weight",
                "recycle",
                "pLDDT",
                "pTM",
                "ipTM",
                "ranking_confidence",
                "format",
                "pdb",
                "relaxed_pdb",
                "data_file",
            ]
        )
    ).all()

    query = my_data.df.iloc[0]["query"]

    assert my_data.chain_length[query] == [42, 42]
    assert my_data.chains[query] == ["A", "B"]

    # There should be only 5 relaxed structures

    relaxed_num = sum(my_data.df["relaxed_pdb"].notna())

    assert relaxed_num == 5
    assert list(my_data.df["recycle"]) == [
        9,
        16,
        3,
        5,
        5,
        14,
        15,
        15,
        48,
        12,
        7,
        14,
        7,
        8,
        9,
        4,
        18,
        6,
        10,
        8,
        11,
        14,
        7,
        11,
        9,
        11,
        7,
        7,
        19,
        9,
        30,
        7,
        5,
        9,
        7,
        12,
        7,
        6,
        6,
        6,
    ]

    assert list(my_data.df["ipTM"]) == [
        0.0812,
        0.0685,
        0.161,
        0.158,
        0.541,
        0.117,
        0.0698,
        0.239,
        0.0648,
        0.331,
        0.0789,
        0.0815,
        0.145,
        0.306,
        0.604,
        0.0997,
        0.0662,
        0.143,
        0.219,
        0.589,
        0.0794,
        0.0684,
        0.15,
        0.299,
        0.559,
        0.0797,
        0.0662,
        0.147,
        0.0609,
        0.318,
        0.0964,
        0.0683,
        0.151,
        0.274,
        0.584,
        0.0776,
        0.0693,
        0.14,
        0.199,
        0.598,
    ]

    analysis.pdockq(my_data)
    # print([round(i, 4) for i in my_data.df["pdockq"]])
    expected_pdockq = [
        0.0332,
        0.0205,
        0.03,
        0.0297,
        0.1209,
        0.0285,
        0.0225,
        0.0485,
        0.0198,
        0.0715,
        0.0332,
        0.0238,
        0.0276,
        0.0558,
        0.1383,
        0.0242,
        0.0211,
        0.0252,
        0.0419,
        0.1415,
        0.0295,
        0.0212,
        0.0285,
        0.0524,
        0.137,
        0.0291,
        0.0204,
        0.0284,
        0.0207,
        0.0823,
        0.0231,
        0.0203,
        0.0282,
        0.0509,
        0.1392,
        0.0294,
        0.0206,
        0.0254,
        0.0362,
        0.1426,
    ]

    precision = 0.01
    assert np.all(
        [
            my_data.df.iloc[i]["pdockq"] == pytest.approx(expected_pdockq[i], precision)
            for i in range(len(my_data.df))
        ]
    )

    analysis.iplddt(my_data)
    # print([round(i, 4) for i in my_data.df['iplddt_A_B']])
    expected_iplddt = [
        37.822,
        35.7528,
        47.1651,
        47.0704,
        69.313,
        42.9376,
        36.7937,
        53.7173,
        34.5847,
        55.2234,
        37.5224,
        37.6077,
        45.481,
        57.9459,
        71.1941,
        40.4077,
        36.0074,
        45.571,
        52.9847,
        70.4274,
        36.9694,
        36.3792,
        45.9106,
        57.9305,
        69.4026,
        36.6562,
        35.8484,
        45.8298,
        34.168,
        53.0548,
        39.3165,
        35.7693,
        46.5012,
        56.5967,
        69.7829,
        36.9226,
        35.7692,
        46.1028,
        51.1524,
        71.2828,
    ]

    precision = 0.01
    assert np.all(
        [
            my_data.df.iloc[i]["iplddt_A_B"]
            == pytest.approx(expected_iplddt[i], precision)
            for i in range(len(my_data.df))
        ]
    )


def test_af3_webserver():
    data_path = os.path.join(TEST_FILE_PATH, "fold_2024_07_01_12_14_prot_dna_zn")

    my_data = af_analysis.Data(data_path)

    assert my_data.format == "AF3_webserver"

    analysis.pdockq(my_data)

    expected_pdockq = [0.2756, 0.2621, 0.2755, 0.2754, 0.2758]

    # print([round(i, 4) for i in my_data.df["pdockq"]])
    precision = 0.001
    assert np.all(
        [
            my_data.df.iloc[i]["pdockq"] == pytest.approx(expected_pdockq[i], precision)
            for i in range(len(my_data.df))
        ]
    )

    analysis.mpdockq(my_data)
    # Only one protein chain: mpDockQ scores protein-protein interfaces.
    assert my_data.df["mpdockq"].isna().all()

    analysis.pdockq2(my_data)
    # print([round(i, 4) for i in my_data.df["pdockq2_A"]])
    expected_pdockq2 = [0.9599, 0.9614, 0.9606, 0.959, 0.9607]
    assert np.all(
        [
            my_data.df.iloc[i]["pdockq2_A"]
            == pytest.approx(expected_pdockq2[i], precision)
            for i in range(len(my_data.df))
        ]
    )

    # print([round(i, 4) for i in my_data.df["pdockq2_D"]])
    expected_pdockq2 = [0.9632, 0.9646, 0.9642, 0.9638, 0.964]
    assert np.all(
        [
            my_data.df.iloc[i]["pdockq2_D"]
            == pytest.approx(expected_pdockq2[i], precision)
            for i in range(len(my_data.df))
        ]
    )

    analysis.LIS_matrix(my_data)
    expected_LIS_0 = [
        [0.83139, 0.8075, 0.85381, 0.85251, 0.85559, 0.85551],
        [0.82717, 0.93666, 0.7975, 0.83166, 0.84568, 0.83962],
        [0.80911, 0.745, 0.93666, 0.82333, 0.83409, 0.83060],
        [0.84268, 0.84166, 0.84, 0.93666, 0.865, 0.85886],
        [0.83427, 0.84507, 0.83712, 0.84522, 0.87633, 0.87050],
        [0.81519, 0.79833, 0.83053, 0.82, 0.85831, 0.86331],
    ]

    np.testing.assert_allclose(
        np.array(my_data.df["LIS"][0]), np.array(expected_LIS_0), atol=precision
    )

    analysis.cLIS_matrix(my_data)
    expected_cLIS_0 = [
        [0.92397, 0.93017, 0.92159, 0.93483, 0.91703, 0.91519],
        [0.92692, 0.93667, 0.0, 0.0, 0.0, 0.0],
        [0.91424, 0.0, 0.93667, 0.0, 0.0, 0.0],
        [0.92683, 0.0, 0.0, 0.93667, 0.0, 0.0],
        [0.92359, 0.0, 0.0, 0.0, 0.92949, 0.0],
        [0.89712, 0.0, 0.0, 0.0, 0.0, 0.92788],
    ]
    # print(my_data.df.columns)
    np.testing.assert_allclose(
        np.array(my_data.df["cLIS"][0]), np.array(expected_cLIS_0), atol=precision
    )

    analysis.inter_chain_pae(my_data)

    expected_PAE_A_B = [2.8373, 2.6611, 2.8013, 2.8286, 2.7292]
    # print([round(i, 4) for i in my_data.df["PAE_A_B"]])
    assert np.all(
        [
            my_data.df.iloc[i]["PAE_A_B"]
            == pytest.approx(expected_PAE_A_B[i], precision)
            for i in range(len(my_data.df))
        ]
    )

    expected_PAE_A_E = [2.7772, 2.6177, 2.8398, 2.8672, 2.7849]
    # print([round(i, 4) for i in my_data.df["PAE_A_E"]])
    assert np.all(
        [
            my_data.df.iloc[i]["PAE_A_E"]
            == pytest.approx(expected_PAE_A_E[i], precision)
            for i in range(len(my_data.df))
        ]
    )

    analysis.iplddt(my_data)
    # print([round(i, 4) for i in my_data.df["iplddt_A_B"]])
    expected_iplddt = [98.5322, 98.5467, 98.3444, 98.0133, 97.9341]
    precision = 0.01
    assert np.all(
        [
            my_data.df.iloc[i]["iplddt_A_B"]
            == pytest.approx(expected_iplddt[i], precision)
            for i in range(len(my_data.df))
        ]
    )
    expected_iplddt = [96.235, 96.435, 95.995, 96.0, 96.095]
    print([round(i, 4) for i in my_data.df["iplddt_B_E"]])
    precision = 0.01
    assert np.all(
        [
            my_data.df.iloc[i]["iplddt_B_E"]
            == pytest.approx(expected_iplddt[i], precision)
            for i in range(len(my_data.df))
        ]
    )
    expected_iplddt = [98.96, 98.95, 98.96, 98.955, 98.96]
    precision = 0.01
    assert np.all(
        [
            my_data.df.iloc[i]["iplddt_D_E"]
            == pytest.approx(expected_iplddt[i], precision)
            for i in range(len(my_data.df))
        ]
    )


def test_af3_webserver_lis_lia_protein_rna_ligand_ion():
    data_path = os.path.join(TEST_FILE_PATH, "fold_test_protein_arn_atp_mn")

    my_data = af_analysis.Data(data_path)

    precision = 0.01

    analysis.LIS_matrix(my_data)
    expected_LIS_0 = [
        [
            0.8074678044996121,
            0.7788559203142538,
            0.8232765151515151,
            0.8268944570994685,
        ],
        [
            0.32884925790323216,
            0.828326474622771,
            0.6916666666666667,
            0.20714285714285713,
        ],
        [
            0.6269507575757576,
            0.8135802469135803,
            0.9333333333333333,
            0.6933333333333334,
        ],
        [
            0.7989772727272727,
            0.7607407407407406,
            0.8083333333333333,
            0.8996666666666665,
        ],
    ]

    np.testing.assert_allclose(
        np.array(my_data.df["LIS"][0]), np.array(expected_LIS_0), atol=precision
    )

    analysis.cLIS_matrix(my_data)
    expected_cLIS_0 = [
        [
            0.9260425101214576,
            0.8877882599580713,
            0.9118055555555555,
            0.9048850574712645,
        ],
        [0.7360587002096438, 0.8533473389355741, 0.8308333333333333, 0],
        [0.8548611111111112, 0.8733333333333333, 0.9333333333333333, 0],
        [0.9028735632183907, 0, 0, 0.925],
    ]
    print(my_data.df["cLIS"][0])

    np.testing.assert_allclose(
        np.array(my_data.df["cLIS"][0]), np.array(expected_cLIS_0), atol=precision
    )


def test_af3_local():
    data_path = os.path.join(TEST_FILE_PATH, "af3_local_prot_pep_complex")

    my_data = af_analysis.Data(data_path, format="AF3_local")

    assert my_data.format == "AF3_local"

    analysis.pdockq(my_data)

    expected_pdockq = [0.2685, 0.3013, 0.2481, 0.1923, 0.2029]

    # print([round(i, 4) for i in my_data.df["pdockq"]])
    precision = 0.001
    assert np.all(
        [
            my_data.df.iloc[i]["pdockq"] == pytest.approx(expected_pdockq[i], precision)
            for i in range(len(my_data.df))
        ]
    )

    analysis.mpdockq(my_data)
    expected_mpdockq = [0.262, 0.262, 0.262, 0.262, 0.262]

    # print([round(i, 6) for i in my_data.df["mpdockq"]])
    precision = 0.001
    assert np.all(
        [
            my_data.df.iloc[i]["mpdockq"]
            == pytest.approx(expected_mpdockq[i], precision)
            for i in range(len(my_data.df))
        ]
    )

    analysis.pdockq2(my_data)
    # print([round(i, 4) for i in my_data.df["pdockq2_A"]])
    expected_pdockq2 = [0.0293, 0.0206, 0.0192, 0.2001, 0.1673]
    assert np.allclose(my_data.df["pdockq2_A"].values, expected_pdockq2, atol=precision)
    # print([round(i, 4) for i in my_data.df["pdockq2_D"]])
    # Query 6zn2 has chains A/B, query 7adt has chains A/U: each value must
    # land in its own chain's column.
    expected_pdockq2 = [0.0124, 0.0105, 0.0108]
    assert np.allclose(
        my_data.df["pdockq2_B"].values[:3], expected_pdockq2, atol=precision
    )
    assert my_data.df["pdockq2_B"].iloc[3:].isna().all()
    expected_pdockq2 = [0.0575, 0.0494]
    assert np.allclose(
        my_data.df["pdockq2_U"].values[3:], expected_pdockq2, atol=precision
    )
    assert my_data.df["pdockq2_U"].iloc[:3].isna().all()

    analysis.LIS_matrix(my_data)
    expected_LIS_0 = [[0.69108653, 0.08731778], [0.05189394, 0.51754606]]

    np.testing.assert_allclose(
        np.array(my_data.df["LIS"][0]), np.array(expected_LIS_0), atol=precision
    )

    analysis.inter_chain_pae(my_data)
    # print(my_data.df.columns)
    # print(my_data.df)

    expected_PAE_A_B = [14.8537, 18.2035, 14.9247]
    # print([round(i, 4) for i in my_data.df["PAE_A_B"]])
    assert np.all(
        [
            my_data.df.iloc[i]["PAE_A_B"]
            for i in my_data.df[~my_data.df["PAE_A_B"].isna()].index
        ]
    )

    expected_PAE_A_U = [10.3946, 10.8287]
    # print([round(i, 4) for i in my_data.df["PAE_A_E"]])
    assert np.all(
        [
            my_data.df.iloc[i]["PAE_A_U"]
            for i in my_data.df[~my_data.df["PAE_A_U"].isna()].index
        ]
    )


def test_af3_boltz1():
    data_path = os.path.join(TEST_FILE_PATH, "boltz_results_prot_dna_ligand")

    my_data = af_analysis.Data(data_path)

    assert my_data.format == "boltz1"

    analysis.pdockq(my_data)

    expected_pdockq = [0.018281, 0.018281]

    # print([round(i, 6) for i in my_data.df["pdockq"]])
    precision = 0.001
    assert np.all(
        [
            my_data.df.iloc[i]["pdockq"] == pytest.approx(expected_pdockq[i], precision)
            for i in range(len(my_data.df))
        ]
    )

    analysis.mpdockq(my_data)
    # Only one protein chain: mpDockQ scores protein-protein interfaces.
    assert my_data.df["mpdockq"].isna().all()

    analysis.pdockq2(my_data)
    # print([round(i, 6) for i in my_data.df["pdockq2_A"]])
    expected_pdockq2 = [0.007527, 0.007527]
    assert np.all(
        [
            my_data.df.iloc[i]["pdockq2_A"]
            == pytest.approx(expected_pdockq2[i], precision)
            for i in range(len(my_data.df))
        ]
    )
    # print([round(i, 6) for i in my_data.df["pdockq2_D"]])
    expected_pdockq2 = [0.007526, 0.007526]
    assert np.all(
        [
            my_data.df.iloc[i]["pdockq2_D"]
            == pytest.approx(expected_pdockq2[i], precision)
            for i in range(len(my_data.df))
        ]
    )

    analysis.LIS_matrix(my_data)
    expected_LIS_0 = [
        [0.7817163, 0.77767015, 0.78187025, 0.7746725, 0.8216209],
        [0.72203016, 0.7697439, 0.7670061, 0.7670542, 0.7413913],
        [0.711757, 0.7572414, 0.85738176, 0.6547262, 0.7192416],
        [0.7078145, 0.7509319, 0.6627341, 0.8544464, 0.76653427],
        [0.36527616, 0.3276392, 0.38766173, 0.3288362, 0.779311],
    ]
    # for j in range(len(my_data.df["LIS"][0])):
    #     print([round(i, 6) for i in my_data.df["LIS"][0][j]])
    # print("LIS res:", my_data.df["LIS"][0])
    np.testing.assert_allclose(
        np.array(my_data.df["LIS"][0]), np.array(expected_LIS_0), atol=precision
    )

    analysis.inter_chain_pae(my_data)

    expected_PAE_A_B = [2.893401, 2.936897]
    # print([round(i, 6) for i in my_data.df["PAE_A_B"]])
    assert np.all(
        [
            my_data.df.iloc[i]["PAE_A_B"]
            == pytest.approx(expected_PAE_A_B[i], precision)
            for i in range(len(my_data.df))
        ]
    )

    print([round(i, 6) for i in my_data.df["PAE_A_E"]])
    expected_PAE_A_E = [2.312732, 2.331226]
    assert np.all(
        [
            my_data.df.iloc[i]["PAE_A_E"]
            == pytest.approx(expected_PAE_A_E[i], precision)
            for i in range(len(my_data.df))
        ]
    )


def test_cf_1_5_5_ftdmp(tmp_path):
    data_path = os.path.join(TEST_FILE_PATH, "beta_amyloid_dimer_cf_1.5.5")

    my_data = af_analysis.Data(data_path)

    ftdmp_src_path = os.path.join(TEST_FILE_PATH, "ftdmp_beta_amyloid_dimer")
    ftdmp_path = os.path.join(tmp_path, "ftdmp_beta_amyloid_dimer")
    shutil.copytree(ftdmp_src_path, ftdmp_path)

    ftdmp_df_list = analysis.extract_ftdmp(ftdmp_path)
    assert len(ftdmp_df_list) == 1

    my_data.df["ID"] = [
        os.path.basename(file_path) if file_path is not None else None
        for file_path in my_data.df["pdb"]
    ]
    my_data.df = my_data.df.merge(ftdmp_df_list[0], on="ID", how="inner")

    # print([round(i, 4) for i in my_data.df["raw_FGV_full_light_score"]])
    expected_FGV_full_light_score = [
        0.0992,
        0.0838,
        0.2851,
        0.258,
        0.3597,
        0.1517,
        0.0859,
        0.3844,
        0.1133,
        0.2971,
        0.1068,
        0.0879,
        0.2687,
        0.376,
        0.3755,
        0.1128,
        0.0894,
        0.2679,
        0.3602,
        0.3529,
        0.0923,
        0.0853,
        0.2877,
        0.41,
        0.3564,
        0.098,
        0.0842,
        0.2678,
        0.1171,
        0.3017,
        0.1077,
        0.0874,
        0.2723,
        0.3824,
        0.3651,
        0.1024,
        0.0857,
        0.2716,
        0.348,
        0.3926,
    ]

    precision = 0.01
    assert np.all(
        [
            my_data.df.iloc[i]["raw_FGV_full_light_score"]
            == pytest.approx(expected_FGV_full_light_score[i], precision)
            for i in range(len(my_data.df))
        ]
    )

    # raw_FIGNN_average_gnn_score
    # print([round(i, 4) for i in my_data.df["raw_FIGNN_average_gnn_score"]])
    expected_FIGNN_average_gnn_score = [
        -1.2378,
        -0.3711,
        -0.9664,
        -1.4222,
        1.0206,
        1.9895,
        -0.8248,
        1.5024,
        -0.2968,
        -0.0947,
        -1.5941,
        -0.1801,
        0.0933,
        2.1569,
        0.7643,
        0.0444,
        -1.3547,
        -0.8445,
        1.0281,
        0.7819,
        -1.6051,
        -0.7928,
        -0.8217,
        1.9333,
        0.3474,
        -1.5848,
        -0.6718,
        -0.7082,
        -1.2727,
        -0.6135,
        0.1668,
        -1.1248,
        -0.6884,
        1.6645,
        0.4051,
        -1.736,
        -1.002,
        -0.809,
        1.3703,
        0.5616,
    ]

    precision = 0.01
    assert np.all(
        [
            my_data.df.iloc[i]["raw_FIGNN_average_gnn_score"]
            == pytest.approx(expected_FIGNN_average_gnn_score[i], precision)
            for i in range(len(my_data.df))
        ]
    )


def test_iptm_d0():
    """Test for ipTM and D0 calculation from colabfold 1.5.5 data.

    ``` python
    python ~/Documents/Code/IPSAE/ipsae.py tests/inputs/beta_amyloid_dimer_cf_1.5.5/beta_amyloid_dimer_d2fa3_0_scores_rank_001_alphafold2_multimer_v3_model_5_seed_002.json tests/inputs/beta_amyloid_dimer_cf_1.5.5/beta_amyloid_dimer_d2fa3_0_relaxed_rank_001_alphafold2_multimer_v3_model_5_seed_002.pdb 10 10
    ```

    The output should be similar to the following:
    ```
    Chn1 Chn2  PAE Dist  Type   ipSAE    ipSAE_d0chn ipSAE_d0dom  ipTM_af  ipTM_d0chn     pDockQ     pDockQ2    LIS       n0res  n0chn  n0dom   d0res   d0chn   d0dom  nres1   nres2   dist1   dist2  Model
    A    B     10   10   asym  0.309192    0.529505    0.492353    0.600    0.518804      0.1443     0.1843     0.4630      41     84     73    1.87    3.29    3.00     31      42      27      27   tests/inputs/beta_amyloid_dimer_cf_1.5.5/beta_amyloid_dimer_d2fa3_0_relaxed_rank_001_alphafold2_multimer_v3_model_5_seed_002
    B    A     10   10   asym  0.309226    0.529211    0.503041    0.600    0.518532      0.1443     0.1839     0.4598      41     84     76    1.87    3.29    3.08     34      42      27      26   tests/inputs/beta_amyloid_dimer_cf_1.5.5/beta_amyloid_dimer_d2fa3_0_relaxed_rank_001_alphafold2_multimer_v3_model_5_seed_002
    A    B     10   10   max   0.309226    0.529505    0.503041    0.600    0.518804      0.1443     0.1843     0.4614      41     84     76    1.87    3.29    3.08     42      42      27      27   tests/inputs/beta_amyloid_dimer_cf_1.5.5/beta_amyloid_dimer_d2fa3_0_relaxed_rank_001_alphafold2_multimer_v3_model_5_seed_002
    ```

    """

    data_path = os.path.join(TEST_FILE_PATH, "beta_amyloid_dimer_cf_1.5.5")
    my_data = af_analysis.Data(data_path)

    analysis.ipTM_d0(my_data)

    # print([round(i, 4) for i in my_data.df["ipTM_d0_A_B"]])
    expected_ipTM_d0_A_B = [
        0.0427,
        0.039,
        0.0555,
        0.0611,
        0.442,
        0.0625,
        0.0396,
        0.0891,
        0.0331,
        0.1421,
        0.0418,
        0.0443,
        0.0518,
        0.1504,
        0.5188,  # The one tested previously
        0.0539,
        0.037,
        0.0528,
        0.0883,
        0.5003,
        0.0434,
        0.0391,
        0.0536,
        0.1346,
        0.4595,
        0.0435,
        0.0375,
        0.0537,
        0.0332,
        0.1323,
        0.0515,
        0.0384,
        0.0542,
        0.1222,
        0.4938,
        0.0419,
        0.0388,
        0.0538,
        0.0774,
        0.5212,
    ]

    precision = 0.01
    assert np.all(
        [
            my_data.df.iloc[i]["ipTM_d0_A_B"]
            == pytest.approx(expected_ipTM_d0_A_B[i], precision)
            for i in range(len(my_data.df))
        ]
    )


def test_ipSAE():
    """Test for ipSAE calculation from colabfold 1.5.5 data.

    ``` python
    python ~/Documents/Code/IPSAE/ipsae.py tests/inputs/beta_amyloid_dimer_cf_1.5.5/beta_amyloid_dimer_d2fa3_0_scores_rank_001_alphafold2_multimer_v3_model_5_seed_002.json tests/inputs/beta_amyloid_dimer_cf_1.5.5/beta_amyloid_dimer_d2fa3_0_relaxed_rank_001_alphafold2_multimer_v3_model_5_seed_002.pdb 10 10
    ```

    The output should be similar to the following:
    ```
    Chn1 Chn2  PAE Dist  Type   ipSAE    ipSAE_d0chn ipSAE_d0dom  ipTM_af  ipTM_d0chn     pDockQ     pDockQ2    LIS       n0res  n0chn  n0dom   d0res   d0chn   d0dom  nres1   nres2   dist1   dist2  Model
    A    B     10   10   asym  0.309192    0.529505    0.492353    0.600    0.518804      0.1443     0.1843     0.4630      41     84     73    1.87    3.29    3.00     31      42      27      27   tests/inputs/beta_amyloid_dimer_cf_1.5.5/beta_amyloid_dimer_d2fa3_0_relaxed_rank_001_alphafold2_multimer_v3_model_5_seed_002
    B    A     10   10   asym  0.309226    0.529211    0.503041    0.600    0.518532      0.1443     0.1839     0.4598      41     84     76    1.87    3.29    3.08     34      42      27      26   tests/inputs/beta_amyloid_dimer_cf_1.5.5/beta_amyloid_dimer_d2fa3_0_relaxed_rank_001_alphafold2_multimer_v3_model_5_seed_002
    A    B     10   10   max   0.309226    0.529505    0.503041    0.600    0.518804      0.1443     0.1843     0.4614      41     84     76    1.87    3.29    3.08     42      42      27      27   tests/inputs/beta_amyloid_dimer_cf_1.5.5/beta_amyloid_dimer_d2fa3_0_relaxed_rank_001_alphafold2_multimer_v3_model_5_seed_002
    ```

    """

    data_path = os.path.join(TEST_FILE_PATH, "beta_amyloid_dimer_cf_1.5.5")
    my_data = af_analysis.Data(data_path)

    analysis.ipSAE(my_data)

    # print([round(i, 4) for i in my_data.df["ipSAE_A_B"]])
    expected_ipSAE_A_B = [
        0.0145,
        0.0123,
        0.0147,
        0.0149,
        0.2411,
        0.0178,
        0.0131,
        0.017,
        0.0,
        0.0314,
        0.0136,
        0.0128,
        0.0124,
        0.0289,
        0.3092,  # The one quoted in the docstring
        0.015,
        0.0116,
        0.0127,
        0.0168,
        0.2949,
        0.0142,
        0.0127,
        0.013,
        0.0208,
        0.2559,
        0.0143,
        0.0118,
        0.0139,
        0.0,
        0.0236,
        0.0142,
        0.0123,
        0.0133,
        0.0214,
        0.2902,
        0.0134,
        0.0125,
        0.0131,
        0.017,
        0.3137,
    ]

    precision = 0.01
    assert np.all(
        [
            my_data.df.iloc[i]["ipSAE_A_B"]
            == pytest.approx(expected_ipSAE_A_B[i], precision)
            for i in range(len(my_data.df))
        ]
    )


@pytest.mark.parametrize("dtype", [float, np.float32])
def test_iptm_d0_ipSAE_match_scalar_formula(dtype):
    """Array computations give the same scores as an element by element one."""
    lengths, types = [40, 12, 60], ["protein", "nucleic_acid", "protein"]
    chains, limits = ["A", "B", "C"], np.cumsum([0] + lengths)
    pae = np.random.default_rng(0).uniform(0.5, 30, (112, 112)).astype(dtype)
    args = dict(chain_ids=chains, chain_length=lengths, chain_type=types)
    iptm = analysis.compute_iptm_d0_values(pae, **args)
    ipsae = analysis.compute_ipSAE_matrix(pae, 10.0, **args)

    # The two d0 of the reference implementation: `calc_d0` for ipTM_d0,
    # which is flat below 27 residues, and `calc_d0_array` for ipSAE, whose
    # floor is 26.
    def d0_chain(length, min_value):
        formula = 1.24 * (length - 15) ** (1 / 3) - 1.8 if length > 27 else 1.0
        return max(min_value, formula)

    def d0_res(length, min_value):
        return max(min_value, 1.24 * (max(26, length) - 15) ** (1 / 3) - 1.8)

    for i in range(3):
        for j in range(3):
            block = pae[limits[i] : limits[i + 1], limits[j] : limits[j + 1]].tolist()
            min_d0 = 1.0 if types[i] == types[j] == "protein" else 2.0
            chain_d0 = d0_chain(lengths[i] + lengths[j], min_d0)
            iptm_rows, ipsae_rows = [], []
            for row in block:
                iptm_rows.append(np.mean([1 / (1 + (x / chain_d0) ** 2) for x in row]))
                valid = [x for x in row if x < 10.0]
                row_d0 = d0_res(len(valid), min_d0)
                scores = [1 / (1 + (x / row_d0) ** 2) for x in valid]
                ipsae_rows.append(np.mean(scores) if scores else 0.0)
            pair = f"{chains[i]}_{chains[j]}"
            assert iptm[f"ipTM_d0_{pair}"] == pytest.approx(max(iptm_rows), rel=1e-5)
            assert ipsae[f"ipSAE_{pair}"] == pytest.approx(max(ipsae_rows), rel=1e-5)


def test_ipSAE_af3_webserver_protein_rna_ligand_ion():
    data_path = os.path.join(TEST_FILE_PATH, "fold_test_protein_arn_atp_mn")
    my_data = af_analysis.Data(data_path)

    analysis.ipSAE(my_data)

    expected_cols = [
        "ipSAE_A_B",
        "ipSAE_A_C",
        "ipSAE_A_D",
        "ipSAE_B_A",
        "ipSAE_B_C",
        "ipSAE_B_D",
        "ipSAE_C_A",
        "ipSAE_C_B",
        "ipSAE_C_D",
        "ipSAE_D_A",
        "ipSAE_D_B",
        "ipSAE_D_C",
    ]
    assert all(col in my_data.df.columns for col in expected_cols)

    precision = 0.01

    # for i in range(len(my_data.df)):
    #     print(round(my_data.df.iloc[i]["ipSAE_A_B"],6), ",", end="")
    # print()
    expected_ipSAE_A_B = [0.698762, 0.633652, 0.62893, 0.620447, 0.62516]
    assert np.all(
        [
            my_data.df.iloc[i]["ipSAE_A_B"]
            == pytest.approx(expected_ipSAE_A_B[i], precision)
            for i in range(len(my_data.df))
        ]
    )
    # for i in range(len(my_data.df)):
    #     print(round(my_data.df.iloc[i]["ipSAE_A_D"],6), ",", end="")
    # print()
    expected_ipSAE_A_D = [0.78693, 0.761207, 0.722758, 0.741897, 0.722758]
    assert np.all(
        [
            my_data.df.iloc[i]["ipSAE_A_D"]
            == pytest.approx(expected_ipSAE_A_D[i], precision)
            for i in range(len(my_data.df))
        ]
    )
    # for i in range(len(my_data.df)):
    #     print(round(my_data.df.iloc[i]["ipSAE_D_A"],6), ",", end="")
    # print()
    expected_ipSAE_D_A = [0.941341, 0.93394, 0.919126, 0.922926, 0.911821]
    assert np.all(
        [
            my_data.df.iloc[i]["ipSAE_D_A"]
            == pytest.approx(expected_ipSAE_D_A[i], precision)
            for i in range(len(my_data.df))
        ]
    )


def test_chain_plddt():
    """Test chain_plddt for two datasets:
    - ColabFold 1.5.5 dimer (chains A, B)
    - AF3 webserver protein+DNA+Zn complex (chains A–F)
    """
    precision = 0.01

    # --- ColabFold 1.5.5: two equal-length chains ---
    data_path = os.path.join(TEST_FILE_PATH, "beta_amyloid_dimer_cf_1.5.5")
    my_data = af_analysis.Data(data_path)
    analysis.chain_plddt(my_data)

    assert "plddt_A" in my_data.df.columns
    assert "plddt_B" in my_data.df.columns

    expected_plddt_A = [
        38.8579,
        35.3945,
        44.4719,
        44.3233,
        64.2283,
        42.9943,
        35.3655,
        50.2064,
        34.2752,
        51.9205,
        38.3855,
        36.6088,
        43.389,
        53.7376,
        68.254,
        39.945,
        34.9669,
        43.5876,
        49.415,
        67.2969,
        37.9629,
        35.22,
        43.6388,
        54.0088,
        65.5083,
        37.6564,
        35.4057,
        43.5219,
        34.2279,
        50.811,
        39.0902,
        35.2129,
        43.9102,
        52.4645,
        66.5879,
        37.8429,
        35.0824,
        44.2781,
        47.5729,
        67.411,
    ]
    expected_plddt_B = [
        38.6855,
        34.9029,
        44.5602,
        44.121,
        64.0917,
        42.8952,
        36.0336,
        50.2036,
        34.5495,
        51.8779,
        38.7521,
        36.5993,
        43.4193,
        53.8688,
        68.3848,
        39.9105,
        35.4333,
        43.4967,
        49.2214,
        67.2562,
        37.9483,
        35.9088,
        43.8031,
        53.7331,
        65.1902,
        37.6521,
        34.7769,
        43.4538,
        34.3129,
        50.8145,
        38.8152,
        35.1848,
        44.024,
        52.7005,
        66.8148,
        38.0686,
        35.42,
        44.1112,
        47.91,
        67.394,
    ]

    np.testing.assert_allclose(
        my_data.df["plddt_A"].values, expected_plddt_A, atol=precision
    )
    np.testing.assert_allclose(
        my_data.df["plddt_B"].values, expected_plddt_B, atol=precision
    )

    # Both chains are the same length, so per-chain pLDDT should be close but not identical
    assert not np.allclose(my_data.df["plddt_A"].values, my_data.df["plddt_B"].values)

    # --- AF3 webserver: protein + DNA + Zn (chains A–F) ---
    data_path2 = os.path.join(TEST_FILE_PATH, "fold_2024_07_01_12_14_prot_dna_zn")
    my_data2 = af_analysis.Data(data_path2)
    analysis.chain_plddt(my_data2)

    for chain in ["A", "B", "C", "D", "E", "F"]:
        assert f"plddt_{chain}" in my_data2.df.columns

    expected_af3 = {
        "plddt_A": [97.8078, 97.9736, 97.568, 97.5618, 97.6571],
        "plddt_B": [98.9, 98.87, 98.92, 98.9, 98.91],
        "plddt_C": [98.94, 98.94, 98.94, 98.93, 98.94],
        "plddt_D": [98.98, 98.98, 98.99, 98.98, 98.99],
        "plddt_E": [98.2655, 98.2445, 98.1927, 98.2045, 98.2309],
        "plddt_F": [96.65, 96.5782, 96.5245, 96.5345, 96.4827],
    }
    for col, expected in expected_af3.items():
        np.testing.assert_allclose(my_data2.df[col].values, expected, atol=precision)


def test_iplddt_keeps_rows_without_pdb():
    data_path = os.path.join(TEST_FILE_PATH, "af3_local_prot_pep_complex")
    my_data = af_analysis.Data(data_path, format="AF3_local", verbose=False)
    my_data.df.loc[1, "pdb"] = None
    index_before = my_data.df.index.tolist()

    analysis.iplddt(my_data)

    assert my_data.df.index.tolist() == index_before
    assert pd.isna(my_data.df.loc[1, "iplddt_A_B"])
    assert my_data.df.loc[[0, 2], "iplddt_A_B"].notna().all()


def test_nan_paths_are_handled():
    """Empty cells read back from a CSV are NaN, not None."""
    data_path = os.path.join(TEST_FILE_PATH, "beta_amyloid_dimer_cf_1.5.5")
    my_data = af_analysis.Data(data_path, verbose=False)
    my_data.df["pdb"] = my_data.df["pdb"].astype(object)
    my_data.df["data_file"] = my_data.df["data_file"].astype(object)
    my_data.df.loc[0, "pdb"] = np.nan
    my_data.df.loc[0, "data_file"] = np.nan

    analysis.pdockq(my_data)
    analysis.pdockq2(my_data)
    assert pd.isna(my_data.df.loc[0, "pdockq"])
    assert pd.isna(my_data.df.loc[0, "pdockq2_A"])
    assert my_data.get_plddt(0) is None


AF3_DIR = os.path.join(TEST_FILE_PATH, "af3_local_prot_pep_complex")


def test_PAE_matrix():
    my_data = af_analysis.Data(AF3_DIR, format="AF3_local", verbose=False)
    analysis.PAE_matrix(my_data)
    mat = np.asarray(my_data.df["PAE_fun"].iloc[0])
    assert mat.shape == (2, 2)
    # Intra-chain blocks of the receptor are more confident than the interface.
    assert mat[0, 0] < mat[0, 1]


def test_ipTM_d0_interface():
    my_data = af_analysis.Data(AF3_DIR, format="AF3_local", verbose=False)
    analysis.ipTM_d0_interface(my_data)
    assert my_data.df["ipTM_interface_A_B"].iloc[0] == pytest.approx(0.34603, abs=1e-4)
    assert my_data.df["ipTM_interface_B_A"].iloc[0] == pytest.approx(0.22845, abs=1e-4)


def test_reactifpTM():
    my_data = af_analysis.Data(AF3_DIR, format="AF3_local", verbose=False)
    analysis.reactifpTM(my_data)
    assert my_data.df["reactifpTM"].iloc[0] == pytest.approx(0.33656, abs=1e-4)
    assert my_data.df["reactifpTM_A_B"].iloc[0] == pytest.approx(0.33656, abs=1e-4)
    assert my_data.df["reactifpTM_B_A"].iloc[0] == pytest.approx(0.24108, abs=1e-4)
    # The matrix holds the same directional values, the diagonal set to 0.
    matrix = np.asarray(my_data.df["reactifpTM_matrix"].iloc[0])
    assert matrix.shape == (2, 2)
    assert matrix[0, 0] == 0.0 and matrix[1, 1] == 0.0
    assert matrix[0, 1] == pytest.approx(0.33656, abs=1e-4)
    assert matrix[1, 0] == pytest.approx(0.24108, abs=1e-4)
    assert my_data.df["reactifpTM"].between(0, 1).all()


def test_reactifpTM_two_chains_is_the_max_of_both_directions():
    """With two chains, the whole complex is the best of the two directions."""
    data_path = os.path.join(TEST_FILE_PATH, "beta_amyloid_dimer_cf_1.5.5")
    my_data = af_analysis.Data(data_path, verbose=False)
    analysis.reactifpTM(my_data)
    best = my_data.df[["reactifpTM_A_B", "reactifpTM_B_A"]].max(axis=1)
    assert my_data.df["reactifpTM"].to_numpy() == pytest.approx(best.to_numpy())


def test_reactifpTM_multi_chain():
    """Every ordered pair of chains gets a score, ligands and ions included."""
    data_path = os.path.join(TEST_FILE_PATH, "fold_test_protein_arn_atp_mn")
    my_data = af_analysis.Data(data_path, verbose=False)
    analysis.reactifpTM(my_data)
    chains = my_data.chains[my_data.df["query"].iloc[0]]
    assert len(chains) == 4
    for chain_i in chains:
        for chain_j in chains:
            if chain_i != chain_j:
                assert f"reactifpTM_{chain_i}_{chain_j}" in my_data.df.columns
    assert np.asarray(my_data.df["reactifpTM_matrix"].iloc[0]).shape == (4, 4)
    assert my_data.df["reactifpTM"].between(0, 1).all()


def test_reactifpTM_no_contact_is_zero():
    """A complex whose chains never touch scores 0, not NaN."""
    my_data = af_analysis.Data(AF3_DIR, format="AF3_local", verbose=False)
    row = my_data.df.iloc[0]
    query = row["query"]
    pae = analysis.get_pae(row["data_file"])
    values = analysis.compute_reactifptm_values(
        pae_array=pae,
        chain_ids=my_data.chains[query],
        chain_length=my_data.chain_length[query],
        pdb=row["pdb"],
        dist_cutoff=0.0,
    )
    assert values["reactifpTM"] == 0.0
    assert np.isnan(values["reactifpTM_A_B"])
    assert np.isnan(values["reactifpTM_B_A"])


def test_reactifpTM_dist_cutoff_widens_the_interface():
    """A wider contact cutoff averages each residue over more partners."""
    my_data = af_analysis.Data(AF3_DIR, format="AF3_local", verbose=False)
    row = my_data.df.iloc[0]
    query = row["query"]
    pae = analysis.get_pae(row["data_file"])
    scores = {
        cutoff: analysis.compute_reactifptm_values(
            pae_array=pae,
            chain_ids=my_data.chains[query],
            chain_length=my_data.chain_length[query],
            pdb=row["pdb"],
            dist_cutoff=cutoff,
        )["reactifpTM"]
        for cutoff in (6.0, 8.0, 20.0)
    }
    assert scores[6.0] != scores[8.0] != scores[20.0]
    assert all(0.0 <= score <= 1.0 for score in scores.values())


def test_reactifptm_d0():
    """d0 follows Yang and Skolnick, with the floor of the reference at 19."""
    assert analysis.reactifptm_d0(84) == pytest.approx(
        1.24 * (84 - 15) ** (1 / 3) - 1.8
    )
    assert analysis.reactifptm_d0(10) == analysis.reactifptm_d0(19)
    assert analysis.reactifptm_d0(19) > 0


def test_reactifpTM_rejects_a_mismatched_pae():
    my_data = af_analysis.Data(AF3_DIR, format="AF3_local", verbose=False)
    row = my_data.df.iloc[0]
    query = row["query"]
    with pytest.raises(ValueError, match="rows for"):
        analysis.compute_reactifptm_values(
            pae_array=np.zeros((5, 5)),
            chain_ids=my_data.chains[query],
            chain_length=my_data.chain_length[query],
            pdb=row["pdb"],
        )


def test_compute_dockq_against_itself():
    my_data = af_analysis.Data(AF3_DIR, format="AF3_local", verbose=False)
    ref = {
        q: my_data.df[my_data.df["query"] == q]["pdb"].iloc[0]
        for q in my_data.df["query"].unique()
    }
    analysis.compute_dockq(my_data, ref)
    df = my_data.df
    # Each query's first model is its own reference: DockQ 1, LRMSD 0.
    for q in ref:
        first = df[df["query"] == q].iloc[0]
        assert first["dockq"] == pytest.approx(1.0, abs=1e-3)
        assert first["lrmsd"] == pytest.approx(0.0, abs=1e-3)
    assert df["dockq"].between(0, 1).all()


def test_compute_dockq_missing_reference():
    my_data = af_analysis.Data(AF3_DIR, format="AF3_local", verbose=False)
    analysis.compute_dockq(my_data, {})
    assert my_data.df["dockq"].isna().all()


def test_get_pae_formats(tmp_path):
    pae = np.arange(9, dtype=float).reshape(3, 3)
    np.save(tmp_path / "pae.npy", pae)
    np.savez(tmp_path / "pae.npz", pae=pae)
    with open(tmp_path / "pae.json", "w") as f:
        json.dump({"pae": pae.tolist()}, f)
    with open(tmp_path / "pae_list.json", "w") as f:
        json.dump([{"predicted_aligned_error": pae.tolist()}], f)
    for name in ["pae.npy", "pae.npz", "pae.json", "pae_list.json"]:
        assert np.allclose(analysis.get_pae(str(tmp_path / name)), pae), name
    assert analysis.get_pae(None) is None


def test_get_pae_without_orjson(monkeypatch):
    """The PAE is the same with and without the optional orjson parser."""
    from af_analysis.analysis import pae as pae_module

    data_path = os.path.join(TEST_FILE_PATH, "fold_test_protein_arn_atp_mn")
    my_data = af_analysis.Data(data_path, verbose=False)
    data_file = my_data.df["data_file"].iloc[0]

    fast = analysis.get_pae(data_file)
    monkeypatch.setattr(pae_module, "orjson", None)
    assert np.array_equal(analysis.get_pae(data_file), fast)


@pytest.mark.parametrize("last", [[[5.0, 6.0], [7.0, 8.0]], None])
def test_set_matrix_column_twice(last):
    """Matrix columns can be recomputed, including with missing matrices."""
    df = pd.DataFrame({"query": ["a", "b"]}, index=[3, 7])
    matrices = [[[1.0, 2.0], [3.0, 4.0]], last]

    for _ in range(2):
        analysis._set_matrix_column(df, "matrix", matrices)
        assert df["matrix"].tolist() == matrices


def test_ipSAE2_dimer():
    """ipSAE2 of a homodimer, checked against DunbrackLab/IPSAE2 v0.1.13.

    ``` python
    python -m ipsae2 --pae_file ...rank_001...json --structure_file ...rank_001...pdb
    ```
    """
    data_path = os.path.join(TEST_FILE_PATH, "beta_amyloid_dimer_cf_1.5.5")
    my_data = af_analysis.Data(data_path, verbose=False)

    analysis.ipSAE2(my_data, details=True)

    expected_A_B = [0.0554, 0.0476, 0.0563, 0.0571, 0.2797]
    expected_B_A = [0.0554, 0.0476, 0.0474, 0.0580, 0.2778]
    assert my_data.df["ipSAE2_A_B"][:5].tolist() == pytest.approx(
        expected_A_B, abs=1e-4
    )
    assert my_data.df["ipSAE2_B_A"][:5].tolist() == pytest.approx(
        expected_B_A, abs=1e-4
    )
    # The score of the model is the best direction of the best pair.
    best = np.maximum(my_data.df["ipSAE2_A_B"], my_data.df["ipSAE2_B_A"])
    assert my_data.df["ipSAE2"].tolist() == pytest.approx(best.tolist(), abs=1e-10)

    assert my_data.df["n0_A_B"].iloc[0] == 3
    assert my_data.df["d0_A_B"].iloc[0] == pytest.approx(2.0)
    assert my_data.df["iPAE_A_B"].iloc[0] == pytest.approx(8.37, abs=1e-2)
    assert my_data.df["n_contact_A_B"].iloc[0] == 3

    matrix = np.asarray(my_data.df["ipSAE2_matrix"].iloc[0])
    assert matrix.shape == (2, 2)
    assert matrix[0, 1] == pytest.approx(my_data.df["ipSAE2_A_B"].iloc[0])
    assert matrix[1, 0] == pytest.approx(my_data.df["ipSAE2_B_A"].iloc[0])


def test_ipSAE2_protein_rna_ligand_ion():
    """Protein (A), RNA (B), ATP (C) and Mn (D): ions are never aligned on."""
    data_path = os.path.join(TEST_FILE_PATH, "fold_test_protein_arn_atp_mn")
    my_data = af_analysis.Data(data_path, verbose=False)

    analysis.ipSAE2(my_data)

    first = my_data.df.iloc[0]
    assert first["ipSAE2_A_B"] == pytest.approx(0.6988, abs=1e-4)
    assert first["ipSAE2_B_A"] == pytest.approx(0.6505, abs=1e-4)
    assert first["ipSAE2_A_C"] == pytest.approx(0.8621, abs=1e-4)
    assert first["ipSAE2_B_C"] == pytest.approx(0.7030, abs=1e-4)
    assert first["ipSAE2_A_D"] == pytest.approx(0.7869, abs=1e-4)
    assert first["ipSAE2_D_A"] == pytest.approx(0.9413, abs=1e-4)
    # An ion has no reference frame: the direction aligned on it is missing.
    assert np.isnan(first["ipSAE2_C_A"])
    assert np.isnan(first["ipSAE2_C_B"])
    # Ion-ion pairs are skipped, and so is the ligand aligned on the ion.
    assert "ipSAE2_C_D" not in my_data.df.columns


def test_ipSAE2_selections():
    """Custom selections, as checked against the ``--region`` option of ipSAE2."""
    my_data = af_analysis.Data(AF3_DIR, format="AF3_local", verbose=False)

    analysis.ipSAE2(
        my_data,
        selections={
            "Nterm": "chain A and resid 10:60",
            "Cterm": "chain A and resid 100:200",
        },
        details=True,
    )

    first = my_data.df.iloc[0]
    assert first["ipSAE2_Nterm_Cterm"] == pytest.approx(0.789468, abs=1e-5)
    assert first["ipSAE2_Cterm_Nterm"] == pytest.approx(0.458432, abs=1e-5)
    assert first["n0_Nterm_Cterm"] == 101
    assert first["n0_Cterm_Nterm"] == 46
    assert first["d0_Nterm_Cterm"] == pytest.approx(3.673366, abs=1e-5)
    assert first["d0_Cterm_Nterm"] == pytest.approx(2.095312, abs=1e-5)
    # A selection is also scored against the chains it does not overlap.
    assert "ipSAE2_B_Nterm" in my_data.df.columns
    # ... but not against the chain it is part of.
    assert "ipSAE2_A_Nterm" not in my_data.df.columns

    # Per query selections are also accepted.
    query = my_data.df["query"].iloc[0]
    analysis.ipSAE2(my_data, selections={query: {"Nterm": "chain A and resid 10:60"}})
    assert my_data.df["ipSAE2_B_Nterm"].iloc[0] == pytest.approx(
        first["ipSAE2_B_Nterm"]
    )


def test_ipSAE2_selection_errors():
    my_data = af_analysis.Data(AF3_DIR, format="AF3_local", verbose=False)

    with pytest.raises(ValueError, match="name of a chain"):
        analysis.ipSAE2(my_data, selections={"A": "chain A and resid 1:10"})

    with pytest.raises(ValueError, match="matches no token"):
        analysis.ipSAE2(my_data, selections={"Z": "chain Z"})

    with pytest.raises(ValueError, match="Invalid selection"):
        analysis.ipSAE2(my_data, selections={"bad": "chain A and resid foo"})


def test_ipSAE2_protein_d0():
    """d0 of a protein, with the minimum of ipSAE2 0.1.13."""
    from af_analysis.analysis.ipsae2 import protein_d0

    assert protein_d0(100) == pytest.approx(1.24 * (100 - 15) ** (1 / 3) - 1.8)
    # Short chains are clipped to the minimum.
    assert protein_d0(10) == pytest.approx(2.0)
    assert protein_d0(10, min_d0=1.0) == pytest.approx(1.0)


def _write_trimer(path, plddt=92.0, shift=7.0):
    """Write a three chain model: chain A of a dimer is copied as chain C.

    The copy is shifted so that the three chains touch each other, which
    gives three interfaces. Not a meaningful structure, only a complex with
    more interfaces than the two chain test inputs.
    """
    dimer = sorted(
        glob.glob(
            os.path.join(
                TEST_FILE_PATH, "beta_amyloid_dimer_cf_1.5.5", "*rank_001*.pdb"
            )
        )
    )[0]
    atoms = [line for line in open(dimer) if line.startswith("ATOM")]
    with open(path, "w") as out:
        for line in atoms:
            out.write(line[:60] + f"{plddt:6.2f}" + line[66:])
        out.write("TER\n")
        for line in atoms:
            if line[21] != "A":
                continue
            x = float(line[30:38]) + shift
            y = float(line[38:46]) + shift
            out.write(
                line[:21] + "C" + line[22:30] + f"{x:8.3f}{y:8.3f}"
                f"{line[46:60]}{plddt:6.2f}{line[66:]}"
            )
        out.write("TER\nEND\n")
    return path


def _reference_mpdockq(path, cutoff=8.0):
    """mpDockQ as computed by the MoLPC reference implementation.

    Transcription of ``score_complex()`` of
    https://gitlab.com/patrickbryant1/molpc (``src/complex_assembly``),
    followed by the sigmoid of the paper.
    """
    import pdb_cpp

    coor = pdb_cpp.Coor(path).select_atoms(analysis.TOKEN_SEL_MPDOCKQ)
    model = coor.models[0]
    chain = np.asarray(model.chain_str)
    xyz = np.asarray(model.xyz)
    plddt = np.asarray(model.beta)
    chains = list(dict.fromkeys(chain.tolist()))

    per_chain, n_contacts = [], 0
    for chain_1 in chains:
        total, n_interfaces = 0.0, 0
        for chain_2 in chains:
            if chain_1 == chain_2:
                continue
            mask_1, mask_2 = chain == chain_1, chain == chain_2
            dist = np.linalg.norm(
                xyz[mask_1][:, None, :] - xyz[mask_2][None, :, :], axis=-1
            )
            contacts = np.argwhere(dist < cutoff)
            if len(contacts):
                n_interfaces += 1
                total += np.concatenate(
                    [
                        plddt[mask_1][contacts[:, 0]],
                        plddt[mask_2][contacts[:, 1]],
                    ]
                ).mean()
                n_contacts += len(contacts)
        if n_interfaces:
            per_chain.append(total / n_interfaces)

    x = np.average(per_chain) * np.log10(n_contacts + 0.001)
    return 0.728 / (1 + np.exp(-0.098 * (x - 309.375))) + 0.262


@pytest.mark.parametrize("plddt", [40.0, 92.0])
def test_mpdockq_matches_reference_implementation(tmp_path, plddt):
    """mpDockQ of a three chain model, against the MoLPC implementation."""
    import pdb_cpp

    path = _write_trimer(str(tmp_path / "trimer.pdb"), plddt=plddt)
    score = analysis.compute_mpdockQ(pdb_cpp.Coor(path))
    assert len(score) == 1
    assert score[0] == pytest.approx(_reference_mpdockq(path), abs=1e-9)


def test_mpdockq_uses_every_interface(tmp_path):
    """All the interfaces are scored, not only one chain against the rest."""
    import pdb_cpp

    path = _write_trimer(str(tmp_path / "trimer.pdb"), plddt=92.0)
    coor = pdb_cpp.Coor(path)
    trimer = analysis.compute_mpdockQ(coor)[0]

    # The pdockq way: the smallest chain against all the others merged,
    # which leaves one of the three interfaces out and counts the contacts
    # of the remaining one only once.
    single = analysis.compute_pdockQ(
        coor, cutoff=8.0, L=0.728, x0=309.375, k=0.098, b=0.262
    )[0]
    assert trimer > single

    # Dropping a chain removes its interfaces, so the score decreases.
    dimer_path = str(tmp_path / "dimer.pdb")
    with open(dimer_path, "w") as out:
        for line in open(path):
            if not line.startswith("ATOM") or line[21] != "C":
                out.write(line)
    assert analysis.compute_mpdockQ(pdb_cpp.Coor(dimer_path))[0] < trimer


def test_mpdockq_without_protein_interface():
    """A model with a single protein chain has no mpDockQ."""
    data_path = os.path.join(TEST_FILE_PATH, "fold_2024_07_01_12_14_prot_dna_zn")
    my_data = af_analysis.Data(data_path, verbose=False)

    analysis.mpdockq(my_data)

    # Protein-DNA contacts are not interfaces for mpDockQ.
    assert my_data.df["mpdockq"].isna().all()


def _equal_values(left, right):
    """Compare two dataframe values, matrices and NaN included."""
    if left is None or right is None:
        return left is None and right is None
    try:
        return np.allclose(
            np.asarray(left, dtype=float),
            np.asarray(right, dtype=float),
            equal_nan=True,
        )
    except (TypeError, ValueError):
        return left == right


def test_compute_single_pass_matches_one_score_at_a_time():
    """`compute` gives the same columns as calling each score in turn."""
    data_path = os.path.join(TEST_FILE_PATH, "beta_amyloid_dimer_cf_1.5.5")
    scores = [
        "pdockq",
        "mpdockq",
        "pdockq2",
        "LIS",
        "cLIS",
        "ipTM_d0",
        "ipSAE",
        "ipTM_d0_interface",
        "ipSAE2",
        "reactifpTM",
        "iplddt",
        "chain_plddt",
        "inter_chain_pae",
        "PAE_matrix",
    ]

    one_by_one = af_analysis.Data(data_path, verbose=False)
    for score in scores:
        analysis.compute(one_by_one, score)

    single_pass = af_analysis.Data(data_path, verbose=False)
    analysis.compute(single_pass, scores)

    assert set(one_by_one.df.columns) == set(single_pass.df.columns)
    for column in one_by_one.df.columns:
        for left, right in zip(one_by_one.df[column], single_pass.df[column]):
            assert _equal_values(left, right), column


def test_compute_reads_each_file_once(monkeypatch):
    """Three PAE scores read the PAE matrix once per model, not three times."""
    data_path = os.path.join(TEST_FILE_PATH, "beta_amyloid_dimer_cf_1.5.5")
    my_data = af_analysis.Data(data_path, verbose=False)

    from af_analysis.analysis import pae as pae_module

    reads = []
    original = pae_module.get_pae
    monkeypatch.setattr(
        pae_module, "get_pae", lambda path: (reads.append(path), original(path))[1]
    )

    analysis.compute(my_data, ["LIS", "ipSAE", "ipTM_d0"])

    assert len(reads) == len(my_data.df)


def test_compute_rejects_unknown_score_and_parameters():
    data_path = os.path.join(TEST_FILE_PATH, "beta_amyloid_dimer_cf_1.5.5")
    my_data = af_analysis.Data(data_path, verbose=False)

    with pytest.raises(ValueError, match="Unknown score"):
        analysis.compute(my_data, "not_a_score")

    with pytest.raises(ValueError, match="not computed"):
        analysis.compute(my_data, "pdockq", ipSAE={"pae_cutoff": 8.0})


def test_compute_passes_the_parameters_of_each_score():
    """Parameters given per score reach the right score."""
    data_path = os.path.join(TEST_FILE_PATH, "beta_amyloid_dimer_cf_1.5.5")

    default = af_analysis.Data(data_path, verbose=False)
    analysis.compute(default, "ipSAE")

    strict = af_analysis.Data(data_path, verbose=False)
    analysis.compute(strict, ["ipSAE", "pdockq"], ipSAE={"pae_cutoff": 5.0})

    assert "pdockq" in strict.df.columns
    assert not np.allclose(
        default.df["ipSAE_A_B"].to_numpy(dtype=float),
        strict.df["ipSAE_A_B"].to_numpy(dtype=float),
    )


def test_compute_skips_the_scores_without_pae_and_says_why():
    """Boltz-2 results without PAE: the structure scores are still computed."""
    data_path = os.path.join(TEST_FILE_PATH, "boltz2_results_prot_dna_ligand")
    my_data = af_analysis.Data(data_path, verbose=False)
    assert "data_file" not in my_data.df.columns

    scores = ["pdockq", "pdockq2", "ipSAE", "ipSAE2", "iplddt"]

    with pytest.raises(ValueError, match="data_file"):
        analysis.compute(my_data, scores)

    skipped = analysis.compute(my_data, scores, on_error="skip")

    assert set(skipped) == {"pdockq2", "ipSAE", "ipSAE2"}
    assert all("PAE matrix" in reason for reason in skipped.values())
    # The reason names what the program writes, when that is known.
    assert all("--write_full_pae" in reason for reason in skipped.values())
    # The scores that only need the structure are computed.
    assert "pdockq" in my_data.df.columns
    assert my_data.df["pdockq"].notna().all()
    assert any(column.startswith("iplddt_") for column in my_data.df.columns)
    assert not any(column.startswith("ipSAE") for column in my_data.df.columns)


def test_compute_skips_a_score_that_fails_and_keeps_the_others(monkeypatch):
    """A failing score is dropped with its reason, the others are written."""
    data_path = os.path.join(TEST_FILE_PATH, "beta_amyloid_dimer_cf_1.5.5")
    my_data = af_analysis.Data(data_path, verbose=False)

    from af_analysis.analysis import pipeline

    def boom(model, **params):
        raise RuntimeError("no luck")

    monkeypatch.setattr(pipeline.STEPS["ipSAE"], "run", boom)

    skipped = analysis.compute(my_data, ["pdockq", "ipSAE"], on_error="skip")

    assert list(skipped) == ["ipSAE"]
    assert "no luck" in skipped["ipSAE"]
    assert "pdockq" in my_data.df.columns
    assert not any(column.startswith("ipSAE") for column in my_data.df.columns)


def test_compute_rejects_an_unknown_on_error():
    data_path = os.path.join(TEST_FILE_PATH, "beta_amyloid_dimer_cf_1.5.5")
    my_data = af_analysis.Data(data_path, verbose=False)

    with pytest.raises(ValueError, match="on_error"):
        analysis.compute(my_data, "pdockq", on_error="ignore")
