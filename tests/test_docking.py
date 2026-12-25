#!/usr/bin/env python3
# coding: utf-8

import os
import numpy as np
import pandas as pd
import pytest

import af_analysis
from af_analysis import docking
from .data_files import TEST_FILE_PATH


def test_cf_1_5_5_relax():
    data_path = os.path.join(TEST_FILE_PATH, "beta_amyloid_dimer_cf_1.5.5")

    my_data = af_analysis.Data(data_path)

    docking.pdockq2_lig(my_data)

    precision = 0.001
    expected_pdockq2 = [
        0.01199,
        0.01062,
        0.01429,
        0.01636,
        0.16844,
        0.01661,
        0.0115,
        0.02388,
        0.00895,
        0.02964,
        0.01174,
        0.01256,
        0.01341,
        0.05058,
        0.20396,
        0.01398,
        0.01116,
        0.01292,
        0.02662,
        0.19487,
        0.01218,
        0.01122,
        0.01373,
        0.05064,
        0.18241,
        0.01205,
        0.01135,
        0.01352,
        0.01025,
        0.02231,
        0.01376,
        0.0106,
        0.01412,
        0.04422,
        0.19023,
        0.01247,
        0.01078,
        0.01258,
        0.02291,
        0.20544,
    ]
    assert np.all(
        [
            my_data.df.iloc[i]["pdockq2_lig"]
            == pytest.approx(expected_pdockq2[i], precision)
            for i in range(len(my_data.df))
        ]
    )

    docking.pae_pep(my_data)

    expected_pae_pep_rec = [
        21.0262,
        22.7601,
        19.2283,
        19.3637,
        11.1904,
        19.4724,
        22.6415,
        16.9034,
        22.753,
        15.5385,
        21.0008,
        22.4334,
        19.7371,
        15.1822,
        9.361,
        21.1361,
        22.7517,
        19.6134,
        17.1336,
        9.8214,
        21.3164,
        22.6982,
        19.5113,
        15.1621,
        10.7245,
        21.5201,
        22.7322,
        19.5693,
        22.8056,
        15.8663,
        20.9644,
        22.6516,
        19.3624,
        15.7163,
        9.9666,
        21.2954,
        22.6243,
        19.5583,
        17.7726,
        9.9227,
    ]

    assert np.all(
        [
            my_data.df.iloc[i]["PAE_pep_rec"]
            == pytest.approx(expected_pae_pep_rec[i], precision)
            for i in range(len(my_data.df))
        ]
    )
    expected_pae_rec_pep = [
        20.9843,
        22.7467,
        19.258,
        19.289,
        11.0753,
        19.4125,
        22.6326,
        16.8903,
        22.8446,
        15.4945,
        21.0322,
        22.4293,
        19.7231,
        15.1634,
        9.4072,
        21.1865,
        22.7387,
        19.5859,
        17.1389,
        9.7928,
        21.2765,
        22.7175,
        19.5033,
        15.1969,
        10.6566,
        21.4941,
        22.7618,
        19.5856,
        22.8432,
        15.9111,
        20.9533,
        22.6817,
        19.3914,
        15.7483,
        10.0023,
        21.2943,
        22.6347,
        19.5152,
        17.8586,
        9.9088,
    ]

    assert np.all(
        [
            my_data.df.iloc[i]["PAE_rec_pep"]
            == pytest.approx(expected_pae_rec_pep[i], precision)
            for i in range(len(my_data.df))
        ]
    )

    docking.LIS_pep(my_data)

    expected_LIS_pep_rec = [
        0.11039,
        0.10359,
        0.08238,
        0.10013,
        0.41793,
        0.16121,
        0.11254,
        0.17166,
        0.02854,
        0.19839,
        0.10146,
        0.12784,
        0.08725,
        0.19706,
        0.46334,
        0.12865,
        0.09632,
        0.09369,
        0.13473,
        0.44639,
        0.11678,
        0.11155,
        0.09551,
        0.18691,
        0.43507,
        0.11824,
        0.09029,
        0.09923,
        0.02556,
        0.18627,
        0.12552,
        0.10105,
        0.09658,
        0.17747,
        0.44164,
        0.11034,
        0.10487,
        0.10166,
        0.12171,
        0.48107,
    ]
    # print([round(val, 5) for val in my_data.df["LIS_pep_rec"]])

    assert np.all(
        [
            my_data.df.iloc[i]["LIS_pep_rec"]
            == pytest.approx(expected_LIS_pep_rec[i], precision)
            for i in range(len(my_data.df))
        ]
    )

    # print([round(val, 5) for val in my_data.df["LIS_rec_pep"]])
    expected_LIS_rec_pep = [
        0.10748,
        0.10333,
        0.08494,
        0.0996,
        0.41781,
        0.15442,
        0.11433,
        0.17288,
        0.03479,
        0.20141,
        0.10314,
        0.12448,
        0.08833,
        0.1976,
        0.45977,
        0.1319,
        0.09803,
        0.09379,
        0.13357,
        0.44645,
        0.11865,
        0.11202,
        0.09505,
        0.18964,
        0.43426,
        0.11507,
        0.09413,
        0.10194,
        0.03833,
        0.18998,
        0.12596,
        0.10077,
        0.09478,
        0.17737,
        0.44065,
        0.11144,
        0.10867,
        0.10031,
        0.12168,
        0.48279,
    ]
    assert np.all(
        [
            my_data.df.iloc[i]["LIS_rec_pep"]
            == pytest.approx(expected_LIS_rec_pep[i], precision)
            for i in range(len(my_data.df))
        ]
    )

    docking.cLIS_lig(my_data)

    expected_cLIS_pep_rec = [
        0.14691,
        0.12458,
        0.12652,
        0.14996,
        0.70206,
        0.23875,
        0.12759,
        0.23094,
        0.0,
        0.31245,
        0.13496,
        0.1714,
        0.1465,
        0.43682,
        0.70892,
        0.14864,
        0.10528,
        0.14063,
        0.26715,
        0.71833,
        0.15829,
        0.10222,
        0.1445,
        0.4095,
        0.68634,
        0.1624,
        0.13688,
        0.13576,
        0.0,
        0.26288,
        0.15632,
        0.11458,
        0.13576,
        0.38099,
        0.70323,
        0.15067,
        0.10194,
        0.1325,
        0.23125,
        0.73853,
    ]
    # print([round(val, 5) for val in my_data.df["cLIS_lig_rec"]])

    assert np.all(
        [
            my_data.df.iloc[i]["cLIS_lig_rec"]
            == pytest.approx(expected_cLIS_pep_rec[i], precision)
            for i in range(len(my_data.df))
        ]
    )

    # print([round(val, 5) for val in my_data.df["cLIS_rec_lig"]])
    expected_cLIS_rec_pep = [
        0.14294,
        0.08389,
        0.14442,
        0.154,
        0.69286,
        0.23798,
        0.12417,
        0.23331,
        0.0,
        0.31538,
        0.13867,
        0.17287,
        0.13553,
        0.43783,
        0.70858,
        0.16467,
        0.09306,
        0.11117,
        0.26329,
        0.70835,
        0.16619,
        0.12646,
        0.13417,
        0.41267,
        0.68976,
        0.15817,
        0.13771,
        0.13568,
        0.03583,
        0.26689,
        0.16839,
        0.09458,
        0.15038,
        0.38304,
        0.69278,
        0.1508,
        0.12472,
        0.13104,
        0.22576,
        0.71122,
    ]
    assert np.all(
        [
            my_data.df.iloc[i]["cLIS_rec_lig"]
            == pytest.approx(expected_cLIS_rec_pep[i], precision)
            for i in range(len(my_data.df))
        ]
    )

    docking.plddt_pep(my_data)
    expected_PLDDT_pep = [
        38.68548,
        34.90286,
        44.56024,
        44.12095,
        64.09167,
        42.89524,
        36.03357,
        50.20357,
        34.54952,
        51.87786,
        38.75214,
        36.59929,
        43.41929,
        53.86881,
        68.38476,
        39.91048,
        35.43333,
        43.49667,
        49.22143,
        67.25619,
        37.94833,
        35.90881,
        43.8031,
        53.7331,
        65.19024,
        37.65214,
        34.7769,
        43.45381,
        34.31286,
        50.81452,
        38.81524,
        35.18476,
        44.02405,
        52.70048,
        66.81476,
        38.06857,
        35.42,
        44.11119,
        47.91,
        67.39405,
    ]
    # print([round(val, 5) for val in my_data.df["plddt_pep"]])

    assert np.all(
        [
            my_data.df.iloc[i]["plddt_pep"]
            == pytest.approx(expected_PLDDT_pep[i], precision)
            for i in range(len(my_data.df))
        ]
    )

    docking.plddt_contact_pep(my_data)
    expected_PLDDT_lig = [
        38.06741,
        35.44222,
        47.15417,
        47.26,
        67.36118,
        42.70375,
        36.72917,
        53.44214,
        30.92,
        54.74652,
        38.22734,
        37.86188,
        45.4325,
        57.87666,
        71.72125,
        40.61562,
        35.691,
        45.97454,
        52.83417,
        71.002,
        36.85348,
        36.41182,
        45.93084,
        58.83923,
        69.55937,
        36.55833,
        35.93,
        45.61167,
        35.64,
        52.9364,
        39.26715,
        35.50375,
        46.3125,
        57.54462,
        70.56333,
        37.05957,
        35.337,
        46.10333,
        52.07364,
        71.89188,
    ]
    # print([round(val, 5) for val in my_data.df["plddt_contact_lig"]])

    assert np.all(
        [
            my_data.df.iloc[i]["plddt_contact_lig"]
            == pytest.approx(expected_PLDDT_lig[i], precision)
            for i in range(len(my_data.df))
        ]
    )

    expected_PLDDT_rec = [
        38.19222,
        35.376,
        47.13417,
        47.318,
        67.335,
        42.70813,
        36.95231,
        54.24,
        36.345,
        54.73131,
        37.93311,
        37.8425,
        45.31,
        57.724,
        71.745,
        40.585,
        35.99833,
        45.11546,
        53.6775,
        70.7175,
        37.16042,
        36.15454,
        45.72583,
        59.06846,
        69.85334,
        36.5225,
        35.17445,
        45.74167,
        32.516,
        52.8524,
        39.39667,
        35.46,
        46.16417,
        56.47615,
        70.00937,
        36.82826,
        35.67,
        46.32667,
        51.75273,
        71.735,
    ]
    # print([round(val, 5) for val in my_data.df["plddt_contact_rec"]])

    assert np.all(
        [
            my_data.df.iloc[i]["plddt_contact_rec"]
            == pytest.approx(expected_PLDDT_rec[i], precision)
            for i in range(len(my_data.df))
        ]
    )


AF3_DIR = os.path.join(TEST_FILE_PATH, "af3_local_prot_pep_complex")


@pytest.fixture
def af3_data():
    return af_analysis.Data(AF3_DIR, format="AF3_local", verbose=False)


def test_pae_contact_pep(af3_data):
    docking.pae_contact_pep(af3_data)
    docking.pae_pep(af3_data)
    df = af3_data.df
    expected_pep_rec = [17.443, 18.618, 18.303, 9.407, 10.321]
    assert np.allclose(df["PAE_contact_pep_rec"], expected_pep_rec, atol=1e-3)
    expected_rec_pep = [14.477, 15.670, 15.667, 6.857, 7.882]
    assert np.allclose(df["PAE_contact_rec_pep"], expected_rec_pep, atol=1e-3)
    # Contacts are the confident part of the interface.
    assert (df["PAE_contact_pep_rec"] < df["PAE_pep_rec"]).all()


def test_pae_contact_pep_missing_pdb(af3_data):
    af3_data.df.loc[0, "pdb"] = None
    docking.pae_contact_pep(af3_data)
    assert pd.isna(af3_data.df.loc[0, "PAE_contact_pep_rec"])


def test_iLIS_lig(af3_data):
    docking.iLIS_lig(af3_data)
    df = af3_data.df
    for col in ["LIS_rec_pep", "cLIS_rec_lig", "iLIS_rec_lig", "iLIS_lig_rec"]:
        assert df[col].notna().all(), col
    # iLIS is the geometric mean of LIS and cLIS.
    expected = np.sqrt(df["LIS_rec_pep"] * df["cLIS_rec_lig"])
    assert np.allclose(df["iLIS_rec_lig"], expected, atol=1e-6)


def test_ipTM_d0_lig(af3_data):
    docking.ipTM_d0_lig(af3_data)
    df = af3_data.df
    assert df["ipTM_d0_lig"].iloc[0] == pytest.approx(0.17663, abs=1e-4)
    assert df["ipTM_d0_rec_lig"].iloc[0] == pytest.approx(df["ipTM_d0_A_B"].iloc[0])
    assert df["ipTM_d0_lig_rec"].iloc[0] == pytest.approx(df["ipTM_d0_B_A"].iloc[0])
    # The global score only aggregates inter-chain blocks (equal-size blocks
    # A-B and B-A, so it is their mean).
    assert df["ipTM_d0"].iloc[0] == pytest.approx(
        (df["ipTM_d0_A_B"].iloc[0] + df["ipTM_d0_B_A"].iloc[0]) / 2
    )
    assert df["ipTM_d0"].iloc[0] < df["ipTM_d0_A_A"].iloc[0]


def test_ipTM_d0_lig_weighted(af3_data):
    docking.ipTM_d0_lig(af3_data, weight_avg=True)
    assert af3_data.df["ipTM_d0_lig"].between(0, 1).all()


def test_ipSAE_lig(af3_data):
    docking.ipSAE_lig(af3_data)
    assert af3_data.df["ipSAE_lig"].iloc[0] == pytest.approx(0.012467, abs=1e-5)
    assert af3_data.df["ipSAE_lig"].between(0, 1).all()
    docking.ipSAE_lig(af3_data, weight_avg=True)
    assert af3_data.df["ipSAE_lig"].between(0, 1).all()


def test_ipTM_d0_interface_lig(af3_data):
    docking.ipTM_d0_interface_lig(af3_data)
    df = af3_data.df
    assert df["ipTM_interface_lig"].iloc[0] == pytest.approx(0.34603, abs=1e-4)
    assert df["ipTM_interface_lig"].between(0, 1).all()
    docking.ipTM_d0_interface_lig(af3_data, weight_avg=True)
    assert df["ipTM_interface_lig"].notna().all()


def test_ipTM_between_chains(af3_data):
    docking.ipTM_between_chains(af3_data, ["A", "B"])
    expected = [row[0][1] for row in af3_data.df["chain_pair_iptm"]]
    assert np.allclose(af3_data.df["A-B_ipTM"], expected)
