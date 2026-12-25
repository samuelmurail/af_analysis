#!/usr/bin/env python3
# coding: utf-8

import os
import json
import numpy as np

import af_analysis
from af_analysis import analysis
from .data_files import TEST_FILE_PATH


def test_cf_1_5_5_relax():
    data_path = os.path.join(TEST_FILE_PATH, "beta_amyloid_dimer_cf_1.5.5")

    my_data = af_analysis.Data(data_path)

    assert my_data.format == "colabfold_1.5"
    assert len(my_data.df) == 40
    print(my_data.df.columns)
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
    assert my_data.chain_type[query] == ["protein", "protein"]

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


def test_af3_webserver():
    data_path = os.path.join(TEST_FILE_PATH, "fold_2024_07_01_12_14_prot_dna_zn")

    my_data = af_analysis.Data(data_path)

    assert my_data.format == "AF3_webserver"
    assert len(my_data.df) == 5
    assert (
        my_data.df.columns
        == np.array(
            [
                "pdb",
                "query",
                "model",
                "data_file",
                "chain_iptm",
                "chain_pair_iptm",
                "chain_pair_pae_min",
                "chain_ptm",
                "fraction_disordered",
                "has_clash",
                "ipTM",
                "num_recycles",
                "pTM",
                "ranking_confidence",
                "format",
            ]
        )
    ).all()

    query = my_data.df.iloc[0]["query"]

    assert my_data.chain_length[query] == [90, 1, 1, 1, 11, 11]
    assert my_data.chains[query] == ["A", "B", "C", "D", "E", "F"]
    assert my_data.chain_type[query] == [
        "protein",
        "ligand",
        "ligand",
        "ligand",
        "nucleic_acid",
        "nucleic_acid",
    ]

    # There should be 0 relaxed structures

    assert "relaxed_pdb" not in my_data.df.columns
    print(my_data.df.iloc[:, :])
    assert list(my_data.df["num_recycles"]) == [10] * 5

    assert list(my_data.df["ipTM"]) == [0.93, 0.94, 0.93, 0.93, 0.93]


def test_af3_webserver_protein_rna_ligand_ion():
    data_path = os.path.join(TEST_FILE_PATH, "fold_test_protein_arn_atp_mn")

    my_data = af_analysis.Data(data_path)

    assert my_data.format == "AF3_webserver"
    assert len(my_data.df) == 5
    assert (
        my_data.df.columns
        == np.array(
            [
                "pdb",
                "query",
                "model",
                "data_file",
                "chain_iptm",
                "chain_pair_iptm",
                "chain_pair_pae_min",
                "chain_ptm",
                "fraction_disordered",
                "has_clash",
                "ipTM",
                "num_recycles",
                "pTM",
                "ranking_confidence",
                "format",
            ]
        )
    ).all()

    query = my_data.df.iloc[0]["query"]

    assert my_data.chain_length[query] == [440, 27, 1, 5]
    assert my_data.chains[query] == ["A", "B", "C", "D"]
    assert my_data.chain_type[query] == [
        "protein",
        "ligand",
        "ligand",
        "nucleic_acid",
    ]

    # There should be 0 relaxed structures

    assert "relaxed_pdb" not in my_data.df.columns
    assert list(my_data.df["num_recycles"]) == [10] * 5
    assert list(my_data.df["ipTM"]) == [0.97, 0.95, 0.95, 0.95, 0.95]
    assert list(my_data.df["ranking_confidence"]) == [0.97, 0.96, 0.95, 0.95, 0.95]


def test_af3_local():
    data_path = os.path.join(TEST_FILE_PATH, "af3_local_prot_pep_complex")

    my_data = af_analysis.Data(data_path, format="AF3_local")

    assert my_data.format == "AF3_local"
    assert len(my_data.df) == 5
    assert (
        my_data.df.columns
        == np.array(
            [
                "pdb",
                "query",
                "seed_sample",
                "data_file",
                "chain_iptm",
                "chain_pair_iptm",
                "chain_pair_pae_min",
                "chain_ptm",
                "fraction_disordered",
                "has_clash",
                "ipTM",
                "pTM",
                "ranking_confidence",
                "format",
            ]
        )
    ).all()

    query = my_data.df.iloc[0]["query"]

    assert my_data.chain_length[query] == [335, 18]
    assert my_data.chains[query] == ["A", "B"]
    assert my_data.chain_type[query] == ["protein", "protein"]

    # There should be 0 relaxed structures

    assert "relaxed_pdb" not in my_data.df.columns
    print(my_data.df.iloc[:, :])

    assert list(my_data.df["ipTM"]) == [0.41, 0.31, 0.34, 0.53, 0.5]


def test_boltz1():
    data_path = os.path.join(TEST_FILE_PATH, "boltz_results_prot_dna_ligand")

    my_data = af_analysis.Data(data_path)

    assert my_data.format == "boltz1"
    assert len(my_data.df) == 2
    print(my_data.df.columns)
    assert (
        my_data.df.columns
        == np.array(
            [
                "pdb",
                "query",
                "model",
                "plddt",
                "data_file",
                "pde",
                "confidence_score",
                "pTM",
                "ipTM",
                "ligand_iptm",
                "protein_iptm",
                "complex_plddt",
                "complex_iplddt",
                "complex_pde",
                "complex_ipde",
                "chains_ptm",
                "pair_chains_iptm",
                "ranking_confidence",
                "format",
            ]
        )
    ).all()

    query = my_data.df.iloc[0]["query"]

    assert my_data.chain_length[query] == [586, 26, 13, 13, 19]
    assert my_data.chains[query] == ["A", "B", "C", "D", "E"]
    assert my_data.chain_type[query] == [
        "protein",
        "nucleic_acid",
        "nucleic_acid",
        "nucleic_acid",
        "ligand",
    ]

    # There should be 0 relaxed structures

    assert "relaxed_pdb" not in my_data.df.columns
    print(my_data.df.iloc[:, :])
    assert list(my_data.df["model"]) == list(range(2))
    print(my_data.df["ipTM"])
    expected_iptm = [0.967552, 0.968439]

    precision = 0.01

    np.testing.assert_allclose(
        np.array(list(my_data.df["ipTM"])), np.array(expected_iptm), atol=precision
    )


def test_chai1():
    data_path = os.path.join(TEST_FILE_PATH, "chai1_prot_dna_ligand")

    my_data = af_analysis.Data(data_path)

    assert my_data.format == "chai1"
    assert len(my_data.df) == 5
    print(my_data.df.columns)
    assert (
        my_data.df.columns
        == np.array(
            [
                "pdb",
                "model",
                "ranking_confidence",
                "pTM",
                "ipTM",
                "per_chain_ptm",
                "per_chain_pair_iptm",
                "has_inter_chain_clashes",
                "chain_chain_clashes",
                "query",
                "format",
            ]
        )
    ).all()

    query = my_data.df.iloc[0]["query"]

    assert my_data.chain_length[query] == [586, 26, 13, 13, 19]
    assert my_data.chains[query] == ["A", "B", "C", "D", "E"]
    assert my_data.chain_type[query] == [
        "protein",
        "nucleic_acid",
        "nucleic_acid",
        "nucleic_acid",
        "ligand",
    ]

    # There should be 0 relaxed structures

    assert "relaxed_pdb" not in my_data.df.columns
    print(my_data.df.iloc[:, :])
    assert list(my_data.df["model"]) == list(range(5))
    print(my_data.df["ipTM"])
    expected_iptm = [0.954016, 0.953741, 0.953701, 0.953696, 0.953734]

    precision = 0.01

    np.testing.assert_allclose(
        np.array(list(my_data.df["ipTM"])), np.array(expected_iptm), atol=precision
    )


def test_chai1_local_pae(tmp_path):
    """A local chai-lab run that wrote its PAE: the file is picked up."""
    import shutil

    data_path = os.path.join(TEST_FILE_PATH, "chai1_prot_dna_ligand")
    run_dir = tmp_path / "chai1_run"
    run_dir.mkdir()
    # msa_depth.pdf is what marks a local chai-lab run.
    for name in ["pred.model_idx_0.cif", "scores.model_idx_0.npz", "msa_depth.pdf"]:
        shutil.copy(os.path.join(data_path, name), run_dir / name)

    # Without a PAE file, there is nothing to read.
    assert "data_file" not in af_analysis.Data(str(run_dir), verbose=False).df.columns

    # chai-lab names it pae.model_idx_<n>.npy or pae.model_idx_<n>.rank_<r>.npy.
    tokens = 657
    pae = np.zeros((tokens, tokens), dtype=np.float32)
    np.save(run_dir / "pae.model_idx_0.rank_0.npy", pae)

    my_data = af_analysis.Data(str(run_dir), verbose=False)
    assert my_data.format == "chai1"
    assert my_data.df["data_file"].iloc[0].endswith("pae.model_idx_0.rank_0.npy")

    # A PAE score now runs instead of being skipped.
    assert analysis.compute(my_data, "ipSAE", on_error="skip") == {}
    assert "ipSAE_A_B" in my_data.df.columns


def test_chai1_webserver():
    data_path = os.path.join(TEST_FILE_PATH, "chai1_webserver_prot_dna_ligand")

    my_data = af_analysis.Data(data_path)

    assert my_data.format == "chai1"
    assert len(my_data.df) == 5
    print(my_data.df.columns)
    assert (
        my_data.df.columns
        == np.array(
            [
                "pdb",
                "model",
                "ranking_confidence",
                "pTM",
                "ipTM",
                "per_chain_ptm",
                "per_chain_pair_iptm",
                "has_inter_chain_clashes",
                "chain_chain_clashes",
                "data_file",
                "query",
                "format",
            ]
        )
    ).all()

    query = my_data.df.iloc[0]["query"]

    assert my_data.chain_length[query] == [586, 26, 13, 13, 19]
    assert my_data.chains[query] == ["A", "B", "C", "D", "E"]
    assert my_data.chain_type[query] == [
        "protein",
        "nucleic_acid",
        "nucleic_acid",
        "nucleic_acid",
        "ligand",
    ]

    # There should be 0 relaxed structures

    assert "relaxed_pdb" not in my_data.df.columns
    print(my_data.df.iloc[:, :])
    assert list(my_data.df["model"]) == list(range(5))
    print(my_data.df["ipTM"])
    expected_iptm = [0.918220, 0.918036, 0.917979, 0.917922, 0.917824]

    precision = 0.01

    np.testing.assert_allclose(
        np.array(list(my_data.df["ipTM"])), np.array(expected_iptm), atol=precision
    )


def test_boltz1_pde_column_points_to_pde_file():
    data_path = os.path.join(TEST_FILE_PATH, "boltz_results_prot_dna_ligand")
    my_data = af_analysis.Data(data_path, verbose=False)
    for path in my_data.df["pde"]:
        assert os.path.basename(path).startswith("pde_")


def test_protenix():
    data_path = os.path.join(TEST_FILE_PATH, "protenix_prot_dna_ligand")

    my_data = af_analysis.Data(data_path)

    assert my_data.format == "protenix"
    assert len(my_data.df) == 2
    print(my_data.df.columns)
    assert (
        my_data.df.columns
        == np.array(
            [
                "pdb",
                "query",
                "seed",
                "model",
                "data_file",
                "pLDDT",
                "gpde",
                "pTM",
                "ipTM",
                "chain_ptm",
                "chain_iptm",
                "chain_pair_iptm",
                "chain_plddt",
                "has_clash",
                "num_recycles",
                "disorder",
                "ranking_confidence",
                "format",
            ]
        )
    ).all()

    query = my_data.df.iloc[0]["query"]

    assert query == "prot_dna_ligand"
    assert list(my_data.df["seed"]) == [101, 101]
    assert list(my_data.df["model"]) == list(range(2))

    assert my_data.chain_length[query] == [586, 26, 13, 13, 19]
    assert my_data.chains[query] == ["A", "B", "C", "D", "E"]
    assert my_data.chain_type[query] == [
        "protein",
        "nucleic_acid",
        "nucleic_acid",
        "nucleic_acid",
        "ligand",
    ]

    assert "relaxed_pdb" not in my_data.df.columns

    # No `full_data_sample_*.json` file (Protenix default): no PAE available
    assert my_data.df["data_file"].isna().all()

    expected_iptm = [0.9676, 0.9584]
    precision = 0.01

    np.testing.assert_allclose(
        np.array(list(my_data.df["ipTM"])), np.array(expected_iptm), atol=precision
    )

    # Protenix stores the pLDDT (in percent) in the B-factor of the cif files
    plddt = my_data.get_plddt(0)
    assert plddt is not None
    assert len(plddt) == sum(my_data.chain_length[query])
    assert plddt.min() >= 0 and plddt.max() <= 100


def test_protenix_entry_points():
    """Protenix output can be read from any level of its output tree."""

    base_path = os.path.join(TEST_FILE_PATH, "protenix_prot_dna_ligand")

    for sub_path in [
        "prot_dna_ligand",
        os.path.join("prot_dna_ligand", "seed_101"),
        os.path.join("prot_dna_ligand", "seed_101", "predictions"),
    ]:
        my_data = af_analysis.Data(os.path.join(base_path, sub_path), verbose=False)
        assert my_data.format == "protenix"
        assert len(my_data.df) == 2
        assert my_data.df.iloc[0]["query"] == "prot_dna_ligand"


def test_protenix_forced_format():
    data_path = os.path.join(TEST_FILE_PATH, "protenix_prot_dna_ligand")
    my_data = af_analysis.Data(data_path, format="protenix", verbose=False)
    assert my_data.format == "protenix"
    assert len(my_data.df) == 2


def test_protenix_pae(tmp_path):
    """Protenix stores the PAE matrix as `token_pair_pae`."""

    pae = [[0.5, 3.2], [3.1, 0.6]]
    json_path = tmp_path / "query_full_data_sample_0.json"
    with open(json_path, "w") as f_out:
        json.dump({"token_pair_pae": pae, "contact_probs": [[1, 0], [0, 1]]}, f_out)

    np.testing.assert_allclose(analysis.get_pae(str(json_path)), np.array(pae))


def test_boltz2_affinity():
    """Boltz-2 affinity scores are read, Boltz-1 output is unaffected."""

    data_path = os.path.join(TEST_FILE_PATH, "boltz2_results_prot_dna_ligand")

    my_data = af_analysis.Data(data_path)

    assert my_data.format == "boltz1"
    assert len(my_data.df) == 1

    for col in [
        "affinity_pred_value",
        "affinity_probability_binary",
        "affinity_pred_value1",
        "affinity_probability_binary1",
        "affinity_pred_value2",
        "affinity_probability_binary2",
    ]:
        assert col in my_data.df.columns

    np.testing.assert_allclose(
        my_data.df.iloc[0]["affinity_pred_value"], -0.7843, atol=0.0001
    )
    np.testing.assert_allclose(
        my_data.df.iloc[0]["affinity_probability_binary"], 0.8412, atol=0.0001
    )

    # Boltz-1 output has no affinity file and keeps its columns unchanged
    boltz1_path = os.path.join(TEST_FILE_PATH, "boltz_results_prot_dna_ligand")
    boltz1_data = af_analysis.Data(boltz1_path, verbose=False)
    assert "affinity_pred_value" not in boltz1_data.df.columns


def test_boltz2_format_alias():
    data_path = os.path.join(TEST_FILE_PATH, "boltz2_results_prot_dna_ligand")
    my_data = af_analysis.Data(data_path, format="boltz2", verbose=False)
    assert len(my_data.df) == 1


def test_protenix_extract_data_without_full_data():
    """`extract_data()` is a no-op when no data file is available."""

    data_path = os.path.join(TEST_FILE_PATH, "protenix_prot_dna_ligand")
    my_data = af_analysis.Data(data_path, verbose=False)

    columns = list(my_data.df.columns)
    my_data.extract_data()
    assert list(my_data.df.columns) == columns
