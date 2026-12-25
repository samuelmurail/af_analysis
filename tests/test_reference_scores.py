#!/usr/bin/env python3
# coding: utf-8

"""Compare pDockQ2, LIS, ipSAE and reactifpTM with their original methods.

The expected values in ``tests/reference_scores.json`` were produced by the
reference implementations themselves, not by af_analysis. ``benchmark/``
holds the scripts that download each original at a pinned commit and run it
on every model of ``tests/inputs``::

    python benchmark/fetch_originals.py
    benchmark/.venv/bin/python benchmark/generate_references.py

See ``benchmark/README.md`` for what each original is, how it is driven and
where af_analysis knowingly departs from it. The committed JSON keeps this
test offline: it needs neither the network nor the originals.
"""

import json
import os

import numpy as np
import pytest

import af_analysis
from af_analysis import analysis
from .data_files import PYTEST_DIR, TEST_FILE_PATH

with open(os.path.join(PYTEST_DIR, "reference_scores.json")) as ref_file:
    REFERENCE = json.load(ref_file)

# Test input directories, with the format when it cannot be guessed.
DATASETS = {
    "af3_local_prot_pep_complex": "AF3_local",
    "beta_amyloid_dimer_cf_1.5.5": None,
    "boltz_results_prot_dna_ligand": None,
    "boltz2_results_prot_dna_ligand": None,
    "chai1_prot_dna_ligand": None,
    "chai1_webserver_prot_dna_ligand": None,
    "fold_2024_07_01_12_14_prot_dna_zn": None,
    "fold_test_protein_arn_atp_mn": None,
    "protenix_prot_dna_ligand": None,
}

# Every score the originals cover, and what af_analysis has to compute for it.
STEPS = ["pdockq2", "LIS", "ipSAE", "ipTM_d0", "reactifpTM"]


def load(dataset):
    """`Data` of a test input directory, with every compared score computed."""
    data = af_analysis.Data(
        os.path.join(TEST_FILE_PATH, dataset),
        format=DATASETS[dataset],
        verbose=False,
    )
    analysis.compute(data, STEPS, on_error="skip", progress=False)
    return data


def models(data, score):
    """Yield ``(row, reference values)`` of every model with a reference."""
    for _, row in data.df.iterrows():
        if not isinstance(row["pdb"], str):
            continue
        key = os.path.relpath(os.path.realpath(row["pdb"]), TEST_FILE_PATH)
        values = REFERENCE[score].get(key)
        if values is not None:
            yield row, values


@pytest.mark.parametrize("dataset", sorted(DATASETS))
def test_pdockq2_matches_original(dataset):
    """pdockq2_<chain> matches the Elofsson lab pdockq2.py, chain by chain."""
    data = load(dataset)
    checked = 0
    for row, values in models(data, "pdockq2"):
        for chain, expected in values["pdockq2"].items():
            column = f"pdockq2_{chain}"
            assert column in row, column
            assert row[column] == pytest.approx(expected, abs=1e-6), column
            checked += 1
    if not checked:
        pytest.skip("the original reads PDB only, and this dataset has none")


@pytest.mark.parametrize("dataset", sorted(DATASETS))
def test_LIS_matches_original(dataset):
    """Every cell of the LIS matrix matches the AFM-LIS notebook."""
    data = load(dataset)
    checked = 0
    for row, values in models(data, "lis"):
        chains = data.chains[row["query"]]
        matrix = np.asarray(row["LIS"])
        for pair, expected in values["pairs"].items():
            chain_i, chain_j = pair.split("_")
            i, j = chains.index(chain_i), chains.index(chain_j)
            assert matrix[i][j] == pytest.approx(expected["LIS"], abs=1e-6), pair
            checked += 1
    if not checked:
        pytest.skip("this dataset has no PAE, so the original scores nothing")


@pytest.mark.parametrize("dataset", sorted(DATASETS))
def test_ipSAE_matches_original(dataset):
    """ipSAE and ipTM_d0 match ipsae.py, which prints them to 6 decimals.

    Only the directional rows of its table are compared: the ``max`` rows are
    the better of the two directions, which af_analysis does not store.
    """
    data = load(dataset)
    checked = 0
    for row, values in models(data, "ipsae"):
        for entry in values["rows"]:
            if entry["Type"] != "asym":
                continue
            pair = f"{entry['Chn1']}_{entry['Chn2']}"
            for column, expected in [
                (f"ipSAE_{pair}", entry["ipSAE"]),
                (f"ipTM_d0_{pair}", entry["ipTM_d0chn"]),
            ]:
                assert column in row, column
                assert row[column] == pytest.approx(expected, abs=1e-6), column
                checked += 1
    if not checked:
        pytest.skip("ipsae.py cannot read this dataset")


@pytest.mark.parametrize("dataset", sorted(DATASETS))
def test_reactifpTM_matches_original(dataset):
    """reactifpTM matches hlasimpk/reactifptm, which rounds to 3 decimals.

    Only the models the two score on the same tokens are compared: the
    original drops ligands and ions, where af_analysis keeps one token per
    heavy atom, which changes both d0 and the contacts. That difference is
    measured by ``test_reactifpTM_ligand_difference_stays_small``.
    """
    data = load(dataset)
    checked = 0
    for row, values in models(data, "reactifptm"):
        if values["n_token"] != sum(data.chain_length[row["query"]]):
            continue  # the original dropped tokens af_analysis keeps
        assert row["reactifpTM"] == pytest.approx(values["reactifptm"], abs=1e-3)
        for pair, expected in values["pairwise"].items():
            chain_i, chain_j = pair.split("-")
            column = f"reactifpTM_{chain_i}_{chain_j}"
            assert column in row, column
            assert row[column] == pytest.approx(expected, abs=1e-3), column
            checked += 1
    if not checked:
        pytest.skip("the original scores no model of this dataset on our tokens")


def test_reactifpTM_ligand_difference_stays_small():
    """Dropping the ligands, as the original does, barely moves the score.

    af_analysis gives a ligand or an ion one token per heavy atom while the
    original drops them, so d0 and the contact mask differ on those models.
    The gap is small, and this pins it: a change that widens it is a
    regression, not a new convention.
    """
    worst = 0.0
    compared = 0
    for dataset in DATASETS:
        data = load(dataset)
        for row, values in models(data, "reactifptm"):
            if values["n_token"] == sum(data.chain_length[row["query"]]):
                continue
            worst = max(worst, abs(row["reactifpTM"] - values["reactifptm"]))
            compared += 1
    assert compared > 0, "no model with a ligand was compared"
    assert worst < 0.02, f"reactifpTM drifts by {worst:.3f} on models with a ligand"


def test_reference_covers_every_score():
    """The committed JSON holds values for all four originals."""
    assert set(REFERENCE) == {"pdockq2", "lis", "ipsae", "reactifptm"}
    for score, values in REFERENCE.items():
        assert values, f"no reference value for {score}"
        # An entry that failed to score is not stored.
        assert not any("error" in entry for entry in values.values()), score
