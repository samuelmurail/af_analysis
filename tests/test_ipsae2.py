#!/usr/bin/env python3
# coding: utf-8

"""Compare the ipSAE2 scores with the reference implementation.

The expected values in ``tests/ipsae2_reference.json`` were produced with
`ipSAE2 0.1.13 <https://github.com/DunbrackLab/IPSAE2>`_ (commit ``516dace``),
installed in a separate environment with ``pip install ipsae2``, and run on
every model of the test inputs that provides a PAE file the reference can
read:

``` python
from ipsae.readers import load_model
from ipsae.contacts import prepare_geometry
from ipsae.scores import calculate_scores

model = load_model([structure_file, pae_file])
geometry = prepare_geometry(model.atoms)
scores = calculate_scores(
    model.pae, model.tokens, geometry, model.native, all_pairs=True
)
```

which is what the ``ipsae`` command line runs. The reference cannot read the
``.npy`` PAE of the Chai-1 webserver output, nor the two
``7adt_a_u_no_peptide_msa_can`` models, so those are not covered here.
"""

import json
import os

import numpy as np
import pytest

import af_analysis
from af_analysis import analysis
from af_analysis.analysis import get_pae
from af_analysis.analysis.ipsae2 import ModelTokens, compute_ipSAE2
from .data_files import PYTEST_DIR, TEST_FILE_PATH

with open(os.path.join(PYTEST_DIR, "ipsae2_reference.json")) as ref_file:
    REFERENCE = json.load(ref_file)

DATASETS = sorted({model.split("/")[0] for model in REFERENCE})

# Column of the dataframe holding each value of the reference output. The
# scores are directional: ``12`` is aligned on the first chain of the pair.
COLUMNS = [
    ("ipsae12", "ipSAE2_{1}_{2}"),
    ("ipsae21", "ipSAE2_{2}_{1}"),
    ("n0_12", "n0_{1}_{2}"),
    ("n0_21", "n0_{2}_{1}"),
    ("d0_12", "d0_{1}_{2}"),
    ("d0_21", "d0_{2}_{1}"),
    ("iPAE12", "iPAE_{1}_{2}"),
    ("iPAE21", "iPAE_{2}_{1}"),
    ("n_scored_contact12", "n_contact_{1}_{2}"),
    ("n_scored_contact21", "n_contact_{2}_{1}"),
]

# Molecule types, named differently by the reference implementation.
TYPES = {"prot": "protein", "nuc": "nucleic_acid", "lig": "ligand", "ion": "ion"}
SOURCES = {"ipsae12": "ipSAE2_12", "ipsae21": "ipSAE2_21", None: None}


def load_dataset(dataset):
    """Return the `Data` of a test input directory."""
    return af_analysis.Data(
        os.path.join(TEST_FILE_PATH, dataset),
        format="AF3_local" if dataset.startswith("af3_local") else None,
        verbose=False,
    )


def reference_models(dataset):
    """Yield the reference rows of each model of a test input directory."""
    for model, rows in REFERENCE.items():
        if model.split("/")[0] == dataset:
            yield os.path.join(TEST_FILE_PATH, model), rows


def check(value, expected, label):
    """Check a value against the reference, where `None` means not scored."""
    if expected is None:
        assert value is None or np.isnan(value), label
    else:
        assert value == pytest.approx(expected, abs=1e-6), label


@pytest.mark.parametrize("dataset", DATASETS)
def test_ipSAE2_matches_reference(dataset):
    """Every score of the dataframe matches the reference implementation."""
    my_data = load_dataset(dataset)
    analysis.ipSAE2(my_data, all_pairs=True, details=True)

    checked = 0
    for pdb, rows in reference_models(dataset):
        model = my_data.df[my_data.df["pdb"] == pdb]
        assert len(model) == 1, pdb
        model = model.iloc[0]

        for row in rows:
            for key, template in COLUMNS:
                column = template.replace("{1}", row["chn1"])
                column = column.replace("{2}", row["chn2"])
                assert column in model, f"{pdb} {column}"
                check(model[column], row[key], f"{pdb} {column}")
            checked += 1

        # The score of a model is the best score of its pairs.
        best = max(row["ipsae"] for row in rows if row["ipsae"] is not None)
        assert model["ipSAE2"] == pytest.approx(best, abs=1e-6), pdb

    assert checked == sum(1 for _, rows in reference_models(dataset) for _ in rows)


@pytest.mark.parametrize("dataset", DATASETS)
def test_ipSAE2_pairs_match_reference(dataset):
    """Molecule types, labels and the kept direction match the reference."""
    my_data = load_dataset(dataset)
    files = {
        row["pdb"]: (row["query"], row["data_file"])
        for _, row in my_data.df.iterrows()
        if isinstance(row["pdb"], str)
    }

    for pdb, rows in reference_models(dataset):
        query, data_file = files[pdb]
        tokens = ModelTokens(pdb, my_data.chains[query], my_data.chain_type[query])
        pairs = {
            (pair["name_1"], pair["name_2"]): pair
            for pair in compute_ipSAE2(get_pae(data_file), tokens, all_pairs=True)
        }

        for row in rows:
            pair = pairs[(row["chn1"], row["chn2"])]
            label = f"{pdb} {row['chn1']}-{row['chn2']}"
            assert pair["type_1"] == TYPES[row["type1"]], label
            assert pair["type_2"] == TYPES[row["type2"]], label
            # e.g. ``AA_335`` (335 amino acids) or ``ATP`` for a ligand.
            assert pair["mol_1"] == row["mol1"], label
            assert pair["mol_2"] == row["mol2"], label
            assert pair["ipSAE2_source"] == SOURCES[row["ipsae_source"]], label
            check(pair["ipSAE2"], row["ipsae"], label)


def test_ipSAE2_reference_covers_every_molecule_type():
    """The reference values cover proteins, nucleic acids, ligands and ions."""
    types = {
        row[key]
        for rows in REFERENCE.values()
        for row in rows
        for key in ("type1", "type2")
    }
    assert types == set(TYPES)
