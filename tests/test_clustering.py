#!/usr/bin/env python3
# coding: utf-8

import os
import pytest
import numpy as np
import af_analysis
from af_analysis import clustering

from .data_files import TEST_FILE_PATH
from unittest.mock import patch


@patch("matplotlib.pyplot.show")
def test_cf_1_5_5_relax_new_clust(mock_show):
    data_path = os.path.join(TEST_FILE_PATH, "beta_amyloid_dimer_cf_1.5.5")

    my_data = af_analysis.Data(data_path)

    assert "cluster" not in my_data.df.columns
    clustering.hierarchical(my_data.df, threshold=0.3, MDS_coors=False, rmsd_scale=True)
    assert "cluster" in my_data.df.columns

    clust_num = len(my_data.df["cluster"].unique())
    assert clust_num == 6
    assert list(my_data.df["cluster"]) == [
        3,
        2,
        1,
        1,
        1,
        4,
        2,
        1,
        5,
        6,
        3,
        2,
        1,
        1,
        1,
        2,
        2,
        1,
        1,
        1,
        3,
        2,
        1,
        1,
        1,
        3,
        2,
        1,
        5,
        6,
        4,
        2,
        1,
        1,
        1,
        3,
        2,
        1,
        1,
        1,
    ]

    clustering.hierarchical(
        my_data.df,
        MDS_coors=False,
    )
    clust_num = len(my_data.df["cluster"].unique())
    assert clust_num == 18
    print([i for i in my_data.df["cluster"]])
    assert list(my_data.df["cluster"]) == [
        6,
        7,
        1,
        9,
        2,
        10,
        4,
        11,
        12,
        8,
        6,
        13,
        1,
        3,
        2,
        14,
        15,
        1,
        3,
        2,
        5,
        4,
        1,
        3,
        2,
        5,
        7,
        1,
        16,
        8,
        17,
        18,
        1,
        3,
        2,
        5,
        4,
        1,
        3,
        2,
    ]

    assert "MDS 1" not in my_data.df.columns
    assert "MDS 2" not in my_data.df.columns
    assert "MDS 3" not in my_data.df.columns
    clustering.hierarchical(
        my_data.df,
    )
    assert "MDS 1" in my_data.df.columns
    assert "MDS 2" in my_data.df.columns

    # Can't check results of MDS 1 and MDS 2 as they seem to be random

    clustering.hierarchical(
        my_data.df,
        MDS_coors=False,
        align_selection="backbone and chainID A",
        distance_selection="backbone and chainID B",
    )
    clust_num = len(my_data.df["cluster"].unique())
    assert clust_num == 23


def test_hierarchical_interleaved_queries_missing_pdb():
    """Cluster/MDS values must land on the right rows when queries are
    interleaved and a model is missing its pdb in a non-final position."""
    data_path = os.path.join(TEST_FILE_PATH, "af3_local_prot_pep_complex")
    ref = af_analysis.Data(data_path, format="AF3_local", verbose=False)
    clustering.hierarchical(ref.df, show_dendrogram=False, threshold=2.0)
    ref_by_pdb = ref.df.set_index("pdb")[["cluster", "MDS 1"]]

    my_data = af_analysis.Data(data_path, format="AF3_local", verbose=False)
    # Interleave the two queries and drop the pdb of the first row.
    df = my_data.df.iloc[[0, 3, 1, 4, 2]].reset_index(drop=True)
    missing_pdb = df.loc[0, "pdb"]
    df.loc[0, "pdb"] = None
    clustering.hierarchical(df, show_dendrogram=False, threshold=2.0)

    assert len(df) == 5
    assert df["cluster"].isna().iloc[0]
    assert np.isnan(float(df["MDS 1"].iloc[0]))
    assert df["cluster"].iloc[1:].notna().all()
    assert df["MDS 1"].iloc[1:].notna().all()
    # Rows of the untouched query (7adt) keep the same grouping as the
    # reference (labels may be renumbered, MDS is not deterministic).
    rows = df[df["query"].str.startswith("7adt")]
    assert len(rows) == 2
    same_new = rows["cluster"].iloc[0] == rows["cluster"].iloc[1]
    ref_clusters = [ref_by_pdb.loc[p, "cluster"] for p in rows["pdb"]]
    assert same_new == (ref_clusters[0] == ref_clusters[1])
    assert missing_pdb not in df["pdb"].tolist()
