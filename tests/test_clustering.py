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


def test_distance_matrix_selections():
    """Reference values were computed with MDAnalysis."""
    data_path = os.path.join(TEST_FILE_PATH, "beta_amyloid_dimer_cf_1.5.5")
    files = af_analysis.Data(data_path, verbose=False).df["pdb"].tolist()

    matrix, coor = clustering.compute_distance_matrix(files)
    assert coor.model_num == len(files) == 40
    assert matrix.shape == (40, 40)
    assert np.all(np.diag(matrix) == 0) and np.array_equal(matrix, matrix.T)
    assert matrix.max() == pytest.approx(19.358536, abs=1e-4)

    # The returned models are superposed: distances can be computed from them.
    index = coor.get_index_select("backbone")
    diff = coor.models[0].xyz[index] - coor.models[1].xyz[index]
    rmsd = np.sqrt((diff**2).sum(axis=1).mean())
    assert rmsd == pytest.approx(matrix[0, 1], abs=1e-4)

    matrix, _ = clustering.compute_distance_matrix(
        files, "backbone and chain A", "backbone and chain B"
    )
    assert matrix.max() == pytest.approx(31.309138, abs=1e-4)
    # Keywords of the MDAnalysis syntax used by previous versions.
    for keyword in ("chainID", "segid"):
        synonym, _ = clustering.compute_distance_matrix(
            files, f"backbone and {keyword} A", f"backbone and {keyword} B"
        )
        np.testing.assert_array_equal(synonym, matrix)


def test_clustering_errors():
    data_path = os.path.join(TEST_FILE_PATH, "af3_local_prot_pep_complex")
    df = af_analysis.Data(data_path, format="AF3_local", verbose=False).df
    files = df["pdb"].tolist()

    with pytest.raises(clustering.SelectionError, match="Invalid align selection"):
        clustering.compute_distance_matrix(files[:1], "backbon", "backbone")
    with pytest.raises(clustering.SelectionError, match="Invalid align selection"):
        clustering.compute_distance_matrix(files[:1], "(name CA", "backbone")
    with pytest.raises(clustering.SelectionError, match="does not match any atom"):
        clustering.compute_distance_matrix(files[:1], "backbone", "chain Z")
    # Models of different queries do not have the same atoms.
    one_per_query = df.groupby("query")["pdb"].first().tolist()
    with pytest.raises(ValueError, match="Different number of atoms"):
        clustering.read_numerous_pdb(one_per_query)
