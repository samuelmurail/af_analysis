#!/usr/bin/env python3
# coding: utf-8

"""Tests for the plotting and notebook helpers of Data and af_analysis.plot."""

import logging
import os

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pytest

import af_analysis
from af_analysis import plot, sequence
from af_analysis import data as data_mod

from .data_files import TEST_FILE_PATH

CF_DIR = os.path.join(TEST_FILE_PATH, "beta_amyloid_dimer_cf_1.5.5")
AF3_DIR = os.path.join(TEST_FILE_PATH, "af3_local_prot_pep_complex")


@pytest.fixture(autouse=True)
def _close_figures():
    yield
    plt.close("all")


@pytest.fixture
def cf_data():
    return af_analysis.Data(CF_DIR, verbose=False)


@pytest.fixture
def no_display(monkeypatch):
    """`display` only exists inside IPython; provide a stub."""
    shown = []
    for mod in (plot, data_mod):
        monkeypatch.setattr(mod, "display", shown.append, raising=False)
    monkeypatch.setattr(plt, "show", lambda *a, **k: None)
    return shown


def test_plot_pae(cf_data):
    index = int(cf_data.df["data_file"].notna().idxmax())
    fig, ax = cf_data.plot_pae(index)
    image = ax.get_images()[0].get_array()
    n_res = sum(cf_data.chain_length[cf_data.df.iloc[index]["query"]])
    assert image.shape == (n_res, n_res)


def test_plot_plddt(cf_data):
    fig, ax = cf_data.plot_plddt([0, 1])
    assert len(ax.get_lines()) == 2
    assert ax.get_ylim() == (0, 100)
    fig, ax = cf_data.plot_plddt()
    assert len(ax.get_lines()) >= len(cf_data.df)


def test_plot_maxscore_as_col(cf_data):
    fig, ax = cf_data.plot_maxscore_as_col("pLDDT", "recycle")
    assert len(ax.get_lines()) >= 1


def test_keep_last_recycle():
    my_data = af_analysis.Data()
    my_data.read_directory(CF_DIR, keep_recycles=True, verbose=False)
    n_all = len(my_data.df)
    my_data.keep_last_recycle()
    df = my_data.df
    assert len(df) < n_all
    last = df.groupby(["query", "seed", "model", "weight"])["recycle"].nunique()
    assert (last == 1).all()


def test_count_msa_seq(cf_data):
    counts = cf_data.count_msa_seq()
    query = cf_data.df["query"].iloc[0]
    assert set(counts[query]) == set(cf_data.chains[query])
    # Homodimer: both copies share the same MSA block, so the same count.
    assert counts[query]["A"] == counts[query]["B"] > 0
    with open(os.path.join(CF_DIR, "beta_amyloid_dimer_d2fa3_0.a3m")) as f:
        n_seq = sum(line.startswith(">") for line in f)
    assert counts[query]["A"] <= n_seq


def test_msa_chain_blocks(cf_data):
    query = cf_data.df["query"].iloc[0]
    # Homodimer header: one 42-residue block shared by both chains.
    assert cf_data._msa_chain_blocks(query, "#42\t2\n", 42) == [(42, ["A", "B"])]
    # Without a header the identical chains are grouped by length.
    assert cf_data._msa_chain_blocks(query, None, 42) == [(42, ["A", "B"])]
    # Full-width MSA without a header: one block per chain.
    assert cf_data._msa_chain_blocks(query, None, 84) == [(42, ["A"]), (42, ["B"])]
    # A header that does not fit the MSA width is ignored.
    assert cf_data._msa_chain_blocks(query, "#10,32\t1,1\n", 84) == [
        (42, ["A"]),
        (42, ["B"]),
    ]


def test_msa_chain_blocks_heteromer():
    my_data = af_analysis.Data()
    my_data.chains = {"q": ["A", "B", "C"]}
    my_data.chain_length = {"q": [10, 10, 5]}
    # A2B1 complex: A and B are copies of one 10-residue chain.
    assert my_data._msa_chain_blocks("q", "#10,5\t2,1\n", 15) == [
        (10, ["A", "B"]),
        (5, ["C"]),
    ]


def test_plot_msa(cf_data, no_display):
    cf_data.plot_msa()
    assert plt.get_fignums()


def test_plot_msa_v2_with_chains():
    a3m = os.path.join(CF_DIR, "beta_amyloid_dimer_d2fa3_0.a3m")
    with open(a3m) as f:
        lines = f.readlines()[1:]
    seqs, _, _ = sequence.parse_a3m(a3m_lines=lines, filter_qid=0.15, filter_cov=0.4)
    msa = sequence.convert_aa_msa(seqs)
    half = msa.shape[1] // 2
    feature_dict = {
        "msa": msa,
        "num_alignments": len(seqs),
        "asym_id": np.array([1.0] * half + [2.0] * (msa.shape[1] - half)),
    }
    fig = plot.plot_msa_v2(feature_dict, sort_lines=False)
    assert fig is not None


def test_show_info(cf_data, no_display):
    plot.show_info(cf_data)
    assert len(no_display) == 2


def test_show_plot_info(cf_data, no_display):
    cf_data.show_plot_info()
    assert len(no_display) == 2


def test_show_3d_without_pdb(cf_data):
    cf_data.df.loc[0, "pdb"] = None
    assert cf_data.show_3d(0) == (None, None)


def test_plot_pae_without_data_file(cf_data):
    cf_data.df.loc[0, "data_file"] = None
    assert cf_data.plot_pae(0) is None


def test_show_log():
    root = logging.getLogger()
    handlers = list(root.handlers)
    level = root.level
    try:
        root.handlers = []
        af_analysis.show_log()
        assert root.level == logging.INFO
        assert len(root.handlers) == 1
    finally:
        root.handlers = handlers
        root.setLevel(level)
