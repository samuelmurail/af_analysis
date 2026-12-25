#!/usr/bin/env python3
# coding: utf-8

"""Reader for `Protenix <https://github.com/bytedance/Protenix>`_ output.

Protenix (ByteDance) writes its predictions with ``runner/dumper.py`` using
the following layout::

    <base_dir>/<dataset_name>/<sample_name>/seed_<seed>/predictions/
        <sample_name>_sample_<rank>.cif
        <sample_name>_summary_confidence_sample_<rank>.json
        <sample_name>_full_data_sample_<rank>.json   # only if need_atom_confidence

The ``*_summary_confidence_sample_*.json`` files contain scalar scores
(``plddt``, ``gpde``, ``ptm``, ``iptm``, ``ranking_score``, ``has_clash``, ...)
as well as chain based scores (``chain_ptm``, ``chain_pair_iptm``, ...).

The ``*_full_data_sample_*.json`` files are only written when Protenix is run
with ``need_atom_confidence=True``. They hold the matrices, in particular
``token_pair_pae`` which is used as the PAE matrix by ``af_analysis``.

The pLDDT values are stored in the B-factor column of the ``.cif`` files
(as percentages), as done by AF3.
"""

import os
import re
import glob
import json
import logging

import pandas as pd

logger = logging.getLogger(__name__)

# <sample_name>_summary_confidence_sample_<rank>.json
SUMMARY_PATTERN = "*_summary_confidence_sample_*.json"
SUMMARY_RE = re.compile(r"^(?P<name>.+)_summary_confidence_sample_(?P<rank>\d+)\.json$")

# Relative glob patterns, tried from the given directory. They allow the user
# to point either at the `predictions` directory itself, at the `seed_*`
# directory, at the sample directory, at the dataset directory or at the
# Protenix base output directory.
_REL_PATTERNS = [
    SUMMARY_PATTERN,
    os.path.join("predictions", SUMMARY_PATTERN),
    os.path.join("seed_*", "predictions", SUMMARY_PATTERN),
    os.path.join("*", "seed_*", "predictions", SUMMARY_PATTERN),
    os.path.join("*", "*", "seed_*", "predictions", SUMMARY_PATTERN),
]


def find_summary_files(directory):
    """Find the Protenix summary confidence files of a directory.

    The search is done at the different depths of the Protenix output tree,
    and stops at the first depth with a match.

    Parameters
    ----------
    directory : str
        Path to the directory to search.

    Returns
    -------
    list of str
        Paths of the ``*_summary_confidence_sample_*.json`` files.
    """

    for rel_pattern in _REL_PATTERNS:
        files = [
            path
            for path in glob.glob(os.path.join(directory, rel_pattern))
            if not os.path.basename(path).startswith(".")
        ]
        if files:
            return sorted(files)

    return []


def is_protenix_dir(directory):
    """Check if a directory contains Protenix predictions.

    Parameters
    ----------
    directory : str
        Path to the directory to check.

    Returns
    -------
    bool
        ``True`` if Protenix summary confidence files were found.
    """

    return len(find_summary_files(directory)) > 0


def _get_seed(summary_path):
    """Extract the seed from a Protenix ``seed_<seed>`` directory name."""

    # .../<sample_name>/seed_<seed>/predictions/<file>.json
    seed_dir = os.path.basename(os.path.dirname(os.path.dirname(summary_path)))
    if seed_dir.startswith("seed_"):
        try:
            return int(seed_dir[len("seed_") :])
        except ValueError:
            return None
    return None


def _get_query(summary_path, sample_name):
    """Extract the query name from a Protenix output path."""

    # .../<sample_name>/seed_<seed>/predictions/<file>.json
    seed_dir_path = os.path.dirname(os.path.dirname(summary_path))
    if os.path.basename(seed_dir_path).startswith("seed_"):
        return os.path.basename(os.path.dirname(seed_dir_path))

    # Fall back on the name used in the file names.
    return sample_name


def read_dir(directory):
    """Extract Protenix predictions from a directory.

    Parameters
    ----------
    directory : str
        Path to the directory containing the Protenix output.

    Returns
    -------
    log_pd : pandas.DataFrame
        Dataframe containing the information extracted from the directory.
    """

    logger.info(f"Reading {directory}")

    log_dict_list = []

    for summary_path in find_summary_files(directory):
        pred_dir = os.path.dirname(summary_path)
        match = SUMMARY_RE.match(os.path.basename(summary_path))
        if match is None:
            logger.warning(f"Could not parse Protenix file name {summary_path}")
            continue

        sample_name = match.group("name")
        rank = int(match.group("rank"))

        cif_path = os.path.join(pred_dir, f"{sample_name}_sample_{rank}.cif")
        if not os.path.isfile(cif_path):
            logger.warning(f"No cif file found for {summary_path}")
            continue

        with open(summary_path, "r") as f_in:
            json_dict = json.load(f_in)

        # Only present when Protenix is run with `need_atom_confidence=True`.
        full_data_path = os.path.join(
            pred_dir, f"{sample_name}_full_data_sample_{rank}.json"
        )
        if not os.path.isfile(full_data_path):
            full_data_path = None

        info_dict = {
            "pdb": cif_path,
            "query": _get_query(summary_path, sample_name),
            "seed": _get_seed(summary_path),
            "model": rank,
            # None if Protenix was run without `need_atom_confidence`,
            # in which case no PAE matrix is available.
            "data_file": full_data_path,
        }

        info_dict.update(json_dict)
        log_dict_list.append(info_dict)

    log_pd = pd.DataFrame(log_dict_list)

    if len(log_pd) == 0:
        logger.warning(f"No Protenix predictions found in {directory}")
        return log_pd

    # Update column names
    log_pd = log_pd.rename(
        columns={
            "ranking_score": "ranking_confidence",
            "ptm": "pTM",
            "iptm": "ipTM",
            "plddt": "pLDDT",
        }
    )

    # To ensure that tests are consistent across different systems
    # we sort the dataframe by pdb
    log_pd = log_pd.sort_values(by=["pdb"]).reset_index(drop=True)
    return log_pd
