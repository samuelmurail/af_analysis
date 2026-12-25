#!/usr/bin/env python3
# coding: utf-8

import os
import logging
from tqdm.auto import tqdm
import pandas as pd
import json

logger = logging.getLogger(__name__)
# logger.setLevel(logging.INFO)


AFFINITY_KEYS = [
    "affinity_pred_value",
    "affinity_probability_binary",
    "affinity_pred_value1",
    "affinity_probability_binary1",
    "affinity_pred_value2",
    "affinity_probability_binary2",
]


def read_affinity(pred_dir, query):
    """Read the Boltz-2 affinity file of a query, if any.

    Boltz-2 writes one ``affinity_<query>.json`` file per query (and not per
    model) when the input defines an affinity property. Boltz-1 does not write
    this file at all.

    Parameters
    ----------
    pred_dir : str
        Path to the ``predictions`` directory.
    query : str
        Name of the query (sub-directory of ``predictions``).

    Returns
    -------
    dict
        Affinity scores, empty if no affinity file was found.
    """

    affinity_file = os.path.join(pred_dir, query, f"affinity_{query}.json")

    if not os.path.isfile(affinity_file):
        return {}

    with open(affinity_file, "r") as f_in:
        affinity_dict = json.load(f_in)

    return {key: value for key, value in affinity_dict.items() if key in AFFINITY_KEYS}


def read_dir(directory):
    """Extract pdb list from a directory.

    Works with both Boltz-1 and Boltz-2 output, which share the same
    ``predictions/<query>/`` layout. Boltz-2 affinity scores are added as
    extra columns when an ``affinity_<query>.json`` file is present.

    Parameters
    ----------
    directory : str
        Path to the directory containing the pdb files.

    Returns
    -------
    log_pd : pandas.DataFrame
        Dataframe containing the information extracted from the directory.

    """

    logger.info(f"Reading {directory}")

    log_dict_list = []

    pred_dir = os.path.join(directory, "predictions")

    for query in os.listdir(pred_dir):
        # Boltz-2 only, one file per query
        affinity_dict = read_affinity(pred_dir, query)

        for file in os.listdir(os.path.join(os.path.join(pred_dir, query))):
            # We only consider .cif files that do not start with a dot (hidden files)
            if file.endswith(".cif") and not file.startswith("."):
                token = file[len(query) + 1 : -4].split("_")[-1]
                model = int(token)

                json_score = os.path.join(
                    pred_dir,
                    os.path.join(query, f"confidence_{query}_model_{model}.json"),
                )
                with open(json_score, "r") as f_in:
                    json_dict = json.load(f_in)

                info_dict = {
                    "pdb": os.path.join(pred_dir, os.path.join(query, file)),
                    "query": query,
                    "model": model,
                }

                plddt_file = os.path.join(
                    pred_dir, os.path.join(query, f"plddt_{query}_model_{model}.npz")
                )
                if os.path.isfile(plddt_file):
                    info_dict["plddt"] = plddt_file

                pae_file = os.path.join(
                    pred_dir, os.path.join(query, f"pae_{query}_model_{model}.npz")
                )
                if os.path.isfile(pae_file):
                    info_dict["data_file"] = pae_file

                pde_file = os.path.join(
                    pred_dir, os.path.join(query, f"pde_{query}_model_{model}.npz")
                )
                if os.path.isfile(pde_file):
                    info_dict["pde"] = pde_file

                info_dict.update(json_dict)
                info_dict.update(affinity_dict)
                log_dict_list.append(info_dict)

    log_pd = pd.DataFrame(log_dict_list)

    print(f"Found {len(log_pd)} predictions in {directory}")
    print(f"Found {log_pd.columns}")

    # Update column names
    log_pd = log_pd.rename(
        columns={
            # https://github.com/jwohlwend/boltz/issues/73
            # "confidence_score": "ranking_confidence",
            "ptm": "pTM",
            "iptm": "ipTM",
        }
    )
    log_pd["ranking_confidence"] = 0.2 * log_pd["pTM"] + 0.8 * log_pd["ipTM"]

    # To ensure that tests are consistent across different systems
    # we sort the dataframe by pdb
    log_pd = log_pd.sort_values(by=["pdb"]).reset_index(drop=True)
    return log_pd
