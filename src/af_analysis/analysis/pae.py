"""Read the Predicted Aligned Error (PAE) of a model, and average it."""

import json
import logging
import pickle

import numpy as np
import pandas as pd
from tqdm.auto import tqdm

logger = logging.getLogger(__name__)


def get_pae(data_file):
    """Get the PAE matrix from a json/npz file.

    Parameters
    ----------
    data_file : str
        Path to the json/npz file.

    Returns
    -------
    np.array
        PAE matrix.
    """

    if data_file is None or data_file == "" or pd.isna(data_file):
        return None

    if data_file.endswith(".json"):
        return extract_pae_json(data_file)
    elif data_file.endswith(".npz"):
        return extract_pae_npz(data_file)
    elif data_file.endswith(".npy"):
        return extract_pae_npy(data_file)
    elif data_file.endswith(".pkl"):
        return extract_pae_pkl(data_file)
    else:
        raise ValueError("Unknown file format.")


def extract_pae_json(json_file):
    """Get the PAE matrix from a json file.

    Parameters
    ----------
    json_file : str
        Path to the json file.

    Returns
    -------
    np.array
        PAE matrix.
    """

    with open(json_file) as f:
        local_json = json.load(f)

    if "pae" in local_json:
        pae_array = np.array(local_json["pae"])
    elif "token_pair_pae" in local_json:
        # Protenix full_data_sample_*.json files
        pae_array = np.array(local_json["token_pair_pae"])
    elif isinstance(local_json, list) and "predicted_aligned_error" in local_json[0]:
        pae_array = np.array(local_json[0]["predicted_aligned_error"])
    else:
        raise ValueError("No PAE found in the json file.")

    return pae_array


def extract_pae_npz(npz_file):
    """Get the PAE matrix from a npz file.

    Parameters
    ----------
    npz_file : str
        Path to the npz file.

    Returns
    -------
    np.array
        PAE matrix.
    """

    data_npz = np.load(npz_file)
    pae_array = data_npz["pae"]

    return pae_array


def extract_pae_npy(npy_file):
    """Get the PAE matrix from a npy file.

    Parameters
    ----------
    npy_file : str
        Path to the npy file.

    Returns
    -------
    np.array
        PAE matrix.
    """

    pae_array = np.load(npy_file)

    return pae_array


def extract_pae_pkl(pkl_file):
    """Get the PAE matrix from a pkl file.

    Parameters
    ----------
    pkl_file : str
        Path to the pkl file.

    Returns
    -------
    np.array
        PAE matrix.
    """

    try:
        data_pkl = np.load(pkl_file, allow_pickle=True)
    except pickle.UnpicklingError as e:
        logger.error(f"Error loading PAE from {pkl_file}: {e}")
        return None

    pae_array = data_pkl["predicted_aligned_error"]
    return pae_array


def extract_fields_file(data_file, fields):
    """Get the PAE matrix from a json/pickle file.

    Parameters
    ----------
    file : str
        Path to the json file.
    fields : list
        List of fields to extract.

    Returns
    -------
    value
    """

    if pd.isna(data_file):
        return None

    if data_file.endswith(".json"):
        with open(data_file) as f:
            local_data = json.load(f)
    elif data_file.endswith(".npz"):
        local_data = np.load(data_file)

    values = []
    for field in fields:
        if field in local_data:
            values.append(local_data[field])
        else:
            raise ValueError(f"No field {field} found in the json/npz file.")

    return values


def inter_chain_pae(data, fun=np.mean):
    """Read the PAE matrix and extract the average inter chain PAE.

    Parameters
    ----------
    data : AFData
        object containing the data
    fun : function
        function to apply to the PAE scores

    Returns
    -------
    None
    """
    pae_list = []

    disable = not getattr(data, "verbose", True)

    if "data_file" not in data.df.columns:
        raise ValueError(
            "No 'data_file' column found in the dataframe. pae scores are required to compute pdockq2."
        )

    for query, data_path in tqdm(
        zip(data.df["query"], data.df["data_file"]),
        total=len(data.df["data_file"]),
        disable=disable,
        desc="inter_chain_pae",
    ):
        if not pd.isna(data_path):
            pae_array = get_pae(data_path)

            chain_lens = data.chain_length[query]
            chain_len_sums = np.cumsum([0] + chain_lens)
            chain_ids = data.chains[query]

            pae_dict = {}

            for i in range(len(chain_lens)):
                for j in range(len(chain_lens)):
                    pae_val = fun(
                        pae_array[
                            chain_len_sums[i] : chain_len_sums[i + 1],
                            chain_len_sums[j] : chain_len_sums[j + 1],
                        ]
                    )
                    pae_dict[f"PAE_{chain_ids[i]}_{chain_ids[j]}"] = pae_val

            pae_list.append(pae_dict)
        else:
            pae_list.append({})

    pae_df = pd.DataFrame(pae_list)

    for col in pae_df.columns:
        data.df.loc[:, col] = pae_df.loc[:, col].to_numpy()


def PAE_matrix(data, fun=np.average):
    """
    Compute the average (or something else) PAE matrix.

    Parameters
    ----------
    data : AFData
        object containing the data
    fun : function
        function to apply to the PAE scores

    Returns
    -------
    None
        The dataframe is modified in place.
    """

    PAE_avg_list = []

    disable = not getattr(data, "verbose", True)

    for query, data_path in tqdm(
        zip(data.df["query"], data.df["data_file"]),
        total=len(data.df["query"]),
        disable=disable,
        desc="PAE_matrix",
    ):
        if data.chain_length[query] is None:
            PAE_avg_list.append(None)
            continue

        pae_array = get_pae(data_path)
        chain_len_cum = np.cumsum([data.chain_length[query]])
        chain_len_cum = np.insert(chain_len_cum, 0, 0)

        avg_matrix = np.zeros((len(chain_len_cum) - 1, len(chain_len_cum) - 1))

        for i in range(len(chain_len_cum) - 1):
            for j in range(len(chain_len_cum) - 1):
                avg_matrix[i, j] = fun(
                    pae_array[
                        chain_len_cum[i] : chain_len_cum[i + 1],
                        chain_len_cum[j] : chain_len_cum[j + 1],
                    ]
                )

        PAE_avg_list.append(avg_matrix)

    assert len(PAE_avg_list) == len(data.df["query"])
    data.df.loc[:, "PAE_fun"] = PAE_avg_list
