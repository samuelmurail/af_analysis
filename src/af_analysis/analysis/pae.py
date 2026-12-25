"""Read the Predicted Aligned Error (PAE) of a model, and average it."""

import json
import logging
import pickle

import numpy as np
import pandas as pd

try:  # orjson parses the large AF3 json files about twice as fast
    import orjson
except ImportError:  # pragma: no cover - depends on the installation
    orjson = None

logger = logging.getLogger(__name__)


def load_json(json_file):
    """Read a json file, with `orjson` when it is installed.

    Reading the PAE is most of the cost of a score, and the confidence
    files of AlphaFold3-like predictors hold several large matrices, so the
    parser matters. `orjson` is optional: install it with
    ``pip install "af_analysis[speed]"``.

    Parameters
    ----------
    json_file : str
        Path to the json file.

    Returns
    -------
    dict or list
        Content of the file.
    """
    if orjson is not None:
        with open(json_file, "rb") as f:
            return orjson.loads(f.read())
    with open(json_file) as f:
        return json.load(f)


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

    local_json = load_json(json_file)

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
        local_data = load_json(data_file)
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
    from .pipeline import compute

    if "data_file" not in data.df.columns:
        raise ValueError(
            "No 'data_file' column found in the dataframe. pae scores are "
            "required to compute inter_chain_pae."
        )

    compute(data, "inter_chain_pae", inter_chain_pae={"fun": fun})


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

    from .pipeline import compute

    compute(data, "PAE_matrix", PAE_matrix={"fun": fun})
