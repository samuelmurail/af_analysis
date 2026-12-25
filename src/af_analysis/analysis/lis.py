"""Local Interaction Score (LIS) and contact LIS (cLIS) matrices."""

import logging

import numpy as np
import pdb_cpp
from pdb_cpp.geom import distance_matrix
from tqdm.auto import tqdm

from .pae import get_pae
from .selection import TOKEN_SEL_CB
from .utils import _flatten_1d, _set_matrix_column

logger = logging.getLogger(__name__)


def compute_LIS_matrix(
    pae_array,
    chain_length,
    pae_cutoff=12.0,
):
    r"""Compute the LIS score as define in [1]_.

    Implementation was inspired from implementation in https://github.com/flyark/AFM-LIS

    Parameters
    ----------
    pae_array : np.array
        array of predicted PAE
    chain_length : list
        list of chain lengths
    pae_cutoff : float
        cutoff for native contacts, default is 8.0 A

    Returns
    -------
    list
        LIS scores

    References
    ----------

    .. [1] Kim AR, Hu Y, Comjean A, Rodiger J, Mohr SE, Perrimon N. "Enhanced
        Protein-Protein Interaction Discovery via AlphaFold-Multimer" bioRxiv (2024).
        https://www.biorxiv.org/content/10.1101/2024.02.19.580970v1

    """

    if pae_array is None:
        return None

    chain_len_sums = np.cumsum([0] + chain_length)

    # Use list instead of array, because
    # df[column].iloc[:] = LIS_list does not work with numpy array
    LIS_list = []

    trans_matrix = np.zeros_like(pae_array)
    mask = pae_array < pae_cutoff
    trans_matrix[mask] = 1 - pae_array[mask] / pae_cutoff

    for i in range(len(chain_length)):
        i_start = chain_len_sums[i]
        i_end = chain_len_sums[i + 1]
        local_LIS_list = []
        for j in range(len(chain_length)):
            j_start = chain_len_sums[j]
            j_end = chain_len_sums[j + 1]

            submatrix = trans_matrix[i_start:i_end, j_start:j_end]

            if np.any(submatrix > 0):
                local_LIS_list.append(submatrix[submatrix > 0].mean())
            else:
                local_LIS_list.append(0)
        LIS_list.append(local_LIS_list)

    return LIS_list


def LIS_matrix(data, pae_cutoff=12.0):
    """
    Compute the LIS score as define in [2]_.

    Implementation was inspired from implementation in:

    .. [2] https://github.com/flyark/AFM-LIS

    Parameters
    ----------
    data : AFData
        object containing the data
    pae_cutoff : float
        cutoff for PAE matrix values, default is 12.0 A

    Returns
    -------
    None
        The dataframe is modified in place.
    """
    LIS_matrix_list = []

    disable = not getattr(data, "verbose", True)

    for query, data_path in tqdm(
        zip(data.df["query"], data.df["data_file"]),
        total=len(data.df["query"]),
        disable=disable,
        desc="LIS_matrix",
    ):
        if data.chain_length[query] is None:
            LIS_matrix_list.append(None)
            continue

        pae_array = get_pae(data_path)
        LIS_matrix = compute_LIS_matrix(pae_array, data.chain_length[query], pae_cutoff)
        LIS_matrix_list.append(LIS_matrix)

    assert len(LIS_matrix_list) == len(data.df["query"])
    _set_matrix_column(data.df, "LIS", LIS_matrix_list)


def cLIS_matrix(data, pae_cutoff=12.0, dist_cutoff=8.0):
    """Compute the cLIS score from the PAE matrix and pdb file.

    Implementation is based on the cLIS from the IPSAE package
    https://github.com/flyark/AFM-LIS

    Cite:
    .. [1] Dunbrack RL Jr. "Rēs ipSAE loquunt: What’s wrong with AlphaFold’s
    ipTM score and how to fix it" bioRxiv (2025).

    Parameters
    ----------
    data : AFData
        object containing the dipSAE(ata
    ref_dict : dict
        dictionary containing the reference PAE matrix for each query

    Returns
    -------
    None
        The dataframe is modified in place.
    """

    LIA_matrix_list = []

    disable = not getattr(data, "verbose", True)

    for query, data_file, pdb in tqdm(
        zip(data.df["query"], data.df["data_file"], data.df["pdb"]),
        total=len(data.df["query"]),
        disable=disable,
        desc="LIA_matrix",
    ):
        PAE_matrix = get_pae(data_file)
        if PAE_matrix is None:
            logger.warning(f"No PAE matrix found for query {query}.")
            LIA_matrix_list.append(None)
            continue
        LIA_matrix = compute_cLIS_matrix(
            pdb=pdb,
            pae_array=PAE_matrix,
            pae_cutoff=pae_cutoff,
            dist_cutoff=dist_cutoff,
            chain_ids=data.chains[query],
            chain_length=data.chain_length[query],
        )

        LIA_matrix_list.append(LIA_matrix)

    assert len(LIA_matrix_list) == len(data.df["query"])

    _set_matrix_column(data.df, "cLIS", LIA_matrix_list)


def compute_cLIS_matrix(
    pdb: str,
    pae_array: np.ndarray,
    chain_ids: list,
    chain_length: dict,
    pae_cutoff: float = 12.0,
    dist_cutoff: float = 8.0,
    sel: str = TOKEN_SEL_CB,
) -> np.ndarray:
    """Compute the cLIS score from the PAE matrix and pdb file.

    Parameters
    ----------
    pdb : str
        path to the pdb file
    pae_array : np.array
        array of predicted PAE
    pae_cutoff : float
        cutoff for PAE matrix values, default is 10.0 A
    dist_cutoff : float
        cutoff for distance between atoms, default is 10.0 A
    chain_ids : list
        list of chain IDs
    chain_length : list
        list of chain lengths
    sel : str
        selection string for the atoms to consider in the distance calculation, default is TOKEN_SEL_CB

    Returns
    -------
    list
        LIA score matrix
    """

    chain_len_sums = np.cumsum([0] + chain_length)

    model = pdb_cpp.Coor(pdb)
    model_cb = model.select_atoms(sel)
    distance = distance_matrix(model_cb.xyz, model_cb.xyz)
    if model_cb.len == pae_array.shape[0]:
        contact_map = (distance < dist_cutoff).astype(int)
    else:
        contact_map = np.zeros_like(pae_array, dtype=int)

        chain_offsets = np.cumsum([0] + chain_length[:-1])
        chain_arr = np.asarray(model_cb.chain_str)
        uniq_resid = _flatten_1d(model_cb.uniq_resid)
        mapped_idx = np.full(model_cb.len, -1, dtype=int)

        for chain, offset, length in zip(chain_ids, chain_offsets, chain_length):
            chain_atom_idx = np.where(chain_arr == chain)[0]
            if len(chain_atom_idx) == 0:
                continue
            order = np.argsort(uniq_resid[chain_atom_idx])
            chain_atom_idx = chain_atom_idx[order]
            for local_idx, atom_idx in enumerate(chain_atom_idx):
                if local_idx >= length:
                    break
                mapped_idx[atom_idx] = offset + local_idx

        valid = mapped_idx >= 0
        mapped = mapped_idx[valid]
        contact_map[np.ix_(mapped, mapped)] = (
            distance[valid][:, valid] < dist_cutoff
        ).astype(int)
    trans_matrix = np.zeros_like(pae_array)
    mask = pae_array < pae_cutoff
    trans_matrix[mask] = 1 - pae_array[mask] / pae_cutoff
    trans_matrix[contact_map == 0] = 0
    LIA_list = []

    for i in range(len(chain_length)):
        i_start = chain_len_sums[i]
        i_end = chain_len_sums[i + 1]
        local_LIA_list = []
        for j in range(len(chain_length)):
            j_start = chain_len_sums[j]
            j_end = chain_len_sums[j + 1]

            submatrix = trans_matrix[i_start:i_end, j_start:j_end]

            if np.any(submatrix > 0):
                local_LIA_list.append(submatrix[submatrix > 0].mean())
            else:
                local_LIA_list.append(0)
        LIA_list.append(local_LIA_list)

    return LIA_list
