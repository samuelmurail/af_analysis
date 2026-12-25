"""ipTM_d0 restricted to the residues of the interface."""

import logging

import numpy as np
import pdb_cpp
from pdb_cpp.geom import distance_matrix

from .iptm import _ptm_func
from .selection import TOKEN_SEL_CB

logger = logging.getLogger(__name__)


def ipTM_d0_interface(data):
    """Compute the ipTM_d0 score from the PAE matrix.

    Implementation is based on the ipTM_d0 function from the IPSAE package
    https://github.com/DunbrackLab/IPSAE/blob/main/ipsae.py

    Cite: Dunbrack RL Jr. "Rēs ipSAE loquuntur: What's wrong with AlphaFold's
    ipTM score and how to fix it", bioRxiv (2025),
    `doi:10.1101/2025.02.10.637595 <https://doi.org/10.1101/2025.02.10.637595>`_.

    Parameters
    ----------
    data : AFData
        object containing the data
    ref_dict : dict
        dictionary containing the reference PAE matrix for each query

    Returns
    -------
    None
        The dataframe is modified in place.
    """

    from .pipeline import compute

    compute(data, "ipTM_d0_interface")


def compute_iptm_d0_interface_values(
    pdb, pae_array, chain_ids, chain_length, chain_type, sel=TOKEN_SEL_CB, coor=None
):
    """Compute the ipTM_d0 score from the PAE matrix.

    Parameters
    ----------
    pdb : str
        path to the pdb file
    pae_array : np.array
        array of predicted PAE
    chain_ids : list
        list of chain IDs
    chain_length : list
        list of chain lengths
    chain_type : list
        list of chain types (e.g. "protein", "nucleic_acid")
    sel : str
        selection string for the atoms to consider in the distance calculation, default is TOKEN_SEL_CB
    coor : pdb_cpp.Coor, optional
        Structure already read from `pdb`, to avoid reading it again.

    Returns
    -------
    list
        ipTM_d0 score
    """

    # Define the d0 functions for numbers and arrays; minimum value = 1.0; from Yang and Skolnick, PROTEINS: Structure, Function, and Bioinformatics 57:702–710 (2004)
    def calc_d0(L, pair_type):
        L = float(L)
        min_value = 1.0
        if pair_type == "nucleic_acid":
            min_value = 2.0
        # Below 27 residues the formula is not used: `calc_d0` of the
        # reference implementation returns 1.0 flat.
        d0 = 1.24 * (L - 15) ** (1.0 / 3.0) - 1.8 if L > 27 else 1.0
        return max(min_value, d0)

    def fun(matrix):
        """Function to apply to the ipTM_d0 matrix.
        This function computes the mean of each row and returns the maximum value.
        """
        if np.isnan(matrix).all():
            return 0.0

        # Rows without any valid value stay NaN and are ignored by nanargmax
        matrix_res = np.full(matrix.shape[0], np.nan)

        for i in np.flatnonzero(~np.isnan(matrix).all(axis=1)):
            matrix_res[i] = np.nanmean(matrix[i, :])

        max_index = np.nanargmax(matrix_res)
        return matrix_res[max_index]

    chain_len_sums = np.cumsum([0] + chain_length)

    model = pdb_cpp.Coor(pdb) if coor is None else coor
    model_cb = model.select_atoms(sel)
    assert model_cb.len == sum(
        chain_length
    ), "Number of CB atoms does not match the sum of chain lengths."
    assert (
        model_cb.len == pae_array.shape[0]
    ), "Number of CB atoms does not match the number of rows in the PAE matrix."
    distance = distance_matrix(model_cb.xyz, model_cb.xyz)

    iptm_d0_dict = {}
    for i in range(len(chain_length)):
        for j in range(len(chain_length)):
            if i != j:
                do_chain = chain_length[i] + chain_length[j]
                type = (
                    "nucleic_acid"
                    if (chain_type[i] != "protein" or chain_type[j] != "protein")
                    else "protein"
                )

                d0 = calc_d0(do_chain, type)
                iptm_d0_matrix = _ptm_func(
                    pae_array[
                        chain_len_sums[i] : chain_len_sums[i + 1],
                        chain_len_sums[j] : chain_len_sums[j + 1],
                    ],
                    d0,
                )
                sub_distance = distance[
                    chain_len_sums[i] : chain_len_sums[i + 1],
                    chain_len_sums[j] : chain_len_sums[j + 1],
                ]

                # Apply distance cutoff
                iptm_d0_matrix[sub_distance > 10.0] = np.nan
                iptm_d0_mean = fun(iptm_d0_matrix)
                iptm_d0_dict[f"ipTM_interface_{chain_ids[i]}_{chain_ids[j]}"] = (
                    iptm_d0_mean
                )
                # print(f"ipTM_interface_{chain_ids[i]}_{chain_ids[j]}", iptm_d0_mean)

    return iptm_d0_dict
