"""ipTM computed from the PAE matrix (ipTM_d0) and ipSAE scores."""

import logging

import numpy as np

logger = logging.getLogger(__name__)


def ipTM_d0(data):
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

    compute(data, "ipTM_d0")


def _ptm_func(pae, d0):
    """Convert PAE values (number or array) to pTM scores."""
    return 1.0 / (1 + (pae / d0) ** 2.0)


def compute_iptm_d0_values(pae_array, chain_ids, chain_length, chain_type):
    """Compute the ipTM_d0 score from the PAE matrix.

    Parameters
    ----------
    pae_array : np.array
        array of predicted PAE
    chain_ids : list
        list of chain IDs
    chain_length : list
        list of chain lengths
    chain_type : list
        list of chain types (e.g. "protein", "nucleic_acid")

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

        matrix_res = np.zeros(matrix.shape[0])

        for i in range(matrix.shape[0]):
            matrix_res[i] = np.mean(matrix[i, :])

        max_index = np.argmax(matrix_res)
        return matrix_res[max_index]

    chain_len_sums = np.cumsum([0] + chain_length)

    iptm_d0_dict = {}
    iptm_do_sum = 0.0
    iptm_size = 0.0
    for i in range(len(chain_length)):
        for j in range(len(chain_length)):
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
            iptm_d0_mean = fun(iptm_d0_matrix)
            iptm_d0_dict[f"ipTM_d0_{chain_ids[i]}_{chain_ids[j]}"] = iptm_d0_mean
            # The global score only aggregates inter-chain blocks; diagonal
            # (intra-chain) blocks are kept in the per-pair values only.
            if i != j:
                iptm_do_sum += iptm_d0_mean * chain_length[i] * chain_length[j]
                iptm_size += chain_length[i] * chain_length[j]

    iptm_d0_dict[f"ipTM_d0"] = iptm_do_sum / iptm_size if iptm_size > 0 else None
    return iptm_d0_dict


def ipSAE(data, pae_cutoff=10.0):
    """Compute the ipSAE score from the PAE matrix.

    Implementation is based on the ipTM_d0 function from the IPSAE package
    https://github.com/DunbrackLab/IPSAE/blob/main/ipsae.py

    Cite: Dunbrack RL Jr. "Rēs ipSAE loquuntur: What's wrong with AlphaFold's
    ipTM score and how to fix it", bioRxiv (2025),
    `doi:10.1101/2025.02.10.637595 <https://doi.org/10.1101/2025.02.10.637595>`_.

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

    from .pipeline import compute

    compute(data, "ipSAE", ipSAE={"pae_cutoff": pae_cutoff})


def compute_ipSAE_matrix(pae_array, pae_cutoff, chain_ids, chain_length, chain_type):
    """Compute the ipSAE score from the PAE matrix.

    Parameters
    ----------
    pae_array : np.array
        array of predicted PAE
    pae_cutoff : float
        cutoff for PAE matrix values, default is 10.0 A
    chain_ids : list
        list of chain IDs
    chain_length : list
        list of chain lengths
    chain_type : list
        list of chain types (e.g. "protein", "nucleic_acid")

    Returns
    -------
    list
        ipSAE score matrix
    """

    def calc_d0_array(L, pair_type):
        # Convert L to a NumPy array if it isn't already one (enables flexibility in input types)
        L = np.array(L, dtype=float)
        # 26, not 27: `calc_d0_array` of the reference implementation was
        # fixed on 2026-01-03 so that its floor is 1.00 and not 1.04.
        L = np.maximum(26, L)
        min_value = 1.0

        if pair_type == "nucleic_acid":
            min_value = 2.0

        # Calculate d0 using the vectorized operation
        return np.maximum(min_value, 1.24 * (L - 15) ** (1.0 / 3.0) - 1.8)

    def fun(matrix):
        """Function to apply to the ipTM_d0 matrix."""
        # return np.mean(x)

        matrix_res = np.zeros(matrix.shape[0])

        for i in range(matrix.shape[0]):
            matrix_res[i] = np.mean(matrix[i, :])
            # print("matrix_res[i]", matrix_res[i])

        max_index = np.argmax(matrix_res)
        return matrix_res[max_index]

    chain_len_sums = np.cumsum([0] + chain_length)
    ipSAE_dict = {}
    for i in range(len(chain_length)):
        for j in range(len(chain_length)):
            sub_pae_array = pae_array[
                chain_len_sums[i] : chain_len_sums[i + 1],
                chain_len_sums[j] : chain_len_sums[j + 1],
            ]

            type = (
                "nucleic_acid"
                if (chain_type[i] != "protein" or chain_type[j] != "protein")
                else "protein"
            )
            # Strict, as in the reference implementation: a pair whose
            # PAE is exactly the cutoff is not scored.
            valid_pairs_matrix = sub_pae_array < pae_cutoff
            n0res_byres_all = np.sum(valid_pairs_matrix, axis=1)
            d0_res = calc_d0_array(n0res_byres_all, type)

            ipsae_d0res_byres = np.zeros(chain_length[i])

            # print(
            #     "sub_pae_array:",
            #     sub_pae_array.shape,
            #     "d0_res.shape:",
            #     d0_res.shape,
            #     "chain_length[i]:",
            #     chain_length[i],
            # )

            for k in range(chain_length[i]):
                ptm_row_d0res = _ptm_func(sub_pae_array[k], d0_res[k])
                if valid_pairs_matrix[k].any():
                    ipsae_d0res_byres[k] = ptm_row_d0res[valid_pairs_matrix[k]].mean()
                else:
                    ipsae_d0res_byres[k] = 0.0

            max_index = np.argmax(ipsae_d0res_byres)
            ipSAE_dict[f"ipSAE_{chain_ids[i]}_{chain_ids[j]}"] = ipsae_d0res_byres[
                max_index
            ]
            # print("ipsae_d0res_byres[max_index]", ipsae_d0res_byres[max_index])

    return ipSAE_dict
