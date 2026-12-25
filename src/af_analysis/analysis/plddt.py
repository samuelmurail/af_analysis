"""Interface pLDDT and per chain pLDDT."""

import logging

import numpy as np
from pdb_cpp.geom import distance_matrix

from .selection import TOKEN_SEL_IPLDDT

logger = logging.getLogger(__name__)


def iplddt(data, sel=TOKEN_SEL_IPLDDT, cutoff=10.0):
    r"""Compute the iplddt from the pdb file.

    Parameters
    ----------
    data : AFData
        object containing the data
    sel : str
        selection string for the atoms to consider in the distance calculation, default is TOKEN_SEL_IPLDDT
    cutoff : float
        distance cutoff to define interface residues, default is 10.0 A


    Implementation was inspired from https://github.com/piercelab/alphafold_v2.2_customize/blob/master/get_interface_plddt.pl
    If contact number is zero, the iplddt score is set to 0.

    Returns
    -------
    None
        The `data.df` dataframe is modified in place.


    References
    ----------

    """

    from .pipeline import compute

    compute(data, "iplddt", iplddt={"sel": sel, "cutoff": cutoff})


def compute_iplddt(coor, chains=None, sel=TOKEN_SEL_IPLDDT, cutoff=10.0):
    """Compute the interface pLDDT of every pair of chains of one model.

    Parameters
    ----------
    coor : pdb_cpp.Coor
        Structure of the model.
    chains : list, optional
        Chains to score, in order; taken from the structure by default.
    sel : str
        Selection of the atoms used for the distance calculation.
    cutoff : float
        Distance under which two atoms are in contact.

    Returns
    -------
    dict
        ``{"iplddt_<chain 1>_<chain 2>": value}``.
    """
    coor_CA_CB = coor.select_atoms(sel)
    if chains is None:
        chains = np.unique(np.asarray(coor_CA_CB.chain_str))
    iplddt_local = {}

    for i, chain in enumerate(chains):
        chain_sel = coor_CA_CB.select_atoms(f"chain {chain}")

        for j in range(i + 1, len(chains)):
            other_chain = chains[j]
            other_chain_sel = coor_CA_CB.select_atoms(f"chain {other_chain}")
            if chain_sel.len == 0 or other_chain_sel.len == 0:
                iplddt_local[f"iplddt_{chain}_{other_chain}"] = 0.0
                continue
            distance = distance_matrix(
                chain_sel.xyz,
                other_chain_sel.xyz,
            )
            contact_num = np.sum(distance < cutoff)
            if contact_num == 0:
                iplddt_local[f"iplddt_{chain}_{other_chain}"] = 0.0
                continue

            chain_indices, other_chain_indices = np.where(distance < cutoff)
            main_chain_beta = np.asarray(chain_sel.beta)[chain_indices]
            other_chain_beta = np.asarray(other_chain_sel.beta)[other_chain_indices]
            if main_chain_beta.size > 0 and np.nanmax(main_chain_beta) <= 1.0:
                main_chain_beta = main_chain_beta * 100.0
            if other_chain_beta.size > 0 and np.nanmax(other_chain_beta) <= 1.0:
                other_chain_beta = other_chain_beta * 100.0
            iplddt_local[f"iplddt_{chain}_{other_chain}"] = np.mean(
                np.concatenate([main_chain_beta, other_chain_beta])
            )

    return iplddt_local


def chain_plddt(data):
    r"""Compute for each chain the average plddt from the pdb file.

    Parameters
    ----------
    data : AFData
        object containing the data

    Returns
    -------
    None
        The `data.df` dataframe is modified in place.


    References
    ----------

    """

    from .pipeline import compute

    compute(data, "chain_plddt")
