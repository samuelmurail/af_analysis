"""Interface pLDDT and per chain pLDDT."""

import logging

import numpy as np
import pandas as pd
import pdb_cpp
from pdb_cpp.geom import distance_matrix
from tqdm.auto import tqdm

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

    iplddt_list = []

    disable = not getattr(data, "verbose", True)

    for pdb, query in tqdm(
        zip(data.df["pdb"], data.df["query"]),
        total=len(data.df["pdb"]),
        disable=disable,
        desc="iplddt",
    ):
        if pd.isna(pdb):
            iplddt_list.append({})
            continue

        model = pdb_cpp.Coor(pdb)
        # if getattr(data, "format", None) in {"AF3_webserver", "AF3_local", "boltz1"}:
        #     coor_CA_CB = model.select_atoms(
        #         "protein or (dna and name P) or (not protein and not dna and noh)"
        #     )
        # else:
        #     coor_CA_CB = model.select_atoms(
        #         "(protein and (name CB or (resname GLY and name CA))) or (dna and name P) or (not protein and not dna and noh)"
        #     )
        coor_CA_CB = model.select_atoms(sel)
        model_chains = data.chains.get(
            query, np.unique(np.asarray(coor_CA_CB.chain_str))
        )
        iplddt_local = {}

        for i, chain in enumerate(model_chains):
            chain_sel = coor_CA_CB.select_atoms(f"chain {chain}")

            for j in range(i + 1, len(model_chains)):
                other_chain = model_chains[j]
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
                # chain_indices = np.unique(chain_indices)
                # other_chain_indices = np.unique(other_chain_indices)
                main_chain_beta = np.asarray(chain_sel.beta)[chain_indices]
                other_chain_beta = np.asarray(other_chain_sel.beta)[other_chain_indices]
                if main_chain_beta.size > 0 and np.nanmax(main_chain_beta) <= 1.0:
                    main_chain_beta = main_chain_beta * 100.0
                if other_chain_beta.size > 0 and np.nanmax(other_chain_beta) <= 1.0:
                    other_chain_beta = other_chain_beta * 100.0
                avg_iplddt = np.mean(
                    np.concatenate([main_chain_beta, other_chain_beta])
                )
                iplddt_local[f"iplddt_{chain}_{other_chain}"] = avg_iplddt

        iplddt_list.append(iplddt_local)

    # Assign by position so rows without pdb are kept, duplicates are not
    # multiplied and the index is preserved.
    columns = []
    for values in iplddt_list:
        for col in values:
            if col not in columns:
                columns.append(col)
    for col in columns:
        data.df.loc[:, col] = [values.get(col) for values in iplddt_list]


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

    chain_plddt_list = []

    disable = not getattr(data, "verbose", True)

    for pos, query in tqdm(
        enumerate(data.df["query"]),
        total=len(data.df["query"]),
        disable=disable,
        desc="chain_plddt",
    ):
        plddt_dict = {}
        plddt = data.get_plddt(pos)

        chain_lens = data.chain_length[query]
        chain_len_sums = np.cumsum([0] + chain_lens)
        chain_ids = data.chains[query]

        for i, chain in enumerate(chain_ids):
            plddt_dict[f"plddt_{chain}"] = np.mean(
                plddt[chain_len_sums[i] : chain_len_sums[i + 1]]
            )

        chain_plddt_list.append(plddt_dict)

    chain_plddt_df = pd.DataFrame(chain_plddt_list)

    for column in chain_plddt_df.columns:
        data.df.loc[:, column] = chain_plddt_df.loc[:, column].to_numpy()
