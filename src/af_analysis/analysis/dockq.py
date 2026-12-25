"""Docking quality scores: pDockQ, mpDockQ, pDockQ2 and DockQ."""

import logging

import numpy as np
import pandas as pd
import pdb_cpp
from pdb_cpp.geom import distance_matrix
from tqdm.auto import tqdm

from .selection import TOKEN_SEL, TOKEN_SEL_MPDOCKQ, TOKEN_SEL_PDOCKQ
from .utils import (
    _infer_chain_lengths,
    _scale_plddt_if_needed,
    _unique_preserve_order,
)

logger = logging.getLogger(__name__)


def compute_pdockQ(
    coor,
    rec_chains=None,
    lig_chains=None,
    cutoff=8.0,
    L=0.724,
    x0=152.611,
    k=0.052,
    b=0.018,
):
    coor_cb = coor.select_atoms(TOKEN_SEL_PDOCKQ)
    chain_lengths = _infer_chain_lengths(coor_cb)

    if lig_chains is None:
        lig_chains = [min(chain_lengths.items(), key=lambda x: x[1])[0]]

    if isinstance(lig_chains, str):
        lig_chains = [lig_chains]
    assert len(lig_chains) >= 1, "At least one ligand chain is allowed"
    logger.info("Model ligand chain : %s", " ".join(lig_chains))

    if rec_chains is None:
        rec_chains = [chain for chain in chain_lengths if chain not in lig_chains]
    if isinstance(rec_chains, str):
        rec_chains = [rec_chains]
    assert len(rec_chains) >= 1, "At least one receptor chain is allowed"
    logger.info("Model receptor chain : %s", " ".join(rec_chains))

    pdockq_list = []

    for frame_index in range(coor_cb.model_num):
        model = coor_cb.models[frame_index]
        chain_arr = np.asarray(model.chain_str)

        rec_mask = np.isin(chain_arr, rec_chains)
        lig_mask = np.isin(chain_arr, lig_chains)

        if not np.any(rec_mask) or not np.any(lig_mask):
            pdockq_list.append(0.0)
            continue

        rec_xyz = model.xyz[rec_mask]
        lig_xyz = model.xyz[lig_mask]
        dist_mat = distance_matrix(rec_xyz, lig_xyz)
        contact_idx = np.where(dist_mat < cutoff)
        contact_num = len(contact_idx[0])

        if contact_num == 0:
            pdockq_list.append(0.0)
            continue

        rec_contact_idx = np.unique(contact_idx[0])
        lig_contact_idx = np.unique(contact_idx[1])

        rec_beta = np.asarray(model.beta)[rec_mask][rec_contact_idx]
        lig_beta = np.asarray(model.beta)[lig_mask][lig_contact_idx]
        rec_beta = _scale_plddt_if_needed(rec_beta)
        lig_beta = _scale_plddt_if_needed(lig_beta)

        avg_plddt = rec_beta.size * np.average(rec_beta)
        avg_plddt += lig_beta.size * np.average(lig_beta)
        avg_plddt /= rec_beta.size + lig_beta.size

        x = avg_plddt * np.log10(contact_num)
        pdockq = L / (1 + np.exp(-k * (x - x0))) + b

        pdockq_list.append(pdockq)

    return pdockq_list


def compute_mpdockQ(coor, cutoff=8.0, L=0.728, x0=309.375, k=0.098, b=0.262):
    r"""Compute the mpDockQ score of every frame of a structure.

    Unlike pDockQ, :math:`x` is taken over **all** the interfaces of the
    complex: the contacts are summed over every ordered pair of chains, so
    each contact is counted twice, and the interface pLDDT of a pair is the
    mean pLDDT of its contacting atoms. The per chain values are averaged,
    then averaged over the chains.

    Implementation follows https://gitlab.com/patrickbryant1/molpc/-/blob/main/src/complex_assembly/score_entire_complex.py

    Parameters
    ----------
    coor : pdb_cpp.Coor
        Structure of the complex.
    cutoff : float
        Distance under which two CB atoms (CA for glycines) are in contact.
    L, x0, k, b : float
        Parameters of the sigmoid, fitted by Bryant et al. (2022),
        `doi:10.1038/s41467-022-33729-4
        <https://doi.org/10.1038/s41467-022-33729-4>`_.

    Returns
    -------
    list
        One mpDockQ value per frame, NaN when the complex has no
        protein-protein interface.
    """
    coor_cb = coor.select_atoms(TOKEN_SEL_MPDOCKQ)
    mpdockq_list = []

    for frame_index in range(coor_cb.model_num):
        model = coor_cb.models[frame_index]
        chain_arr = np.asarray(model.chain_str)
        chains = _unique_preserve_order(chain_arr.tolist())
        plddt = _scale_plddt_if_needed(np.asarray(model.beta))
        xyz = model.xyz

        plddt_sum = {chain: 0.0 for chain in chains}
        n_interfaces = {chain: 0 for chain in chains}
        n_contacts = 0

        for i, chain_1 in enumerate(chains):
            mask_1 = chain_arr == chain_1
            for chain_2 in chains[i + 1 :]:
                mask_2 = chain_arr == chain_2
                dist_mat = distance_matrix(xyz[mask_1], xyz[mask_2])
                contacts = np.argwhere(dist_mat < cutoff)
                if not len(contacts):
                    continue
                interface_plddt = np.concatenate(
                    [plddt[mask_1][contacts[:, 0]], plddt[mask_2][contacts[:, 1]]]
                ).mean()
                for chain in (chain_1, chain_2):
                    plddt_sum[chain] += interface_plddt
                    n_interfaces[chain] += 1
                # Contacts are counted once per ordered pair of chains.
                n_contacts += 2 * len(contacts)

        per_chain = [plddt_sum[c] / n_interfaces[c] for c in chains if n_interfaces[c]]
        if not per_chain:
            # No protein-protein interface: the score is not defined.
            mpdockq_list.append(np.nan)
            continue

        x = np.average(per_chain) * np.log10(n_contacts + 0.001)
        mpdockq_list.append(L / (1 + np.exp(-k * (x - x0))) + b)

    return mpdockq_list


def compute_pdockQ2(
    coor,
    pae_array,
    cutoff=8.0,
    L=1.31034849e00,
    x0=8.47326239e01,
    k=7.47157696e-02,
    b=5.01886443e-03,
    d0=10.0,
    sel=TOKEN_SEL,
):
    models_CA = coor.select_atoms(sel)
    models_chains = np.unique(np.asarray(models_CA.chain_str))

    if pae_array.shape != (models_CA.len, models_CA.len):
        logger.warning(
            f"PAE array shape {pae_array.shape} mismatch with CA atoms number {models_CA.len}"
        )

    # print(f"PAE array shape {pae_array.shape} CA atoms number {models_CA.len}")

    pdockq2_list = [[] for _ in models_chains]

    for frame_index in range(models_CA.model_num):
        model = models_CA.models[frame_index]
        # print("model chain_str:", model.chain_str)
        chain_arr = np.asarray(model.chain_str)
        beta_arr = _scale_plddt_if_needed(np.asarray(model.beta))
        xyz = model.xyz

        for i, chain in enumerate(models_chains):
            chain_idx = np.where(chain_arr == chain)[0]
            # print("chain_idx:", chain_idx)
            other_idx = np.where(chain_arr != chain)[0]
            # print("other_idx:", other_idx)

            if len(chain_idx) == 0 or len(other_idx) == 0:
                pdockq2_list[i].append(0.0)
                logger.info(
                    "No interface residues found for pdockq2 calculation, 0 value return."
                )
                continue

            dist_mat = distance_matrix(xyz[chain_idx], xyz[other_idx])
            indexes = np.where(dist_mat < cutoff)
            if len(indexes[0]) == 0:
                pdockq2_list[i].append(0.0)
                continue

            x_indexes = chain_idx[indexes[0]]
            y_indexes = other_idx[indexes[1]]

            # print("x_indexes:", x_indexes)
            # print("y_indexes:", y_indexes)

            pae_sel = pae_array[x_indexes, y_indexes]
            norm_if_interpae = np.mean(1 / (1 + (pae_sel / d0) ** 2))

            plddt_avg = np.mean(beta_arr[x_indexes])

            x_val = norm_if_interpae * plddt_avg
            y_val = L / (1 + np.exp(-k * (x_val - x0))) + b
            pdockq2_list[i].append(y_val)

    return pdockq2_list


def pdockq(data):
    r"""Compute the pDockq [1]_ from the pdb file.

    .. math::
        pDockQ = \frac{L}{1 + e^{-k (x-x_{0})}} + b

    where:

    .. math::
        x = \overline{plDDT_{interface}} \cdot log(number \: of \: interface \: contacts)

    :math:`L = 0.724` is the maximum value of the sigmoid,
    :math:`k = 0.052` is the slope of the sigmoid, :math:`x_{0} = 152.611`
    is the midpoint of the sigmoid, and :math:`b = 0.018` is the y-intercept
    of the sigmoid.

    Implementation was inspired from https://gitlab.com/ElofssonLab/FoldDock/-/blob/main/src/pdockq.py

    Parameters
    ----------
    data : AFData
        object containing the data

    Returns
    -------
    None
        The `log_pd` dataframe is modified in place.


    References
    ----------

    .. [1] Bryant P, Pozzati G and Elofsson A. Improved prediction of protein-protein
        interactions using AlphaFold2. *Nature Communications*. vol. 13, 1265 (2022)
        https://www.nature.com/articles/s41467-022-28865-w


    """

    from .pipeline import compute

    compute(data, "pdockq")


def mpdockq(data):
    r"""Compute the mpDockq [2]_ from the pdb file.

    .. math::
        pDockQ = \frac{L}{1 + e^{-k (x-x_{0})}} + b

    where:

    .. math::
        x = \overline{plDDT_{interface}} \cdot log_{10}(number \: of \: interface \: contacts)

    :math:`L = 0.728`, :math:`x0 = 309.375`, :math:`k = 0.098` and :math:`b = 0.262`.

    Unlike `pdockq`, :math:`x` is taken over **all** the interfaces of the
    complex and not over a single one, see `compute_mpdockQ`. The score was
    fitted on complexes of more than two protein chains; on a dimer, use
    `pdockq` instead.

    Implementation follows https://gitlab.com/patrickbryant1/molpc/-/blob/main/src/complex_assembly/score_entire_complex.py

    Parameters
    ----------
    data : AFData
        object containing the data

    Returns
    -------
    None
        The `log_pd` dataframe is modified in place.


    References
    ----------

    .. [2] Bryant P, Pozzati G, Zhu W, Shenoy A, Kundrotas P & Elofsson A.
        Predicting the structure of large protein complexes using AlphaFold and Monte
        Carlo tree search. *Nature Communications*. vol. 13, 6028 (2022)
        https://www.nature.com/articles/s41467-022-33729-4
    """

    from .pipeline import compute

    compute(data, "mpdockq")


def pdockq2(data):
    r"""
    Compute pdockq2 from the pdb file [3]_.

    .. math::
        pDockQ_2 = \frac{L}{1 + exp [-k*(X_i-X_0)]} + b

    with

    .. math::
        X_i = \langle \frac{1}{1+(\frac{PAE_{int}}{d_0})^2} \rangle * \langle pLDDT \rangle_{int}

    References:

    .. [3] : https://academic.oup.com/bioinformatics/article/39/7/btad424/7219714

    """

    from .pipeline import compute

    if "data_file" not in data.df.columns:
        raise ValueError(
            'No "data_file" column found in the dataframe. pae scores are '
            "required to compute pdockq2."
        )

    compute(data, "pdockq2")


def compute_dockq(
    data,
    ref_dict,
    dockq_thresold=0.3,
    peptide=False,
):
    """Compute the DockQ score from the PAE matrix.

    Parameters
    ----------
    data : AFData
        object containing the data
    ref_dict : dict
        dictionary containing the reference PAE matrix for each query
    dockq_thresold : float
        threshold with multiple chain to recompute DockQ score, default is 0.3
    peptide : bool
        whether to compute DockQ for peptide complexes, default is False

    Returns
    -------
    None
        The dataframe is modified in place.
    """
    from pdb_cpp import analysis as pdb_cpp_analysis

    dockq_list = []
    lrmsd_list = []
    fnat_list = []
    old_query = ""

    disable = not getattr(data, "verbose", True)

    for query, pdb in tqdm(
        zip(data.df["query"], data.df["pdb"]),
        total=len(data.df["query"]),
        disable=disable,
        desc="dockq",
    ):
        if query not in ref_dict or data.chain_length[query] is None or pd.isna(pdb):
            if query not in ref_dict:
                logger.warning(f"No reference pdb structure found for query {query}.")
            if pd.isna(pdb):
                logger.warning(f"No PDB file found for query {query}.")

            dockq_list.append(None)
            lrmsd_list.append(None)
            fnat_list.append(None)
            continue

        if query != old_query:
            ref_coor = pdb_cpp.Coor(ref_dict[query])
            native_seq = ref_coor.get_aa_seq()
            old_query = query

        model = pdb_cpp.Coor(pdb)
        model_seq = model.get_aa_seq()
        lig_chains = [
            min(model_seq.items(), key=lambda x: len(x[1].replace("-", "")))[0]
        ]
        rec_chains = [chain for chain in model_seq if chain not in lig_chains]
        native_lig_chains = [
            min(native_seq.items(), key=lambda x: len(x[1].replace("-", "")))[0]
        ]
        native_rec_chains = [
            chain for chain in native_seq if chain not in native_lig_chains
        ]

        dockq_score = pdb_cpp_analysis.dockQ(
            model,
            ref_coor,
            rec_chains=rec_chains,
            lig_chains=lig_chains,
            native_rec_chains=native_rec_chains,
            native_lig_chains=native_lig_chains,
            peptide=peptide,
        )

        if len(rec_chains) > 1 and dockq_score["DockQ"][0] < dockq_thresold:
            # If the model has multiple chains and the DockQ score is below the threshold,
            # recompute the DockQ score using different alignement modes
            new_results = [dockq_score]

            new_dockq = pdb_cpp_analysis.dockQ_multimer(
                model,
                ref_coor,
                peptide=peptide,
            )
            # print(new_dockq)
            # print(f"DockQ scores for different alignement modes: {new_dockq['interfaces']}")
            for value in new_dockq["interfaces"]:
                # print(value)
                # print(type(new_dockq['interfaces']))
                # print(new_dockq['interfaces'][value])

                # print(f"Interface {key}: DockQ={value:.3f}")
                if new_dockq["interfaces"][value] is not None:
                    # print(new_dockq['interfaces'][value]['DockQ'])
                    new_results.append(new_dockq["interfaces"][value])

            # Select the best result
            # print(new_results)
            dockq_score = max(new_results, key=lambda x: x["DockQ"][0])

        # print(dockq_score)
        # print(f"dockq: {dockq_score['DockQ'][0]:.3f} Lrms:  {dockq_score['LRMS'][0]:.2f}")
        dockq_list.append(dockq_score["DockQ"][0])
        lrmsd_list.append(dockq_score["LRMSD"][0])
        fnat_list.append(dockq_score["Fnat"][0])

    assert len(dockq_list) == len(data.df["query"])
    data.df.loc[:, "dockq"] = dockq_list
    data.df.loc[:, "lrmsd"] = lrmsd_list
    data.df.loc[:, "fnat"] = fnat_list
