"""reactifpTM: actifpTM approximated from the point PAE matrix.

actifpTM restricts the ipTM sum to the residue pairs that actually touch, but
it is computed from the per-bin PAE probabilities of the predictor, which only
ColabFold writes out. reactifpTM gets the same number from what every
predictor writes: the point PAE matrix and the coordinates of the model. The
contact mask is read from the structure (8 A between the Cbeta of two residues
of different chains) instead of from the distogram.

Cite: Simpkin AJ, Johnson EJ, Rigden DJ. "ReactifpTM: an accessible
reimplementation of actifpTM", Bioinformatics 42(12), btag862 (2026),
`doi:10.1093/bioinformatics/btag862
<https://doi.org/10.1093/bioinformatics/btag862>`_.

Reference implementation: https://github.com/hlasimpk/reactifptm
"""

import logging

import numpy as np
import pdb_cpp
from pdb_cpp.geom import distance_matrix

from .iptm import _ptm_func
from .selection import TOKEN_SEL_REACTIFPTM

logger = logging.getLogger(__name__)


def reactifpTM(data, dist_cutoff=8.0):
    """Compute the reactifpTM score of every model.

    Adds one ``reactifpTM`` column with the score of the whole complex, one
    ``reactifpTM_<chain_i>_<chain_j>`` column per ordered pair of chains, and
    a ``reactifpTM_matrix`` column holding those directional values as a
    matrix.

    The per-pair score of the reference implementation is symmetric: it is
    ``max(reactifpTM_A_B, reactifpTM_B_A)``.

    Cite: Simpkin AJ, Johnson EJ, Rigden DJ. "ReactifpTM: an accessible
    reimplementation of actifpTM", Bioinformatics 42(12), btag862 (2026),
    `doi:10.1093/bioinformatics/btag862
    <https://doi.org/10.1093/bioinformatics/btag862>`_.

    Parameters
    ----------
    data : Data
        Dataset; the dataframe is modified in place.
    dist_cutoff : float, optional
        Distance in Angstrom below which two tokens of different chains are
        in contact, 8.0 by default.

    Returns
    -------
    None
        The dataframe is modified in place.
    """

    from .pipeline import compute

    compute(data, "reactifpTM", reactifpTM={"dist_cutoff": dist_cutoff})


def reactifptm_d0(num_tokens):
    """d0 of the pTM transform, from the number of tokens of the complex.

    One d0 is used for the whole complex, the per-pair scores included, as in
    the reference implementation: it is not recomputed per pair of chains.

    Parameters
    ----------
    num_tokens : int
        Number of tokens of the model, that is the size of the PAE matrix.

    Returns
    -------
    float
        d0.
    """
    return 1.24 * (max(float(num_tokens), 19.0) - 15.0) ** (1.0 / 3.0) - 1.8


def _masked_row_max(ptm_matrix, mask, rows=None):
    """Highest row average of `ptm_matrix` over the pairs kept by `mask`.

    Each row is averaged over its own kept pairs only, so a residue with two
    contacts is not penalised against one with twenty. Rows without any kept
    pair average to 0 and cannot win the maximum.
    """
    if mask.sum() == 0:
        return np.nan
    # 1e-8 keeps the rows without any contact finite, at 0.
    normed = mask / (1e-8 + mask.sum(axis=-1, keepdims=True))
    per_row = np.sum(ptm_matrix * normed, axis=-1)
    if rows is not None:
        if not rows.any() or mask[rows].sum() == 0:
            return np.nan
        per_row = per_row[rows]
    return float(per_row.max())


def compute_reactifptm_values(
    pae_array,
    chain_ids,
    chain_length,
    pdb=None,
    coor=None,
    dist_cutoff=8.0,
    sel=TOKEN_SEL_REACTIFPTM,
):
    """Compute the reactifpTM scores of one model.

    Parameters
    ----------
    pae_array : np.ndarray
        PAE matrix of the model, one row per token.
    chain_ids : list of str
        Chain IDs, in the order of the PAE matrix.
    chain_length : list of int
        Number of tokens of each chain, in the same order.
    pdb : str, optional
        Path of the structure, read when `coor` is not given.
    coor : pdb_cpp.Coor, optional
        Structure already read from `pdb`, to avoid reading it again.
    dist_cutoff : float, optional
        Contact distance in Angstrom, 8.0 by default.
    sel : str, optional
        Selection of the token atoms used for the contacts.

    Returns
    -------
    dict
        ``reactifpTM`` and one ``reactifpTM_<chain_i>_<chain_j>`` value per
        ordered pair of chains. A pair without any contact is NaN; the score
        of a complex without any inter-chain contact is 0.0.
    """
    if coor is None:
        coor = pdb_cpp.Coor(pdb)

    model_token = coor.select_atoms(sel)
    if model_token.len != sum(chain_length):
        raise ValueError(
            f"{model_token.len} token atoms selected in the structure for "
            f"{sum(chain_length)} tokens in the chains."
        )
    if model_token.len != pae_array.shape[0]:
        raise ValueError(
            f"The PAE matrix has {pae_array.shape[0]} rows for "
            f"{model_token.len} token atoms in the structure."
        )

    d0 = reactifptm_d0(pae_array.shape[0])
    ptm_matrix = _ptm_func(pae_array, d0)

    # Chain of every token, as an index in `chain_ids`.
    asym_id = np.repeat(np.arange(len(chain_length)), chain_length)
    contacts = distance_matrix(model_token.xyz, model_token.xyz) < dist_cutoff
    inter_chain = asym_id[:, None] != asym_id[None, :]

    # Set at the end, but kept first so it heads the dataframe columns.
    values = {"reactifpTM": None}
    for i, chain_i in enumerate(chain_ids):
        for j, chain_j in enumerate(chain_ids):
            if i == j:
                continue
            pair_mask = (asym_id[:, None] == i) & (asym_id[None, :] == j)
            values[f"reactifpTM_{chain_i}_{chain_j}"] = _masked_row_max(
                ptm_matrix, (contacts & pair_mask).astype(float), rows=asym_id == i
            )

    # The score of the complex is one maximum over every inter-chain contact,
    # not a combination of the per-pair scores.
    score = _masked_row_max(ptm_matrix, (contacts & inter_chain).astype(float))
    values["reactifpTM"] = 0.0 if np.isnan(score) else score
    return values
