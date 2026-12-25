"""Small helpers shared by the scoring modules."""

import numpy as np
import pandas as pd


def _set_matrix_column(df, column, matrices):
    """Store one matrix (or None) per row in a dataframe column.

    `df.loc[:, column] = matrices` is not used because pandas may interpret
    the nested lists as a 2D block of values, which fails when the column
    already exists (pandas >= 3.1) or when some matrices are None.
    """
    df[column] = pd.Series(matrices, index=df.index, dtype=object)


def _flatten_1d(array_like):
    array = np.asarray(array_like)
    if array.ndim > 1:
        array = array.reshape(-1)
    return array


def _unique_preserve_order(values):
    return list(dict.fromkeys(values))


def _scale_plddt_if_needed(values):
    return np.asarray(values, dtype=float)


def _infer_chain_lengths(coor):
    model = coor.models[0]
    chain_arr = np.asarray(model.chain_str)
    chains = _unique_preserve_order(chain_arr.tolist())
    uniq_resid = _flatten_1d(model.uniq_resid)
    chain_lengths = {}
    for chain in chains:
        chain_mask = chain_arr == chain
        chain_lengths[chain] = len(np.unique(uniq_resid[chain_mask]))
    return chain_lengths
