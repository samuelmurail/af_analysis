"""Run several scores in a single pass over the models.

Reading the PAE matrix and the structure of a model costs much more than
computing a score from them: on an AlphaFold3 complex of 473 tokens, reading
the PAE takes about 13 ms and the structure 3 ms, while each score takes 1 to
6 ms. Every score function walks the whole dataframe, so running `n` of them
reads each file `n` times.

`compute` walks the models once instead, reads the PAE and the structure of a
model only if a requested score needs them, and computes every score on what
is already in memory. All the score functions of the package call it with a
single score, so they share one implementation::

    analysis.compute(my_data, ["pdockq2", "ipSAE", "ipSAE2"])

gives the same columns as calling the three functions one after the other,
but reads each file once instead of three times.
"""

import logging

import numpy as np
import pandas as pd
import pdb_cpp
from tqdm.auto import tqdm

from .utils import _set_matrix_column

logger = logging.getLogger(__name__)


class Model:
    """One model of the dataframe, with the files read for it.

    Attributes
    ----------
    data : Data
        Dataset the model belongs to.
    index : int
        Position of the model in the dataframe.
    pdb : str
        Path of the structure, NaN when the model has none.
    data_file : str
        Path of the file holding the PAE, None when there is no such column.
    query : str
        Query of the model.
    pae : np.ndarray
        PAE matrix, None when it could not be read. Read once.
    coor : pdb_cpp.Coor
        Structure, None when the model has none. Read once.
    """

    def __init__(self, data, index, pdb, data_file, query, needs):
        from .pae import get_pae

        self.data = data
        self.index = index
        self.pdb = pdb
        self.data_file = data_file
        self.query = query

        self.pae = None
        if "pae" in needs:
            if data_file is not None and not pd.isna(data_file):
                self.pae = get_pae(data_file)
            if self.pae is None:
                logger.warning(f"No PAE matrix found for query {query}.")

        self.coor = None
        if "coor" in needs and not pd.isna(pdb):
            self.coor = pdb_cpp.Coor(pdb)

    @property
    def chains(self):
        return self.data.chains[self.query]

    @property
    def chain_length(self):
        return self.data.chain_length[self.query]

    @property
    def chain_type(self):
        return self.data.chain_type[self.query]


class Step:
    """One score of the pipeline.

    Parameters
    ----------
    name : str
        Name of the score, as given to `compute`.
    needs : set of str
        What has to be read for every model: ``pae``, ``coor``, both or
        neither.
    run : callable
        ``run(model, **params)`` returning the values of one model: a dict of
        column values, a matrix, or both as a ``(values, matrix)`` tuple.
    matrix_column : str, optional
        Column the matrices are stored in.
    order_columns : callable, optional
        ``order_columns(data, rows)`` returning the columns to write, in
        order. By default they are written in order of appearance.
    desc : str, optional
        Label of the progress bar; the name by default.
    """

    def __init__(
        self, name, needs, run, matrix_column=None, order_columns=None, desc=None
    ):
        self.name = name
        self.needs = set(needs)
        self.run = run
        self.matrix_column = matrix_column
        self.order_columns = order_columns
        self.desc = desc or name


def _values_and_matrix(result):
    """Split what a step returned into values and a matrix."""
    if isinstance(result, tuple):
        return result
    if isinstance(result, dict):
        return result, None
    return {}, result


def _ordered_columns(rows):
    """Columns of a list of row dicts, in order of appearance."""
    columns = []
    for values in rows:
        for column in values:
            if column not in columns:
                columns.append(column)
    return columns


NO_PAE_MESSAGE = "needs the PAE matrix, and the results hold no PAE file"

# Why a given program may not have written one.
NO_PAE_HINTS = {
    "boltz1": "Boltz writes pae_<query>_model_<n>.npz only with --write_full_pae",
    "chai1": "Chai-1 writes pae.model_idx_<n>*.npy only when its PAE output is on",
}


def _no_pae_reason(data):
    """Why the PAE scores cannot be computed on this dataset."""
    hint = NO_PAE_HINTS.get(getattr(data, "format", None))
    return f"{NO_PAE_MESSAGE} ({hint})" if hint else NO_PAE_MESSAGE


def compute(data, scores, progress=True, on_error="raise", **params):
    """Compute one or several scores in a single pass over the models.

    Parameters
    ----------
    data : Data
        Dataset; the dataframe is modified in place.
    scores : str or list of str
        Names of the scores to compute, among the keys of `STEPS`.
    progress : bool, optional
        Show a progress bar, unless the dataset is quiet.
    on_error : {"raise", "skip"}, optional
        What to do with a score that fails, because the results lack the PAE
        matrix for instance. ``"raise"``, the default, stops everything;
        ``"skip"`` drops that score, keeps the others and returns why it was
        dropped.
    **params
        Parameters of the scores, by score name::

            compute(data, ["ipSAE", "ipSAE2"], ipSAE={"pae_cutoff": 8.0})

    Returns
    -------
    dict
        ``{score: reason}`` of the scores that were skipped, empty when all
        of them were computed. The dataframe is modified in place.
    """
    if isinstance(scores, str):
        scores = [scores]
    if on_error not in ("raise", "skip"):
        raise ValueError(f"on_error must be 'raise' or 'skip', not {on_error!r}.")

    unknown = [score for score in scores if score not in STEPS]
    if unknown:
        raise ValueError(f"Unknown score(s) {unknown}, choose from {sorted(STEPS)}.")
    unknown = [name for name in params if name not in scores]
    if unknown:
        raise ValueError(
            f"Parameters given for scores that are not computed: {unknown}."
        )

    steps = [STEPS[score] for score in scores]
    skipped = {}

    # An empty `data_file` column is a dataset without PAE as well, but only
    # `skip` reports that one: `raise` keeps warning model by model, as before.
    has_pae = "data_file" in data.df.columns and data.df["data_file"].notna().any()
    pae_steps = [step for step in steps if "pae" in step.needs]
    if pae_steps and not has_pae:
        if on_error == "raise":
            if "data_file" not in data.df.columns:
                raise ValueError(
                    "No 'data_file' column found in the dataframe. "
                    "PAE scores need one."
                )
        else:
            reason = _no_pae_reason(data)
            for step in pae_steps:
                skipped[step.name] = reason
                steps.remove(step)

    if not steps:
        return skipped

    needs = set().union(*(step.needs for step in steps))
    data_files = (
        data.df["data_file"]
        if "data_file" in data.df.columns
        else [None] * len(data.df)
    )

    rows = {step.name: [] for step in steps}
    matrices = {step.name: [] for step in steps}

    disable = not getattr(data, "verbose", True) or not progress
    for index, (pdb, data_file, query) in enumerate(
        tqdm(
            zip(data.df["pdb"], data_files, data.df["query"]),
            total=len(data.df),
            disable=disable,
            desc=" + ".join(step.desc for step in steps),
        )
    ):
        model = Model(data, index, pdb, data_file, query, needs)
        for step in list(steps):
            try:
                values, matrix = _values_and_matrix(
                    step.run(model, **params.get(step.name, {}))
                )
            except Exception as exc:
                if on_error == "raise":
                    raise
                # The score is dropped for every model, not only this one,
                # so a broken score does not fill the dataframe by halves.
                logger.warning(f"{step.name} failed on {pdb}: {exc}")
                skipped[step.name] = f"failed on {pdb}: {exc}"
                steps.remove(step)
                rows.pop(step.name)
                matrices.pop(step.name)
                continue
            rows[step.name].append(values)
            matrices[step.name].append(matrix)

    # Columns are added all at once: a score like ipSAE2 with `details=True`
    # adds a lot of them, and inserting them one by one fragments the frame.
    columns = {}
    for step in steps:
        names = (
            step.order_columns(data, rows[step.name])
            if step.order_columns
            else _ordered_columns(rows[step.name])
        )
        for name in names:
            columns[name] = [values.get(name) for values in rows[step.name]]

    added = {}
    for name, values in columns.items():
        if name in data.df.columns:
            data.df[name] = pd.Series(values, index=data.df.index).to_numpy()
        else:
            added[name] = values
    if added:
        data.df = pd.concat([data.df, pd.DataFrame(added, index=data.df.index)], axis=1)

    for step in steps:
        if step.matrix_column:
            _set_matrix_column(data.df, step.matrix_column, matrices[step.name])

    return skipped


# ── The steps, one per score ───────────────────────────────────────────────


def _step_pdockq(model, **params):
    from .dockq import compute_pdockQ

    if model.coor is None:
        return {"pdockq": None}
    return {"pdockq": compute_pdockQ(model.coor, **params)[0]}


def _step_mpdockq(model, **params):
    from .dockq import compute_mpdockQ
    from .selection import TOKEN_SEL_MPDOCKQ
    from .utils import _unique_preserve_order

    if model.coor is None:
        return {"mpdockq": None}
    if not getattr(model.data, "_mpdockq_warned", False):
        chains = _unique_preserve_order(
            np.asarray(
                model.coor.select_atoms(TOKEN_SEL_MPDOCKQ).models[0].chain_str
            ).tolist()
        )
        if len(chains) < 3:
            model.data._mpdockq_warned = True
            logger.warning(
                f"mpDockQ was fitted on complexes of more than two protein "
                f"chains, but {model.pdb} has {len(chains)}. Use pdockq() instead."
            )
    return {"mpdockq": compute_mpdockQ(model.coor, **params)[0]}


def _step_pdockq2(model, **params):
    from .dockq import compute_pdockQ2
    from .selection import TOKEN_SEL

    if model.coor is None or model.pae is None:
        return {}
    values = compute_pdockQ2(model.coor, model.pae, **params)
    # compute_pdockQ2 orders chains with np.unique on the same selection.
    chain_ids = np.unique(np.asarray(model.coor.select_atoms(TOKEN_SEL).chain_str))
    return {f"pdockq2_{chain}": value[0] for chain, value in zip(chain_ids, values)}


def _order_pdockq2_columns(data, rows):
    """Chains in file order for every query first, then any other chain."""
    columns = []
    for query in data.df["query"].unique():
        for chain in data.chains.get(query, []):
            if f"pdockq2_{chain}" not in columns:
                columns.append(f"pdockq2_{chain}")
    return columns + [c for c in _ordered_columns(rows) if c not in columns]


def _step_LIS(model, pae_cutoff=12.0):
    from .lis import compute_LIS_matrix

    if model.chain_length is None or model.pae is None:
        return None
    return compute_LIS_matrix(model.pae, model.chain_length, pae_cutoff)


def _step_cLIS(model, pae_cutoff=12.0, dist_cutoff=8.0):
    from .lis import compute_cLIS_matrix

    if model.pae is None or model.coor is None:
        return None
    return compute_cLIS_matrix(
        pdb=model.pdb,
        pae_array=model.pae,
        pae_cutoff=pae_cutoff,
        dist_cutoff=dist_cutoff,
        chain_ids=model.chains,
        chain_length=model.chain_length,
        coor=model.coor,
    )


def _pair_matrix(values, chain_ids, prefix):
    """NxN matrix of the directional values of every pair of chains."""
    return [
        [values.get(f"{prefix}_{chain_i}_{chain_j}", 0.0) for chain_j in chain_ids]
        for chain_i in chain_ids
    ]


def _step_ipTM_d0(model):
    from .iptm import compute_iptm_d0_values

    if model.pae is None:
        return {f"ipTM_d0_{model.chains[0]}_{model.chains[1]}": None}, None
    values = compute_iptm_d0_values(
        pae_array=model.pae,
        chain_ids=model.chains,
        chain_length=model.chain_length,
        chain_type=model.chain_type,
    )
    return values, _pair_matrix(values, model.chains, "ipTM_d0")


def _step_ipSAE(model, pae_cutoff=10.0):
    from .iptm import compute_ipSAE_matrix

    if model.pae is None:
        return {f"ipSAE_{model.chains[0]}_{model.chains[1]}": None}, None
    values = compute_ipSAE_matrix(
        pae_array=model.pae,
        pae_cutoff=pae_cutoff,
        chain_ids=model.chains,
        chain_length=model.chain_length,
        chain_type=model.chain_type,
    )
    return values, _pair_matrix(values, model.chains, "ipSAE")


def _step_ipTM_d0_interface(model):
    from .iptm_interface import compute_iptm_d0_interface_values

    if model.pae is None or model.coor is None:
        return {f"ipTM_interface_{model.chains[0]}_{model.chains[1]}": None}
    return compute_iptm_d0_interface_values(
        pdb=model.pdb,
        pae_array=model.pae,
        chain_ids=model.chains,
        chain_length=model.chain_length,
        chain_type=model.chain_type,
        coor=model.coor,
    )


def _step_reactifpTM(model, **params):
    from .reactifptm import compute_reactifptm_values

    if model.pae is None or model.coor is None:
        return {"reactifpTM": None}, None
    values = compute_reactifptm_values(
        pae_array=model.pae,
        chain_ids=model.chains,
        chain_length=model.chain_length,
        pdb=model.pdb,
        coor=model.coor,
        **params,
    )
    return values, _pair_matrix(values, model.chains, "reactifpTM")


def _step_ipSAE2(model, selections=None, details=False, **params):
    from .ipsae2 import ModelTokens, compute_ipSAE2, pairs_to_columns

    if model.coor is None or model.pae is None:
        return {}, None

    query_selections = selections or {}
    if query_selections and all(
        isinstance(value, dict) for value in query_selections.values()
    ):
        query_selections = query_selections.get(model.query, {})

    tokens = ModelTokens(
        model.pdb,
        model.data.chains.get(model.query),
        model.data.chain_type.get(model.query),
        coor=model.coor,
    )
    if len(tokens.atom_index) != len(model.pae):
        raise ValueError(
            f"The PAE matrix of {model.pdb} has {len(model.pae)} rows for "
            f"{len(tokens.atom_index)} tokens in the structure."
        )
    pairs = compute_ipSAE2(model.pae, tokens, selections=query_selections, **params)
    return pairs_to_columns(tokens, pairs, details=details)


def _step_iplddt(model, **params):
    from .plddt import compute_iplddt

    if model.coor is None:
        return {}
    return compute_iplddt(model.coor, model.data.chains.get(model.query), **params)


def _step_chain_plddt(model):
    plddt = model.data.get_plddt(model.index)
    chain_len_sums = np.cumsum([0] + model.chain_length)
    return {
        f"plddt_{chain}": np.mean(plddt[chain_len_sums[i] : chain_len_sums[i + 1]])
        for i, chain in enumerate(model.chains)
    }


def _step_inter_chain_pae(model, fun=np.mean):
    if model.pae is None:
        return {}
    chain_len_sums = np.cumsum([0] + model.chain_length)
    chain_ids = model.chains
    return {
        f"PAE_{chain_ids[i]}_{chain_ids[j]}": fun(
            model.pae[
                chain_len_sums[i] : chain_len_sums[i + 1],
                chain_len_sums[j] : chain_len_sums[j + 1],
            ]
        )
        for i in range(len(chain_ids))
        for j in range(len(chain_ids))
    }


def _step_PAE_matrix(model, fun=np.average):
    if model.chain_length is None or model.pae is None:
        return None
    chain_len_sums = np.cumsum([0] + model.chain_length)
    n_chains = len(model.chain_length)
    matrix = np.zeros((n_chains, n_chains))
    for i in range(n_chains):
        for j in range(n_chains):
            matrix[i, j] = fun(
                model.pae[
                    chain_len_sums[i] : chain_len_sums[i + 1],
                    chain_len_sums[j] : chain_len_sums[j + 1],
                ]
            )
    return matrix


STEPS = {
    step.name: step
    for step in [
        Step("pdockq", {"coor"}, _step_pdockq),
        Step("mpdockq", {"coor"}, _step_mpdockq),
        Step(
            "pdockq2",
            {"coor", "pae"},
            _step_pdockq2,
            order_columns=_order_pdockq2_columns,
        ),
        Step("LIS", {"pae"}, _step_LIS, matrix_column="LIS", desc="LIS_matrix"),
        Step(
            "cLIS",
            {"coor", "pae"},
            _step_cLIS,
            matrix_column="cLIS",
            desc="LIA_matrix",
        ),
        Step("ipTM_d0", {"pae"}, _step_ipTM_d0, matrix_column="ipTM_d0_matrix"),
        Step("ipSAE", {"pae"}, _step_ipSAE, matrix_column="ipSAE_matrix"),
        Step("ipTM_d0_interface", {"coor", "pae"}, _step_ipTM_d0_interface),
        Step("ipSAE2", {"coor", "pae"}, _step_ipSAE2, matrix_column="ipSAE2_matrix"),
        Step(
            "reactifpTM",
            {"coor", "pae"},
            _step_reactifpTM,
            matrix_column="reactifpTM_matrix",
        ),
        Step("iplddt", {"coor"}, _step_iplddt),
        Step("chain_plddt", set(), _step_chain_plddt),
        Step("inter_chain_pae", {"pae"}, _step_inter_chain_pae),
        Step("PAE_matrix", {"pae"}, _step_PAE_matrix, matrix_column="PAE_fun"),
    ]
}
