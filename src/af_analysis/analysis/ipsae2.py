#!/usr/bin/env python3
# coding: utf-8

"""ipSAE2 scores, the directional PAE-based confidence scores of Dunbrack.

Implementation of https://github.com/DunbrackLab/IPSAE2 (MIT license), using
``pdb_cpp`` to read the structures, so that any part of a model can be scored
with a ``pdb_cpp`` atom selection.

Cite:

.. [1] Dunbrack RL Jr. "Rēs ipSAE loquunt: What's wrong with AlphaFold's
   ipTM score and how to fix it" bioRxiv (2025).
   https://doi.org/10.1101/2025.02.10.637595
.. [2] ipSAE2 preprint, https://doi.org/10.64898/2026.11.02.763449
"""

import logging

import numpy as np
import pandas as pd
import pdb_cpp
from tqdm.auto import tqdm

from .pae import get_pae
from .selection import TOKEN_SEL
from .utils import _set_matrix_column

logger = logging.getLogger(__name__)

# Defaults of ipSAE2 v0.1.13.
PAE_CUTOFF = 10.0
CONTACT_CUTOFF = 5.0
FIXED_D0 = 2.0
PROTEIN_MIN_D0 = 2.0

# Scored molecule types, from the most to the least complex. For a pair of
# different types, the score aligned on the more complex one is kept.
TYPE_ORDER = ("protein", "nucleic_acid", "ligand", "ion")
# Only protein and nucleic acid tokens are filtered by the PAE cutoff, and
# only protein tokens use a length-dependent d0.
POLYMER_TYPES = ("protein", "nucleic_acid")

# Atoms defining the reference frame of a residue; a token without them
# cannot be aligned on.
FRAME_ATOMS = {
    "protein": ("N", "CA", "C"),
    "nucleic_acid": ("C1'", "C3'", "C4'"),
}


def protein_d0(n_residues, min_d0=PROTEIN_MIN_D0):
    """Return the TM-score normalization d0 of a protein of `n_residues`."""
    length = np.maximum(np.asarray(n_residues, dtype=float), 1.0)
    return np.maximum(min_d0, 1.24 * np.cbrt(length - 15.0) - 1.8)


def _ptm(pae, d0):
    """Convert PAE values (number or array) to pTM scores."""
    return 1.0 / (1.0 + (pae / d0) ** 2.0)


class ModelTokens:
    """Tokens of one model: the rows and columns of its PAE matrix.

    Polymer residues give one token each, ligands and ions one per heavy
    atom, which is the tokenization used by AlphaFold3-like predictors.

    Attributes
    ----------
    coor : pdb_cpp.Coor
        The structure.
    atom_index : np.ndarray
        Index, in the structure, of the atom representing each token.
    chain : np.ndarray
        Chain of each token.
    unit : np.ndarray
        Scoring unit of each token: a residue for polymers, an atom
        otherwise. Tokens of one unit count once in a score.
    type : np.ndarray
        Molecule type of each token, one of `TYPE_ORDER`.
    frame_valid : np.ndarray
        Whether a token can be used as an alignment reference.
    """

    def __init__(self, pdb_path, chains=None, chain_types=None):
        self.coor = pdb_cpp.Coor(str(pdb_path))
        self.model = self.coor.models[0]
        self.atom_index = np.asarray(self.coor.get_index_select(TOKEN_SEL), dtype=int)

        atom_chain = np.asarray(self.model.chain_str)
        atom_resid = np.asarray(self.model.uniq_resid).reshape(-1)
        atom_name = np.asarray(self.model.name_str)

        self.chain = atom_chain[self.atom_index]
        self.resid = atom_resid[self.atom_index]
        # dtype=object: fixed-width NumPy strings would truncate the longer
        # ligand keys set below, merging distinct atoms into one unit.
        self.unit = np.array(
            [f"{chain}:{resid}" for chain, resid in zip(self.chain, self.resid)],
            dtype=object,
        )

        self.chain_ids = list(dict.fromkeys(atom_chain.tolist()))
        self.type = self._token_types(atom_chain, atom_resid, chains, chain_types)
        # Ligand and ion tokens are single atoms: each is its own unit.
        for i in np.flatnonzero(np.isin(self.type, POLYMER_TYPES, invert=True)):
            self.unit[i] = f"{self.chain[i]}:atom:{self.atom_index[i]}"
        self.frame_valid = self._frame_validity(atom_chain, atom_resid, atom_name)
        self.atom_unit = self._atom_units(atom_chain, atom_resid)

    def _atom_units(self, atom_chain, atom_resid):
        """Scoring unit of every atom of the structure, used for contacts."""
        chain_type = dict(zip(self.chain, self.type))
        units = np.array(
            [f"{chain}:{resid}" for chain, resid in zip(atom_chain, atom_resid)],
            dtype=object,
        )
        for i, chain in enumerate(atom_chain):
            if chain_type.get(chain) not in POLYMER_TYPES:
                units[i] = f"{chain}:atom:{i}"
        return units

    def _token_types(self, atom_chain, atom_resid, chains, chain_types):
        """Molecule type of each token, from the `Data` chain types."""
        types = {}
        known = dict(zip(chains or [], chain_types or []))
        for chain in self.chain_ids:
            chain_type = known.get(chain, "ligand")
            if chain_type == "ligand":
                # A single-atom molecule is an ion: it has no reference frame
                # and keeps a fixed d0.
                n_residues = len(np.unique(atom_resid[atom_chain == chain]))
                n_atoms = int(np.sum(atom_chain == chain))
                if n_atoms == 1 or (n_residues == 1 and n_atoms == 1):
                    chain_type = "ion"
            types[chain] = chain_type
        return np.array([types[chain] for chain in self.chain])

    def _frame_validity(self, atom_chain, atom_resid, atom_name):
        """Whether each token can serve as an alignment reference frame."""
        xyz = np.asarray(self.coor.xyz, dtype=float)
        valid = np.zeros(len(self.atom_index), dtype=bool)
        for i, (chain, resid, token_type) in enumerate(
            zip(self.chain, self.resid, self.type)
        ):
            if token_type == "ion":
                continue  # a single atom defines no frame
            residue = (atom_chain == chain) & (atom_resid == resid)
            names = atom_name[residue]
            positions = xyz[residue]
            required = FRAME_ATOMS.get(token_type)
            if required is not None:
                found = [np.flatnonzero(names == name) for name in required]
                if any(len(index) == 0 for index in found):
                    continue
                points = np.array([positions[index[0]] for index in found])
            else:
                # Ligand atom: use itself and its two closest neighbours.
                origin = xyz[self.atom_index[i]]
                others = positions[np.linalg.norm(positions - origin, axis=1) > 1e-5]
                if len(others) < 2:
                    continue
                closest = np.argsort(np.linalg.norm(others - origin, axis=1))[:2]
                points = np.array([origin, *others[closest]])
            # Three collinear atoms do not define a frame either.
            normal = np.cross(points[1] - points[0], points[2] - points[0])
            valid[i] = np.linalg.norm(normal) > 1e-4
        return valid

    def select(self, selection):
        """Return the token indices of a ``pdb_cpp`` atom selection.

        A token belongs to the selection when its own atom is selected, so
        selecting whole residues (``chain A and resid 10:20``) selects their
        tokens, and partial residues do not.
        """
        try:
            atoms = self.coor.get_index_select(str(selection))
        except (ValueError, RuntimeError) as exc:
            raise ValueError(f"Invalid selection '{selection}': {exc}") from exc
        return np.flatnonzero(np.isin(self.atom_index, np.asarray(atoms, dtype=int)))

    def contact_units(self, selection_1, selection_2, cutoff=CONTACT_CUTOFF):
        """Return the units of each selection within `cutoff` of the other."""
        heavy_1 = f"(({selection_1}) and noh)"
        heavy_2 = f"(({selection_2}) and noh)"
        contacts = []
        for near, far in ((heavy_1, heavy_2), (heavy_2, heavy_1)):
            atoms = self.coor.get_index_select(f"{near} and within {cutoff} of {far}")
            # A polymer residue is in contact through any of its atoms, not
            # only the atom carrying its token.
            contacts.append(set(self.atom_unit[np.asarray(atoms, dtype=int)]))
        return contacts[0], contacts[1]

    def label(self, indices):
        """Return a short description of a group of tokens, e.g. ``AA_120``."""
        indices = np.asarray(indices, dtype=int)
        if not len(indices):
            return "-"
        types = set(self.type[indices])
        if types <= {"protein"}:
            return f"AA_{len(set(self.unit[indices]))}"
        if types <= {"nucleic_acid"}:
            resnames = {
                str(name)
                for name in np.asarray(self.model.resname_str)[self.atom_index[indices]]
            }
            dna = bool(resnames & {"DA", "DC", "DG", "DT", "DI", "DU"})
            rna = bool(resnames & {"A", "C", "G", "U", "I"})
            kind = "NUC" if dna and rna else "DNA" if dna else "RNA" if rna else "NA"
            return f"{kind}_{len(set(self.unit[indices]))}"
        resnames = np.asarray(self.model.resname_str)[self.atom_index[indices]]
        return "+".join(dict.fromkeys(str(name) for name in resnames))


def score_direction(
    pae,
    tokens,
    aligned,
    scored,
    pae_cutoff=PAE_CUTOFF,
    fixed_d0=FIXED_D0,
    protein_min_d0=PROTEIN_MIN_D0,
    protein_fixed_d0=None,
):
    """Score one direction: align on `aligned` tokens, score the `scored` ones.

    Each valid alignment token gives one score, the mean over the scored
    units; the best alignment token is kept.

    Parameters
    ----------
    pae : np.ndarray
        PAE matrix of the model.
    tokens : ModelTokens
        Tokens of the model.
    aligned, scored : np.ndarray
        Token indices of the two objects.
    pae_cutoff : float, optional
        Scored polymer tokens with a higher PAE are ignored.
    fixed_d0 : float, optional
        d0 used when no protein is scored.
    protein_min_d0 : float, optional
        Lowest d0 of the length-dependent protein formula.
    protein_fixed_d0 : float, optional
        Use this d0 for proteins instead of the length-dependent one.

    Returns
    -------
    dict
        `ipsae`, `ipae`, `n0`, `d0` and `n_contact`, or `None` values when no
        token of `aligned` has a valid reference frame.
    """
    aligned = np.asarray(aligned, dtype=int)
    scored = np.asarray(scored, dtype=int)
    empty = dict(ipsae=None, ipae=None, n0=None, d0=None, units=set())
    frames = aligned[tokens.frame_valid[aligned]]
    if not len(frames) or not len(scored):
        return empty

    sub_pae = np.asarray(pae[np.ix_(frames, scored)], dtype=float)
    scored_types = tokens.type[scored]
    is_polymer = np.isin(scored_types, POLYMER_TYPES)
    # Ligands and ions have no PAE cutoff, but a mixed object keeps one.
    if is_polymer.any():
        keep = np.isfinite(sub_pae) & (sub_pae <= pae_cutoff)
    else:
        keep = np.isfinite(sub_pae)

    units = tokens.unit[scored]
    unique_units, unit_of_token = np.unique(units, return_inverse=True)
    n_units = len(unique_units)
    # A residue tokenized by atoms counts once: average its tokens first.
    per_unit = np.zeros((len(frames), n_units))
    per_unit_pae = np.zeros((len(frames), n_units))
    counts = np.zeros((len(frames), n_units))
    np.add.at(counts.T, unit_of_token, keep.T)
    np.add.at(per_unit_pae.T, unit_of_token, np.where(keep, sub_pae, 0.0).T)
    selected = counts > 0
    mean_pae = np.divide(per_unit_pae, counts, out=per_unit_pae, where=selected)

    n0 = selected.sum(axis=1)
    if "protein" in scored_types:
        if protein_fixed_d0 is not None:
            d0 = np.full(len(frames), float(protein_fixed_d0))
        else:
            # Only the protein units set the length used for d0.
            is_protein_unit = np.zeros(n_units, dtype=bool)
            is_protein_unit[unit_of_token[scored_types == "protein"]] = True
            d0 = protein_d0((selected & is_protein_unit).sum(axis=1), protein_min_d0)
    else:
        d0 = np.full(len(frames), float(fixed_d0))

    # The pTM kernel is applied per token, then averaged over the units.
    scores = np.where(keep, _ptm(sub_pae, d0[:, None]), 0.0)
    np.add.at(per_unit.T, unit_of_token, scores.T)
    with np.errstate(invalid="ignore"):
        per_unit = np.divide(per_unit, counts, out=per_unit, where=selected)
    totals = np.divide(
        per_unit.sum(axis=1), n0, out=np.zeros(len(frames)), where=n0 > 0
    )

    best = int(np.argmax(totals))
    chosen = selected[best]
    return dict(
        ipsae=float(totals[best]),
        ipae=float(mean_pae[best][chosen].mean()) if chosen.any() else None,
        n0=int(n0[best]),
        d0=float(d0[best]),
        units=set(unique_units[chosen]),
    )


def _pair_type(types):
    """Return the most complex molecule type of a set of token types."""
    for molecule in TYPE_ORDER:
        if molecule in types:
            return molecule
    return "ligand"


def compute_ipSAE2(
    pae,
    tokens,
    selections=None,
    pae_cutoff=PAE_CUTOFF,
    contact_cutoff=CONTACT_CUTOFF,
    all_pairs=False,
    fixed_d0=FIXED_D0,
    protein_min_d0=PROTEIN_MIN_D0,
    protein_fixed_d0=None,
):
    """Compute the ipSAE2 scores of every pair of objects of one model.

    Objects are the chains of the model, plus the user `selections`.

    Parameters
    ----------
    pae : np.ndarray
        PAE matrix of the model.
    tokens : ModelTokens
        Tokens of the model.
    selections : dict, optional
        ``{name: pdb_cpp selection}`` scored in addition to the chains.
    pae_cutoff, contact_cutoff : float, optional
        PAE cutoff of the scored polymer tokens, and heavy-atom distance
        under which two objects are considered in contact.
    all_pairs : bool, optional
        Score pairs without any contact too.
    fixed_d0, protein_min_d0, protein_fixed_d0 : float, optional
        See `score_direction`.

    Returns
    -------
    list of dict
        One row per scored pair, with the directional scores `ipSAE2_12`
        (aligned on the first object) and `ipSAE2_21`, and the final
        `ipSAE2`.
    """
    objects = {chain: f"chain {chain}" for chain in tokens.chain_ids}
    for name, selection in (selections or {}).items():
        if name in objects:
            raise ValueError(f"Selection '{name}' has the name of a chain")
        objects[str(name)] = selection

    indices, types = {}, {}
    for name, selection in objects.items():
        indices[name] = tokens.select(selection)
        if not len(indices[name]):
            raise ValueError(f"Selection '{selection}' ({name}) matches no token")
        types[name] = _pair_type(set(tokens.type[indices[name]]))

    # Chains first, by decreasing complexity, then the user selections.
    names = sorted(tokens.chain_ids, key=lambda name: TYPE_ORDER.index(types[name]))
    names += [name for name in objects if name not in tokens.chain_ids]

    rows = []
    for i, name_1 in enumerate(names):
        for name_2 in names[i + 1 :]:
            type_1, type_2 = types[name_1], types[name_2]
            if type_1 == type_2 == "ion":
                continue  # neither ion has a reference frame
            if np.intersect1d(indices[name_1], indices[name_2]).size:
                continue  # overlapping objects are not compared
            contact_1, contact_2 = tokens.contact_units(
                objects[name_1], objects[name_2], contact_cutoff
            )
            if not (contact_1 and contact_2) and not all_pairs:
                continue
            common = dict(
                pae_cutoff=pae_cutoff,
                fixed_d0=fixed_d0,
                protein_min_d0=protein_min_d0,
                protein_fixed_d0=protein_fixed_d0,
            )
            forward = score_direction(
                pae, tokens, indices[name_1], indices[name_2], **common
            )
            backward = score_direction(
                pae, tokens, indices[name_2], indices[name_1], **common
            )
            # Same types: keep the best direction. Different types: keep the
            # one aligned on the more complex molecule, which comes first.
            if type_1 == type_2 and backward["ipsae"] is not None:
                if forward["ipsae"] is None or backward["ipsae"] > forward["ipsae"]:
                    best, source = backward["ipsae"], "ipSAE2_21"
                else:
                    best, source = forward["ipsae"], "ipSAE2_12"
            else:
                best = forward["ipsae"]
                source = "ipSAE2_12" if best is not None else None
            rows.append(
                {
                    "name_1": name_1,
                    "name_2": name_2,
                    "type_1": type_1,
                    "type_2": type_2,
                    "mol_1": tokens.label(indices[name_1]),
                    "mol_2": tokens.label(indices[name_2]),
                    "ipSAE2": best,
                    "ipSAE2_12": forward["ipsae"],
                    "ipSAE2_21": backward["ipsae"],
                    "ipSAE2_source": source,
                    "iPAE_12": forward["ipae"],
                    "iPAE_21": backward["ipae"],
                    "n0_12": forward["n0"],
                    "n0_21": backward["n0"],
                    "d0_12": forward["d0"],
                    "d0_21": backward["d0"],
                    # A direction that cannot be scored has no contact count.
                    "n_contact_12": _contacts(forward, contact_2),
                    "n_contact_21": _contacts(backward, contact_1),
                }
            )
    return rows


def ipSAE2(
    data,
    selections=None,
    pae_cutoff=PAE_CUTOFF,
    contact_cutoff=CONTACT_CUTOFF,
    all_pairs=False,
    fixed_d0=FIXED_D0,
    protein_min_d0=PROTEIN_MIN_D0,
    protein_fixed_d0=None,
    details=False,
):
    """Add the ipSAE2 scores of every model to the dataframe.

    ipSAE2 scores how confidently one molecule is placed relative to another,
    from the PAE matrix. Scores are directional: ``ipSAE2_A_B`` is aligned on
    chain A and scores chain B.

    Parts of a model can be scored by giving `selections`, written in the
    `pdb_cpp selection language
    <https://pdb-cpp.readthedocs.io/en/latest/guide/selection.html>`_, for
    example the CDRs of an antibody::

        ipSAE2(data, selections={"CDRs": "chain B and resid 23:35 50:58"})

    A selection is scored against every chain and selection it does not
    overlap, including other parts of its own chain.

    Parameters
    ----------
    data : Data
        Dataset; the dataframe is modified in place.
    selections : dict, optional
        ``{name: selection}`` applying to all queries, or
        ``{query: {name: selection}}`` per query. A selection must match
        whole residues; a token belongs to it when its own atom (CA, P or a
        ligand heavy atom) is selected.
    pae_cutoff : float, optional
        Scored protein and nucleic acid tokens with a higher PAE are
        ignored. Ligands and ions have no cutoff.
    contact_cutoff : float, optional
        Only pairs with heavy atoms closer than this are scored.
    all_pairs : bool, optional
        Score pairs without contact too.
    fixed_d0 : float, optional
        d0 of nucleic acids, ligands and ions.
    protein_min_d0 : float, optional
        Lowest d0 of proteins. ipSAE2 0.1.13 raised it from 1.0 to 2.0.
    protein_fixed_d0 : float, optional
        Fixed d0 for proteins, to compare objects of different sizes.
    details : bool, optional
        Also add the `iPAE`, `n0`, `d0` and contact columns of each pair.

    Returns
    -------
    None
        Columns ``ipSAE2_<object 1>_<object 2>`` are added, with the
        directional scores, as well as ``ipSAE2``, the best score of the
        model, and ``ipSAE2_matrix``, the chain matrix.
    """
    rows, matrices = [], []
    disable = not getattr(data, "verbose", True)

    for pdb, query, data_file in tqdm(
        zip(data.df["pdb"], data.df["query"], data.df["data_file"]),
        total=len(data.df),
        disable=disable,
        desc="ipSAE2",
    ):
        pae = None if pd.isna(pdb) else get_pae(data_file)
        if pae is None:
            logger.warning(f"No PAE matrix or structure found for query {query}.")
            rows.append({})
            matrices.append(None)
            continue

        query_selections = selections or {}
        if query_selections and all(
            isinstance(value, dict) for value in query_selections.values()
        ):
            query_selections = query_selections.get(query, {})

        tokens = ModelTokens(pdb, data.chains.get(query), data.chain_type.get(query))
        if len(tokens.atom_index) != len(pae):
            raise ValueError(
                f"The PAE matrix of {pdb} has {len(pae)} rows for "
                f"{len(tokens.atom_index)} tokens in the structure."
            )
        pairs = compute_ipSAE2(
            pae,
            tokens,
            selections=query_selections,
            pae_cutoff=pae_cutoff,
            contact_cutoff=contact_cutoff,
            all_pairs=all_pairs,
            fixed_d0=fixed_d0,
            protein_min_d0=protein_min_d0,
            protein_fixed_d0=protein_fixed_d0,
        )

        values = {}
        for pair in pairs:
            name_1, name_2 = pair["name_1"], pair["name_2"]
            columns = ["ipSAE2"] + (
                ["iPAE", "n0", "d0", "n_contact"] if details else []
            )
            for column in columns:
                # A direction without any valid alignment frame is missing,
                # which is not the same as a zero score.
                values[f"{column}_{name_1}_{name_2}"] = _or_nan(pair[f"{column}_12"])
                values[f"{column}_{name_2}_{name_1}"] = _or_nan(pair[f"{column}_21"])
        scores = [pair["ipSAE2"] for pair in pairs if pair["ipSAE2"] is not None]
        values["ipSAE2"] = max(scores) if scores else np.nan
        rows.append(values)

        chain_ids = tokens.chain_ids
        by_pair = {(pair["name_1"], pair["name_2"]): pair for pair in pairs}
        matrices.append(
            [
                [
                    (
                        0.0
                        if chain_i == chain_j
                        else _directional(by_pair, chain_i, chain_j)
                    )
                    for chain_j in chain_ids
                ]
                for chain_i in chain_ids
            ]
        )

    scores_df = pd.DataFrame(rows, index=data.df.index)
    # New columns are added at once: `details=True` adds a lot of them, and
    # inserting them one by one fragments the dataframe.
    existing = [column for column in scores_df.columns if column in data.df.columns]
    for column in existing:
        data.df[column] = scores_df[column].to_numpy()
    added = [column for column in scores_df.columns if column not in existing]
    if added:
        data.df = pd.concat([data.df, scores_df[added]], axis=1)
    _set_matrix_column(data.df, "ipSAE2_matrix", matrices)


def _contacts(direction, contact_units):
    """Number of scored units of `direction` in contact, None if not scored."""
    if direction["ipsae"] is None:
        return None
    return len(direction["units"] & contact_units)


def _or_nan(value):
    """Return `value`, or NaN when the direction could not be scored."""
    return np.nan if value is None else value


def _directional(by_pair, aligned, scored):
    """Return the score aligned on `aligned`, or 0.0 if the pair is absent."""
    pair = by_pair.get((aligned, scored))
    if pair is not None:
        return pair["ipSAE2_12"] if pair["ipSAE2_12"] is not None else 0.0
    pair = by_pair.get((scored, aligned))
    if pair is not None:
        return pair["ipSAE2_21"] if pair["ipSAE2_21"] is not None else 0.0
    return 0.0
