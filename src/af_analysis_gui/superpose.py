"""Rigid-body superposition of a few selected models for the GUI.

The coordinates are rewritten in place in the original PDB/mmCIF text, so that
everything else in the file (entities, ligands, B-factors, chain names, ...) is
kept for the viewer.
"""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pdb_cpp

# One atom per residue is used for the superposition.
_REPRESENTATIVE_ATOMS = ("CA", "C4'")
_MIN_PAIRS = 3
# Below this identity (over the shorter chain), chains are considered unrelated.
_MIN_IDENTITY = 0.3
_CIF_TOKEN = re.compile(r"'(?:[^']|'(?=\S))*'|\"(?:[^\"]|\"(?=\S))*\"|\S+")


def structure_format(path) -> str:
    """Return the Mol* format name ("pdb" or "mmcif") of a structure file."""
    return "pdb" if Path(str(path)).suffix.lower() == ".pdb" else "mmcif"


def _representative_atoms(coor) -> dict[str, tuple[list[str], np.ndarray]]:
    """Return {chain: (residue names, coordinates)} of CA / C4' atoms."""
    xyz = np.asarray(coor.xyz, dtype=float)
    chains: dict[str, tuple[list[str], list[int]]] = {}
    for i, (name, elem, chain, resname) in enumerate(
        zip(coor.name_str, coor.elem_str, coor.chain_str, coor.resname_str)
    ):
        # The element check excludes calcium ions, also named "CA".
        if name in _REPRESENTATIVE_ATOMS and elem.strip().upper() in ("C", ""):
            resnames, indices = chains.setdefault(chain, ([], []))
            resnames.append(resname)
            indices.append(i)
    return {
        chain: (resnames, xyz[indices]) for chain, (resnames, indices) in chains.items()
    }


def _paired_coordinates(mobile, reference, chain_ids):
    """Return the matching coordinates of two models, chain by chain."""
    mobile_atoms = _representative_atoms(mobile)
    reference_atoms = _representative_atoms(reference)
    mobile_xyz, reference_xyz = [np.empty((0, 3))], [np.empty((0, 3))]

    for chain in chain_ids:
        if chain not in mobile_atoms or chain not in reference_atoms:
            continue
        names_mob, xyz_mob = mobile_atoms[chain]
        names_ref, xyz_ref = reference_atoms[chain]
        if names_mob == names_ref:
            mobile_xyz.append(xyz_mob)
            reference_xyz.append(xyz_ref)
            continue
        # Different sequences (e.g. models of two queries): align them first.
        try:
            index_mob, index_ref = pdb_cpp.core.get_common_atoms(
                mobile,
                reference,
                chain_1=[chain],
                chain_2=[chain],
                back_names=["CA"],
                matrix_file=pdb_cpp.alignment._default_matrix_file(),
                identical_only=True,
            )
        except (RuntimeError, ValueError):
            continue  # not a protein chain
        if len(index_mob) >= _MIN_IDENTITY * min(len(names_mob), len(names_ref)):
            mobile_xyz.append(np.asarray(mobile.xyz, dtype=float)[index_mob])
            reference_xyz.append(np.asarray(reference.xyz, dtype=float)[index_ref])

    return np.concatenate(mobile_xyz), np.concatenate(reference_xyz)


def kabsch(mobile: np.ndarray, reference: np.ndarray):
    """Return (rotation, translation, rmsd) such as mobile @ R + t ~ reference."""
    center_mob, center_ref = mobile.mean(axis=0), reference.mean(axis=0)
    u, _, vt = np.linalg.svd((mobile - center_mob).T @ (reference - center_ref))
    # Avoid improper rotations (mirror images).
    correction = np.diag([1.0, 1.0, np.sign(np.linalg.det(u @ vt))])
    rotation = u @ correction @ vt
    translation = center_ref - center_mob @ rotation
    diff = mobile @ rotation + translation - reference
    return rotation, translation, float(np.sqrt((diff**2).sum(axis=1).mean()))


def _transform_pdb(text, rotation, translation):
    lines = text.splitlines()
    for i, line in enumerate(lines):
        if line.startswith(("ATOM", "HETATM")):
            xyz = np.array([float(line[k : k + 8]) for k in (30, 38, 46)])
            x, y, z = xyz @ rotation + translation
            lines[i] = f"{line[:30]}{x:8.3f}{y:8.3f}{z:8.3f}{line[54:]}"
    return "\n".join(lines) + "\n"


def _transform_mmcif(text, rotation, translation):
    lines = text.splitlines()
    columns = [
        i for i, line in enumerate(lines) if line.strip().startswith("_atom_site.")
    ]
    names = [lines[i].strip().split(".", 1)[1].split()[0] for i in columns]
    if not {"Cartn_x", "Cartn_y", "Cartn_z"} <= set(names):
        raise ValueError("No atom coordinates found in the mmCIF file")
    xyz_columns = [names.index(f"Cartn_{axis}") for axis in "xyz"]

    for i in range(columns[-1] + 1, len(lines)):
        line = lines[i]
        if not line.strip() or line.startswith(("#", "_", "loop_", "data_")):
            break
        tokens = list(_CIF_TOKEN.finditer(line))
        if len(tokens) != len(names):
            raise ValueError("Unsupported mmCIF layout: expected one atom per line")
        spans = [tokens[c].span() for c in xyz_columns]
        xyz = np.array([float(line[a:b]) for a, b in spans]) @ rotation + translation
        # Replace from right to left, so that the remaining spans stay valid.
        for (a, b), value in sorted(zip(spans, xyz), reverse=True):
            line = f"{line[:a]}{value:.3f}{line[b:]}"
        lines[i] = line
    return "\n".join(lines) + "\n"


def transform_text(text, file_format, rotation, translation) -> str:
    """Apply a rigid-body transformation to the atoms of a PDB/mmCIF text."""
    transform = _transform_pdb if file_format == "pdb" else _transform_mmcif
    return transform(text, rotation, translation)


def superpose_files(paths, chain=None, align=True):
    """Superpose structure files on the first one that can be read.

    Parameters
    ----------
    paths : list
        Structure files (`None` for a missing file).
    chain : str, optional
        Chain used for the superposition, all chains by default.
    align : bool, optional
        If `False`, keep the original coordinates.

    Returns
    -------
    tuple
        List of one dict per file, and the list of chains of the reference
        that can be used for the superposition. A dict contains either an
        `error`, or `structure_text`, `structure_format`, `reference`,
        `aligned`, `rmsd` and `n_aligned`.
    """
    results = []
    reference = None
    chains: list[str] = []

    for path in paths:
        if not isinstance(path, (str, Path)) or not Path(path).is_file():
            results.append({"error": f"Structure file not found: {path}"})
            continue
        try:
            file_format = structure_format(path)
            text = Path(path).read_text(encoding="utf-8", errors="ignore")
            coor = pdb_cpp.Coor(str(path))
            item = {
                "structure_text": text,
                "structure_format": file_format,
                "reference": reference is None,
                "aligned": False,
                "rmsd": None,
                "n_aligned": 0,
            }
            if reference is None:
                reference = coor
                chains = list(_representative_atoms(coor))
            elif align:
                mob, ref = _paired_coordinates(
                    coor, reference, [chain] if chain else chains
                )
                if len(mob) >= _MIN_PAIRS:
                    rotation, translation, rmsd = kabsch(mob, ref)
                    item["structure_text"] = transform_text(
                        text, file_format, rotation, translation
                    )
                    item.update(aligned=True, rmsd=rmsd, n_aligned=len(mob))
            results.append(item)
        except (OSError, RuntimeError, ValueError) as exc:
            results.append({"error": f"Could not superpose {path}: {exc}"})

    return results, chains
