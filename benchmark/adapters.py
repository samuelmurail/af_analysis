#!/usr/bin/env python3
"""Run the reference implementations on one model of the test inputs.

One adapter per score. Each takes a `Fixture` (a model of ``tests/inputs``)
and returns the values the original produced, or ``None`` when the original
cannot read that model. Nothing here reimplements a score: every number comes
from code downloaded by `fetch_originals.py`.

The originals are reached in the way that costs the least fidelity:

- `reactifpTM` and `pDockQ2` expose functions, so they are imported and
  called. The downloaded file is loaded by path, not installed, so the
  pinned copy is what runs.
- `ipSAE` is a script that reads ``sys.argv`` and writes its output next to
  its input, so it is run as a subprocess in a copy of the model. That is
  what the published command line does.
- `LIS` lives in a notebook whose entry point parses ColabFold file names.
  Its numeric core is lifted out cell by cell, verbatim, and run on the PAE
  matrix; the file name parsing is not part of the score and is not
  exercised.
"""

import importlib.util
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

BENCHMARK_DIR = Path(__file__).resolve().parent
ORIGINALS_DIR = BENCHMARK_DIR / "originals"


def _load_module(name, path):
    """Import a downloaded file as a module, without installing it."""
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


# ── reactifpTM ─────────────────────────────────────────────────────────────


def reactifptm(fixture):
    """Scores of hlasimpk/reactifptm, called through its `Reactifptm` class."""
    try:
        import gemmi  # noqa: F401
    except ImportError:
        raise RuntimeError("reactifpTM needs gemmi: pip install gemmi")

    if fixture.data_file is None:
        return None  # the original reads the PAE from a file of its own

    # The downloaded package, not a pip-installed one: importing by path
    # would break its relative imports.
    package_dir = str(ORIGINALS_DIR / "reactifptm")
    if package_dir not in sys.path:
        sys.path.insert(0, package_dir)
    import reactifptm as core  # the downloaded copy

    try:
        runner = core.Reactifptm(fixture.data_file, fixture.pdb, threshold=8.0)
        runner.compute_reactifptm()
    except Exception as exc:
        return {"error": f"{type(exc).__name__}: {exc}"}

    return {
        "reactifptm": runner.reactifptm,
        "pairwise": dict(runner.reactifptm_pairwise or {}),
        "pairwise_max": dict(runner.reactifptm_pairwise_max or {}),
        # Tokens the original kept: it drops ligands, ions and waters.
        "n_token": int(runner.pae_matrix.shape[0]),
        "chain_names": list(runner.chain_names),
    }


# ── pDockQ2 ────────────────────────────────────────────────────────────────


def pdockq2(fixture):
    """Scores of the Elofsson lab pdockq2.py (pmiDockQ), called function by
    function as its own ``main()`` does."""
    try:
        from Bio.PDB.PDBParser import PDBParser
    except ImportError:
        raise RuntimeError("pDockQ2 needs biopython: pip install biopython")

    if not fixture.pdb.endswith(".pdb"):
        return None  # the original parses PDB only
    pae = fixture.pae
    if pae is None:
        return None

    module = _load_module("_orig_pmidockq", ORIGINALS_DIR / "pdockq2" / "pmidockq.py")

    structure = PDBParser(QUIET=True).get_structure("", fixture.pdb)
    chains = [chain.id for chain in structure[0]]

    try:
        plddt_list, contact_lists = [], []
        for index in range(len(chains)):
            others = list(set(chains) - set(chains[index]))
            if_plddt, contacts = module.retrieve_IFplddt(
                structure, chains[index], others, 8
            )
            plddt_list.append(if_plddt)
            contact_lists.append(contacts)

        avg_if_pae = module.retrieve_IFPAEinter(structure, pae, contact_lists, 8)
        result = module.calc_pmidockq(avg_if_pae, plddt_list)
    except Exception as exc:
        return {"error": f"{type(exc).__name__}: {exc}"}

    return {
        "pdockq2": {
            chain: float(value)
            for chain, value in zip(chains, result["pmidockq"].tolist())
        }
    }


# ── ipSAE ──────────────────────────────────────────────────────────────────

# Columns of the ipsae.py output table, by name.
IPSAE_COLUMNS = [
    "Chn1",
    "Chn2",
    "PAE",
    "Dist",
    "Type",
    "ipSAE",
    "ipSAE_d0chn",
    "ipSAE_d0dom",
    "ipTM_af",
    "ipTM_d0chn",
    "pDockQ",
    "pDockQ2",
    "LIS",
    "n0res",
    "n0chn",
    "n0dom",
    "d0res",
    "d0chn",
    "d0dom",
    "nres1",
    "nres2",
    "dist1",
    "dist2",
    "Model",
]


def ipsae(fixture, pae_cutoff=10.0, dist_cutoff=10.0):
    """Scores of DunbrackLab/IPSAE, run as the published command line.

    ipsae.py writes its output next to its input, so the model is copied to a
    temporary directory first and the test inputs are left untouched.
    """
    if fixture.data_file is None:
        return None
    pae_suffix = Path(fixture.data_file).suffix
    pdb_suffix = Path(fixture.pdb).suffix
    # The script dispatches on these four combinations only.
    if pdb_suffix not in (".pdb", ".cif") or pae_suffix not in (".json", ".npz"):
        return None

    script = ORIGINALS_DIR / "ipsae" / "ipsae.py"
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        pae_copy = tmp / f"model{pae_suffix}"
        pdb_copy = tmp / f"model{pdb_suffix}"
        shutil.copy(fixture.data_file, pae_copy)
        shutil.copy(fixture.pdb, pdb_copy)

        process = subprocess.run(
            [
                sys.executable,
                "-I",
                str(script),
                str(pae_copy),
                str(pdb_copy),
                str(pae_cutoff),
                str(dist_cutoff),
            ],
            capture_output=True,
            text=True,
            timeout=600,
            cwd=tmp,
        )
        if process.returncode != 0:
            return {"error": (process.stderr or process.stdout).strip()[-400:]}

        tables = list(tmp.glob("*.txt"))
        main_table = [p for p in tables if not p.name.endswith("_byres.txt")]
        if not main_table:
            return {"error": "ipsae.py wrote no output table"}
        rows = _parse_ipsae_table(main_table[0].read_text())

    return {"pae_cutoff": pae_cutoff, "dist_cutoff": dist_cutoff, "rows": rows}


def _parse_ipsae_table(text):
    """Rows of the ipsae.py table, as dicts of floats and strings."""
    rows = []
    for line in text.splitlines():
        fields = line.split()
        if len(fields) != len(IPSAE_COLUMNS) or fields[0] == "Chn1":
            continue
        row = {}
        for name, value in zip(IPSAE_COLUMNS, fields):
            # The path of the temporary copy: not reproducible, and of no use.
            if name == "Model":
                continue
            try:
                row[name] = float(value)
            except ValueError:
                row[name] = value
        rows.append(row)
    return rows


# ── LIS ────────────────────────────────────────────────────────────────────


def _lis_notebook_core():
    """`reverse_and_scale_matrix` of the AFM-LIS notebook, lifted verbatim."""
    notebook = json.loads((ORIGINALS_DIR / "afm_lis" / "lis_2024.ipynb").read_text())
    source = "".join(notebook["cells"][0]["source"])
    start = source.index("def reverse_and_scale_matrix")
    end = source.index("def process_pdb_files")
    namespace = {"np": np}
    exec(compile(source[start:end], "<AFM-LIS notebook>", "exec"), namespace)
    return namespace["reverse_and_scale_matrix"]


def lis(fixture, pae_cutoff=12.0):
    """LIS and LIA of the AFM-LIS notebook, block by block.

    The notebook splits the PAE in four blocks at the length of chain A and
    scores each one; the lines below are its own, with ``protein_a_len``
    generalised to the boundary of any pair of chains so that a model of more
    than two chains can be covered as well.
    """
    pae = fixture.pae
    if pae is None or len(fixture.chain_length) < 2:
        return None
    reverse_and_scale_matrix = _lis_notebook_core()

    bounds = np.cumsum([0] + list(fixture.chain_length))
    thresholded_pae = np.where(pae < pae_cutoff, 1, 0)
    scaled_pae = reverse_and_scale_matrix(pae, pae_cutoff)

    pairs = {}
    for i, chain_i in enumerate(fixture.chains):
        for j, chain_j in enumerate(fixture.chains):
            rows = slice(bounds[i], bounds[i + 1])
            cols = slice(bounds[j], bounds[j + 1])
            selected = scaled_pae[rows, cols][thresholded_pae[rows, cols] == 1]
            score = float(np.mean(selected)) if selected.size > 0 else 0.0
            pairs[f"{chain_i}_{chain_j}"] = {
                "LIS": score,
                "LIA": int(np.count_nonzero(thresholded_pae[rows, cols])),
            }
    return {"pae_cutoff": pae_cutoff, "pairs": pairs}


ADAPTERS = {
    "reactifptm": reactifptm,
    "pdockq2": pdockq2,
    "ipsae": ipsae,
    "lis": lis,
}
