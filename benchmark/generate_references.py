#!/usr/bin/env python3
"""Run the reference implementations on every model of ``tests/inputs``.

Writes ``tests/reference_scores.json``, which ``tests/test_reference_scores.py``
checks af_analysis against. Regenerating needs the originals and their
dependencies; the tests themselves only need the committed JSON, so the suite
stays offline.

Usage::

    python benchmark/fetch_originals.py
    benchmark/.venv/bin/python benchmark/generate_references.py
    benchmark/.venv/bin/python benchmark/generate_references.py -s ipsae -n 3
"""

import argparse
import json
import os
import sys
import traceback
from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_DIR / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import af_analysis  # noqa: E402
from af_analysis import analysis  # noqa: E402

from adapters import ADAPTERS  # noqa: E402

INPUTS_DIR = PROJECT_DIR / "tests" / "inputs"
OUTPUT_FILE = PROJECT_DIR / "tests" / "reference_scores.json"

# Test input directories, with the format when it cannot be guessed. ftdmp
# holds the output of another program, not models to score.
DATASETS = {
    "af3_local_prot_pep_complex": "AF3_local",
    "beta_amyloid_dimer_cf_1.5.5": None,
    "boltz_results_prot_dna_ligand": None,
    "boltz2_results_prot_dna_ligand": None,
    "chai1_prot_dna_ligand": None,
    "chai1_webserver_prot_dna_ligand": None,
    "fold_2024_07_01_12_14_prot_dna_zn": None,
    "fold_test_protein_arn_atp_mn": None,
    "protenix_prot_dna_ligand": None,
}


class Fixture:
    """One model of the test inputs, with what the originals need to read it."""

    def __init__(self, data, row):
        self.pdb = row["pdb"]
        self.data_file = row.get("data_file")
        if self.data_file is not None and not isinstance(self.data_file, str):
            self.data_file = None
        self.query = row["query"]
        self.chains = list(data.chains[self.query])
        self.chain_length = list(data.chain_length[self.query])
        self._pae = ...

    @property
    def pae(self):
        if self._pae is ...:
            self._pae = analysis.get_pae(self.data_file) if self.data_file else None
        return self._pae

    @property
    def key(self):
        """Path of the model relative to ``tests/inputs``, the JSON key."""
        return str(Path(self.pdb).resolve().relative_to(INPUTS_DIR))


def fixtures(datasets=None):
    """Yield every model of the test input directories."""
    for dataset, fmt in DATASETS.items():
        if datasets and dataset not in datasets:
            continue
        path = INPUTS_DIR / dataset
        if not path.is_dir():
            continue
        data = af_analysis.Data(str(path), format=fmt, verbose=False)
        for _, row in data.df.iterrows():
            if isinstance(row["pdb"], str):
                yield dataset, Fixture(data, row)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "-s",
        "--score",
        action="append",
        choices=sorted(ADAPTERS),
        help="only this score, repeatable; all of them by default",
    )
    parser.add_argument(
        "-d",
        "--dataset",
        action="append",
        choices=sorted(DATASETS),
        help="only this test input directory, repeatable",
    )
    parser.add_argument(
        "-n",
        "--max-models",
        type=int,
        default=None,
        help="at most this many models per dataset, to try things out",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        default=OUTPUT_FILE,
        help=f"where to write the JSON, {OUTPUT_FILE.name} by default",
    )
    args = parser.parse_args(argv)

    scores = args.score or sorted(ADAPTERS)
    # Keep what is already there for the scores that are not regenerated.
    reference = {}
    if args.output.exists():
        reference = json.loads(args.output.read_text())
    for score in scores:
        reference.setdefault(score, {})

    counts = {score: [0, 0, 0] for score in scores}  # scored, skipped, failed
    seen = {}
    for dataset, fixture in fixtures(args.dataset):
        seen[dataset] = seen.get(dataset, 0) + 1
        if args.max_models and seen[dataset] > args.max_models:
            continue
        for score in scores:
            try:
                values = ADAPTERS[score](fixture)
            except Exception:
                traceback.print_exc()
                counts[score][2] += 1
                continue
            if values is None:
                counts[score][1] += 1
                continue
            if "error" in values:
                # Not stored: the committed JSON holds only real scores.
                counts[score][2] += 1
                reference[score].pop(fixture.key, None)
                print(f"  {score} {fixture.key}: {values['error']}")
            else:
                counts[score][0] += 1
                reference[score][fixture.key] = values
        print(f"{dataset}/{Path(fixture.pdb).name}", flush=True)

    args.output.write_text(json.dumps(reference, indent=1, sort_keys=True) + "\n")

    print(f"\nwrote {args.output}")
    print(f"{'score':<12} {'scored':>7} {'unreadable':>11} {'failed':>7}")
    for score in scores:
        scored, skipped, failed = counts[score]
        print(f"{score:<12} {scored:>7} {skipped:>11} {failed:>7}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
