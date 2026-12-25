# Benchmark against the original implementations

This directory checks that af_analysis reproduces the scores of the methods
it implements, by running the **original** code of each one on the models in
`tests/inputs` and comparing, score by score and chain pair by chain pair.

Nothing here reimplements a score: every expected value comes from code
published by the authors of the method, downloaded at a pinned commit.

## What is compared

| Score        | Original                                                                        | Driven by |
| ------------ | ------------------------------------------------------------------------------- | --------- |
| pDockQ2      | [afm-benchmark `src/pdockq2.py`][pdockq2] (pmiDockQ), Zhu *et al.* 2023, AGPL-3.0 | imported  |
| LIS          | [AFM-LIS `old/…20240421.ipynb`][afmlis], Kim *et al.* 2024                        | notebook  |
| ipSAE        | [DunbrackLab/IPSAE `ipsae.py`][ipsae], Dunbrack 2025                              | CLI       |
| reactifpTM   | [hlasimpk/reactifptm][reactifptm], Simpkin *et al.* 2026, MIT                     | imported  |

[pdockq2]: https://gitlab.com/ElofssonLab/afm-benchmark/-/blob/main/src/pdockq2.py
[afmlis]: https://github.com/flyark/AFM-LIS
[ipsae]: https://github.com/DunbrackLab/IPSAE
[reactifptm]: https://github.com/hlasimpk/reactifptm

Each original is reached in the way that costs the least fidelity:

- **imported**: the downloaded file is loaded by path and its own functions
  are called, in the order its `main()` calls them.
- **CLI**: `ipsae.py` reads `sys.argv` and writes next to its input, so it is
  run as a subprocess on a copy of the model, exactly as published. Only the
  directional (`asym`) rows of its table are compared; its `max` rows are the
  better of the two directions, which af_analysis does not store.
- **notebook**: the AFM-LIS entry point parses ColabFold file names. Its
  numeric core (`reverse_and_scale_matrix` and the block means) is lifted out
  verbatim and run on the PAE matrix; the file name parsing is not part of
  the score.

ipSAE also prints its own pDockQ2 and LIS, which agree with the two other
originals, so those two scores are cross-checked by two independent codes.

## Running it

```bash
python benchmark/fetch_originals.py          # download, pinned; writes originals.lock.json
python -m venv --system-site-packages benchmark/.venv
benchmark/.venv/bin/pip install biopython gemmi
benchmark/.venv/bin/python benchmark/generate_references.py
pytest tests/test_reference_scores.py
```

`fetch_originals.py --check` verifies the downloaded files against
`originals.lock.json`, which records the sha256 of each one: it tells you
whether upstream moved under its pin.

`generate_references.py` writes `tests/reference_scores.json`, which is
committed. The test suite reads only that file, so `pytest` needs neither the
network nor the originals nor their dependencies. Regenerate it when an
original is updated, or with `-s <score>` and `-d <dataset>` for one at a
time.

`benchmark/originals/` and `benchmark/.venv/` are not tracked: the upstream
projects carry their own licences, so they are downloaded rather than
vendored into this repository.

## Agreement

Over every model of `tests/inputs` the originals can read:

| Score                      | Comparisons | Max abs. difference |
| -------------------------- | ----------- | ------------------- |
| pDockQ2                    | 80          | 1.2e-08             |
| LIS                        | 615         | 1.2e-07             |
| ipSAE                      | 130         | 4.9e-07             |
| ipTM_d0                    | 130         | 5.0e-07             |
| reactifpTM                 | 135         | 4.9e-04             |
| reactifpTM, ligand models  | 131         | 8.5e-03             |

The residuals are print precision, not disagreement: `ipsae.py` prints 6
decimals (so 5e-07 is its rounding), reactifpTM rounds its scores to 3
decimals (5e-04), and LIS and pDockQ2 are exact to float32 and float64
rounding respectively.

The last row is the one real difference, and it is deliberate: see below.

## Known differences

**reactifpTM, models with a ligand or an ion.** The original drops ligands,
ions and waters before scoring; af_analysis keeps the token convention it
uses everywhere else, one token per heavy atom, so both d0 (computed from the
number of tokens) and the contact mask differ on those models. The gap stays
under 0.01 and is pinned by
`test_reactifpTM_ligand_difference_stays_small`. Models without a ligand are
compared normally.

**pDockQ2, non-PDB models.** The original parses PDB only, so the mmCIF
datasets are not covered. On the PDB fixture it agrees to 1e-08.

**ipSAE, Boltz.** `ipsae.py` wants a pLDDT file the Boltz fixtures do not
carry, so it cannot score them.

## What this found

Two divergences in af_analysis, both fixed in the same change that added this
directory, and both in `compute_ipSAE_matrix`:

1. **d0 floor.** af_analysis clamped the residue count to 27 before the Yang
   and Skolnick formula, giving a floor of 1.04. The reference implementation
   clamps to 26, for a floor of 1.00; it was changed upstream on 2026-01-03
   with the comment *"now returns 1.00 instead of 1.04 for minimum value"*.
   af_analysis had kept the earlier behaviour. The scalar `calc_d0` used by
   `ipTM_d0` was aligned at the same time: below 27 residues the reference
   returns 1.0 flat rather than evaluating the formula.

2. **PAE cutoff.** af_analysis kept the pairs whose PAE was `<=` the cutoff;
   the reference keeps `<`, so a pair sitting exactly on the cutoff was
   scored by one and not the other.

Together these moved ipSAE by up to 3e-03 on low-confidence pairs, which is
where the d0 floor bites. After the fix ipSAE matches the reference to its
printing precision on every model.
