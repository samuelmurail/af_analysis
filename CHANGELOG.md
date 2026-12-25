# Changelog

All notable changes to this project are documented in this file.

## [Unreleased]

### Fixed

- `analysis.ipSAE()` disagreed with the
  [reference implementation](https://github.com/DunbrackLab/IPSAE) on two
  points, both now aligned. The d0 of a residue clamped the pair count to 27
  before the Yang and Skolnick formula, for a floor of 1.04, where the
  reference clamps to 26 for a floor of 1.00; upstream made that change on
  2026-01-03 and af_analysis had kept the earlier behaviour. And pairs whose
  PAE was exactly the cutoff were scored, where the reference keeps `<`
  strictly. ipSAE values move by up to 3e-03 on low-confidence pairs, which
  is where the d0 floor bites; confident pairs are unchanged. `ipTM_d0` and
  `ipTM_d0_interface` follow the scalar d0 of the reference as well, which is
  1.0 flat below 27 residues; no test dataset exercised that path, so their
  values are unchanged. `ipSAE2` has its own reference and is untouched.

### Added

- `benchmark/` runs the original implementation of pDockQ2, LIS, ipSAE and
  reactifpTM on every model of `tests/inputs` and compares it with
  af_analysis, which is how the two ipSAE differences above were found. Each
  original is downloaded at a pinned commit, never vendored, and its values
  are committed to `tests/reference_scores.json` so that
  `tests/test_reference_scores.py` runs offline. Agreement is exact to the
  precision each original prints; see `benchmark/README.md`.

- `analysis.reactifpTM()` computes the
  [reactifpTM](https://github.com/hlasimpk/reactifptm) score of every model:
  actifpTM approximated from the point PAE matrix and the contacts of the
  model, so it can be computed on the output of any predictor and not only on
  ColabFold results. Adds the model score `reactifpTM`, the directional
  `reactifpTM_<chain 1>_<chain 2>` score of every ordered pair of chains and
  the chain matrix `reactifpTM_matrix`. Scores were checked against the
  reference implementation on all the test datasets. The score is also
  available from the GUI, with a configurable contact distance, and its
  matrix can be displayed and exported like the other score matrices.

## [0.3.0] - 2026-12-25

### Added

- `analysis.ipSAE2()` computes the [ipSAE2](https://github.com/DunbrackLab/IPSAE2)
  scores of every pair of molecules of a model: proteins, nucleic acids,
  ligands and ions. Scores are directional, `ipSAE2_A_B` being aligned on
  chain A and scoring chain B, and are added with the model score `ipSAE2`
  and the chain matrix `ipSAE2_matrix`. Any part of a model can be scored by
  giving a `pdb_cpp` selection, for instance
  `selections={"CDRs": "chain B and resid 23:35 50:58"}`. Scores were checked
  against the reference implementation (v0.1.13) on all the test datasets.
- `analysis.compute(data, scores)` computes several scores in a single pass
  over the models, reading the PAE matrix and the structure of each model
  once instead of once per score: about 2.7x faster than calling the score
  functions one after the other on AlphaFold3 results. Every score function
  of the package now calls it, so their columns and behaviour are unchanged.
  The GUI uses it too: the Compute dialog sends every checked score in one
  request, instead of one request per score.
- Optional `orjson` dependency (`pip install "af-analysis[speed]"`), used to
  read the PAE json files about twice as fast when it is installed.
- GUI: the Compute dialog runs every score of the `analysis` package, and not
  only `pdockq2`, `LIS`/`LIA` and `ipSAE`: `pdockq`, `mpdockq`, `ipSAE2`,
  `ipTM_d0_interface`, `iplddt`, `chain_plddt` and `PAE_matrix` were added.
  The `ipSAE2` matrix can be displayed in the plot panel and is exported by
  "Generate all graphs", like the other score matrices.
- GUI: select several models in the table (Ctrl/Cmd+click or Shift+click) to
  overlay their structures and pLDDT curves. Structures are superposed on the
  first selected model, using all chains or a chosen one, without having to run
  the clustering first.
- GUI: a "Generate all graphs" button saves the pLDDT, the PAE and the computed
  score matrices of all models as PNG files, in the `af_analysis_plots`
  sub-folder of the results.
- GUI: the clustering dialog shows an error message when an atom selection is
  invalid or does not match any atom, and tooltips explain the selections.
- GUI: the full screen button of Mol* now shows the structure viewer in full
  screen, instead of the whole page.
- GUI: the background of the pLDDT plots shows the AlphaFold confidence
  intervals (< 50, 50-70, 70-90 and > 90).
- Support for [Protenix](https://github.com/bytedance/Protenix) output
  (`format="protenix"`, auto-detected). The directory can be given at any level
  of the Protenix output tree (base, dataset, sample, `seed_*` or `predictions`
  directory). PAE is read from the `token_pair_pae` field of the
  `*_full_data_sample_*.json` files, which Protenix only writes when run with
  `need_atom_confidence=True`.
- Support for [Boltz-2](https://github.com/jwohlwend/boltz) affinity scores:
  the `affinity_<query>.json` files are read and added as the
  `affinity_pred_value`, `affinity_probability_binary` (and their per-model
  variants) columns. `format="boltz2"` and `format="boltz"` are accepted as
  aliases of `format="boltz1"`, which already read the common Boltz layout.

### Fixed

- Docs: every reference of the user guide and of the README now carries the
  article title, journal, volume and year, checked against Crossref. The
  Chai-1 DOI dropped the `v2` version suffix, which is not part of a DOI, the
  ipSAE title is spelled "Rēs ipSAE loquuntur" as published, and the
  references cited twice no longer show Sphinx backlinks `(1,2)`.
- GUI: loading results whose models have no PAE file now shows a warning
  banner under the toolbar, naming what is unavailable (the PAE plot and the
  scores computed from it) and, for Boltz and Chai-1, what the program writes
  when its PAE output is on. A dataset with a PAE for only part of its models
  says how many are missing.
- GUI: computing scores on results without a PAE file, such as Boltz runs
  without `--write_full_pae`, failed with "Computation failed" and added
  nothing. The scores that need the PAE are now left out, with the reason
  why, and the scores read from the structure alone are computed.
  `analysis.compute(..., on_error="skip")` does the same from Python. The
  reason names what the program writes, for the formats where the PAE is
  optional (Boltz, Chai-1).
- A local Chai-1 run that wrote its PAE (`pae.model_idx_<n>.npy` or
  `pae.model_idx_<n>.rank_<r>.npy`) is now read: only the web server layout
  (`pae.rank_<n>.npy`) was picked up, so the PAE scores were unavailable on
  local runs.
- `mpdockq()` now scores every interface of the complex, as
  [mpDockQ](https://doi.org/10.1038/s41467-022-33729-4) is defined. It used
  the pDockQ score of a single interface (the smallest chain against all the
  others merged together) with the mpDockQ sigmoid, which ignored the other
  interfaces and counted the contacts of the remaining one only once, so
  multimers were systematically under-scored. The contacts are now summed
  over every ordered pair of protein chains and the interface pLDDT is
  averaged per chain, as in the reference implementation; the result matches
  it exactly. Nucleic acids are no longer counted as interfaces, so a model
  without any protein-protein interface gets `NaN` instead of a score, and a
  dimer, for which mpDockQ was not fitted, logs a warning.

### Changed

- The `analysis` module is now a package, one module per score:
  `analysis.selection`, `analysis.pae`, `analysis.dockq` (pDockQ, mpDockQ,
  pDockQ2 and DockQ), `analysis.lis`, `analysis.iptm`,
  `analysis.iptm_interface`, `analysis.ipsae2`, `analysis.plddt`,
  `analysis.ftdmp` and `analysis.utils`. Every function keeps its place in
  the `analysis` namespace, so `analysis.pdockq2(data)` and
  `from af_analysis.analysis import get_pae` are unchanged.
- `ipTM_d0`, `ipSAE` and `ipTM_d0_interface` are faster, especially on large
  complexes: the scores are computed on whole arrays instead of one PAE value at
  a time.

### Breaking Changes

- Clustering uses `pdb_cpp` instead of `MDAnalysis`, which is no longer a
  dependency. Distances and clusters are unchanged, but:
  - atom selections use the `pdb_cpp` syntax, e.g. `backbone and chain A`.
    `chainID` and `segid` are still accepted as synonyms of `chain`; other
    MDAnalysis keywords such as `resnum`, `byres` or `all` are not supported.
  - `hierarchical(return_universe=True)`, `compute_distance_matrix()` and
    `read_numerous_pdb()` return a multi-model `pdb_cpp.Coor` instead of a
    `Universe`, and `read_numerous_pdb()` has no `batch_size` argument.
  - invalid or empty selections raise `clustering.SelectionError`, a
    `ValueError`, instead of `MDAnalysis.SelectionError`.
- Replaced `pdb_numpy` with `pdb_cpp` as the structure/coordinate dependency.
