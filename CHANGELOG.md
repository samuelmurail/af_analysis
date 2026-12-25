# Changelog

All notable changes to this project are documented in this file.

## [Unreleased]

### Added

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

### Changed

- `ipTM_d0`, `ipSAE` and `ipTM_d0_interface` are faster, especially on large
  complexes: the scores are computed on whole arrays instead of one PAE value at
  a time.

### Breaking Changes

- Replaced `pdb_numpy` with `pdb_cpp` as the structure/coordinate dependency.
