# Changelog

All notable changes to this project are documented in this file.

## [Unreleased]

### Added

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

### Breaking Changes

- Replaced `pdb_numpy` with `pdb_cpp` as the structure/coordinate dependency.
