# Change Log

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](http://keepachangelog.com/)
and this project adheres to [Semantic Versioning](http://semver.org/).

## [Unreleased]

### Changed

- Improved error messages and documentation for `read_sdf` required parameters
- `read_sdf` is no longer case sensitive for the 'Mol' type, e.g.:
    `SELECT * FROM read_sdf('test/sql/sdf_scanner/test_sdf.sdf', COLUMNS={mol: 'mol'});`
    Previously, only 'Mol' would work correctly and 'mol' would return null.
    Now the field type for the molecule column is case insensitive.
- Update to duckdb v1.5.6

## [0.4.1] - 2026-12-25

### Fixed

- Fixed an issue where `read_sdf` would abort in the middle of a scan if a record contained
  an invalid molecule

## [0.4.0] - 2026-08-22

### Changed

 - `duckdb_rdkit` now statically links RDKit, so no separate RDKit install is needed
 - `duckdb_rdkit` is now available as a duckdb community extension
 - Bump to duckdb v1.5.5

### Added

- `mol_to_rdkit_mol` to convert the duckdb_rdkit molecule into a format compatible
  with RDKit
- @polo9719 added: new descriptors hba, hbd & num_rotatable_bonds

## [0.3.0] - 2025-01-24

### Added

- `read_sdf` to query sdf files using sql and duckdb
- sdf replacement scan to automatically detect `.sdf` and execute sql against it

## [0.2.0] - 2024-10-14

### Added

- `mol_qed` to calculate the quantitative estimate of drug-likeness (QED)

### Changed

- `mol_from_smiles` returns null if molecule cannot be made from SMILES
- Casting varchar to mol returns null if molecule cannot be made from SMILES

## [0.1.0] - 2024-08-29

### Added

- Functions to convert between SMILES and Mol objects
  - `mol_from_smiles`
  - `mol_to_smiles`
- Comparison functions
  - `is_exact_match`
  - `is_substruct`
