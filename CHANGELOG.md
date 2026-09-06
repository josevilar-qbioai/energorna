# Changelog

All notable versions of `energorna`. Format based on
[Keep a Changelog](https://keepachangelog.com/); versioning
[SemVer](https://semver.org/).

## [Unreleased]

### Added
- `n_interruption_blocks(seq, unit)`: strong counting baseline (number of contiguous
  interruption blocks). Added after the confound audit: on DM1 (n=7) it ties with
  `periodicity_loss` (r=+0.834 vs +0.839), so it is the baseline any claim must beat.

### Changed
- Package docstring rescoped: the observable is not claimed to predict onset better
  than counting; SCA1 is an informative negative (pathogenic alleles are uninterrupted).

## [0.1.0] — 2026-07-21

### Added
- Self-contained engine `engine.py` (numpy-only): embedded Turner nearest-neighbor
  stacking parameters, `stacking_profile`, `calibrate_lag` (auto-detects the motif
  period: 3 for trinucleotides, 4 for the CCTG tetranucleotide), `periodicity_loss`
  (the observable, `1 - ACF_period(Φ)`), `periodicity_profile` (position-resolved),
  `periodicity_loss_3prime` (3'-weighted), and the `n_interruptions` /
  `fragmentation_index` baselines.
- CLI `energorna score`: input a repeat allele via `--seq`, `--seq-file`, or
  `--repeat`/`--n`; human-readable or `--json` output with the observable and the
  traditional count/fragmentation baselines side by side.
- Ground-truth tests (motif-period calibration; pure vs interrupted loss; Huntington
  LOI < canonical < duplication ordering; CCG > CTC type discrimination).
- Packaging `pyproject.toml` (entry point `energorna`), CI GitHub Actions
  (Python 3.8/3.10/3.12), trusted-publishing workflow.

### Validation (see the manuscript)
- **DM1** (Pešović 2018, n=7): `periodicity_loss` vs onset residual r=+0.81
  (LOO r∈[+0.77,+0.88], bootstrap CI [+0.59,+0.99], permutation p=0.027); beats the
  count baseline (+0.53) and captures interruption type (CCG≫CTC) and position (3').
- **Huntington** (GeM-HD 2019, published directions): LOI < canonical < duplication.
- **SCA1** (Menon 2013 Table S3, n=35): the longest uninterrupted stretch (= periodicity
  axis) predicts onset at R²=0.64 vs R²=0.24 for total size (r=−0.80, p=5×10⁻⁵),
  reproducing the peer-reviewed result.

### Notes
- Research use only. A biologically motivated correlate, not proven causality.
- Method covered by patent P202630522 (OEPM); code under MIT.
