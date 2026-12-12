# What was kept, what was removed, and why

## Kept

- `Sources/01-12, 17`: the framework actually exercised by the paper's scans
  (`SymmetricMetrologyUnifiedModule`, Schur-Weyl, strategy cones, AP machinery).
- `Extensions/`: the minimal module chain required by the four N=3 checkers
  (`Q12VerifyUpper`, `Q13VerifyLower`, `Q17VerifySupUpper`, `Q17VerifyFO`).
- `Data/scans/`: the archived, machine-readable bound data for the four channels.
- `Data/n3/four_witnesses/`: exactly the four witnesses used by the paper's
  strict-hierarchy equation, byte-identical to the archived proofs.
- `Scripts/`: data regeneration (`run_all_scans`, `run_bound_gaps`,
  `run_strategy_gains`) and certificate verification (`verify_n3_certificates`).
- `Tests/`: load, scan-subset and certificate tests.

## Removed

| item | reason |
|---|---|
| `Sources/13_ParityReduction.wl` | never referenced by any retained module (parity reduction experiment) |
| `Sources/14_ParityAux.wl` | same |
| `Sources/15_Conjugation.wl` | same (certificate search, unused) |
| `Sources/16_GeneralizedSchur.wl` | same (opt-in experiment) |
| `Sources/12_StructuredOptimization.wl.orig` | editor backup of a previous version |
| `scripts/plot/*.wl` (4 files, 224 KB) | plotting code; this repository ships data only |
| `figure_sources/` (TikZ + `veen2_plot.nb`) | figure artwork / notebook |
| `data/AsymLeak_scan_v1_data.wl`, `data/unitary_scan_v5_data.wl` | channels not used by the paper's figures; not referenced by any scan script |
| `Scripts/channel_scans/*.wl` (original scanners) | superseded by `Scripts/run_all_scans.wl` + `Scripts/lib/Channels.wl`, which keep the same channel formulas and grids without the plotting and MaTeX layers |
| V2-V6 helper modules `18, 20-23, 26-30` | witness *search/repair* machinery, not needed to verify the four final certificates |
| `Extensions` search/review runners (v18-v20 `run_*.py`) | point selection and witness generation pipeline |
| seven-point scan witnesses/certificates | explicitly out of scope per the release brief |

## Edits to retained files

- `multiparameterMetrology.wl`: the hard-coded module list no longer mentions the
  four deleted modules.  No other change.
- Nothing else in `Sources/` was edited.
