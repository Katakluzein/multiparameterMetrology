# Reproducibility

## Requirements

- Wolfram Language / Mathematica 14 or later (tested with 15.0 on Windows 11).
- MOSEK is used through `SemidefiniteOptimization`; the package calls it via
  `Method -> "MOSEK"` where available and falls back to the default solver.

## Loading

```wl
Get["<repo>/multiparameterMetrology.wl"]        (* core framework, Sources/*.wl *)
Get["<repo>/Scripts/lib/LoadFramework.wl"];     (* portable helpers *)
PMLoadCore[];                                   (* same as the Get above *)
PMLoadVerification[];                           (* N=3 verifier chain *)
```

Every path in `Scripts/` and `Tests/` is derived from `$InputFileName`; there are
no absolute paths in the repository, so it can be moved or cloned anywhere.

## Regenerating the figure data

```bash
wolfram -script Scripts/run_all_scans.wl        # Figs 3, 4, 6 (+ TCR keys for Fig 9)
wolfram -script Scripts/run_bound_gaps.wl       # Fig 5
wolfram -script Scripts/run_strategy_gains.wl   # Fig 7
wolfram -script Scripts/verify_n3_certificates.wl
```

`PM_SCAN_LIMIT=3` restricts every key to its first three grid points (smoke test);
`PM_SCAN_SKIP_TCR=1` skips the AP search, which dominates the runtime.

Indicative single-point timings on the reference machine (Intel Ultra 9 275HX):

| quantity | cost |
|---|---|
| channel build | 0.003 s |
| N=1 bound (SLD/HN/NH) | 0.03-0.06 s |
| N=2 bound | 0.5 s |
| N=3 HN bound | ~53 s |
| N=2 TCR (AP, 5 restarts) | 1-3 min |

## Certificates

`Scripts/verify_n3_certificates.wl` re-runs the original checkers on the four
witnesses and writes `Data/n3/verification_report.json`.  Nothing is repaired and
no witness is regenerated.
