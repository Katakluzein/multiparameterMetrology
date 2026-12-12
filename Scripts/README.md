# Scripts

Data regeneration and certificate verification. Every path is resolved from the
script location, so the repository can be moved anywhere.

| file | output |
|---|---|
| `run_all_scans.wl` | `Data/generated/scans/<channel>_scan.tsv` - bound values for the four channels |
| `run_bound_gaps.wl` | `Data/generated/bound_gaps.tsv` - `(HN-SLD)/SLD` and `(NH-HN)/HN` |
| `run_strategy_gains.wl` | `Data/generated/strategy_gains.tsv` - `(S_r - S_{r+1})/S_r` |
| `verify_n3_certificates.wl` | `Data/n3/verification_report.json` - the four N=3 certificates |

`lib/LoadFramework.wl` resolves the repository root and loads the package;
`lib/Channels.wl` holds the four channel definitions (Kraus operators, estimated
parameters, fixed design parameters) and `ChannelChoi[ch, x]`.

Run with a Wolfram kernel:

```
wolfram -script Scripts/run_all_scans.wl
wolfram -script Scripts/run_bound_gaps.wl
wolfram -script Scripts/run_strategy_gains.wl
wolfram -script Scripts/verify_n3_certificates.wl
```

Environment variables for short runs: `PM_SCAN_N` (query numbers, e.g. `1`),
`PM_SCAN_LIMIT` (grid points per key), `PM_SCAN_SKIP_TCR=1`, `PM_SCAN_STRATEGY`
(comma-separated), `PM_TEST_LIMIT` (for `Tests/`).

The full grid is expensive: one N=3 NH point takes about one minute, an N=2 TCR
point one to three minutes.
