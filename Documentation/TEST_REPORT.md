# Test report

Environment: Windows 11, Wolfram Language 15.0, Intel Core Ultra 9 275HX, 31.4 GiB RAM.
All runs used a fresh kernel; every path is resolved from `$InputFileName`.

## 1. Framework load (`Tests/test_load.wl`)

```
repo root: "<repo>"
[multiparameterMetrology] Loading 13 source modules ... loaded successfully
core symbols: SymmetricMetrologyUnifiedModule = True
channel adp: W {4,4}  tangents 2
channel zrd: W {4,4}  tangents 2
channel bf : W {4,4}  tangents 2
channel su2: W {4,4}  tangents 3
LOAD TEST OK
```

## 2. Numerical data (`Tests/test_scans.wl`, `PM_TEST_LIMIT=2`)

N=1 NH bound, first two grid points of each channel, compared with `Data/scans`:

| channel | max relative deviation |
|---|---|
| adp | 0 |
| zrd | 0 |
| bf | 1.15e-12 |
| su2 | 0 |

`SCAN TEST OK` (worst 1.15e-12).

Also verified: `run_all_scans.wl` with `PM_SCAN_N=1` reproduces the archived
values bit-for-bit in the written TSV (e.g. DPS2, Holevo, NH columns equal to the
archived number), and `run_bound_gaps.wl` / `run_strategy_gains.wl` produce
114 / 860 derived rows respectively.

## 3. Certificates (`Tests/test_certificates.wl`)

```
[QCQC_upper] Verified  0.61001494225429854367886686431593368451
[Sup_lower]  Verified  0.61204240724084
[Sup_upper]  Verified  0.61351296612972361842294829672945740175
[FO_lower]   Verified  0.672704876192783995278895
ALL FOUR VERIFIED: True
CERTIFICATE TEST OK
```

Exact comparison (rational arithmetic): `U_QCQC < L_Sup` and `U_Sup < L_FO`,
margins 2.0274649865414563e-3 (0.33126 %) and 5.9191910063060377e-2 (8.79909 %).
Runtime: 25 s including module loading.

## 4. Relocation test

The whole repository was copied to `D:\BaiduSyncdisk\_reloc_test\multiparameterMetrology`
and both `Tests/test_load.wl` and `Tests/test_certificates.wl` were re-run there:

```
repo root: "<relocated path>"
LOAD TEST OK
ALL FOUR VERIFIED: True
CERTIFICATE TEST OK
```

No absolute path appears anywhere in the repository (checked by search).

## Known limitations

- The full grid takes hours: N=3 HN is ~53 s per point and N=2 TCR 1-3 min per point;
  `PM_SCAN_N` / `PM_SCAN_LIMIT` / `PM_SCAN_SKIP_TCR` exist for smoke tests.
- `Scripts/run_all_scans.wl` writes TSV only; no figure is produced.
