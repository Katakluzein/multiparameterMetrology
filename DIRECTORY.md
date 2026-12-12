# Directory

Generated from the repository tree. `bytes` and `sha256` are in `MANIFEST.sha256`.

```
multiparameterMetrology/
├── README.md                            repository overview and quick start
├── DIRECTORY.md                         this file
├── MANIFEST.sha256                      SHA256 of every file
├── PacletInfo.wl                        paclet metadata
├── multiparameterMetrology.wl           loader for the 13 retained core modules
├── Data/
│   ├── generated/README.md                    output directory for regenerated data (empty in the repository)
│   ├── n3/four_witnesses/FO_NH_lower_witness.json L_FO = 0.672704876192784 (exact rational dual point)
│   ├── n3/four_witnesses/QCQC_upper_witness.json U_QCQC = 0.6100149422542985 (exact rational tester)
│   ├── n3/four_witnesses/Sup_NH_lower_witness.json L_Sup = 0.61204240724084 (exact rational dual point)
│   ├── n3/four_witnesses/Sup_upper_witness.json U_Sup = 0.6135129661297236 (exact rational tester)
│   ├── n3/manifest.json                       role -> file -> SHA256 -> article value for the four witnesses
│   ├── n3/operating_point.json                the certified N=3 working point
│   ├── n3/verification_report.json            output of Scripts/verify_n3_certificates.wl (regenerated on each run)
│   ├── scans/BFSandwich_scan_v1_data.wl       archived bound data, bit-flip sandwich
│   ├── scans/phase_ctrl_ad_p1_scan_v1_data.wl archived bound data, phase-controlled AD (p1 scan)
│   ├── scans/su2ad_scan_v1_data.wl            archived bound data, SU(2) + amplitude damping
│   ├── scans/ZRD_scan_v4_data.wl              archived bound data, Z-rotation + depolarising
├── Documentation/
│   ├── CHANGES.md                             what was kept, what was removed, and why
│   ├── DEPENDENCIES.md                        module dependency audit (what is needed and why)
│   ├── FIGURE_DATA_MAP.md                     figure -> data -> script mapping and derived formulas
│   ├── REPRODUCIBILITY.md                     requirements, how to run, timings, environment notes
│   ├── TEST_REPORT.md                         test log with measured deviations and runtimes
├── Extensions/
│   ├── Helpers/37_V10OutcomeCompression.wl    Q10* helpers: outcome compression and Fisher bookkeeping
│   ├── Helpers/38_V10DPS2Pilot.wl             Q10SignBlocks: sign-block decomposition of a joint matrix
│   ├── Helpers/39_V11CanonicalAffine.wl       Q11ExactEqual/Q11Zero: exact matrix equality predicates
│   ├── Helpers/40_V11SectorDPS2.wl            Q11 sector helpers (DPS2 representation)
│   ├── Sources/19_V2Representation.wl         Q2* helpers: Pauli sign vectors, representations
│   ├── Sources/24_V4CanonicalNH.wl            Q4* helpers: site permutations, orbit/history variables
│   ├── Sources/25_V5ExactCertificate.wl       Q5* helpers: exact fixture, tensor, rational parse, PSD
│   ├── Verification/41_V12Geometry.wl         Schur-sector geometry for the N=3 certificate check
│   ├── Verification/42_V12CompactDPS.wl       compact lower certificate and Q12VerifyUpper
│   ├── Verification/43_V12PhysicalDual.wl     physical dual block assembly
│   ├── Verification/44_V12ProductProtocol.wl  product-protocol upper bound (Q12ProductUpper)
│   ├── Verification/45_V12CompactSolve.wl     compact-representation solver helper
│   ├── Verification/46_V13NHModels.wl         NH models used by the lower-bound checker
│   ├── Verification/47_V13NHProof.wl          Q13VerifyLower: NH dual lower bound
│   ├── Verification/48_V13QCProtocol.wl       Q13VerifyUpper and the QC tester predicates
│   ├── Verification/50_V15Fixtures.wl         Q15Fixture/Q15FullRank: the RationalAD fixture
│   ├── Verification/56_V17FOandSup.wl         Q17VerifyFO and Q17VerifySupUpper
│   ├── Verification/57_V17SupCompact.wl       compact Sup model and dual solve helpers
├── Kernel/
│   ├── init.m                                 
├── Scripts/
│   ├── lib/Channels.wl                        the four channel families (Kraus, fixed parameters, Choi builder)
│   ├── lib/LoadFramework.wl                   portable path resolution + PMLoadCore/PMLoadVerification
│   ├── README.md                              
│   ├── run_all_scans.wl                       recompute the bound data behind Figures 3, 4, 6 (and TCR keys)
│   ├── run_bound_gaps.wl                      Figure 5 data: dHN_SLD and dNH_HN
│   ├── run_strategy_gains.wl                  Figure 7 data: eta_r between adjacent strategy classes
│   ├── verify_n3_certificates.wl              verify the four N=3 certificates and compare endpoints exactly
├── Sources/
│   ├── 01_BasicDefinitions.wl                 shared definitions, Choi/Kraus conversions, small utilities
│   ├── 02_ProjectionCharacterizations.wl      strategy cones: Para, FO, Sup, QC-QC, ICO
│   ├── 03_ChannelDecomposition.wl             channel and W-matrix representation helpers
│   ├── 04_DualExtractionV3.wl                 dual variable extraction from SDP results
│   ├── 05_DirectChoiSDP.wl                    direct Choi-space SDP path (cross-check)
│   ├── 06_SchurWeyl.wl                        Schur-Weyl decomposition of the n-copy operator space
│   ├── 07_DualSymmetricSDP.wl                 SymmetricMetrologyUnifiedModule: all bounds x all strategies
│   ├── 08_PrimalSymmetricSDP.wl               primal counterpart of 07 (used for cross-checks)
│   ├── 09_AdaptivePolytopeDual.wl             adaptive-polytope dual machinery (AP search)
│   ├── 10_AdaptivePolytopePrimal.wl           adaptive-polytope primal machinery (AP search)
│   ├── 11_ICOBounds.wl                        indefinite-causal-order cone and bounds
│   ├── 12_StructuredOptimization.wl           structured SMU$* solvers and the AP driver
│   ├── 17_APNumeric.wl                        numeric adaptive-polytope model used by the TCR search
├── Tests/
│   ├── run_tests.wl                           invoke the three tests in one kernel
│   ├── test_certificates.wl                   test 3: four certificates verified + margins positive
│   ├── test_load.wl                           test 1: clean-kernel load and channel construction
│   ├── test_scans.wl                          test 2: N=1 NH subset vs archived data
```

## Counts

| group | files |
|---|---|
| core framework (`Sources/`) | 13 |
| verification chain (`Extensions/`) | 18 |
| scripts | 7 |
| data | 12 |
| tests | 4 |
| documentation | 5 |
| **total** | **69** |

## Removed relative to the previous code tree

| removed | reason |
|---|---|
| `Sources/13_ParityReduction.wl` | unreferenced experiment (no retained module calls it) |
| `Sources/14_ParityAux.wl` | same |
| `Sources/15_Conjugation.wl` | same |
| `Sources/16_GeneralizedSchur.wl` | same |
| `Sources/12_StructuredOptimization.wl.orig` | editor backup |
| `scripts/plot/*.wl` (4 files) | plotting code - data only in this repository |
| `figure_sources/` (TikZ + `veen2_plot.nb`) | figure artwork and notebook |
| `data/AsymLeak_scan_v1_data.wl`, `data/unitary_scan_v5_data.wl` | channels not used by the paper's figures |
| original `scripts/scan/*.wl` | replaced by `Scripts/run_all_scans.wl` + `Scripts/lib/Channels.wl` |
| V2-V6 helper modules `18, 20-23, 26-30` | witness search/repair machinery, not needed for verification |
| v18-v20 search runners | witness generation pipeline |
| seven-point scan witnesses/certificates | out of scope for this release |
