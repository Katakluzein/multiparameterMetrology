# Module dependencies

## Core framework (`Sources/`, loaded by `multiparameterMetrology.wl`)

| module | role |
|---|---|
| 01 BasicDefinitions | shared helpers, Choi/Kraus conversions |
| 02 ProjectionCharacterizations | strategy cones (Para, FO, Sup, QC-QC, ICO) |
| 03 ChannelDecomposition | channel/W representation |
| 04 DualExtractionV3 | dual variable extraction |
| 05 DirectChoiSDP | direct Choi SDP path |
| 06 SchurWeyl | Schur-Weyl reduction |
| 07 DualSymmetricSDP | `SymmetricMetrologyUnifiedModule` (all bounds, all strategies) |
| 08 PrimalSymmetricSDP | primal counterpart (used for cross-checks) |
| 09/10 AdaptivePolytope{Dual,Primal} | AP machinery behind the TCR search |
| 11 ICOBounds | ICO cone |
| 12 StructuredOptimization | `SMU$*` structured solvers, AP driver |
| 17 APNumeric | numeric AP model |

Removed from the published list: `13_ParityReduction`, `14_ParityAux`,
`15_Conjugation`, `16_GeneralizedSchur`.  Audit result: no module in `01-12,17`
references any symbol they define (`SMUOpt$Parity*`, `SMUOpt$ConjCertificate`,
`SMUOpt$GeneralizedSchur`, ...), so they are dead code for the paper's results.

## Verification chain (`Extensions/`)

| layer | modules | needed for |
|---|---|---|
| `Extensions/Sources` | 19 (Q2*), 24 (Q4*), 25 (Q5* helpers) | fixture, tensor, rational parsing/PSD predicates |
| `Extensions/Helpers` | 37, 38 (Q10*), 39, 40 (Q11*) | block parity predicates, outcome compression utilities |
| `Extensions/Verification` | 41-45 (V12), 46-48 (V13), 50 (V15), 56, 57 (V17) | the four checkers and the fixture definitions |

Audit result: with only `{19, 24, 25}` from the V2-V6 helper layer plus the
modules above, all four certificates verify (checked; see `Documentation/TEST_REPORT.md`).
The other V2-V6 helper modules (`18, 20-23, 26-30`) define search/repair machinery
for witness *generation*, which this repository deliberately does not include.

## Removed material

See `Documentation/CHANGES.md`.
