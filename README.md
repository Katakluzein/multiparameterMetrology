# multiparameterMetrology

A Wolfram Language toolbox for computing **multi-parameter quantum precision-measurement bounds**, with full support for symmetry reduction via the Schur-Weyl decomposition and several causal-structure relaxations.

> Disclaimer: this README is based on a heavily commented research codebase and the maintainer is a physicist, not a software engineer. The packaging follows the standard Wolfram Language paclet convention but the API surface is the (deliberately minimal) set of functions used in our papers. Function names are kept identical to the original notebook so that existing scripts continue to work.

---

## What this package does

Given a quantum channel `E_x` that depends on a vector of unknown parameters `x = (x_1, ..., x_t)`, multi-parameter quantum metrology asks the question:

> *What is the minimum achievable weighted variance of any unbiased estimator of `x`, given access to `n` uses of the channel and an arbitrary preparation, intermediate-control and measurement strategy?*

The answer depends crucially on what kind of strategy is allowed (parallel, sequential, super-channel, indefinite causal order, ...) and on which information-theoretic bound is being computed (SLD, Holevo, Nagaoka–Hayashi, DPS, ...).

This package provides a single, uniform numerical framework for all of these combinations. The full picture:

| Strategy class           | Causal-structure projector                     |
|--------------------------|-------------------------------------------------|
| **Para** parallel        | `paraQJ[n]`  (one-shot in parallel)             |
| **FO**   first-order     | `QJ[n]`      (sequential, classical control)    |
| **ICO**  indefinite      | `icQ[n]`     (indefinite causal order)          |
| **Sup**  super-channel   | (no projection; permutation-symmetric)          |
| **QCQC** quantum-control | (full quantum control of causal order)          |

| Bound  | Description                                                           |
|--------|-----------------------------------------------------------------------|
| `SLD`     | Symmetric Logarithmic Derivative bound (a.k.a. quantum Fisher).    |
| `Holevo`  | Holevo Cramer-Rao bound (typically the tightest matrix bound).     |
| `NH`      | Nagaoka-Hayashi bound (relaxation of Holevo).                      |
| `DPS1`    | Doherty-Parrilo-Spedalieri level-1 PPT relaxation.                 |
| `PPT`     | Symmetric PPT relaxation (cross-check of DPS1).                    |
| `DPS2`    | Doherty-Parrilo-Spedalieri level-2 PPT relaxation.                 |
| `TCRB`    | Tight Cramer-Rao bound (only via the adaptive-polytope solvers).   |

The combination of any strategy with any bound is supported.

---

## Installation

### Option A: project-local

Copy the entire `multiparameterMetrology/` directory anywhere on disk and load it with

```mathematica
Get["/full/path/to/multiparameterMetrology/multiparameterMetrology.wl"]
```

### Option B: paclet directory

Place the directory inside `FileNameJoin[{$UserBaseDirectory, "Applications"}]`.
After that, you can simply do

```mathematica
Needs["multiparameterMetrology`"]
```

### Dependencies

* **Wolfram Language 13.0** or later (uses `SemidefiniteOptimization` with
  the `MOSEK` method).
* **MOSEK** is recommended but optional. If MOSEK is unavailable, the
  default solver is used as a fallback (slower; some bounds may not converge).
* The optional resource function
  [`MatrixPartialTrace`](https://resources.wolframcloud.com/FunctionRepository/resources/MatrixPartialTrace/)
  is downloaded automatically the first time it is called. A reference
  implementation is also bundled (commented out) in the Sources directory.

---

## Quick start

```mathematica
Get["multiparameterMetrology/multiparameterMetrology.wl"];

(* ---------- 1. Build a parameter-dependent channel as a Choi matrix W
              and its derivatives dW with respect to each parameter. ---- *)

(* Helper: build the Choi matrix `W` and the list `{dW_1, ..., dW_t}`
   from a list of Kraus operators that depend symbolically on
   parameters {p_1, ..., p_t} evaluated at point {p_1 -> p_1^0, ...}. *)
kraustToWdW[Ks_, paramRules_List] := Module[{Wsym, W, dW},
  Wsym = fc[Ks];                                  (* fc = Kraus -> Choi   *)
  W    = Wsym /. paramRules;
  dW   = Table[D[Wsym, paramRules[[k, 1]]] /. paramRules,
                {k, Length[paramRules]}];
  {W // N, dW // N}
];

(* Example: amplitude-damping channel with two parameters omega and gg. *)
{W1, dW1} = kraustToWdW[
  Module[{K0, K1, K2, K3},
    K0 = Cos[Pi/4] {{1, 0}, {0, Sqrt[1 - gg]}}.MatrixExp[-I omg PauliMatrix[3]/2];
    K1 = Cos[Pi/4] {{0, Sqrt[gg]}, {0, 0}}    .MatrixExp[-I omg PauliMatrix[3]/2];
    K2 = Sin[Pi/4] {{Sqrt[1 - gg], 0}, {0, 1}}.MatrixExp[-I omg PauliMatrix[3]/2];
    K3 = Sin[Pi/4] {{0, 0}, {Sqrt[gg], 0}}    .MatrixExp[-I omg PauliMatrix[3]/2];
    {K0, K1, K2, K3}],
  {omg -> 0.5, gg -> 0.314}
];

(* ---------- 2. Pick a weight matrix G0 and a number of probes qn. ----- *)
G0 = IdentityMatrix[2];
qn = 2;

(* ---------- 3. Run the symmetry-reduced dual SDP. -------------------- *)
result = SymmetricMetrologyUnifiedModule[W1, dW1, qn, G0, "ICO", "Holevo"];
```

The above prints a step-by-step log and returns the numerical bound.

---

## Public API

The functions documented below live in the `Global`` context (this is what the original notebook uses; no renames have been performed).

### Channel-data helpers (`Sources/01_*.wl`, `02_*.wl`, `03_*.wl`)

| Function                          | Description |
|-----------------------------------|-------------|
| `PTraceTo[op, d]`                 | Partial trace over the output system. |
| `kr[A, B, ...]`, `aj[M]`           | Aliases: `KroneckerProduct`, `ConjugateTranspose`. |
| `mu[i, j, d]`                     | Sparse matrix unit `\|i><j\|`. |
| `chn[K1, K2, ...][rho]`           | Apply a Kraus channel to a state. |
| `fc[Ks]` / `ks2choi[Ks]`          | Kraus -> Choi conversion. |
| `rd[d, r]`, `rd[d, r, t]`          | Random Choi + random tangent vectors (`t`-parameter version). |
| `C2Choi[C, {dC1, ..., dCt}]`       | Amplitude operators -> Choi matrix and its derivatives. |
| `nchl[fc]`                        | Choi -> amplitude operator. |
| `deC1[C, dChoi]`                  | Solve for `dC` given `C` and `dChoi` via least-squares. |
| `doCmdC0[Ks, qn, paramVal, paramRule]` | Full Choi-derivative pipeline for a single channel. |
| `doCmdC0p[KsList, qn, ...]`        | Same, but for multiple distinct channels per use. |

### Causal-structure projectors (`Sources/02_*.wl`)

| Function     | Description |
|--------------|-------------|
| `p[n]`        | Comb-projector polynomial up to depth `n`. |
| `Dp[...]`     | Symbolic ket monomial (Orderless). |
| `paraQJ[n]`   | Parallel causal projector. |
| `QJ[n]`       | Sequential (FO) causal projector. |
| `icQ[n]`     | Indefinite-causal-order causal projector. |
| `mPj[Q, allsys, d][mat]` | Apply a symbolic projector to a numeric matrix. |

### Schur-Weyl decomposition (`Sources/06_*.wl`)

| Function | Description |
|----------|-------------|
| `SchurTransform[n, d]` | Returns `{U, labels}` block-diagonalizing the swap algebra. |
| `AnalyzeLambdaStructure[labels]` | Returns dimension/multiplicity/indices for each irrep. |
| `ReducedBlock[mat, U, indices, m, dIrrep]` | Project a matrix onto an irrep block and trace out the irrep degeneracy. |
| `VerifyMultiplicityBlockConsistency[n, d]` | Sanity check. |

### Direct (non-reduced) Choi SDP (`Sources/05_*.wl`)

```mathematica
CalculateMetrologyFromChoi[W, dW, qn, G0, strategy, bound]
```
Solves the SDP directly in the full Choi space without symmetry reduction.

### Symmetry-reduced dual SDP (`Sources/07_*.wl`)

```mathematica
SymmetricMetrologyUnifiedModule[W, dW, qn, G0, strategy, bound,
  "Verbose"   -> True | False,
  "ReturnStrategy" -> True | False,
  WorkingPrecision -> MachinePrecision | n
]
```
The flagship dual solver. With `"ReturnStrategy" -> True` it also returns the optimal probe state via dual extraction.

### Symmetry-reduced primal SDP (`Sources/08_*.wl`)

```mathematica
SymmetricMetrologyUnifiedPrimalModule[W, dW, qn, G0, strategy, bound,
  "Verbose" -> True | False,
  WorkingPrecision -> MachinePrecision | n
]
```
The strong-duality-paired primal solver.

### Adaptive-polytope dual (`Sources/09_*.wl`)

```mathematica
SMU$DualAP$UnifiedMain[W, dW, G0, qn, strategy,
  nPoly, nIter, nRestarts, tol,
  "Verbose"   -> True | False,
  "TimeLimit" -> Infinity | seconds]
```
Fast, approximate TCRB *upper* bound via an alternating dual see-saw with adaptive polytope vertices.

### Adaptive-polytope primal (`Sources/10_*.wl`)

```mathematica
FindBestTCRBUnified[WRed, dWRed, WSingle, dWSingleList, G0,
  dDim, qn, dTot, lenS, allsys, lambdaInfos, SchurByLevel, U,
  strategy, nPoly, nIter, nRestarts, tol]
```
Strict TCRB *lower* bound. Use `SMU$SymAP$PrepareData[W, dW, qn, U, lambdaInfos]` to build the `WRed`, `dWRed` association before calling.

---

## Source-tree layout

```
multiparameterMetrology/
├── PacletInfo.wl                 Paclet metadata
├── README.md                     This file
├── LICENSE                       CC BY 4.0
├── DIRECTORY.md                  File-by-file listing
├── MANIFEST.sha256               SHA256 of every file
├── multiparameterMetrology.wl    Top-level loader
├── Sources/
│   ├── 01_BasicDefinitions.wl              Partial trace, random CPTP, aliases
│   ├── 02_ProjectionCharacterizations.wl   Comb projectors, causal classes
│   ├── 03_ChannelDecomposition.wl          Choi <-> amplitude operator
│   ├── 04_DualExtractionV3.wl              Robust dual extractor
│   ├── 05_DirectChoiSDP.wl                 Brute-force SDP (no reduction)
│   ├── 06_SchurWeyl.wl                     SchurTransform, JM elements
│   ├── 07_DualSymmetricSDP.wl              SymmetricMetrologyUnifiedModule
│   ├── 08_PrimalSymmetricSDP.wl            SymmetricMetrologyUnifiedPrimalModule
│   ├── 09_AdaptivePolytopeDual.wl          SMU$DualAP$UnifiedMain
│   ├── 10_AdaptivePolytopePrimal.wl        FindBestTCRBUnified, SymAP, FOStep
│   ├── 11_ICOBounds.wl                     ICO/QC-QC bound helpers
│   ├── 12_StructuredOptimization.wl        Structured SMU$* solvers, AP driver
│   └── 17_APNumeric.wl                     Numeric adaptive-polytope model
├── Extensions/                   Exact certificate checkers (V10-V17 writers)
│   ├── Sources/                  Q2*, Q4*, Q5* helpers
│   ├── Helpers/                  Q10*, Q11* helpers
│   └── Verification/             Q12VerifyUpper, Q13VerifyLower, Q17Verify*
├── Scripts/                      Data regeneration and certificate verification
│   ├── lib/                      Path resolution, channel definitions
│   ├── run_all_scans.wl          Bound data for Figs. 3, 4, 6
│   ├── run_bound_gaps.wl         Bound-gap data for Fig. 5
│   ├── run_strategy_gains.wl     Strategy-gain data for Fig. 7
│   └── verify_n3_certificates.wl Four N=3 certificates
├── Data/
│   ├── scans/                    Archived bound data (four channels)
│   └── n3/                       Operating point, four witnesses, manifest
├── Tests/                        Load, scan-subset and certificate tests
└── Documentation/                Reproducibility, figure-data map, dependencies
```

The order matters: each file may use symbols defined in earlier files, so the loader sources them sequentially.

## Data and figure files

`Data/scans/` holds the archived bound data the figures were drawn from, in the
`.wl` association format used by the scripts. `Data/n3/` holds the working point
of the certified three-query instance and the four exact rational witnesses
used in the strict-hierarchy equation, together with their SHA256 values.

The scripts under `Scripts/` recompute those numbers from the channel
definitions; `Tests/` checks a subset against the archived values. Plotting and
typesetting are not part of this repository.

---

## Reference notation

* `qn` — number of probe uses (`N` in many papers).
* `d`, `dDim` — dimension of one input or output subsystem.
* `dTot = d^2` — dimension of one Choi block (input `\otimes` output).
* `lenS = dTot^qn` — full Choi-space dimension for `qn` uses.
* `t = Length[dWList]` — number of parameters being estimated.
* `lambdaInfos` — Schur irrep table; for each `lam`, `lambdaInfos[lam]["d"]`, `["m"]`, `["Indices"]`.
* `U` — Schur transform unitary returned by `SchurTransform[qn, dTot]`.

---

## A note on naming

Many internal symbols are prefixed with `SMU$`, `SMUP$`, `SMU$AP$`, `SMU$SymAP$`, etc. These are deliberately kept identical to the original research code so that all of our existing analysis scripts continue to work. The suffix tells you the module:

* `SMU$` — Symmetric Metrology Unified (dual SDP).
* `SMUP$` — Symmetric Metrology Unified **P**rimal.
* `SMU$AP$` — **A**daptive **P**olytope helpers (full-Choi).
* `SMU$SymAP$` — Adaptive polytope with Schur reduction.
* `SMU$DualAP$` — Dual-side adaptive polytope.

---

## Citation

If you use this code in academic work, please cite the relevant paper(s) and link back to this repository.

---

## License

Released under the Creative Commons Attribution 4.0 International license
(CC BY 4.0). The full text is in `LICENSE`; the canonical version is at
<https://creativecommons.org/licenses/by/4.0/>.
