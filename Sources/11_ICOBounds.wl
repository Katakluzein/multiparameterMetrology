(* ::Package:: *)

(* ::Title:: *)
(*Operator-Norm-Based QFI Bounds for ICO / CS / AD Strategies*)


(* :Title:        Operator-Norm-Based QFI Bounds for ICO / CS / AD Strategies                                     *)
(* :Context:      multiparameterMetrology`                                                                         *)
(* :File:         11_ICOBounds.wl                                                                                  *)

(* =========================================================================== *)
(*  Operator-Norm-Based QFI Bounds for ICO / CS / AD Strategies

  This file collects the closed/iterative single-channel upper bounds on
  the achievable QFI that follow from properties of a single use of the
  channel only.  Three different bounds are provided:

    * `CSADQFIBound`        - the tighter CS/AD bound (Eq. 11 of
                              Kurdzialek, Gorecki, Albarelli,
                              Demkowicz-Dobrzanski, PRL 131, 090801 (2023)).
    * `ICOHLQFIBound`       - the universal Heisenberg-scaling bound for
                              indefinite causal order strategies
                              (Theorem 1 of Wei, Li, Pang, 2025).
    * `ICOSRQFIBound`       - the structurally refined ICO bound that
                              captures the joint role of parameter
                              encoding and noise (Theorem 2 of Wei, Li,
                              Pang, 2025).

  All three bounds are constructed from the single-channel operator
  algebra and require only a Kraus representation {K_k}, {dK_k} of the
  elementary channel together with the number of probe uses qn and the
  Hilbert-space dimension d.

  Helper routines provided:
    * `CalculateGofB`       - SDP for g(b) = min ||alpha|| s.t. ||beta|| <= b.
    * `CalculateMinBeta`    - SDP for min ||beta|| over all Kraus reps.
    * `CalculateMinAlpha`   - SDP for min ||alpha|| with no beta-constraint.
    * `StructuralBoundInner`- single-b inner SDP used by `ICOSRQFIBound`.

  Conventions
  -----------
  alpha = Sum_k  K_dot_k^dag . K_dot_k
  beta  = Sum_k  K_dot_k^dag . K_k
  Lambda      = 4 Sum_k  |K_dot_k^dag><K_k^dag|        (on Ti (x) To)
  Lambda_para = 4 beta (x) I_out / d
  Lambda_perp = Lambda - Lambda_para

  Each function accepts the single-channel pair {Ks, dKs} of Kraus
  operators (lists of d-by-d matrices) and operates entirely in terms of
  this data; no Schur-Weyl reduction or process matrix is needed.

  Naming / shape:
    * Public bound functions take an *ensemble* `{Ks, dKs}` where
      `Ks` = {K_1,...,K_r} and `dKs` = {dK_1,...,dK_r} are lists of
      Kraus operators and their derivatives.
    * `d` is the dimension of one input/output system (d^2 for the Choi
      block).
    * `qn` is the number of probe uses (called N in the papers).

  All function names match those used in the research notebook
  `ICO\:7b56\:7565\:4e0b\:4e0d\:540cQFI\:754c\:7684\:6bd4\:8f83\:7cbe\:7b80...` so that existing scripts continue to
  work.  In addition shorter friendly aliases (without internal name
  mangling) are exported and documented below.
*)
(* =========================================================================== *)


(* ::Section:: *)
(*Public Usage Messages*)


ClearAll[CSADQFIBound, ICOHLQFIBound, ICOSRQFIBound,
         CalculateGofB, CalculateMinBeta, CalculateMinAlpha,
         StructuralBoundInner];

CalculateGofB::usage =
"CalculateGofB[{Ks, dKs}, d, b] solves the SDP
    g(b) = min_{Kraus reps} ||alpha||   subject to   ||beta|| <= b ,
where alpha = Sum_k dK_k^dag.dK_k, beta = Sum_k dK_k^dag.K_k, the
minimisation runs over all Kraus representations of the same channel.
Returns g(b) as a real number, or +Infinity on solver failure.";

CalculateMinBeta::usage =
"CalculateMinBeta[{Ks, dKs}, d] returns
    l = min_{Kraus reps} ||beta||
solved as an SDP using the standard Schur-complement reformulation.";

CalculateMinAlpha::usage =
"CalculateMinAlpha[{Ks, dKs}, d] returns
    r^2 = min_{Kraus reps} ||alpha||
solved as an SDP (equivalent to CalculateGofB with b -> Infinity).";

CSADQFIBound::usage =
"CSADQFIBound[{Ks, dKs}, d, qn] computes the tighter
Causal-Superposition / Adaptive (CS/AD) QFI upper bound of
Kurdzia\:0142ek-G\:00f3recki-Albarelli-Demkowicz-Dobrza\:0144ski (PRL 131, 090801 (2023),
Eq. 11):
    F_{AD,CS}^{(n)} <= min_{Kraus reps} 4 [ n ||alpha|| + n(n-1) ||beta|| sqrt(||alpha||) ].
A 1-D scan over b = ||beta|| is used.

CSADQFIBound[{Ks, dKs}, d, qn, scanPoints] uses `scanPoints` points
for the scan (default 100).

Options:
  \"Verbose\" -> True|False (default False) prints scan progress.";

ICOHLQFIBound::usage =
"ICOHLQFIBound[{Ks, dKs}, d, qn] computes the universal Heisenberg
bound for indefinite-causal-order strategies (Wei-Li-Pang, Theorem 1):
    F_N^{Gen} <= 4 N^2 min_{Kraus reps} ||alpha||.
This bound is loose for SQL-limited channels but always valid; it
coincides with the optimal parallel bound for unitary channels.";

ICOSRQFIBound::usage =
"ICOSRQFIBound[{Ks, dKs}, d, qn] computes the structurally refined
ICO bound (Wei-Li-Pang, Theorem 2):
    F_N^{Gen} <= min_{Kraus reps}
        [ 4 N ||alpha|| + N(N-1) ( 4 ||beta||^2 + 2 d ||beta|| ||Lambda_perp|| ) ].
The minimisation is implemented by scanning b = ||beta|| over
[l, r] = [min ||beta||, min sqrt(||alpha||)] and, for each b,
solving a joint SDP that minimises a weighted combination of
||alpha|| and ||Lambda_perp||.

ICOSRQFIBound[{Ks, dKs}, d, qn, scanPoints] uses `scanPoints` points
for the scan (default 100).

Options:
  \"Verbose\" -> True|False (default False) prints scan progress.";

StructuralBoundInner::usage =
"StructuralBoundInner[{Ks, dKs}, d, qn, b] solves the inner SDP of
the structurally refined ICO bound for a fixed value of b = ||beta||:
    4 N ||alpha|| + N(N-1) [ 4 b^2 + 2 d b ||Lambda_perp|| ],
minimising over all Kraus representations subject to ||beta|| <= b.
Returns the value of the bound, or +Infinity on solver failure.";


(* ::Section:: *)
(*Backwards-compatible Aliases (used by the research notebook)*)


(*  The original research code in
       `ICO\:7b56\:7565\:4e0b\:4e0d\:540cQFI\:754c\:7684\:6bd4\:8f83\:7cbe\:7b80.nb`
    uses the following lower-camelCase names.  Keep them as aliases so
    that any pre-existing analysis script continues to work unmodified. *)

ClearAll[calculateGofB, csQFIbound, calculateStructuralBoundInner,
         calculateOurBound];


(* ::Section:: *)
(*Internal Helpers*)


(*  All routines use `symmat` (defined in 02_ProjectionCharacterizations.wl)
    to build a Hermitian matrix of optimisation variables, and `aj` for
    ConjugateTranspose (defined in 01_BasicDefinitions.wl). *)


(* ----- Helper: accept both ensemble formats. -----
    The research notebook uses the legacy Choi-column format {C, dC},
    where columns of C and dC are vectorised Kraus operators.  The package
    functions use the explicit Kraus-list format {Ks, dKs}.  This converter
    keeps both conventions consistent and prevents a {C, dC} matrix from
    being misread as a list of Kraus operators.                          *)

SMU$ICO$ToKrausPair[ens_List, d_Integer] := Module[
    {Cmat, dCmat, Ks, dKsList},
    If[Length[ens] =!= 2, Return[$Failed]];
    If[Depth[ens[[1]]] >= 4,
        (* Already {Ks, dKs}. *)
        ens
        ,
        (* Legacy {C, dC}. *)
        Cmat  = ens[[1]];
        dCmat = ens[[2]];
        Ks      = Transpose /@ ((Partition[#, d] & /@ Transpose[Cmat]));
        dKsList = Transpose /@ ((Partition[#, d] & /@ Transpose[dCmat]));
        {Ks, dKsList}
    ]
];


(* ----- Helper: build (Ks, dKs, h, dKtilde) from the ensemble ----- *)
(*
    Given Kraus operators Ks = {K_1,...,K_r} and dKs = {dK_1,...,dK_r},
    build the gauge-deformed derivative
       dKtilde_k = dK_k - i Sum_j h[k,j] K_j ,
    where h is a Hermitian matrix of SDP variables constructed by
    `symmat[h, r]`.  Returns the association
       <| "Ks"->Ks, "dKs"->dKs, "r"->r, "hMat"->hMat,
          "hVars"->hVars, "dKtilde"->dKtilde |>.
*)

SMU$ICO$BuildDeformedKraus[Ks_List, dKs_List] := Module[
    {r, hMat, hVars, dKtilde},
    r = Length[Ks];
    hMat = symmat[h, r];
    hVars = Flatten[Table[
        {h[i, j, "r"], h[i, j, "i"]},
        {i, r}, {j, i, r}]];
    dKtilde = Table[
        dKs[[k]] - I * Sum[hMat[[k, j]] * Ks[[j]], {j, 1, r}],
        {k, 1, r}];
    <|"Ks" -> Ks, "dKs" -> dKs, "r" -> r,
      "hMat" -> hMat, "hVars" -> hVars, "dKtilde" -> dKtilde|>
];


(* ----- Helper: assemble the alpha-SDP "L-stack" and identity. -----
    L  = ArrayFlatten[ Table[ {dKtilde[k]}, {k, 1, r} ] ]   (r*d x d)
    The Schur-complement constraint
        [[ tAlpha I_d ,  L^dag ],
         [ L         , I_{r d} ]] >= 0
    is equivalent to  ||sum_k dKtilde_k^dag.dKtilde_k|| <= tAlpha.    *)

SMU$ICO$MatAlpha[dKtilde_List, d_Integer, tAlpha_] := Module[
    {r = Length[dKtilde], L, bigI},
    L = ArrayFlatten[Table[{dKtilde[[k]]}, {k, 1, r}]];
    bigI = IdentityMatrix[d * r];
    ArrayFlatten[{
        {tAlpha * IdentityMatrix[d], aj[L]},
        {L,                          bigI}
    }]
];


(* ----- Helper: assemble the beta-SDP block. -----
    [[ tBeta I_d , beta^dag ],
     [ beta      , tBeta I_d ]] >= 0
    is equivalent to  ||beta|| <= tBeta.                              *)

SMU$ICO$MatBeta[beta_, d_Integer, tBeta_] := ArrayFlatten[{
    {tBeta * IdentityMatrix[d], aj[beta]},
    {beta,                      tBeta * IdentityMatrix[d]}
}];


(* ----- Helper: assemble a generic Schur-complement bound on
        ||A|| <= tVal for a square (or rectangular) matrix A acting
        between equal-dimensional spaces, here used for the d^2 x d^2
        operator Lambda_perp.                                          *)

SMU$ICO$MatNorm[A_, dim_Integer, tVal_] := ArrayFlatten[{
    {tVal * IdentityMatrix[dim], aj[A]},
    {A,                          tVal * IdentityMatrix[dim]}
}];


(* ::Section:: *)
(*CalculateMinBeta: l = min ||beta||*)


CalculateMinBeta[ens_List, d_Integer] := Module[
    {pair, Ks, dKs, data, r, hVars, dKtilde, beta, matb, sol},
    pair = SMU$ICO$ToKrausPair[ens, d];
    If[pair === $Failed, Return[Infinity]];
    {Ks, dKs} = pair;
    data    = SMU$ICO$BuildDeformedKraus[Ks, dKs];
    r       = data["r"];
    hVars   = data["hVars"];
    dKtilde = data["dKtilde"];
    beta = Sum[aj[dKtilde[[k]]] . Ks[[k]], {k, 1, r}];
    matb = SMU$ICO$MatBeta[beta, d, tb];
    sol = Quiet @ SemidefiniteOptimization[
        tb,
        VectorGreaterEqual[{matb, 0}, {"SemidefiniteCone", 2 d}],
        Join[{tb}, hVars],
        Method -> "MOSEK"
    ];
    If[FailureQ[sol], Infinity, tb /. sol]
];


(* ::Section:: *)
(*CalculateMinAlpha: r^2 = min ||alpha||*)


CalculateMinAlpha[ens_List, d_Integer] :=
    (* Removing the beta-constraint by sending b -> very large.       *)
    CalculateGofB[ens, d, 10.^6];


(* ::Section:: *)
(*CalculateGofB: g(b) = min ||alpha|| s.t. ||beta|| <= b*)


CalculateGofB[ens_List, d_Integer, b_?NumericQ] := Module[
    {pair, Ks, dKs, data, r, hVars, dKtilde, beta, mata, matb, sol},
    pair = SMU$ICO$ToKrausPair[ens, d];
    If[pair === $Failed, Return[Infinity]];
    {Ks, dKs} = pair;
    data    = SMU$ICO$BuildDeformedKraus[Ks, dKs];
    r       = data["r"];
    hVars   = data["hVars"];
    dKtilde = data["dKtilde"];
    beta = Sum[aj[dKtilde[[k]]] . Ks[[k]], {k, 1, r}];
    mata = SMU$ICO$MatAlpha[dKtilde, d, ta];
    matb = ArrayFlatten[{
        {b^2 * IdentityMatrix[d], aj[beta]},
        {beta,                    IdentityMatrix[d]}
    }];
    sol = Quiet @ SemidefiniteOptimization[
        ta,
        VectorGreaterEqual[{mata, 0}, {"SemidefiniteCone", d + d r}] &&
        VectorGreaterEqual[{matb, 0}, {"SemidefiniteCone", 2 d}],
        Join[{ta}, hVars],
        Method -> "MOSEK",
        PerformanceGoal -> "Quality"
    ];
    If[FailureQ[sol], Infinity, ta /. sol]
];

(* Backward-compatible alias used by the legacy notebook code. *)
calculateGofB[ens_List, d_Integer, b_?NumericQ] := Module[
    {Cmat, dCmat, Ks, dKsList},
    (* Accept either {Ks, dKs} or {C, dC}: detect by inspecting depth. *)
    If[Depth[ens[[1]]] >= 4,
        (* It is already {Ks, dKs}. *)
        CalculateGofB[ens, d, b]
        ,
        (* It is {C, dC}: convert to Kraus lists as in the legacy code. *)
        Cmat  = ens[[1]];
        dCmat = ens[[2]];
        Ks      = Transpose /@ ((Partition[#, d] & /@ Transpose[Cmat]));
        dKsList = Transpose /@ ((Partition[#, d] & /@ Transpose[dCmat]));
        CalculateGofB[{Ks, dKsList}, d, b]
    ]
];


(* ::Section:: *)
(*CSADQFIBound : the tighter CS/AD bound (Eq. 11 of Kurdzia\[LSlash]ek et al.)*)


Options[CSADQFIBound] = {"Verbose" -> False};

CSADQFIBound[ens_List, d_Integer, qn_Integer,
             scanPoints_Integer : 100, OptionsPattern[]] := Module[
    {pair, Ks, dKs, verbose, l, r, bValues, gValues, objValues, minBeta, minAlpha,
     gMemo},
    pair = SMU$ICO$ToKrausPair[ens, d];
    If[pair === $Failed, Return[Infinity]];
    {Ks, dKs} = pair;
    verbose = OptionValue["Verbose"];
    (* 1. Determine the scan range [l, r]. *)
    minBeta = CalculateMinBeta[{Ks, dKs}, d];
    l = minBeta;
    minAlpha = CalculateMinAlpha[{Ks, dKs}, d];
    r = Sqrt[minAlpha];
    If[verbose,
        Print["[CSADQFIBound] scan range for b = ||beta|| is [",
              l, ", ", r, "]"]];
    (* 2. Build the scan grid. *)
    If[Chop[l - r] == 0,
        bValues = {l},
        bValues = Range[l, r, (r - l) / (scanPoints - 1)]
    ];
    If[Length[bValues] < 2, bValues = {l, r}];
    (* 3. Compute g(b) on the grid (memoised). *)
    Clear[gMemo];
    gMemo[bx_] := gMemo[bx] = CalculateGofB[{Ks, dKs}, d, bx];
    gValues = gMemo /@ bValues;
    (* 4. Evaluate the closed-form Eq. 11 objective and return the
          minimum. *)
    objValues = 4 (qn * gValues + qn (qn - 1) * bValues * Sqrt[gValues]);
    Min[objValues]
];

(* Backward-compatible alias matching the legacy notebook. *)
csQFIbound[ens_List, d_Integer, qn_Integer, scanPoints_Integer] := Module[
    {Cmat, dCmat, Ks, dKsList},
    If[Depth[ens[[1]]] >= 4,
        CSADQFIBound[ens, d, qn, scanPoints]
        ,
        Cmat  = ens[[1]];
        dCmat = ens[[2]];
        Ks      = Transpose /@ ((Partition[#, d] & /@ Transpose[Cmat]));
        dKsList = Transpose /@ ((Partition[#, d] & /@ Transpose[dCmat]));
        CSADQFIBound[{Ks, dKsList}, d, qn, scanPoints]
    ]
];


(* ::Section:: *)
(*ICOHLQFIBound : the universal Heisenberg ICO bound (Theorem 1)*)


ICOHLQFIBound[ens_List, d_Integer, qn_Integer] := Module[
    {minAlpha},
    minAlpha = CalculateMinAlpha[ens, d];
    4 qn^2 * minAlpha
];


(* ::Section:: *)
(*StructuralBoundInner : inner SDP for the SR-ICO bound at fixed b*)


(*
   Solve, at fixed b,
     min  4 N ||alpha|| + N(N-1) ( 4 b^2 + 2 d b ||Lambda_perp|| )
     s.t. ||beta|| <= b ,
   minimised over the Hermitian gauge h.

   Implementation:
     Variables  : tAlpha = ||alpha||, tLambda = ||Lambda_perp||, h.
     Objective  : w1 tAlpha + w2 tLambda + constTerm,
                  with  w1 = 4 N,  w2 = 2 d N (N-1) b,
                        constTerm = 4 N (N-1) b^2.
     Constraints: Schur-complement PSD blocks for
                    ||alpha||      <= tAlpha,
                    ||beta||       <= b,
                    ||Lambda_perp|| <= tLambda.

   Lambda is built on the (d^2 x d^2) input-output joint space as
       Lambda = 4 Sum_k  vec(dKtilde_k^dag) . (vec(K_k^dag))^conjT,
   where vec converts a matrix into its row-major flattening (i.e.
   reshaping into a column vector by rows).  This matches the
   convention in the original notebook.
*)

vec[m_] := Flatten[m];

StructuralBoundInner[ens_List, d_Integer, qn_Integer,
                     b_?NumericQ] := Module[
    {pair, Ks, dKs, data, r, hVars, dKtilde, beta,
     lambdaTotal, lambdaPara, lambdaPerp,
     w1, w2, constTerm, matAlpha, matBeta, matLambda,
     constraints, sol, ans},
    pair = SMU$ICO$ToKrausPair[ens, d];
    If[pair === $Failed, Return[Infinity]];
    {Ks, dKs} = pair;
    data    = SMU$ICO$BuildDeformedKraus[Ks, dKs];
    r       = data["r"];
    hVars   = data["hVars"];
    dKtilde = data["dKtilde"];
    beta = Sum[aj[dKtilde[[k]]] . Ks[[k]], {k, 1, r}];
    (* Build Lambda on the joint Ti (x) To space (d^2 x d^2). *)
    lambdaTotal = 4 * Sum[
        KroneckerProduct[
            vec[aj[dKtilde[[k]]]],
            aj[vec[aj[Ks[[k]]]]]
        ],
        {k, 1, r}];
    lambdaPara  = 4 * KroneckerProduct[beta, IdentityMatrix[d] / d];
    lambdaPerp  = lambdaTotal - lambdaPara;
    (* Coefficients of the SR-ICO objective. *)
    w1        = 4 qn;
    w2        = 2 d qn (qn - 1) b;
    constTerm = 4 qn (qn - 1) b^2;
    (* Schur-complement PSD constraints. *)
    matBeta   = SMU$ICO$MatBeta[beta, d, b];
    matAlpha  = SMU$ICO$MatAlpha[dKtilde, d, objVarAlpha];
    matLambda = SMU$ICO$MatNorm[lambdaPerp, d^2, objVarLambda];
    constraints = {
        VectorGreaterEqual[{matBeta,   0}, {"SemidefiniteCone", 2 d}],
        VectorGreaterEqual[{matAlpha,  0}, {"SemidefiniteCone", d + d r}],
        VectorGreaterEqual[{matLambda, 0}, {"SemidefiniteCone", 2 d^2}]
    };
    sol = Quiet @ SemidefiniteOptimization[
        w1 * objVarAlpha + w2 * objVarLambda,
        constraints,
        Join[{objVarAlpha, objVarLambda}, hVars],
        Method -> "MOSEK"
    ];
    If[FailureQ[sol],
        Infinity,
        ans = (w1 * objVarAlpha + w2 * objVarLambda) /. sol;
        ans + constTerm
    ]
];

(* Backward-compatible alias used by the legacy notebook. *)
calculateStructuralBoundInner[ens_List, d_Integer, qn_Integer,
                              b_?NumericQ] := Module[
    {pair = SMU$ICO$ToKrausPair[ens, d]},
    StructuralBoundInner[pair, d, qn, b]
];


(* ::Section:: *)
(*ICOSRQFIBound : the structurally refined ICO bound (Theorem 2)*)


Options[ICOSRQFIBound] = {"Verbose" -> False};

ICOSRQFIBound[ens_List, d_Integer, qn_Integer,
              scanPoints_Integer : 100, OptionsPattern[]] := Module[
    {pair, Ks, dKs, verbose, l, r, bValues, objValues, minBeta, minAlpha},
    pair = SMU$ICO$ToKrausPair[ens, d];
    If[pair === $Failed, Return[Infinity]];
    {Ks, dKs} = pair;
    verbose = OptionValue["Verbose"];
    (* 1. Scan range [l, r] for b = ||beta||. *)
    minBeta = CalculateMinBeta[{Ks, dKs}, d];
    l = minBeta;
    minAlpha = CalculateMinAlpha[{Ks, dKs}, d];
    r = Sqrt[minAlpha];
    If[verbose,
        Print["[ICOSRQFIBound] scan range for b = ||beta|| is [",
              l, ", ", r, "],  scanPoints = ", scanPoints]];
    (* 2. Build the scan grid (guard against l == r). *)
    If[Chop[l - r] == 0,
        bValues = {l},
        bValues = Range[l, r, (r - l) / (scanPoints - 1)]
    ];
    If[Length[bValues] < 2, bValues = {l, r}];
    (* 3. For each b solve the inner joint SDP. *)
    objValues = Table[
        If[verbose && (Mod[i, 10] == 0 || i == 1 ||
                       i == Length[bValues]),
            Print["  [ICOSRQFIBound] scanning ", i, "/",
                  Length[bValues], " : b = ",
                  NumberForm[bValues[[i]], {4, 3}]]];
        StructuralBoundInner[{Ks, dKs}, d, qn, bValues[[i]]],
        {i, 1, Length[bValues]}
    ];
    Min[objValues]
];

(* Backward-compatible alias used by the legacy notebook. *)
calculateOurBound[ens_List, d_Integer, qn_Integer,
                  scanPoints_Integer] := Module[
    {pair = SMU$ICO$ToKrausPair[ens, d]},
    ICOSRQFIBound[pair, d, qn, scanPoints, "Verbose" -> True]
];


(* ::Section:: *)
(*End*)


(* End of file 11_ICOBounds.wl. *)
