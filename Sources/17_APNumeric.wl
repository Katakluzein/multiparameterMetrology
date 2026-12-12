(* ::Package:: *)

(* ===========================================================================
   17_APNumeric.wl  (R60)
   ConeBuilder, numeric route for the AP A-step, with realification of complex
   blocks and support for the strategy "extra" matrices (ctx["Extra"]).

   A-step block of vertex k and block lambda:

       F(k,lambda) = (cost_k + b.c_k) w_lambda + a_k base_lambda
                     + Sum_{i,j} h_ij c_k[i] dw_lambda_j

   base_lambda is affine and every variable coefficient is a NUMERIC scalar times
   a fixed numeric matrix, so the blocks can be assembled numerically.  Complex
   blocks are realified as F ~ [[Re F, -Im F], [Im F, Re F]] and the complex dual
   is recovered with SMUOpt$RealAdjoint.

   Additive and opt-in: the shipped SMUOpt$APModel / SMUOpt$SolveAPModel are
   untouched.
   =========================================================================== *)

ClearAll[SMUOpt$APNumericBlock, SMUOpt$APBaseDecomposition, SMUOpt$APModelNumeric,
  SMUOpt$APStationarityNumeric, SMUOpt$SolveAPModelNumeric];

(* Exact Re[Tr[base . beta]] without ComplexExpand: decompose base affinely in
   the variables (numeric coefficient arrays) and contract with the NUMERIC beta.
   Re[Sum_pq base[p,q] beta[q,p]] = Sum_pq Re[base[p,q]] beta[q,p] because beta is
   real, so the coefficient of variable v is Re[vec(C_v) . vec(beta^T)]. *)
ClearAll[SMUOpt$RealBaseTrace];
SMUOpt$RealBaseTrace[base_, beta_, vars_List] := Module[
  {flat, d2, ca, C0, Cm, nv = Length[vars], w, out},
  flat = Flatten[Normal[base]]; d2 = Length[flat];
  ca = CoefficientArrays[flat, vars];
  If[!ListQ[ca] || !MemberQ[{1, 2}, Length[ca]], Return[$Failed]];
  C0 = If[Length[ca] === 2, Normal[ca[[1]]], ConstantArray[0., d2]];
  Cm = If[Length[ca] === 2, N[Normal[ca[[2]]]], ConstantArray[0., {d2, nv}]];
  w = Flatten[Normal[Transpose[beta]]];
  out = Re[Total[C0 w]];
  Do[out += Re[Total[Cm[[All, v]] w]] vars[[v]], {v, nv}];
  out];

(* Numeric form of one symbolic affine block, realified when necessary. *)
SMUOpt$APNumericBlock[mat_, vars_List] := Module[
  {flat, d2, dd, nv = Length[vars], ca, C0, Cm, isCx, mRe, mIm},
  flat = Flatten[Normal[mat]]; d2 = Length[flat]; dd = Sqrt[d2];
  If[!NumericQ[dd], Return[$Failed]];
  ca = CoefficientArrays[flat, vars];
  If[!ListQ[ca] || !MemberQ[{1, 2}, Length[ca]], Return[$Failed]];
  C0 = If[Length[ca] === 2, Normal[ca[[1]]], ConstantArray[0., d2]];
  Cm = If[Length[ca] === 2, N[Normal[ca[[2]]]], ConstantArray[0., {d2, nv}]];
  isCx = Max[Abs[Im[C0]]] > 10^-12 || Max[Abs[Im[Cm]]] > 10^-12;
  mRe = SparseArray[Partition[Re[C0], dd]] +
    Total[Table[SparseArray[Partition[Re[Cm[[All, v]]], dd]] vars[[v]], {v, nv}]];
  If[isCx,
    mIm = SparseArray[Partition[Im[C0], dd]] +
      Total[Table[SparseArray[Partition[Im[Cm[[All, v]]], dd]] vars[[v]], {v, nv}]];
    {SparseArray[ArrayFlatten[{{mRe, -mIm}, {mIm, mRe}}]],
     <|"Dim" -> dd, "Const" -> C0, "Coeffs" -> Cm, "Realified" -> True|>},
    {mRe, <|"Dim" -> dd, "Const" -> C0, "Coeffs" -> Cm, "Realified" -> False|>}]];

(* Cache the affine decomposition of base_lambda once per working point. *)
SMUOpt$APBaseDecomposition[ctx_Association] := Module[
  {vars = ctx["Vars"], keys = ctx["Keys"], base = ctx["Base"], nv, out = <||>, ca,
   d2, flat, B0, C},
  nv = Length[vars];
  Do[
    flat = Flatten[Normal[base[lam]]];
    d2 = Length[flat];
    ca = CoefficientArrays[flat, vars];
    If[!ListQ[ca] || !MemberQ[{1, 2}, Length[ca]],
      Return[SMUOpt$Fail["base is not affine in the variables"]]];
    B0 = If[Length[ca] === 2, Normal[ca[[1]]], ConstantArray[0., d2]];
    C = If[Length[ca] === 2, N[Normal[ca[[2]]]], ConstantArray[0., {d2, nv}]];
    out[lam] = <|"Dim" -> Sqrt[d2], "Const" -> B0, "Coeffs" -> C|>,
    {lam, keys}];
  out];

(* Numeric A-step model: per-vertex blocks plus the strategy extra matrices. *)
SMUOpt$APModelNumeric[ctx_Association, side_String, vertices_List] := Module[
  {t = ctx["T"], keys = ctx["Keys"], g = ctx["G"], h = ctx["h"], b = ctx["b"],
   w = ctx["W"], dw = ctx["dW"], vars = ctx["Vars"], nv, pos, m, dec,
   mats = {}, coeffs = {}, kk, li, lam, vk, au, cu, co, d, A0, Av, matRe, matIm,
   isCx, blk},
  If[side =!= "A", Return[SMUOpt$Fail["APModelNumeric supports side A only"]]];
  nv = Length[vars]; pos = PositionIndex[vars]; m = Length[vertices];
  dec = SMUOpt$APBaseDecomposition[ctx];
  If[!AssociationQ[dec], Return[dec]];
  Do[
    vk = vertices[[kk]]; au = vk[[1, 1]]; cu = vk[[1, 2;;]];
    co = Tr[g . vk[[2;;, 2;;]]];
    Do[
      lam = keys[[li]];
      d = dec[lam]["Dim"];
      A0 = co Flatten[Normal[w[lam]]] + au dec[lam]["Const"];
      Av = au dec[lam]["Coeffs"];
      Do[Av[[All, pos[b[[j]]][[1]]]] += cu[[j]] Flatten[Normal[w[lam]]], {j, t}];
      Do[Av[[All, pos[h[[i, j]]][[1]]]] += cu[[i]] Flatten[Normal[dw[lam][[j]]]],
        {i, t}, {j, t}];
      isCx = Max[Abs[Im[A0]]] > 10^-12 || Max[Abs[Im[Av]]] > 10^-12;
      matRe = SparseArray[Partition[Re[A0], d]] +
        Total[Table[SparseArray[Partition[Re[Av[[All, vv]]], d]] vars[[vv]], {vv, nv}]];
      If[isCx,
        matIm = SparseArray[Partition[Im[A0], d]] +
          Total[Table[SparseArray[Partition[Im[Av[[All, vv]]], d]] vars[[vv]], {vv, nv}]];
        AppendTo[mats, SparseArray[ArrayFlatten[{{matRe, -matIm}, {matIm, matRe}}]]],
        AppendTo[mats, matRe]];
      AppendTo[coeffs, <|"Dim" -> d, "Const" -> A0, "Coeffs" -> Av, "Realified" -> isCx|>],
      {li, Length[keys]}],
    {kk, m}];
  (* strategy extra matrices: the recursive Super-channel comb LMIs and friends *)
  Do[
    blk = SMUOpt$APNumericBlock[ctx["Extra"][[ei]], vars];
    If[!ListQ[blk], Return[SMUOpt$Fail["extra block is not affine"]]];
    AppendTo[mats, blk[[1]]];
    AppendTo[coeffs, blk[[2]]],
    {ei, Length[ctx["Extra"]]}];
  <|"Matrices" -> mats, "Coeffs" -> coeffs, "Vars" -> vars,
    "Objective" -> ctx["Objective"], "Side" -> "A",
    "MeasurementCount" -> Length[mats] - Length[ctx["Extra"]], "VertexCount" -> m,
    "Keys" -> keys, "T" -> t|>];

(* Stationarity and primal value from the numeric coefficient data. *)
SMUOpt$APStationarityNumeric[model_Association, dualBlocks_List, objData_] := Module[
  {coeffs = model["Coeffs"], vars = model["Vars"], nv, const = 0., cv, worst = 0.},
  nv = Length[vars];
  cv = ConstantArray[0., nv];
  Do[
    Module[{c = coeffs[[bi]], Yb = dualBlocks[[bi]], d},
      d = c["Dim"];
      Yb = Normal[Yb];
      If[Dimensions[Yb] =!= {d, d}, Return[SMUOpt$Fail["dual block dimension mismatch"]]];
      const += Re[Total[c["Const"] Flatten[Transpose[Yb]]]];
      Do[cv[[vv]] += Re[Total[c["Coeffs"][[All, vv]] Flatten[Transpose[Yb]]]], {vv, nv}]],
    {bi, Length[coeffs]}];
  worst = Max[Abs[cv - objData["Coeffs"]]];
  <|"Value" -> const - objData["Const"], "MaxCoefficient" -> worst|>];

Options[SMUOpt$SolveAPModelNumeric] = {"Method" -> "MOSEK", "Tolerance" -> 10^-6,
  "ReturnPrimal" -> True, "Diagnostics" -> False};
SMUOpt$SolveAPModelNumeric[model_Association, OptionsPattern[]] := Module[
  {cons, vars = model["Vars"], obj = model["Objective"], raw, value, rules, dual,
   dualC, objCA, objData, st, t0 = AbsoluteTime[]},
  cons = Map[SMUOpt$PSD, model["Matrices"]];
  objCA = Quiet[Check[CoefficientArrays[{obj}, vars], $Failed]];
  If[!ListQ[objCA] || Length[objCA] > 2, Return[SMUOpt$Fail["objective is not affine"]]];
  objData = <|"Const" -> If[Length[objCA] === 2, Normal[objCA[[1]]][[1]], 0.],
    "Coeffs" -> If[Length[objCA] === 2, Normal[objCA[[2]]][[1]],
      ConstantArray[0., Length[vars]]]|>;
  raw = Quiet[Check[SemidefiniteOptimization[obj, cons, vars,
      {"PrimalMinimumValue", "PrimalMinimizerRules", "DualMaximizer"},
      Method -> OptionValue["Method"], PerformanceGoal -> "Quality"], $Failed]];
  If[!ListQ[raw] || Length[raw] =!= 3, Return[SMUOpt$Fail["numeric AP solve failed"]]];
  rules = raw[[2]]; value = N[obj /. rules];
  dual = SMUOpt$DualBlocks[raw[[3]], model["Matrices"]];
  If[dual === $Failed, Return[SMUOpt$Fail["numeric AP dual extraction failed"]]];
  dualC = MapThread[
    If[TrueQ[#2["Realified"]], SMUOpt$RealAdjoint[Re[Normal[#1]], #2["Dim"]], #1] &,
    {dual, model["Coeffs"]}];
  (* the downstream B-step expects Hermitian blocks (the symbolic path gets them
     already symmetrised from its extraction); make that explicit here. *)
  dualC = Map[SMUOpt$HermPart, dualC];
  st = SMUOpt$APStationarityNumeric[model, dualC, objData];
  <|"CandidateUpper" -> -value, "Status" -> "NumericAP",
    "Multipliers" -> dualC,
    "StationarityResidual" -> If[AssociationQ[st] && NumericQ[st["MaxCoefficient"]],
       st["MaxCoefficient"], Missing[]],
    "DualValue" -> If[AssociationQ[st] && NumericQ[st["Value"]], st["Value"], Missing[]],
    "SolveSeconds" -> AbsoluteTime[] - t0,
    "ObjectiveResidual" -> If[AssociationQ[st] && NumericQ[st["Value"]],
       Abs[st["Value"] - value], Missing[]]|>];

(* ---------------------------------------------------------------------------
   Pruned solve with a rigorous gate (R82).

   Deleting the block whose dual multiplier is zero leaves the optimum unchanged,
   but a pruned model can only *lower* the minimum.  The gate is exact and cheap:
   solve the subset, then evaluate the PRUNED blocks at the reduced optimum.  If
   they are all PSD there, the reduced optimum is feasible for the full model,
   so full_opt <= reduced_opt; and since the full model has more constraints,
   full_opt >= reduced_opt.  Hence equality -- no approximation involved.
   --------------------------------------------------------------------------- *)
ClearAll[SMUOpt$SolveAPModelPruned];
Options[SMUOpt$SolveAPModelPruned] = {"Method" -> "MOSEK", "Tolerance" -> 10^-6};
SMUOpt$SolveAPModelPruned[model_Association, mask_List, OptionsPattern[]] := Module[
  {mats = model["Matrices"], coeffs = model["Coeffs"], vars = model["Vars"],
   obj = model["Objective"], consSub, raw, value, rules, x, pruned, bad, dual,
   dualFull, objCA, objData, tol = OptionValue["Tolerance"], t0 = AbsoluteTime[]},
  If[!VectorQ[mask, IntegerQ] || mask === {} || Max[mask] > Length[mats],
    Return[SMUOpt$Fail["invalid block mask"]]];
  objCA = Quiet[Check[CoefficientArrays[{obj}, vars], $Failed]];
  If[!ListQ[objCA] || Length[objCA] > 2, Return[SMUOpt$Fail["objective is not affine"]]];
  objData = <|"Const" -> If[Length[objCA] === 2, Normal[objCA[[1]]][[1]], 0.],
    "Coeffs" -> If[Length[objCA] === 2, Normal[objCA[[2]]][[1]],
      ConstantArray[0., Length[vars]]]|>;
  consSub = Map[SMUOpt$PSD, mats[[mask]]];
  raw = Quiet[Check[SemidefiniteOptimization[obj, consSub, vars,
      {"PrimalMinimumValue", "PrimalMinimizerRules", "DualMaximizer"},
      Method -> OptionValue["Method"], PerformanceGoal -> "Quality"], $Failed]];
  If[!ListQ[raw] || Length[raw] =!= 3, Return[SMUOpt$Fail["pruned solve failed"]]];
  rules = raw[[2]]; value = N[obj /. rules]; x = vars /. rules;
  pruned = Complement[Range[Length[mats]], mask];
  bad = Select[pruned, Function[b,
     Module[{c = coeffs[[b]], M},
       M = Partition[c["Const"] + c["Coeffs"] . x, c["Dim"]];
       TrueQ[SMUOpt$MinEig[M] < -10^-8]]]];
  If[bad =!= {},
    Return[<|"CustomerUpper" -> Missing[], "CandidateUpper" -> Missing[],
      "Status" -> "PrunedInfeasible", "BadBlocks" -> bad,
      "Seconds" -> AbsoluteTime[] - t0|>]];
  dual = SMUOpt$DualBlocks[raw[[3]], mats[[mask]]];
  If[dual === $Failed, Return[SMUOpt$Fail["pruned dual extraction failed"]]];
  dualFull = Table[ConstantArray[0., {coeffs[[b]]["Dim"], coeffs[[b]]["Dim"]}],
    {b, Length[mats]}];
  Do[dualFull[[mask[[i]]]] = dual[[i]], {i, Length[mask]}];
  <|"CandidateUpper" -> -value, "Status" -> "Pruned",
    "Multipliers" -> dualFull, "PrunedBlocks" -> pruned,
    "MaxPrunedMinEig" -> If[pruned === {}, 0.,
      Max[Table[Module[{c = coeffs[[b]]},
         SMUOpt$MinEig[Partition[c["Const"] + c["Coeffs"] . x, c["Dim"]]]], {b, pruned}]]],
    "Seconds" -> AbsoluteTime[] - t0|>];
(* Keep-mask from the previous step's multipliers: the blocks whose multiplier is
   negligible may be pruned (the pruned solve then proves or refutes it). *)
ClearAll[SMUOpt$APActiveBlocks];
SMUOpt$APActiveBlocks[mults_List, tol_] := Module[{norms, mx},
  norms = Map[If[MatrixQ[#, NumberQ], Norm[N[#], "Frobenius"], 0.] &, mults];
  mx = Max[Prepend[norms, 0.]];
  If[mx == 0., Return[Range[Length[mults]]]];
  Select[Range[Length[mults]], norms[[#]] > tol mx &]];
(* ---------------------------------------------------------------------------
   Legacy-faithful B-step model (port of Sources/09 StepB onto the AP context).

   The AP B-model in Sources/12 kept only the per-vertex PSD blocks, dropping
   h = hPlus - hMinus (elementwise >= 0), the norm constraint, omega >= 0,
   mu >= 0 and the network constraints.  Without them Tr[h] is unbounded below
   and MOSEK returns an unevaluated result.  This builds the complete model.

   mat_k = G*trW_k + trS_k*e11
           + 0.5*Sum_ij (hP-hM)_ij * trdW_kj * (e_{1,i+1}+e_{i+1,1})
           + Sum_{kk<l} i*trZ_k(kl) * (e_{l+1,kk+1}-e_{kk+1,l+1}),   mat_k >= 0
   --------------------------------------------------------------------------- *)
ClearAll[SMUOpt$APModelBLegacy];
Options[SMUOpt$APModelBLegacy] = {"Eta" -> 10000., "Eps" -> 1.};
SMUOpt$APModelBLegacy[ctx_Association, vertices_List, OptionsPattern[]] := Module[
  {keys, infos, W, dW, base, G, t, mu, eta, eps, dR, normC, vars,
   hP, hM, hPV, hMV, om, zvars, Z, mats, cons, obj, nk, k, lam, mat, trW, trS,
   trdW, trZ, bV, i, j, kk, ll, mk, m},
  keys = ctx["Keys"]; infos = ctx["Infos"]; W = ctx["W"]; dW = ctx["dW"];
  base = ctx["Base"]; G = ctx["G"]; t = ctx["T"]; mu = ctx["mu"];
  eta = OptionValue["Eta"]; eps = OptionValue["Eps"]; dR = t + 1;
  normC = Quiet[Check[Coefficient[ctx["Objective"], mu], 1.]];
  If[!NumericQ[normC], normC = 1.];
  (* hPlus / hMinus: symmetric t x t real variable matrices *)
  hP = Table[If[i <= j, Unique["apBP$"], 0], {i, t}, {j, t}];
  hP = MapThread[If[#1 === 0, #2, #1] &, {hP, Transpose[hP]}, 2];
  hM = Table[If[i <= j, Unique["apBM$"], 0], {i, t}, {j, t}];
  hM = MapThread[If[#1 === 0, #2, #1] &, {hM, Transpose[hM]}, 2];
  hPV = Union[Variables[Flatten[hP]]]; hMV = Union[Variables[Flatten[hM]]];
  om = Unique["apOm$"];
  (* Z variables: one Hermitian block per (kk<l, lam) *)
  zvars = {}; Z = <||>;
  Do[Do[Module[{d = infos[lam]["m"], zz, s},
      (* Hermitian by construction, with plain real symbols only *)
      zz = ConstantArray[0, {d, d}];
      Do[zz[[a, a]] = Unique["apZd$"], {a, d}];
      Do[s = Unique["apZr$"]; zz[[a, b]] = s + I Unique["apZi$"];
         zz[[b, a]] = Conjugate[zz[[a, b]]], {a, d}, {b, a + 1, d}];
      Z[{kk, ll, lam}] = zz;
      zvars = Join[zvars, Select[Union[Variables[Flatten[zz]]], MatchQ[#, _Symbol] &]]],
     {lam, keys}], {kk, 0, t - 1}, {ll, kk + 1, t}];
  vars = DeleteDuplicates[Select[Join[ctx["Vars"], hPV, hMV, zvars, {om}], MatchQ[#, _Symbol] &]];
  (* the per-vertex blocks *)
  mats = Table[
    bV = vertices[[k]]; mat = ConstantArray[0, {dR, dR}];
    Do[
      trW = SMUOpt$RealBaseTrace[W[lam], bV[lam], ctx["Vars"]];
      trS = SMUOpt$RealBaseTrace[base[lam], bV[lam], ctx["Vars"]];
      mat[[2 ;; dR, 2 ;; dR]] += trW*G;
      mat[[1, 1]] += trS;
      Do[trdW = SMUOpt$RealBaseTrace[dW[lam][[j]], bV[lam], ctx["Vars"]];
         mat[[1, i + 1]] += 0.5*(hP[[i, j]] - hM[[i, j]])*trdW;
         mat[[i + 1, 1]] += 0.5*(hP[[i, j]] - hM[[i, j]])*trdW,
        {i, t}, {j, t}];
      Do[trZ = SMUOpt$RealBaseTrace[Z[{kk, ll, lam}], bV[lam], ctx["Vars"]];
         mat[[kk + 1, ll + 1]] += -I*trZ; mat[[ll + 1, kk + 1]] += I*trZ,
        {kk, 0, t - 1}, {ll, kk + 1, t}],
      {lam, keys}];
    SparseArray[Chop[Normal[SMUOpt$HermPart[mat]], 10.^-14]],
    {k, Length[vertices]}];
  cons = Flatten[{Map[SMUOpt$PSD, mats],
     Map[SMUOpt$PSD[base[#]] &, keys],
     {eta + om - Total[Flatten[hP + hM]] >= 0, om >= 0, mu >= 0},
     Thread[Flatten[hP] >= 0], Thread[Flatten[hM] >= 0]}];
  obj = Total[Diagonal[hP]] - Total[Diagonal[hM]] + normC mu + om eps;
  <|"Matrices" -> mats, "Constraints" -> cons, "Objective" -> obj, "Vars" -> vars,
    "Side" -> "B", "MeasurementCount" -> Length[mats], "VertexCount" -> Length[vertices],
    "ExtraConstraints" -> Length[cons] - Length[mats]|>];