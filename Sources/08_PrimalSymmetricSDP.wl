(* ::Package:: *)

(* ::Title:: *)
(*Primal SDP with Schur-Weyl Reduction*)


(* :Title:        Primal SDP with Schur-Weyl Reduction                                                       *)
(* :Context:      multiparameterMetrology`                                       *)
(* :File:         08_PrimalSymmetricSDP.wl                                                     *)

(* =========================================================================== *)
(*  Primal SDP with Schur-Weyl Reduction
  The strong-duality-paired primal SDP solver.
  
    Public function:
      `SymmetricMetrologyUnifiedPrimalModule[W, dW, qn, G0, strategy, bound]`
  
    Same strategy / bound options as the dual module. Builds the primal
    problem directly in the reduced (multiplicity) space using the
    helpers `SMUP$BuildCommonConstraints` and
    `SMUP$BuildStrategyConstraints`. Includes Y-embedding utilities
    (`SMUP$EmbedY`, `SMUP$ProjToLambda`) and the QC-QC tower of
    partial-trace consistency equations.

  All function names and implementations are preserved verbatim from the
  original monolithic notebook. Only the file layout has been changed so
  that the project can be loaded as a Wolfram Language paclet / package.
*)
(* =========================================================================== *)


(* ::Section::Closed:: *)
(*Primal Problem\:ff1aSymmetricMetrologyUnifiedPrimalModule*)


(* ==========================================================*)(*SymmetricMetrologyUnified-\:539f\:95ee\:9898\:6a21\:5757 (Safe Primal)*)(*\:5b8c\:7f8e\:5b9e\:73b0 QC-QC \:4f34\:968f\:5206\:652f\:5f8b\:7ea6\:675f\:ff0c\:7ec8\:6781\:5f3a\:5bf9\:5076\:4e00\:81f4\:ff01*)(* ==========================================================*)ClearAll[SMUP$Log,SMUP$PtraceSystem,SMUP$PermOp,SMUP$MakeStructuredVar,SMUP$ReTr,SMUP$CleanEqs,SMUP$CheckError,SMUP$EmbedY,SMUP$ProjToLambda];

SMUP$Log[verbose_,msg__,args___]:=If[verbose,Print[Style[StringForm[msg,args],Darker[Green],Bold]],Null];

SetAttributes[SMUP$CheckError,HoldFirst];
SMUP$CheckError[expr_,stepName_]:=Check[expr,Print[Style["[CRITICAL ERROR] Failed at: "<>stepName,Red,Bold]];Abort[]];

SMUP$PtraceSystem[mat_,dims_,sysToTrace_]:=Module[{dTrace=dims[[sysToTrace]],dKeepLeft,dKeepRight},dKeepLeft=Times@@dims[[1;;sysToTrace-1]];
dKeepRight=Times@@dims[[sysToTrace+1;;-1]];
Sum[KroneckerProduct[IdentityMatrix[dKeepLeft,SparseArray],SparseArray[{{1,i}->1},{1,dTrace}],IdentityMatrix[dKeepRight,SparseArray]] . mat . KroneckerProduct[IdentityMatrix[dKeepLeft,SparseArray],SparseArray[{{i,1}->1},{dTrace,1}],IdentityMatrix[dKeepRight,SparseArray]],{i,1,dTrace}]];

(*\:4f34\:968f\:5206\:652f\:5f8b\:8f85\:52a9\:51fd\:6570 1\:ff1a\:5c06 Y_mu \:5d4c\:5165\:5e76\:63d0\:5347*)
SMUP$EmbedY[yR_,yI_,V_,mBlock_,dMu_,dIn_]:=Module[{yExtR,yExtI,P,resR,resI,VExt},(*yR,yI \:7684\:5f20\:91cf\:7ed3\:6784\:4e3a (mBlock,dIn)*)yExtR=KroneckerProduct[yR,IdentityMatrix[dMu,SparseArray]];
yExtI=KroneckerProduct[yI,IdentityMatrix[dMu,SparseArray]];
(*\:5f20\:91cf\:7f6e\:6362:\:4ece (mBlock,dIn,dMu) \:6620\:5c04\:5230 (mBlock,dMu,dIn)*)P=SparseArray[Flatten[Table[{(i-1)*dMu*dIn+(k-1)*dIn+j,(i-1)*dIn*dMu+(j-1)*dMu+k}->1.,{i,1,mBlock},{j,1,dIn},{k,1,dMu}],2],{mBlock*dMu*dIn,mBlock*dIn*dMu}];
yExtR=P . yExtR . Transpose[P];
yExtI=P . yExtI . Transpose[P];
(*\:5e94\:7528 Schur \:53d8\:6362 V\otimes I_{dIn}*)VExt=KroneckerProduct[V,IdentityMatrix[dIn,SparseArray]];
If[TrueQ[$SMUPRealifyStrategy],
 {rRe,rIm}=SMUP$AssembleV[VExt,yExtR];{iRe,iIm}=SMUP$AssembleV[VExt,yExtI];
 {rRe-iIm,rIm+iRe},
 resR=SparseArray[VExt . yExtR . ConjugateTranspose[VExt]];
 resI=SparseArray[VExt . yExtI . ConjugateTranspose[VExt]];
 {Re[resR]-Im[resI],Im[resR]+Re[resI]}]];

(*\:4f34\:968f\:5206\:652f\:5f8b\:8f85\:52a9\:51fd\:6570 2\:ff1a\:5411 Lambda \:5757\:6295\:5f71\:5e76\:6c42\:91cd\:6570\:7a7a\:95f4\:504f\:8ff9*)
SMUP$ProjToLambda[matR_,matI_,V_,mBlock_,dBlock_]:=Module[{projR,projI,trMapR,trMapI,pRe,pIm,qRe,qIm},If[TrueQ[$SMUPRealifyStrategy],
 {pRe,pIm}=SMUP$AssembleConjV[V,matR];{qRe,qIm}=SMUP$AssembleConjV[V,matI];
 trMapR=SMUP$PtraceSystem[pRe-qIm,{mBlock,dBlock},2]/dBlock;
 trMapI=SMUP$PtraceSystem[pIm+qRe,{mBlock,dBlock},2]/dBlock;
 Return[{trMapR,trMapI}]];
 projR=ConjugateTranspose[V] . matR . V;
projI=ConjugateTranspose[V] . matI . V;
(*\:504f\:8ff9\:6389\:91cd\:6570\:7a7a\:95f4 (\:7b2c\:4e8c\:4e2a\:5b50\:7cfb\:7edf dBlock)*)trMapR=SMUP$PtraceSystem[Re[projR]-Im[projI],{mBlock,dBlock},2]/dBlock;
trMapI=SMUP$PtraceSystem[Im[projR]+Re[projI],{mBlock,dBlock},2]/dBlock;
{trMapR,trMapI}];

SMUP$PermOp[pi_,qn_,dTot_]:=Module[{indices,permutedIndices,rowCols},indices=Range[0,dTot^qn-1];
permutedIndices=IntegerDigits[indices,dTot,qn];
permutedIndices=permutedIndices[[All,pi]];
rowCols=Transpose[{indices+1,FromDigits[#,dTot]+1&/@permutedIndices}];
SparseArray[rowCols->1,{dTot^qn,dTot^qn}]];

SMUP$MakeStructuredVar[prefix_,mBlock_,tParams_,boundType_]:=Module[{xR,xI,vars={},makeHermitianBlock,makeGenericBlock,blkR,blkI,isNHSpace},isNHSpace=MatchQ[boundType,"NH"|"DPS1"|"PPT"|"DPS2"];
xR=ConstantArray[0,{(tParams+1)*mBlock,(tParams+1)*mBlock}];
xI=ConstantArray[0,{(tParams+1)*mBlock,(tParams+1)*mBlock}];
makeHermitianBlock[pfx_]:=Module[{r,i,symR,symI},r=ConstantArray[0,{mBlock,mBlock}];i=ConstantArray[0,{mBlock,mBlock}];
Do[symR=Symbol[pfx<>"R"<>ToString[u]<>"C"<>ToString[v]];
AppendTo[vars,symR];
If[u==v,r[[u,v]]=symR;,r[[u,v]]=symR;r[[v,u]]=symR;
symI=Symbol[pfx<>"I"<>ToString[u]<>"C"<>ToString[v]];
AppendTo[vars,symI];
i[[u,v]]=symI;i[[v,u]]=-symI;];,{u,1,mBlock},{v,u,mBlock}];
{r,i}];
makeGenericBlock[pfx_]:=Module[{r,i,symR,symI},r=ConstantArray[0,{mBlock,mBlock}];i=ConstantArray[0,{mBlock,mBlock}];
Do[symR=Symbol[pfx<>"R"<>ToString[u]<>"C"<>ToString[v]];
symI=Symbol[pfx<>"I"<>ToString[u]<>"C"<>ToString[v]];
AppendTo[vars,symR];AppendTo[vars,symI];
r[[u,v]]=symR;i[[u,v]]=symI;,{u,1,mBlock},{v,1,mBlock}];
{r,i}];
Do[If[j==k,{blkR,blkI}=makeHermitianBlock[prefix<>"B"<>ToString[j]<>ToString[k]];
xR[[j*mBlock+1;;(j+1)*mBlock,k*mBlock+1;;(k+1)*mBlock]]=blkR;
xI[[j*mBlock+1;;(j+1)*mBlock,k*mBlock+1;;(k+1)*mBlock]]=blkI;,If[j<k,If[isNHSpace||j==0,{blkR,blkI}=makeHermitianBlock[prefix<>"B"<>ToString[j]<>ToString[k]];
xR[[j*mBlock+1;;(j+1)*mBlock,k*mBlock+1;;(k+1)*mBlock]]=blkR;
xI[[j*mBlock+1;;(j+1)*mBlock,k*mBlock+1;;(k+1)*mBlock]]=blkI;
xR[[k*mBlock+1;;(k+1)*mBlock,j*mBlock+1;;(j+1)*mBlock]]=blkR;
xI[[k*mBlock+1;;(k+1)*mBlock,j*mBlock+1;;(j+1)*mBlock]]=blkI;,{blkR,blkI}=makeGenericBlock[prefix<>"B"<>ToString[j]<>ToString[k]];
xR[[j*mBlock+1;;(j+1)*mBlock,k*mBlock+1;;(k+1)*mBlock]]=blkR;
xI[[j*mBlock+1;;(j+1)*mBlock,k*mBlock+1;;(k+1)*mBlock]]=blkI;
xR[[k*mBlock+1;;(k+1)*mBlock,j*mBlock+1;;(j+1)*mBlock]]=Transpose[blkR];
xI[[k*mBlock+1;;(k+1)*mBlock,j*mBlock+1;;(j+1)*mBlock]]=-Transpose[blkI];];];];,{j,0,tParams},{k,0,tParams}];
<|"C"->xR+I*xI,"R"->xR,"I"->xI,"Vars"->vars|>];

SMUP$ReTr[mat1Complex_,mat2R_,mat2I_]:=Tr[Re[mat1Complex] . mat2R]-Tr[Im[mat1Complex] . mat2I];
SMUP$CleanEqs[mat_]:=Module[{nonZeroEqs},nonZeroEqs=DeleteCases[Chop[Expand[Flatten[Normal[mat]]]],0|0.];
Map[#==0&,nonZeroEqs]];

(*----------------------------------------------------------*)
(* v0.2.1: construction-time realification of  V . W . V^dagger.
   W is a REAL symbolic block (the R or I part of a structured variable) and
   V is a numeric complex matrix.  Instead of building the complex product and
   wrapping it in Re/Im (which leaves the constraint set non-polynomial, so
   CoefficientArrays cannot parse it and the solver has to simplify it), use
       V W V^dag = (Vr W Vr^T + Vi W Vi^T) + i (Vi W Vr^T - Vr W Vi^T).
   The returned pair is real affine in the entries of W, with numeric
   coefficients only.  Enabled by $SMUPRealifyStrategy (default False).     *)
ClearAll[SMUP$AssembleBlock,SMUP$AssembleV,SMUP$AssembleConjV];
(* v0.2.1: realification is now the DEFAULT path (values are identical, and the
   solver runs 3.2x faster for QCQC, 2.5x for FO at N=2).  Turn it off for A/B
   testing only. *)
$SMUPRealifyStrategy = True;
SMUP$EnableRealified[] := ($SMUPRealifyStrategy = True; Null);
SMUP$DisableRealified[] := ($SMUPRealifyStrategy = False; Null);
(* V . W . V^dag with W real: {Re, Im} *)
SMUP$AssembleV[V_?MatrixQ, W_] := Module[{vr, vi},
  vr = SparseArray[Re[N[V]]]; vi = SparseArray[Im[N[V]]];
  {SparseArray[vr . W . Transpose[vr] + vi . W . Transpose[vi]],
   SparseArray[vi . W . Transpose[vr] - vr . W . Transpose[vi]]}];
(* V^dag . W . V with W real: {Re, Im} *)
SMUP$AssembleConjV[V_?MatrixQ, W_] := Module[{vr, vi},
  vr = SparseArray[Re[N[V]]]; vi = SparseArray[Im[N[V]]];
  {SparseArray[Transpose[vr] . W . vr + Transpose[vi] . W . vi],
   SparseArray[Transpose[vr] . W . vi - Transpose[vi] . W . vr]}];
(* the strategy branch form: V . (I_d (x) x) . V^dag *)
SMUP$AssembleBlock[V_?MatrixQ, x_?MatrixQ, d_Integer] :=
  SMUP$AssembleV[V, KroneckerProduct[IdentityMatrix[d, SparseArray], SparseArray[x]]];

(* Realified variants of the two QC-QC helpers, selected at the CALL SITES in
   SMUP$BuildStrategyConstraints (keeping the legacy definitions untouched). *)
ClearAll[SMUP$EmbedYReal,SMUP$ProjToLambdaReal];
SMUP$EmbedYReal[yR_,yI_,V_,mBlock_,dMu_,dIn_]:=Module[{yExtR,yExtI,P,VExt,rRe,rIm,iRe,iIm},
  yExtR=KroneckerProduct[yR,IdentityMatrix[dMu,SparseArray]];
  yExtI=KroneckerProduct[yI,IdentityMatrix[dMu,SparseArray]];
  P=SparseArray[Flatten[Table[{(i-1)*dMu*dIn+(k-1)*dIn+j,(i-1)*dIn*dMu+(j-1)*dMu+k}->1.,{i,1,mBlock},{j,1,dIn},{k,1,dMu}],2],{mBlock*dMu*dIn,mBlock*dIn*dMu}];
  yExtR=P . yExtR . Transpose[P];
  yExtI=P . yExtI . Transpose[P];
  VExt=KroneckerProduct[V,IdentityMatrix[dIn,SparseArray]];
  {rRe,rIm}=SMUP$AssembleV[VExt,yExtR];
  {iRe,iIm}=SMUP$AssembleV[VExt,yExtI];
  {rRe-iIm,rIm+iRe}];
SMUP$ProjToLambdaReal[matR_,matI_,V_,mBlock_,dBlock_]:=Module[{pRe,pIm,qRe,qIm},
  {pRe,pIm}=SMUP$AssembleConjV[V,matR];
  {qRe,qIm}=SMUP$AssembleConjV[V,matI];
  {SMUP$PtraceSystem[pRe-qIm,{mBlock,dBlock},2]/dBlock,
   SMUP$PtraceSystem[pIm+qRe,{mBlock,dBlock},2]/dBlock}];

(*----------------------------------------------------------*)
(* v0.2.2 NOTE (R34): equality row-space reduction by REBUILDING the equations
   was rejected: CoefficientArrays succeeds but the rebuild
       Most[aug[[i]]] . vars + Last[aug[[i]]] == 0
   is not equivalent to the original equation (identity rebuild already gives
   6.6e-12 instead of 1.65967 on N=1 ICO+Holevo).
   R35 keeps the ORIGINAL equation objects and only SELECTS a maximal set of
   independent rows (row-index selection, no rebuild), which cannot change any
   equation.  The selection is a greedy QR on the row-scaled augmented matrix;
   rows with pivot below `tol` relative to the largest pivot are dropped.
   Motivation (R35 probe): in the N=2 Sup primal, 981 of the 986 equality rows
   are the X00 = twirl(Ye) coupling; deleting them drops the solve from 26.7 s
   to 0.23 s, so their redundancy is what makes the LP degenerate.          *)
ClearAll[SMUP$IndependentRowIndex, SMUP$DuplicateRowIndex];
$SMUPDedupeRows = True;
SMUP$EnableDedupe[] := ($SMUPDedupeRows = True; Null);
SMUP$DisableDedupe[] := ($SMUPDedupeRows = False; Null);
SMUP$IndependentRowIndex[eqs_List, vars_List, tol_] := Module[
  {ca, n, aug, sc, qr, r, m, piv, keep},
  ca = Check[CoefficientArrays[eqs[[All, 1]], vars], $Failed];
  If[!ListQ[ca], Return[Missing["notAffine"]]];
  n = Length[vars];
  aug = Join[Normal[If[Length[ca] === 2, ca[[2]], ConstantArray[0, {Length[eqs], n}]]],
    Transpose[{Normal[ca[[1]]]}], 2];
  If[!MatrixQ[aug, NumberQ], Return[Missing["nonNumeric"]]];
  m = Length[aug];
  sc = Max[Abs[#]] & /@ aug;
  If[AnyTrue[sc, # == 0. &], Return[Missing["zeroRow"]]];
  aug = N[aug/sc];
  qr = Check[QRDecomposition[Transpose[aug]], $Failed];
  If[!ListQ[qr], Return[Missing["qrFailed"]]];
  r = qr[[2]];
  m = Min[Dimensions[r]];
  piv = Table[Abs[r[[i, i]]], {i, m}];
  If[piv === {}, Return[Missing["empty"]]];
  keep = Select[Range[m], piv[[#]] > tol Max[piv] &];
  keep];

(* SAFE selection: keep the first occurrence of each normalised row and only
   drop rows that are numerically identical to a kept one.  This cannot change
   the model (it is a pure duplicate removal on the ORIGINAL equations), unlike
   the QR pivot selection above which was measured to drop genuinely
   independent rows for FO and for N=1 Sup/QCQC (see R35 in the tracker).   *)
ClearAll[SMUP$DuplicateRowIndex];
SMUP$DuplicateRowIndex[eqs_List, vars_List, tol_] := Module[
  {ca, n, aug, sc, keys, keep, seen, key, i},
  ca = Check[CoefficientArrays[eqs[[All, 1]], vars], $Failed];
  If[!ListQ[ca], Return[Missing["notAffine"]]];
  n = Length[vars];
  aug = Join[Normal[If[Length[ca] === 2, ca[[2]], ConstantArray[0, {Length[eqs], n}]]],
    Transpose[{Normal[ca[[1]]]}], 2];
  If[!MatrixQ[aug, NumberQ], Return[Missing["nonNumeric"]]];
  sc = Max[Abs[#]] & /@ aug;
  If[AnyTrue[sc, # == 0. &], Return[Missing["zeroRow"]]];
  aug = N[aug/sc];
  keys = Round[aug/tol];
  seen = <||>; keep = {};
  Do[key = keys[[i]];
    If[KeyExistsQ[seen, key], Null, seen[key] = True; AppendTo[keep, i]],
    {i, Length[aug]}];
  keep];
(* R36 NOTE: a residual-verified rank selection was attempted and dropped.
   Projecting every row onto the candidate span costs O(m^2 n) per iteration
   (~1.4e9 flops for the N=2 Sup model), i.e. the same order as the solve it is
   meant to save, and a correct implementation needs a pivoted QR that WL does
   not provide.  The duplicate removal above is kept because it is free and
   certified; the aggressive QR selection stays available as a diagnostic in
   SMUP$IndependentRowIndex but is NOT wired into the solver.               *)

(*----------------------------------------------------------*)
(*\:3010\:6a21\:5757 1\:3011\:6784\:5efa\:516c\:5171\:7ea6\:675f (Schur\:7ea6\:5316\:5c42)*)
(*----------------------------------------------------------*)
(* v0.2.3: split-twirl replacement for the Sup primal coupling rows, verified in
   tools/verify_twirl_basis.wl (T1-T5).  X00 = twirl(Ye) is equivalent to
     (I-K) vec(X00) = 0     (X00 a twirl fixed point, rank 120)
     K (vec(X00)-vec(Ye)) = 0   (symmetric parts agree, rank 136)
   with K = (I + P (x) P)/2 and twirl(M) = (M + P M P^T)/2. *)
ClearAll[SMUP$SupSplitTwirlConstraints];
$SMUPSupSplitTwirl = False;
SMUP$EnableSupSplitTwirl[] := ($SMUPSupSplitTwirl = True; Null);
SMUP$DisableSupSplitTwirl[] := ($SMUPSupSplitTwirl = False; Null);
SMUP$SupSplitTwirlConstraints[X00R_, X00I_, YeR_, YeI_, lenS_, qn_, dTot_] := Module[
  {pm, kk, kS, kA, out = {}},
  pm = N[SMUP$PermOp[{2, 1}, qn, dTot]];
  kk = (IdentityMatrix[lenS^2] + KroneckerProduct[pm, pm])/2;
  kS = NullSpace[IdentityMatrix[lenS^2] - kk];   (* dim 136, range(K) *)
  kA = NullSpace[kk];                            (* dim 120, ker(K)   *)
  AppendTo[out, Thread[(kA . Flatten[Normal[X00R]]) == 0]];
  AppendTo[out, Thread[(kA . Flatten[Normal[X00I]]) == 0]];
  AppendTo[out, Thread[(kS . (Flatten[Normal[X00R]] - Flatten[Normal[YeR]])) == 0]];
  AppendTo[out, Thread[(kS . (Flatten[Normal[X00I]] - Flatten[Normal[YeI]])) == 0]];
  out];
ClearAll[SMUP$BuildCommonConstraints];
SMUP$BuildCommonConstraints[lambdaInfos_,U_,qnchoi_,dWnList_,G0_,tParams_,qn_,dDim_,strategyType_,boundType_,verbose_]:=SMUP$CheckError[Module[{lambdaKeys,xLam,flatVars={},constraints={},Gmat,obj,mBlock,dimBlock,val,val2},SMUP$Log[verbose,"[Primal Step 1-2] Building Reduced Variables & Common Constraints..."];
lambdaKeys=Keys[lambdaInfos];
xLam=Association[];
Do[mBlock=lambdaInfos[lam]["m"];
dimBlock=(tParams+1)*mBlock;
xLam[lam]=SMUP$MakeStructuredVar["xLam"<>SMU$Sanitize[lam],mBlock,tParams,boundType];
flatVars=Join[flatVars,xLam[lam]["Vars"]];
AppendTo[constraints,VectorGreaterEqual[{xLam[lam]["C"],0},{"SemidefiniteCone",dimBlock}]];,{lam,lambdaKeys}];
Gmat=SparseArray[{},{tParams+1,tParams+1}];Gmat[[2;;,2;;]]=G0;
obj=Sum[lambdaInfos[lam]["d"]*SMUP$ReTr[KroneckerProduct[Gmat,SMU$CleanHerm[ReducedBlock[qnchoi,U,lambdaInfos[lam]["Indices"],lambdaInfos[lam]["m"],lambdaInfos[lam]["d"]]]],xLam[lam]["R"],xLam[lam]["I"]],{lam,lambdaKeys}];
val=Sum[lambdaInfos[lam]["d"]*Tr[xLam[lam]["R"][[1;;lambdaInfos[lam]["m"],1;;lambdaInfos[lam]["m"]]]],{lam,lambdaKeys}];
(*\:6838\:5fc3\:4fee\:6b63\:ff1aQC-QC\:7684\:5f52\:4e00\:5316\:7531\:9012\:5f52\:5e95\:5c42\:7684Tr[y0]==1\:5b8c\:5168\:51b3\:5b9a\:ff0c\:65e0\:9700\:5728\:9876\:5c42\:5f3a\:52a0\:ff01*)If[strategyType=!="QCQC",AppendTo[constraints,val==dDim^qn];];
Do[val=Sum[lambdaInfos[lam]["d"]*SMUP$ReTr[KroneckerProduct[SparseArray[{{1,j+1}->1/2,{j+1,1}->1/2},{tParams+1,tParams+1}],SMU$CleanHerm[ReducedBlock[dWnList[[k]],U,lambdaInfos[lam]["Indices"],lambdaInfos[lam]["m"],lambdaInfos[lam]["d"]]]],xLam[lam]["R"],xLam[lam]["I"]],{lam,lambdaKeys}];
If[j==k,AppendTo[constraints,val==1];,If[j<k,val2=Sum[lambdaInfos[lam]["d"]*SMUP$ReTr[KroneckerProduct[SparseArray[{{1,k+1}->1/2,{k+1,1}->1/2},{tParams+1,tParams+1}],SMU$CleanHerm[ReducedBlock[dWnList[[j]],U,lambdaInfos[lam]["Indices"],lambdaInfos[lam]["m"],lambdaInfos[lam]["d"]]]],xLam[lam]["R"],xLam[lam]["I"]],{lam,lambdaKeys}];
AppendTo[constraints,val+val2==0];]];,{j,1,tParams},{k,1,tParams}];
If[boundType==="Holevo",Do[val=Sum[lambdaInfos[lam]["d"]*SMUP$ReTr[KroneckerProduct[I*SparseArray[{{j+1,k+1}->1,{k+1,j+1}->-1},{tParams+1,tParams+1}],SMU$CleanHerm[ReducedBlock[qnchoi,U,lambdaInfos[lam]["Indices"],lambdaInfos[lam]["m"],lambdaInfos[lam]["d"]]]],xLam[lam]["R"],xLam[lam]["I"]],{lam,lambdaKeys}];
AppendTo[constraints,val==0];,{j,1,tParams-1},{k,j+1,tParams}];];
If[MatchQ[boundType,"DPS1"|"PPT"],Do[mBlock=lambdaInfos[lam]["m"];
AppendTo[constraints,VectorGreaterEqual[{SMU$PartialTransposeR[xLam[lam]["C"],tParams,mBlock],0},{"SemidefiniteCone",(tParams+1)*mBlock}]];,{lam,lambdaKeys}];];
<|"Obj"->obj,"Constraints"->Flatten[constraints],"Vars"->flatVars,"xLam"->xLam|>],"Building Common Constraints"];

(*----------------------------------------------------------*)
(*\:3010\:6a21\:5757 2\:3011\:6784\:5efa\:7b56\:7565\:7ea6\:675f (\:5168\:7a7a\:95f4\:4e0e QCQC \:9012\:63a8\:5c42)*)
(*----------------------------------------------------------*)
ClearAll[SMUP$BuildStrategyConstraints];
SMUP$BuildStrategyConstraints[xLam_,lambdaInfos_,SchurByLevel_,U_,strategyType_,qn_,dDim_,dTot_,lenS_,allsys_,verbose_]:=SMUP$CheckError[Module[{flatVars={},constraints={},X00FullR,X00FullI,V,mBlock,termR,termI,termRe,termIm,termIre,termIim,channelOp,lambdaKeys,Ye,twirledYeR,twirledYeI,pop,yLam,y0,yFullR,yFullI,dMu,embR,embI,yFullExtR,yFullExtI,dBlock,projR,projI,targetR,targetI,trYR,trYI,dIn,dOut},SMUP$Log[verbose,"[Primal Step 3] Building Strategy Specific Constraints (``)...",strategyType];
lambdaKeys=Keys[lambdaInfos];
Switch[strategyType,"Para"|"ICO"|"FO"|"Sup",X00FullR=SparseArray[{},{lenS,lenS}];X00FullI=SparseArray[{},{lenS,lenS}];
Do[mBlock=lambdaInfos[lam]["m"];
V=U[[All,lambdaInfos[lam]["Indices"]]];
If[TrueQ[$SMUPRealifyStrategy],
 {termRe,termIm}=SMUP$AssembleBlock[V,xLam[lam]["R"][[1;;mBlock,1;;mBlock]],lambdaInfos[lam]["d"]];
 {termIre,termIim}=SMUP$AssembleBlock[V,xLam[lam]["I"][[1;;mBlock,1;;mBlock]],lambdaInfos[lam]["d"]];
 X00FullR+=termRe-termIim;X00FullI+=termIm+termIre,
 termR=SparseArray[V . KroneckerProduct[IdentityMatrix[lambdaInfos[lam]["d"],SparseArray],xLam[lam]["R"][[1;;mBlock,1;;mBlock]]] . ConjugateTranspose[V]];
 termI=SparseArray[V . KroneckerProduct[IdentityMatrix[lambdaInfos[lam]["d"],SparseArray],xLam[lam]["I"][[1;;mBlock,1;;mBlock]]] . ConjugateTranspose[V]];
 X00FullR+=Re[termR]-Im[termI];
 X00FullI+=Im[termR]+Re[termI];];,{lam,lambdaKeys}];
If[strategyType==="Sup",Ye=SMUP$MakeStructuredVar["Ye",lenS,0,"SLD"];
flatVars=Join[flatVars,Ye["Vars"]];
AppendTo[constraints,VectorGreaterEqual[{Ye["C"],0},{"SemidefiniteCone",lenS}]];
AppendTo[constraints,Tr[Ye["R"]]==dDim^qn];
channelOp=mPj[QJ[qn],allsys,dDim];
AppendTo[constraints,SMUP$CleanEqs[channelOp[Ye["R"]]]];
AppendTo[constraints,SMUP$CleanEqs[channelOp[Ye["I"]]]];
twirledYeR=SparseArray[{},{lenS,lenS}];twirledYeI=SparseArray[{},{lenS,lenS}];
Do[pop=SMUP$PermOp[pi,qn,dTot];
twirledYeR+=pop . Ye["R"] . Transpose[pop];
twirledYeI+=pop . Ye["I"] . Transpose[pop];,{pi,Permutations[Range[qn]]}];
twirledYeR=twirledYeR/Factorial[qn];twirledYeI=twirledYeI/Factorial[qn];
If[TrueQ[$SMUPSupSplitTwirl],constraints=Join[constraints,SMUP$SupSplitTwirlConstraints[X00FullR,X00FullI,Ye["R"],Ye["I"],lenS,qn,dTot]],AppendTo[constraints,SMUP$CleanEqs[X00FullR-twirledYeR]];AppendTo[constraints,SMUP$CleanEqs[X00FullI-twirledYeI]]];,channelOp=If[strategyType==="FO",mPj[QJ[qn],allsys,dDim],mPj[If[strategyType==="Para",paraQJ[qn],icQ[qn]//ArrayExpand],allsys,dDim]];
AppendTo[constraints,SMUP$CleanEqs[channelOp[X00FullR]]];
AppendTo[constraints,SMUP$CleanEqs[channelOp[X00FullI]]];];,"QCQC",dIn=dDim;dOut=dDim;
(*\:5b9a\:4e49 Level 0 \:521d\:59cb\:53d8\:91cf Y_0 (\:6807\:91cf\:5f52\:4e00\:5316\:5c42)*)y0=SMUP$MakeStructuredVar["y0",dIn,0,"SLD"];
flatVars=Join[flatVars,y0["Vars"]];
AppendTo[constraints,VectorGreaterEqual[{y0["C"],0},{"SemidefiniteCone",dIn}]];
AppendTo[constraints,Tr[y0["R"]]==1];(*\:4e25\:8c28\:7684\:4f34\:968f\:5f52\:4e00\:5316\:ff01*)yFullR[0]=y0["R"];
yFullI[0]=y0["I"];
(*\:5b9a\:4e49\:4e2d\:95f4\:5c42\:53d8\:91cf Y_lam^(n) \:5e76\:6784\:5efa\:5f20\:91cf\:63d0\:5347 YFull[n]*)Do[yFullR[n]=SparseArray[{},{dTot^n*dIn,dTot^n*dIn}];
yFullI[n]=SparseArray[{},{dTot^n*dIn,dTot^n*dIn}];
Do[mBlock=SchurByLevel[n]["infos"][lam]["m"];
dMu=SchurByLevel[n]["infos"][lam]["d"];
yLam[n,lam]=SMUP$MakeStructuredVar["yL"<>ToString[n]<>SMU$Sanitize[lam],mBlock*dIn,0,"SLD"];
flatVars=Join[flatVars,yLam[n,lam]["Vars"]];
AppendTo[constraints,VectorGreaterEqual[{yLam[n,lam]["C"],0},{"SemidefiniteCone",mBlock*dIn}]];
V=SchurByLevel[n]["U"][[All,SchurByLevel[n]["infos"][lam]["Indices"]]];
{embR,embI}=If[TrueQ[$SMUPRealifyStrategy],
  SMUP$EmbedYReal[yLam[n,lam]["R"],yLam[n,lam]["I"],V,mBlock,dMu,dIn],
  SMUP$EmbedY[yLam[n,lam]["R"],yLam[n,lam]["I"],V,mBlock,dMu,dIn]];
yFullR[n]+=embR;
yFullI[n]+=embI;,{lam,Keys[SchurByLevel[n]["infos"]]}];,{n,1,qn-1}];
(*\:4f34\:968f\:5206\:652f\:5f8b\:6838\:5fc3\:6295\:5f71\:ff1aTr_in[Y_lam^(n)]=Proj[YFull[n-1]\otimes I_out]*)Do[yFullExtR=KroneckerProduct[yFullR[n-1],IdentityMatrix[dOut,SparseArray]];
yFullExtI=KroneckerProduct[yFullI[n-1],IdentityMatrix[dOut,SparseArray]];
Do[mBlock=SchurByLevel[n]["infos"][lam]["m"];
dBlock=SchurByLevel[n]["infos"][lam]["d"];
V=SchurByLevel[n]["U"][[All,SchurByLevel[n]["infos"][lam]["Indices"]]];
{projR,projI}=If[TrueQ[$SMUPRealifyStrategy],
  SMUP$ProjToLambdaReal[yFullExtR,yFullExtI,V,mBlock,dBlock],
  SMUP$ProjToLambda[yFullExtR,yFullExtI,V,mBlock,dBlock]];
If[n==qn,(*\:9876\:5c42 N:\:6295\:5f71\:7ed3\:679c\:76f4\:63a5\:7b49\:4e8e\:6d4b\:91cf\:7ed3\:6784 X00*)targetR=xLam[lam]["R"][[1;;mBlock,1;;mBlock]];
targetI=xLam[lam]["I"][[1;;mBlock,1;;mBlock]];
AppendTo[constraints,SMUP$CleanEqs[targetR-projR]];
AppendTo[constraints,SMUP$CleanEqs[targetI-projI]];,(*\:4e2d\:95f4\:5c42:\:6295\:5f71\:7ed3\:679c\:7b49\:4e8e\:504f\:8ff9\:6389\:8f93\:5165\:7cfb\:7edf\:7684 Y_lam^(n)*)trYR=SMUP$PtraceSystem[yLam[n,lam]["R"],{mBlock,dIn},2];
trYI=SMUP$PtraceSystem[yLam[n,lam]["I"],{mBlock,dIn},2];
AppendTo[constraints,SMUP$CleanEqs[trYR-projR]];
AppendTo[constraints,SMUP$CleanEqs[trYI-projI]];];,{lam,Keys[SchurByLevel[n]["infos"]]}];,{n,1,qn}];];
<|"Constraints"->Flatten[constraints],"Vars"->flatVars|>],"Building Strategy Constraints"];

(*----------------------------------------------------------*)
(*\:3010\:4e3b\:51fd\:6570\:3011 SymmetricMetrologyUnifiedPrimalModule*)
(*----------------------------------------------------------*)
ClearAll[SymmetricMetrologyUnifiedPrimalModule];
Options[SymmetricMetrologyUnifiedPrimalModule]={WorkingPrecision->MachinePrecision,"Verbose"->True};

SymmetricMetrologyUnifiedPrimalModule[W_?MatrixQ,dWList_List,qn_Integer,G0_?MatrixQ,strategyType_String:"ICO",boundType_String:"SLD",opts:OptionsPattern[]]:=SMUP$CheckError[Module[{wp,verbose,startTime,initData,tParams,dTot,dDim,lenS,allsys,qnchoi,dWnList,schurData,U,lambdaInfos,SchurByLevel,commonData,stratData,finalConstraints,finalVars,obj,psdCount,eqCount,leafCount,sol,val},startTime=SessionTime[];
wp=OptionValue[WorkingPrecision];verbose=OptionValue["Verbose"];
initData=SMU$Init[W,dWList,qn,strategyType,boundType,verbose];
tParams=initData["tParams"];dTot=initData["dTot"];dDim=initData["dDim"];lenS=initData["lenS"];allsys=initData["allsys"];qnchoi=initData["qnchoi"];dWnList=initData["dWnList"];
schurData=SMU$Schur[qn,dTot,strategyType,wp,verbose];
U=schurData["U"];lambdaInfos=schurData["lambdaInfos"];SchurByLevel=schurData["SchurByLevel"];
commonData=SMUP$BuildCommonConstraints[lambdaInfos,U,qnchoi,dWnList,G0,tParams,qn,dDim,strategyType,boundType,verbose];
stratData=SMUP$BuildStrategyConstraints[commonData["xLam"],lambdaInfos,SchurByLevel,U,strategyType,qn,dDim,dTot,lenS,allsys,verbose];
obj=commonData["Obj"];
finalConstraints=Flatten[{commonData["Constraints"],stratData["Constraints"]}];
finalVars=DeleteDuplicates[Flatten[{commonData["Vars"],stratData["Vars"]}]];
(* v0.2.2: safe duplicate-row removal of the equality set (default ON).
   Keeps the ORIGINAL equation objects; only numerically identical rows are
   merged.  Measured on the 20-cell grid: values identical, primal 2.71x
   faster overall (Para 3.9x, ICO 5.1x, Sup 2.7x at N=2). *)
If[TrueQ[$SMUPDedupeRows],Module[{eqs,rest,keep,red},
 eqs=Select[finalConstraints,Head[#]===Equal&];rest=Select[finalConstraints,Head[#]=!=Equal&];
 keep=SMUP$DuplicateRowIndex[eqs,finalVars,10^-11];
 If[ListQ[keep]&&Length[keep]<Length[eqs],
  red=eqs[[keep]];finalConstraints=Join[red,rest];
  SMUP$Log[verbose,"[Primal Step 3b] duplicate equality rows: `` -> ``",Length[eqs],Length[red]]]]];
psdCount=Count[finalConstraints,_VectorGreaterEqual,{0,2}];
eqCount=Length[Select[finalConstraints,Head[#]===Equal&]];
leafCount=Total[LeafCount/@finalConstraints];
SMUP$Log[verbose,"[Primal Step 4] Preparing Solver..."];
SMUP$Log[verbose," - \:7ed3\:6784\:5316\:72ec\:7acb\:53d8\:91cf\:603b\:6570 (Variables)     : ``",Length[finalVars]];
SMUP$Log[verbose," - \:534a\:6b63\:5b9a\:7ea6\:675f\:6570   (PSD Constraints)   : ``",psdCount];
SMUP$Log[verbose," - \:7b49\:5f0f\:7ea6\:675f\:6570     (Eq Constraints)    : ``",eqCount];
SMUP$Log[verbose," - \:62bd\:8c61\:8bed\:6cd5\:6811\:590d\:6742\:5ea6 (LeafCount)       : ``",leafCount];
sol=SemidefiniteOptimization[obj,finalConstraints,finalVars,Method->"MOSEK",PerformanceGoal->"Quality"];
SMUP$Log[verbose,"[Primal Done] Total Time: `` s",SessionTime[]-startTime];
val=obj/. sol;
If[NumericQ[val],Return[Chop[Re[val]]],Print[Style["Primal Optimization Failed!",Red]];Return[$Failed]]],"Primal Solver Execution"];


(* ::Input:: *)
(*(* ==========================================================*)(*\:8fd0\:884c\:6d4b\:8bd5\:ff1a\:6bd4\:8f83\:5404\:7b56\:7565\:4e0e\:5404\:53c2\:6570\:754c (\:539f\:95ee\:9898 vs \:5bf9\:5076\:95ee\:9898)*)(* ==========================================================*)(*1. \:5b9a\:4e49\:901a\:9053\:53c2\:6570\:548c\:521d\:6001*){W1a,dW1a}=kraustToWdW2[Module[{K0,K1,K2,K3},K0=Cos[Pi/4] {{1,0},{0,Sqrt[1-gg]}} . MatrixExp[-I \[Omega] PauliMatrix[3]/2];*)
(*K1=Cos[Pi/4] {{0,Sqrt[gg]},{0,0}} . MatrixExp[-I \[Omega] PauliMatrix[3]/2];*)
(*K2=Sin[Pi/4] {{Sqrt[1-gg],0},{0,1}} . MatrixExp[-I \[Omega] PauliMatrix[3]/2];*)
(*K3=Sin[Pi/4] {{0,0},{Sqrt[gg],0}} . MatrixExp[-I \[Omega] PauliMatrix[3]/2];*)
(*{K0,K1,K2,K3}],{\[Omega],0.5},{gg,0.314}];*)
(**)
(*G0=IdentityMatrix[2];*)
(*qn=2;*)
(**)
(*(*2. \:5b9a\:4e49\:9700\:8981\:904d\:5386\:7684\:7b56\:7565\:548c\:754c*)*)
(*strategies={"Para","ICO","FO","Sup","QCQC"};*)
(*bounds={"SLD","NH","Holevo","DPS1"};*)
(**)
(*Print["======== \:539f\:95ee\:9898\:4e0e\:5bf9\:5076\:95ee\:9898 \:5f3a\:5bf9\:5076\:6027\:5bf9\:6bd4\:6d4b\:8bd5 ========"];*)
(*Print["\:63a2\:9488\:6570\:91cf qn = ",qn];*)
(**)
(*totalTasks=Length[strategies]*Length[bounds];*)
(*currentTask=0;*)
(**)
(*resultsMatrixDual=ConstantArray[0,{Length[strategies],Length[bounds]}];*)
(*resultsMatrixPrimal=ConstantArray[0,{Length[strategies],Length[bounds]}];*)
(**)
(*Monitor[Do[currentTask++;*)
(*(*\:8ba1\:7b97\:5bf9\:5076\:95ee\:9898*)resDual=SymmetricMetrologyUnifiedModule[W1a,dW1a,qn,G0,strategies[[s]],bounds[[b]],"Verbose"->True];*)
(*resultsMatrixDual[[s,b]]=If[resDual===$Failed,"Failed",resDual];*)
(*(*\:8ba1\:7b97\:539f\:95ee\:9898*)resPrimal=SymmetricMetrologyUnifiedPrimalModule[W1a,dW1a,qn,G0,strategies[[s]],bounds[[b]],"Verbose"->True];*)
(*resultsMatrixPrimal[[s,b]]=If[resPrimal===$Failed,"Failed",resPrimal];,{s,1,Length[strategies]},{b,1,Length[bounds]}];,Row[{"\:8fdb\:5ea6: ",currentTask," / ",totalTasks," (\:5f53\:524d: ",strategies[[s]]," - ",bounds[[b]],")"}]];*)
(**)
(*(*4. \:683c\:5f0f\:5316\:8f93\:51fa\:6bd4\:8f83\:7ed3\:679c\:8868\:683c*)*)
(*Print["\n======== \:7efc\:5408\:6bd4\:8f83\:7ed3\:679c (Primal | Dual) ========"];*)
(**)
(*gridData=Table[Prepend[Table[If[resultsMatrixPrimal[[s,b]]==="Failed"||resultsMatrixDual[[s,b]]==="Failed","Failed",(*\:5c06 Primal \:548c Dual \:663e\:793a\:5728\:4e00\:683c\:5185\:ff0c\:4fdd\:75596\:4f4d\:5c0f\:6570*)ToString[NumberForm[resultsMatrixPrimal[[s,b]],{6,6}]]<>" | "<>ToString[NumberForm[resultsMatrixDual[[s,b]],{6,6}]]],{b,Length[bounds]}],strategies[[s]]],{s,Length[strategies]}];*)
(**)
(*header=Prepend[bounds,"Strategy \\ Bound (P|D)"];*)
(*gridData=Prepend[gridData,header];*)
(**)
(*Grid[gridData,Frame->All,Background->{None,{LightGray,None}},Alignment->Center,ItemSize->{16,2}]*)
