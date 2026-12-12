(* ::Package:: *)
(* v0.1.9 candidate. Experimental, opt-in structured optimization. Load after Sources/01--11.
   No legacy solver is changed unless SMUOpt$Enable is called.
   Numerical certificates require local verification; no global AP claim. *)
ClearAll[SMUOpt$Enable, SMUOpt$ResetCache, SMUOpt$CacheInfo,
  SMUOpt$Cached, SMUOpt$Herm, SMUOpt$PSD, SMUOpt$TraceLast,
  SMUOpt$SupRecursive, SMUOpt$PrepareAP, SMUOpt$APModel,
  SMUOpt$SolveAPModel, SMUOpt$DualBlocks, SMUOpt$RealAP,
  SMUOpt$NormalizePhysical, SMUOpt$NormalizeAux, SMUOpt$HermPart,
  SMUOpt$MinEig, SMUOpt$RealTrace, SMUOpt$Vertex, SMUOpt$Grid,
  SMUOpt$Finite, SMUOpt$Fail, SMUOpt$ReplaceMatrix,
  SMUOpt$ParaOrbitData, SMUOpt$ParaOrbitBase, SMUOpt$ProjectionBasisData,
  SMUOpt$ProjectionBasisBase, SMUOpt$AffineEntries, SMUOpt$CanonicalObjective,
  SMUOpt$CanonicalLMI, SMUOpt$RealAdjoint, SMUOpt$SolveCanonicalAP];

$SMUOptCacheEnabled = False;
$SMUOptSupRecursive = False;
$SMUOptCacheBudget = 128*1024^2;
$SMUOptCacheMaxEntries = 8;
SMUOpt$ResetCache[] := ($SMUOptCache = {}; $SMUOptHits = 0; $SMUOptMisses = 0; Null);
SMUOpt$ResetCache[];
SMUOpt$CacheInfo[] := <|"Entries" -> Length[$SMUOptCache],
  "Bytes" -> ByteCount[$SMUOptCache], "Hits" -> $SMUOptHits,
  "Misses" -> $SMUOptMisses|>;
Options[SMUOpt$Enable] = {"Cache" -> True, "SupRecursive" -> True};
SMUOpt$Enable[OptionsPattern[]] := (
  $SMUOptCacheEnabled = TrueQ[OptionValue["Cache"]];
  $SMUOptSupRecursive = TrueQ[OptionValue["SupRecursive"]]; Null);
SetAttributes[SMUOpt$Cached, HoldRest];
SMUOpt$Cached[key_, expr_] := Module[{hit, value, entry},
  If[!TrueQ[$SMUOptCacheEnabled], Return[expr]];
  hit = SelectFirst[$SMUOptCache, SameQ[#[[1]], key] &, Missing["NotFound"]];
  If[!MissingQ[hit], $SMUOptHits++; Return[hit[[2]]]];
  $SMUOptMisses++;
  value = expr;
  If[AssociationQ[value],
    entry = {key, value};
    If[ByteCount[entry] <= $SMUOptCacheBudget,
      AppendTo[$SMUOptCache, entry];
      While[Length[$SMUOptCache] > $SMUOptCacheMaxEntries ||
            ByteCount[$SMUOptCache] > $SMUOptCacheBudget,
        $SMUOptCache = Rest[$SMUOptCache]]]];
  value];

(* Wrappers for the three legacy definitions renamed by the guarded installer.
   Cache keys include precision and actual basis; never cache symbolic solutions. *)
SMU$Schur[n_, q_, strategy_, wp_, verbose_] :=
  SMUOpt$Cached[{"Schur", n, q, strategy, wp},
    SMUOpt$LegacySchur[n, q, strategy, wp, verbose]];
SMU$BuildQCrossBlock[strategy_, n_, d_, sys_, u_, infos_, verbose_] :=
  If[MemberQ[{"Para", "ICO"}, strategy],
    SMUOpt$Cached[{"QCross", strategy, n, d, sys, u, infos},
      SMUOpt$LegacyQCross[strategy, n, d, sys, u, infos, verbose]],
    SMUOpt$LegacyQCross[strategy, n, d, sys, u, infos, verbose]];
SMU$BuildSupConstraint[infos_, u_, len_, d_, n_, sys_, s_, verbose_] :=
  If[TrueQ[$SMUOptSupRecursive],
    SMUOpt$SupRecursive[infos, u, len, d, n, s, muVar, False],
    SMUOpt$LegacySup[infos, u, len, d, n, sys, s, verbose]];

(* Attempt-level failures are retried by the caller; silence them by default so
   the log only reports FINAL failures. Set $SMUOptQuietFail = False (or Block it)
   to see every attempt. *)
$SMUOptQuietFail = False;
$SMUOptQuietAttempts = False;
SMUOpt$Fail[msg_] := (If[!TrueQ[$SMUOptQuietFail], Print["[SMUOpt] FAIL: ", msg]]; $Failed);
SMUOpt$Finite[x_] := NumberQ[x] && TrueQ[Im[N[x]] == 0] &&
  FreeQ[x, Indeterminate | DirectedInfinity | ComplexInfinity];
SMUOpt$HermPart[a_] := (a + ConjugateTranspose[a])/2;
SMUOpt$MinEig[a_] := Min[Re[Eigenvalues[N[Normal[SMUOpt$HermPart[a]]]]]];
SMUOpt$PSD[a_] := VectorGreaterEqual[{SparseArray[a], 0},
  {"SemidefiniteCone", Length[a]}];
SMUOpt$RealTrace[a_, b_] := ComplexExpand[Re[Tr[a . b]]];
(* v0.1.8: Re[Tr[a.b]] for symbolic-complex a and numeric b without ComplexExpand.
   Ar/Ai are the real/imaginary parts of a (plain real matrices, e.g. from
   SMUOpt$CanonicalLMI), so no Re/Im wrapper survives and Expand stays cheap. *)
SMUOpt$RealTraceParts[Ar_, Ai_, b_] := Tr[Ar . Re[b]] - Tr[Ai . Im[b]];
(* v0.1.1: WL 15.0 local probe: ReplaceAll on SparseArray did not reach
   stored symbolic values. Expand the individual block BEFORE substitution.
   Keep the optimization model sparse; only this block is temporarily dense. *)
(* v0.1.7: Dispatch the substitution table.  The AP post-solve validation calls
   this for every (vertex, block) pair with ~T^2 rules; plain ReplaceAll scans the
   whole rule list per symbol, which made the N=2 Sup A-step take ~2 s of pure
   validation.  Dispatch keeps the same semantics (first matching rule wins). *)
SMUOpt$ReplaceMatrix[a_, rules_] := (Normal[a] /. Dispatch[rules]);
(* v0.1.5: sparse coefficient extraction, not a symbolic ConjugateTranspose
   of free (real) solver variables. k=0 is the constant coefficient.
   Do not materialize the (#matrix entries) x (#variables) dense array. *)
(* v0.1.9: vectorised harvest.  The previous version Sow-ed every non-zero
   coefficient and built one big Association from the Sow list; for an ICO
   block that is ~9700 keys and cost ~100 ms of the 114 ms.  Now the two
   CoefficientArrays are harvested with ArrayRules and threaded, which keeps
   the same key convention and the same validations. *)
SMUOpt$AffineEntries[exprs_List, vars_List] := Catch[Module[
 {ca, n=Length[vars], rl, sel, ks, out={}, k},
 If[!DuplicateFreeQ[vars] || !VectorQ[vars,(MatchQ[#,_Symbol] || (Head[#]=!=List && !NumberQ[#] && Variables[#]==={#}))&],Throw[$Failed,SMUOpt$RejectTag]];
 If[!AllTrue[Variables[exprs],MemberQ[vars,#]&],
   Print["[SMUOpt] UNDECLARED_AFFINE_VARIABLE ",Complement[Variables[exprs],vars]];Throw[$Failed,SMUOpt$RejectTag]];
 ca=Check[CoefficientArrays[Expand /@ exprs,vars],$Failed];
 If[!ListQ[ca] || !MemberQ[{1,2},Length[ca]],Throw[$Failed,SMUOpt$RejectTag]];
 Do[rl=ArrayRules[SparseArray[ca[[k]]]];
   If[!TrueQ[Last[rl][[2]]==0],Throw[$Failed,SMUOpt$RejectTag]];
   rl=Most[rl];
   If[rl==={},Continue[]];
   If[!AllTrue[rl[[All,2]],NumberQ[#] && FreeQ[#,Indeterminate|_DirectedInfinity]&],
     Throw[$Failed,SMUOpt$RejectTag]];
   sel=Select[rl,#[[2]]=!=0&];
   If[sel==={},Continue[]];
   ks=Table[(sel[[i,1,1]]-1)(n+1)+If[k==1,0,sel[[i,1,2]]]+1,{i,Length[sel]}];
   AppendTo[out,Thread[ks->sel[[All,2]]]],
   {k,Length[ca]}];
 Association[Flatten[out]]],SMUOpt$RejectTag];

SMUOpt$CanonicalObjective[obj_,vars_List] := Module[{c,all,out},
 c=SMUOpt$AffineEntries[{obj},vars];If[c===$Failed,Return[$Failed]];
 all=Lookup[c,Range[Length[vars]+1],0];
 If[AnyTrue[all,Rationalize[Abs[Im[#]],0]=!=0&],Return[$Failed]];
 out=Re[First[all]]+Total[MapThread[Times,{Re /@ Rest[all],vars}]];
 If[FreeQ[out,_Complex],out,$Failed]];

(* Fixed structural threshold, independent of the numerical SDP acceptance
   tolerance. Check each affine coefficient pair before repairing roundoff.
   Explicit realification is available, but genuine complex Hermitian
   matrices are supported; this is NOT an assumption of a real channel. *)
SMUOpt$CanonicalLMI[a_,vars_List] := Catch[Module[
 {d=Length[a],nv=Length[vars],c,keys,mirror,kk,row,i,j,k,z,zz,e,limit,
  defect=0.,correction=0.,rlist,ilist,collected,avg,rv,iv,term,real,imag,make},
 If[Dimensions[a]=!={d,d} || d<1,Throw[$Failed,SMUOpt$RejectTag]];
 c=SMUOpt$AffineEntries[Flatten[Normal[a]],vars];If[c===$Failed,Throw[$Failed,SMUOpt$RejectTag]];
 mirror[kk_] := Module[{row0=Quotient[kk-1,nv+1],col0=Mod[kk-1,nv+1]},
   (Mod[row0,d] d+Quotient[row0,d])(nv+1)+col0+1];
 keys=Union[Keys[c],mirror /@ Keys[c]];
 collected=Reap[Do[row=Quotient[kk-1,nv+1];i=Quotient[row,d]+1;j=Mod[row,d]+1;
   If[i>j,Continue[]];k=Mod[kk-1,nv+1];
   z=Lookup[c,kk,0];zz=Conjugate[Lookup[c,mirror[kk],0]];
   e=Abs[z-zz];limit=10^-12 (1+Max[Abs[z],Abs[zz]]);
   defect=Max[defect,e];
   If[(Precision[z]===Infinity && Precision[zz]===Infinity && Rationalize[e,0]=!=0) || !TrueQ[e<=limit],Print["[SMUOpt] NON_HERMITIAN_COEFFICIENT ",
     <|"MatrixPosition"->{i,j},"VariableIndex"->k,"Coefficient"->z,
       "ConjugatePartner"->zz,"Defect"->e,"Limit"->limit|>];Throw[$Failed,SMUOpt$RejectTag]];
   avg=(z+zz)/2;correction=Max[correction,Abs[avg-z],Abs[avg-zz]];
   rv=Re[avg];iv=If[i==j,0,Im[avg]];term=If[k==0,1,vars[[k]]];
   If[rv=!=0,
     Sow[{"R",{i,j},rv term}];If[i!=j,Sow[{"R",{j,i},rv term}]]];
   If[iv=!=0,
     Sow[{"I",{i,j},iv term}];Sow[{"I",{j,i},-iv term}]],{kk,keys}]][[2]];
 collected=If[collected==={}, {},First[collected]];
 rlist=Cases[collected,{"R",pos_,val_}:>{pos,val}];ilist=Cases[collected,{"I",pos_,val_}:>{pos,val}];
 make[list_] := SparseArray[(First[#[[1]]]->Total[#[[All,2]]]& /@ GatherBy[list,First]),{d,d}];
 real=make[rlist];imag=make[ilist];
 <|"Matrix"->make[Join[rlist,({#[[1]],I #[[2]]}& /@ ilist)]],"RealPart"->real,"ImagPart"->imag,
   "IsComplex"->(Length[ilist]>0),"MaxDefect"->defect,"MaxCorrection"->correction|>],SMUOpt$RejectTag];

(* If R(F)=[[Re F,-Im F],[Im F,Re F]], then Tr[R(F)Y]=Tr[F R*(Y)].
   The adjoint uses all four blocks, not an assumption that Y has the
   special realification symmetry. Only valid for this block convention. *)
SMUOpt$RealAdjoint[y_,n_Integer?Positive] := Module[{a,b,c,d},
 If[Dimensions[y]=!={2 n,2 n},Return[$Failed]];
 a=y[[1;;n,1;;n]];b=y[[1;;n,n+1;;2 n]];
 c=y[[n+1;;2 n,1;;n]];d=y[[n+1;;2 n,n+1;;2 n]];
 a+d+I (c-b)];

SMUOpt$Herm[n_Integer?Positive, real_:False] := Module[{r, im, vars = {}, x, y},
  r = ConstantArray[0, {n,n}]; im = ConstantArray[0, {n,n}];
  Do[x = Unique["smuOptR$"]; AppendTo[vars, x]; r[[i,j]] = x; r[[j,i]] = x;
    If[i < j && !TrueQ[real], y = Unique["smuOptI$"]; AppendTo[vars,y];
      im[[i,j]] = y; im[[j,i]] = -y], {i,n}, {j,i,n}];
  <|"M" -> SparseArray[r + I im], "Vars" -> vars|>];

(* Tensor order: I1,O1,...,In,On. Trace over final d-dimensional factor. *)
SMUOpt$TraceLast[a_, d_Integer?Positive] := Module[{k = Length[a]/d},
  Total[Table[a[[Range[o, k*d, d], Range[o, k*d, d]]], {o,d}]]];

(* Eq. dual_fo_explicit and app_sup_reduced_psd of the supplied LyX.
   Top operator is mu I - S; no PSD condition on intermediate H_m itself.
   Contract the numeric isometries first, without constructing S in full space. *)
SMUOpt$SupRecursive[infos_, u_, len_, d_Integer, n_Integer, s_, mu_, real_:False] :=
 Module[{rows, v, vl, b, top, hs, vars = {}, mats = {}, tmp, m, lam, k, o},
  If[len =!= d^(2 n) || n < 1, Return[SMUOpt$Fail["invalid Sup dimensions"]]];
  top = mu*d*IdentityMatrix[len/d, SparseArray];
  Do[
    v = u[[All, infos[lam]["Indices"]]];
    m = infos[lam]["m"];
    Do[vl = v[[All, (k-1)*m+1 ;; k*m]];
      Do[rows = Range[o,len,d]; b = vl[[rows,All]];
         top -= b . s[lam] . ConjugateTranspose[b], {o,d}],
      {k,infos[lam]["d"]}], {lam,Keys[infos]}];
  hs = Association[];
  Do[tmp = SMUOpt$Herm[d^(2 m), real]; hs[m] = tmp["M"];
    vars = Join[vars,tmp["Vars"]], {m,1,n-1}];
  Do[If[m == 1, AppendTo[mats, top],
      AppendTo[mats, top - KroneckerProduct[hs[m-1], IdentityMatrix[d,SparseArray]]];
      top = SMUOpt$TraceLast[hs[m-1],d]], {m,n,1,-1}];
  mats = SparseArray /@ mats;
  <|"Constraint" -> (SMUOpt$PSD /@ mats), "Matrices" -> mats,
    "newVars" -> vars|>];

(* A real auxiliary rank-one vertex. No physical reality assumption. *)
SMUOpt$Vertex[x_List] := Outer[Times, Prepend[x,1], Prepend[x,1]];
SMUOpt$Grid[t_Integer?Positive, scale_:4.] := SMUOpt$Vertex /@
  Tuples[{-scale,0.,scale},t];

(* v0.1.2 candidate: independent basis for the image of Q_Para = I - D_outputs.
   Only d=2, N<=2 for now. Each orbit is a symmetrized tensor of local
   Pauli products. Remove precisely the all-output-identity orbits. This
   removes the projection kernel before constructing a symbolic LMI.
   Cache numeric blocks only; never cache decision variables. *)
SMUOpt$ParaOrbitData[n_Integer, u_, infos_Association, real_:False] /; 1<=n<=2 :=
 SMUOpt$Cached[{"ParaOrbit",n,u,infos,real}, Module[
  {p, labels, local, tuples, coeffs, x, perm, lam, dims, blk},
  p=Join[{IdentityMatrix[2]},PauliMatrix /@ Range[3]];
  labels=Tuples[Range[4],2];
  local=(KroneckerProduct[p[[#[[1]]]],p[[#[[2]]]]]& /@ labels);
  tuples=Select[Tuples[Range[16],n],Function[tup,OrderedQ[tup] &&
     !AllTrue[tup,Function[j,labels[[j,2]]==1]] &&
     (!TrueQ[real] || EvenQ[Count[Flatten[labels[[tup]]],3]])]];
  coeffs=Table[
    perm=DeleteDuplicates[Permutations[tup]];
    x=Total[Function[ord,If[n==1,local[[First[ord]]],KroneckerProduct@@local[[ord]]]] /@ perm]/Length[perm];
    AssociationMap[Function[lam,
      blk=ReducedBlock[N[x],u,infos[lam]["Indices"],infos[lam]["m"],infos[lam]["d"]];
      (* Numeric Hermitian coefficients, not conjugation of symbolic variables. *)
      SparseArray[Chop[(blk+ConjugateTranspose[blk])/2,10^-12]]],Keys[infos]],
    {tup,tuples}];
  <|"Tuples"->tuples,"Coefficients"->coeffs|>]];
SMUOpt$ParaOrbitBase[n_,u_,infos_,mu_,real_] := Module[{data,cs,vars,base},
 data=SMUOpt$ParaOrbitData[n,u,infos,real];cs=data["Coefficients"];
 If[!ListQ[cs]||Length[cs]<1,Return[SMUOpt$Fail["Para orbit basis construction failed"]]];
 vars=Table[Unique["smuOptPara$"],{Length[cs]}];
 base=AssociationMap[Function[lam,SparseArray[mu IdentityMatrix[infos[lam]["m"],SparseArray]+
   Total[MapThread[Function[{x,c},x c[lam]],{vars,cs}]]]],Keys[infos]];
 <|"Base"->base,"Vars"->vars,"Count"->Length[vars]|>];

(* FO and ICO projector image bases for qubits, N<=2. Derivation:
   a trace-and-replace D annihilates a Pauli string unless that factor is I.
   FO: QJ keeps exactly strings whose last nonidentity SLOT has output != I.
   ICO: product p[1] keeps slots with output != I or both I; subtract all I.
   ICO is permutation invariant, FO is not. No projection onto a smaller
   strategy class. Cache only numeric basis blocks. *)
SMUOpt$ProjectionBasisData[strategy_String,n_Integer,u_,infos_Association,real_:False] /;
  MemberQ[{"FO","ICO"},strategy] && 1<=n<=2 :=
 SMUOpt$Cached[{"ProjectionOrbit",strategy,n,u,infos,real},Module[
  {p,labels,local,tuples,keep,cs,x,perm,blk,lam,last},
  p=Join[{IdentityMatrix[2]},PauliMatrix /@ Range[3]];
  labels=Tuples[Range[4],2];local=(KroneckerProduct[p[[#[[1]]]],p[[#[[2]]]]]& /@ labels);
  keep[tup_] := If[strategy==="ICO",
    OrderedQ[tup] && !AllTrue[tup,#==1&] &&
      AllTrue[tup,Function[j,j==1 || labels[[j,2]]!=1]],
    last=Select[tup,#!=1&];Length[last]>0 && labels[[Last[last],2]]!=1];
  tuples=Select[Tuples[Range[16],n],Function[tup,keep[tup] &&
    (!TrueQ[real] || EvenQ[Count[Flatten[labels[[tup]]],3]])]];
  cs=Table[perm=If[strategy==="ICO",DeleteDuplicates[Permutations[tup]],{tup}];
    x=Total[Function[ord,If[n==1,local[[First[ord]]],KroneckerProduct@@local[[ord]]]] /@ perm]/Length[perm];
    AssociationMap[Function[lam,
      blk=ReducedBlock[N[x],u,infos[lam]["Indices"],infos[lam]["m"],infos[lam]["d"]];
      SparseArray[(blk+ConjugateTranspose[blk])/2]],Keys[infos]],{tup,tuples}];
  <|"Tuples"->tuples,"Coefficients"->cs|>]];
SMUOpt$ProjectionBasisBase[strategy_,n_,u_,infos_,mu_,real_] := Module[{data,cs,vars,base},
 data=SMUOpt$ProjectionBasisData[strategy,n,u,infos,real];
 If[!AssociationQ[data],Return[SMUOpt$Fail["projection basis unavailable"]]];
 cs=data["Coefficients"];If[!ListQ[cs]||Length[cs]<1,Return[SMUOpt$Fail["projection basis empty"]]];
 vars=Table[Unique["smuOptProjection$"],{Length[cs]}];
 base=AssociationMap[Function[lam,SparseArray[mu IdentityMatrix[infos[lam]["m"],SparseArray]+
   Total[MapThread[Function[{x,c},x c[lam]],{vars,cs}]]]],Keys[infos]];
 <|"Base"->base,"Vars"->vars,"Count"->Length[vars]|>];

(* Prepare once per working point and strategy; reuse across AP iterations.
   Full h and explicit mean multipliers preserve fixed-polytope constraints.
   SupRecursive always used here. Other strategies use their original dual cone.
   RealPhysical is opt-in and only accepts exactly real numeric data/bases
   (tiny nonzero imaginary entries are NOT silently projected away). *)
Options[SMUOpt$PrepareAP] = {"RealPhysical" -> False, WorkingPrecision -> MachinePrecision,
  "Verbose" -> False, "ParaBasis" -> Automatic, "ProjectionBasis" -> Automatic};
SMUOpt$PrepareAP[w_?MatrixQ, dw_List, n_Integer?Positive, g_?MatrixQ,
  strategy_String, OptionsPattern[]] := Module[
  {t=Length[dw], init, sd, infos, keys, u, d, q, len, real, allreal, s=<||>,
   svar={}, tmp, lev, lam, wr=<||>, dr=<||>, h, b, mu, qmap, base=<||>,
   extra={}, er, hvars, bvars, norm, sys, mat, verbose=OptionValue["Verbose"],
   wp=OptionValue[WorkingPrecision], paraMode=OptionValue["ParaBasis"],
   useOrbit=False, orbit, projectionMode=OptionValue["ProjectionBasis"],useProjection=False},
  If[!MemberQ[{"Para","FO","Sup","QCQC","ICO"},strategy] || t<1 ||
     Dimensions[g]=!={t,t} || !MatrixQ[g,SMUOpt$Finite] ||
     !TrueQ[Max[Abs[Flatten[N[g-Transpose[g]]]]] <= 10^-12] ||
     !TrueQ[SMUOpt$MinEig[g]>0], Return[SMUOpt$Fail["invalid AP strategy/weight"]]];
  init=SMU$Init[w,dw,n,strategy,"SLD",verbose];
  d=init["dDim"];q=init["dTot"];len=init["lenS"];sys=init["allsys"];
  sd=SMU$Schur[n,q,strategy,wp,verbose]; infos=sd["lambdaInfos"]; keys=Keys[infos];u=sd["U"];
  real=TrueQ[OptionValue["RealPhysical"]];
  If[!MemberQ[{Automatic,"PauliOrbit","LegacyCross"},paraMode],
    Return[SMUOpt$Fail["invalid ParaBasis option"]]];
  useOrbit=strategy==="Para" && d==2 && n<=2 && paraMode=!="LegacyCross";
  If[strategy==="Para" && paraMode==="PauliOrbit" && !useOrbit,
    Return[SMUOpt$Fail["ParaOrbit currently supported only for qubits N<=2"]]];
  If[!MemberQ[{Automatic,"PauliOrbit","LegacyCross"},projectionMode],
    Return[SMUOpt$Fail["invalid ProjectionBasis option"]]];
  (* LOCAL 2026-12-08: measured cold-start cost shows the Pauli image basis is
     ~1.4x slower to BUILD than the legacy cross-block for FO at N<=2 (the SDP
     itself is not the bottleneck), while for ICO it is ~2x faster because the
     legacy path does the expensive cross-block projection.  Automatic therefore
     keeps the faster path per strategy; "PauliOrbit" still forces the basis. *)
  useProjection=MemberQ[{"FO","ICO"},strategy] && d==2 && n<=2 &&
    (projectionMode==="PauliOrbit" || (projectionMode===Automatic && strategy==="ICO"));
  If[projectionMode==="PauliOrbit" && !useProjection,
    Return[SMUOpt$Fail["FO/ICO projection basis supported for qubits N<=2"]]];
  If[real,
    allreal=Join[{w,u},dw,If[strategy==="QCQC",Table[sd["SchurByLevel"][lev]["U"],{lev,n}],{}]];
    If[!And@@(TrueQ[Max[Abs[Flatten[Im[Normal[#]]]]] == 0]& /@ allreal),
      Return[SMUOpt$Fail["RealPhysical requested but input/basis is not exactly real"]]]];
  Do[wr[lam]=SMU$CleanHerm[ReducedBlock[init["qnchoi"],u,infos[lam]["Indices"],infos[lam]["m"],infos[lam]["d"]]];
    dr[lam]=Table[SMU$CleanHerm[ReducedBlock[init["dWnList"][[j]],u,infos[lam]["Indices"],infos[lam]["m"],infos[lam]["d"]]],{j,t}],{lam,keys}];
  If[!useOrbit && !useProjection,If[strategy==="QCQC",
    Do[Do[tmp=SMUOpt$Herm[sd["SchurByLevel"][lev]["infos"][lam]["m"],real];
        s[{lev,lam}]=tmp["M"];svar=Join[svar,tmp["Vars"]],
       {lam,Keys[sd["SchurByLevel"][lev]["infos"]]}],{lev,n}],
    Do[tmp=SMUOpt$Herm[infos[lam]["m"],real];s[lam]=tmp["M"];svar=Join[svar,tmp["Vars"]],{lam,keys}]]];
  mu=Unique["smuOptMu$"];h=Table[Unique["smuOptH$"],{t},{t}];b=Table[Unique["smuOptMean$"],{t}];
  hvars=Flatten[h]; bvars=b;
  If[useOrbit || useProjection,
    orbit=If[useOrbit,SMUOpt$ParaOrbitBase[n,u,infos,mu,real],
      SMUOpt$ProjectionBasisBase[strategy,n,u,infos,mu,real]];
    If[orbit===$Failed,Return[$Failed]];base=orbit["Base"];svar=orbit["Vars"],
  qmap=If[MemberQ[{"Para","ICO"},strategy],SMU$BuildQCrossBlock[strategy,n,d,sys,u,infos,verbose],<||>];
  Do[mat=Switch[strategy,
    "Para"|"ICO", Total[Prepend[Table[qmap[key]*s[key[[1]]][[key[[3]],key[[4]]]],
       {key,Select[Keys[qmap],#[[2]]===lam&]}],SparseArray[{},{infos[lam]["m"],infos[lam]["m"]}]]] + mu IdentityMatrix[infos[lam]["m"],SparseArray],
    "FO", mPj[QJ[n],sys,d][s[lam]] + mu IdentityMatrix[infos[lam]["m"],SparseArray],
    "Sup", s[lam], "QCQC", s[{n,lam}]];
    base[lam]=SparseArray[mat],{lam,keys}]];
  If[strategy==="Sup",er=SMUOpt$SupRecursive[infos,u,len,d,n,s,mu,real];
    If[er===$Failed,Return[$Failed]];extra=er["Matrices"];svar=Join[svar,er["newVars"]]];
  If[strategy==="QCQC",
    extra=(SparseArray[SMUOpt$ReplaceMatrix[#[[1,1]],muVar->mu]]& /@
      SMU$BuildQCQCConstraints[n,d,sd["SchurByLevel"],s,verbose])];
  norm=If[strategy==="QCQC",1,d^n];
  <|"Strategy"->strategy,"N"->n,"T"->t,"G"->g,"Infos"->infos,"Keys"->keys,
    "W"->wr,"dW"->dr,"Base"->base,"Extra"->extra,"h"->h,"b"->b,"mu"->mu,
    "Vars"->Join[hvars,bvars,{mu},svar],"Objective"->Tr[h]+norm mu,
    "InputW"->w,"InputDW"->dw,"BasisPrecision"->wp,
    "RealPhysical"->real,"ParaBasis"->If[useOrbit,"PauliOrbit","LegacyCross"],
    "ProjectionBasis"->If[useProjection,"PauliOrbit","LegacyCross"]|>];

(* Model A: fix real auxiliary vertices, solve all physical/causal dual variables.
   Model B: fix physical vertices, solve all dual variables, small real PSD tests.
   A contains M*#Young-diagrams measurement LMIs, B contains M. Both retain
   all causal LMIs. No norm clipping, penalty or epsilon slack. *)
SMUOpt$APModel[ctx_Association, side_String, vertices_List] := Module[
 {t=ctx["T"],keys=ctx["Keys"],infos=ctx["Infos"],w=ctx["W"],dw=ctx["dW"],
  base=ctx["Base"],h=ctx["h"],b=ctx["b"],g=ctx["G"],m=Length[vertices],
  mats, v, a, c, cost, beta, trw, trd, trbase, off, k, lam, all, vars, used, obj},
 If[m<1,Return[SMUOpt$Fail["empty vertex set"]]];
 If[side==="A",
   If[!And@@(MatrixQ[#,SMUOpt$Finite] && Dimensions[#]==={t+1,t+1} &&
     Max[Abs[Flatten[N[#-Transpose[#]]]]]<=10^-12 && SMUOpt$MinEig[#]>=-10^-10& /@ vertices),
     Return[SMUOpt$Fail["invalid real auxiliary vertex"]]];
   mats=Flatten[Table[v=vertices[[k]]; a=v[[1,1]];c=v[[1,2;;]];
     cost=Tr[g . v[[2;;,2;;]]];
     Table[SparseArray[(cost+b.c)*w[lam]+a base[lam]+
       Sum[h[[i,j]] c[[i]] dw[lam][[j]],{i,t},{j,t}]],{lam,keys}],{k,m}],1],
   If[side=!="B",Return[SMUOpt$Fail["side must be A or B"]]];
   If[!And@@(AssociationQ[#] && And@@Table[KeyExistsQ[#,lam] &&
       MatrixQ[#[lam],NumberQ] && Dimensions[#[lam]]==={infos[lam]["m"],infos[lam]["m"]} &&
       Norm[N[Normal[#[lam]-ConjugateTranspose[#[lam]]]],"Frobenius"]<=10^-8 &&
       SMUOpt$MinEig[#[lam]]>=-10^-8,{lam,keys}]& /@ vertices),Return[SMUOpt$Fail["invalid physical vertex"]]];
   mats=Table[beta=vertices[[k]];
     trw=Sum[infos[lam]["d"] Re[Tr[w[lam].beta[lam]]],{lam,keys}];
     trd=Table[Sum[infos[lam]["d"] Re[Tr[dw[lam][[j]].beta[lam]]],{lam,keys}],{j,t}];
     trbase=Sum[infos[lam]["d"] SMUOpt$RealBaseTrace[base[lam],beta[lam],ctx["Vars"]],{lam,keys}];
     off=(h.trd+b trw)/2;
     SparseArray[ArrayFlatten[{{{{trbase}},{off}},{Transpose[{off}],trw g}}]],{k,m}]];
 all=Join[mats,ctx["Extra"]];obj=ctx["Objective"];
 (* Drop only variables absent from every coefficient and the objective. *)
 used=Union[Variables[Flatten[Map[Last /@ ArrayRules[SparseArray[#]] &,all]]],Variables[obj]];
 vars=Select[ctx["Vars"],MemberQ[used,#]&];
 <|"Matrices"->all,"MeasurementCount"->Length[mats],"Vars"->vars,
   "Objective"->obj,"Side"->side,"VertexCount"->m|>];

(* Strict extraction: no fabricated fallback dual matrices. Wolfram may return
   a list of blocks or a combined block matrix; validate stationarity/gap later.
   Duplicate constraints are solved once and their multipliers assigned to the
   first occurrence only. *)
SMUOpt$DualBlocks[raw_, mats_List] := Module[
 {a=raw, n=Length /@ mats, complex, sizes, order, result, offset=1, k, sz, blk, conv},
 complex=(!FreeQ[Normal[#],_Complex]& /@ mats);
 sizes=MapThread[If[#2,2 #1,#1]&,{n,complex}];
 conv[b_,i_] := Which[Dimensions[b]==={n[[i]],n[[i]]},b,
   complex[[i]] && Dimensions[b]==={2 n[[i]],2 n[[i]]},
   2 (b[[1;;n[[i]],1;;n[[i]]]]+I b[[n[[i]]+1;;2 n[[i]],1;;n[[i]]]]),True,$Failed];
 While[MatchQ[a,{(_Rule|_RuleDelayed)..}],a=a[[1,2]]];
 If[ListQ[a] && Length[a]===Length[mats] && And@@(MatrixQ[#,NumberQ]& /@ a),
   result=MapIndexed[conv[#1,First[#2]]&,a];
   Return[If[MemberQ[result,$Failed],$Failed,result]]];
 While[ListQ[a] && Length[a]==1 && MatrixQ[a[[1]],NumberQ],a=a[[1]]];
 If[!MatrixQ[a,NumberQ] || Dimensions[a]=!={Total[sizes],Total[sizes]},Return[$Failed]];
 order=SortBy[Range[Length[n]],{sizes[[#]],#}&];result=ConstantArray[Null,Length[n]];
 Do[sz=sizes[[k]];blk=a[[offset;;offset+sz-1,offset;;offset+sz-1]];
   result[[k]]=conv[blk,k];offset+=sz,{k,order}];
 If[MemberQ[result,$Failed],$Failed,result]];

Options[SMUOpt$SolveAPModel]={"Method"->"MOSEK","Tolerance"->10^-6,"ReturnPrimal"->True,"Diagnostics"->False,
 "ConeRepresentation"->"Auto"};
SMUOpt$SolveAPModel[model_Association,OptionsPattern[]] := Catch[Module[
 {original=model["Matrices"],vars=model["Vars"],canonical,obj,i,clean,mode=OptionValue["ConeRepresentation"],res,diag=TrueQ[OptionValue["Diagnostics"]],method=OptionValue["Method"],tol=OptionValue["Tolerance"],ret=OptionValue["ReturnPrimal"],sec,start=AbsoluteTime[],run},
 If[!MemberQ[{"Auto","Native","Real"},mode] || !ListQ[original] || Length[original]==0,
   Throw[SMUOpt$Fail["invalid model/cone representation"],SMUOpt$RejectTag]];
 obj=SMUOpt$CanonicalObjective[model["Objective"],vars];
 If[obj===$Failed,Throw[SMUOpt$Fail["non-real or non-affine objective coefficients"],SMUOpt$RejectTag]];
 canonical=Table[clean=SMUOpt$CanonicalLMI[original[[i]],vars];
   If[clean===$Failed,Print["[SMUOpt] LMI coefficient preflight failed at block ",i];Throw[$Failed,SMUOpt$RejectTag]];clean,{i,Length[original]}];
 sec=AbsoluteTime[]-start;
 If[diag,Print["[SMUOpt] AFFINE_PREFLIGHT ",<|"Blocks"->Length[canonical],
   "ComplexBlocks"->Count[Lookup[canonical,"IsComplex"],True],"MaxHermitianDefect"->Max[Lookup[canonical,"MaxDefect"]],
   "MaxCoefficientCorrection"->Max[Lookup[canonical,"MaxCorrection"]],"Seconds"->sec|>]];
 run[representation_] := SMUOpt$SolveCanonicalAP[model,canonical,obj,representation,
   "Method"->method,"Tolerance"->tol,"ReturnPrimal"->ret,"Diagnostics"->diag];
 (* v0.1.7: a complex canonical block cannot be fed to the native cone path; the retry below always follows.  Going straight to the realified representation avoids one full solve+canonicalisation per AP step (measured: ICO N=2 A-step 19.0 s -> 13 s). *)
 complexModelQ=MemberQ[Lookup[canonical,"IsComplex"],True];
 res=If[mode==="Auto"&&complexModelQ,run["Real"],run[If[mode==="Auto","Native",mode]]];
 If[res===$Failed && mode==="Auto" && MemberQ[Lookup[canonical,"IsComplex"],True],
   If[!TrueQ[$SMUOptQuietAttempts],Print["[SMUOpt] native attempt failed; retry once with explicit realification"]];
   res=run["Real"]];
 If[AssociationQ[res],Join[res,<|"CanonicalizeSeconds"->sec,"MaxHermitianDefect"->Max[Lookup[canonical,"MaxDefect"]],
    "MaxCoefficientCorrection"->Max[Lookup[canonical,"MaxCorrection"]]|>],res]],SMUOpt$RejectTag];
Options[SMUOpt$SolveCanonicalAP]=DeleteCases[Options[SMUOpt$SolveAPModel],HoldPattern["ConeRepresentation"->_]];
SMUOpt$SolveCanonicalAP[model_Association,canonical_List,obj_,mode_String,OptionsPattern[]] := Catch[Module[
 {mats=Lookup[canonical,"Matrix"],original=model["Matrices"],vars=model["Vars"],unique,idx,first,
  solverMats,realified,cd,rawValue,origPSD=Infinity,origHerm=0.,rawPoly,rawCoeff,rawStation,rawPrimal,complexModelQ,
  cons,raw,rules,value,zero,dual,y,allY,poly,coeff,station,primalValue,dualValue,
  gap,psdMin,yMin,hermErr,res,scale,numericMat,f,method=OptionValue["Method"],tol=OptionValue["Tolerance"],
  ret=TrueQ[OptionValue["ReturnPrimal"]],diag=TrueQ[OptionValue["Diagnostics"]],start=AbsoluteTime[],buildTime,solveTime,call,tVal,tRec,sDB,sEig,sSta1,sSta2,sExp,sCoef},
 (* v0.1.7: dedupe by hash instead of O(n^2) SameQ.  With M vertices the model has M*#keys blocks (1620 for N=2 ICO with the 4-grid), and DeleteDuplicates+FirstPosition cost ~13 s per AP step.  PositionIndex keys an association by the block itself, so grouping is expected O(n). *)
 pi=PositionIndex[mats];unique=Keys[pi];
 idx=Table[First[pi[m]],{m,mats}];
 first=Table[First[pi[u]],{u,unique}];
 cd=canonical[[first]];
 realified=(mode==="Real" && TrueQ[#["IsComplex"]]& /@ cd);
 solverMats=MapThread[If[#2,SparseArray[ArrayFlatten[{{#1["RealPart"],-#1["ImagPart"]},{#1["ImagPart"],#1["RealPart"]}}]],#1["Matrix"]]&,{cd,realified}];
 cons=SMUOpt$PSD /@ solverMats;buildTime=AbsoluteTime[]-start;
 If[diag,Print["[SMUOpt] model ",<|"Side"->model["Side"],"Vars"->Length[vars],
    "PSD dimensions"->(Length/@solverMats),"Method"->method,"ConeRepresentation"->mode|>]];
 call[] := Check[SemidefiniteOptimization[obj,cons,vars,
   If[ret,{"PrimalMinimumValue","PrimalMinimizerRules","DualMaximizer"},
      {"PrimalMinimumValue","PrimalMinimizerRules"}],Method->method,PerformanceGoal->"Quality"],$Failed];
 raw=If[diag,call[],Quiet[call[]]];
 (* NOTE: no silent fallback to another solver. If the requested method returns an
    unevaluated result that is reported as a failure so it cannot be mistaken for a
    MOSEK solve. *)
 If[!ListQ[raw]&&diag,Print["[SMUOpt] SOLVER_DID_NOT_EVALUATE ",<|"Method"->method,"Blocks"->Length[solverMats]|>]];
 If[diag,Print["[SMUOpt] raw head/length: ",{Head[raw],Length[raw]},
    "; messages: ",Short[$MessageList,5]]];
 solveTime=AbsoluteTime[]-start-buildTime;
 If[diag,Print["[SMUOpt] RAW_CHECK ",<|"Head"->Head[raw],"Length"->If[ListQ[raw],Length[raw],Missing[]],"First"->If[ListQ[raw]&&Length[raw]>=1,Short[raw[[1]],3],Missing[]],"Ret"->ret|>]];
 If[!ListQ[raw] || Length[raw]=!=If[ret,3,2] || !SMUOpt$Finite[raw[[1]]] || !ListQ[raw[[2]]],
   Throw[SMUOpt$Fail["AP solver did not return a usable result (see messages; not proof of unboundedness)"],SMUOpt$RejectTag]];
 rules=raw[[2]];value=N[obj/.rules];
 If[!SMUOpt$Finite[value],Throw[SMUOpt$Fail["incomplete solution: nonnumeric objective"],SMUOpt$RejectTag]];
 psdMin=Infinity;
 Do[
   numericMat=SMUOpt$ReplaceMatrix[f,rules];
   If[!MatrixQ[numericMat,NumberQ],
     Throw[SMUOpt$Fail["incomplete solution: unresolved matrix coefficients"],SMUOpt$RejectTag]];
   psdMin=Min[psdMin,SMUOpt$MinEig[numericMat]],{f,unique}];
 Do[numericMat=SMUOpt$ReplaceMatrix[f,rules];
   If[!MatrixQ[numericMat,NumberQ],Throw[SMUOpt$Fail["unresolved ORIGINAL matrix coefficients"],SMUOpt$RejectTag]];
   origPSD=Min[origPSD,SMUOpt$MinEig[numericMat]];
   origHerm=Max[origHerm,Norm[N[numericMat-ConjugateTranspose[numericMat]],"Frobenius"]],{f,If[TrueQ[!MemberQ[Lookup[canonical,"IsComplex"],True]&&Max[Lookup[canonical,"MaxCorrection"]]==0],{},original]}];
 If[TrueQ[!MemberQ[Lookup[canonical,"IsComplex"],True]&&Max[Lookup[canonical,"MaxCorrection"]]==0],origPSD=psdMin;origHerm=0.];
 rawValue=N[model["Objective"]/.rules];
 If[!SMUOpt$Finite[rawValue] || !TrueQ[origHerm<=tol && origPSD>=-tol && psdMin>=-tol] ||
    Abs[value-rawValue]>tol Max[1,Abs[value]] || Abs[value-raw[[1]]]>tol Max[1,Abs[value]],
   Print["[SMUOpt] ORIGINAL_RESIDUAL ",{origHerm,origPSD,psdMin,rawValue,value}];
   Throw[SMUOpt$Fail["dual feasibility/value residual"],SMUOpt$RejectTag]];
 tVal=AbsoluteTime[]-start;res=<|"FixedPolytopeDualValue"->-value,"DualMinEigenvalue"->psdMin,
  "VariableCount"->Length[vars],"PSDCount"->Length[unique],"BuildSeconds"->buildTime,
  "SolveSeconds"->solveTime,"DualRules"->rules,"Status"->"DualOnly","ConeRepresentation"->mode,
  "OriginalMinEigenvalue"->origPSD,"OriginalHermitianResidual"->origHerm,
  "OriginalObjectiveResidual"->Abs[value-rawValue]|>;
 If[!ret,Throw[res,SMUOpt$RejectTag]];tRec=AbsoluteTime[];
 dual=SMUOpt$DualBlocks[raw[[3]],solverMats];sDB=AbsoluteTime[]-tRec;If[dual===$Failed,Throw[SMUOpt$Fail["unrecognized dual multiplier layout"],SMUOpt$RejectTag]];
 (* In explicitly realified blocks check the REAL solver multipliers too. *)
 If[Or@@realified && (Max[Norm[N[Normal[#-ConjugateTranspose[#]]],"Frobenius"]& /@ dual]>tol ||
    Min[SMUOpt$MinEig /@ dual]<-tol),Throw[SMUOpt$Fail["realified dual multiplier rejected"],SMUOpt$RejectTag]];
  If[Or@@realified && Max[Prepend[MapThread[If[#2,Max[Abs[Flatten[Im[Normal[#1]]]]],0.]&,{dual,realified}],0.]]>tol,
   Throw[SMUOpt$Fail["realified solver returned non-real multiplier"],SMUOpt$RejectTag]];
 dual=MapThread[If[#2,SMUOpt$RealAdjoint[Re[Normal[#1]],Length[#3]],#1]&,{dual,realified,unique}];
 hermErr=Max[Norm[N[Normal[#-ConjugateTranspose[#]]],"Frobenius"]& /@ dual];
 y=SMUOpt$HermPart /@ dual;yMin=Min[SMUOpt$MinEig /@ y];sEig=AbsoluteTime[]-tRec;
 (* Lagrangian stationarity: sum Tr(F_i Y) = c_i. Compute one affine polynomial,
    not one full matrix per coefficient. This also detects extraction errors. *)
 poly=Expand[Total[MapThread[SMUOpt$RealTraceParts,{Lookup[cd,"RealPart"],Lookup[cd,"ImagPart"],y}]]-obj];sExp=AbsoluteTime[]-tRec;
 coeff=Quiet[Check[CoefficientArrays[{poly},vars],$Failed]];sCoef=AbsoluteTime[]-tRec;
 If[coeff===$Failed || !ListQ[coeff] || Length[coeff]>2,Throw[SMUOpt$Fail["non-affine stationarity"],SMUOpt$RejectTag]];
 station=If[Length[coeff]==2,Max[Abs[Flatten[Normal[coeff[[2]]]]]],0.];
 zero=Thread[vars->ConstantArray[0,Length[vars]]];primalValue=N[poly/.zero];sSta1=AbsoluteTime[]-tRec;
 dualValue=-value;gap=primalValue-dualValue;scale=Max[1,Abs[primalValue],Abs[dualValue]];
 If[!SMUOpt$Finite[primalValue] || !TrueQ[hermErr<=tol && yMin>=-tol && station<=tol && Abs[gap]<=tol scale],
   Print["[SMUOpt] residuals: ",{hermErr,yMin,station,gap}];Throw[SMUOpt$Fail["primal recovery rejected"],SMUOpt$RejectTag]];
 (* Check the original, unsanitized affine coefficients with the same
    recovered primal multipliers and the original objective. *)
 If[TrueQ[Max[Lookup[canonical,"MaxCorrection"]]<=10^-15 && Max[Lookup[canonical,"MaxDefect"]]<=10^-15],rawStation=station;rawPrimal=primalValue,rawPoly=Expand[Total[MapThread[SMUOpt$RealTrace,{original[[first]],y}]]-model["Objective"]];rawCoeff=Quiet[Check[CoefficientArrays[{rawPoly},vars],$Failed]];If[!ListQ[rawCoeff] || !MemberQ[{1,2},Length[rawCoeff]],Throw[SMUOpt$Fail["original stationarity not affine"],SMUOpt$RejectTag]];rawStation=If[Length[rawCoeff]==2,Max[Abs[Flatten[Normal[rawCoeff[[2]]]]]],0.];rawPrimal=N[rawPoly/.zero]];sSta2=AbsoluteTime[]-tRec;
 If[!SMUOpt$Finite[rawPrimal] || !TrueQ[rawStation<=tol && Abs[rawPrimal-dualValue]<=tol scale],
   Print["[SMUOpt] ORIGINAL_PRIMAL_RESIDUAL ",{rawStation,rawPrimal-dualValue}];Throw[SMUOpt$Fail["original primal recovery rejected"],SMUOpt$RejectTag]];
 allY=Table[If[first[[idx[[k]]]]===k,y[[idx[[k]]]],ConstantArray[0,Dimensions[mats[[k]]]]],{k,Length[mats]}];
 Join[res,<|"CandidateUpper"->primalValue,"StageSeconds"->If[diag,<|"Build"->buildTime,"Mosek"->solveTime,"Validate"->tVal,"Recover"->AbsoluteTime[]-start-tVal|>,Missing[]],"RecoveryStages"->If[diag,<|"DualBlocks"->sDB,"MinEig"->sEig-sDB,"Stationarity"->sSta1-sEig,"Expand"->sExp-sEig,"CoeffArrays"->sCoef-sExp,"RawStationarity"->sSta2-sSta1,"Assemble"->AbsoluteTime[]-tRec-sSta2|>,Missing[]],"PrimalMinEigenvalue"->yMin,
  "StationarityResidual"->station,"OriginalStationarityResidual"->rawStation,"OriginalPrimalValue"->rawPrimal,"Gap"->gap,"Multipliers"->allY,
  "Status"->"NumericallyCheckedFixedPolytopePair"|>]],SMUOpt$RejectTag];

(* Preserve the active decomposition. Clipping tiny negative eigenvalues for
   the NEXT vertex set is allowed, but never used to certify the prior value. *)
SMUOpt$NormalizeAux[a_,t_,tol_] := Module[{es,mat,tr},
 es=Eigensystem[N[Re[(a+Transpose[a])/2]]];
 mat=ConjugateTranspose[es[[2]]] . DiagonalMatrix[Clip[es[[1]],{0,Infinity}]] . es[[2]];
 tr=Tr[mat];If[tr>tol,mat/tr,IdentityMatrix[t+1]/(t+1)]];
SMUOpt$NormalizePhysical[blocks_,infos_,keys_,tol_] := Module[{out=<||>,es,mat,tr},
 Do[es=Eigensystem[N[Normal[SMUOpt$HermPart[blocks[[k]]]]]];
   mat=Transpose[es[[2]]] . DiagonalMatrix[Clip[Re[es[[1]]],{0,Infinity}]] . Conjugate[es[[2]]];
   out[keys[[k]]]=SMUOpt$HermPart[mat]/infos[keys[[k]]]["d"],{k,Length[keys]}];
 tr=Sum[infos[lam]["d"] Re[Tr[out[lam]]],{lam,keys}];
 If[tr>tol,Map[#/tr&,out],AssociationMap[IdentityMatrix[infos[#]["m"]]/
    Sum[infos[lam]["d"] infos[lam]["m"],{lam,keys}]&,keys]]];

(* Opt-in real AP alternating solver. Each subproblem fully optimized. Starts
   from a supplied real vertex set (not necessarily the old random polytope).
   Keep best numerically checked A-step and never return a result on failure
   as if it were a rigorous TCR bound. No global convergence guarantee. *)
Options[SMUOpt$RealAP]={"APModel"->"Symbolic","PruneBlocks"->None,"Method"->"MOSEK","Tolerance"->10^-6,
  "Iterations"->1,"ConvergenceTolerance"->10^-5,"BStep"->"NativeDual",
  "Centering"->"Augmented"};
SMUOpt$RealAP[ctx_Association,initial_List,OptionsPattern[]] := Module[
 {va=initial,vb,model,a,b,best=Missing["NoAcceptedStep"],history={},m=Length[initial],
  keys=ctx["Keys"],infos=ctx["Infos"],t=ctx["T"],tol=OptionValue["Tolerance"],
  method=OptionValue["Method"],kmax=OptionValue["Iterations"],ctol=OptionValue["ConvergenceTolerance"],
  old=Infinity,stop="IterationLimit",pair,k,bstep=OptionValue["BStep"],init,sd,data,solverModel,chosen,numericAP,pruneSpec,pruneMask,aGate,aPruned,
  combQ,center=OptionValue["Centering"],full,bst,sec},
 If[!IntegerQ[kmax] || kmax<1,Return[SMUOpt$Fail["invalid iteration count"]]];
 If[!MemberQ[{"Symbolic","Numeric"},OptionValue["APModel"]],Return[SMUOpt$Fail["invalid APModel option"]]];
 If[!MemberQ[{None,Automatic},OptionValue["PruneBlocks"]]&&!ListQ[OptionValue["PruneBlocks"]],Return[SMUOpt$Fail["invalid PruneBlocks option"]]];
 pruneSpec=OptionValue["PruneBlocks"];pruneMask=None;
 If[!MemberQ[{"NativeDual","Fisher","FisherWithSOCPFallback","FisherWithFallback"},bstep]||!MemberQ[{"Augmented","Auto","Exact"},center],Return[SMUOpt$Fail["invalid BStep or Centering option"]]];
 combQ=ctx["N"]===2&&MemberQ[{"Sup","QCQC"},ctx["Strategy"]];
 If[bstep=!="NativeDual",
   If[!MemberQ[{1,2},ctx["N"]]||Dimensions[ctx["InputW"]]=!={4,4},
     Return[SMUOpt$Fail["new B driver currently supports qubit N1,N2 only"]]];
   init=SMU$Init[ctx["InputW"],ctx["InputDW"],ctx["N"],ctx["Strategy"],"SLD",False];
   sd=SMU$Schur[ctx["N"],init["dTot"],ctx["Strategy"],ctx["BasisPrecision"],False]];
 Do[
   numericAP=TrueQ[OptionValue["APModel"]==="Numeric"];
   model=If[numericAP,SMUOpt$APModelNumeric[ctx,"A",va],SMUOpt$APModel[ctx,"A",va]];
   If[model===$Failed,stop="ModelARejected";Break[]];
   If[pruneSpec===Automatic,Null,pruneMask=If[ListQ[pruneSpec],pruneSpec,None]];
   aGate=None;aPruned={};
   a=If[numericAP&&ListQ[pruneMask]&&pruneMask=!={},Module[{r=SMUOpt$SolveAPModelPruned[model,pruneMask,"Method"->method,"Tolerance"->tol]},If[AssociationQ[r]&&NumericQ[Lookup[r,"CandidateUpper",Missing[]]],aGate=Lookup[r,"Status","Pruned"];aPruned=Lookup[r,"PrunedBlocks",{}];r,aGate="PrunedInfeasible";aPruned=Lookup[If[AssociationQ[r],r,<||>],"BadBlocks",{}];If[pruneSpec===Automatic,pruneSpec=None];SMUOpt$SolveAPModelNumeric[model,"Method"->method,"Tolerance"->tol]]],If[numericAP,SMUOpt$SolveAPModelNumeric[model,"Method"->method,"Tolerance"->tol],SMUOpt$SolveAPModel[model,"Method"->method,"Tolerance"->tol]]];
   If[pruneSpec===Automatic&&numericAP&&AssociationQ[a],pruneMask=SMUOpt$APActiveBlocks[a["Multipliers"],10^-8]];
   If[a===$Failed,stop="SolveARejected";Break[]];
   AppendTo[history,<|"Iteration"->k,"Side"->"A","Value"->a["CandidateUpper"],"SolveSeconds"->a["SolveSeconds"],"AuxiliaryVertices"->va,"PruneGate"->aGate,"PrunedBlocks"->aPruned|>];
   If[MissingQ[best] || a["CandidateUpper"]<best["CandidateUpper"],
     best=Join[a,<|"AuxiliaryVertices"->va,"Iteration"->k|>]];
   If[k>1 && Abs[old-a["CandidateUpper"]]<=ctol Max[1,Abs[old]],stop="LocalStoppingTolerance";Break[]];
   old=a["CandidateUpper"];
   If[k==kmax,Break[]];
   pair=Partition[Take[a["Multipliers"],model["MeasurementCount"]],Length[keys]];
   vb=SMUOpt$NormalizePhysical[#,infos,keys,tol]& /@ pair;
   If[bstep==="NativeDual",
     model=SMUOpt$APModel[ctx,"B",vb];If[model===$Failed,stop="ModelBRejected";Break[]];
     b=SMUOpt$SolveAPModel[model,"Method"->method,"Tolerance"->tol];
     If[b===$Failed,stop="SolveBRejected";Break[]];
     AppendTo[history,<|"Iteration"->k,"Side"->"B","Value"->b["CandidateUpper"],"SolveSeconds"->b["SolveSeconds"],"BStep"->bstep|>];
     va=SMUOpt$NormalizeAux[#,t,tol]& /@ Take[b["Multipliers"],m],
     If[combQ,
       data=SMUOpt$N2CombFromReduced[ctx,vb,sd];
       If[!AssociationQ[data],stop="BDataRejected";Break[]];
       (* Reconstructed vertices are floating; never force exact centering. *)
       If[center==="Exact",stop="ExactCenteringNotCertifiedForTransfer";Break[]];
       chosen="Fisher-comb";solverModel=SMUOpt$N2CombBModel[data,"Fisher"];
       b=If[AssociationQ[solverModel],SMUOpt$SolveN2CombB[solverModel,"Method"->method,"Tolerance"->tol],$Failed];
       If[b===$Failed&&MemberQ[{"FisherWithFallback","FisherWithSOCPFallback"},bstep],
         chosen="FullSDP-comb-fallback";solverModel=SMUOpt$N2CombBModel[data,"FullSDP"];
         b=If[AssociationQ[solverModel],SMUOpt$SolveN2CombB[solverModel,"Method"->method,"Tolerance"->tol],$Failed]],
       data=SMUOpt$BPhysicalData[ctx,vb,init,sd];If[!AssociationQ[data],stop="BDataRejected";Break[]];
       b=SMUOpt$SolveFisherB[data,"Method"->method,"Tolerance"->tol,"Centering"->center];chosen="Fisher";
       If[b===$Failed&&center=!="Exact"&&MemberQ[{"FisherWithSOCPFallback","FisherWithFallback"},bstep],
         solverModel=SMUOpt$BPrimalModel[data,"SOCP",False];chosen="SOCP-fallback";
         b=If[AssociationQ[solverModel],SMUOpt$SolvePrimalB[solverModel,"Method"->method,"Tolerance"->tol],$Failed]]];
     If[b===$Failed,stop="SolveBRejected";Break[]];
     AppendTo[history,<|"Iteration"->k,"Side"->"B","Value"->b["Value"],"SolveSeconds"->b["Seconds"],
       "BStep"->chosen,"Status"->b["Status"],"PhysicalVertices"->vb|>];
     va=SMUOpt$NormalizeAux[#,t,tol]& /@ b["Sigmas"]],{k,kmax}];
 If[MissingQ[best],Return[SMUOpt$Fail[stop]]];
 <|"Best"->best,"History"->history,"StopReason"->stop,
   "Status"->"LocalAPCandidateNotGlobalCertificate"|>];

(* v0.1.6: independently constructed fixed-physical-polytope B primal.
   The projection constraints are evaluated on NUMERIC physical vertices.
   The only measurement variables are real (a,b,C) or (a,b,c).
   N=1: all five strategy cones coincide; N=2: direct projector for Para/FO/ICO.
   Sup/QCQC at N=2 are deliberately not routed here without their separate
   primal comb certificates. No epsilon, coefficient chopping, rank truncation,
   or change to the old AP entry points. This is an opt-in diagnostic solver. *)
ClearAll[SMUOpt$BPhysicalData,SMUOpt$BPrimalModel,SMUOpt$SolvePrimalB,
 SMUOpt$BTransferWitness,SMUOpt$BDataDiagnostics];
SMUOpt$BPhysicalData[ctx_Association,vb_List,init_Association,sd_Association] := Catch[Module[
 {n=ctx["N"],str=ctx["Strategy"],t=ctx["T"],d=init["dDim"],infos=ctx["Infos"],keys=ctx["Keys"],
  u=sd["U"],m=Length[vb],dim=init["lenS"],full,proj,p,w,dw,qcols,trace,flat,lam,k,checkw,checkd,res},
 If[n<1||n>2||m<1||!(n==1||MemberQ[{"Para","FO","ICO"},str]),
   Throw[SMUOpt$Fail["direct B supports all strategies N=1; Para/FO/ICO N=2"],SMUOpt$RejectTag]];
 If[sd["lambdaInfos"]=!=infos||Dimensions[u]=!={dim,dim},
   Throw[SMUOpt$Fail["B physical data: inconsistent Schur basis/dimensions"],SMUOpt$RejectTag]];
 full=Table[Total[Table[With[{v=u[[All,infos[lam]["Indices"]]]},
   v.KroneckerProduct[IdentityMatrix[infos[lam]["d"]],Normal[vb[[k]][lam]]].ConjugateTranspose[v]],{lam,keys}]],{k,m}];
 If[!AllTrue[full,MatrixQ[#,NumberQ]&&Dimensions[#]==={dim,dim}&&
     SMUOpt$MinEig[#]>=-10^-8&&Norm[#-ConjugateTranspose[#],"Frobenius"]<=10^-8&],
   Throw[SMUOpt$Fail["B physical data: invalid physical vertex"],SMUOpt$RejectTag]];
 trace=Re[Tr[#]]& /@ full;
 If[Min[trace]<=0,Throw[SMUOpt$Fail["B physical data: zero physical vertex"],SMUOpt$RejectTag]];
 w=Re[Tr[init["qnchoi"].#]]& /@ full;
 dw=Table[Re[Tr[init["dWnList"][[j]].full[[k]]]],{k,m},{j,t}];
 If[!VectorQ[w,SMUOpt$Finite]||Min[w]<0||!MatrixQ[dw,SMUOpt$Finite],
   Throw[SMUOpt$Fail["B physical data: nonreal/negative probability or derivative"],SMUOpt$RejectTag]];
 p=Which[n==1||str==="Para",paraQJ[n],str==="FO",QJ[n],str==="ICO",ArrayExpand[icQ[n]]];
 proj=mPj[p,init["allsys"],d];
 flat=Table[With[{z=Normal[proj[full[[k]]]]},Join[Flatten[Re[z]],Flatten[Im[z]]]],{k,m}];
 qcols=Transpose[flat];
 (* Direct full-space statistics must agree with reduced-space data. *)
 checkw=Table[Sum[infos[lam]["d"] Re[Tr[ctx["W"][lam].vb[[k]][lam]]],{lam,keys}],{k,m}];
 checkd=Table[Sum[infos[lam]["d"] Re[Tr[ctx["dW"][lam][[j]].vb[[k]][lam]]],{lam,keys}],{k,m},{j,t}];
 res=Max[Abs[Flatten[{w-checkw,dw-checkd}]]];
 If[!SMUOpt$Finite[res]||res>10^-9,Throw[SMUOpt$Fail["B full/reduced statistics disagree"],SMUOpt$RejectTag]];
 <|"W"->w,"dW"->dw,"QColumns"->qcols,"Trace"->trace,"Norm"->d^n,"G"->ctx["G"],"T"->t,"M"->m,
  "StatisticsResidual"->res,"Strategy"->str,"N"->n,
  "ExactCausalData"->FreeQ[{qcols,trace},_Real],"CausalSource"->"ReducedVertexReconstruction"|>],SMUOpt$RejectTag];

SMUOpt$BDataDiagnostics[data_Association] := Module[{q=data["QColumns"],rows,sv,scale},
 rows=Join[q,{data["Trace"]}];sv=SingularValueList[N[rows],Tolerance->0];
 scale=Max[Abs[#]]& /@ rows;
 <|"Strategy"->data["Strategy"],"N"->data["N"],"VertexCount"->data["M"],
  "W"->data["W"],"dW"->data["dW"],"Trace"->data["Trace"],
  "FullReducedStatisticsResidual"->data["StatisticsResidual"],"CausalSingularValues"->sv,
  "NonzeroCausalRowScales"->Select[scale,Rationalize[#,0]=!=0&]|>];

(* Fixed B primal in two equivalent representations.  Form=FullSDP retains C.
   Form=SOCP sets c=Tr(G C) and uses ||(2 L b,a-c)|| <= a+c, L^T L=G.
   v0.1.7 ScaleRows only DOWNscales rows with max coefficient >1. No
   amplification of tiny noise or rank truncation. Algebraic equivalence
   does not imply identical solver tolerance semantics. Check both residuals. *)
SMUOpt$BPrimalModel[data_Association,form_String:"SOCP",scaleRows_:False] := Catch[Module[
 {t=data["T"],m=data["M"],g=data["G"],w=data["W"],dw=data["dW"],a,b,c,sig,vars,
  eq,clean,ce,es,scales,cones,l,objective,j,k,used,formVars,solverEs,rs,qr,eqSolver},
 If[!MemberQ[{"FullSDP","SOCP"},form]||!TrueQ[SMUOpt$MinEig[g]>0],
   Throw[SMUOpt$Fail["B primal requires positive definite weight and valid form"],SMUOpt$RejectTag]];
 If[form==="FullSDP",sig=Table[SMUOpt$Herm[t+1,True],{m}];vars=Flatten[Lookup[sig,"Vars"]];
   sig=Normal /@ Lookup[sig,"M"];a=sig[[All,1,1]];b=sig[[All,1,2;;]];
   c=Tr[g.#[[2;;,2;;]]]& /@ sig;cones=SMUOpt$PSD /@ sig,
   a=Table[Unique["smuOptBa$"],{m}];b=Table[Unique["smuOptBb$"],{m},{t}];
   c=Table[Unique["smuOptBc$"],{m}];vars=Join[a,Flatten[b],c];sig=Missing["EliminatedC"];
   l=CholeskyDecomposition[N[g]];
   If[!MatrixQ[l,SMUOpt$Finite]||Norm[Transpose[l].l-g,"Frobenius"]>10^-10,
     Throw[SMUOpt$Fail["B primal weight factorization failed"],SMUOpt$RejectTag]];
   cones=Table[VectorGreaterEqual[{Join[2 l.b[[k]],{a[[k]]-c[[k]],a[[k]]+c[[k]]}],0},{"NormCone",t+2}],{k,m}]];
 eq=Join[Flatten[Transpose[b].dw-IdentityMatrix[t]],Transpose[b].w,
   {data["Trace"].a-data["Norm"]},data["QColumns"].a];
 (* Drop literal zero rows only, not tiny but nonzero coefficients. *)
 clean=SMUOpt$CanonicalObjective[#,vars]& /@ eq;
 If[MemberQ[clean,$Failed],Throw[SMUOpt$Fail["B primal equality is not real affine"],SMUOpt$RejectTag]];
 es=Select[clean,!TrueQ[#===0||#===0.]&];
 solverEs=es;
 If[TrueQ[Lookup[data,"ExactCausalData",False]],
   rs=SMUOpt$BRowSpace[data];If[!AssociationQ[rs]||TrueQ[rs["LiteralUnbiasedInfeasible"]],Throw[$Failed,SMUOpt$RejectTag]];
   qr=SMUOpt$BIndependentRows[rs];If[qr===$Failed,Throw[$Failed,SMUOpt$RejectTag]];
   eqSolver=Join[Flatten[Transpose[b].dw-IdentityMatrix[t]],Transpose[b].w,
     {data["Trace"].a-data["Norm"]},If[qr==={}, {},qr.a]];
   solverEs=SMUOpt$CanonicalObjective[#,vars]& /@ eqSolver;
   If[MemberQ[solverEs,$Failed],Throw[$Failed,SMUOpt$RejectTag]];
   solverEs=Select[solverEs,!TrueQ[#==0]&]];
 ce=SMUOpt$AffineEntries[{#},vars]& /@ solverEs;
 If[MemberQ[ce,$Failed],Throw[$Failed,SMUOpt$RejectTag]];
 scales=Map[Max[Prepend[Abs /@ Values[#],1]]&,ce];
 If[!AllTrue[scales,#>0&],Throw[SMUOpt$Fail["B primal zero equality row"],SMUOpt$RejectTag]];
 objective=SMUOpt$CanonicalObjective[w.c,vars];If[objective===$Failed,Throw[$Failed,SMUOpt$RejectTag]];
 <|"Vars"->vars,"Objective"->objective,"Cones"->cones,"A"->a,"B"->b,"C"->c,"Sigmas"->sig,
   "Equalities"->es,"SolverEqualities"->If[TrueQ[scaleRows],MapThread[Divide,{solverEs,scales}],solverEs],
   "Form"->form,"ScaleRows"->TrueQ[scaleRows],"Data"->data|>],SMUOpt$RejectTag];

(* SOCP -> PSD recovery. Use the least PSD covariance at fixed positive mass
   and first moment. If a numerical solver returned a tiny negative Schur
   complement, do not spread that negative slack into the covariance. The
   RECOVERED objective, original equations, cone residual and gap are checked
   with the same tolerance. This is numerical repair, not an exact certificate. *)
ClearAll[SMUOpt$RecoverSOCP];
SMUOpt$RecoverSOCP[av_List,bv_List,cv_List,g_,tol_] := Catch[Module[
 {t=Length[g],m=Length[av],sig={},a,b,c,base,delta,cc,k,changes={},cone={},massChange=0.,bChange=0.,l},
 If[Length[bv]=!=m||Length[cv]=!=m||!TrueQ[SMUOpt$MinEig[g]>0],Throw[$Failed,SMUOpt$RejectTag]];
 l=CholeskyDecomposition[N[g]];
 Do[a=av[[k]];b=bv[[k]];c=cv[[k]];
   AppendTo[cone,Max[0.,Norm[Join[2 l.b,{a-c}]]-(a+c)]];
   If[a<=0,
     If[Abs[a]>tol||Max[Abs[b]]>tol,Throw[SMUOpt$Fail["SOCP zero/negative mass with material first moment"],SMUOpt$RejectTag]];
     massChange=Max[massChange,Abs[a]];bChange=Max[bChange,Max[Abs[b]]];a=0.;b=ConstantArray[0.,t];base=ConstantArray[0.,{t,t}],
     base=Outer[Times,b,b]/a];
   delta=c-Tr[g.base];cc=base+(Max[0,delta]/t) Inverse[g];
   AppendTo[changes,Tr[g.cc]-c];
   AppendTo[sig,ArrayFlatten[{{{{a}},{b}},{Transpose[{b}],cc}}]],{k,m}];
 <|"Sigmas"->sig,"CostChanges"->changes,"MaxMassChange"->massChange,"MaxFirstMomentChange"->bChange,
   "OriginalConeViolation"->Max[Prepend[cone,0.]]|>],SMUOpt$RejectTag];

Options[SMUOpt$SolvePrimalB]={"Method"->"MOSEK","Tolerance"->10^-5};
SMUOpt$SolvePrimalB[model_Association,OptionsPattern[]] := Catch[Module[
 {vars=model["Vars"],obj=model["Objective"],eq=model["Equalities"],eqs=model["SolverEqualities"],
  data=model["Data"],method=OptionValue["Method"],tol=OptionValue["Tolerance"],form=model["Form"],
  cons,raw,rules,value,reportedDual,av,bv,cv,sig,g,t,m,k,err,solverErr,psd,recValue,res,secs,rec,check,coneErr=0.,start=AbsoluteTime[]},
 g=data["G"];t=data["T"];m=data["M"];
 cons=Join[model["Cones"],(#==0& /@ eqs)];
 Print["[SMUOpt] B_PRIMAL_MODEL ",<|"Form"->form,"ScaleRows"->model["ScaleRows"],
   "Variables"->Length[vars],"EqualityRows"->Length[eq],"MeasurementCones"->m|>];
 raw=If[form==="FullSDP",
   Check[SemidefiniteOptimization[obj,cons,vars,{"PrimalMinimumValue","PrimalMinimizerRules","DualMaximumValue"},Method->method,PerformanceGoal->"Quality"],$Failed],
   Check[SecondOrderConeOptimization[obj,cons,vars,{"PrimalMinimumValue","PrimalMinimizerRules","DualMaximumValue"},Method->method,PerformanceGoal->"Quality"],$Failed]];
 secs=AbsoluteTime[]-start;
 If[!ListQ[raw]||Length[raw]!=3||!SMUOpt$Finite[raw[[1]]]||!ListQ[raw[[2]]]||!SMUOpt$Finite[raw[[3]]],
   Print["[SMUOpt] B_PRIMAL_SOLVER_FAILURE ",<|"Form"->form,"ScaleRows"->model["ScaleRows"],"Head"->Head[raw],"Seconds"->secs,"Messages"->$MessageList|>];Throw[$Failed,SMUOpt$RejectTag]];
 rules=raw[[2]];value=N[obj/.rules];reportedDual=raw[[3]];
 av=N[model["A"]/.rules];bv=N[model["B"]/.rules];cv=N[model["C"]/.rules];
 If[!VectorQ[av,SMUOpt$Finite]||!MatrixQ[bv,SMUOpt$Finite]||!VectorQ[cv,SMUOpt$Finite],Throw[SMUOpt$Fail["B primal unresolved variables"],SMUOpt$RejectTag]];
 If[form==="FullSDP",sig=N[model["Sigmas"]/.rules];rec=Missing["NotSOCP"],
   rec=SMUOpt$RecoverSOCP[av,bv,cv,g,tol];If[!AssociationQ[rec],Throw[$Failed,SMUOpt$RejectTag]];
   sig=rec["Sigmas"];coneErr=rec["OriginalConeViolation"]];
 If[!AllTrue[sig,MatrixQ[#,SMUOpt$Finite]&],Throw[SMUOpt$Fail["B primal Sigma recovery not real numeric"],SMUOpt$RejectTag]];
 err=Max[Prepend[Abs[N[eq/.rules]],0.]];solverErr=Max[Prepend[Abs[N[eqs/.rules]],0.]];
 check=SMUOpt$BValidateSigmas[data,sig];If[!AssociationQ[check],Throw[$Failed,SMUOpt$RejectTag]];
 psd=check["MinSigmaEigenvalue"];recValue=check["RecoveredValue"];
 res=<|"Value"->recValue,"SolverObjective"->value,"ReportedDualValue"->reportedDual,"SolverGap"->(value-reportedDual),
   "RecoveredGap"->(recValue-reportedDual),"RecoveredValue"->recValue,"OriginalEqualityResidual"->err,
   "RecoveredEqualityResidual"->check["OriginalEqualityResidual"],"SolverEqualityResidual"->solverErr,
   "MinSigmaEigenvalue"->psd,"OriginalConeViolation"->coneErr,"Recovery"->If[AssociationQ[rec],KeyDrop[rec,{"Sigmas"}],rec],
   "Form"->form,"ScaleRows"->model["ScaleRows"],"Seconds"->secs,"VariableCount"->Length[vars]|>;
 Print["[SMUOpt] B_PRIMAL_RESULT ",res];
 If[!SMUOpt$Finite[value]||!SMUOpt$Finite[recValue]||!TrueQ[err<=tol&&solverErr<=tol&&
     check["OriginalEqualityResidual"]<=tol&&psd>=-tol&&coneErr<=tol&&
     Abs[value-recValue]<=tol&&Abs[value-raw[[1]]]<=tol&&Abs[value-reportedDual]<=tol&&Abs[recValue-reportedDual]<=tol],
   Throw[SMUOpt$Fail["B primal recovery or solver-reported gap failed"],SMUOpt$RejectTag]];
 Join[res,<|"Sigmas"->sig,"Masses"->sig[[All,1,1]],"Status"->"CheckedPrimalAndSolverReportedGapNotIndependentDualCertificate"|>]],SMUOpt$RejectTag];

(* A-to-B feasibility witness: solver multipliers include multiplicities;
   normalized B vertices must admit the original decomposition up to numeric
   error. Report discarded/altered mass and causal/mean/Jacobian residuals. *)
SMUOpt$BTransferWitness[ctx_Association,blocks_List,va_List,vb_List,data_Association] := Module[
 {keys=ctx["Keys"],infos=ctx["Infos"],m=Length[va],mass,sig,a,b,cc,recon,w,dw,err,ref},
 mass=Table[Sum[Re[Tr[blocks[[k,l]]]],{l,Length[keys]}],{k,m}];
 sig=MapThread[Times,{mass,va}];a=sig[[All,1,1]];b=sig[[All,1,2;;]];cc=Tr[ctx["G"].#[[2;;,2;;]]]& /@ sig;
 recon=Max[Flatten[Table[Norm[Normal[blocks[[k,l]]/infos[keys[[l]]]["d"]-mass[[k]] vb[[k]][keys[[l]]]],"Frobenius"],{k,m},{l,Length[keys]}]]];
 w=data["W"];dw=data["dW"];
 <|"Mass"->mass,"MaxPhysicalReconstructionResidual"->recon,"CausalResidual"->Max[Abs[data["QColumns"].a]],
  "TraceResidual"->Abs[data["Trace"].a-data["Norm"]],"MeanResidual"->Max[Abs[Transpose[b].w]],
  "JacobianResidual"->Max[Abs[Flatten[Transpose[b].dw-IdentityMatrix[ctx["T"]]]]],"AFromBVertexWitnessValue"->w.cc|>];

(* A second, much smaller B dual: restrict the causal multiplier to the
   row space seen by the fixed physical vertices. RowReduce is exact on
   Rationalize[...,0] of the *literal numerical coefficients*. No numerical
   rank cutoff. This also detects rounding-induced infeasibility: if trace
   belongs to the row space of Q, Q.a=0 implies trace.a=0, not d^N.
   It is NOT a statement about the intended unrounded input model. *)
ClearAll[SMUOpt$BRowSpace,SMUOpt$BRowSpaceDualModel];
SMUOpt$BRowSpace[data_Association] := Module[{q,tr,rr,r,aug,ns,support,drank,source},
 q=Rationalize[data["QColumns"],0];tr=Rationalize[data["Trace"],0];
 If[!MatrixQ[q,MatchQ[#,_Integer|_Rational]&]||!VectorQ[tr,MatchQ[#,_Integer|_Rational]&],Return[$Failed]];
 rr=Select[RowReduce[q],!AllTrue[#,SameQ[#,0]&]&];r=Length[rr];
 aug=If[rr==={},If[AllTrue[tr,#==0&],0,1],MatrixRank[Append[rr,tr]]];ns=If[rr==={},IdentityMatrix[data["M"]],NullSpace[rr]];
 support=Select[Range[data["M"]],Function[k,AnyTrue[ns,Function[v,v[[k]]!=0]]]];
 drank=If[support==={},0,MatrixRank[Rationalize[data["dW"][[support]],0]]];
 source=TrueQ[Lookup[data,"ExactCausalData",False]]&&FreeQ[{data["QColumns"],data["Trace"]},_Real];
 <|"Rows"->rr,"ExactRationalizedRank"->r,"TraceAugmentedRank"->aug,
   "ExactRationalizedCausalInfeasible"->(r==aug),"CausalSupport"->support,
   "DerivativeRankOnCausalSupport"->drank,"LiteralUnbiasedInfeasible"->(drank<data["T"]||r==aug),
   "ExactCausalSource"->source,"VertexCount"->data["M"]|>];
SMUOpt$BRowSpaceDualModel[data_Association] := Module[
 {rs=SMUOpt$BRowSpace[data],t=data["T"],m=data["M"],g=data["G"],w=data["W"],dw=data["dW"],rows,
  r,y,mu,h,b,a,off,mats,vars,k},
 If[!AssociationQ[rs],Return[SMUOpt$Fail["B row-space exact reduction failed"]]];
 If[!TrueQ[rs["ExactCausalSource"]],Return[SMUOpt$Fail["B row-space solver requires exact causal source; literal rationalization is diagnostic only"]]];
 Print["[SMUOpt] B_ROWSPACE ",KeyDrop[rs,{"Rows"}]];
 If[TrueQ[rs["LiteralUnbiasedInfeasible"]],
   Return[SMUOpt$Fail["exact causal support cannot normalize or estimate all parameters"]]];
 rows=SMUOpt$BIndependentRows[rs];If[rows===$Failed,Return[$Failed]];r=Length[rows];
 y=Table[Unique["smuOptBQ$"],{r}];mu=Unique["smuOptBMu$"];h=Table[Unique["smuOptBH$"],{t},{t}];
 b=Table[Unique["smuOptBMean$"],{t}];vars=Join[Flatten[h],b,{mu},y];
 mats=Table[a=mu data["Trace"][[k]]+If[r==0,0,y.rows[[All,k]]];off=(h.dw[[k]]+b w[[k]])/2;
   SparseArray[ArrayFlatten[{{{{a}},{off}},{Transpose[{off}],w[[k]] g}}]],{k,m}];
 <|"Matrices"->mats,"Vars"->vars,"Objective"->Tr[h]+mu data["Norm"],"Side"->"B-RowSpace",
   "MeasurementCount"->m,"VertexCount"->m,"ExactRationalizedRank"->r|>];


(* v0.1.7: Exact causal-data provenance, Fisher reduction and feasible transfer.
   Numerical data are NEVER silently rationalized/truncated into a new problem.
   Exact source rows may be reparameterized without dropping any rank.
   This module is still experimental; legacy production entry points unchanged. *)
ClearAll[SMUOpt$BIndependentRows,SMUOpt$BExactProject,SMUOpt$BExactFullData,
 SMUOpt$BValidateSigmas,SMUOpt$SolveFisherB,SMUOpt$BCompleteN1,SMUOpt$ExactPD];
SMUOpt$BIndependentRows[rs_Association] := Catch[Module[{rows=rs["Rows"],out,sv,orth={},r,v},
 If[!TrueQ[rs["ExactCausalSource"]],Return[$Failed]];
 If[rows==={},Return[{}]];
 (* Normalize by exact arithmetic first. Exact Gram-Schmidt uses every row;
    the numerical singular-value check rejects, rather than truncates, rank. *)
 rows=(#/Max[Abs[#]]& /@ rows);
 Do[v=r-Total[Prepend[((r.#)/ (#.#)) #& /@ orth,ConstantArray[0,Length[r]]]];
   If[v.v===0,Throw[$Failed,SMUOpt$RejectTag]];AppendTo[orth,v],{r,rows}];
 out=N[(#/Sqrt[#.#]& /@ orth),40];sv=SingularValueList[N[out],Tolerance->0];
 If[Length[sv]=!=Length[rows]||Min[sv]<1/2,Return[SMUOpt$Fail["exact row basis not numerically independent"]]];
 N[out]],SMUOpt$RejectTag];

(* Independent qubit Pauli projector; exact coefficients, interleaved I/O.
   Applicable to N1 all strategies and N2 Para/FO/ICO. No Schur reconstruction. *)
SMUOpt$BExactProject[x_,n_Integer,str_String] := Module[{p,labels,local,tuples,keep,last,mat,dim=4^n},
 If[!MemberQ[{1,2},n]||!(n==1||MemberQ[{"Para","FO","ICO"},str])||
    Dimensions[x]=!={dim,dim}||!FreeQ[Normal[x],_Real],Return[$Failed]];
 If[n==1,Return[Normal[x]-KroneckerProduct[SMUOpt$TraceLast[Normal[x],2]/2,IdentityMatrix[2]]]];
 p=Join[{IdentityMatrix[2]},PauliMatrix /@ Range[3]];labels=Tuples[Range[4],2];
 local=(KroneckerProduct[p[[#[[1]]]],p[[#[[2]]]]]& /@ labels);
 keep[z_] := Switch[str,
  "Para",!AllTrue[z,Function[k,labels[[k,2]]==1]],
  "FO",last=Select[z,#!=1&];Length[last]>0&&labels[[Last[last],2]]!=1,
  "ICO",!AllTrue[z,#==1&]&&AllTrue[z,Function[k,k==1||labels[[k,2]]!=1]],_,False];
 tuples=Select[Tuples[Range[16],n],keep];
 Total[Table[mat=KroneckerProduct@@local[[z]];Tr[mat.Normal[x]] mat/dim,{z,tuples}]]];

(* Exact rational Hermitian LDL^T/LDL^dagger positivity test, no
   machine eigenvalue cutoff. Only used for small verification vertices. *)
SMUOpt$ExactPD[x_] := Catch[Module[{a=Normal[x],d,p,k,v},
 d=Length[a];If[Dimensions[a]=!={d,d}||!MatrixQ[a,NumberQ]||!FreeQ[a,_Real]||a=!=ConjugateTranspose[a],Throw[False,SMUOpt$RejectTag]];
 Do[p=a[[k,k]];If[!TrueQ[p>0],Throw[False,SMUOpt$RejectTag]];
   If[k<d,v=a[[k+1;;d,k]];a[[k+1;;d,k+1;;d]]=a[[k+1;;d,k+1;;d]]-Outer[Times,v,Conjugate[v]]/p],{k,d}];True],SMUOpt$RejectTag];

SMUOpt$BExactFullData[ctx_Association,full_List,w_,dw_List] := Catch[Module[
 {n=ctx["N"],str=ctx["Strategy"],t=ctx["T"],dim,m,wn,dwn,proj,tr,ww,dd,qq},
 dim=4^n;m=Length[full];
 If[m<1||!MemberQ[{1,2},n]||!(n==1||MemberQ[{"Para","FO","ICO"},str])||Length[dw]!=t||
   !AllTrue[full,Function[x,Dimensions[x]==={dim,dim}&&FreeQ[Normal[x],_Real]&&
     SameQ[Normal[x],ConjugateTranspose[Normal[x]]]&&TrueQ[SMUOpt$ExactPD[Normal[x]]]]],
   Throw[SMUOpt$Fail["exact full B data require exact positive definite vertices (small qubit models)"],SMUOpt$RejectTag]];
 wn=If[n==1,w,KroneckerProduct[w,w]];
 dwn=If[n==1,dw,Table[KroneckerProduct[dw[[j]],w]+KroneckerProduct[w,dw[[j]]],{j,t}]];
 tr=Re[Tr[#]]& /@ full;ww=Re[Tr[wn.#]]& /@ full;
 dd=Table[Re[Tr[dwn[[j]].full[[k]]]],{k,m},{j,t}];
 proj=SMUOpt$BExactProject[#,n,str]& /@ full;
 If[MemberQ[proj,$Failed]||Min[tr]<=0||Min[ww]<=0,Throw[$Failed,SMUOpt$RejectTag]];
 qq=Transpose[(Join[Flatten[Re[#]],Flatten[Im[#]]]& /@ proj)];
 <|"W"->ww,"dW"->dd,"QColumns"->qq,"Trace"->tr,"Norm"->2^n,"G"->ctx["G"],"T"->t,"M"->m,
  "StatisticsResidual"->0,"Strategy"->str,"N"->n,"ExactCausalData"->True,
  "CausalSource"->"ExactFullVerticesAndPauliProjector"|>],SMUOpt$RejectTag];

(* Check recovered sigma in ORIGINAL coefficient data, not only a reduced
   row space or solver objective. Numerical validation, not a rigorous bound. *)
SMUOpt$BValidateSigmas[data_Association,sig_List] := Module[{a,b,c,err,psd,obj,t=data["T"],m=data["M"],g=data["G"]},
 If[Length[sig]=!=m||!AllTrue[sig,Dimensions[#]==={t+1,t+1}&&MatrixQ[#,SMUOpt$Finite]&],Return[$Failed]];
 a=sig[[All,1,1]];b=sig[[All,1,2;;]];c=Tr[g.#[[2;;,2;;]]]& /@ sig;
 err=Max[Abs[Flatten[N[{data["QColumns"].a,data["Trace"].a-data["Norm"],Transpose[b].data["W"],Transpose[b].data["dW"]-IdentityMatrix[t]}]]]];
 psd=Min[SMUOpt$MinEig /@ sig];obj=N[data["W"].c];
 <|"OriginalEqualityResidual"->err,"MinSigmaEigenvalue"->psd,"RecoveredValue"->obj|>];

(* For fixed a, minimize over b_k with B^T Z=[0,I]. The weighted least
   squares solution is b_k=(a_k/w_k) z_k^T J^+ E^T. Schur complement gives
   an exact epigraph even on the range of singular J. This implementation
   requires nonsingular J for recovery; otherwise rejects (no regularization).
   No positivity floor imposed on a or spectral truncation. *)
Options[SMUOpt$SolveFisherB]={"Method"->"MOSEK","Tolerance"->10^-5,"Centering"->"Augmented"};
SMUOpt$SolveFisherB[data_Association,OptionsPattern[]] := Catch[Module[
 {t=data["T"],m=data["M"],w=data["W"],dw=data["dW"],g=data["G"],a,c,vars,z,e,jmat,mat,eq,q,rs,
  obj,canon,cons,raw,rules,av,jnum,sol,bv,sig,k,cc,check,value,reportedDual,method=OptionValue["Method"],
  tol=OptionValue["Tolerance"],start=AbsoluteTime[],minj,
  center=OptionValue["Centering"],centered=False,proof=False,originalRows,statEq,measure},
 If[!VectorQ[w,SMUOpt$Finite]||Min[w]<=0||!TrueQ[SMUOpt$MinEig[g]>0],
   Throw[SMUOpt$Fail["Fisher B requires positive w and G"],SMUOpt$RejectTag]];
 q=data["QColumns"];
 If[!MemberQ[{"Augmented","Auto","Exact"},center],Throw[SMUOpt$Fail["invalid Fisher centering option"],SMUOpt$RejectTag]];
 a=Table[Unique["smuOptFA$"],{m}];
 If[center=!="Augmented"&&TrueQ[Lookup[data,"ExactCausalData",False]],
   originalRows=Join[{data["Trace"].a-data["Norm"]},If[q==={}, {},q.a]];
   statEq=Join[{w.a-1},Transpose[dw].a];
   proof=SMUOpt$ExactAffineImplies[originalRows,statEq,a]];
 If[center==="Exact"&&!TrueQ[proof],Throw[SMUOpt$Fail["Fisher centering not exactly implied by original causal rows"],SMUOpt$RejectTag]];
 centered=TrueQ[proof];
 If[TrueQ[Lookup[data,"ExactCausalData",False]],
   rs=SMUOpt$BRowSpace[data];If[!AssociationQ[rs]||TrueQ[rs["LiteralUnbiasedInfeasible"]],Throw[$Failed,SMUOpt$RejectTag]];
   q=SMUOpt$BIndependentRows[rs];If[q===$Failed,Throw[$Failed,SMUOpt$RejectTag]]];
 c=SMUOpt$Herm[t,True];vars=Join[a,c["Vars"]];c=Normal[c["M"]];
 measure=SMUOpt$FisherMeasurement[a,c,w,dw,centered];z=measure["Z"];e=measure["E"];jmat=measure["J"];mat=measure["Matrix"];
 canon=SMUOpt$CanonicalLMI[mat,vars];
 obj=SMUOpt$CanonicalObjective[Tr[g.c],vars];If[canon===$Failed||obj===$Failed,Throw[$Failed,SMUOpt$RejectTag]];
 eq=Join[{data["Trace"].a-data["Norm"]},If[q==={}, {},q.a]];
 eq=SMUOpt$CanonicalObjective[#,vars]& /@ eq;If[MemberQ[eq,$Failed],Throw[$Failed,SMUOpt$RejectTag]];
 cons=Join[{SMUOpt$PSD[canon["Matrix"]]},(#>=0& /@ a),(#==0& /@ Select[eq,!TrueQ[#==0]&])];
 Print["FISHER_B_MODEL ",<|"Variables"->Length[vars],"PSDdim"->Length[mat],"Centered"->centered,"ExactCenteringProof"->proof,
  "CausalRows"->Length[q],"ExactCausalSource"->Lookup[data,"ExactCausalData",False]|>];
 raw=Check[SemidefiniteOptimization[obj,cons,vars,{"PrimalMinimumValue","PrimalMinimizerRules","DualMaximumValue"},Method->method,PerformanceGoal->"Quality"],$Failed];
 If[!ListQ[raw]||Length[raw]!=3||!SMUOpt$Finite[raw[[1]]]||!ListQ[raw[[2]]]||!SMUOpt$Finite[raw[[3]]],
   Throw[SMUOpt$Fail["Fisher B solver failed"],SMUOpt$RejectTag]];
 rules=raw[[2]];av=N[a/.rules];jnum=N[jmat/.rules];minj=SMUOpt$MinEig[jnum];
 If[!VectorQ[av,SMUOpt$Finite]||!TrueQ[minj>10^-12 Max[1,Norm[jnum,"Frobenius"]]],
   Throw[SMUOpt$Fail["Fisher recovery requires nonsingular information matrix; use unscaled SOCP"],SMUOpt$RejectTag]];
 sol=LinearSolve[jnum,Transpose[e]];bv=Table[(av[[k]]/w[[k]]) z[[k]].sol,{k,m}];
 sig=Table[cc=If[TrueQ[av[[k]]==0],ConstantArray[0.,{t,t}],Outer[Times,bv[[k]],bv[[k]]]/av[[k]]];
   ArrayFlatten[{{{{av[[k]]}},{bv[[k]]}},{Transpose[{bv[[k]]}],cc}}],{k,m}];
 check=SMUOpt$BValidateSigmas[data,sig];value=N[obj/.rules];reportedDual=raw[[3]];
 If[AssociationQ[check]&&centered,
   check=Join[check,<|"StatisticNormalizationResidual"->Max[Abs[Join[{w.av-1},Transpose[dw].av]]]|>];
   If[!TrueQ[check["StatisticNormalizationResidual"]<=tol],Throw[SMUOpt$Fail["centered Fisher original statistics violated"],SMUOpt$RejectTag]]];
 Print["FISHER_B_RESULT ",<|"Value"->value,"ReportedDualValue"->reportedDual,"Check"->check,"MinJ"->minj,"Masses"->av|>];
 If[!AssociationQ[check]||!SMUOpt$Finite[value]||!TrueQ[check["OriginalEqualityResidual"]<=tol&&check["MinSigmaEigenvalue"]>=-tol&&
    Abs[value-check["RecoveredValue"]]<=tol&&Abs[value-raw[[1]]]<=tol&&Abs[value-reportedDual]<=tol&&
    SMUOpt$MinEig[SMUOpt$ReplaceMatrix[mat,rules]]>=-tol],Throw[SMUOpt$Fail["Fisher recovery or solver gap rejected"],SMUOpt$RejectTag]];
 Join[check,<|"Value"->value,"ReportedDualValue"->reportedDual,"SolverGap"->(value-reportedDual),
  "Sigmas"->sig,"Masses"->av,"VariableCount"->Length[vars],"Seconds"->(AbsoluteTime[]-start),
  "Centered"->centered,"PSDdim"->Length[mat],
  "Status"->"CheckedFisherPrimalAndSolverReportedGapNotIndependentDualCertificate"|>]],SMUOpt$RejectTag];

(* Explicitly DIFFERENT polytope: exact causal completion of approximate
   N1 physical vertices and numerical masses. No old vertex/constraint is
   silently overwritten. Repair PSD by a reported tiny identity shift, make
   positive weights, and add one compensating PD vertex. The resulting exact
   causal witness can be reused to start a fresh fixed-polytope B problem. *)
SMUOpt$BCompleteN1[full_List,masses_List] := Catch[Module[
 {m=Length[full],verts={},r,delta,shifts={},a,total,q,eps=1/10^6,bal,bt,weights,all,res,tries=0},
 If[m<1||Length[masses]!=m||!VectorQ[masses,SMUOpt$Finite]||
    !AllTrue[full,Dimensions[#]==={4,4}&&MatrixQ[#,NumberQ]&],Throw[$Failed,SMUOpt$RejectTag]];
 Do[r=Rationalize[Normal[SMUOpt$HermPart[x]],0];r=(r+ConjugateTranspose[r])/2;delta=0;
   While[!TrueQ[SMUOpt$ExactPD[r+delta IdentityMatrix[4]]]&&delta<=1/10^3,
    delta=If[delta==0,1/10^12,10delta]];
   If[delta>1/10^3,Throw[SMUOpt$Fail["completion PSD correction too large"],SMUOpt$RejectTag]];
   r=r+delta IdentityMatrix[4];AppendTo[shifts,delta];AppendTo[verts,r/Tr[r]],{x,full}];
 a=Rationalize[Max[#,10^-10]& /@ masses,0];a=2 a/Total[a];total=Total[MapThread[Times,{a,verts}]];
 q=SMUOpt$BExactProject[total,1,"Para"];
 (* Tr[q]=0. A normalized causal base is (1-eps)total+bal,
    bal=eps I/2-(1-eps)q. All arithmetic is exact. *)
 bal=eps IdentityMatrix[4]/2-(1-eps)q;
 While[!TrueQ[SMUOpt$ExactPD[bal]]&&eps<1/10,eps=10eps;bal=eps IdentityMatrix[4]/2-(1-eps)q;tries++];
 If[!TrueQ[SMUOpt$ExactPD[bal]],Throw[SMUOpt$Fail["completion anchor not positive"],SMUOpt$RejectTag]];
 bt=Tr[bal];weights=Append[(1-eps)a,bt];all=Append[verts,bal/bt];res=Total[MapThread[Times,{weights,all}]];
 If[Tr[res]=!=2||SMUOpt$BExactProject[res,1,"Para"]=!=ConstantArray[0,{4,4}]||Min[weights]<=0,
   Throw[SMUOpt$Fail["exact completion witness check failed"],SMUOpt$RejectTag]];
 <|"Vertices"->all,"Masses"->weights,"AnchorMix"->eps,"PSDShifts"->shifts,"VertexCount"->Length[all],
  "Status"->"NewExactCausallyFeasiblePolytopeNotOriginalFixedSet"|>],SMUOpt$RejectTag];

(* v0.1.8 N=2 Sup/QCQC fixed physical polytope, independent causal comb.
   At N=2 Sup=QCQC. For a swap-invariant X=sum a_k tau_k, causal feasibility
   is exactly X=(Y+S Y S^dagger)/2 with Y=A_{I1 O1 I2} tensor I_{O2},
   A>=0, Tr_I2 A=rho tensor I_O1, Tr rho=1. Eliminate rho by partial trace.
   Unlike projector B, this keeps a PSD causal witness. It is not a row-space
   reduction and must never use the N1/Q-projector approximation. *)
ClearAll[SMUOpt$N2Swap,SMUOpt$N2CombExpressions,SMUOpt$N2CombData,
 SMUOpt$N2CombBModel,SMUOpt$SolveN2CombB];
SMUOpt$N2Swap[] := SparseArray[Flatten[Table[{4 (j-1)+i,4 (i-1)+j}->1,{i,4},{j,4}],1],{16,16}];
SMUOpt$N2CombExpressions[a_] := Module[{s=SMUOpt$N2Swap[],y,tt,rho},
 y=KroneckerProduct[Normal[a],IdentityMatrix[2]];
 tt=SMUOpt$TraceLast[Normal[a],2];rho=SMUOpt$TraceLast[tt,2]/2;
 <|"Twirl"->(y+s.y.Transpose[s])/2,"MarginalResidual"->tt-KroneckerProduct[rho,IdentityMatrix[2]],
  "Rho"->rho,"TraceResidual"->Tr[rho]-1|>];

(* Full vertices in actual interleaved coordinates. No exact-source claim
   if any are floating. All vertices must commute with slot swap; reject,
   not silently twirl, a materially nonsymmetric input. *)
SMUOpt$N2CombData[ctx_Association,full_List] := Catch[Module[
 {w=ctx["InputW"],dw=ctx["InputDW"],t=ctx["T"],g=ctx["G"],wn,dwn,s=SMUOpt$N2Swap[],tr,ww,dd,m=Length[full],r},
 If[ctx["N"]=!=2||!MemberQ[{"Sup","QCQC"},ctx["Strategy"]]||Dimensions[w]=!={4,4}||m<1,
   Throw[SMUOpt$Fail["N2 comb data only supports Sup/QCQC qubit N2"],SMUOpt$RejectTag]];
 If[!AllTrue[full,Function[v,Dimensions[v]==={16,16}&&MatrixQ[v,NumberQ]&&
   Norm[N[v-ConjugateTranspose[v]],"Frobenius"]<=10^-8&&SMUOpt$MinEig[v]>=-10^-8&&
   Norm[N[v-s.v.Transpose[s]],"Frobenius"]<=10^-8]],
   Throw[SMUOpt$Fail["N2 comb invalid or non-swap-invariant physical vertex"],SMUOpt$RejectTag]];
 wn=KroneckerProduct[w,w];dwn=Table[KroneckerProduct[dw[[j]],w]+KroneckerProduct[w,dw[[j]]],{j,t}];
 tr=Re[Tr[#]]& /@ full;ww=Re[Tr[wn.#]]& /@ full;
 dd=Table[Re[Tr[dwn[[j]].full[[k]]]],{k,m},{j,t}];
 If[!VectorQ[ww,SMUOpt$Finite]||Min[ww]<=0||Min[tr]<=0||!MatrixQ[dd,SMUOpt$Finite],
   Throw[SMUOpt$Fail["N2 comb requires positive probabilities and vertex traces"],SMUOpt$RejectTag]];
 <|"FullVertices"->full,"W"->ww,"dW"->dd,"Trace"->tr,"Norm"->4,"G"->g,"T"->t,"M"->m,
   "Strategy"->ctx["Strategy"],"N"->2,"ExactVertices"->FreeQ[full,_Real],"CausalType"->"TwirlCombN2"|>],SMUOpt$RejectTag];

(* Exact affine row reduction including RHS. Never promote machine
   coefficients to exact numbers. Preserve original rows for final checks. *)
ClearAll[SMUOpt$ExactAffineRows];
SMUOpt$ExactAffineRows[eq_List,vars_List] := Module[{ca,aug,rr,r,n=Length[vars]},
 If[eq==={},Return[<|"Rows"->{},"Reduced"->True|>]];
 If[!FreeQ[eq,_Real],Return[<|"Rows"->eq,"Reduced"->False|>]];
 ca=Check[CoefficientArrays[eq,vars],$Failed];If[!ListQ[ca]||!MemberQ[{1,2},Length[ca]],Return[$Failed]];
 aug=Join[If[Length[ca]===2,Normal[ca[[2]]],ConstantArray[0,{Length[eq],n}]],Transpose[{Normal[ca[[1]]]}],2];
 If[!MatrixQ[aug,MatchQ[#,_Integer|_Rational]&],Return[<|"Rows"->eq,"Reduced"->False|>]];
 rr=Select[RowReduce[aug],!AllTrue[#,SameQ[#,0]&]&];
 If[AnyTrue[rr,AllTrue[Most[#],SameQ[#,0]&]&&Last[#]=!=0&],Return[SMUOpt$Fail["exact affine constraints inconsistent"]]];
 <|"Rows"->(Most[#].vars+Last[#]& /@ rr),"Reduced"->True|>];

SMUOpt$N2CombBModel[data_Association,form_String:"Fisher"] := Catch[Module[
 {t=data["T"],m=data["M"],g=data["G"],w=data["W"],dw=data["dW"],full=data["FullVertices"],
  a,b,c,sig,vars,measure,obj,z,e,jmat,ca,caM,comb,x,rawEq,eq,canon,cones,real,rowData,solverEq,
  fisher,centered=(form==="CenteredFisher")},
 If[data["CausalType"]=!="TwirlCombN2"||!MemberQ[{"FullSDP","Fisher","CenteredFisher"},form]||!TrueQ[SMUOpt$MinEig[g]>0]||Min[w]<=0,
   Throw[$Failed,SMUOpt$RejectTag]];
 If[form==="FullSDP",sig=Table[SMUOpt$Herm[t+1,True],{m}];vars=Flatten[Lookup[sig,"Vars"]];
   sig=Normal /@ Lookup[sig,"M"];a=sig[[All,1,1]];b=sig[[All,1,2;;]];
   obj=w.(Tr[g.#[[2;;,2;;]]]& /@ sig);measure=sig;
   rawEq=Join[Flatten[Transpose[b].dw-IdentityMatrix[t]],Transpose[b].w],
   a=Table[Unique["smuOptCFa$"],{m}];c=SMUOpt$Herm[t,True];vars=Join[a,c["Vars"]];c=Normal[c["M"]];
   fisher=SMUOpt$FisherMeasurement[a,c,w,dw,centered];z=fisher["Z"];e=fisher["E"];jmat=fisher["J"];
   measure={fisher["Matrix"]};obj=Tr[g.c];sig=Missing["Eliminated"];rawEq={}];
 (* Real witness is valid only for exactly real physical vertices: average
    any witness with its entrywise conjugate, independent of W,dW. *)
 real=AllTrue[full,TrueQ[Rationalize[Max[Abs[Flatten[Im[Normal[#]]]]],0]===0]&];
 ca=SMUOpt$Herm[8,real];caM=Normal[ca["M"]];vars=Join[vars,ca["Vars"]];comb=SMUOpt$N2CombExpressions[caM];
 x=Total[MapThread[Times,{a,full}]]-comb["Twirl"];
 rawEq=Join[rawEq,{data["Trace"].a-4},Flatten[ComplexExpand[Re[x]]],Flatten[ComplexExpand[Im[x]]],
  Flatten[ComplexExpand[Re[comb["MarginalResidual"]]]],Flatten[ComplexExpand[Im[comb["MarginalResidual"]]]],
  {ComplexExpand[Re[comb["TraceResidual"]]]}];
 eq=SMUOpt$CanonicalObjective[#,vars]& /@ rawEq;
 If[MemberQ[eq,$Failed],Throw[SMUOpt$Fail["N2 comb nonaffine/complex equality"],SMUOpt$RejectTag]];
 eq=DeleteDuplicates[Select[eq,!TrueQ[#==0]&]];
 If[centered&&(!TrueQ[data["ExactVertices"]]||!SMUOpt$ExactAffineImplies[eq,Join[{w.a-1},Transpose[dw].a],vars]),
   Throw[SMUOpt$Fail["centered comb Fisher statistics not exactly entailed"],SMUOpt$RejectTag]];
 rowData=SMUOpt$ExactAffineRows[eq,vars];If[!AssociationQ[rowData],Throw[$Failed,SMUOpt$RejectTag]];solverEq=rowData["Rows"];
 canon=SMUOpt$CanonicalLMI[#,vars]& /@ Append[measure,caM];
 obj=SMUOpt$CanonicalObjective[obj,vars];If[MemberQ[canon,$Failed]||obj===$Failed,Throw[$Failed,SMUOpt$RejectTag]];
 (* Explicit real embedding of the causal PSD cone where necessary. *)
 cones=SMUOpt$PSD[If[TrueQ[#["IsComplex"]],ArrayFlatten[{{#["RealPart"],-#["ImagPart"]},{#["ImagPart"],#["RealPart"]}}],#["Matrix"]]]& /@ canon;
 <|"Vars"->vars,"Objective"->obj,"Cons"->Join[cones,(#==0& /@ solverEq),If[form=!="FullSDP",(#>=0& /@ a),{}]],
  "Equalities"->eq,"SolverEqualities"->solverEq,"ExactAffineReduction"->rowData["Reduced"],"Measure"->measure,"CausalA"->caM,"A"->a,"Sigmas"->sig,"Data"->data,"Form"->form,
  "J"->If[form=!="FullSDP",jmat,Missing["NotFisher"]],
  "Z"->If[form=!="FullSDP",z,Missing["NotFisher"]],"E"->If[form=!="FullSDP",e,Missing["NotFisher"]],
  "Centered"->centered,"RealWitness"->real|>],SMUOpt$RejectTag];

Options[SMUOpt$SolveN2CombB]={"Method"->"MOSEK","Tolerance"->10^-5};
SMUOpt$SolveN2CombB[model_Association,OptionsPattern[]] := Catch[Module[
 {data=model["Data"],t,m,w,dw,g,method=OptionValue["Method"],tol=OptionValue["Tolerance"],
  raw,rules,av,sig,j,z,e,sol,b,k,c,aa,comb,x,causalErr,minA,stats,eqerr,psd,obj,recValue,dual,measureMin,check,
  start=AbsoluteTime[],normStats=0},
 t=data["T"];m=data["M"];w=data["W"];dw=data["dW"];g=data["G"];
 Print["N2_COMB_B_MODEL ",<|"Form"->model["Form"],"Variables"->Length[model["Vars"]],
  "RealWitness"->model["RealWitness"],"EqualityRows"->Length[model["Equalities"]],"SolverEqualityRows"->Length[model["SolverEqualities"]],"ExactAffineReduction"->model["ExactAffineReduction"],"MeasurementPSD"->(Length /@ model["Measure"]),"CausalPSD"->8|>];
 raw=Check[SemidefiniteOptimization[model["Objective"],model["Cons"],model["Vars"],
  {"PrimalMinimumValue","PrimalMinimizerRules","DualMaximumValue"},Method->method,PerformanceGoal->"Quality"],$Failed];
 If[!ListQ[raw]||Length[raw]=!=3||!SMUOpt$Finite[raw[[1]]]||!ListQ[raw[[2]]]||!SMUOpt$Finite[raw[[3]]],
   Throw[SMUOpt$Fail["N2 comb B solver failed"],SMUOpt$RejectTag]];
 rules=raw[[2]];av=N[model["A"]/.rules];aa=N[SMUOpt$ReplaceMatrix[model["CausalA"],rules]];
 If[!VectorQ[av,SMUOpt$Finite]||!MatrixQ[aa,NumberQ],Throw[$Failed,SMUOpt$RejectTag]];
 If[model["Form"]==="FullSDP",sig=N[model["Sigmas"]/.rules],
   j=N[model["J"]/.rules];If[!TrueQ[SMUOpt$MinEig[j]>10^-12 Max[1,Norm[j,"Frobenius"]]],
     Throw[SMUOpt$Fail["N2 comb Fisher information singular; use independent FullSDP"],SMUOpt$RejectTag]];
   z=model["Z"];e=model["E"];sol=LinearSolve[j,Transpose[e]];
   b=Table[(av[[k]]/w[[k]]) z[[k]].sol,{k,m}];
   sig=Table[c=If[TrueQ[av[[k]]==0],ConstantArray[0.,{t,t}],Outer[Times,b[[k]],b[[k]]]/av[[k]]];
     ArrayFlatten[{{{{av[[k]]}},{b[[k]]}},{Transpose[{b[[k]]}],c}}],{k,m}]];
 If[!AllTrue[sig,MatrixQ[#,SMUOpt$Finite]&],Throw[$Failed,SMUOpt$RejectTag]];
 (* Check the original physical witness, NOT only the canonicalized model. *)
 comb=SMUOpt$N2CombExpressions[aa];x=Total[MapThread[Times,{sig[[All,1,1]],data["FullVertices"]}]];
 causalErr=Max[Abs[Flatten[{x-comb["Twirl"],comb["MarginalResidual"],comb["TraceResidual"],data["Trace"].sig[[All,1,1]]-4}]]];
 minA=SMUOpt$MinEig[aa];b=sig[[All,1,2;;]];
 stats=Max[Abs[Flatten[{Transpose[b].w,Transpose[b].dw-IdentityMatrix[t]}]]];
 If[TrueQ[model["Centered"]],normStats=Max[Abs[Join[{w.sig[[All,1,1]]-1},Transpose[dw].sig[[All,1,1]]]]]];
 eqerr=Max[Prepend[Abs[N[model["Equalities"]/.rules]],0.]];
 psd=Min[SMUOpt$MinEig /@ sig];measureMin=Min[SMUOpt$MinEig[SMUOpt$ReplaceMatrix[#,rules]]& /@ model["Measure"]];
 obj=N[model["Objective"]/.rules];recValue=w.(Tr[g.#[[2;;,2;;]]]& /@ sig);dual=raw[[3]];
 check=<|"Value"->recValue,"SolverObjective"->obj,"ReportedDualValue"->dual,"Gap"->recValue-dual,
  "CausalResidual"->causalErr,"MinCausalEigenvalue"->minA,"StatisticsResidual"->stats,"SolverEqualityResidual"->eqerr,
  "MinSigmaEigenvalue"->psd,"MinMeasurementEigenvalue"->measureMin,"VariableCount"->Length[model["Vars"]],"Form"->model["Form"],
  "Centered"->model["Centered"],"MeasurementPSD"->(Length /@ model["Measure"]),"StatisticNormalizationResidual"->normStats|>;
 Print["N2_COMB_B_RESULT ",check];
 If[!TrueQ[Max[causalErr,stats,eqerr,normStats,Abs[obj-recValue],Abs[obj-raw[[1]]],Abs[obj-dual],Abs[recValue-dual]]<=tol&&
    Min[minA,psd,measureMin]>=-tol],Throw[SMUOpt$Fail["N2 comb original recovery/gap failed"],SMUOpt$RejectTag]];
 Join[check,<|"Sigmas"->sig,"Masses"->sig[[All,1,1]],"CausalWitness"->aa,
  "Seconds"->(AbsoluteTime[]-start),"Status"->"NumericallyCheckedN2CombPrimalNotIndependentDualCertificate"|>]],SMUOpt$RejectTag];


(* v0.1.9: exact statistical normalization proof. It is a sufficient
   condition for centered Fisher; never infer an exact equality from a small
   residual, or assume it solely from a strategy/channel label. *)
ClearAll[SMUOpt$ExactAffineImplies,SMUOpt$FisherMeasurement,SMUOpt$N2CombFromReduced];
SMUOpt$ExactAffineImplies[eq_List,targets_List,vars_List] := Module[{r,s},
 If[!FreeQ[{eq,targets},_Real],Return[False]];
 r=SMUOpt$ExactAffineRows[eq,vars];If[!AssociationQ[r]||!TrueQ[r["Reduced"]],Return[False]];
 s=SMUOpt$ExactAffineRows[Join[r["Rows"],targets],vars];
 TrueQ[AssociationQ[s]&&s["Reduced"]&&Length[s["Rows"]]===Length[r["Rows"]]]];
SMUOpt$FisherMeasurement[a_List,c_,w_List,dw_,centered_:False] := Module[{t=Length[First[dw]],z,e,j},
 z=If[TrueQ[centered],dw,Join[Transpose[{w}],dw,2]];
 e=If[TrueQ[centered],IdentityMatrix[t],Join[ConstantArray[0,{t,1}],IdentityMatrix[t],2]];
 j=Total[Table[a[[k]] Outer[Times,z[[k]],z[[k]]]/w[[k]],{k,Length[a]}]];
 <|"J"->j,"Z"->z,"E"->e,"Matrix"->ArrayFlatten[{{j,Transpose[e]},{e,c}}]|>];

(* Full-space comb B construction from the SAME recovered Schur vertices.
   Retain original numerical data; no twirling, rationalization, or clipping
   here. Compare each probability/derivative with its multiplicity-weighted
   reduced-space value. This is N2 only and is not an exact-source claim. *)
SMUOpt$N2CombFromReduced[ctx_Association,vb_List,sd_Association] := Module[
 {u=sd["U"],infos=ctx["Infos"],keys=ctx["Keys"],full,data,m=Length[vb],t=ctx["T"],w,dw,res},
 If[sd["lambdaInfos"]=!=infos||Dimensions[u]=!={16,16},Return[SMUOpt$Fail["comb transfer basis mismatch"]]];
 full=Table[Total[Table[With[{v=u[[All,infos[lam]["Indices"]]]},
   v.KroneckerProduct[IdentityMatrix[infos[lam]["d"]],Normal[vb[[k]][lam]]].ConjugateTranspose[v]],{lam,keys}]],{k,m}];
 data=SMUOpt$N2CombData[ctx,full];If[!AssociationQ[data],Return[$Failed]];
 w=Table[Sum[infos[lam]["d"] Re[Tr[ctx["W"][lam].vb[[k]][lam]]],{lam,keys}],{k,m}];
 dw=Table[Sum[infos[lam]["d"] Re[Tr[ctx["dW"][lam][[j]].vb[[k]][lam]]],{lam,keys}],{k,m},{j,t}];
 res=Max[Abs[Flatten[{w-data["W"],dw-data["dW"]}]]];
 Print["N2_COMB_TRANSFER ",<|"StatisticsResidual"->res,"Vertices"->m,"ExactSource"->False|>];
 If[!SMUOpt$Finite[res]||res>10^-9,Return[SMUOpt$Fail["comb transfer statistics mismatch"]]];
 Join[data,<|"ExactVertices"->False,"StatisticsResidual"->res|>]];
