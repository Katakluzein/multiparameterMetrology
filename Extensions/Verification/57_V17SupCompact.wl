(* Sup compact fixed-estimator dual. Ordered history multipliers are not twirled.
   Reuse V16 layout and KKT validation, with Sup residual. *)
ClearAll[Q17OrderedBases,Q17SupDModel,Q17SupResidual,Q17SupDSolve];
Q17OrderedBases[l_Integer] := Module[{id=IdentityMatrix[2 4^(l-1),SparseArray],sg=Q2Signs[2 l-1]},Table[id[[All,Flatten[Position[sg,q]]]],{q,{1,-1}}]];
Options[Q17SupDModel]={"AllowN3"->False};
Q17SupDModel[seed_Association,OptionsPattern[]] := Catch[Module[
 {allow=OptionValue["AllowN3"],n,seedv,a,w,dw,g,e,m,mu,h,hs={},top,z,vars={},cones={},wh,weights,tw,bc,hb,history,tm=AbsoluteTime[],counts,dims},
 n=Q5Rat[seed["n"]];Q13Guard[n,allow];seedv=Q17VerifySupUpper[seed,"AllowN3"->allow];Q5Require[seedv["Status"]==="Verified","V15D exact seed"];
 {w,dw}=Q15FullRank[seed["fixture"]];{w,dw}=Q5Tensor[w,dw,n];g=Q12Geometry[n,"AllowN3"->allow];
 a=Q5Parse[seed["upper_witness"]];Q5Require[Q13PairCheck[a,w,dw],"V15D exact parity-paired seed"];e=Take[a["estimates"],Length[a["testers"]]/2];m=Length[e];
 mu=Unique["q15dmu$"];h=Table[Unique["q15dh$"],{3}];vars=Join[{mu},h];hs={{{mu}}};
 Do[z=Q4HistVar[4^(l-1),True];AppendTo[hs,z["M"]];vars=Join[vars,z["Vars"]],{l,2,n}];
 z=Q4OrbitVar[n,False,1,Range[4^n]];top=z["M"];vars=Join[vars,z["Vars"]];
 counts=<|"History"->(Length[vars]-3-Length[z["Vars"]]),"Top"->Length[z["Vars"]],"Local"->3|>;
 Q5Require[Values[counts]===Switch[n,1,{1,6,3},2,{7,44,3},3,{79,226,3}],"V15D exact multiplier inventory"];
 (* Q15RepWeight is the trace adjoint of Q12Lift, including the nonorthogonal
    mixed copy. These weights act on primal B^T T B, NOT B^T C B. *)
 weights=Q15RepWeight[#,g]& /@ Prepend[dw,w];tw=Q15RepWeight[top,g];
 Do[AppendTo[cones,SparseArray[2 ((e[[i]].e[[i]]-h[[1]] e[[i,1]]) weights[[1,s]]-h[[2]] e[[i,1]] weights[[2,s]]-h[[3]] e[[i,2]] weights[[3,s]]-tw[[s]])]],{i,m},{s,Length[g]}];
 hb=Q17OrderedBases /@ Range[n];history=Append[hs,top];
 Do[bc=Q5TraceLast[history[[l+1]]]-KroneckerProduct[history[[l]],IdentityMatrix[2]];
   AppendTo[cones,SparseArray[Transpose[b].bc.b]],{l,n},{b,hb[[l]]}];
 dims=Length /@ cones;Q5Require[Length[cones]==m Length[g]+Total[Length /@ hb]&&DuplicateFreeQ[vars],"V15D cone inventory"];
 <|"N"->n,"Side"->"SupFixedExplicitDual","Vars"->vars,"Eq"->{},"Cones"->cones,"Objective"->-mu-h[[2]]-h[[3]],"Geo"->g,"HistBases"->hb,"Estimates"->e,"W"->w,"DW"->dw,"Meta"->seed["fixture"],"Mu"->mu,"H"->h,"HistoryMultipliers"->hs,"Top"->top,"Counts"->counts,"Outcomes"->2 m,"BuildSeconds"->AbsoluteTime[]-tm|>],"Q5Cert"];

Q17SupResidual[m_,a_] := Module[{n=m["N"],ys=a["history"],ts=a["testers"],e=a["estimates"],w=m["W"],dw=m["DW"],p,j,he,top},
 p=Q5TraceProduct[w,#]& /@ ts;j=Table[Q5TraceProduct[z,t],{t,ts},{z,dw}];
 he=Table[Q5TraceLast[ys[[l]]]-KroneckerProduct[ys[[l-1]],IdentityMatrix[2]],{l,2,n}];
 top=Total[ts]-Q5Twirl[KroneckerProduct[Last[ys],IdentityMatrix[2]],n];
 <|"HistoryTrace"->Tr[First[ys]]-1,"History"->he,"Top"->top,"Mean"->Transpose[e].p,"Unbiased"->Transpose[e].j-IdentityMatrix[2],"Probability"->Total[p]-1,"Tangent"->Total[j],"Value"->Sum[(e[[i]].e[[i]]) p[[i]],{i,Length[ts]}]|>];

Options[Q17SupDSolve]={"AllowN3"->False,"Observer"->None,"SaveRaw"->None,"Tolerance"->10^-6};
Q17SupDSolve[m_Association,OptionsPattern[]] := Catch[Module[{allow=OptionValue["AllowN3"],tol=OptionValue["Tolerance"],p,uniq,ix,first,sol,rr,vals,dual,cv,dec,b,rec,res,pol,co,stat,herm,pm,err,comp,scale,tries={},best=None,tm=AbsoluteTime[],prepTime,solveTime,rawTime,recoveryTime},
 Q13Guard[m["N"],allow];p=Q12DPSPrepare[m,"AllowN3"->allow];Q5Require[p["Status"]==="Prepared","V15D affine preflight"];
 uniq=DeleteDuplicates[p["Cones"]];ix=(First[FirstPosition[uniq,#,{},{1}]]& /@ p["Cones"]);first=Table[First[FirstPosition[ix,k]],{k,Length[uniq]}];prepTime=AbsoluteTime[]-tm;
 If[OptionValue["Observer"]=!=None,OptionValue["Observer"][Join[KeyDrop[p,{"Cones","Objective","Eq"}],<|"UniqueCones"->Length[uniq],"OriginalToUnique"->ix|>]]];
 Print["V15D MOSEK start ",{m["N"],Length[m["Vars"]],Length /@ uniq}];
 sol=SemidefiniteOptimization[p["Objective"],(VectorGreaterEqual[{#,0},{"SemidefiniteCone",Length[#]}]& /@ uniq),m["Vars"],{"PrimalMinimumValue","PrimalMinimizerRules","DualMaximumValue","DualMaximizer"},Method->"MOSEK",PerformanceGoal->"Quality"];
 solveTime=AbsoluteTime[]-tm-prepTime;
 If[OptionValue["SaveRaw"]=!=None,OptionValue["SaveRaw"][sol]];rawTime=AbsoluteTime[]-tm;
 Q5Require[ListQ[sol]&&Length[sol]==4&&ListQ[sol[[2]]]&&SMUOpt$Finite[sol[[1]]]&&SMUOpt$Finite[sol[[3]]],"V15D solver properties unavailable"];
 rr=Dispatch[sol[[2]]];vals=N[m["Vars"]/.rr];Q5Require[VectorQ[vals,SMUOpt$Finite],"V15D incomplete dual rules"];
 dual=-N[m["Objective"]/.rr];cv=Min[SMUOpt$MinEig /@ (N[Normal[#]/.rr]& /@ m["Cones"])];scale=Max[1,Abs[dual]];
 Q5Require[SMUOpt$Finite[cv]&&cv>=-tol&&Max[Abs[dual+sol[[1]]],Abs[dual+sol[[3]]]]<=tol scale,"V15D numerical dual feasibility/gap"];
 dec=Q15DDecode[sol[[4]],uniq];
 Do[b=Table[If[first[[ix[[k]]]]==k,d["Blocks"][[ix[[k]]]],ConstantArray[0.,Dimensions[m["Cones"][[k]]]]],{k,Length[ix]}];
  herm=Max[Q2Max[#-Transpose[#]]& /@ b];pm=Min[SMUOpt$MinEig /@ b];
  rec=Q15DRecover[m,Q5Sym /@ b];res=Q17SupResidual[m,rec];err=Q2Max[Flatten[Values[KeyDrop[res,{"Value"}]]]];
  (* Stationarity in the explicit dual variables, independent of raw physical residual. *)
  pol=Expand[Total[MapThread[Q5TraceProduct,{Normal /@ m["Cones"],Q5Sym /@ b}]]-m["Objective"]];co=CoefficientArrays[{pol},m["Vars"]];stat=If[Length[co]==2,Q2Max[Normal[co[[2]]]],Infinity];
  comp=Total[MapThread[Q5TraceProduct,{N[Normal[#]/.rr]& /@ m["Cones"],Q5Sym /@ b}]];
  AppendTo[tries,<|"Layout"->d["Layout"],"RecoveredCost"->res["Value"],"EqualityResidual"->err,"StationarityResidual"->stat,"MinMultiplierEigenvalue"->pm,"SymmetryResidual"->herm,"Complementarity"->comp,"FixedGap"->res["Value"]-dual|>];
  If[TrueQ[Max[err,stat,herm]<=tol&&pm>=-tol&&Max[Abs[res["Value"]-dual],Abs[res["Value"]+sol[[3]]],Abs[comp]]<=tol scale],best=<|"Data"->rec,"Blocks"->b,"Layout"->d["Layout"],"Residual"->Last[tries]|>;Break[]],{d,dec}];
 If[best===None,Throw[<|"Status"->"Rejected","Reason"->"V15D multiplier layout or original KKT gate","Trials"->tries,"DualValue"->dual|>,"Q5Cert"]];
 recoveryTime=AbsoluteTime[]-tm-rawTime;
 <|"Status"->"NumericProposal","Data"->KeyDrop[best["Data"],{"testers"}],"DualValues"->vals,"Audit"->Join[best["Residual"],<|"Minimum"->res["Value"],"Opposite"->dual,"Gap"->Abs[res["Value"]-dual],"ScaledMinEigenvalue"->cv,"NumericAuditOK"->True,"Variables"->Length[m["Vars"]],"PSDDimensions"->(Length /@ m["Cones"]),"UniqueCones"->Length[uniq],"Equalities"->0,"BuildSeconds"->m["BuildSeconds"],"PrepSeconds"->prepTime,"SolverSeconds"->solveTime,"RecoveryAndAuditSeconds"->recoveryTime,"FixedDualExactSeconds"->0,"FixedDualDiagnostic"->"Deferred","KernelPeakBytes"->MaxMemoryUsed[]|>],"Trials"->tries|>],"Q5Cert"];

