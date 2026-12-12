(* Exact repair and MOSEK proposal on representative auxiliary cones only.
   N3 explicit opt-in. No function runs automatically when loaded. *)
ClearAll[Q12DPSRepair,Q12DPSPrepare,Q12DPSStep];
Options[Q12DPSRepair]={"AllowN3"->False};
Q12DPSRepair[meta_Association,n_Integer,a_Association,zr_List,OptionsPattern[]] := Catch[Module[{g,w,dw,d,a0,anchor,mat,matA,raw={},al={},zs={},shifts={},one,two,k,ad,sg1,sg2,i,eps,hi=None,lo=0,e,ok,b,mu,z,pf,v},
 Q5Require[MemberQ[{1,2,3},n]&&(n<3||TrueQ[OptionValue["AllowN3"]]),"V12 repair N3/N4 guard"];
 g=Q12Geometry[n,"AllowN3"->OptionValue["AllowN3"]];{w,dw}=Q5Fixture[meta];Q5Require[Det[w]>0,"V12 repair full rank only"];{w,dw}=Q5Tensor[w,dw,n];d=Length[w];
 Q5Require[a["n"]===n&&Length[zr]==Length[g],"V12 repair shape"];
 a0=a;a0["history"]=First[Q5FixHistory[a["history"]]];
 anchor=<|"n"->n,"s"->IdentityMatrix[d],"h"->ConstantArray[0,{2,2}],"b"->{0,0},"mu"->2,"history"->Table[ConstantArray[0,{4^l,4^l}],{l,n-1}],"corrections"->ConstantArray[0,{3,d,d}]|>;
 Q5CheckDual[anchor,w,dw];mat=Q5Joint[a0,w,dw];matA=Q5Joint[anchor,w,dw];
 Do[k=g[[i]]["Dim"];sg1=Q12ExpandAux[g[[i]]["Signs"],9];sg2=Q12ExpandAux[g[[i]]["Signs"],6];
  Q5Require[Length[zr[[i]]]==2&&Dimensions[zr[[i,1]]]==={9 k,9 k}&&Dimensions[zr[[i,2]]]==={6 k,6 k},"V12 repair auxiliary shape"];
  one=Q11ShiftPSD[zr[[i,1]],sg1];two=Q11ShiftPSD[zr[[i,2]],sg2];AppendTo[zs,{one["Matrix"],two["Matrix"]}];AppendTo[shifts,{one["Shifts"],two["Shifts"]}];
  ad=Q12Adjoints[Q12Rep[mat,3,g[[i]]],one["Matrix"],two["Matrix"],k];AppendTo[raw,ad["Lift"]-ad["PPT1"]-ad["PPT2"]];
  ad=Q12Adjoints[Q12Rep[matA,3,g[[i]]],SparseArray[{}, {9 k,9 k}],SparseArray[{}, {6 k,6 k}],k];AppendTo[al,ad["Lift"]];Q5Require[Q12RepPSD[Last[al],sg2],"V12 anchor rep PSD"],{i,Length[g]}];
 ok=Function[t,And@@Table[Q12RepPSD[(1-t)raw[[j]]+t al[[j]],Q12ExpandAux[g[[j]]["Signs"],6]],{j,Length[g]}]];
 Do[If[ok[e],hi=e;Break[],lo=e],{e,Join[{0},Table[1/10^j,{j,14,1,-1}],{1/2,1}]}];Q5Require[Q5RatQ[hi],"V12 no feasible anchor ray"];
 If[hi>0,Do[e=(lo+hi)/2;If[ok[e],hi=e,lo=e],{8}]];eps=hi;
 b=Association[Table[key->If[key==="n",n,If[key==="history",MapThread[(1-eps)#1+eps #2&,{a0[key],anchor[key]}],(1-eps)a0[key]+eps anchor[key]]],{key,Keys[anchor]}]];
 mu=Q5SpectralUpper[Q5TraceLast[b["s"]]+If[n==1,ConstantArray[0,{d/2,d/2}],KroneckerProduct[Last[b["history"]],IdentityMatrix[2]]]]/2;b["mu"]=mu;
 z=Map[Normal[(1-eps)#]&,zs,{2}];pf=Q5Wire[<|"version"->"V12-rational-sector-DPS2-lower-v1","n"->n,"fixture"->meta,"lower_witness"->b,"representative_auxiliary"->z,"lower"->-Tr[b["h"]]-2^n mu|>];
 v=Q12VerifyCompact[pf,"AllowN3"->OptionValue["AllowN3"]];Q5Require[v["Status"]==="Verified","V12 repaired compact proof rejected"];
 <|"Proof"->pf,"Result"->v,"RepairEpsilon"->eps,"PPTShifts"->shifts|>],"Q5Cert"];
Options[Q12DPSPrepare]={"AllowN3"->False};
Q12DPSPrepare[m_Association,OptionsPattern[]] := Catch[Module[{n=m["N"],cs={},aa={},z},
 Q5Require[MemberQ[{1,2,3},n]&&(n<3||TrueQ[OptionValue["AllowN3"]])&&DuplicateFreeQ[m["Vars"]],"V12 affine guard"];Q11AffineAudit[Prepend[m["Eq"],m["Objective"]],m["Vars"]];
 (* Do not retain duplicate dense/exact prepared copies across all cones. *)
 Do[z=Q11Cone[m["Cones"][[i]],m["Vars"],0];Q5Require[AssociationQ[z]&&KeyExistsQ[z,"Matrix"],"V12 cone preflight"];AppendTo[cs,z["Matrix"]];AppendTo[aa,z["Audit"]];Clear[z],{i,Length[m["Cones"]]}];
 <|"Status"->"Prepared","Cones"->cs,"Audit"->aa,"Objective"->N[Expand[m["Objective"]]],"Eq"->(N[Expand[#]]& /@ m["Eq"])|>],"Q5Cert"];
Options[Q12DPSStep]={"AllowN3"->False,"Auxiliary"->"PPT2","Denominator"->10^12};
Q12DPSStep[meta_Association,n_Integer,prior_:None,OptionsPattern[]] := Catch[Module[{allow=OptionValue["AllowN3"],mode=OptionValue["Auxiliary"],den=OptionValue["Denominator"],m,p,old,sol,rules,cv,eq,val,rounded,a,zr,r,log,best,steps},
 Q5Require[MemberQ[{1,2,3},n]&&(n<3||TrueQ[allow])&&MemberQ[{"PPT2","Both"},mode]&&IntegerQ[den]&&den>0,"V12 solve guard"];
 old=None;If[AssociationQ[prior],Q5Require[Q12Point[prior]===Q12Point[<|"fixture"->meta|>],"V12 prior point"];old=Q12VerifyCompact[prior,"AllowN3"->allow];Q5Require[old["Status"]==="Verified"&&old["N"]==n,"V12 prior lower rejected"]];
 m=Q12DPSModel[meta,n,"Auxiliary"->mode,"AllowN3"->allow];Q5Require[AssociationQ[m]&&KeyExistsQ[m,"Cones"],"V12 model rejected"];p=Q12DPSPrepare[m,"AllowN3"->allow];Q5Require[p["Status"]==="Prepared","V12 affine prep rejected"];
 Print["Q12 compact DPS solve ",{n,mode,Length[m["Vars"]],Length /@ m["Cones"]}];
 sol=SemidefiniteOptimization[p["Objective"],Join[(VectorGreaterEqual[{#,0},{"SemidefiniteCone",Length[#]}]& /@ p["Cones"]),(#==0& /@ p["Eq"])],m["Vars"],{"PrimalMinimumValue","PrimalMinimizerRules","DualMaximumValue"},Method->"MOSEK",PerformanceGoal->"Quality"];
 Q5Require[ListQ[sol]&&Length[sol]==3&&ListQ[sol[[2]]]&&SMUOpt$Finite[sol[[1]]]&&SMUOpt$Finite[sol[[3]]],"V12 solver result missing"];
 rules=Dispatch[sol[[2]]];Q5Require[VectorQ[N[m["Vars"]/.rules],SMUOpt$Finite],"V12 solver rules incomplete"];
 cv=Min[SMUOpt$MinEig /@ (N[Normal[#]/.rules]& /@ m["Cones"])];eq=If[m["Eq"]==={},0,Q2Max[N[m["Eq"]/.rules]]];val=N[m["Objective"]/.rules];
 log=<|"NumericLower"->-val,"ReportedOpposite"->-sol[[3]],"MinEigenvalue"->cv,"EqualityResidual"->eq,"Gap"->Abs[val-sol[[3]]],"Variables"->Length[m["Vars"]],"PSDDimensions"->(Length /@ m["Cones"]),"BuildSeconds"->m["BuildSeconds"]|>;
 Q5Require[SMUOpt$Finite[val]&&SMUOpt$Finite[cv]&&cv>=-10^-6&&eq<=10^-6&&Max[Abs[val-sol[[1]]],Abs[val-sol[[3]]]]<=10^-6 Max[1,Abs[val]],"V12 numeric audit"];
 rounded=Dispatch[Thread[m["Vars"]->(Q5Round[#,den]& /@ (m["Vars"]/.rules))]];a=Join[Map[Function[t,(t/.s_SparseArray:>Normal[s])/.rounded],m["Data"]],<|"n"->n|>];zr=Table[Normal[z]/.rounded,{sector,m["Sectors"]},{z,Rest[sector["Z"]]}];
 If[mode==="PPT2",Q5Require[AllTrue[zr[[All,1]],Q11Zero],"V12 restricted Z1 nonzero"]];
 Clear[p,m,sol,rules];r=Q12DPSRepair[meta,n,a,zr,"AllowN3"->allow];Q5Require[AssociationQ[r]&&KeyExistsQ[r,"Proof"],"V12 compact repair failed"];
 best=If[AssociationQ[old]&&old["Lower"]>=r["Result"]["Lower"],<|"Proof"->prior,"Result"->old,"StepStatus"->"RetainedPrior"|>,Join[KeyTake[r,{"Proof","Result"}],<|"StepStatus"->"Improved"|>]];
 Join[best,<|"RepairedLower"->r["Result"]["Lower"],"RepairedProof"->r["Proof"],"RepairEpsilon"->r["RepairEpsilon"],"PPTShifts"->r["PPTShifts"],"Numeric"->log,"Candidate"->Q5Wire[<|"n"->n,"data"->a,"representative_auxiliary"->zr,"mode"->mode,"denominator"->den|>]|>]],"Q5Cert"];
