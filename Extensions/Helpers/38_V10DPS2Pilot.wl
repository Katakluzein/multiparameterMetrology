(* N1 full-rank RationalAD only: parity-reduced DPS2 dual pilot.
   Z0 is eliminated exactly. No N3 allocation. Numerical result is a proposal.
   A valid NH decomposition is retained if no strict improvement is certified. *)
ClearAll[Q10SymSignVar,Q10SignBlocks,Q10DPSModel,Q10DPSRepair,Q10DPSStep];
Q10SymSignVar[signs_List] := Module[{d=Length[signs],rr={},vars={},v},
 Do[If[signs[[i]]==signs[[j]],v=Unique["q10z$"];AppendTo[vars,v];AppendTo[rr,{i,j}->v];If[i!=j,AppendTo[rr,{j,i}->v]]],{i,d},{j,i,d}];<|"M"->SparseArray[rr,{d,d}],"Vars"->vars|>];
Q10SignBlocks[a_,sg_List] := Table[With[{idx=Flatten[Position[sg,s]]},SparseArray[a[[idx,idx]]]],{s,{1,-1}}];
Q10DPSModel[x_Association] := Catch[Module[{q,w,dw,m,d=4,as={1,1,-1},sp,sa,sb,sg1,sg2,z1,z2,ad,z0,cones,vars,causal,start=AbsoluteTime[],dat},
 q=Q5Verify[x];Q5Require[q["Status"]==="Verified"&&q["N"]==1,"V10 DPS N1 only"];
 {w,dw}=Q5Fixture[x["fixture"]];Q5Require[Q5PSD[w]&&Det[w]>0,"V10 DPS full rank only"];
 m=Q4NHModel[w,dw,1,"Dual","Reduction"->"Block"];Q5Require[AssociationQ[m],"V10 physical model"];
 sp={1,-1,-1,1};sa=Flatten[Table[as[[i]] as[[j]],{i,3},{j,3}]];sb=Flatten[Table[as[[i]] as[[j]],{i,3},{j,i,3}]];
 sg1=Flatten[Outer[Times,sa,sp]];sg2=Flatten[Outer[Times,sb,sp]];
 z1=Q10SymSignVar[sg1];z2=Q10SymSignVar[sg2];ad=Q7DPS2Adjoints[First[m["Raw"]],z1["M"],z2["M"],d];Q5Require[AssociationQ[ad],"V10 DPS maps"];
 z0=SparseArray[ad["Lift"]-ad["PPT1"]-ad["PPT2"]];
 Q5Require[AllTrue[Flatten[Normal[z0-Transpose[z0]]],TrueQ[Expand[#]==0]&]&&AllTrue[Flatten[Normal[z0-DiagonalMatrix[sg2].z0.DiagonalMatrix[sg2]]],TrueQ[Expand[#]==0]&],"V10 decomposition parity/symmetry"];
 causal=Rest[m["Raw"]];cones=Join[Q10SignBlocks[z0,sg2],Q10SignBlocks[z1["M"],sg1],Q10SignBlocks[z2["M"],sg2],Flatten[Q4PlainCones[#,True]& /@ causal,1]];
 vars=Join[m["Vars"],z1["Vars"],z2["Vars"]];Q5Require[DuplicateFreeQ[vars],"V10 variables"];
 <|"Vars"->vars,"Objective"->m["Objective"],"Eq"->m["Eq"],"Data"->m["Data"],"Z"->{z0,z1["M"],z2["M"]},"Cones"->cones,"PhysicalVariables"->Length[m["Vars"]],"BuildSeconds"->(AbsoluteTime[]-start)|>],"Q5Cert"];
(* Repair Z1,Z2 independently by exact diagonal shift. Reconstruct Z0 exactly.
   If Z0 is not PSD, mix the entire physical witness and Z1/Z2 with a
   full-rank NH anchor, then repair the causal scalar mu. Every endpoint
   is checked by Q9VerifyDPS2. The anchor is never assumed feasible. *)
Q10DPSRepair[x_Association,raw_Association,zz_List,den_Integer:10^12] := Catch[Module[{base,q,w,dw,a,z,anchor,za,ad,mix,build,r,eps,trial,best,lower,up,proof,out,shifts},
 q=Q5Verify[x];Q5Require[q["Status"]==="Verified"&&q["N"]==1&&den>0&&Length[zz]==2,"V10 DPS repair guard"];
 {w,dw}=Q5Fixture[x["fixture"]];Q5Require[Q5PSD[w]&&Det[w]>0,"V10 DPS repair full rank"];
 base=Q9EmbedNH[x];Q5Require[KeyExistsQ[base,"Proof"],"V10 embedded control"];
 a=Join[Q5RoundTree[KeyTake[raw,{"s","h","b","mu","history","corrections"}],den],<|"n"->1|>];
 z=Q5Sym[Q5RoundTree[Normal[#],den]]& /@ zz;
 Q5Require[Q5MatQ[z[[1]],36]&&Q5MatQ[z[[2]],24],"V10 DPS raw dimensions"];
 shifts=Max[0,Q5SpectralUpper[-#]]& /@ z;z=MapThread[#1+#2 IdentityMatrix[Length[#1]]&,{z,shifts}];Q5Require[AllTrue[z,Q5PSD],"V10 PPT repair"];
 anchor=<|"n"->1,"s"->IdentityMatrix[4],"h"->ConstantArray[0,{2,2}],"b"->{0,0},"mu"->2,"history"->{},"corrections"->ConstantArray[0,{3,4,4}]|>;
 Q5CheckDual[anchor,w,dw];za=Q7DPS2Adjoints[Q5Joint[anchor,w,dw],ConstantArray[0,{36,36}],ConstantArray[0,{24,24}],4]["Lift"];
 Q5Require[Q5PSD[Normal[za]]&&Det[Normal[za]]>0,"V10 strictly feasible anchor"];
 build=Function[e,Module[{b,y,ad0,z0,mu,lo,pf,vr},
  b=Association[Table[k->If[k==="n",1,(1-e) a[k]+e anchor[k]],{k,Keys[anchor]}]];
  (* Empty history is fixed; avoid list arithmetic ambiguity. *) b["history"]={};
  mu=Q5SpectralUpper[Q5TraceLast[b["s"]]]/2;b["mu"]=mu;y=(1-e) z;
  ad0=Q7DPS2Adjoints[Q5Joint[b,w,dw],y[[1]],y[[2]],4];Q5Require[AssociationQ[ad0],"V10 DPS repair maps"];
  z0=Normal[ad0["Lift"]-ad0["PPT1"]-ad0["PPT2"]];lo=Q9DPS2Lower[b,Prepend[y,z0],w,dw];
  pf=Q5Wire[Join[<|"version"->"V9-rational-DPS2-lower-v1","n"->1,"fixture"->x["fixture"],"lower_witness"->b,"decomposition"->Prepend[y,z0],"lower"->lo|>,If[q["Type"]==="qcqc_advantage",KeyTake[x,{"upper_witness","upper"}],<||>]]];
  vr=Q9VerifyDPS2[pf];Q5Require[vr["Status"]==="Verified","V10 reverify repaired DPS2"];<|"Proof"->pf,"Result"->vr,"Epsilon"->e|>]];
 best=base;eps=None;Do[trial=Catch[build[e],"Q5Cert"];If[AssociationQ[trial]&&KeyExistsQ[trial,"Proof"],eps=e;If[trial["Result"]["Lower"]>best["Result"]["Lower"],best=trial];Break[]],{e,Join[{0},Table[1/10^k,{k,14,1,-1}],{1/2,1}]}];
 Join[best,<|"StepStatus"->If[best["Result"]["Lower"]>base["Result"]["Lower"],"Improved","RetainedPrior"],"RepairEpsilon"->eps,"PPTShifts"->shifts|>]],"Q5Cert"];
Q10DPSStep[x_Association] := Catch[Module[{m,sol,rules,a,z,cv,eq,val,lg,repair},
 m=Q10DPSModel[x];Q5Require[AssociationQ[m]&&KeyExistsQ[m,"Cones"],"V10 DPS model rejected"];
 Print["Q10 DPS2 N1 ",{Length[m["Vars"]],Length /@ m["Cones"]}];
 sol=SemidefiniteOptimization[N[m["Objective"]],Join[SMUOpt$PSD[N[SparseArray[#]]]& /@ m["Cones"],(N[#]==0& /@ m["Eq"])],m["Vars"],{"PrimalMinimumValue","PrimalMinimizerRules","DualMaximumValue"},Method->"MOSEK",PerformanceGoal->"Quality"];
 Q5Require[ListQ[sol]&&Length[sol]==3&&ListQ[sol[[2]]]&&SMUOpt$Finite[sol[[1]]]&&SMUOpt$Finite[sol[[3]]],"V10 DPS solver result"];
 rules=Dispatch[sol[[2]]];a=Map[Function[t,N[(t/.s_SparseArray:>Normal[s])/.rules]],m["Data"]];z=N[Normal[#]/.rules]& /@ m["Z"];
 Q5Require[AllTrue[Flatten[Values[a]],SMUOpt$Finite]&&AllTrue[z,MatrixQ[#,SMUOpt$Finite]&],"V10 incomplete rules"];
 cv=Min[SMUOpt$MinEig /@ (N[Normal[#]/.rules]& /@ m["Cones"])];eq=If[m["Eq"]==={},0,Q2Max[N[m["Eq"]/.rules]]];val=N[m["Objective"]/.rules];
 lg=<|"NumericLower"->-val,"ReportedOpposite"->-sol[[3]],"MinEigenvalue"->cv,"EqualityResidual"->eq,"Gap"->Abs[val-sol[[3]]],"Variables"->Length[m["Vars"]],"PSDDimensions"->(Length /@ m["Cones"]),"BuildSeconds"->m["BuildSeconds"]|>;
 Q5Require[SMUOpt$Finite[val]&&SMUOpt$Finite[cv]&&cv>=-10^-6&&eq<=10^-6&&Max[Abs[val-sol[[1]]],Abs[val-sol[[3]]]]<=10^-6 Max[1,Abs[val]],"V10 DPS numerical audit"];
 repair=Catch[Q10DPSRepair[x,a,Rest[z]],"Q5Cert"];Join[If[AssociationQ[repair]&&KeyExistsQ[repair,"Proof"],repair,Join[Q9EmbedNH[x],<|"StepStatus"->"RepairRejectedRetainedPrior","RepairFailure"->repair|>]],<|"Candidate"-><|"n"->1,"data"->a,"decomposition"->z|>,"Numeric"->lg|>]],"Q5Cert"];
