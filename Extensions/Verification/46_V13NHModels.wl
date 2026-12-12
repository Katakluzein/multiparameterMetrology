(* NH-first route. No DPS extension is constructed. No execution on load.
   Exact real RationalAD, G=I, full rank. Explicit physical N3 opt-in. *)
ClearAll[Q13Guard,Q13HistVar,Q13HistoryCones,Q13JointCones,Q13NHModel,Q13Solve];
Q13Guard[n_,allow_] := Q5Require[MemberQ[{1,2,3},n]&&(n<3||TrueQ[allow]),"V13 N3/N4 blocked before allocation"];
(* QC history: exchange symmetry on completed slots, untouched final input.
   One symbol per symmetric orbit with even total parity. *)
Q13HistVar[l_Integer] := Module[{d=2 4^(l-1),ps=Q5Perms[l-1,2],sg=Q2Signs[2 l-1],seen,rr={},vs={},o,x},
 seen=ConstantArray[False,{d,d}];Do[If[seen[[i,j]]||sg[[i]]!=sg[[j]],Continue[]];
 o=DeleteDuplicates[Join[({#[[i]],#[[j]]}& /@ ps),({#[[j]],#[[i]]}& /@ ps)]];
 Do[seen[[a[[1]],a[[2]]]]=True,{a,o}];x=Unique["q13hist$"];AppendTo[vs,x];rr=Join[rr,Thread[o->x]],{i,d},{j,i,d}];
 <|"M"->SparseArray[rr,{d,d}],"Vars"->vs|>];
(* l<=3. At l=3 the first two slots have swap +/- sectors. The final
   input is not permuted. Split each by total parity. *)
Q13HistoryCones[y_,l_Integer] := Module[{d=Length[y],sg=Q2Signs[2 l-1],ps,b,cs={},ix},
 Q5Require[MemberQ[{1,2,3},l]&&d==2 4^(l-1),"QC history cone dimensions"];
 ps=If[l<3,{IdentityMatrix[d,SparseArray]},With[{s=KroneckerProduct[Q3SlotSwap[2,1,2],IdentityMatrix[2,SparseArray]],id=IdentityMatrix[d,SparseArray]},{(id+s)/2,(id-s)/2}]];
 Do[ix=Flatten[Position[sg,q]];b=Q4Basis[p,ix];If[Length[First[b]]>0,AppendTo[cs,SparseArray[Transpose[b].y.b]]],{p,ps},{q,{1,-1}}];cs];
(* Exact invertible congruence only; t commutes with parity and slots.
   Apply the same t to all lower physical blocks. Top stays unscaled. *)
Q13JointCones[bl_,geo_,t_] := Module[{out={},b,bs,a,sg},
 Do[b=g["B"];bs={b,t.b,t.b};a=SparseArray[ArrayFlatten[Table[SparseArray[Transpose[bs[[i]]].bl[[i,j]].bs[[j]]],{i,3},{j,3}]]];sg=Q12ExpandAux[g["Signs"],3];
 Q5Require[Q11ExactEqual[a,Transpose[a]]&&Q11ExactEqual[a,DiagonalMatrix[sg].a.DiagonalMatrix[sg]],"V13 joint affine parity/symmetry"];
 out=Join[out,Q10SignBlocks[a,sg]],{g,geo}];out];
Options[Q13NHModel]={"AllowN3"->False,"Whiten"->True};
Q13NHModel[meta_Association,n_Integer,side_String,OptionsPattern[]] := Catch[Module[{allow=OptionValue["AllowN3"],d,w,dw,wn,dn,g,m,bl,raw={},cs={},vs={},eq={},ys={},add,z,as={1,1,-1},obj,dat,t,sc,tm=AbsoluteTime[]},
 Q13Guard[n,allow];Q5Require[MemberQ[{"SupDual","QCMoment"},side],"V13 NH side"];
 {w,dw}=Q5Fixture[meta];Q5Require[Det[w]>0,"V13 initial full-rank point only"];d=4^n;{wn,dn}=Q4Tensor[w,dw,n];g=Q12Geometry[n,"AllowN3"->allow];
 If[side==="SupDual",m=Q12PhysicalDual[w,dw,n,"AllowN3"->allow];Q5Require[AssociationQ[m]&&KeyExistsQ[m,"Blocks"],"V13 physical Sup construction"];
 bl=m["Blocks"];vs=m["Vars"];eq=m["Eq"];raw=m["HistoryRaw"];obj=m["Objective"];dat=m["Data"];cs=Flatten[Q4PlainCones[#,True]& /@ raw,1],
 add[x_] := (vs=Join[vs,x["Vars"]];x["M"]);
 ys=Table[add[Q13HistVar[l]],{l,n}];eq={Tr[First[ys]]-1};
 Do[eq=Join[eq,Flatten[Normal[Q4TrLast[ys[[l]]]-Q5Twirl[KroneckerProduct[ys[[l-1]],IdentityMatrix[2]],l-1]]]],{l,2,n}];
 bl=Table[SparseArray[{}, {d,d}],{3},{3}];bl[[1,1]]=Q5Twirl[KroneckerProduct[Last[ys],IdentityMatrix[2]],n];
 Do[If[i==1&&j==1,Continue[]];z=add[Q4OrbitVar[n,False,as[[i]] as[[j]],Range[d]]];bl[[i,j]]=z;bl[[j,i]]=z,{i,3},{j,i,3}];
 Do[eq=Join[eq,{Tr[wn.bl[[1,i+1]]]},Table[Tr[dn[[j]].bl[[1,i+1]]]-KroneckerDelta[i,j],{j,2}]],{i,2}];
 obj=Tr[wn.(bl[[2,2]]+bl[[3,3]])];dat=<|"history"->ys,"blocks"->{bl[[1,2]],bl[[1,3]],bl[[2,2]],bl[[2,3]],bl[[3,3]]}|>;raw=ys;cs=Flatten[Table[Q13HistoryCones[ys[[l]],l],{l,n}],1]];
 Q5Require[Q12CheckBlocks[bl,n],"V13 physical joint symmetry"];
 t=IdentityMatrix[d,SparseArray];If[TrueQ[OptionValue["Whiten"]],sc=Q5ReferenceFactor[w,1/100];Q5Require[AssociationQ[sc],"V13 congruence factor failed"];t=Q5Kron[ConstantArray[sc[If[side==="SupDual","Dual","Primal"]],n]]];
 eq=DeleteDuplicates[Select[Expand /@ eq,!TrueQ[#==0]&]];Q5Require[DuplicateFreeQ[vs]&&!AnyTrue[eq,NumberQ],"V13 affine variables/equalities"];
 cs=Join[Q13JointCones[bl,g,t],cs];
 <|"N"->n,"Side"->side,"Vars"->vs,"Eq"->eq,"Objective"->Expand[obj],"Data"->dat,"Blocks"->bl,"HistoryRaw"->raw,"Cones"->cs,"Geo"->g,"BuildSeconds"->AbsoluteTime[]-tm|>],"Q5Cert"];
(* Machine model construction is shared with V12, but no DPS model is called.
   Return proposals even if the numerical audit is poor; never label a
   proposal a certificate. Exact repairs/checks are the sole authority. *)
Options[Q13Solve]={"AllowN3"->False,"Observer"->None};
Q13Solve[m_Association,OptionsPattern[]] := Catch[Module[{p,sol,rules,val,eq,cv,dat,tm=AbsoluteTime[],n=m["N"]},
 Q13Guard[n,OptionValue["AllowN3"]];p=Q12DPSPrepare[m,"AllowN3"->OptionValue["AllowN3"]];Q5Require[AssociationQ[p]&&p["Status"]==="Prepared","V13 affine preparation"];
 If[OptionValue["Observer"]=!=None,OptionValue["Observer"][KeyDrop[p,{"Cones","Objective","Eq"}]]];
 Print["V13 MOSEK start ",{m["Side"],n,Length[m["Vars"]],Length /@ m["Cones"],Length[m["Eq"]]}," peak=",MaxMemoryUsed[]];
 sol=SemidefiniteOptimization[p["Objective"],Join[(VectorGreaterEqual[{#,0},{"SemidefiniteCone",Length[#]}]& /@ p["Cones"]),(#==0& /@ p["Eq"])],m["Vars"],{"PrimalMinimumValue","PrimalMinimizerRules","DualMaximumValue"},Method->"MOSEK",PerformanceGoal->"Quality"];
 Q5Require[ListQ[sol]&&Length[sol]==3&&ListQ[sol[[2]]]&&SMUOpt$Finite[sol[[1]]]&&SMUOpt$Finite[sol[[3]]],"V13 solver missing finite result"];
 rules=Dispatch[sol[[2]]];Q5Require[VectorQ[N[m["Vars"]/.rules],SMUOpt$Finite],"V13 incomplete rules"];
 val=N[m["Objective"]/.rules];eq=If[m["Eq"]==={},0,Q2Max[N[m["Eq"]/.rules]]];cv=Min[SMUOpt$MinEig /@ (N[Normal[#]/.rules]& /@ m["Cones"])];
 dat=Map[Function[t,N[(t/.s_SparseArray:>Normal[s])/.rules]],m["Data"]];Q5Require[AllTrue[Flatten[Values[dat]],SMUOpt$Finite],"V13 nonfinite recovered candidate"];
 <|"Status"->"NumericProposal","Data"->Join[dat,<|"n"->n|>],"Audit"-><|"Minimum"->val,"Opposite"->sol[[3]],"Gap"->Abs[val-sol[[3]]],"EqualityResidual"->eq,"ScaledMinEigenvalue"->cv,"Variables"->Length[m["Vars"]],"PSDDimensions"->(Length /@ m["Cones"]),"Equalities"->Length[m["Eq"]],"BuildSeconds"->m["BuildSeconds"],"SolveAndPrepSeconds"->AbsoluteTime[]-tm,"KernelPeakBytes"->MaxMemoryUsed[],"NumericAuditOK"->TrueQ[eq<=10^-6&&cv>=-10^-6&&Abs[val-sol[[3]]]<=10^-6 Max[1,Abs[val]]]|>|>],"Q5Cert"];
