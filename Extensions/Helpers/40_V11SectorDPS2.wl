(* V11: exact physical swap x total parity sectors, N<=2 full rank only.
   A sector is a physical congruence, not an independent causal history.
   Z1,Z2 are modeled in the congruence coordinates. Z0 is eliminated there.
   Full physical matrices are reconstructed only for the exact proof. *)
ClearAll[Q11SectorBases,Q11Rep,Q11LiftRep,Q11DPSAdjoints,Q11DPSModel,Q11ShiftPSD,Q11DPSRepair,Q11DPSStep];
Q11SectorBases[n_Integer] := Module[{d=4^n,ps,b,g,r,sg,phys,rows={},k,idx},
 Q5Require[MemberQ[{1,2},n],"V11 sectors N<=2"];ps=Q4Projectors[n];phys=Q2Signs[2 n];
 Do[b=Normal[Q4Basis[p,Range[d]]];k=Dimensions[b][[2]];g=Transpose[b].b;
   Q5Require[k>0&&Det[g]>0,"V11 physical basis rank"];
   r=b.Inverse[g];sg=Table[idx=First[Select[Range[d],b[[#,j]]!=0&]];phys[[idx]],{j,k}];
   Q5Require[Q11ExactEqual[p.b,b]&&Q11ExactEqual[p,b.Transpose[r]]&&Q11ExactEqual[Transpose[r].b,IdentityMatrix[k]]&&Q11ExactEqual[DiagonalMatrix[phys].b,b.DiagonalMatrix[sg]],"V11 sector projector/left inverse/parity"];
   AppendTo[rows,<|"B"->SparseArray[b],"R"->SparseArray[r],"Signs"->sg,"Dim"->k|>],{p,ps}];
 Q5Require[Q11ExactEqual[Total[ps],IdentityMatrix[d]]&&Total[Lookup[rows,"Dim"]]==d,"V11 complete swap sectors"];
 Q5Require[And@@Flatten[Table[If[i==j,True,Q11Zero[Transpose[rows[[i]]["B"]].rows[[j]]["B"]]],{i,Length[rows]},{j,Length[rows]}]],"V11 disjoint swap sectors"];rows];
Q11Rep[a_,aux_Integer,b_] := Module[{d=Length[b],f},
 Q5Require[Dimensions[a]==={aux d,aux d},"V11 representative shape"];
 f=Table[With[{ii=Range[(i-1)d+1,i d],jj=Range[(j-1)d+1,j d]},SparseArray[Transpose[b].a[[ii,jj]].b]],{i,aux},{j,aux}];SparseArray[ArrayFlatten[f]]];
Q11LiftRep[reps_List,aux_Integer,geo_List] := Module[{r,d=Length[geo[[1]]["B"]]},
 Q5Require[Length[reps]==Length[geo],"V11 lift sector count"];
 SparseArray[Total[MapThread[Function[{a,g},r=KroneckerProduct[IdentityMatrix[aux,SparseArray],g["R"]];r.a.Transpose[r]],{reps,geo}]]]];
(* Only auxiliary indices are permuted by PT; works for physical dim 4,6,10.
   Exact sparse marginal-adjoint and two auxiliary partial transposes. *)
Q11DPSAdjoints[mat_,z1_,z2_,k_Integer] := Module[{e,rr,out={},i,j,a,b,p,q,lift},
 Q5Require[MemberQ[{4,6,10},k]&&Dimensions[mat]==={3 k,3 k}&&Dimensions[z1]==={9 k,9 k}&&Dimensions[z2]==={6 k,6 k},"V11 DPS representative dimensions"];
 e=KroneckerProduct[Q7SymEmbedding[],IdentityMatrix[k,SparseArray]];rr=Most[ArrayRules[SparseArray[mat]]];
 Do[{i,j}=First[rule];a=Quotient[i-1,k];b=Quotient[j-1,k];p=Mod[i-1,k];q=Mod[j-1,k];
  Do[AppendTo[out,{(3 a+t) k+p+1,(3 b+t) k+q+1}->Last[rule]],{t,0,2}],{rule,rr}];
 lift=SparseArray[out,{9 k,9 k}];
 <|"Lift"->SparseArray[Transpose[e].lift.e],"PPT1"->SparseArray[Transpose[e].Q2PT[z1,{3,3,k},{1}].e],"PPT2"->Q2PT[z2,{6,k},{1}]|>];
Options[Q11DPSModel]={"Auxiliary"->"Both"};
Q11DPSModel[x_Association,OptionsPattern[]] := Catch[Module[{q,n,d,w,dw,m,mat,as={1,1,-1},sa,sb,geo,zs={},cones={},vars,physvars,k,sg1,sg2,z1,z2,ad,z0,g,b,rep,mode=OptionValue["Auxiliary"],start=AbsoluteTime[],p,causal,ix},
 q=Q5Verify[x];Q5Require[q["Status"]==="Verified"&&MemberQ[{1,2},q["N"]]&&MemberQ[{"Both","PPT2"},mode],"V11 DPS input/mode"];
 n=q["N"];d=4^n;{w,dw}=Q5Fixture[x["fixture"]];Q5Require[Q5PSD[w]&&Det[w]>0,"V11 DPS full rank only"];
 m=Q4NHModel[w,dw,n,"Dual","Reduction"->"Block"];Q5Require[AssociationQ[m],"V11 physical model"];
 mat=First[m["Raw"]];geo=Q11SectorBases[n];vars=m["Vars"];physvars=Length[vars];
 (* Assert exact physical swap invariance and combined parity before projection. *)
 p=DiagonalMatrix[Flatten[Outer[Times,as,Q2Signs[2 n]]]];
 Q5Require[Q11ExactEqual[mat,p.mat.p]&&Q11ExactEqual[mat,Transpose[mat]],"V11 joint parity/symmetry"];
 Do[ix=Flatten[Table[a d+perm,{a,0,2}]];Q5Require[Q11ExactEqual[mat,mat[[ix,ix]]],"V11 joint slot invariance"],{perm,Q4Perms[n]}];
 sa=Flatten[Outer[Times,as,as]];sb=Flatten[Table[as[[i]] as[[j]],{i,3},{j,i,3}]];
 Do[b=g["B"];k=g["Dim"];rep=Q11Rep[mat,3,b];sg1=Flatten[Outer[Times,sa,g["Signs"]]];sg2=Flatten[Outer[Times,sb,g["Signs"]]];
  z1=If[mode==="Both",Q10SymSignVar[sg1],<|"M"->SparseArray[{}, {9 k,9 k}],"Vars"->{}|>];z2=Q10SymSignVar[sg2];
  ad=Q11DPSAdjoints[rep,z1["M"],z2["M"],k];z0=SparseArray[ad["Lift"]-ad["PPT1"]-ad["PPT2"]];
  Q5Require[Q11ExactEqual[z0,Transpose[z0]]&&Q11ExactEqual[z0,DiagonalMatrix[sg2].z0.DiagonalMatrix[sg2]],"V11 reduced eliminated Z0 parity/symmetry"];
  cones=Join[cones,Q10SignBlocks[z0,sg2],If[mode==="Both",Q10SignBlocks[z1["M"],sg1],{}],Q10SignBlocks[z2["M"],sg2]];
  AppendTo[zs,<|"Z"->{z0,z1["M"],z2["M"]},"Signs1"->sg1,"Signs2"->sg2|>];vars=Join[vars,z1["Vars"],z2["Vars"]],{g,geo}];
 causal=Rest[m["Raw"]];cones=Join[cones,Flatten[Q4PlainCones[#,True]& /@ causal,1]];
 Q5Require[DuplicateFreeQ[vars],"V11 DPS duplicate variables"];
 <|"N"->n,"Vars"->vars,"Objective"->m["Objective"],"Eq"->m["Eq"],"Data"->m["Data"],"Geo"->geo,"Sectors"->zs,"Cones"->cones,"PhysicalVariables"->physvars,"Auxiliary"->mode,"BuildSeconds"->AbsoluteTime[]-start|>],"Q5Cert"];
(* Repair each parity cone in its exact coordinate system; no large physical
   eigenproblem needed to search the anchor mix. All final proofs use Q9VerifyDPS2. *)
Q11ShiftPSD[a_,sg_] := Module[{z=Normal[a],ix,sh,shifts={}},
 Q5Require[Q5MatQ[z,Length[sg]]&&z==DiagonalMatrix[sg].z.DiagonalMatrix[sg],"V11 PPT repair parity/symmetry"];
 Do[ix=Flatten[Position[sg,s]];sh=If[Q5PSD[z[[ix,ix]]],0,Max[0,Q5SpectralUpper[-z[[ix,ix]]]]];
   Do[z[[j,j]]+=sh,{j,ix}];Q5Require[Q5PSD[z[[ix,ix]]],"V11 exact PPT shift failed"];AppendTo[shifts,sh],{s,{1,-1}}];
 <|"Matrix"->SparseArray[z],"Shifts"->shifts|>];
Q11DPSRepair[x_Association,m_Association,a_Association,zr_List] := Catch[Module[{q,n,d,w,dw,base,geo,zs={},shifts={},a0,anchor,an,raw0={},aLift={},g,sg1,sg2,one,two,ad,k,ok,eps,lo=0,hi=None,e,mat,matA,z0,ys,mu,b,full,lower,pf,vr,sz,y,trial,epsList,ar},
 q=Q5Verify[x];Q5Require[q["Status"]==="Verified"&&q["N"]==m["N"]&&MemberQ[{1,2},q["N"]],"V11 repair input"];
 n=q["N"];d=4^n;{w,dw}=Q5Fixture[x["fixture"]];Q5Require[Det[w]>0,"V11 repair full rank"];{w,dw}=Q5Tensor[w,dw,n];
 base=Q9EmbedNH[x];Q5Require[AssociationQ[base]&&KeyExistsQ[base,"Proof"],"V11 embed NH control"];
 geo=m["Geo"];Q5Require[Length[zr]==Length[geo]&&a["n"]===n,"V11 repair sector count/N"];
 a0=a;a0["history"]=First[Q5FixHistory[a["history"]]];
 anchor=<|"n"->n,"s"->IdentityMatrix[d],"h"->ConstantArray[0,{2,2}],"b"->{0,0},"mu"->2,"history"->Table[ConstantArray[0,{4^l,4^l}],{l,n-1}],"corrections"->ConstantArray[0,{3,d,d}]|>;
 Q5CheckDual[anchor,w,dw];mat=Q5Joint[a0,w,dw];matA=Q5Joint[anchor,w,dw];
 Do[g=geo[[i]];k=g["Dim"];sg1=m["Sectors"][[i]]["Signs1"];sg2=m["Sectors"][[i]]["Signs2"];
   Q5Require[Length[zr[[i]]]==2&&Dimensions[zr[[i,1]]]==={9 k,9 k}&&Dimensions[zr[[i,2]]]==={6 k,6 k},"V11 repair candidate dimensions"];
   one=Q11ShiftPSD[zr[[i,1]],sg1];two=Q11ShiftPSD[zr[[i,2]],sg2];
   If[m["Auxiliary"]==="PPT2",Q5Require[Q11Zero[one["Matrix"]],"V11 restricted auxiliary must stay zero"]];
   AppendTo[zs,{one["Matrix"],two["Matrix"]}];AppendTo[shifts,{one["Shifts"],two["Shifts"]}];
   ad=Q11DPSAdjoints[Q11Rep[mat,3,g["B"]],one["Matrix"],two["Matrix"],k];AppendTo[raw0,SparseArray[ad["Lift"]-ad["PPT1"]-ad["PPT2"]]];
   ad=Q11DPSAdjoints[Q11Rep[matA,3,g["B"]],SparseArray[{}, {9 k,9 k}],SparseArray[{}, {6 k,6 k}],k];AppendTo[aLift,ad["Lift"]];
   Q5Require[AllTrue[Q10SignBlocks[Last[aLift],sg2],Q5PSD],"V11 anchor representative PSD"],{i,Length[geo]}];
 ok=Function[t,And@@Table[With[{z=(1-t)raw0[[i]]+t aLift[[i]],sg=m["Sectors"][[i]]["Signs2"]},Q11ExactEqual[z,DiagonalMatrix[sg].z.DiagonalMatrix[sg]]&&AllTrue[Q10SignBlocks[z,sg],Q5PSD]],{i,Length[geo]}]];
 epsList=Join[{0},Table[1/10^j,{j,14,1,-1}],{1/2,1}];
 Do[If[ok[e],hi=e;Break[],lo=e],{e,epsList}];Q5Require[Q5RatQ[hi],"V11 no exact feasible anchor mix"];
 If[hi>0,Do[e=(lo+hi)/2;If[ok[e],hi=e,lo=e],{8}]];eps=hi;
 b=Association[Table[key->If[key==="n",n,If[key==="history",MapThread[(1-eps)#1+eps #2&,{a0[key],anchor[key]}],(1-eps)a0[key]+eps anchor[key]]],{key,Keys[anchor]}]];
 mu=Q5SpectralUpper[Q5TraceLast[b["s"]]+If[n==1,ConstantArray[0,{d/2,d/2}],KroneckerProduct[Last[b["history"]],IdentityMatrix[2]]]]/2;b["mu"]=mu;
 full={Q11LiftRep[MapThread[(1-eps)#1+eps #2&,{raw0,aLift}],6,geo],Q11LiftRep[(1-eps)zs[[All,1]],9,geo],Q11LiftRep[(1-eps)zs[[All,2]],6,geo]};full=Normal /@ full;
 lower=-Tr[b["h"]]-2^n mu;
 pf=Q5Wire[Join[<|"version"->"V9-rational-DPS2-lower-v1","n"->n,"fixture"->x["fixture"],"lower_witness"->b,"decomposition"->full,"lower"->lower|>,If[q["Type"]==="qcqc_advantage",KeyTake[x,{"upper_witness","upper"}],<||>]]];
 vr=Q9VerifyDPS2[pf];Q5Require[vr["Status"]==="Verified"&&vr["Lower"]==lower,"V11 full physical DPS reverify"];
 Join[If[lower>base["Result"]["Lower"],<|"Proof"->pf,"Result"->vr|>,base],<|"StepStatus"->If[lower>base["Result"]["Lower"],"Improved","RetainedPrior"],"RepairedLower"->lower,"RepairEpsilon"->eps,"PPTShifts"->shifts|>]],"Q5Cert"];
Q11DPSStep[x_Association,m_Association,prep_Association,den_Integer:10^12] := Catch[Module[{n=m["N"],sol,rules,rounded,a,zr,eq,cv,val,log,repair,raw},
 Q5Require[MemberQ[{1,2},n]&&Lookup[prep,"Status",None]==="Prepared"&&den>0,"V11 DPS solve guard"];
 Print["Q11 DPS solve ",{n,m["Auxiliary"],Length[m["Vars"]],Length /@ m["Cones"]}];
 sol=SemidefiniteOptimization[prep["Objective"],Join[Q11Constraint[#,"Sparse"]& /@ prep["Cones"],(#==0& /@ prep["Eq"])],m["Vars"],{"PrimalMinimumValue","PrimalMinimizerRules","DualMaximumValue"},Method->"MOSEK",PerformanceGoal->"Quality"];
 Q5Require[ListQ[sol]&&Length[sol]==3&&ListQ[sol[[2]]]&&SMUOpt$Finite[sol[[1]]]&&SMUOpt$Finite[sol[[3]]],"V11 DPS solver result"];
 rules=Dispatch[sol[[2]]];Q5Require[VectorQ[N[m["Vars"]/.rules],SMUOpt$Finite],"V11 DPS incomplete variable rules"];
 cv=Min[SMUOpt$MinEig /@ (N[Normal[#]/.rules]& /@ m["Cones"])];eq=If[m["Eq"]==={},0,Q2Max[N[m["Eq"]/.rules]]];val=N[m["Objective"]/.rules];
 log=<|"NumericLower"->-val,"ReportedOpposite"->-sol[[3]],"MinEigenvalue"->cv,"EqualityResidual"->eq,"Gap"->Abs[val-sol[[3]]],"Variables"->Length[m["Vars"]],"PSDDimensions"->(Length /@ m["Cones"]),"BuildSeconds"->m["BuildSeconds"]|>;
 Q5Require[SMUOpt$Finite[val]&&SMUOpt$Finite[cv]&&cv>=-10^-6&&eq<=10^-6&&Max[Abs[val-sol[[1]]],Abs[val-sol[[3]]]]<=10^-6 Max[1,Abs[val]],"V11 DPS numerical audit"];
 (* Round variable values, not each reconstructed matrix entry. Thus all exact
    symmetries and the affine physical structure hold after rounding. *)
 rounded=Dispatch[Thread[m["Vars"]->(Q5Round[#,den]& /@ (m["Vars"]/.rules))]];
 a=Join[Map[Function[t,(t/.s_SparseArray:>Normal[s])/.rounded],m["Data"]],<|"n"->n|>];zr=Table[Normal[z]/.rounded,{sector,m["Sectors"]},{z,Rest[sector["Z"]]}];
 repair=Q11DPSRepair[x,m,a,zr];
 Join[If[AssociationQ[repair],repair,<|"Status"->"Rejected","Reason"->"V11 DPS exact repair failed"|>],<|"Numeric"->log,"Candidate"->Q5Wire[<|"n"->n,"data"->a,"representative_auxiliary"->zr,"mode"->m["Auxiliary"],"denominator"->den|>]|>]],"Q5Cert"];
