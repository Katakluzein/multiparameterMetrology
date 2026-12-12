(* QCQC strict physical upper, spectral seed, and direct fixed-estimator SDP.
   Sup histories are not used here. Numeric moments are only seed proposals. *)
ClearAll[Q13TesterPSD,Q13QCValue,Q13VerifyUpper,Q13UpperProof,Q13PairCheck,Q13RepairHistories,Q13PSDmix,Q13RepairQC,Q13NumericMerge,Q13MomentSeed,Q13FixedModel,Q13FixedStep];
Q13TesterPSD[t_,n_,g_] := Q5MatQ[t,4^n]&&Q11ExactEqual[t,Q5Twirl[t,n]]&&AllTrue[g,Function[z,Q5PSD[Normal[Transpose[z["B"]].t.z["B"]]]]];
Q13QCValue[a_,w_,dw_,g_] := Module[{n=a["n"],d=Length[w],ts=a["testers"],ys=a["history"],e=a["estimates"],m,p,j,y},
 Q5Require[MemberQ[{1,2,3},n]&&d==4^n&&ListQ[ts]&&Length[ts]>0&&Length[ys]==n,"V13 QC dimensions"];m=Length[ts];Q5Require[MatrixQ[e,Q5RatQ]&&Dimensions[e]==={m,2},"V13 estimator shape"];
 Q5Require[AllTrue[ts,Q13TesterPSD[#,n,g]&],"V13 tester PSD/permutation invariance"];
 Do[y=ys[[l]];Q5Require[Q5MatQ[y,2 4^(l-1)]&&y==Q5Twirl[y,l-1,2]&&Q5PSD[y],"V13 QC history PSD/invariance"];
 Q5Require[If[l==1,Tr[y]==1,Q5TraceLast[y]==Q5Twirl[KroneckerProduct[ys[[l-1]],IdentityMatrix[2]],l-1]],"V13 QC causal equality"],{l,n}];
 Q5Require[Total[ts]==Q5Twirl[KroneckerProduct[Last[ys],IdentityMatrix[2]],n],"V13 QC top normalization"];
 p=Q5TraceProduct[w,#]& /@ ts;j=Table[Q5TraceProduct[z,t],{t,ts},{z,dw}];Q5Require[Min[p]>=0&&Total[p]==1&&Total[j]=={0,0}&&Transpose[e].p=={0,0}&&Transpose[e].j==IdentityMatrix[2],"V13 QC local unbiasedness/probabilities"];
 Sum[p[[k]] (e[[k]].e[[k]]),{k,m}]];
Options[Q13VerifyUpper]={"AllowN3"->False};
Q13VerifyUpper[x_Association,OptionsPattern[]] := Catch[Module[{n,a,w,dw,g,u,allow=OptionValue["AllowN3"]},
 Q5Require[Lookup[x,"version",None]==="V12-rational-QCQC-upper-v1","V13 upper wire version"];n=Q5Rat[x["n"]];Q13Guard[n,allow];
 a=Q5Parse[KeyTake[x["upper_witness"],{"n","history","testers","estimates"}]];Q5Require[a["n"]===n,"V13 upper N mismatch"];{w,dw}=Q5Fixture[x["fixture"]];{w,dw}=Q5Tensor[w,dw,n];g=Q12Geometry[n,"AllowN3"->allow];u=Q13QCValue[a,w,dw,g];Q5Require[u==Q5Rat[x["upper"]],"V13 stored upper mismatch"];
 <|"Status"->"Verified","N"->n,"Upper"->u|>],"Q5Cert"];
Q13UpperProof[meta_,a_,w_,dw_,g_] := Q5Wire[<|"version"->"V12-rational-QCQC-upper-v1","n"->a["n"],"fixture"->meta,"upper_witness"->a,"upper"->Q13QCValue[a,w,dw,g]|>];
Q13Parity[n_] := DiagonalMatrix[Q2Signs[2 n]];
Q13PairCheck[a_,w_,dw_] := Module[{n=a["n"],ts=a["testers"],e=a["estimates"],ys=a["history"],p,m},
 If[!EvenQ[Length[ts]]||Length[ts]==0||Length[ys]!=n,Return[False]];m=Length[ts]/2;p=Q13Parity[n];
 TrueQ[p.w.p==w&&p.dw[[1]].p==dw[[1]]&&p.dw[[2]].p==-dw[[2]]&&Dimensions[e]==={2 m,2}&&Drop[e,m]==({#[[1]],-#[[2]]}& /@ Take[e,m])&&Drop[ts,m]==(p.#.p& /@ Take[ts,m])&&And@@Table[With[{h=DiagonalMatrix[Q2Signs[2 l-1]]},h.ys[[l]].h==ys[[l]]],{l,n}]]];
(* Repair histories onto the exact affine QC chain, no PSD assumption. *)
Q13RepairHistories[yh_List,n_,den_] := Module[{ys={},y,h},Q5Require[Length[yh]==n,"V13 history input"];
 Do[h=DiagonalMatrix[Q2Signs[2 l-1]];y=Q5RoundTree[Normal[yh[[l]]],den];y=Q5Twirl[Q5Sym[(y+h.y.h)/2],l-1,2];y=If[l==1,y+(1-Tr[y]) IdentityMatrix[2]/2,y+KroneckerProduct[Q5Twirl[KroneckerProduct[Last[ys],IdentityMatrix[2]],l-1]-Q5TraceLast[y],IdentityMatrix[2]/2]];AppendTo[ys,y],{l,n}];ys];
(* Strictly positive anchors of known scales. Numeric min eig only proposes
   epsilon; exact check required on every tested matrix. *)
Q13PSDmix[mat_List,scales_List,check_] := Module[{prop,e,m,ok=False,out={},est,grid,chosen},
 Q5Require[Length[mat]==Length[scales]&&Min[scales]>0,"V13 mix anchor scales"];
 est=MapThread[Function[{a,s},With[{v=SMUOpt$MinEig[N[a]]},If[SMUOpt$Finite[v]&&v<0,-v/(N[s]-v),0]]],{mat,scales}];
 prop=Min[1,Ceiling[10^12 (Max[est]+10^-12)]/10^12];grid=Sort[DeleteDuplicates[Join[{0,prop},Select[Table[1/10^j,{j,12,1,-1}],#>=prop&],{1/2,1}]]];
 Do[m=MapThread[(1-e)#1+e #2 IdentityMatrix[Length[#1]]&,{mat,scales}];If[TrueQ[check[m]],ok=True;out=m;chosen=e;Break[]],{e,grid}];Q5Require[ok,"V13 PSD mix failed"];<|"Matrices"->out,"Epsilon"->chosen|>];
Options[Q13RepairQC]={"AllowN3"->False,"Denominator"->10^12};
Q13RepairQC[meta_Association,n_Integer,yh_List,first_List,OptionsPattern[]] := Catch[Module[{allow=OptionValue["AllowN3"],den=OptionValue["Denominator"],w,dw,g,d,m,p,ys,ts,def,r,yy,tt,ff,a,pf,v},
 Q13Guard[n,allow];Q5Require[Length[first]>0&&IntegerQ[den]&&den>0,"V13 repair shape"];{w,dw}=Q5Fixture[meta];{w,dw}=Q5Tensor[w,dw,n];g=Q12Geometry[n,"AllowN3"->allow];d=4^n;m=Length[first];p=Q13Parity[n];ys=Q13RepairHistories[yh,n,den];
 ts=Q5Twirl[Q5Sym[Q5RoundTree[Normal[#],den]],n]& /@ first;def=Q5Twirl[KroneckerProduct[Last[ys],IdentityMatrix[2]],n]-Total[ts]-p.Total[ts].p;Q5Require[def==p.def.p,"V13 QC parity defect"];ts=(#+def/(2 m)& /@ ts);
 r=Q13PSDmix[Join[ys,ts],Join[Table[1/2^l,{l,n}],ConstantArray[1/(2^n 2 m),m]],Function[z,AllTrue[Take[z,n],Q5PSD]&&AllTrue[Drop[z,n],Q13TesterPSD[#,n,g]&]]];
 yy=Take[r["Matrices"],n];tt=Drop[r["Matrices"],n];tt=Join[tt,(p.#.p& /@ tt)];ff=Q12Fisher[tt,w,dw];a=<|"n"->n,"history"->yy,"testers"->tt,"estimates"->ff["Estimates"]|>;
 Q5Require[Q13PairCheck[a,w,dw]&&Q13QCValue[a,w,dw,g]==ff["Value"],"V13 repaired protocol exact constraints"];
 pf=Q13UpperProof[meta,a,w,dw,g];v=Q13VerifyUpper[pf,"AllowN3"->allow];Q5Require[v["Status"]==="Verified","V13 QC reverify"];<|"Proof"->pf,"Result"->v,"RepairEpsilon"->r["Epsilon"]|>],"Q5Cert"];
(* Numeric greedy Fisher coarsening BEFORE rational repair. All merges are
   sums/orientation changes; score is not a proof. Exact final check above. *)
Q13NumericMerge[first_List,w_,dw_,p_,target_Integer] := Module[{ts=first,stats,f,best,choice,b,ff,v,i,j,sg},
 Q5Require[1<=target<=Length[ts],"V13 merge target"];stats=Q10PairStats[#,w,dw]& /@ ts;Q5Require[Min[stats[[All,1]]]>0,"V13 positive spectral probabilities"];f=Q10FisherDiag[stats];
 While[Length[ts]>target,best=Infinity;choice=None;Do[b=stats[[j]] {1,1,sg};ff=f-Q10MergeLoss[stats[[i]],b];v=Q10PairCost[ff];If[SMUOpt$Finite[v]&&v<best,best=v;choice={i,j,sg}],{i,1,Length[ts]-1},{j,i+1,Length[ts]},{sg,{1,-1}}];Q5Require[ListQ[choice],"V13 no nonsingular merge"];
 {i,j,sg}=choice;ts[[i]]=ts[[i]]+If[sg==1,ts[[j]],p.ts[[j]].p];ts=Delete[ts,j];stats[[i]]=stats[[i]]+stats[[j]] {1,1,sg};stats=Delete[stats,j];f=Q10FisherDiag[stats]];
 <|"First"->ts,"ProposalCost"->Q10PairCost[f]|>];
Options[Q13MomentSeed]={"AllowN3"->False,"Pairs"->12,"Angles"->24};
Q13MomentSeed[meta_Association,data_Association,OptionsPattern[]] := Catch[Module[{n=data["n"],allow=OptionValue["AllowN3"],target=OptionValue["Pairs"],angles=OptionValue["Angles"],w,dw,wn,dn,p,ys,xx,ev,vec,sx,ix,ops,first,stats,cost,ranked={},best=None,z,r,cur,k},
 Q13Guard[n,allow];Q5Require[IntegerQ[target]&&2<=target<=4^n&&IntegerQ[angles]&&4<=angles<=96,"V13 seed parameters"];
 {w,dw}=Q5Fixture[meta];{wn,dn}=Q5Tensor[w,dw,n];p=Q13Parity[n];ys=Q13RepairHistories[data["history"],n,10^12];
 (* Add a tiny interior anchor after exact repair, solely for spectral factorization. *)
 ys=Q13PSDmix[ys,Table[1/2^l,{l,n}],Function[z,AllTrue[z,Q5PSD]]]["Matrices"];ys=Table[(1-1/10^8) ys[[l]]+IdentityMatrix[Length[ys[[l]]]]/(10^8 2^l),{l,n}];
 xx=N[Q5Twirl[KroneckerProduct[Last[ys],IdentityMatrix[2]],n]];{ev,vec}=Eigensystem[Q5Sym[xx]];Q5Require[Min[ev]>0,"V13 positive X numerical factor"];
 sx=Transpose[vec].DiagonalMatrix[Sqrt[ev]].vec;ix=Transpose[vec].DiagonalMatrix[1/Sqrt[ev]].vec;ops=(Q5Sym[ix.N[#].ix]& /@ Take[data["blocks"],2]);
 Do[{ev,vec}=Eigensystem[Q5Sym[N[Cos[Pi k/angles] ops[[1]]+Sin[Pi k/angles] ops[[2]]]]];first=(N[Q5Twirl[Outer[Times,#,#]/2,n]]& /@ (sx.#& /@ vec));stats=Q10PairStats[#,N[wn],N[dn]]& /@ first;
 If[Min[stats[[All,1]]]<=0,Continue[]];cost=Q10PairCost[Q10FisherDiag[stats]];If[SMUOpt$Finite[cost],AppendTo[ranked,{cost,k,first}]],{k,0,angles-1}];
 Do[z=Catch[Q13NumericMerge[cur[[3]],N[wn],N[dn],p,target],"Q5Cert"];If[!AssociationQ[z]||!KeyExistsQ[z,"First"],Continue[]];r=Q13RepairQC[meta,n,ys,z["First"],"AllowN3"->allow];
 If[AssociationQ[r]&&KeyExistsQ[r,"Proof"]&&(best===None||r["Result"]["Upper"]<best["Result"]["Upper"]),best=Join[r,<|"AngleIndex"->cur[[2]],"ProposalCost"->z["ProposalCost"],"Pairs"->target|>]],{cur,Take[SortBy[ranked,First],UpTo[3]]}];
 Q5Require[AssociationQ[best],"V13 spectral seed failed exact repair"];best],"Q5Cert"];
Options[Q13FixedModel]={"AllowN3"->False};
Q13FixedModel[x_Association,OptionsPattern[]] := Catch[Module[{allow=OptionValue["AllowN3"],q,n,w,dw,a,p,d,m,e,first={},ys={},vars={},z,eq={},cones={},g,all,pr,j,obj,tm=AbsoluteTime[],b},
 q=Q13VerifyUpper[x,"AllowN3"->allow];Q5Require[q["Status"]==="Verified","V13 fixed seed not verified"];n=q["N"];d=4^n;p=Q13Parity[n];{w,dw}=Q5Fixture[x["fixture"]];{w,dw}=Q5Tensor[w,dw,n];g=Q12Geometry[n,"AllowN3"->allow];a=Q5Parse[KeyTake[x["upper_witness"],{"n","history","testers","estimates"}]];Q5Require[Q13PairCheck[a,w,dw],"V13 fixed requires exact paired seed"];e=a["estimates"];m=Length[e]/2;
 Do[z=Q4OrbitVar[n,False,0,Range[d]];AppendTo[first,z["M"]];vars=Join[vars,z["Vars"]];cones=Join[cones,Table[b=gg["B"];SparseArray[Transpose[b].z["M"].b],{gg,g}]],{m}];
 Do[z=Q13HistVar[l];AppendTo[ys,z["M"]];vars=Join[vars,z["Vars"]];cones=Join[cones,Q13HistoryCones[z["M"],l]];eq=Join[eq,If[l==1,{Tr[z["M"]]-1},Flatten[Normal[Q4TrLast[z["M"]]-Q5Twirl[KroneckerProduct[ys[[l-1]],IdentityMatrix[2]],l-1]]]]],{l,n}];
 all=Join[first,(p.#.p& /@ first)];eq=Join[eq,Flatten[Normal[Total[all]-Q5Twirl[KroneckerProduct[Last[ys],IdentityMatrix[2]],n]]]];
 pr=Q5TraceProduct[w,#]& /@ all;j=Table[Q5TraceProduct[v,t],{t,all},{v,dw}];eq=Join[eq,Transpose[e].pr,Flatten[Transpose[e].j-IdentityMatrix[2]]];obj=Sum[(e[[i]].e[[i]]) pr[[i]],{i,2 m}];
 eq=DeleteDuplicates[Select[Expand /@ eq,!TrueQ[#==0]&]];Q5Require[DuplicateFreeQ[vars]&&!AnyTrue[eq,NumberQ],"V13 fixed affine model"];
 <|"N"->n,"Side"->"QCFixed","Reduction"->"Block","Vars"->vars,"Eq"->eq,"Cones"->cones,"Objective"->Expand[obj],"Data"-><|"first"->first,"history"->ys|>,"First"->first,"History"->ys,"Outcomes"->2 m,"BuildSeconds"->AbsoluteTime[]-tm|>],"Q5Cert"];
Options[Q13FixedStep]={"AllowN3"->False};
Q13FixedStep[x_Association,OptionsPattern[]] := Catch[Module[{allow=OptionValue["AllowN3"],q,m,r,z,best},q=Q13VerifyUpper[x,"AllowN3"->allow];Q5Require[q["Status"]==="Verified","V13 fixed prior"];
 m=Q13FixedModel[x,"AllowN3"->allow];Q5Require[AssociationQ[m]&&KeyExistsQ[m,"Cones"],"V13 fixed build"];
 r=Q13Solve[m,"AllowN3"->allow];Q5Require[r["Status"]==="NumericProposal","V13 fixed solve failed"];
 z=Q13RepairQC[x["fixture"],q["N"],r["Data"]["history"],r["Data"]["first"],"AllowN3"->allow];
 best=If[AssociationQ[z]&&KeyExistsQ[z,"Proof"]&&z["Result"]["Upper"]<q["Upper"],Join[z,<|"StepStatus"->"Improved"|>],<|"Proof"->x,"Result"->q,"StepStatus"->"RetainedPrior","RepairStatus"->If[AssociationQ[z],Lookup[z,"Status","NonImproving"],"Rejected"]|>];Join[best,<|"Numeric"->r["Audit"],"Candidate"->r["Data"]|>]],"Q5Cert"];
