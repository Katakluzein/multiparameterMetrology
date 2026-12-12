(* Compact lower-only certificate. All physical causal constraints retained.
   No full 6d/9d auxiliary matrix is materialized during verification. *)
ClearAll[Q12Adjoints,Q12CompactLower,Q12VerifyCompact,Q12CompactFromFull,Q12VerifyUpper,Q12Compare,Q12DPSModel];
Q12Adjoints[mat_,z1_,z2_,k_Integer] := Module[{e,rr,out={},i,j,a,b,p,q,lift},
 Q5Require[k>0&&Dimensions[mat]==={3 k,3 k}&&Dimensions[z1]==={9 k,9 k}&&Dimensions[z2]==={6 k,6 k},"V12 adjoint dimensions"];
 e=KroneckerProduct[Q7SymEmbedding[],IdentityMatrix[k,SparseArray]];rr=Most[ArrayRules[SparseArray[mat]]];
 Do[{i,j}=First[rule];a=Quotient[i-1,k];b=Quotient[j-1,k];p=Mod[i-1,k];q=Mod[j-1,k];Do[AppendTo[out,{(3 a+h) k+p+1,(3 b+h) k+q+1}->Last[rule]],{h,0,2}],{rule,rr}];
 lift=SparseArray[out,{9 k,9 k}];<|"Lift"->SparseArray[Transpose[e].lift.e],"PPT1"->SparseArray[Transpose[e].Q2PT[z1,{3,3,k},{1}].e],"PPT2"->Q2PT[z2,{6,k},{1}]|>];
Q12CompactLower[a_Association,z_List,w_,dw_,geo_List] := Module[{n=a["n"],d=Length[w],s,h,b,mu,ys,ks,top,mat,p,rep,ad,z0,k,sg1,sg2},
 {s,h,b,mu,ys,ks}=Lookup[a,{"s","h","b","mu","history","corrections"}];
 Q5Require[MemberQ[{1,2,3},n]&&d==4^n&&Q5MatQ[s,d]&&s==Q5Twirl[s,n]&&MatrixQ[h,Q5RatQ]&&Dimensions[h]==={2,2}&&VectorQ[b,Q5RatQ]&&Length[b]==2&&Q5RatQ[mu]&&ListQ[ys]&&Length[ys]==n-1&&ListQ[ks]&&Length[ks]==3,"V12 physical witness dimensions/invariance"];
 Q5Require[AllTrue[ks,MatrixQ[#,Q5RatQ]&&Dimensions[#]==={d,d}&&#==-Transpose[#]&&#==Q5Twirl[#,n]&],"V12 skew/invariance"];
 mat=Q5Joint[a,w,dw];p=DiagonalMatrix[Q12ExpandAux[Q2Signs[2 n],3]];
 Q5Require[Q5MatQ[mat,3 d]&&Q12Invariant[mat,3,d,Q4Perms[n]]&&Q11ExactEqual[mat,p.mat.p],"V12 physical joint symmetry"];
 Q5Require[Length[z]==Length[geo],"V12 sector count"];
 Do[k=geo[[i]]["Dim"];sg1=Q12ExpandAux[geo[[i]]["Signs"],9];sg2=Q12ExpandAux[geo[[i]]["Signs"],6];
  Q5Require[ListQ[z[[i]]]&&Length[z[[i]]]==2&&Q12RepPSD[z[[i,1]],sg1]&&Q12RepPSD[z[[i,2]],sg2],"V12 auxiliary PSD/parity sector "<>ToString[i]];
  rep=Q12Rep[mat,3,geo[[i]]];ad=Q12Adjoints[rep,z[[i,1]],z[[i,2]],k];z0=ad["Lift"]-ad["PPT1"]-ad["PPT2"];
  Q5Require[Q12RepPSD[z0,sg2],"V12 eliminated Z0 PSD sector "<>ToString[i]],{i,Length[geo]}];
 top=2 mu IdentityMatrix[d/2]-Q5TraceLast[s];Do[Q5Require[Q5MatQ[ys[[l]],4^l]&&Q5PSD[top-KroneckerProduct[ys[[l]],IdentityMatrix[2]]],"V12 fixed causal cone "<>ToString[l+1]];top=Q5TraceLast[ys[[l]]],{l,n-1,1,-1}];
 Q5Require[Q5PSD[top],"V12 initial causal cone"];-Tr[h]-2^n mu];
Options[Q12VerifyCompact]={"AllowN3"->False};
Q12VerifyCompact[x_Association,OptionsPattern[]] := Catch[Module[{n,w,dw,a,z,l,g},
 Q5Require[Lookup[x,"version",None]==="V12-rational-sector-DPS2-lower-v1"&& !KeyExistsQ[x,"upper_witness"],"V12 lower-only wire version"];
 n=Q5Rat[Lookup[x,"n",None]];Q5Require[MemberQ[{1,2,3},n]&&(n<3||TrueQ[OptionValue["AllowN3"]]),"V12 lower N3/N4 blocked"];g=Q12Geometry[n,"AllowN3"->OptionValue["AllowN3"]];
 {w,dw}=Q5Fixture[x["fixture"]];{w,dw}=Q5Tensor[w,dw,n];a=Q5Parse[KeyTake[x["lower_witness"],{"n","s","history","h","b","mu","corrections"}]];
 Q5Require[a["n"]===n,"V12 witness N"];z=Q5Parse[x["representative_auxiliary"]];l=Q12CompactLower[a,z,w,dw,g];Q5Require[Q5Rat[x["lower"]]==l,"V12 stored lower mismatch"];
 <|"Status"->"Verified","N"->n,"Lower"->l,"StrictAdvantage"->False|>],"Q5Cert"];
(* Existing full N<=2 proof -> compact proof. Require exact lift equality;
   this rejects inputs outside the sector restriction instead of silently twirling. *)
Q12CompactFromFull[x_Association] := Catch[Module[{q,n,g,z,reps,p,r},
 q=Q9VerifyDPS2[x];Q5Require[q["Status"]==="Verified"&&MemberQ[{1,2},q["N"]],"V12 source full proof"];n=q["N"];g=Q12Geometry[n];z=Q5Parse[x["decomposition"]];
 reps=Table[Table[Q12Rep[z[[j]],{6,9,6}[[j]],sector],{j,3}],{sector,g}];
 Do[Q5Require[Q11ExactEqual[Q12Lift[reps[[All,j]],{6,9,6}[[j]],g],z[[j]]],"V12 source not invariant"],{j,3}];
 p=Q5Wire[Join[KeyTake[x,{"n","fixture","lower_witness","lower"}],<|"version"->"V12-rational-sector-DPS2-lower-v1","representative_auxiliary"->Map[Normal,Rest /@ reps,{2}]|>]];r=Q12VerifyCompact[p];Q5Require[r["Status"]==="Verified"&&r["Lower"]==q["Lower"],"V12 compact reverify"];<|"Proof"->p,"Result"->r|>],"Q5Cert"];
Options[Q12VerifyUpper]={"AllowN3"->False};
Q12VerifyUpper[x_Association,OptionsPattern[]] := Catch[Module[{n,a,w,dw,u},
 Q5Require[Lookup[x,"version",None]==="V12-rational-QCQC-upper-v1","V12 upper-only wire version"];n=Q5Rat[x["n"]];Q5Require[MemberQ[{1,2,3},n]&&(n<3||TrueQ[OptionValue["AllowN3"]]),"V12 upper N3/N4 blocked"];
 {w,dw}=Q5Fixture[x["fixture"]];{w,dw}=Q5Tensor[w,dw,n];a=Q5Parse[KeyTake[x["upper_witness"],{"n","history","testers","estimates"}]];Q5Require[a["n"]===n,"V12 upper witness N"];u=Q5CheckQC[a,w,dw];Q5Require[u==Q5Rat[x["upper"]],"V12 stored upper mismatch"];<|"Status"->"Verified","N"->n,"Upper"->u|>],"Q5Cert"];
Options[Q12Compare]={"AllowN3"->False};
Q12Compare[up_Association,lo_Association,OptionsPattern[]] := Catch[Module[{n,a,b,pt},
 n=Q5Rat[up["n"]];Q5Require[n==Q5Rat[lo["n"]]&&MemberQ[{1,2,3},n]&&(n<3||TrueQ[OptionValue["AllowN3"]]),"V12 compare N/authorization"];
 pt=Function[x,{x["fixture"]["name"],Q5Rat /@ Lookup[x["fixture"],{"r","q","mix"}]}];Q5Require[pt[up]===pt[lo],"V12 different physical points"];
 a=Q12VerifyUpper[up,"AllowN3"->OptionValue["AllowN3"]];b=Q12VerifyCompact[lo,"AllowN3"->OptionValue["AllowN3"]];Q5Require[a["Status"]==="Verified"&&b["Status"]==="Verified","V12 one side rejected"];
 Q5Require[n==3||b["Lower"]<=a["Upper"],"V12 N<=2 weak-duality contradiction"];<|"Status"->"Verified","N"->n,"Upper"->a["Upper"],"Lower"->b["Lower"],"Margin"->b["Lower"]-a["Upper"],"StrictAdvantage"->(n==3&&b["Lower"]>a["Upper"])|>],"Q5Cert"];
(* Construction only. N3 opt-in; separate solve function in module 45. *)
Options[Q12DPSModel]={"Auxiliary"->"PPT2","AllowN3"->False};
Q12DPSModel[meta_Association,n_Integer,OptionsPattern[]] := Catch[Module[{mode=OptionValue["Auxiliary"],g,w,dw,m,mat,vars,cones={},sectors={},k,sg1,sg2,z1,z2,ad,z0,tm=AbsoluteTime[],p,rep},
 Q5Require[MemberQ[{"Both","PPT2"},mode],"V12 mode"];g=Q12Geometry[n,"AllowN3"->OptionValue["AllowN3"]];{w,dw}=Q5Fixture[meta];Q5Require[Det[w]>0,"V12 full-rank model only"];
 m=Q12PhysicalDual[w,dw,n,"AllowN3"->OptionValue["AllowN3"]];Q5Require[AssociationQ[m],"V12 physical model"];mat=m["Blocks"];vars=m["Vars"];Q5Require[Q12CheckBlocks[mat,n],"V12 exact physical symmetry"];
 Do[k=sector["Dim"];sg1=Q12ExpandAux[sector["Signs"],9];sg2=Q12ExpandAux[sector["Signs"],6];rep=Q12ProjectBlocks[mat,sector];
 z1=If[mode==="Both",Q10SymSignVar[sg1],<|"M"->SparseArray[{}, {9 k,9 k}],"Vars"->{}|>];z2=Q10SymSignVar[sg2];ad=Q12Adjoints[rep,z1["M"],z2["M"],k];z0=SparseArray[ad["Lift"]-ad["PPT1"]-ad["PPT2"]];
 Q5Require[Q11ExactEqual[z0,Transpose[z0]]&&Q11ExactEqual[z0,DiagonalMatrix[sg2].z0.DiagonalMatrix[sg2]],"V12 eliminated Z0 symmetry"];
 cones=Join[cones,Q10SignBlocks[z0,sg2],If[mode==="Both",Q10SignBlocks[z1["M"],sg1],{}],Q10SignBlocks[z2["M"],sg2]];AppendTo[sectors,<|"Z"->{z0,z1["M"],z2["M"]},"Signs1"->sg1,"Signs2"->sg2|>];vars=Join[vars,z1["Vars"],z2["Vars"]],{sector,g}];
 cones=Join[cones,Flatten[Q4PlainCones[#,True]& /@ m["HistoryRaw"],1]];Q5Require[DuplicateFreeQ[vars],"V12 duplicate variables"];
 <|"N"->n,"Vars"->vars,"Objective"->m["Objective"],"Eq"->m["Eq"],"Data"->m["Data"],"Geo"->g,"Sectors"->sectors,"Cones"->cones,"PhysicalVariables"->Length[m["Vars"]],"Auxiliary"->mode,"BuildSeconds"->AbsoluteTime[]-tm|>],"Q5Cert"];
