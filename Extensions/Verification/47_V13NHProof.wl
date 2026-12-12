(* Exact NH lower-only certificate. All original fixed-order causal cones
   checked. Compact PSD is valid ONLY after full physical invariance checks. *)
ClearAll[Q13DualBlocks,Q13DualValue,Q13VerifyLower,Q13LowerProof,Q13RepairDual,Q13Compare];
Q13DualBlocks[a_,w_,dw_] := Module[{d=Length[w],b,h,k,c,bl},
 {b,h,k}=Lookup[a,{"b","h","corrections"}];c=Table[(b[[i]] w+Sum[h[[i,j]] dw[[j]],{j,2}])/2+k[[i]],{i,2}];
 {{a["s"],c[[1]],c[[2]]},{Transpose[c[[1]]],w,k[[3]]},{Transpose[c[[2]]],Transpose[k[[3]]],w}}];
Q13DualValue[a_,w_,dw_,geo_] := Module[{n=a["n"],d=Length[w],s,h,b,mu,ys,ks,bl,top},
 {s,h,b,mu,ys,ks}=Lookup[a,{"s","h","b","mu","history","corrections"}];
 Q5Require[MemberQ[{1,2,3},n]&&d==4^n&&Q5MatQ[s,d]&&MatrixQ[h,Q5RatQ]&&Dimensions[h]==={2,2}&&VectorQ[b,Q5RatQ]&&Length[b]==2&&Q5RatQ[mu]&&ListQ[ys]&&Length[ys]==n-1&&ListQ[ks]&&Length[ks]==3,"V13 NH dual witness shape"];
 Q5Require[AllTrue[ks,MatrixQ[#,Q5RatQ]&&Dimensions[#]==={d,d}&&#==-Transpose[#]&],"V13 NH skew corrections"];
 bl=Q13DualBlocks[a,w,dw];Q5Require[Q12CheckBlocks[bl,n],"V13 exact physical parity/permutation invariance"];
 Do[Q5Require[Q12RepPSD[Q12ProjectBlocks[bl,g],Q12ExpandAux[g["Signs"],3]],"V13 NH joint representative PSD"],{g,geo}];
 top=2 mu IdentityMatrix[d/2]-Q5TraceLast[s];Do[Q5Require[Q5MatQ[ys[[l]],4^l]&&Q5PSD[top-KroneckerProduct[ys[[l]],IdentityMatrix[2]]],"V13 fixed-order Sup causal PSD level "<>ToString[l+1]];top=Q5TraceLast[ys[[l]]],{l,n-1,1,-1}];
 Q5Require[Q5PSD[top],"V13 Sup initial cone"];-Tr[h]-2^n mu];
Options[Q13VerifyLower]={"AllowN3"->False};
Q13VerifyLower[x_Association,OptionsPattern[]] := Catch[Module[{n,a,w,dw,g,l,allow=OptionValue["AllowN3"]},
 Q5Require[Lookup[x,"version",None]==="V13-rational-Sup-NH-lower-v1"&&!KeyExistsQ[x,"upper_witness"]&&!KeyExistsQ[x,"representative_auxiliary"]&&!KeyExistsQ[x,"decomposition"],"V13 NH lower-only schema"];
 n=Q5Rat[x["n"]];Q13Guard[n,allow];a=Q5Parse[KeyTake[x["lower_witness"],{"n","s","history","h","b","mu","corrections"}]];Q5Require[a["n"]===n,"V13 lower N mismatch"];
 {w,dw}=Q5Fixture[x["fixture"]];Q5Require[Det[w]>0,"V13 full rank only"];{w,dw}=Q5Tensor[w,dw,n];g=Q12Geometry[n,"AllowN3"->allow];l=Q13DualValue[a,w,dw,g];Q5Require[Q5Rat[x["lower"]]==l,"V13 lower scalar mismatch"];
 <|"Status"->"Verified","N"->n,"Lower"->l,"Bound"->"NH"|>],"Q5Cert"];
Q13LowerProof[meta_,a_,w_,dw_,geo_] := Q5Wire[<|"version"->"V13-rational-Sup-NH-lower-v1","n"->a["n"],"fixture"->meta,"lower_witness"->a,"lower"->Q13DualValue[a,w,dw,geo]|>];
(* Complete a fixed-order history by exact saturation of all intermediate
   traces. This is an affine repair, not an assumption of S3 symmetry. *)
Q13HistorySaturate[ys_List] := Module[{out={},rhs,y},Do[y=Q5Sym[z];rhs=If[out==={},ConstantArray[0,{Length[y]/2,Length[y]/2}],KroneckerProduct[Last[out],IdentityMatrix[2]]];AppendTo[out,y+KroneckerProduct[rhs-Q5TraceLast[y],IdentityMatrix[2]/2]],{z,ys}];out];
(* Local Schur repair: keep h,b and the first two skew corrections. Shrink
   only K23 until the bottom is PD. Solve on representative coordinates,
   lift with the verified mixed-copy weight. Round and add a rigorous norm
   bound for the rounding error. A full anchor mix remains a backup. *)
Options[Q13RepairDual]={"AllowN3"->False,"Denominator"->10^12};
Q13RepairDual[meta_Association,data_Association,OptionsPattern[]] := Catch[Module[{n=data["n"],allow=OptionValue["AllowN3"],den=OptionValue["Denominator"],w,dw,d,g,a,ys,cy,bl,parts,c,b,k,reps={},s,x,v,best=None,e,raw,anchor,build,lo,mu,pf,t,ev,ss,ok,candidates={},r,sg,mine},
 Q13Guard[n,allow];Q5Require[IntegerQ[den]&&den>0,"V13 repair denominator"];{w,dw}=Q5Fixture[meta];Q5Require[Det[w]>0,"V13 repair full rank"];{w,dw}=Q5Tensor[w,dw,n];d=Length[w];g=Q12Geometry[n,"AllowN3"->allow];
 a=Q5RoundTree[data,den];a["s"]=Q5Twirl[Q5Sym[a["s"]],n];a["corrections"]=(Q5Twirl[(#-Transpose[#])/2,n]& /@ a["corrections"]);
 ys=Q13HistorySaturate[a["history"]];cy=If[n==1,ConstantArray[0,{d/2,d/2}],KroneckerProduct[Last[ys],IdentityMatrix[2]]];a["history"]=ys;bl=Q13DualBlocks[a,w,dw];Q5Require[Q12CheckBlocks[bl,n],"V13 rounded candidate parity/invariance"];
 (* Check rounded original with exact causal repair first; keep the best. *)
 x=Join[a,<|"mu"->Q5SpectralUpper[Q5TraceLast[a["s"]]+cy]/2|>];v=Catch[Q13DualValue[x,w,dw,g],"Q5Cert"];If[Q5RatQ[v],best=<|"Witness"->x,"Value"->v,"Method"->"RoundedOriginal","Shrink"->0|>];
 (* Rank a small set of shrink values numerically. For each representative,
    the bottom block is 2k by 2k. Scores are proposals only. *)
 parts=Table[With[{bb=g0["B"]},{Normal[Transpose[bb].w.bb],Normal[Transpose[bb].a["corrections"][[3]].bb],Normal[Join[Transpose[bb].bl[[1,2]].bb,Transpose[bb].bl[[1,3]].bb,2]]}],{g0,g}];
 Do[ok=True;reps={};Do[c=ArrayFlatten[{{part[[1]],(1-e)part[[2]]},{-(1-e)part[[2]],part[[1]]}}];b=part[[3]];If[SMUOpt$MinEig[N[c]]<=0,ok=False;Break[]];ss=Quiet[Check[N[b].LinearSolve[N[c],Transpose[N[b]]],$Failed]];If[!MatrixQ[ss,SMUOpt$Finite],ok=False;Break[]];AppendTo[reps,Q5Sym[ss]],{part,parts}];
 If[ok,s=Normal[Q12Lift[reps,1,g]];t=Quiet[Check[Max[Eigenvalues[N[Q5Sym[Q5TraceLast[s]+cy]]]],$Failed]];If[SMUOpt$Finite[t],AppendTo[candidates,{-N[Tr[a["h"]]]-2^(n-1) t,e}]]],{e,Join[{0},Table[1/10^j,{j,12,1,-1}],{1/2,1}]}];
 Do[e=Last[r];ok=True;reps={};Do[c=ArrayFlatten[{{part[[1]],(1-e)part[[2]]},{-(1-e)part[[2]],part[[1]]}}];b=part[[3]];If[!Q5PSD[c]||Det[c]==0,ok=False;Break[]];AppendTo[reps,Q5Sym[b.LinearSolve[c,Transpose[b]]]],{part,parts}];If[!ok,Continue[]];
 s=Q5Twirl[Q5RoundMat[Normal[Q12Lift[reps,1,g]],den]+d IdentityMatrix[d]/(2 den),n];mu=Q5SpectralUpper[Q5TraceLast[s]+cy]/2;
 x=Join[a,<|"s"->s,"mu"->mu,"corrections"->ReplacePart[a["corrections"],3->(1-e)a["corrections"][[3]]]|>];v=Catch[Q13DualValue[x,w,dw,g],"Q5Cert"];
 If[Q5RatQ[v]&&(best===None||v>best["Value"]),best=<|"Witness"->x,"Value"->v,"Method"->"RepresentativeSchur","Shrink"->e|>],{r,Take[Reverse[Sort[candidates]],UpTo[3]]}];
 (* Backup: exact convex mix, fixed lower blocks W unchanged. Histories
    are saturated first and mu recomputed; only test joint then causal. *)
 anchor=<|"n"->n,"s"->IdentityMatrix[d],"h"->ConstantArray[0,{2,2}],"b"->{0,0},"mu"->2,"history"->Table[ConstantArray[0,{4^l,4^l}],{l,n-1}],"corrections"->ConstantArray[0,{3,d,d}]|>;
 If[best===None,Do[x=Association[Table[key->If[key==="n",n,(1-e)a[key]+e anchor[key]],{key,Keys[anchor]}]];x["mu"]=Q5SpectralUpper[Q5TraceLast[x["s"]]+(1-e)cy]/2;v=Catch[Q13DualValue[x,w,dw,g],"Q5Cert"];
 If[Q5RatQ[v],best=<|"Witness"->x,"Value"->v,"Method"->"AnchorMix","Shrink"->e|>;Break[]],{e,Join[{0},Table[1/10^j,{j,12,1,-1}],{1/2,1}]}]];
 Q5Require[AssociationQ[best],"V13 lower exact repair failed"];pf=Q13LowerProof[meta,best["Witness"],w,dw,g];v=Q13VerifyLower[pf,"AllowN3"->allow];Q5Require[v["Status"]==="Verified","V13 lower reverify"];
 <|"Proof"->pf,"Result"->v,"Repair"->KeyDrop[best,{"Witness","Value"}]|>],"Q5Cert"];
Options[Q13Compare]={"AllowN3"->False};
Q13Compare[up_Association,lo_Association,OptionsPattern[]] := Catch[Module[{a,b,n=Q5Rat[up["n"]],allow=OptionValue["AllowN3"]},Q13Guard[n,allow];Q5Require[n==Q5Rat[lo["n"]]&&Q12Point[up]===Q12Point[lo],"V13 N/fixture mismatch"];
 a=Q13VerifyUpper[up,"AllowN3"->allow];b=Q13VerifyLower[lo,"AllowN3"->allow];Q5Require[a["Status"]==="Verified"&&b["Status"]==="Verified","V13 one side rejected"];Q5Require[n==3||b["Lower"]<=a["Upper"],"V13 N<=2 weak duality contradiction"];
 <|"Status"->"Verified","N"->n,"Upper"->a["Upper"],"Lower"->b["Lower"],"Margin"->b["Lower"]-a["Upper"],"StrictAdvantage"->(n==3&&b["Lower"]>a["Upper"]),"Bound"->"NH"|>],"Q5Cert"];
