(* V17: fixed-order NH and realizable Sup protocols. Full rank real parity
   fixtures only; NO slot twirl on FO variables or Sup intermediate history.
   Every physical N3 entry requires AllowN3; no execution on load. *)
ClearAll[Q17PlainVar,Q17FOCones,Q17FOModel,Q17FOValue,Q17VerifyFO,Q17RepairFO,Q17FixedHistories,Q17SupValue,Q17VerifySupUpper,Q17RepairSup,Q17SupMoment];
Q17PlainVar[n_,skew_,target_] := Module[{d=4^n,sg=Q2Signs[2 n],rr={},vs={},v},
 Do[If[sg[[i]] sg[[j]]!=target||(TrueQ[skew]&&i==j),Continue[]];v=Unique["q17fo$"];AppendTo[vs,v];AppendTo[rr,{i,j}->v];If[i!=j,AppendTo[rr,{j,i}->If[TrueQ[skew],-v,v]]],{i,d},{j,i,d}];
 <|"M"->SparseArray[rr,{d,d}],"Vars"->vs|>];
(* Direct joint parity assembly. Index each physical parity sector separately
   rather than forming a full 3d-by-3d symbolic array. Congruence t optional. *)
Q17FOCones[bl_,n_,t_] := Module[{sg=Q2Signs[2 n],as={1,1,-1},bs,ix,cs={},q,sub,p},
 p=DiagonalMatrix[sg];Q5Require[Q11ExactEqual[p.t,t.p]&&And@@Flatten[Table[Q11ExactEqual[bl[[i,j]],Transpose[bl[[j,i]]]]&&Q11ExactEqual[p.bl[[i,j]].p,as[[i]] as[[j]] bl[[i,j]]],{i,3},{j,3}]],"FO exact joint parity and symmetry"];
 Do[ix=Table[Flatten[Position[sg,q as[[i]]]],{i,3}];bs={IdentityMatrix[4^n,SparseArray],t,t};
 sub=Table[With[{b=bs[[i,All,ix[[i]]]],c=bs[[j,All,ix[[j]]]]},SparseArray[Transpose[b].bl[[i,j]].c]],{i,3},{j,3}];
 AppendTo[cs,SparseArray[ArrayFlatten[sub]]],{q,{1,-1}}];cs];
Options[Q17FOModel]={"AllowN3"->False,"Saturate"->True,"Whiten"->True};
Q17FOModel[meta_Association,n_Integer,OptionsPattern[]] := Catch[Module[{allow=OptionValue["AllowN3"],w,dw,wn,dn,d,sg={1,1,-1},vars={},add,s,h,b,mu,bl,cors={},k,v,ys,top,raw={},eq={},cs,t,sc,hv,elim,rr,rank=0,dat,tm=AbsoluteTime[]},
 Q13Guard[n,allow];{w,dw}=Q15FullRank[meta];{wn,dn}=Q5Tensor[w,dw,n];d=4^n;
 add[z_] := (vars=Join[vars,z["Vars"]];z["M"]);
 s=add[Q17PlainVar[n,False,1]];h=DiagonalMatrix[Table[Unique["q17h$"],{2}]];b={Unique["q17b$"],0};mu=Unique["q17mu$"];vars=Join[vars,Diagonal[h],{First[b],mu}];
 bl=Table[SparseArray[{}, {d,d}],{3},{3}];bl[[1,1]]=s;bl[[2,2]]=wn;bl[[3,3]]=wn;
 Do[k=add[Q17PlainVar[n,True,sg[[i]] sg[[j]]]];AppendTo[cors,k];v=If[i==1,(b[[j-1]] wn+Sum[h[[j-1,l]] dn[[l]],{l,2}])/2,SparseArray[{}, {d,d}]];bl[[i,j]]=SparseArray[v+k];bl[[j,i]]=Transpose[bl[[i,j]]],{i,2},{j,i+1,3}];
 ys=Table[add[Q4HistVar[4^l,True]],{l,n-1}];top=2 mu IdentityMatrix[d/2,SparseArray]-Q4TrLast[s];
 Do[AppendTo[raw,If[l==1,top,top-KroneckerProduct[ys[[l-1]],IdentityMatrix[2,SparseArray]]]];If[l>1,top=Q4TrLast[ys[[l-1]]]],{l,n,1,-1}];
 dat=<|"s"->s,"history"->ys,"h"->h,"b"->b,"mu"->mu,"corrections"->cors|>;
 t=IdentityMatrix[d,SparseArray];If[TrueQ[OptionValue["Whiten"]],sc=Q5ReferenceFactor[w,1/100];Q5Require[AssociationQ[sc],"FO congruence"];t=Q5Kron[ConstantArray[sc["Dual"],n]]];
 cs=Q17FOCones[bl,n,t];
 If[TrueQ[OptionValue["Saturate"]],eq=DeleteDuplicates[Select[Expand /@ Flatten[Normal /@ Rest[raw]],!TrueQ[#==0]&]];hv=Select[vars,!FreeQ[Normal /@ ys,#]&];elim=Q5Eliminate[eq,hv];Q5Require[AssociationQ[elim]&&elim["Rank"]==Switch[n,1,0,2,2,3,22],"FO saturation rank"];rank=elim["Rank"];rr=Dispatch[elim["Rules"]];Q5Require[AllTrue[eq,TrueQ[Expand[#/.rr]==0]&],"FO exact saturation"];vars=Select[vars,!MemberQ[First /@ elim["Rules"],#]&];dat=Map[Q15Sub[#,rr]&,dat];raw=Q15Sub[raw,rr];Q5Require[AllTrue[Rest[raw],Q11Zero],"FO saturated raw history"];cs=Join[cs,Q4PlainCones[First[raw],True]],cs=Join[cs,Flatten[Q4PlainCones[#,True]& /@ raw,1]]];
 Q5Require[DuplicateFreeQ[vars],"FO variables"];<|"N"->n,"Side"->"FONH","Vars"->vars,"Eq"->{},"Cones"->cs,"Objective"->Tr[h]+2^n mu,"Data"->dat,"HistoryRaw"->raw,"SaturationRank"->rank,"BuildSeconds"->AbsoluteTime[]-tm|>],"Q5Cert"];
(* Original full-coordinate FO joint and fixed causal constraints. No twirl
   requirement: that would collapse the FO model toward Sup. *)
Q17FOValue[a_,w_,dw_] := Module[{n=a["n"],d=Length[w],s,h,b,mu,ys,ks,bl,joint,top,sg},
 {s,h,b,mu,ys,ks}=Lookup[a,{"s","h","b","mu","history","corrections"}];
 Q5Require[MemberQ[{1,2,3},n]&&d==4^n&&Q5MatQ[s,d]&&MatrixQ[h,Q5RatQ]&&Dimensions[h]==={2,2}&&VectorQ[b,Q5RatQ]&&Length[b]==2&&Q5RatQ[mu]&&ListQ[ys]&&Length[ys]==n-1&&ListQ[ks]&&Length[ks]==3,"FO witness dimensions"];
 Q5Require[AllTrue[ks,MatrixQ[#,Q5RatQ]&&Dimensions[#]==={d,d}&&#==-Transpose[#]&],"FO skew corrections"];
 bl=Q13DualBlocks[a,w,dw];joint=ArrayFlatten[bl];Q5Require[Q5MatQ[joint,3 d],"FO exact joint symmetry"];
 sg=Join[Q2Signs[2 n],Q2Signs[2 n],-Q2Signs[2 n]];
 (* Parity split only after exact full matrix commutation. General full PSD fallback. *)
 Q5Require[If[Q11ExactEqual[joint,DiagonalMatrix[sg].joint.DiagonalMatrix[sg]],AllTrue[Q10SignBlocks[joint,sg],Q5PSD],Q5PSD[joint]],"FO joint PSD"];
 top=2 mu IdentityMatrix[d/2]-Q5TraceLast[s];Do[Q5Require[Q5MatQ[ys[[l]],4^l]&&Q5PSD[top-KroneckerProduct[ys[[l]],IdentityMatrix[2]]],"FO causal PSD"];top=Q5TraceLast[ys[[l]]],{l,n-1,1,-1}];Q5Require[Q5PSD[top],"FO initial PSD"];-Tr[h]-2^n mu];
Options[Q17VerifyFO]={"AllowN3"->False};
Q17VerifyFO[x_Association,OptionsPattern[]] := Catch[Module[{n=Q5Rat[x["n"]],w,dw,a,v},Q13Guard[n,OptionValue["AllowN3"]];Q5Require[x["version"]==="V17-rational-FO-NH-lower-v1"&&Sort[Keys[x]]===Sort[{"version","n","fixture","lower_witness","lower"}],"FO wire schema"];
 {w,dw}=Q15FullRank[x["fixture"]];{w,dw}=Q5Tensor[w,dw,n];a=Q5Parse[x["lower_witness"]];Q5Require[a["n"]===n,"FO witness N"];v=Q17FOValue[a,w,dw];Q5Require[v==Q5Rat[x["lower"]],"FO stored endpoint"];<|"Status"->"Verified","N"->n,"Lower"->v,"Bound"->"NH","Strategy"->"FO"|>],"Q5Cert"];
Options[Q17RepairFO]={"AllowN3"->False,"Denominator"->10^12};
Q17RepairFO[meta_,data_Association,OptionsPattern[]] := Catch[Module[{n=data["n"],allow=OptionValue["AllowN3"],den=OptionValue["Denominator"],w,dw,d,a,cy,x,anchor,e,v,best=None,pf,sg,ks,scale,est,anchorMin,guess,grid,rawCones},
 Q13Guard[n,allow];{w,dw}=Q15FullRank[meta];{w,dw}=Q5Tensor[w,dw,n];d=Length[w];a=Q5RoundTree[data,den];a["n"]=n;a["s"]=Q5Sym[a["s"]];a["corrections"]=((#-Transpose[#])/2& /@ a["corrections"]);a["history"]=Q13HistorySaturate[a["history"]];
 cy=If[n==1,ConstantArray[0,{d/2,d/2}],KroneckerProduct[Last[a["history"]],IdentityMatrix[2]]];
 (* Strict interior joint anchor, causal history exactly saturated. mu chosen
    separately via rigorous spectral upper bound. First feasible grid point. *)
 anchor=<|"n"->n,"s"->IdentityMatrix[d],"h"->ConstantArray[0,{2,2}],"b"->{0,0},"mu"->0,"history"->Table[ConstantArray[0,{4^l,4^l}],{l,n-1}],"corrections"->ConstantArray[0,{3,d,d}]|>;
 (* Numeric eigenvalue is used only to rank convex-mix trials. Every
    candidate still passes the exact physical joint and causal PSD checks. *)
 rawCones=Q17FOCones[Q13DualBlocks[a,w,dw],n,IdentityMatrix[d,SparseArray]];
 est=Min[SMUOpt$MinEig /@ N[rawCones]];anchorMin=Min[1,SMUOpt$MinEig[N[w]]];
 guess=If[SMUOpt$Finite[est]&&SMUOpt$Finite[anchorMin]&&anchorMin>0,Min[1,Ceiling[10^12 (Max[0,-est]/(anchorMin+Max[0,-est])+10^-12)]/10^12],1/100];
 grid=Sort[DeleteDuplicates[Join[{0,guess},Select[Table[1/10^j,{j,12,1,-1}],#>=guess&],{1/2,1}]]];
 Do[x=Association[Table[key->If[key==="n",n,(1-e)a[key]+e anchor[key]],{key,Keys[anchor]}]];x["mu"]=Q5SpectralUpper[Q5TraceLast[x["s"]]+(1-e)cy]/2;v=Catch[Q17FOValue[x,w,dw],"Q5Cert"];If[Q5RatQ[v],best=<|"Witness"->x,"Lower"->v,"Mix"->e|>;Break[]],{e,grid}];Q5Require[AssociationQ[best],"FO exact repair"];
 pf=Q5Wire[<|"version"->"V17-rational-FO-NH-lower-v1","n"->n,"fixture"->meta,"lower_witness"->best["Witness"],"lower"->best["Lower"]|>];v=Q17VerifyFO[pf,"AllowN3"->allow];Q5Require[v["Status"]==="Verified","FO repaired proof"];<|"Proof"->pf,"Result"->v,"Mix"->best["Mix"]|>],"Q5Cert"];
(* Sup history is an actual fixed-order comb. Only the total normalization
   and testers are twirled. This yields an admissible Sup strategy. *)
Q17FixedHistories[yh_List,n_,den_] := Module[{ys={},y,h},Q5Require[Length[yh]==n,"Sup history input"];
 Do[h=DiagonalMatrix[Q2Signs[2 l-1]];y=Q5RoundTree[Normal[yh[[l]]],den];y=Q5Sym[(y+h.y.h)/2];y=If[l==1,y+(1-Tr[y]) IdentityMatrix[2]/2,y+KroneckerProduct[KroneckerProduct[Last[ys],IdentityMatrix[2]]-Q5TraceLast[y],IdentityMatrix[2]/2]];AppendTo[ys,y],{l,n}];ys];
Q17SupValue[a_,w_,dw_,g_] := Module[{n=a["n"],d=Length[w],ts=a["testers"],ys=a["history"],e=a["estimates"],m,p,j,y},
 Q5Require[MemberQ[{1,2,3},n]&&d==4^n&&ListQ[ts]&&Length[ts]>0&&Length[ys]==n,"Sup upper dimensions"];m=Length[ts];Q5Require[MatrixQ[e,Q5RatQ]&&Dimensions[e]==={m,2},"Sup estimator shape"];
 Q5Require[AllTrue[ts,Q13TesterPSD[#,n,g]&],"Sup tester PSD/invariance"];
 Do[y=ys[[l]];Q5Require[Q5MatQ[y,2 4^(l-1)]&&Q5PSD[y],"Sup ordered history PSD"];Q5Require[If[l==1,Tr[y]==1,Q5TraceLast[y]==KroneckerProduct[ys[[l-1]],IdentityMatrix[2]]],"Sup ordered causal equality"],{l,n}];
 Q5Require[Total[ts]==Q5Twirl[KroneckerProduct[Last[ys],IdentityMatrix[2]],n],"Sup top twirl"];p=Q5TraceProduct[w,#]& /@ ts;j=Table[Q5TraceProduct[z,t],{t,ts},{z,dw}];Q5Require[Min[p]>=0&&Total[p]==1&&Total[j]=={0,0}&&Transpose[e].p=={0,0}&&Transpose[e].j==IdentityMatrix[2],"Sup local unbiasedness"];Sum[p[[k]] (e[[k]].e[[k]]),{k,m}]];
Options[Q17VerifySupUpper]={"AllowN3"->False};
Q17VerifySupUpper[x_Association,OptionsPattern[]] := Catch[Module[{n=Q5Rat[x["n"]],a,w,dw,g,u,allow=OptionValue["AllowN3"]},Q13Guard[n,allow];Q5Require[x["version"]==="V17-rational-Sup-upper-v1"&&Sort[Keys[x]]===Sort[{"version","n","fixture","upper_witness","upper"}],"Sup upper schema"];a=Q5Parse[x["upper_witness"]];Q5Require[a["n"]===n,"Sup upper N"];{w,dw}=Q15FullRank[x["fixture"]];{w,dw}=Q5Tensor[w,dw,n];g=Q12Geometry[n,"AllowN3"->allow];u=Q17SupValue[a,w,dw,g];Q5Require[u==Q5Rat[x["upper"]],"Sup stored endpoint"];<|"Status"->"Verified","N"->n,"Upper"->u,"Strategy"->"Sup"|>],"Q5Cert"];
Options[Q17RepairSup]={"AllowN3"->False,"Denominator"->10^12};
Q17RepairSup[meta_Association,n_Integer,yh_List,first_List,OptionsPattern[]] := Catch[Module[{allow=OptionValue["AllowN3"],den=OptionValue["Denominator"],w,dw,g,d,m,p,ys,ts,def,r,yy,tt,ff,a,pf,v},
 Q13Guard[n,allow];Q5Require[Length[first]>0&&IntegerQ[den]&&den>0,"Sup repair shape"];{w,dw}=Q15FullRank[meta];{w,dw}=Q5Tensor[w,dw,n];g=Q12Geometry[n,"AllowN3"->allow];d=4^n;m=Length[first];p=Q13Parity[n];ys=Q17FixedHistories[yh,n,den];
 ts=Q5Twirl[Q5Sym[Q5RoundTree[Normal[#],den]],n]& /@ first;def=Q5Twirl[KroneckerProduct[Last[ys],IdentityMatrix[2]],n]-Total[ts]-p.Total[ts].p;Q5Require[def==p.def.p,"Sup parity defect"];ts=(#+def/(2 m)& /@ ts);
 r=Q13PSDmix[Join[ys,ts],Join[Table[1/2^l,{l,n}],ConstantArray[1/(2^n 2 m),m]],Function[z,AllTrue[Take[z,n],Q5PSD]&&AllTrue[Drop[z,n],Q13TesterPSD[#,n,g]&]]];
 yy=Take[r["Matrices"],n];tt=Drop[r["Matrices"],n];tt=Join[tt,(p.#.p& /@ tt)];ff=Q12Fisher[tt,w,dw];a=<|"n"->n,"history"->yy,"testers"->tt,"estimates"->ff["Estimates"]|>;
 Q5Require[Q13PairCheck[a,w,dw]&&Q17SupValue[a,w,dw,g]==ff["Value"],"Sup exact repaired constraints"];pf=Q5Wire[<|"version"->"V17-rational-Sup-upper-v1","n"->n,"fixture"->meta,"upper_witness"->a,"upper"->ff["Value"]|>];v=Q17VerifySupUpper[pf,"AllowN3"->allow];Q5Require[v["Status"]==="Verified","Sup reverify"];<|"Proof"->pf,"Result"->v,"RepairEpsilon"->r["Epsilon"]|>],"Q5Cert"];
(* Sup moment: same symmetric tester moment space, different ordered history.
   This is a relaxation used for seeds, not a physical upper. *)
Options[Q17SupMoment]={"AllowN3"->False,"Whiten"->True};
Q17SupMoment[meta_Association,n_Integer,OptionsPattern[]] := Catch[Module[{allow=OptionValue["AllowN3"],d,w,dw,wn,dn,g,bl,cs={},vs={},eq={},ys={},add,z,as={1,1,-1},obj,dat,t,sc,tm=AbsoluteTime[]},
 Q13Guard[n,allow];{w,dw}=Q15FullRank[meta];d=4^n;{wn,dn}=Q5Tensor[w,dw,n];g=Q12Geometry[n,"AllowN3"->allow];add[x_] := (vs=Join[vs,x["Vars"]];x["M"]);
 ys=Table[add[Q4HistVar[2 4^(l-1),True]],{l,n}];eq={Tr[First[ys]]-1};Do[eq=Join[eq,Flatten[Normal[Q4TrLast[ys[[l]]]-KroneckerProduct[ys[[l-1]],IdentityMatrix[2]]]]],{l,2,n}];
 bl=Table[SparseArray[{}, {d,d}],{3},{3}];bl[[1,1]]=Q5Twirl[KroneckerProduct[Last[ys],IdentityMatrix[2]],n];Do[If[i==1&&j==1,Continue[]];z=add[Q4OrbitVar[n,False,as[[i]] as[[j]],Range[d]]];bl[[i,j]]=z;bl[[j,i]]=z,{i,3},{j,i,3}];
 Do[eq=Join[eq,{Tr[wn.bl[[1,i+1]]]},Table[Tr[dn[[j]].bl[[1,i+1]]]-KroneckerDelta[i,j],{j,2}]],{i,2}];obj=Tr[wn.(bl[[2,2]]+bl[[3,3]])];dat=<|"history"->ys,"blocks"->{bl[[1,2]],bl[[1,3]],bl[[2,2]],bl[[2,3]],bl[[3,3]]}|>;
 Q5Require[Q12CheckBlocks[bl,n],"Sup moment physical symmetry"];t=IdentityMatrix[d,SparseArray];If[TrueQ[OptionValue["Whiten"]],sc=Q5ReferenceFactor[w,1/100];Q5Require[AssociationQ[sc],"Sup moment congruence"];t=Q5Kron[ConstantArray[sc["Primal"],n]]];cs=Join[Q13JointCones[bl,g,t],Flatten[Q4PlainCones[#,True]& /@ ys,1]];eq=DeleteDuplicates[Select[Expand /@ eq,!TrueQ[#==0]&]];
 Q5Require[DuplicateFreeQ[vs]&&!AnyTrue[eq,NumberQ],"Sup moment affine"];<|"N"->n,"Side"->"SupMoment","Vars"->vs,"Eq"->eq,"Cones"->cs,"Objective"->Expand[obj],"Data"->dat,"Geo"->g,"BuildSeconds"->AbsoluteTime[]-tm|>],"Q5Cert"];

(* Sector seed: inherited search, using only ordered histories. *)
Options[Q17SupSeed]={"AllowN3"->False,"Pairs"->16,"Angles"->24};
Q17SupSeed[meta_Association,data_Association,OptionsPattern[]] := Catch[Module[{n=data["n"],allow=OptionValue["AllowN3"],target=OptionValue["Pairs"],angles=OptionValue["Angles"],w,dw,g,p,ys,xx,ev,vec,sx,ix,ops,b,gb,bb,z,arr={},f,first,stats,cost,records,ids,score,best,k,j,sel,grid={},q,r,chosen=None},
 Q13Guard[n,allow];Q5Require[IntegerQ[target]&&2<=target<=4^n&&IntegerQ[angles]&&4<=angles<=96,"V17 Sup sector seed parameters"];
 {w,dw}=Q5Fixture[meta];{w,dw}=Q5Tensor[w,dw,n];g=Q12Geometry[n,"AllowN3"->allow];p=Q13Parity[n];
 ys=Q17FixedHistories[data["history"],n,10^12];ys=Q13PSDmix[ys,Table[1/2^l,{l,n}],Function[z0,AllTrue[z0,Q5PSD]]]["Matrices"];
 ys=Table[(1-1/10^8)ys[[l]]+IdentityMatrix[Length[ys[[l]]]]/(10^8 2^l),{l,n}];
 xx=N[Q5Twirl[KroneckerProduct[Last[ys],IdentityMatrix[2]],n]];{ev,vec}=Eigensystem[Q5Sym[xx]];Q5Require[Min[ev]>0,"V14 positive X"];
 sx=Transpose[vec].DiagonalMatrix[Sqrt[ev]].vec;ix=Transpose[vec].DiagonalMatrix[1/Sqrt[ev]].vec;ops=(Q5Sym[ix.N[#].ix]& /@ Take[data["blocks"],2]);
 Do[b=N[Normal[gg["B"]]];gb=Transpose[b].b;{ev,vec}=Eigensystem[Q5Sym[gb]];Q5Require[Min[ev]>0,"V17 Sup sector Gram PD"];
  bb=b.Transpose[vec].DiagonalMatrix[1/Sqrt[ev]].vec;records={};
  Do[{ev,vec}=Eigensystem[Q5Sym[Transpose[bb].(Cos[N[Pi k/angles]] ops[[1]]+Sin[N[Pi k/angles]] ops[[2]]).bb]];
   first=(N[Q5Twirl[Length[gg["Copies"]] Outer[Times,#,#]/2,n]]& /@ (sx.bb.#& /@ vec));stats=Q10PairStats[#,N[w],N[dw]]& /@ first;
   Q5Require[Min[stats[[All,1]]]>0,"V14 spectral positive probability"];AppendTo[records,<|"First"->first,"F"->Q10FisherDiag[stats]|>],{k,0,angles-1}];AppendTo[arr,records],{gg,g}];
 (* Scores for common angles plus two sweeps of coordinate descent from
    best common angle. Retain common-angle and sector-specific candidates. *)
 score[ind_List] := Q10PairCost[Total[Table[arr[[j,ind[[j]]]]["F"],{j,Length[arr]}]]];
 grid=SortBy[Table[ConstantArray[k,Length[arr]],{k,angles}],score];ids=First[grid];grid=Take[grid,UpTo[3]];
 Do[Do[ids=First[SortBy[Table[ReplacePart[ids,j->k],{k,angles}],score]],{j,Length[arr]}],{2}];grid=DeleteDuplicates[Prepend[grid,ids]];
 Do[first=Flatten[Table[arr[[j,sel[[j]]]]["First"],{j,Length[arr]}],1];Q5Require[Max[Abs[Flatten[Total[first]+p.Total[first].p-xx]]]<10^-8,"V17 Sup sector spectral normalization"];
  If[Length[first]<target,Continue[]];z=Catch[Q13NumericMerge[first,N[w],N[dw],p,target],"Q5Cert"];
  If[AssociationQ[z]&&KeyExistsQ[z,"First"],r=Q17RepairSup[meta,n,ys,z["First"],"AllowN3"->allow];If[AssociationQ[r]&&KeyExistsQ[r,"Proof"]&&(chosen===None||r["Result"]["Upper"]<chosen["Result"]["Upper"]),chosen=Join[r,<|"AngleIndices"->(sel-1),"Pairs"->target,"ProposalCost"->z["ProposalCost"]|>]]],{sel,grid}];
 Q5Require[AssociationQ[chosen],"V17 Sup sector seed exact repair failed"];chosen],"Q5Cert"];
