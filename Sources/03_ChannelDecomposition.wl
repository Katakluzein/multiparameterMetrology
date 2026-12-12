(* ::Package:: *)

(* ::Title:: *)
(*Eigenstructure-Based Channel Decomposition*)


(* :Title:        Eigenstructure-Based Channel Decomposition                                                       *)
(* :Context:      multiparameterMetrology`                                       *)
(* :File:         03_ChannelDecomposition.wl                                                     *)

(* =========================================================================== *)
(*  Eigenstructure-Based Channel Decomposition
  Tools for extracting eigenstructure data and channel
    amplitudes from a Choi matrix.
  
    * `complex2real` real-embedding of a Hermitian matrix.
    * `pt1[H0,H1]` first-order non-degenerate perturbation eigensolver.
    * `nchl[fc]` returns an amplitude operator Cm with fc = Cm.Cm^T.
    * `deC1` solves least-squares for dC given C and dChoi.
    * `trt` toggles between the two natural orderings of subsystems.
    * `checkcmdc0` sanity-checks the CPTP-tangent-space relation.
    * `doCmdC0`, `doCmdC0p` build numerical (C, dC) data from a list of
      parameter-dependent Kraus operators (single or multiple channels).

  All function names and implementations are preserved verbatim from the
  original monolithic notebook. Only the file layout has been changed so
  that the project can be loaded as a Wolfram Language paclet / package.
*)
(* =========================================================================== *)


(* ::Section:: *)
(*Ensemble Decomposition*)


toSparserule[h_[x_,y_,z_],index_]:=If[z=="r",{{index[[1]],x,y}->1,{index[[1]],y,x}->1},{{index[[1]],x,y}->I,{index[[1]],y,x}->-I}]


complex2real[schrc_]:=Module[{schrcre,schrcim},schrcre = (schrc+Conjugate[schrc])/2;schrcim = (schrc-Conjugate[schrc])/(2 I);ArrayFlatten[{{schrcre,-schrcim},{schrcim,schrcre}}]];


pt1[H0_,H1_]:=Module[{tolerance,eigvals,eigvecs,groups,E0,orthoVecsa,subH1a,subEigvals,subEigvecs,dg,c1,\[Psi]0,\[Psi]0re,d\[Psi]1all,t},
(*t=SessionTime[];*)(* \:83b7\:53d6\:5bb9\:5dee\:53c2\:6570\:ff0c\:9ed8\:8ba4\:503c\:4e3a10^-8 *)
  tolerance = 10^-8;  (* \:8ba1\:7b97\:672a\:5fae\:6270\:54c8\:5bc6\:987f\:91cf\:7684\:672c\:5f81\:7cfb\:7edf *)
  {eigvals, eigvecs} = Eigensystem[H0]//Chop; (* \:5f52\:4e00\:5316\:672c\:5f81\:5411\:91cf *)
(*  {eigvals, eigvecs} = Eigensystem[H0,UpTo[ MatrixRank[H0]]]//Chop; (* \:5f52\:4e00\:5316\:672c\:5f81\:5411\:91cf *)*)
  eigvecs = Normalize /@ eigvecs; (* \:6309\:672c\:5f81\:503c\:5206\:7ec4\:ff0c\:5141\:8bb8\:5bb9\:5dee *)
(*  Print[SessionTime[]-t];*)
  groups = GatherBy[Transpose[{eigvals, eigvecs}],   Function[val, Round[val[[1]]/tolerance] * tolerance]  ];     
    E0 = Mean/@groups[[All,All, 1]];
   \[Psi]0 = groups[[All,All, 2]] ;
     (* \:539f\:59cb\:672c\:5f81\:5411\:91cf *)
   orthoVecsa = Orthogonalize/@\[Psi]0;
(*   Print[SessionTime[]-t];*)
     subH1a =Table[ Outer[ (Conjugate[SparseArray@#1] . H1 . SparseArray[#2]) &,   (* \:4f7f\:7528\:6b63\:4ea4\:57fa\:5e95\:8ba1\:7b97\:77e9\:9635\:5143 *)   orthoVecsa[[i]], orthoVecsa[[i]] ,1  ],{i,Length[orthoVecsa]}]//Chop;
      (*\:6700\:8017\:65f6\:95f4\:7684\:6b65\:9aa4\:662f\:5927\:91cf\:7684\:77e9\:9635\:4e58\:6cd5\:800c\:4e0d\:662f\:672c\:5f81\:5206\:89e3\:ff0c\:4e2d\:95f4\:7684\:77e9\:9635\:53d8\:6210\:7a00\:758f\:7684\:4e4b\:540e\:5feb\:4e86\:5f88\:591a*)
(*       Print[SessionTime[]-t];*)
 {subEigvals, subEigvecs} = Transpose[Eigensystem/@subH1a]//Chop;
(* Print[SessionTime[]-t];*)
   subEigvecs=Orthogonalize/@subEigvecs;
   dg[n_]:=Length[subEigvals[[n]]];
   c1 = Table[If[m==n,0, Sum[subEigvecs[[n,\[Gamma],j]] Conjugate[\[Psi]0[[m,l]]] . H1 . \[Psi]0[[n,j]]/(E0[[n]]-E0[[m]]) ,{j,dg[n]}]],{n,Length[subEigvals]},{\[Gamma],Length[subEigvals[[n]]]},{m,Length[subEigvals]},{l,dg[m]}];
      \[Psi]0re = Table[subEigvecs[[n,\[Gamma]]] . \[Psi]0[[n]],{n,Length[subEigvals]},{\[Gamma],Length[subEigvals[[n]]]}];
     d\[Psi]1all = Table[Sum[c1[[n,\[Gamma],m,l]]\[Psi]0[[m,l]],{m,Length[subEigvals]},{l,dg[m]}],{n,Length[subEigvals]},{\[Gamma],Length[subEigvals[[n]]]}]; 
(*Print[SessionTime[]-t];*)
{eigvals, Flatten[subEigvals],  Flatten[\[Psi]0re,1] ,Flatten[d\[Psi]1all ,1]}]



Clear[nchl];nchl[fc_,OptionsPattern[]]:=Module[{u,\[Sigma]},{u,\[Sigma]}=SingularValueDecomposition[fc,UpTo[MatrixRank[fc]]][[1;;2]];Dot[u,Sqrt[\[Sigma]]]](*fc=chl.aj[chl]*)
deC1[Cm_,do_]:=Module[{cid,idc,P,dmc,m1,m2},
dmc=Dimensions[Cm];
P=(cmm@@dmc);cid=kr[Cm,IdentityMatrix[dmc[[1]]]];
idc=kr[IdentityMatrix[dmc[[1]]],Conjugate[Cm]];
m1=idc+cid . P;
m2=I idc-I cid . P;
Partition[#[[1]]+I #[[2]]&@Partition[LeastSquares[Transpose[Transpose[m1]~Join~Transpose[m2]],Flatten[do]],Times@@dmc],dmc[[2]]]]
(*\:8fd9\:4e2a\:7a0b\:5e8f\:53ea\:80fd\:89e3\:6790\:5904\:7406\:5c0f\:89c4\:6a21\:7684\:6570\:636e*)


trt[x_,allsys_]:=Module[{trans},trans=Transpose@Partition[Partition[Table[i,{i,2 Length[allsys]}],2],Length[allsys]/2]//Flatten;
	Nest[ArrayFlatten,Transpose[Nest[Partition[#,{2,2}]&,x,Length[allsys]-1],trans],Length[allsys]-1] ](*\:5728\:4e24\:79cd\:4e0d\:540c\:7684\:7cfb\:7edf\:6392\:5217\:987a\:5e8f\:4e4b\:95f4\:8f6c\:6362*)


checkcmdc0[do_,Cm_,dC0_]:=do-Normal[(dC0 . aj[Cm]+Cm . aj[dC0])]//Chop


(*CmdC0ana1[Choi1_,do1_,n\[CapitalGamma]r_,npararule_]:=Module[{va0,va1,egv0,egv1,va0g0,Cm,dC0,U,pU,t},
Cm=nchl[Choi1/.n\[CapitalGamma]r/.npararule]//N;
do1=D[Choi1/.npararule, n\[CapitalGamma]r[[1]]]/.n\[CapitalGamma]r//N;
dC0=deC1[Cm,do1];(*\:6700\:5c0f\:4e8c\:4e58\:6cd5\:5f97\:5230\:7cfb\:7efc\:5173\:4e8e\:53c2\:6570\:7684\:5bfc\:6570*)
{Cm,dC0}]*)
doCmdC0[Ks1_,qn_,n\[CapitalGamma]r_,npararule_]:=Module[{Choi1,nChoi1,dop,Cm1,dC01,Cmp,dC0p,x,t,do1},(*\:4e0d\:4f7f\:7528\:5fae\:6270\:6cd5\:7684\:65b0\:4ee3\:7801*)
Choi1=fc[Ks1/.npararule]//Simplify;
nChoi1 = Choi1/.n\[CapitalGamma]r;
Cm1=nchl[nChoi1 ]//N;
do1=D[Choi1,n\[CapitalGamma]r[[1]]]/.n\[CapitalGamma]r//SparseArray;
dC01=deC1[Cm1,do1];
If[qn==1,{do1}~Join~{Cm1,dC01},
dop = D[kr@@ConstantArray[x[t],qn],t]/.{x[t]->nChoi1,x'[t]->do1};
Cm1=SparseArray[Cm1];
	dC01=SparseArray[dC01];
Cmp = kr@@Table[Cm1,{i,qn}];
dC0p=D[kr@@ConstantArray[x[t],qn],t]/.{x[t]->Cm1,x'[t]->dC01};{dop,Cmp,dC0p}
]](*\:4ecedop\:7684\:5b9a\:4e49\:53ef\:4ee5\:770b\:51fa\:ff0c\:7cfb\:7edf\:6392\:5217\:7684\:987a\:5e8f\:662fioioio..\:ff0c\:800c\:4e0d\:662fiii..ooo..*)


(* ::Text:: *)
(*\:63a5\:6536\:591a\:4e2a\:4e0d\:540c\:4fe1\:9053\:7684doCmdC0*)


doCmdC0p[Ks1_(*\:8fd9\:91cc\:8f93\:5165Kraus\:7684\:5217\:8868*),qn_,n\[CapitalGamma]r_,npararule_]:=Module[{Chois,nChois,dop,Cm1,dC01,Cmp,dC0p,x,t,do1},
(*Chois=Table[fc[Ks1[[i]]/.npararule]//Simplify,{i,1,qn}];*)
Chois=fc/@(Ks1/.npararule)//Simplify;
nChois= Chois/.n\[CapitalGamma]r;
do1=D[Chois,n\[CapitalGamma]r[[1]]]/.n\[CapitalGamma]r//SparseArray;
If[qn==1,{do1}~Join~CmdC0[nChois[[1]],do1[[1]]],
dop = D[kr@@Table[x[k][t],{k,qn}],t]/.Flatten@Table[{x[k][t]->nChois[[k]],x[k]'[t]->do1[[k]]},{k,qn}];
{Cm1,dC01}=Transpose@Table[CmdC0[ArrayFlatten[Chois[[i]]/.n\[CapitalGamma]r], do1[[i]]],{i,1,qn}];
Cm1=SparseArray[Cm1];
dC01=SparseArray[dC01];
Cmp = kr@@Cm1;
dC0p= D[kr@@Table[x[k][t],{k,qn}],t]/.Flatten@Table[{x[k][t]->Cm1[[k]],x[k]'[t]->dC01[[k]]},{k,qn}];
{dop,Cmp,dC0p}
]](*\:4ecedop\:7684\:5b9a\:4e49\:53ef\:4ee5\:770b\:51fa\:ff0c\:7cfb\:7edf\:6392\:5217\:7684\:987a\:5e8f\:662fioioio..\:ff0c\:800c\:4e0d\:662fiii..ooo..*)
