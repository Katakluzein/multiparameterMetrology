(* ::Package:: *)

(* ::Title:: *)
(*Causal-Structure Projections (Quantum Combs)*)


(* :Title:        Causal-Structure Projections (Quantum Combs)                                                       *)
(* :Context:      multiparameterMetrology`                                       *)
(* :File:         02_ProjectionCharacterizations.wl                                                     *)

(* =========================================================================== *)
(*  Causal-Structure Projections (Quantum Combs)
  Projection-style operators that characterize the admissible
    Choi matrices for various causal structures.
  
    * Comb projector `p[n]` (the operator whose action on a process
      matrix is identically zero iff the matrix is a valid quantum comb).
    * `Dp` algebra (Orderless ket combinations) and overloaded `Dot`.
    * `pc[i]`, `QJ[x]`, `PJ[x]` for sequential / sup-Choi structures.
    * `mDp`, `mPj` apply a projector polynomial to a numeric matrix.
    * Helpers `ttp`, `cup`, `cap`, `CommutationMatrix`, `symmat`.
    * `paraQJ`, `paraPJ`, `icQ`, `icP`, `diagQJ`, `diagPJ` for the
      parallel / iCO / diagonal causal classes.

  All function names and implementations are preserved verbatim from the
  original monolithic notebook. Only the file layout has been changed so
  that the project can be loaded as a Wolfram Language paclet / package.
*)
(* =========================================================================== *)


(* ::Section:: *)
(*Projective Characterization*)


ShowDP[x_]:=x/.Dp[y__]:>Subscript["D", Row[{y}]]/.T[y_,z_]:>\!\(\*SubsuperscriptBox[\("\<T\>"\), \(ToString[z]\), \(ToString[y]\)]\);sdp=ShowDP;


Clear[p];p[0]=id;p[n_]:=p[n]=id-Dp[T["o",n]] . id+Distribute[Dp[T["o",n]] . Dp[T["i",n]] . p[n-1]]


SetAttributes[Dp,Orderless]


Unprotect[Dot];
Dot[-1 x_,y_]:=-Dot[x,y];
Dot[x_,-1 y_]:=-Dot[x,y];
Dot[x_,id]:=x;
Dot[id,x_]:=x;
Dot[Dp[x__],Dp[y__]]:=Dp[x,y]


ParallelEvaluate[Unprotect[Dot];
Dot[-1 x_,y_]:=-Dot[x,y];
Dot[x_,-1 y_]:=-Dot[x,y];
Dot[x_,id]:=x;
Dot[id,x_]:=x;
Dot[Dp[x__],Dp[y__]]:=Dp[x,y]];(*\:6709\:8fd9\:4e2a\:624d\:80fd\:6b63\:786e\:5730\:5e76\:884c\:5730\:5f97\:5230icQ\:7684\:8868\:8fbe\:5f0f\:ff0c\:5426\:5219id.id\:4e0d\:4f1a\:81ea\:52a8\:5316\:7b80*)


(* ::Input:: *)
(*f[qn_]:=Module[{},Print@{ArrayExpand@icQ[qn]}]*)


(* ::Input:: *)
(*ParallelEvaluate[f[2],1]*)


Dp[x___,y_,y_,z___]:=Dp[x,y,z]
Dp[x___,1,y___]:=Dp[x,y]
Dp[]=id;


cup[x_]:=x;
cup[x__]:=cup[{x}[[1]]+{x}[[2]]-ArrayExpand[{x}[[1]] . {x}[[2]]],Sequence@@({x}[[3;;-1]])]
cap[x_]:=x;
cap[x__]:=Dot[x]//ArrayExpand;


Clear[pc];
pc[i_]:=pc[i]=p[i+1]/.{T["i",1]->1,T["o",i+1]->F,T["i",x_]:>T["o",x-1],T["o",x_]:>T["i",x]}(*\:6839\:636ep\:5f97\:5230pc*)


QJ[x_]:=id-pc[x]/.F->1;
PJ[x_]:=pc[x]/.F->1;


(* ::Input:: *)
(*p[1]//sdp(*p[1] E = E \:662f\:8521\:6c0f\:77e9\:9635E\:9700\:8981\:6ee1\:8db3\:7684\:7b49\:5f0f*)*)


(* ::Input:: *)
(*(*\:6839\:636eComb\:7684\:6295\:5f71\:523b\:753b\:548c\:8fc7\:7a0b\:77e9\:9635\:7684\:6295\:5f71\:523b\:753b\:7684\:5173\:7cfb\:ff0c\:5b9a\:7406\:ff1a\:6709\:8f93\:51fa\:7a7a\:95f4\:7684\:591a\:8f6e\:8fc7\:7a0b\:77e9\:9635\:ff0cQJ\:6709\:53e6\:4e00\:79cd\:8ba1\:7b97\:65b9\:6cd5*)*)


Clear[ttp];ttp[mat_,ls_(*\:8981\:4ea4\:6362\:7684\:5b50\:7cfb\:7edf*)]:=(*ttp[mat,ls]=*)Transpose[mat,Flatten[Permute[Partition[Array[Identity,Length[Dimensions[mat]]],2],Cycles[ls]]]]


mpta=ResourceFunction["MatrixPartialTrace"];


(*PacletInstall["C:\\Users\\Administrator\\MatrixPartialTrace.paclet"](*\:5982\:679c\:5df2\:7ecf\:4e0b\:8f7d\:8fc7\:5c31\:4e0d\:7528\:91cd\:590d\:4e0b\:8f7d\:4e86*)*)


(*Needs["MatrixPartialTrace`"]*)


(*mpta=MatrixPartialTrace;*)


Clear[mPj,mDp]


(*mDp[Dp[x__],allsys_List(*\:5168\:90e8\:7cfb\:7edf\:7684\:540d\:5b57\:6709\:5e8f\:5217\:8868*),d_(*\:6bcf\:4e2a\:5b50\:7cfb\:7edf\:7684\:7a7a\:95f4\:7ef4\:5ea6*)][mat_]:=Module[{pos,transls,fullnum,tensor},pos=Flatten[Position[allsys,#]&/@{x}];
tensor=Nest[Partition[#,{d,d}]&,kr[mpta[mat,pos,d],SparseArray@IdentityMatrix[d^Length[{x}]]],Length[allsys]-1];(*\:7528\:8d44\:6e90\:51fd\:6570\:6267\:884c\:504f\:8ff9\:ff0c\:514b\:7f57\:5185\:514b\:79ef\:4e0a\:5355\:4f4d\:7b97\:7b26\:ff0c\:518d\:7528Partition\:5212\:5206\:4e3a\:5f20\:91cf*)
fullnum=Array[Identity,Length[allsys]];(*\:4ece1\:5230\:603b\:7cfb\:7edf\:6570\:7684\:6570\:7ec4*)
transls=FindPermutation[fullnum,Complement[fullnum,pos]~Join~pos][[1]](*\:627e\:5230\:76f4\:79ef\:4e0a\:5355\:4f4d\:9635\:4e4b\:540e\:7684\:7cfb\:7edf\:987a\:5e8f\:5230\:539f\:6709\:7684\:6b63\:786e\:7cfb\:7edf\:987a\:5e8f\:ff0c\:5373allsys\:7684\:5217\:8868\:7684\:8f6e\:6362\:ff0c[[1]]\:53d6\:51fa\:4e86Cycles\:4e2d\:7684\:5217\:8868*);
(NestWhile[ArrayFlatten,#,Length[Dimensions[#]]>2&]&@Identity[ttp[tensor,transls]])/d^Length[{x}](*\:5229\:7528ttp\:6267\:884c\:90e8\:5206\:8f6c\:7f6e\:ff0c\:4ea4\:6362\:5b50\:7cfb\:7edf*)]
*)
mDp[Dp[x__],allsys_List(*\:5168\:90e8\:7cfb\:7edf\:7684\:540d\:5b57\:6709\:5e8f\:5217\:8868*),d_(*\:6bcf\:4e2a\:5b50\:7cfb\:7edf\:7684\:7a7a\:95f4\:7ef4\:5ea6*)][mat_]:=Module[{pos,transls,fullnum,tensor,dtot,trans},
pos=Flatten[Position[allsys,#]&/@{x}];dtot=d^Length[allsys];
trans=Flatten[Table[2k-1,{k,Length[allsys]}]~Join~Table[2k,{k,Length[allsys]}]];
Ordering[trans];
tensor=Transpose[ArrayReshape[kr[mpta[mat,pos,d],SparseArray@IdentityMatrix[d^Length[{x}]]],Table[d,2Length[allsys]]],trans];
fullnum=Array[Identity,Length[allsys]];
transls=FindPermutation[fullnum,Complement[fullnum,pos]~Join~pos][[1]];
ArrayReshape[Transpose[ttp[tensor,transls],Riffle[Table[k,{k,Length[allsys]}],Table[k+Length[allsys],{k,Length[allsys]}]]],{dtot,dtot}]/d^Length[{x}]]
mDp[a_ Dp[x__],allsys_List(*\:5168\:90e8\:7cfb\:7edf\:7684\:540d\:5b57\:6709\:5e8f\:5217\:8868*),d_(*\:6bcf\:4e2a\:5b50\:7cfb\:7edf\:7684\:7a7a\:95f4\:7ef4\:5ea6*)][mat_]:=a SparseArray[mDp[Dp[x],allsys,d][mat]]
mDp[id,allsys_List(*\:5168\:90e8\:7cfb\:7edf\:7684\:540d\:5b57\:6709\:5e8f\:5217\:8868*),d_(*\:6bcf\:4e2a\:5b50\:7cfb\:7edf\:7684\:7a7a\:95f4\:7ef4\:5ea6*)][mat_]:=SparseArray@mat


mPj[Pjs_Plus,allsys_List,d_][mat_]:=SparseArray[mDp[#,allsys,d][mat]&/@Pjs](*Qj\:53ea\:80fd\:4ee5\:5b8c\:5168\:5c55\:5f00\:7684\:65b9\:5f0f\:8f93\:5165*)
mPj[Qj_Dp,allsys_List,d_][mat_]:=SparseArray[mDp[#,allsys,d][mat]&@Qj]
mPj[id,allsys_List,d_][mat_]:=SparseArray[mDp[#,allsys,d][mat]&@id]


mPj[0,x__][mat_]:=SparseArray[{},Dimensions[mat]](*\:4e3a\:5355\:6bd4\:7279\:6253\:8865\:4e01*)


Options[deeg]={"h"->10^-6};


CommutationMatrix[m_,n_]:=Module[{vec},vec=Flatten[Transpose[ArrayReshape[Range[m*n],{m,n}]],1];
IdentityMatrix[m*n][[vec,All]]];cmm=CommutationMatrix;


symmat[h_,lenh_]:=Table[Which[i>j,h[j,i,"r"]-I h[j,i,"i"],i<j,h[i,j,"r"]+I h[i,j,"i"],i==j,h[i,i,"r"]],{i,lenh},{j,lenh}]


Conjugate[h[i_,j_,"r"]]^:=h[i,j,"r"]
Conjugate[h[i_,j_,"i"]]^:=h[i,j,"i"]
Conjugate[e[i_,j_,"r"]]^:=e[i,j,"r"]
Conjugate[e[i_,j_,"i"]]^:=e[i,j,"i"]


allsys2p=Table[T["i",i],{i,2}]~Join~Table[T["o",i],{i,2}];(*\:6839\:636e\:8521\:6c0f\:77e9\:9635\:7684\:6784\:5efa\:65b9\:5f0f\:ff0c\:8fd9\:624d\:662f\:6b63\:786e\:7684\:7cfb\:7edf\:6392\:5217\:987a\:5e8f*)


Lv=id-Distribute[p[1] . (p[1]/.Verbatim[1]->2)]+Dp@@allsys2p;


p1x[y_]:=p[1]/.Verbatim[1]->y


icQ[qn_]:=ArrayExpand[Dot@@Table[p1x[i],{i,qn}]]-Dp@@Table[T["i",i],{i,qn}]~Join~Table[T["o",i],{i,qn}]
icP[qn_]:=id-icQ[qn];


(* ::Input:: *)
(*icQ[1](*icQ[1] S = 0\:662f\:5403\:4e00\:4e2a\:8521\:6c0f\:77e9\:7684\:8fc7\:7a0b\:77e9\:9635 S \:9700\:8981\:6ee1\:8db3\:7684\:7b49\:5f0f*)*)


paraQJ[n_]:=id-Dp@@Table[T["o",i],{i,n}]
paraPJ[qn_]:=id-paraQJ[qn];


pjq[P1_]:=ArrayExpand[P1 . P1]-P1;


diagQJ[qn_]:=icQ[qn] . (icQ[qn]/.{"i"->"o","o"->"i"})//Distribute;


diagPJ[qn_]:=id-diagQJ[qn];


p2x[i_]:=id-Dp[T["o",i]]-Dp[T["i",i]]+2 Dp[T["o",i],T["i",i]]


diagQJ1[qn_]:=ArrayExpand[Dot@@Table[p2x[i],{i,qn}]]-Dp@@asys[qn]
