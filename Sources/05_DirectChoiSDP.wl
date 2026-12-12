(* ::Package:: *)

(* ::Title:: *)
(*Direct (Non-Symmetry-Reduced) Choi SDP*)


(* :Title:        Direct (Non-Symmetry-Reduced) Choi SDP                                                       *)
(* :Context:      multiparameterMetrology`                                       *)
(* :File:         05_DirectChoiSDP.wl                                                     *)

(* =========================================================================== *)
(*  Direct (Non-Symmetry-Reduced) Choi SDP
  The non-reduced (full Choi space) SDP solver for multi-parameter
    precision bounds.
  
    * `ExtractDualVariables` simpler variant of the dual extractor used
      here.
    * `CalculateMetrologyFromChoi[W, dW, qn, G0, strategy, bound]`
      builds and solves the SDP directly in the full Choi space without
      Schur-Weyl symmetry reduction.
      Strategies: "Para", "FO", "ICO", "Sup", "QCQC".
      Bounds:    "SLD", "NH", "Holevo".
  
    This is the brute-force reference implementation. It also accepts a
    list of qn distinct channels (heterogeneous probes) for W and dW.

  All function names and implementations are preserved verbatim from the
  original monolithic notebook. Only the file layout has been changed so
  that the project can be loaded as a Wolfram Language paclet / package.
*)
(* =========================================================================== *)


(* ::Section:: *)
(*CalculateMetrologyFromChoi\:ff1ano symmetric reduction*)


(* ::Text:: *)
(*\:63d0\:53d6\:6700\:4f18\:7b56\:7565*)


Clear[ExtractDualVariables];

(*\:529f\:80fd\:ff1a\:4ece SemidefiniteOptimization \:7684 DualMaximizer \:7ed3\:679c\:4e2d\:ff0c\:667a\:80fd\:63d0\:53d6\:5e76\:8fd8\:539f\:5bf9\:5e94\:4e8e\:6bcf\:4e2a\:8f93\:5165\:7ea6\:675f\:7684\:5bf9\:5076\:77e9\:9635\:3002\:8f93\:5165\:ff1adualRaw:\:6c42\:89e3\:5668\:8fd4\:56de\:7684\:539f\:59cb\:5bf9\:5076\:7ed3\:679c (\:53ef\:80fd\:662f List \:4e5f\:53ef\:80fd\:662f\:5927 SparseArray) constraints:\:8f93\:5165\:7ed9\:6c42\:89e3\:5668\:7684\:7ea6\:675f\:5217\:8868 (\:7528\:4e8e\:63a8\:65ad\:7ef4\:5ea6\:548c\:590d\:6570\:6027) \:8f93\:51fa\:ff1a\:4e0e constraints \:5217\:8868\:4e00\:4e00\:5bf9\:5e94\:7684\:5bf9\:5076\:77e9\:9635\:5217\:8868\:3002*)
ExtractDualVariables[dualRaw_,constraints_List]:=
Module[{consInfos,sortedDimfos,dualMatrices={},currentOffset=0,totalDim,isListReturn},
(*1. \:9884\:5206\:6790\:6bcf\:4e2a\:7ea6\:675f\:7684\:5c5e\:6027*)
(*\:5c5e\:6027\:5305\:62ec\:ff1a\:539f\:59cb\:7d22\:5f15(index),\:7269\:7406\:7ef4\:5ea6(n),\:662f\:5426\:542b\:590d\:6570(isComplex),\:81a8\:80c0\:540e\:7ef4\:5ea6(dimExpanded)*)
consInfos=MapIndexed[Module[{mat,n,isComplex,dimExp},
mat=Normal[#[[1]]];(*\:63d0\:53d6 MatrixProperty \:6216 VectorGreaterEqual \:4e2d\:7684\:77e9\:9635\:90e8\:5206*)(*\:6ce8\:610f\:ff1aVectorGreaterEqual[{mat,0},...] \:7684\:7ed3\:6784*)
If[Head[#]===VectorGreaterEqual,mat=#[[1,1]]];
n=Length[mat];
(*\:5224\:5b9a\:590d\:6570\:6027\:ff1a\:53ea\:8981\:77e9\:9635\:4e2d\:542b\:6709 Complex \:5c31\:89c6\:4e3a\:590d\:6570*)
isComplex=!FreeQ[Normal@mat,Complex];
(*\:5224\:5b9a\:81a8\:80c0\:7ef4\:5ea6\:ff1a\:590d\:6570->2n,\:5b9e\:6570->n*)
dimExp=If[isComplex,2*n,n];
<|"Index"->#2[[1]],"n"->n,"IsComplex"->isComplex,"DimExpanded"->dimExp|>]&,constraints];
(*2. \:5224\:65ad\:8fd4\:56de\:7c7b\:578b*)
isListReturn=ListQ[dualRaw]&&Length[dualRaw]==Length[constraints];
If[isListReturn,(* ===\:60c5\:51b5 A:\:8fd4\:56de\:7684\:662f List===*)(*\:8fd9\:79cd\:60c5\:51b5\:6700\:7b80\:5355\:ff0c\:76f4\:63a5\:4e00\:4e00\:5bf9\:5e94\:ff0c\:53ea\:9700\:5904\:7406\:590d\:6570\:8fd8\:539f*)
dualMatrices=Table[Module[{rawBlock,info,mat},rawBlock=dualRaw[[i]];
info=consInfos[[i]];
If[info["IsComplex"],(*\:590d\:6570\:8fd8\:539f:M=2*(A+iB)*)(*\:6ce8\:610f\:ff1aList \:6a21\:5f0f\:4e0b\:8fd4\:56de\:7684\:5757\:5df2\:7ecf\:662f\:72ec\:7acb\:7684\:5c0f\:5757*)(*\:5b9e\:6d4b MMA \:5728 List \:6a21\:5f0f\:4e0b\:6709\:65f6\:4e5f\:4f1a\:8fd4\:56de 2n x 2n \:7684\:5b9e\:77e9\:9635*)
If[Dimensions[rawBlock]=={2*info["n"],2*info["n"]},(*\:9700\:8981\:6298\:53e0*)2*(rawBlock[[1;;info["n"],1;;info["n"]]]+I*rawBlock[[info["n"]+1;;2*info["n"],1;;info["n"]]]),(*\:5df2\:7ecf\:662f\:590d\:6570\:77e9\:9635 (\:8f83\:5c11\:89c1) \:6216\:65e0\:9700\:5904\:7406*)rawBlock],(*\:5b9e\:6570\:76f4\:63a5\:8fd4\:56de*)rawBlock]],{i,Length[constraints]}];
Return[dualMatrices];];
(* ===\:60c5\:51b5 B:\:8fd4\:56de\:7684\:662f\:5927\:77e9\:9635 (Block Diagonal)===*)(*3. \:6a21\:62df MMA \:7684\:5185\:90e8\:6392\:5e8f\:903b\:8f91*)(*\:89c4\:5219\:ff1a\:5148\:6309 DimExpanded \:4ece\:5c0f\:5230\:5927\:6392\:5e8f\:ff0c\:540c\:7ef4\:5ea6\:6309 Index \:4ece\:5c0f\:5230\:5927\:6392\:5e8f*)sortedDimfos=SortBy[consInfos,{#["DimExpanded"],#["Index"]}&];
(*4. \:9010\:5757\:5207\:7247\:63d0\:53d6*)(*\:6211\:4eec\:9700\:8981\:6309\:6392\:5e8f\:540e\:7684\:987a\:5e8f\:5207\:7247\:ff0c\:7136\:540e\:518d\:6309\:539f\:59cb Index \:653e\:56de\:7ed3\:679c\:5217\:8868*)(*\:521d\:59cb\:5316\:7ed3\:679c\:5bb9\:5668*)dualMatrices=ConstantArray[Null,Length[constraints]];
currentOffset=0;
Do[Module[{info,dimExp,n,rawBlock,restoredBlock},info=item;
dimExp=info["DimExpanded"];
n=info["n"];
(*\:5207\:7247*)rawBlock=dualRaw[[currentOffset+1;;currentOffset+dimExp,currentOffset+1;;currentOffset+dimExp]];
(*\:8fd8\:539f*)restoredBlock=If[info["IsComplex"],(*\:590d\:6570\:8fd8\:539f:2*(A+iB)*)2*(rawBlock[[1;;n,1;;n]]+I*rawBlock[[n+1;;2*n,1;;n]]),(*\:5b9e\:6570*)rawBlock];
(*\:653e\:5165\:5bf9\:5e94\:7684\:539f\:59cb\:4f4d\:7f6e*)dualMatrices[[info["Index"]]]=restoredBlock;
(*\:66f4\:65b0\:504f\:79fb*)currentOffset+=dimExp;],{item,sortedDimfos}];
dualMatrices]


Clear[CalculateMetrologyFromChoi];
Options[CalculateMetrologyFromChoi]={"ReturnStrategy"->False};

CalculateMetrologyFromChoi[WInput_,dWInput_List,qn_Integer,G0_?MatrixQ,strategyType_String:"ICO",boundType_String:"SLD",OptionsPattern[]]:=Module[{(*\:65b0\:589e/\:4fee\:6539\:7684\:5c40\:90e8\:53d8\:91cf*)WList,dWTable,t,d,qnchoi,dWnList,(*\:539f\:6709\:53d8\:91cf*)lenS,allsys,hmat,Lh,HZ,DHN,Stotal,G,bX,vars,sol,Qj,perms,constraints,muVal,obj,Smat,subsets,Svals,pi,piLabels,nSub,sortedK,pSub,prevK,rhs,sPrev,temp,perm,lhs,zh,h,z,s,e,returnStrat,rawResults,boundVal,dualMaxList,Xcomplex,Popt,nSize,localS,localE,extractedDuals},returnStrat=OptionValue["ReturnStrategy"];
(* ===1. \:8f93\:5165\:9884\:5904\:7406\:ff1a\:533a\:5206\:540c\:6784\:4fe1\:9053\:4e0e\:5f02\:6784\:4fe1\:9053===*)If[MatrixQ[WInput],(*\:6a21\:5f0f A:\:5355\:4e2a\:4fe1\:9053\:91cd\:590d qn \:6b21 (\:65e7\:529f\:80fd\:517c\:5bb9)*)WList=ConstantArray[WInput,qn];
(*dWInput \:662f\:4e00\:7ef4\:5217\:8868 {dW_1,...,dW_t}*)dWTable=ConstantArray[dWInput,qn];(*\:6784\:9020 {{dW_1..},{dW_1..}..}*)t=Length[dWInput];,
(*\:6a21\:5f0f B:\:591a\:4e2a\:4e0d\:540c\:4fe1\:9053 (\:65b0\:529f\:80fd)*)If[Length[WInput]!=qn,Return[Failure["DimError","WList length must equal qn"]]];
WList=WInput;
(*dWInput \:662f\:4e8c\:7ef4\:5217\:8868 {{dW_1_ch1,...},{dW_1_ch2,...},...}*)
dWTable=dWInput;
t=Length[dWTable[[1]]];];
d=Round[Sqrt[Length[WList[[1]]]]];
(* ===2. \:6784\:5efa\:5168\:5c40 Choi \:77e9\:9635\:548c\:5168\:5c40\:5bfc\:6570===*)(*\:5168\:5c40 Choi:W1\otimes W2\otimes...*)qnchoi=KroneckerProduct@@WList;
(*\:5168\:5c40\:5bfc\:6570\:5217\:8868 (\:957f\:5ea6\:4e3a t):\:5bf9\:6bcf\:4e2a\:53c2\:6570 mu,\:8ba1\:7b97\sum_k (W_1...dW_{k,mu}...W_qn)*)dWnList=Table[Sum[KroneckerProduct@@ReplacePart[WList,k->dWTable[[k,mu]]],{k,1,qn}],{mu,1,t}];
(* ===3. \:4ee5\:4e0b\:903b\:8f91\:4fdd\:6301\:539f\:7b97\:6cd5\:6838\:5fc3\:7ed3\:6784\:ff0c\:4ec5\:53d8\:91cf\:6765\:6e90\:53d8\:66f4===*)(*\:53d8\:91cf\:539f\:5730\:6536\:96c6\:521d\:59cb\:5316*)vars={muVal};
lenS=d^(2 qn);
allsys=Table[{T["i",i],T["o",i]},{i,qn}]//Flatten;
(*\:6784\:5efa Fisher Information Matrix \:53d8\:91cf h*)(*\:6ce8\:610f\:ff1a\:6b64\:5904\:4f9d\:8d56\:5916\:90e8\:5b9a\:4e49\:7684 symmat \:51fd\:6570*)hmat=symmat[h,t]/. h[x__,"i"]:>0;
vars=Join[vars,Variables[Flatten[hmat]]];
(*\:6784\:5efa Lh \:7b97\:7b26*)Lh=1/2 Sum[hmat[[i,j]] KroneckerProduct[SparseArray[{{1,i+1}->1,{i+1,1}->1},{t+1,t+1}],dWnList[[j]]],{i,t},{j,t}];
(*\:6839\:636e Bound \:7c7b\:578b\:6784\:5efa HZ \:548c DHN*)If[boundType=="NH",vars=Join[vars,Flatten[Table[Variables[Flatten[symmat[z[j,k],lenS]]],{j,0,t-1},{k,j+1,t}]]];
HZ=Sum[KroneckerProduct[SparseArray[{{j+1,k+1}->1,{k+1,j+1}->-1},{t+1,t+1}],I*symmat[z[j,k],lenS]],{j,0,t-1},{k,j+1,t}],(*Else:SLD*)vars=Join[vars,Flatten[Table[Variables[Flatten[symmat[z[i],lenS]]],{i,t}]]];
HZ=Sum[KroneckerProduct[SparseArray[{{1,i+1}->1,{i+1,1}->-1},{t+1,t+1}],I*symmat[z[i],lenS]],{i,t}]];
If[boundType=="Holevo",vars=Join[vars,Flatten[Table[zh[j,k],{j,1,t-1},{k,j+1,t}]]];
DHN=Sum[zh[j,k]*I*KroneckerProduct[SparseArray[{{j+1,k+1}->1,{k+1,j+1}->-1},{t+1,t+1}],qnchoi],{j,1,t-1},{k,j+1,t}],DHN=0];
constraints={};
obj=muVal*d^qn;
G=BlockDiagonalMatrix[{{{0}},G0}];
(*\:7b56\:7565\:6784\:5efa*)Switch[strategyType,"Para"|"FO"|"ICO",Qj=Switch[strategyType,"Para",paraQJ[qn],"FO",QJ[qn],"ICO",icQ[qn]//ArrayExpand];
localS=symmat[s,lenS];
vars=Join[vars,Variables[Flatten[localS]]];
Stotal=mPj[Qj,allsys,d][localS]+muVal IdentityMatrix[lenS];
bX=Lh+KroneckerProduct[SparseArray[{{1,1}->1},{t+1,t+1}],Stotal]+HZ+DHN+KroneckerProduct[G,qnchoi];
AppendTo[constraints,VectorGreaterEqual[{SparseArray@bX,0},{"SemidefiniteCone",Length[bX]}]],"Sup",Smat=symmat[s,lenS];
vars=Join[vars,Variables[Flatten[Smat]]];
bX=Lh+KroneckerProduct[SparseArray[{{1,1}->1},{t+1,t+1}],Smat]+HZ+DHN+KroneckerProduct[G,qnchoi];
AppendTo[constraints,VectorGreaterEqual[{bX,0},{"SemidefiniteCone",Length[bX]}]];
perms=Permutations[Range[qn]];
Do[pi=perms[[i]];
piLabels=Flatten[Table[{T["i",k],T["o",k]},{k,pi}]];
localE=symmat[e[i],lenS];
vars=Join[vars,Variables[Flatten[localE]]];
AppendTo[constraints,VectorGreaterEqual[{(mPj[QJ[qn],piLabels,d][localE]+muVal*IdentityMatrix[lenS]-Smat),0},{"SemidefiniteCone",lenS}]],{i,Length[perms]}],"QCQC",subsets=Rest[Subsets[Range[qn]]];
Svals=Association[Table[localS=symmat[Symbol["s"<>StringJoin[ToString/@K7]],d^(2 Length[K7])];
vars=Join[vars,Variables[Flatten[localS]]];
K7->localS,{K7,subsets}]];
bX=Lh+KroneckerProduct[SparseArray[{{1,1}->1},{t+1,t+1}],Svals[Range[qn]]]+HZ+DHN+KroneckerProduct[G,qnchoi];
AppendTo[constraints,VectorGreaterEqual[{bX,0},{"SemidefiniteCone",Length[bX]}]];
Do[nSub=Length[K7];sortedK=Sort[K7];
Do[pSub=Position[sortedK,k][[1,1]];
prevK=Delete[sortedK,pSub];
rhs=mpta[Svals[sortedK],{2 pSub},ConstantArray[d,2 nSub]];
If[nSub==1,AppendTo[constraints,VectorGreaterEqual[{SparseArray@(muVal*IdentityMatrix[d]-rhs),0},{"SemidefiniteCone",d}]],sPrev=Svals[prevK];
temp=KroneckerProduct[sPrev,IdentityMatrix[d]];
perm=InversePermutation@Join[Range[1,2 pSub-2],{2 nSub-1},Range[2 pSub-1,2 nSub-2]];
lhs=PermuteSystems[temp,ConstantArray[d,2 nSub-1],perm];
AppendTo[constraints,VectorGreaterEqual[{SparseArray@(lhs-rhs),0},{"SemidefiniteCone",d^(2 nSub-1)}]]],{k,sortedK}],{K7,subsets}];
obj=muVal;];
vars=DeleteDuplicates[Flatten[vars]];
If[returnStrat,rawResults=SemidefiniteOptimization[Tr[hmat]+obj,constraints,vars,{"PrimalMinimumValue","DualMaximizer"},Method->"MOSEK",PerformanceGoal->"Quality",Tolerance->10^(-10)];
boundVal=-rawResults[[1]];
dualMaxList=rawResults[[2]];
extractedDuals=ExtractDualVariables[dualMaxList,constraints];
Xcomplex=extractedDuals[[1]];
Popt=Xcomplex[[1;;lenS,1;;lenS]];
Popt=Chop[(Popt+ConjugateTranspose[Popt])/2,10^-8];
Xcomplex=Chop[(Xcomplex+ConjugateTranspose[Xcomplex])/2,10^-8];
Return[<|"Bound"->boundVal,"OptimalStrategy"->Popt,"Xmat"->Xcomplex|>];,sol=SemidefiniteOptimization[Tr[hmat]+obj,constraints,vars,Method->"MOSEK",PerformanceGoal->"Quality",Tolerance->10^(-10)];
Return[-(Tr[hmat]+obj)/. sol];]];
