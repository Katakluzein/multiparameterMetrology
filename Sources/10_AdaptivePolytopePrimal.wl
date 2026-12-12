(* ::Package:: *)

(* ::Title:: *)
(*Adaptive-Polytope Primal See-Saw (Strict Lower Bound)*)


(* :Title:        Adaptive-Polytope Primal See-Saw (Strict Lower Bound)                                                       *)
(* :Context:      multiparameterMetrology`                                       *)
(* :File:         10_AdaptivePolytopePrimal.wl                                                     *)

(* =========================================================================== *)
(*  Adaptive-Polytope Primal See-Saw (Strict Lower Bound)
  The primal-side adaptive-polytope algorithm. Yields a strict
    lower bound on TCRB by alternating exact-feasible primal SDPs.
  
    Public functions:
      * `SMU$SymAP$PrepareData[W, dW, qn, U, lambdaInfos]` -> reduced data.
      * `SMU$SymAP$BuildCausalConstraints` builds strategy-specific
        causal-structure constraints (Para / ICO / Sup / QCQC).
      * `SMU$SymAP$StepA`, `SMU$SymAP$StepB` symmetry-reduced steps.
      * `SMU$AP$FOStepA`, `SMU$AP$FOStepB` full-Choi-space steps for FO.
      * `ExtractOptimalStrategyUnified`, `FindBestTCRBUnified` driver.

  All function names and implementations are preserved verbatim from the
  original monolithic notebook. Only the file layout has been changed so
  that the project can be loaded as a Wolfram Language paclet / package.
*)
(* =========================================================================== *)


(* ::Section::Closed:: *)
(*AP\:ff08primal slack\:ff09*)


(* =========================================================================*)(*\:3010\:7ec8\:6781\:5b8c\:6574\:7248 V3\:3011\:7edf\:4e00\:591a\:53c2\:7cbe\:5bc6\:6d4b\:91cf TCRB \:8ba1\:7b97\:6846\:67b6*)(*\:4fee\:590d Para \:7b56\:7565\:7684\:539f\:95ee\:9898\:7269\:7406\:7ea6\:675f\:ff0c\:6574\:5408\:6240\:6709\:7b56\:7565*)(* =========================================================================*)(*-------------------------------------------------------------------------*)(*\:6a21\:5757 1\:ff1a\:6838\:5fc3\:6570\:5b66\:4e0e\:7269\:7406\:5de5\:5177 (\:65e0\:53d8\:52a8)*)(*-------------------------------------------------------------------------*)ClearAll[SMUP$PtraceSystem,SMUP$EmbedY,SMUP$ProjToLambda,SMUP$PermOp,SMU$AP$MakeRealSym,SMU$AP$MakeHermitian,SMU$AP$ReTr,SMU$AP$CleanEqs,SMU$AP$RandomRealSymPSD,SMU$AP$SafeSolve];
ClearAll[SMU$SymAP$PrepareData];
SMU$SymAP$PrepareData[W_,dWList_,qn_,U_,lambdaInfos_]:=Module[{qnchoi,dWnList,WRed,dWRed,mBlock,indices,dBlock},qnchoi=If[qn==1,W,KroneckerProduct@@ConstantArray[W,qn]];
dWnList=Table[If[qn==1,dw,Sum[KroneckerProduct@@ReplacePart[ConstantArray[W,qn],k->dw],{k,1,qn}]],{dw,dWList}];
WRed=Association[];dWRed=Association[];
Do[mBlock=lambdaInfos[lam]["m"];dBlock=lambdaInfos[lam]["d"];indices=lambdaInfos[lam]["Indices"];
WRed[lam]=SMU$CleanHerm[ReducedBlock[qnchoi,U,indices,mBlock,dBlock]];
dWRed[lam]=Table[SMU$CleanHerm[ReducedBlock[dwItem,U,indices,mBlock,dBlock]],{dwItem,dWnList}];,{lam,Keys[lambdaInfos]}];
<|"WRed"->WRed,"dWRed"->dWRed|>];


SMUP$PtraceSystem[mat_,dims_,sysToTrace_]:=Module[{dTrace=dims[[sysToTrace]],dKeepLeft,dKeepRight},dKeepLeft=Times@@dims[[1;;sysToTrace-1]];dKeepRight=Times@@dims[[sysToTrace+1;;-1]];
Sum[KroneckerProduct[IdentityMatrix[dKeepLeft,SparseArray],SparseArray[{{1,i}->1},{1,dTrace}],IdentityMatrix[dKeepRight,SparseArray]] . mat . KroneckerProduct[IdentityMatrix[dKeepLeft,SparseArray],SparseArray[{{i,1}->1},{dTrace,1}],IdentityMatrix[dKeepRight,SparseArray]],{i,1,dTrace}]];

SMUP$EmbedY[yR_,yI_,V_,mBlock_,dMu_,dIn_]:=Module[{yExtR,yExtI,P,resR,resI,VExt},yExtR=KroneckerProduct[yR,IdentityMatrix[dMu,SparseArray]];yExtI=KroneckerProduct[yI,IdentityMatrix[dMu,SparseArray]];
P=SparseArray[Flatten[Table[{(i-1)*dMu*dIn+(k-1)*dIn+j,(i-1)*dIn*dMu+(j-1)*dMu+k}->1.,{i,1,mBlock},{j,1,dIn},{k,1,dMu}],2],{mBlock*dMu*dIn,mBlock*dIn*dMu}];
yExtR=P . yExtR . Transpose[P];yExtI=P . yExtI . Transpose[P];
VExt=KroneckerProduct[V,IdentityMatrix[dIn,SparseArray]];
resR=SparseArray[VExt . yExtR . ConjugateTranspose[VExt]];resI=SparseArray[VExt . yExtI . ConjugateTranspose[VExt]];
{Re[resR]-Im[resI],Im[resR]+Re[resI]}];

SMUP$ProjToLambda[matR_,matI_,V_,mBlock_,dBlock_]:=Module[{projR,projI},projR=ConjugateTranspose[V] . matR . V;projI=ConjugateTranspose[V] . matI . V;
{SMUP$PtraceSystem[Re[projR]-Im[projI],{mBlock,dBlock},2]/dBlock,SMUP$PtraceSystem[Im[projR]+Re[projI],{mBlock,dBlock},2]/dBlock}];

SMUP$PermOp[pi_,qn_,dTot_]:=Module[{indices,permutedIndices,rowCols},indices=Range[0,dTot^qn-1];permutedIndices=IntegerDigits[indices,dTot,qn][[All,pi]];
rowCols=Transpose[{indices+1,FromDigits[#,dTot]+1&/@permutedIndices}];
SparseArray[rowCols->1,{dTot^qn,dTot^qn}]];

SMU$AP$MakeRealSym[prefix_String,d_Integer,uniqueID_String:""]:=Module[{mat=ConstantArray[0,{d,d}],vars={},sym},Do[sym=Symbol[prefix<>uniqueID<>"R"<>ToString[i]<>"C"<>ToString[j]];AppendTo[vars,sym];mat[[i,j]]=sym;mat[[j,i]]=sym;,{i,1,d},{j,i,d}];
<|"M"->mat,"Vars"->vars|>];

SMU$AP$MakeHermitian[prefix_String,d_Integer,uniqueID_String:""]:=Module[{r=ConstantArray[0,{d,d}],i=ConstantArray[0,{d,d}],vars={},symR,symI},Do[symR=Symbol[prefix<>uniqueID<>"R"<>ToString[u]<>"C"<>ToString[v]];AppendTo[vars,symR];
If[u==v,r[[u,v]]=symR;,symI=Symbol[prefix<>uniqueID<>"I"<>ToString[u]<>"C"<>ToString[v]];AppendTo[vars,symI];
r[[u,v]]=symR;r[[v,u]]=symR;i[[u,v]]=symI;i[[v,u]]=-symI;];,{u,1,d},{v,u,d}];
<|"C"->r+I*i,"R"->r,"I"->i,"Vars"->vars|>];

SMU$AP$ReTr[mat1Complex_,mat2R_,mat2I_]:=Tr[Re[mat1Complex] . mat2R]-Tr[Im[mat1Complex] . mat2I];
SMU$AP$CleanEqs[mat_]:=Map[#==0&,DeleteCases[Chop[Flatten[Normal[mat]],10^-8],0|0.]];
SMU$AP$RelaxEqs[mat_,eps_Symbol]:=Map[-eps<=#<=eps&,DeleteCases[Chop[Flatten[Normal[mat]],10^-8],0|0.]];
SMU$AP$RandomRealSymPSD[d_Integer]:=Module[{v=RandomReal[NormalDistribution[],{d,d}],mat},mat=v . Transpose[v];mat/Tr[mat]];

SMU$AP$SafeSolve[obj_,cons_,vars_]:=Module[{sol},sol=Quiet@Check[SemidefiniteOptimization[obj,cons,vars,Method->"MOSEK",PerformanceGoal->"Quality"],$Failed];
If[sol===$Failed||!ListQ[sol],Print[Style["  > MOSEK failed, falling back...",Gray]];sol=Quiet@Check[SemidefiniteOptimization[obj,cons,vars,PerformanceGoal->"Quality"],$Failed];];
If[!ListQ[sol],$Failed,sol]];
SMUP$AP$PtraceSystem[mat_,dims_,sysToTrace_]:=Module[{dTrace=dims[[sysToTrace]],dKeepLeft,dKeepRight},dKeepLeft=Times@@dims[[1;;sysToTrace-1]];dKeepRight=Times@@dims[[sysToTrace+1;;-1]];
Sum[KroneckerProduct[IdentityMatrix[dKeepLeft,SparseArray],SparseArray[{{1,i}->1},{1,dTrace}],IdentityMatrix[dKeepRight,SparseArray]] . mat . KroneckerProduct[IdentityMatrix[dKeepLeft,SparseArray],SparseArray[{{i,1}->1},{dTrace,1}],IdentityMatrix[dKeepRight,SparseArray]],{i,1,dTrace}]];

(* =========================================================================*)(*\:3010\:6a21\:5757 2\:3011\:7edf\:4e00\:56e0\:679c\:7ea6\:675f\:751f\:6210\:5668 (\:6700\:7ec8\:4fee\:590d Para \:7b56\:7565)*)(* =========================================================================*)ClearAll[SMU$SymAP$BuildCausalConstraints];

SMU$SymAP$BuildCausalConstraints[x00R_,x00I_,lambdaInfos_,SchurByLevel_,U_,strategyType_,qn_,dDim_,dTot_,lenS_,allsys_,eps_,runID_String]:=Module[{constraints={},vars={},lambdaKeys=Keys[lambdaInfos],X00FullR=SparseArray[{},{lenS,lenS}],X00FullI=SparseArray[{},{lenS,lenS}],mBlock,dBlock,VLocal,VR,VI,MR,MI,channelOp,Ye,twirledYeR,twirledYeI,pop,sVarsR,sVarsI,y0,yFullR,yFullI,yLam,dMu,embR,embI,yFullExtR,yFullExtI,projR,projI,targetR,targetI},If[MatchQ[strategyType,"ICO"|"Sup"],Do[mBlock=lambdaInfos[lam]["m"];dBlock=lambdaInfos[lam]["d"];
VLocal=U[[All,lambdaInfos[lam]["Indices"]]];VR=Re[VLocal];VI=Im[VLocal];
MR=KroneckerProduct[IdentityMatrix[dBlock,SparseArray],x00R[lam]];
MI=KroneckerProduct[IdentityMatrix[dBlock,SparseArray],x00I[lam]];
X00FullR+=VR . MR . Transpose[VR]+VI . MR . Transpose[VI]+VR . MI . Transpose[VI]-VI . MI . Transpose[VR];
X00FullI+=VR . MI . Transpose[VR]+VI . MR . Transpose[VR]-VR . MR . Transpose[VI]+VI . MI . Transpose[VI];,{lam,lambdaKeys}];
If[strategyType==="ICO",channelOp=mPj[icQ[qn]//ArrayExpand,allsys,dDim];
AppendTo[constraints,SMU$AP$RelaxEqs[channelOp[X00FullR],eps]];
AppendTo[constraints,SMU$AP$RelaxEqs[channelOp[X00FullI],eps]];
AppendTo[constraints,-eps<=Sum[lambdaInfos[lam]["d"]*Tr[x00R[lam]],{lam,lambdaKeys}]-dDim^qn<=eps];,Ye=SMU$AP$MakeHermitian["YeSup"<>runID,lenS,runID];vars=Join[vars,Ye["Vars"]];
AppendTo[constraints,VectorGreaterEqual[{Ye["C"],0},{"SemidefiniteCone",lenS}]];
AppendTo[constraints,-eps<=Tr[Ye["R"]]-dDim^qn<=eps];
channelOp=mPj[QJ[qn],allsys,dDim];
AppendTo[constraints,SMU$AP$RelaxEqs[channelOp[Ye["R"]],eps]];AppendTo[constraints,SMU$AP$RelaxEqs[channelOp[Ye["I"]],eps]];
twirledYeR=SparseArray[{},{lenS,lenS}];twirledYeI=SparseArray[{},{lenS,lenS}];
Do[pop=SMUP$PermOp[pi,qn,dTot];twirledYeR+=pop . Ye["R"] . Transpose[pop];twirledYeI+=pop . Ye["I"] . Transpose[pop];,{pi,Permutations[Range[qn]]}];
twirledYeR=twirledYeR/Factorial[qn];twirledYeI=twirledYeI/Factorial[qn];
AppendTo[constraints,SMU$AP$RelaxEqs[X00FullR-twirledYeR,eps]];AppendTo[constraints,SMU$AP$RelaxEqs[X00FullI-twirledYeI,eps]];];];
(*\:3010\:6700\:7ec8\:4fee\:590d\:3011Para \:7b56\:7565\:7684\:7269\:7406\:7ea6\:675f\:ff1aX00=rho_in\otimes I_out,\:5e76\:8fdb\:884c\:5bf9\:79f0\:6027\:7ea6\:5316*)If[strategyType==="Para",Module[{rhoIn,dInTotal=dDim^qn,dOutTotal=dDim^qn,rhoInEqR,rhoInEqI},(*1. \:5b9a\:4e49\:5168\:7ef4\:5ea6\:7684 rho_in \:4f5c\:4e3a\:4f18\:5316\:53d8\:91cf*)rhoIn=SMU$AP$MakeHermitian["rhoIn"<>runID,dInTotal,""];
vars=Join[vars,rhoIn["Vars"]];
AppendTo[constraints,VectorGreaterEqual[{rhoIn["C"],0},{"SemidefiniteCone",dInTotal}]];
AppendTo[constraints,-eps<=Tr[rhoIn["R"]]-1<=eps];
(*2. \:5c06 rho_in\otimes I_out \:6295\:5f71\:5230\:6bcf\:4e2a Schur \:5b50\:7a7a\:95f4*)Do[mBlock=lambdaInfos[lam]["m"];
dBlock=lambdaInfos[lam]["d"];
VLocal=U[[All,lambdaInfos[lam]["Indices"]]];
(*\:5229\:7528 SMUP$ProjToLambda \:5c06\:7269\:7406\:7ea6\:675f\:6b63\:786e\:5730\:6620\:5c04\:5230\:7ea6\:5316\:7a7a\:95f4*){rhoInEqR,rhoInEqI}=With[{rhoOrderPerm=SMUP$PermOp[Join[Range[1,2 qn,2],Range[2,2 qn,2]],2 qn,dDim]},SMUP$ProjToLambda[rhoOrderPerm . KroneckerProduct[rhoIn["R"],IdentityMatrix[dOutTotal]] . Transpose[rhoOrderPerm],rhoOrderPerm . KroneckerProduct[rhoIn["I"],IdentityMatrix[dOutTotal]] . Transpose[rhoOrderPerm],VLocal,mBlock,dBlock]];
(*3. \:5efa\:7acb\:7b49\:5f0f\:ff1ax00_lambda \:5fc5\:987b\:7b49\:4e8e\:6295\:5f71\:540e\:7684\:7ed3\:679c*)AppendTo[constraints,SMU$AP$RelaxEqs[x00R[lam]-rhoInEqR,eps]];
AppendTo[constraints,SMU$AP$RelaxEqs[x00I[lam]-rhoInEqI,eps]];,{lam,lambdaKeys}];];];
If[strategyType==="QCQC",(*(\:7701\:7565\:91cd\:590d\:4ee3\:7801\:ff0c\:4e0e\:4e4b\:524d\:7248\:672c\:76f8\:540c)*)dIn=dDim;dOut=dDim;y0=SMU$AP$MakeHermitian["y0"<>runID,dIn,""];vars=Join[vars,y0["Vars"]];
AppendTo[constraints,VectorGreaterEqual[{y0["C"],0},{"SemidefiniteCone",dIn}]];AppendTo[constraints,-eps<=Tr[y0["R"]]-1<=eps];
yFullR[0]=y0["R"];yFullI[0]=y0["I"];
Do[yFullR[n]=SparseArray[{},{dTot^n*dIn,dTot^n*dIn}];yFullI[n]=SparseArray[{},{dTot^n*dIn,dTot^n*dIn}];
Do[mBlock=SchurByLevel[n]["infos"][lam]["m"];dMu=SchurByLevel[n]["infos"][lam]["d"];
yLam[n,lam]=SMU$AP$MakeHermitian["yL"<>ToString[n]<>SMU$Sanitize[lam]<>runID,mBlock*dIn,""];vars=Join[vars,yLam[n,lam]["Vars"]];
AppendTo[constraints,VectorGreaterEqual[{yLam[n,lam]["C"],0},{"SemidefiniteCone",mBlock*dIn}]];
VLocal=SchurByLevel[n]["U"][[All,SchurByLevel[n]["infos"][lam]["Indices"]]];
{embR,embI}=SMUP$EmbedY[yLam[n,lam]["R"],yLam[n,lam]["I"],VLocal,mBlock,dMu,dIn];
yFullR[n]+=embR;yFullI[n]+=embI;,{lam,Keys[SchurByLevel[n]["infos"]]}];,{n,1,qn-1}];
Do[yFullExtR=KroneckerProduct[yFullR[n-1],IdentityMatrix[dOut,SparseArray]];yFullExtI=KroneckerProduct[yFullI[n-1],IdentityMatrix[dOut,SparseArray]];
Do[mBlock=SchurByLevel[n]["infos"][lam]["m"];dBlock=SchurByLevel[n]["infos"][lam]["d"];VLocal=SchurByLevel[n]["U"][[All,SchurByLevel[n]["infos"][lam]["Indices"]]];
{projR,projI}=SMUP$ProjToLambda[yFullExtR,yFullExtI,VLocal,mBlock,dBlock];
If[n==qn,targetR=x00R[lam];targetI=x00I[lam];,targetR=SMUP$AP$PtraceSystem[yLam[n,lam]["R"],{mBlock,dIn},2];targetI=SMUP$AP$PtraceSystem[yLam[n,lam]["I"],{mBlock,dIn},2];];
AppendTo[constraints,SMU$AP$RelaxEqs[targetR-projR,eps]];AppendTo[constraints,SMU$AP$RelaxEqs[targetI-projI,eps]];,{lam,Keys[SchurByLevel[n]["infos"]]}];,{n,1,qn}];];
<|"Constraints"->constraints,"Vars"->vars|>];

(*-------------------------------------------------------------------------*)
(*\:6a21\:5757 3\:ff1a\:7edf\:4e00\:4ea4\:66ff\:4f18\:5316\:6b65\:9aa4 (\:542b\:7edf\:8ba1\:6253\:5370\:ff0c\:65e0\:53d8\:52a8)*)
(*-------------------------------------------------------------------------*)
ClearAll[SMU$SymAP$StepA,SMU$SymAP$StepB,SMU$AP$FOStepA,SMU$AP$FOStepB];
SMU$SymAP$StepA[VA_,WRed_,dWRed_,Gmat_,dDim_,qn_,dTot_,lenS_,allsys_,lambdaInfos_,SchurByLevel_,U_,strategyType_,penaltyLambda_,runID_String]:=Module[{M=Length[VA],t=Length[dWRed[Keys[lambdaInfos][[1]]]],eps=Symbol["epsA"<>runID],vars,consPSD,consLU,consMean,cons,obj,sol,pAlpha,cAlphaI,gAlpha,val,x00R,x00I,causalData,tauVars,flatCons,psdCount},vars={eps};consPSD={eps>=0};
Do[Do[With[{mL=lambdaInfos[lam]["m"]},tauVars[k,lam]=SMU$AP$MakeHermitian["tA"<>ToString[k]<>SMU$Sanitize[lam],mL,runID];
vars=Join[vars,tauVars[k,lam]["Vars"]];AppendTo[consPSD,VectorGreaterEqual[{tauVars[k,lam]["C"],0},{"SemidefiniteCone",mL}]];];,{lam,Keys[lambdaInfos]}];,{k,M}];
pAlpha=Table[VA[[k,1,1]],{k,M}];gAlpha=Table[Tr[Gmat . VA[[k]]],{k,M}];cAlphaI=Table[VA[[k,1,i+1]],{k,M},{i,t}];
consLU=Flatten@Table[val=Sum[cAlphaI[[k,i]]*lambdaInfos[lam]["d"]*SMU$AP$ReTr[dWRed[lam][[j]],tauVars[k,lam]["R"],tauVars[k,lam]["I"]],{k,M},{lam,Keys[lambdaInfos]}];
{-eps<=val-KroneckerDelta[i,j],val-KroneckerDelta[i,j]<=eps},{i,1,t},{j,1,t}];
consMean=Flatten@Table[val=Sum[cAlphaI[[k,i]]*lambdaInfos[lam]["d"]*SMU$AP$ReTr[WRed[lam],tauVars[k,lam]["R"],tauVars[k,lam]["I"]],{k,M},{lam,Keys[lambdaInfos]}];
{-eps<=val,val<=eps},{i,1,t}];
Do[x00R[lam]=Sum[pAlpha[[k]]*tauVars[k,lam]["R"],{k,M}];x00I[lam]=Sum[pAlpha[[k]]*tauVars[k,lam]["I"],{k,M}];,{lam,Keys[lambdaInfos]}];
causalData=SMU$SymAP$BuildCausalConstraints[x00R,x00I,lambdaInfos,SchurByLevel,U,strategyType,qn,dDim,dTot,lenS,allsys,eps,runID];
vars=Join[vars,causalData["Vars"]];cons=Join[consPSD,consLU,consMean,causalData["Constraints"]];
flatCons=Flatten[cons];psdCount=Count[flatCons,_VectorGreaterEqual];
Print[Style[StringForm["      [SymAP `1` Step A] Vars: `2`, PSD Cons: `3`, Other Cons: `4`",strategyType,Length[vars],psdCount,Length[flatCons]-psdCount],Gray]];
obj=Sum[gAlpha[[k]]*lambdaInfos[lam]["d"]*SMU$AP$ReTr[WRed[lam],tauVars[k,lam]["R"],tauVars[k,lam]["I"]],{k,M},{lam,Keys[lambdaInfos]}]+penaltyLambda*eps;
sol=SMU$AP$SafeSolve[obj,cons,vars];
If[sol===$Failed,Return[{$Failed,VA,1.0,$Failed}]];
{(obj/. sol)-penaltyLambda*(eps/. sol),Table[AssociationMap[Function[lam,tauVars[k,lam]["C"]/. sol],Keys[lambdaInfos]],{k,M}],eps/. sol,sol}];

SMU$SymAP$StepB[VB_,WRed_,dWRed_,Gmat_,dDim_,qn_,dTot_,lenS_,allsys_,lambdaInfos_,SchurByLevel_,U_,strategyType_,penaltyLambda_,runID_String]:=Module[{M=Length[VB],t=Length[dWRed[Keys[lambdaInfos][[1]]]],dR=Length[Gmat],eps=Symbol["epsB"<>runID],vars,consPSD,consLU,consMean,cons,obj,sol,wBeta,dBetaJ,val,x00R,x00I,causalData,sigVars,sigList,flatCons,psdCount},sigVars=Table[SMU$AP$MakeRealSym["sB"<>ToString[k],dR,runID],{k,M}];sigList=sigVars[[All,"M"]];
vars=Join[{eps},Flatten[sigVars[[All,"Vars"]]]];consPSD=Join[{eps>=0},Table[VectorGreaterEqual[{sigList[[k]],0},{"SemidefiniteCone",dR}],{k,M}]];
wBeta=Table[Sum[lambdaInfos[lam]["d"]*Re[Tr[WRed[lam] . VB[[k]][lam]]],{lam,Keys[lambdaInfos]}],{k,M}];
dBetaJ=Table[Sum[lambdaInfos[lam]["d"]*Re[Tr[dWRed[lam][[j]] . VB[[k]][lam]]],{lam,Keys[lambdaInfos]}],{k,M},{j,t}];
consLU=Flatten@Table[val=Sum[dBetaJ[[k,j]]*sigList[[k,1,i+1]],{k,M}];{-eps<=val-KroneckerDelta[i,j],val-KroneckerDelta[i,j]<=eps},{i,1,t},{j,1,t}];
consMean=Flatten@Table[val=Sum[wBeta[[k]]*sigList[[k,1,i+1]],{k,M}];{-eps<=val,val<=eps},{i,1,t}];
Do[x00R[lam]=Sum[sigList[[k,1,1]]*Re[VB[[k]][lam]],{k,M}];x00I[lam]=Sum[sigList[[k,1,1]]*Im[VB[[k]][lam]],{k,M}];,{lam,Keys[lambdaInfos]}];
causalData=SMU$SymAP$BuildCausalConstraints[x00R,x00I,lambdaInfos,SchurByLevel,U,strategyType,qn,dDim,dTot,lenS,allsys,eps,runID];
vars=Join[vars,causalData["Vars"]];cons=Join[consPSD,consLU,consMean,causalData["Constraints"]];
flatCons=Flatten[cons];psdCount=Count[flatCons,_VectorGreaterEqual];
Print[Style[StringForm["      [SymAP `1` Step B] Vars: `2`, PSD Cons: `3`, Other Cons: `4`",strategyType,Length[vars],psdCount,Length[flatCons]-psdCount],Gray]];
obj=Sum[wBeta[[k]]*Tr[Gmat . sigList[[k]]],{k,M}]+penaltyLambda*eps;
sol=SMU$AP$SafeSolve[obj,cons,vars];
If[sol===$Failed,Return[{$Failed,VB,1.0}]];
{(obj/. sol)-penaltyLambda*(eps/. sol),Table[Module[{tr=Re[Tr[sigList[[k]]/. sol]]},If[tr<10^-5,SMU$AP$RandomRealSymPSD[dR],(sigList[[k]]/. sol)/tr]],{k,M}],eps/. sol}];
SMU$AP$FOStepA[VA_,WChoi_,dWList_,Gmat_,dDim_,qn_,channelOp_,penaltyLambda_,runID_String]:=Module[{M=Length[VA],dR=Length[VA[[1]]],t=Length[dWList],dSys=dDim^(2*qn),eps,tauVars,tauList,tauRList,tauIList,consPSD,consLU,consMean,consCausal,consTrace,cons,objTarget,objPenalty,obj,vars,sol,pAlpha,cAlphaI,gAlpha,val,X00R,X00I,flatCons,psdCount},With[{dSysVal=dSys},eps=Symbol["epsFOA"<>runID];tauVars=Table[SMU$AP$MakeHermitian["tauFOA"<>ToString[k],dSysVal,runID],{k,M}];];
tauList=tauVars[[All,"C"]];tauRList=tauVars[[All,"R"]];tauIList=tauVars[[All,"I"]];
vars=Join[{eps},Flatten[tauVars[[All,"Vars"]]]];
consPSD=Join[{eps>=0},Table[VectorGreaterEqual[{tauList[[k]],0},{"SemidefiniteCone",dSys}],{k,M}]];
pAlpha=Table[VA[[k,1,1]],{k,M}];gAlpha=Table[Tr[Gmat . VA[[k]]],{k,M}];cAlphaI=Table[VA[[k,1,i+1]],{k,M},{i,t}];
consLU=Flatten@Table[val=Sum[cAlphaI[[k,i]]*SMU$AP$ReTr[dWList[[j]],tauRList[[k]],tauIList[[k]]],{k,M}];{-eps<=val-KroneckerDelta[i,j],val-KroneckerDelta[i,j]<=eps},{i,1,t},{j,1,t}];
consMean=Flatten@Table[val=Sum[cAlphaI[[k,i]]*SMU$AP$ReTr[WChoi,tauRList[[k]],tauIList[[k]]],{k,M}];{-eps<=val,val<=eps},{i,1,t}];
X00R=Sum[pAlpha[[k]]*tauRList[[k]],{k,M}];X00I=Sum[pAlpha[[k]]*tauIList[[k]],{k,M}];
consCausal=Join[SMU$AP$CleanEqs[channelOp[X00R]],SMU$AP$CleanEqs[channelOp[X00I]]];
consTrace={-eps<=Tr[X00R]-dDim^qn<=eps};
cons=Join[consPSD,consLU,consMean,consCausal,consTrace];
flatCons=Flatten[cons];psdCount=Count[flatCons,_VectorGreaterEqual];
Print[Style[StringForm["      [FO FullSpace Step A] Vars: `1`, PSD Cons: `2`, Other Cons: `3`",Length[vars],psdCount,Length[flatCons]-psdCount],Gray]];
objTarget=Sum[gAlpha[[k]]*SMU$AP$ReTr[WChoi,tauRList[[k]],tauIList[[k]]],{k,M}];
obj=objTarget+penaltyLambda*eps;
sol=SMU$AP$SafeSolve[obj,cons,vars];
If[sol===$Failed,Return[{$Failed,VA,1.0,$Failed}]];
Module[{tauVals,newVB},tauVals=tauList/. sol;newVB=Table[Module[{tr=Re[Tr[tauVals[[k]]]]},If[tr<10^-5,IdentityMatrix[dSys]/dSys,tauVals[[k]]/tr]],{k,M}];{(objTarget/. sol),newVB,(eps/. sol),sol}]];
SMU$AP$FOStepB[VB_,WChoi_,dWList_,Gmat_,dDim_,qn_,channelOp_,penaltyLambda_,runID_String]:=Module[{M=Length[VB],t=Length[dWList],eps,sigVars,sigList,consPSD,consLU,consMean,consCausal,consTrace,cons,objTarget,objPenalty,obj,vars,sol,wBeta,dBetaJ,val,X00R,X00I,causalEqList,traceEq,dR,flatCons,psdCount},dR=t+1;
With[{dRVal=dR},eps=Symbol["epsFOB"<>runID];sigVars=Table[SMU$AP$MakeRealSym["sigFOB"<>ToString[k],dRVal,runID],{k,M}];];
sigList=sigVars[[All,"M"]];vars=Join[{eps},Flatten[sigVars[[All,"Vars"]]]];
consPSD=Join[{eps>=0},Table[VectorGreaterEqual[{sigList[[k]],0},{"SemidefiniteCone",dR}],{k,M}]];
wBeta=Table[Re[Tr[WChoi . VB[[k]]]],{k,M}];dBetaJ=Table[Re[Tr[dWList[[j]] . VB[[k]]]],{k,M},{j,t}];
consLU=Flatten@Table[val=Sum[dBetaJ[[k,j]]*sigList[[k,1,i+1]],{k,M}];{-eps<=val-KroneckerDelta[i,j],val-KroneckerDelta[i,j]<=eps},{i,1,t},{j,1,t}];
consMean=Flatten@Table[val=Sum[wBeta[[k]]*sigList[[k,1,i+1]],{k,M}];{-eps<=val,val<=eps},{i,1,t}];
X00R=Sum[sigList[[k,1,1]]*Re[VB[[k]]],{k,M}];X00I=Sum[sigList[[k,1,1]]*Im[VB[[k]]],{k,M}];
causalEqList=DeleteCases[Flatten[Chop[Normal[channelOp[X00R+I X00I]],10^-8]],0|0.];
consCausal=Flatten@Table[{-eps<=Re[eq]<=eps,-eps<=Im[eq]<=eps},{eq,causalEqList}];
traceEq=Sum[sigList[[k,1,1]],{k,M}]-dDim^qn;consTrace={-eps<=traceEq,traceEq<=eps};
cons=Join[consPSD,consLU,consMean,consCausal,consTrace];
flatCons=Flatten[cons];psdCount=Count[flatCons,_VectorGreaterEqual];
Print[Style[StringForm["      [FO FullSpace Step B] Vars: `1`, PSD Cons: `2`, Other Cons: `3`",Length[vars],psdCount,Length[flatCons]-psdCount],Gray]];
objTarget=Sum[wBeta[[k]]*Tr[Gmat . sigList[[k]]],{k,M}];
obj=objTarget+penaltyLambda*eps;
sol=SMU$AP$SafeSolve[obj,cons,vars];
If[sol===$Failed,Return[{$Failed,VB,1.0}]];
Module[{sigVals,newVA},sigVals=sigList/. sol;newVA=Table[Module[{tr=Re[Tr[sigVals[[k]]]]},If[tr<10^-5,SMU$AP$RandomRealSymPSD[dR],sigVals[[k]]/tr]],{k,M}];{(objTarget/. sol),newVA,(eps/. sol)}]];

(*-------------------------------------------------------------------------*)
(*\:6a21\:5757 4\:ff1a\:4e3b\:5305\:88f9\:5668\:4e0e\:7b56\:7565\:63d0\:53d6*)
(*-------------------------------------------------------------------------*)
ClearAll[ExtractOptimalStrategyUnified,SMU$AP$RealRankOneDecomposition,SMU$AP$TauFullFromSolution,SMU$AP$RecoverPhysicalImplementation,FindBestTCRBUnified];
ExtractOptimalStrategyUnified[strategyType_,finalVA_,finalSol_,M_,dDim_,qn_,lenS_,lambdaInfos_,U_,runID_]:=Module[{tauVars,activeIndices,cleanVA,X00=SparseArray[{},{lenS,lenS}]},activeIndices=Flatten@Position[finalVA[[All,1,1]],_?(#>10^-6&)];
If[Length[activeIndices]==0,Return[$Failed]];
If[strategyType==="FO",Do[tauVars[k]=SMU$AP$MakeHermitian["tauFOA"<>ToString[k],dDim^(2*qn),runID];
X00+=finalVA[[k,1,1]]*(tauVars[k]["C"]/. finalSol);,{k,activeIndices}];,Do[Module[{tauFull=SparseArray[{},{lenS,lenS}]},Do[tauVars[k,lam]=SMU$AP$MakeHermitian["tA"<>ToString[k]<>SMU$Sanitize[lam],lambdaInfos[lam]["m"],runID];
tauFull+=SparseArray[U[[All,lambdaInfos[lam]["Indices"]]] . KroneckerProduct[IdentityMatrix[lambdaInfos[lam]["d"],SparseArray],tauVars[k,lam]["C"]/. finalSol] . ConjugateTranspose[U[[All,lambdaInfos[lam]["Indices"]]]]];,{lam,Keys[lambdaInfos]}];
X00+=finalVA[[k,1,1]]*tauFull;],{k,activeIndices}];];
X00=Chop[(X00+ConjugateTranspose[X00])/2,10^-8];
<|"ActiveVertices"->Length[activeIndices],"Trace"->Re[Tr[X00]],"IsHermitian"->(Norm[X00-ConjugateTranspose[X00]]==0)|>];

SMU$AP$RealRankOneDecomposition[sigma_,tol_:10.^-9]:=Module[{sig,evals,evecs,ord},
sig=Chop[Re[(sigma+Transpose[sigma])/2],tol];
{evals,evecs}=Eigensystem[sig];
ord=Reverse[Ordering[Re[evals]]];
Table[Sqrt[Max[0.,Re[evals[[idx]]]]]*Chop[Re[evecs[[idx]]],tol],{idx,Select[ord,Re[evals[[#]]]>tol&]}]];

SMU$AP$TauFullFromSolution[strategyType_,k_Integer,finalSol_,dDim_,qn_,lenS_,lambdaInfos_,U_,runID_]:=Module[{tauVars,tauFull},
If[strategyType==="FO",
tauVars=SMU$AP$MakeHermitian["tauFOA"<>ToString[k],dDim^(2*qn),runID];
Return[Chop[(tauVars["C"]/. finalSol),10^-8]];
];
tauFull=SparseArray[{},{lenS,lenS}];
Do[
tauVars=SMU$AP$MakeHermitian["tA"<>ToString[k]<>SMU$Sanitize[lam],lambdaInfos[lam]["m"],runID];
tauFull+=SparseArray[U[[All,lambdaInfos[lam]["Indices"]]] .
KroneckerProduct[IdentityMatrix[lambdaInfos[lam]["d"],SparseArray],tauVars["C"]/. finalSol] .
ConjugateTranspose[U[[All,lambdaInfos[lam]["Indices"]]]]];
,{lam,Keys[lambdaInfos]}];
Chop[(tauFull+ConjugateTranspose[tauFull])/2,10^-8]];

SMU$AP$RecoverPhysicalImplementation[strategyType_,finalVA_,finalSol_,G0_,WChoi_,dWChoiList_,dDim_,qn_,lenS_,lambdaInfos_,U_,runID_,theta0_:Automatic,tol_:10.^-8,v0Tol_:Automatic]:=Module[
{M=Length[finalVA],t=Length[G0],theta,zeroV0Tol,dR,Gmat,tauFullList,branches={},droppedBranches={},X00=SparseArray[{},{lenS,lenS}],sumM=SparseArray[{},{lenS,lenS}],apObjective=0.,crec=0.,includedObjective=0.,droppedObjective=0.,rankObjective=0.,rankData,rankRecon,rankReconErrors={},shift,prob,dProb,est,matM,wTau,rankContribution,localMean,localJac,probSum,sigmaMinEig,tauMinEig,branchProbMin,branchProbMax,minAbsNonzeroV0,maxAbsShiftNorm,maxBranchContribution,maxDroppedContribution,nearZeroV0Count},
theta=If[theta0===Automatic,ConstantArray[0.,t],theta0];
zeroV0Tol=If[v0Tol===Automatic,100 tol,v0Tol];
dR=t+1;Gmat=ConstantArray[0,{dR,dR}];Gmat[[2;;,2;;]]=G0;
tauFullList=Table[SMU$AP$TauFullFromSolution[strategyType,k,finalSol,dDim,qn,lenS,lambdaInfos,U,runID],{k,M}];
sigmaMinEig=Min[Flatten[Table[Eigenvalues[Chop[Re[(finalVA[[k]]+Transpose[finalVA[[k]]])/2],tol]],{k,M}]]];
tauMinEig=Min[Flatten[Table[Eigenvalues[Chop[(tauFullList[[k]]+ConjugateTranspose[tauFullList[[k]]])/2,tol]],{k,M}]]];
Do[
X00+=Re[finalVA[[k,1,1]]]*tauFullList[[k]];
wTau=Re[Tr[WChoi . tauFullList[[k]]]];
apObjective+=Re[Tr[Gmat . finalVA[[k]]]]*wTau;
rankData=SMU$AP$RealRankOneDecomposition[finalVA[[k]],tol];
rankRecon=If[Length[rankData]>0,Total[Outer[Times,#,#]&/@rankData],ConstantArray[0,Dimensions[finalVA[[k]]]]];
AppendTo[rankReconErrors,Norm[Chop[rankRecon-finalVA[[k]],tol],"Frobenius"]];
Do[
rankContribution=Re[(Rest[v] . G0 . Rest[v])*wTau];
rankObjective+=rankContribution;
If[Abs[v[[1]]]>zeroV0Tol,
shift=Table[v[[i+1]]/v[[1]],{i,t}];
matM=v[[1]]^2*tauFullList[[k]];
prob=Re[v[[1]]^2*wTau];
dProb=Table[Re[v[[1]]^2*Tr[dWChoiList[[j]] . tauFullList[[k]]]],{j,t}];
est=theta+shift;
crec+=prob*(shift . G0 . shift);
includedObjective+=rankContribution;
sumM+=matM;
AppendTo[branches,<|"Alpha"->k,"v0"->v[[1]],"Vector"->v,"M"->Chop[matM,tol],"Shift"->shift,"Estimator"->est,"Probability"->prob,"DerivativeProbability"->dProb,"ObjectiveContribution"->rankContribution,"CrecContribution"->Re[prob*(shift . G0 . shift)]|>],
droppedObjective+=rankContribution;
AppendTo[droppedBranches,<|"Alpha"->k,"Vector"->v,"ObjectiveContribution"->rankContribution|>]
],
{v,rankData}]
,{k,M}];
probSum=If[Length[branches]>0,Total[branches[[All,"Probability"]]],0.];
branchProbMin=If[Length[branches]>0,Min[branches[[All,"Probability"]]],0.];
branchProbMax=If[Length[branches]>0,Max[branches[[All,"Probability"]]],0.];
minAbsNonzeroV0=If[Length[branches]>0,Min[Abs[branches[[All,"v0"]]]],Infinity];
maxAbsShiftNorm=If[Length[branches]>0,Max[Norm /@ branches[[All,"Shift"]]],0.];
maxBranchContribution=If[Length[branches]>0,Max[Abs[branches[[All,"CrecContribution"]]]],0.];
maxDroppedContribution=If[Length[droppedBranches]>0,Max[Abs[droppedBranches[[All,"ObjectiveContribution"]]]],0.];
nearZeroV0Count=If[Length[branches]>0,Count[Abs[branches[[All,"v0"]]],_?(#<zeroV0Tol&)],0];
localMean=If[Length[branches]>0,Total[(#["Probability"]*#["Shift"])&/@branches],ConstantArray[0.,t]];
localJac=Table[If[Length[branches]>0,Total[(#["DerivativeProbability"][[j]]*#["Shift"][[i]])&/@branches],0.],{i,t},{j,t}];
<|
"Branches"->branches,
"DroppedZeroV0Branches"->droppedBranches,
"POVM"->If[Length[branches]>0,branches[[All,"M"]],{}],
"Estimators"->If[Length[branches]>0,branches[[All,"Estimator"]],{}],
"X00"->Chop[(X00+ConjugateTranspose[X00])/2,tol],
"POVMSum"->Chop[(sumM+ConjugateTranspose[sumM])/2,tol],
"POVMSumError"->Norm[Chop[sumM-X00,tol],"Frobenius"],
"ProbabilitySum"->probSum,
"LocalMeanShift"->Chop[localMean,tol],
"LocalJacobian"->Chop[localJac,tol],
"LocalUnbiasednessError"->Max[Norm[Chop[localMean,tol]],Norm[Chop[localJac-IdentityMatrix[t],tol],"Frobenius"]],
"Crec"->Chop[Re[crec],tol],
"APObjective"->Chop[Re[apObjective],tol],
"RankObjective"->Chop[Re[rankObjective],tol],
"IncludedObjective"->Chop[Re[includedObjective],tol],
"DroppedObjective"->Chop[Re[droppedObjective],tol],
"CrecVsAPObjectiveError"->Chop[Re[apObjective-crec-droppedObjective],tol],
"RankVsAPObjectiveError"->Chop[Re[apObjective-rankObjective],tol],
"CrecVsIncludedObjectiveError"->Chop[Re[includedObjective-crec],tol],
"SigmaMinEigenvalue"->N[sigmaMinEig],
"TauMinEigenvalue"->N[tauMinEig],
"SigmaRankReconstructionError"->If[Length[rankReconErrors]>0,Max[rankReconErrors],0.],
"BranchProbabilityMin"->N[branchProbMin],
"BranchProbabilityMax"->N[branchProbMax],
"MinAbsNonzeroV0"->N[minAbsNonzeroV0],
"MaxAbsShiftNorm"->N[maxAbsShiftNorm],
"MaxBranchCrecContribution"->N[maxBranchContribution],
"MaxDroppedObjectiveContribution"->N[maxDroppedContribution],
"ZeroV0Tolerance"->N[zeroV0Tol],
"NearZeroV0Count"->nearZeroV0Count,
"NumBranches"->Length[branches],
"NumDroppedZeroV0Branches"->Length[droppedBranches]
|>];

FindBestTCRBUnified[WRed_,dWRed_,WSingle_,dWSingleList_,G0_,dDim_,qn_,dTot_,lenS_,allsys_,lambdaInfos_,SchurByLevel_,U_,strategyType_,nPoly_,nIter_,nRestarts_,tol_:10.^-5]:=Module[{results,bestVal,bestIdx,qnchoi,dWnList,channelOp},Print[Style["\n[TCRB] Starting Multi-start AP Optimization (Strategy: "<>strategyType<>", nRuns="<>ToString[nRestarts]<>")",Bold,Blue]];
qnchoi=If[qn==1,WSingle,KroneckerProduct@@ConstantArray[WSingle,qn]];
dWnList=Table[If[qn==1,dw,Sum[KroneckerProduct@@ReplacePart[ConstantArray[WSingle,qn],k->dw],{k,1,qn}]],{dw,dWSingleList}];
If[strategyType==="FO",channelOp=mPj[QJ[qn],allsys,dDim];];
results=Table[Module[{t=If[strategyType==="FO",Length[dWnList],Length[dWRed[Keys[dWRed][[1]]]]],dR,Gmat,VA,VB,step,resA,resB,valObj=$Failed,epsVal=1.0,valOld=10^10,runID="R"<>ToString[i]<>strategyType,converged=False},dR=t+1;Gmat=ConstantArray[0,{dR,dR}];Gmat[[2;;,2;;]]=G0;
VA=Table[SMU$AP$RandomRealSymPSD[dR],{nPoly-1}];AppendTo[VA,IdentityMatrix[dR]/dR];
Print[Style["--- Run #"<>ToString[i]<>" ---",Bold]];
For[step=1,step<=nIter&&!converged,step++,resA=If[strategyType==="FO",SMU$AP$FOStepA[VA,qnchoi,dWnList,Gmat,dDim,qn,channelOp,10^5,runID<>"S"<>ToString[step]],SMU$SymAP$StepA[VA,WRed,dWRed,Gmat,dDim,qn,dTot,lenS,allsys,lambdaInfos,SchurByLevel,U,strategyType,10^5,runID<>"S"<>ToString[step]]];
If[resA[[1]]===$Failed,Print[Style["    Iter "<>ToString[step]<>"A: Failed!",Orange]];Break[]];
valObj=resA[[1]];VB=resA[[2]];epsVal=resA[[3]];
Print[StringForm["    Iter `1`A: TCRB = `2` (eps = `3`)",step,valObj,epsVal]];
If[epsVal<10^-6&&Abs[valOld-valObj]<tol,converged=True;Break[]];valOld=valObj;
If[step<nIter,resB=If[strategyType==="FO",SMU$AP$FOStepB[VB,qnchoi,dWnList,Gmat,dDim,qn,channelOp,10^5,runID<>"S"<>ToString[step]],SMU$SymAP$StepB[VB,WRed,dWRed,Gmat,dDim,qn,dTot,lenS,allsys,lambdaInfos,SchurByLevel,U,strategyType,10^5,runID<>"S"<>ToString[step]]];
If[resB[[1]]===$Failed,Print[Style["    Iter "<>ToString[step]<>"B: Failed!",Orange]];Break[]];
valObj=resB[[1]];VA=resB[[2]];epsVal=resB[[3]];
Print[StringForm["    Iter `1`B: TCRB = `2` (eps = `3`)",step,valObj,epsVal]];
If[epsVal<10^-6&&Abs[valOld-valObj]<tol,converged=True;Break[]];valOld=valObj;];];
If[valObj===$Failed,$Failed,Module[{finalRes,stratData,recovery},Print[Style["    Convergence reached. Performing extraction...",Gray]];
finalRes=Quiet@Check[If[strategyType==="FO",SMU$AP$FOStepA[VA,qnchoi,dWnList,Gmat,dDim,qn,channelOp,10^5,runID<>"Final"],SMU$SymAP$StepA[VA,WRed,dWRed,Gmat,dDim,qn,dTot,lenS,allsys,lambdaInfos,SchurByLevel,U,strategyType,10^5,runID<>"Final"]],$Failed];
If[finalRes===$Failed||!ListQ[finalRes]||Length[finalRes]<4||finalRes[[1]]===$Failed||finalRes[[4]]===$Failed,Return[$Failed]];
stratData=Quiet@Check[ExtractOptimalStrategyUnified[strategyType,VA,finalRes[[4]],Length[VA],dDim,qn,lenS,lambdaInfos,U,runID<>"Final"],$Failed];
recovery=Quiet@Check[SMU$AP$RecoverPhysicalImplementation[strategyType,VA,finalRes[[4]],G0,qnchoi,dWnList,dDim,qn,lenS,lambdaInfos,U,runID<>"Final",Automatic,10.^-8,10.^-6],$Failed];
If[recovery===$Failed,Return[$Failed]];
<|"Bound"->finalRes[[1]],"FinalEps"->finalRes[[3]],"Strategy"->stratData,"Recovery"->recovery,"Crec"->recovery["Crec"],"APObjective"->recovery["APObjective"]|>]]],{i,nRestarts}];
results=Select[DeleteCases[results,$Failed],AssociationQ[#]&&KeyExistsQ[#,"Bound"]&&NumericQ[N[#["Bound"]]]&];
If[Length[results]==0,Return[$Failed]];
bestVal=Min[results[[All,"Bound"]]];bestIdx=FirstPosition[results[[All,"Bound"]],bestVal][[1]];
Print[Style["\nBest "<>strategyType<>" TCRB Bound (Min): "<>ToString[bestVal]<>" (from Run #"<>ToString[bestIdx]<>")",Bold,Darker[Red]]];
results[[bestIdx]]];


(* ::Input:: *)
(*(* =========================================================================*)(*\:7ec8\:6781\:7efc\:5408\:6d4b\:8bd5\:ff1a\:6240\:6709\:7b56\:7565 vs \:6240\:6709\:754c (\:81ea\:52a8\:8bc6\:522b\:7ea6\:5316\:4e0e\:975e\:7ea6\:5316)*)(* =========================================================================*)Print[Style["\n======== \:542f\:52a8\:5168\:7b56\:7565\:591a\:53c2\:6570\:7cbe\:5bc6\:6d4b\:91cf\:7edf\:4e00\:6d4b\:8bd5 ========",Bold,Blue]];*)
(**)
(*(*1. \:5b9a\:4e49\:7269\:7406\:6a21\:578b*)*)
(*{W1a,dW1a}=kraustToWdW2[Module[{K0,K1,K2,K3},K0=Cos[Pi/4] {{1,0},{0,Sqrt[1-gg]}} . MatrixExp[-I \[Omega] PauliMatrix[3]/2];*)
(*K1=Cos[Pi/4] {{0,Sqrt[gg]},{0,0}} . MatrixExp[-I \[Omega] PauliMatrix[3]/2];*)
(*K2=Sin[Pi/4] {{Sqrt[1-gg],0},{0,1}} . MatrixExp[-I \[Omega] PauliMatrix[3]/2];*)
(*K3=Sin[Pi/4] {{0,0},{Sqrt[gg],0}} . MatrixExp[-I \[Omega] PauliMatrix[3]/2];*)
(*{K0,K1,K2,K3}],{\[Omega],0.5},{gg,0.314}];*)
(**)
(*G0=IdentityMatrix[2];qn=2;dDim=2;dTot=4;lenS=dTot^qn;*)
(*allsys=Table[{T["i",i],T["o",i]},{i,qn}]//Flatten;*)
(**)
(*(*2. \:524d\:7f6e\:6570\:636e\:51c6\:5907*)*)
(*Print["[Init] \:9884\:8ba1\:7b97 Schur \:53d8\:6362\:4e0e\:57fa\:7840\:4fe1\:9053\:5f20\:91cf\:6295\:5f71..."];*)
(*schurData=SMU$Schur[qn,dTot,"QCQC",MachinePrecision,False];*)
(*U=schurData["U"];lambdaInfos=schurData["lambdaInfos"];SchurByLevel=schurData["SchurByLevel"];*)
(*preppedData=SMU$SymAP$PrepareData[W1a,dW1a,qn,U,lambdaInfos];*)
(*WRed=preppedData["WRed"];dWRed=preppedData["dWRed"];*)
(**)
(*(*3. \:5b9a\:4e49\:626b\:63cf\:7684\:7b56\:7565\:4e0e\:754c*)*)
(*strategies={(*"Para","FO","Sup",*)"QCQC","ICO"};*)
(*bounds={"SLD","Holevo","NH","TCRB"};*)
(*totalTasks=Length[strategies]*Length[bounds];*)
(*currentTask=0;*)
(**)
(*resultsMatrix=Monitor[Table[currentTask++;*)
(*Module[{res,tcrbResult},If[bnd=!="TCRB",res=SymmetricMetrologyUnifiedModule[W1a,dW1a,qn,G0,stra,bnd,"Verbose"->False];*)
(*If[res===$Failed,res="Failed"];,tcrbResult=FindBestTCRBUnified[WRed,dWRed,W1a,dW1a,G0,dDim,qn,dTot,lenS,allsys,lambdaInfos,SchurByLevel,U,stra,15,10,3,10.^-6];*)
(*If[tcrbResult===$Failed,res="Failed",res=tcrbResult["Bound"];*)
(*Print[Style[StringForm["  [TCRB Extracted - `1`] Vertices: `2`, Trace: `3`, Hermitian: `4`",stra,tcrbResult["Strategy","ActiveVertices"],tcrbResult["Strategy","Trace"],tcrbResult["Strategy","IsHermitian"]],Darker[Green]]];];];*)
(*res],{stra,strategies},{bnd,bounds}],Row[{"\:603b\:4f53\:8fdb\:5ea6: ",currentTask," / ",totalTasks," (\:5f53\:524d\:8ba1\:7b97: ",stra," -> ",bnd,")"}]];*)
(**)
(*(*4. \:6253\:5370\:6700\:7ec8\:7ed3\:679c\:8868*)*)
(*Print[Style["\n======== \:7ec8\:6781\:7efc\:5408\:6bd4\:8f83\:7ed3\:679c\:6c47\:603b ========",Bold,Darker[Green]]];*)
(*formattedMatrix=Map[If[NumberQ[#],ToString[NumberForm[#,{6,6}]],#]&,resultsMatrix,{2}];*)
(*gridData=MapThread[Prepend[#1,#2]&,{formattedMatrix,strategies}];*)
(*header=Prepend[bounds,Style["Strategy \\ Bound",Bold]];*)
(*gridData=Prepend[gridData,header];*)
(*Grid[gridData,Frame->All,Background->{None,{LightGray,None}},Alignment->Center,ItemSize->{12,2}]*)


(* ::Text:: *)
(*\:5386\:53f2\:8bd5\:9a8c*)


(* ::Text:: *)
(*\:5386\:53f2\:4e2d\:65ad*)
