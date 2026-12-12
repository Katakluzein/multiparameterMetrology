(* ::Package:: *)

(* ::Title:: *)
(*Adaptive-Polytope Dual See-Saw (Relaxation)*)


(* :Title:        Adaptive-Polytope Dual See-Saw (Relaxation)                                                       *)
(* :Context:      multiparameterMetrology`                                       *)
(* :File:         09_AdaptivePolytopeDual.wl                                                     *)

(* =========================================================================== *)
(*  Adaptive-Polytope Dual See-Saw (Relaxation)
  The dual-side adaptive-polytope (AP) algorithm for fast,
    approximate TCRB bounds.
  
    Public function:
      `SMU$DualAP$UnifiedMain[W, dW, G0, qn, strategy, nPoly, nIter, nRestarts, tol]`
  
    Implements a stabilized see-saw between vertex updates Step A and
    Step B with a slack variable epsilon, soft time limit, and per-step
    health monitoring of the maximum absolute value of every variable
    group (mu, h, Z, S, Ext).

  All function names and implementations are preserved verbatim from the
  original monolithic notebook. Only the file layout has been changed so
  that the project can be loaded as a Wolfram Language paclet / package.
*)
(* =========================================================================== *)


(* ::Section:: *)
(*AP\:ff08Dual slack\:ff09*)


(* ::Input::Initialization:: *)
(*---\:8f85\:52a9\:5de5\:5177\:ff1a\:53d8\:91cf\:751f\:6210---*)SMU$AP$MakeHermVar[prefix_,dim_]:=Module[{mat=ConstantArray[0,{dim,dim}],vars={}},Do[Module[{symR=Symbol[prefix<>"R"<>ToString[i]<>"c"<>ToString[j]]},If[i==j,mat[[i,i]]=symR;AppendTo[vars,symR];,Module[{symI=Symbol[prefix<>"I"<>ToString[i]<>"c"<>ToString[j]]},mat[[i,j]]=symR+I*symI;mat[[j,i]]=symR-I*symI;
AppendTo[vars,symR];AppendTo[vars,symI];]]],{i,1,dim},{j,i,dim}];
<|"M"->mat,"Vars"->vars|>];
SMU$AP$MakeRealSym[prefix_,dim_]:=Module[{mat=ConstantArray[0,{dim,dim}],vars={}},Do[Module[{sym=Symbol[prefix<>"R"<>ToString[i]<>"c"<>ToString[j]]},mat[[i,j]]=sym;mat[[j,i]]=sym;AppendTo[vars,sym];],{i,1,dim},{j,i,dim}];
<|"M"->mat,"Vars"->DeleteDuplicates[vars]|>];
SMU$ProjectToPSD[mat_]:=Module[{evals,evecs,hermMat},hermMat=Normal[mat];
hermMat=(hermMat+ConjugateTranspose[hermMat])/2;
{evals,evecs}=Eigensystem[hermMat];
Chop[Sum[Max[0.0,Re[evals[[i]]]]*Outer[Times,Normalize[evecs[[i]]],Conjugate[Normalize[evecs[[i]]]]],{i,Length[evals]}],10^-8]];

SMU$AP$RandomPureState[dim_]:=Module[{vec},vec=Normalize[RandomComplex[{-1-I,1+I},dim]];
Outer[Times,vec,Conjugate[vec]]];
SMU$AP$UpdateVerticesA[rawDualBlocks_,targetDim_,targetNPoly_,threshold_:10.^-6]:=Module[{validVertices={},nMissing,newRandomVertices},Do[Module[{block=rawDualBlocks[[k]],tr,cleanMat},tr=Re[Tr[block]];
If[tr>threshold,cleanMat=(*SMU$ProjectToPSD*)Identity[block/tr];AppendTo[validVertices,cleanMat];];],{k,Length[rawDualBlocks]}];
nMissing=targetNPoly-Length[validVertices];
If[nMissing>0,newRandomVertices=Table[SMU$AP$RandomPureState[targetDim],{nMissing}];Return[Join[validVertices,newRandomVertices]];];
RandomSample[validVertices,targetNPoly]];
(*---\:4e13\:7528\:9876\:70b9\:66f4\:65b0\:6a21\:5757 (\:4e25\:683c\:9075\:5faa PURE STATE FIXED \:903b\:8f91)---*)
SMU$AP$UpdateVerticesB[rawDualBlocks_,targetNPoly_,lambdaKeys_,lambdaInfos_,threshold_:10.^-6]:=Module[{validVertices={},nMissing,newRandomVertices,RandomVB},RandomVB[]:=Module[{assoc=Association[],tr=0,mat,dim},Do[dim=lambdaInfos[lam]["m"];mat=SMU$AP$RandomPureState[dim];assoc[lam]=mat;tr+=lambdaInfos[lam]["d"]*Re[Tr[mat]];,{lam,lambdaKeys}];
Map[#/tr&,assoc]];
Do[Module[{blockAssoc,tr,cleanAssoc=Association[]},blockAssoc=AssociationThread[lambdaKeys->rawDualBlocks[[k]]];
tr=Sum[lambdaInfos[lam]["d"]*Re[Tr[blockAssoc[lam]]],{lam,lambdaKeys}];
If[tr>threshold,Do[cleanAssoc[lam]=Identity[blockAssoc[lam]/tr];,{lam,lambdaKeys}];
AppendTo[validVertices,cleanAssoc];];],{k,Length[rawDualBlocks]}];
nMissing=targetNPoly-Length[validVertices];
If[nMissing>0,newRandomVertices=Table[RandomVB[],{nMissing}];Return[Join[validVertices,newRandomVertices]]];
RandomSample[validVertices,targetNPoly]];

SMU$AP$UpdateVerticesA[rawDualBlocks_,targetDim_,targetNPoly_,threshold_:10.^-6]:=Module[{validVertices={},nMissing,newRandomVertices},Do[Module[{block=rawDualBlocks[[k]],tr,cleanMat},tr=Re[Tr[block]];
If[tr>threshold,cleanMat=(*SMU$ProjectToPSD*)Identity[block/tr];AppendTo[validVertices,cleanMat];];],{k,Length[rawDualBlocks]}];
nMissing=targetNPoly-Length[validVertices];
If[nMissing>0,newRandomVertices=Table[SMU$AP$RandomPureState[targetDim],{nMissing}];Return[Join[validVertices,newRandomVertices]];];
RandomSample[validVertices,targetNPoly]];


(* =========================================================================*)(*\:7edf\:4e00\:591a\:53c2\:6570 TCRB \:5bf9\:5076 AP \:7b97\:6cd5\:6846\:67b6 (\:5168\:53d8\:91cf\:5065\:5eb7\:5ea6\:76d1\:63a7+\:8f6f\:8d85\:65f6\:4fdd\:62a4)*)(* =========================================================================*)Clear[SMU$DualAP$UnifiedMain];
Options[SMU$DualAP$UnifiedMain]={"Verbose"->True,"WorkingPrecision"->MachinePrecision,"TimeLimit"->Infinity};

SMU$DualAP$UnifiedMain[W_,dWList_,G0_,qn_,strategyType_String:"ICO",nPoly_Integer:15,nIter_Integer:10,nRestarts_Integer:3,tol_:10.^-5,opts:OptionsPattern[]]:=Module[{wp,isVerbose,timeLimAP,startTimeAP,globalBestObj,initData,t,dR,Gmat,dTot,dDim,allsys,qnchoi,dWnList,schurData,U,lambdaInfos,lambdaKeys,QCrossBlock,sVarData,sVars,flatSVars,WRed,dWRed,mappedSAssoc,allBounds,VA,VB,valOld,converged,epsMax
,resA,resB,lastValidObj,omegaVal,bestVal,dOut,globalExtraCons,globalExtraVars,StepA,StepB,getSlam,runID,r,step,getSafeMax},startTimeAP=SessionTime[];
timeLimAP=OptionValue["TimeLimit"];
globalBestObj=Infinity;
wp=OptionValue["WorkingPrecision"];
isVerbose=OptionValue["Verbose"];
initData=SMU$Init[W,dWList,qn,strategyType,"SLD",isVerbose];
t=initData["tParams"];dTot=initData["dTot"];dDim=initData["dDim"];dOut=dDim;
allsys=initData["allsys"];qnchoi=initData["qnchoi"];dWnList=initData["dWnList"];dR=t+1;
Gmat=ConstantArray[0,{dR,dR}];Gmat[[2;;,2;;]]=G0;
schurData=SMU$Schur[qn,dTot,strategyType,wp,isVerbose];
U=schurData["U"];lambdaInfos=schurData["lambdaInfos"];lambdaKeys=Keys[lambdaInfos];
QCrossBlock=SMU$BuildQCrossBlock[strategyType,qn,dDim,allsys,U,lambdaInfos,isVerbose];
sVarData=SMU$BuildSVars[strategyType,qn,lambdaInfos,schurData["SchurByLevel"]];
sVars=sVarData["sVars"];
flatSVars=DeleteDuplicates[Flatten[Variables[Values[sVars]]]];
WRed=AssociationMap[SMU$CleanHerm[ReducedBlock[qnchoi,U,lambdaInfos[#]["Indices"],lambdaInfos[#]["m"],lambdaInfos[#]["d"]]]&,lambdaKeys];
dWRed=Association[];
Do[dWRed[lam]=Table[SMU$CleanHerm[ReducedBlock[dWnList[[j]],U,lambdaInfos[lam]["Indices"],lambdaInfos[lam]["m"],lambdaInfos[lam]["d"]]],{j,t}];,{lam,lambdaKeys}];
mappedSAssoc=Association[];
Do[Module[{rawMat,hermMat},rawMat=Switch[strategyType,"Para"|"ICO",Module[{sumMat=ConstantArray[0,{lambdaInfos[lam]["m"],lambdaInfos[lam]["m"]}],relKeys},relKeys=Select[Keys[QCrossBlock],#[[2]]===lam&];
Do[sumMat+=QCrossBlock[key]*sVars[key[[1]]][[key[[3]],key[[4]]]];,{key,relKeys}];
sumMat],"FO",mPj[QJ[qn],allsys,dDim][sVars[lam]],"Sup",sVars[lam],"QCQC",sVars[{qn,lam}]];
hermMat=ConstantArray[0,Dimensions[rawMat]];
Do[Module[{coeff=Coefficient[rawMat,v]},If[Total[Abs[Flatten[coeff]]]>0,coeff=Chop[(coeff+ConjugateTranspose[coeff])/2,10^-8];
hermMat+=v*coeff;]],{v,flatSVars}];
mappedSAssoc[lam]=hermMat;],{lam,lambdaKeys}];
getSlam[lam_,muLocal_]:=If[MatchQ[strategyType,"Para"|"ICO"|"FO"],mappedSAssoc[lam]+muLocal*IdentityMatrix[lambdaInfos[lam]["m"]],mappedSAssoc[lam]];
globalExtraCons={};globalExtraVars={};
If[strategyType==="Sup",Module[{supRes=SMU$BuildSupConstraint[lambdaInfos,U,initData["lenS"],dDim,qn,allsys,sVars,False]},globalExtraCons=Flatten[{supRes["Constraint"]}];
globalExtraVars=supRes["newVars"];]];
If[strategyType==="QCQC",globalExtraCons=SMU$BuildQCQCConstraints[qn,dDim,schurData["SchurByLevel"],sVars,False];];
(*\:5b89\:5168\:63d0\:53d6\:7edd\:5bf9\:503c\:6700\:5927\:7684\:8f85\:52a9\:51fd\:6570*)getSafeMax[varList_,rules_]:=If[Length[varList]==0,0.0,N[Max[Abs[Flatten[varList]/. rules]]]];
(* ====================Step A (VB \:4fa7)====================*)StepA[VAList_,currentEps_,currentEta_,rID_]:=Module[{pAlpha,gAlpha,cAlpha,consAP,consNorm,consPos,allCons,obj,rawRes,extracted,newV,oVal,M=Length[VAList],muVarLocal,omegaVarLocal,hPlusData,hPlus,hMinusData,hMinus,ZVarsAssoc,ZvarsFlat,extraCons,varsAP,optRules,healthData},muVarLocal=Symbol["mu"<>rID];omegaVarLocal=Symbol["omega"<>rID];
hPlusData=SMU$AP$MakeRealSym["hP"<>rID,t];hPlus=hPlusData["M"];
hMinusData=SMU$AP$MakeRealSym["hM"<>rID,t];hMinus=hMinusData["M"];
ZVarsAssoc=Association[];ZvarsFlat={};
Do[Do[Module[{hData=SMU$AP$MakeHermVar["Z"<>ToString[kk]<>"to"<>ToString[l]<>"L"<>SMU$Sanitize[lam]<>rID,lambdaInfos[lam]["m"]]},ZVarsAssoc[{kk,l,lam}]=hData["M"];ZvarsFlat=Join[ZvarsFlat,hData["Vars"]];],{lam,lambdaKeys}],{kk,0,t-1},{l,kk+1,t}];
extraCons=(globalExtraCons/. sa_SparseArray:>Normal[sa])/. muVar->muVarLocal;
varsAP=Flatten[Join[hPlusData["Vars"],hMinusData["Vars"],ZvarsFlat,flatSVars,globalExtraVars,{muVarLocal,omegaVarLocal}]];
pAlpha=Table[Re[VAList[[k,1,1]]],{k,M}];
gAlpha=Table[Re[Tr[Gmat . VAList[[k]]]],{k,M}];
cAlpha=Table[Re[VAList[[k,1,i+1]]],{k,M},{i,t}];
consAP=Flatten@Table[Module[{mat=ConstantArray[0,{lambdaInfos[lam]["m"],lambdaInfos[lam]["m"]}]},mat+=gAlpha[[k]]*WRed[lam];mat+=pAlpha[[k]]*getSlam[lam,muVarLocal];
Do[mat+=(hPlus[[i,j]]-hMinus[[i,j]])*cAlpha[[k,i]]*dWRed[lam][[j]];,{i,t},{j,t}];
Do[mat+=ZVarsAssoc[{kk,l,lam}]*(2*Im[VAList[[k,kk+1,l+1]]]);,{kk,0,t-1},{l,kk+1,t}];
VectorGreaterEqual[{mat,0},{"SemidefiniteCone",lambdaInfos[lam]["m"]}]],{k,M},{lam,lambdaKeys}];
consNorm={currentEta+omegaVarLocal-Sum[hPlus[[i,j]]+hMinus[[i,j]],{i,t},{j,t}]>=0};
consPos=Join[{omegaVarLocal>=0},Thread[Flatten[hPlus]>=0],Thread[Flatten[hMinus]>=0]];
allCons=Join[consAP,extraCons,consNorm,consPos];
obj=Sum[hPlus[[i,i]]-hMinus[[i,i]],{i,t}]+muVarLocal*(If[strategyType==="QCQC",1,dOut^qn])+omegaVarLocal*currentEps;
If[isVerbose,Print[Style[StringForm["      [Theory Check A] Vars: `` | PSD Cons: `` | Extra Cons: ``",Length[varsAP],Length[consAP],Length[extraCons]],Darker[Green]]]];
rawRes=Check[SemidefiniteOptimization[obj,allCons,varsAP,{"PrimalMinimumValue","PrimalMinimizerRules","DualMaximizer"},Method->"MOSEK"],$Failed];
If[!ListQ[rawRes]||Length[rawRes]!=3,Return[{$Failed,VAList,1.0,<||>}]];
(*\:63d0\:53d6\:6240\:6709\:53d8\:91cf\:7fa4\:7684\:6781\:503c*)optRules=rawRes[[2]];
oVal=omegaVarLocal/. optRules;
healthData=<|"mu"->getSafeMax[{muVarLocal},optRules],"omg"->getSafeMax[{omegaVarLocal},optRules],"h"->Max[getSafeMax[Flatten[hPlus],optRules],getSafeMax[Flatten[hMinus],optRules]],"Z"->getSafeMax[ZvarsFlat,optRules],"S"->getSafeMax[flatSVars,optRules],"Ext"->getSafeMax[globalExtraVars,optRules]|>;
extracted=SMU$ExtractDualsV3[rawRes[[3]],allCons][[1;;M*Length[lambdaKeys]]];
newV=SMU$AP$UpdateVerticesB[Partition[extracted,Length[lambdaKeys]],M,lambdaKeys,lambdaInfos];
{-rawRes[[1]],newV,oVal,healthData}];
(* ====================Step B (VA \:4fa7)====================*)StepB[VBList_,currentEps_,currentEta_,rID_]:=Module[{consAP,consNetwork,consNorm,consPos,allCons,obj,rawRes,extracted,newV,oVal,M=Length[VBList],muVarLocal,omegaVarLocal,hPlusData,hPlus,hMinusData,hMinus,ZVarsAssoc,ZvarsFlat,extraCons,varsAP,optRules,healthData},muVarLocal=Symbol["mu"<>rID];omegaVarLocal=Symbol["omega"<>rID];
hPlusData=SMU$AP$MakeRealSym["hP"<>rID,t];hPlus=hPlusData["M"];
hMinusData=SMU$AP$MakeRealSym["hM"<>rID,t];hMinus=hMinusData["M"];
ZVarsAssoc=Association[];ZvarsFlat={};
Do[Do[Module[{hData=SMU$AP$MakeHermVar["Z"<>ToString[kk]<>"to"<>ToString[l]<>"L"<>SMU$Sanitize[lam]<>rID,lambdaInfos[lam]["m"]]},ZVarsAssoc[{kk,l,lam}]=hData["M"];ZvarsFlat=Join[ZvarsFlat,hData["Vars"]];],{lam,lambdaKeys}],{kk,0,t-1},{l,kk+1,t}];
extraCons=(globalExtraCons/. sa_SparseArray:>Normal[sa])/. muVar->muVarLocal;
varsAP=Flatten[Join[hPlusData["Vars"],hMinusData["Vars"],ZvarsFlat,flatSVars,globalExtraVars,{muVarLocal,omegaVarLocal}]];
consAP=Flatten@Table[Module[{mat=ConstantArray[0,{dR,dR}],trW,trS,trdW,trZ},Do[trW=Chop[Re[Tr[WRed[lam] . VBList[[k]][lam]]],10^-8];mat+=trW*Gmat;
trS=Chop[ComplexExpand[Re[Tr[getSlam[lam,muVarLocal] . VBList[[k]][lam]]]],10^-8];mat[[1,1]]+=trS;
Do[trdW=Chop[Re[Tr[dWRed[lam][[j]] . VBList[[k]][lam]]],10^-8];
mat[[1,i+1]]+=0.5*(hPlus[[i,j]]-hMinus[[i,j]])*trdW;mat[[i+1,1]]+=0.5*(hPlus[[i,j]]-hMinus[[i,j]])*trdW;,{i,t},{j,t}];
Do[trZ=Chop[ComplexExpand[Re[Tr[ZVarsAssoc[{kk,l,lam}] . VBList[[k]][lam]]]],10^-8];
mat[[kk+1,l+1]]+=-I*trZ;mat[[l+1,kk+1]]+=I*trZ;,{kk,0,t-1},{l,kk+1,t}];,{lam,lambdaKeys}];
VectorGreaterEqual[{mat,0},{"SemidefiniteCone",dR}]],{k,M}];
consNetwork=Flatten@Table[VectorGreaterEqual[{getSlam[lam,muVarLocal],0},{"SemidefiniteCone",lambdaInfos[lam]["m"]}],{lam,lambdaKeys}];
consNorm={currentEta+omegaVarLocal-Sum[hPlus[[i,j]]+hMinus[[i,j]],{i,t},{j,t}]>=0};
consPos=Join[{omegaVarLocal>=0},Thread[Flatten[hPlus]>=0],Thread[Flatten[hMinus]>=0]];
allCons=Join[consAP,If[TrueQ[$SMUAPNetworkConstraint===False],{},consNetwork],extraCons,consNorm,consPos];
obj=Sum[hPlus[[i,i]]-hMinus[[i,i]],{i,t}]+muVarLocal*(If[strategyType==="QCQC",1,dOut^qn])+omegaVarLocal*currentEps;
If[isVerbose,Print[Style[StringForm["      [Theory Check B] Vars: `` | AP Cons: ``(``x``) | Network Cons: `` | Extra: ``",Length[varsAP],Length[consAP],dR,dR,Length[consNetwork],Length[extraCons]],Cyan]]];
rawRes=Check[SemidefiniteOptimization[obj,allCons,varsAP,{"PrimalMinimumValue","PrimalMinimizerRules","DualMaximizer"},Method->"MOSEK"],$Failed];
If[!ListQ[rawRes]||Length[rawRes]!=3,Return[{$Failed,VBList,1.0,<||>}]];
(*\:63d0\:53d6\:6240\:6709\:53d8\:91cf\:7fa4\:7684\:6781\:503c*)optRules=rawRes[[2]];
oVal=omegaVarLocal/. optRules;
healthData=<|"mu"->getSafeMax[{muVarLocal},optRules],"omg"->getSafeMax[{omegaVarLocal},optRules],"h"->Max[getSafeMax[Flatten[hPlus],optRules],getSafeMax[Flatten[hMinus],optRules]],"Z"->getSafeMax[ZvarsFlat,optRules],"S"->getSafeMax[flatSVars,optRules],"Ext"->getSafeMax[globalExtraVars,optRules]|>;
extracted=SMU$ExtractDualsV3[rawRes[[3]],allCons][[1;;M]];
newV=SMU$AP$UpdateVerticesA[extracted,dR,M];
{-rawRes[[1]],newV,oVal,healthData}];
(* ====================\:4e3b\:8fed\:4ee3\:6d41\:7a0b====================*)Print[Style[StringForm["\n[Dual AP ``] Starting Stabilized Relaxed Dual See-Saw...",strategyType],Bold,Purple]];
allBounds=Table[VA=Table[SMU$AP$RandomPureState[dR],{nPoly}];
valOld=10^10;lastValidObj=$Failed;converged=False;
epsMax=1.0;eta=10000.0;
Print[Style["\n--- Run #"<>ToString[r]<>" ---",Bold,Blue]];
Do[If[NumericQ[timeLimAP]&&SessionTime[]-startTimeAP>Max[1.0,timeLimAP-2.0],Print[Style[StringForm["      [INFO] \:8f6f\:8d85\:65f6\:7194\:65ad\:89e6\:53d1 (\:5df2\:8017\:65f6 ``s)\:ff01\:4fdd\:7559\:5f53\:524d\:6700\:4f73\:6210\:679c\:5e76\:63d0\:524d\:9000\:51fa\:3002",NumberForm[SessionTime[]-startTimeAP,{5,2}]],Bold,Darker[Orange]]];
If[globalBestObj<10^9,Return[<|"Bound"->globalBestObj|>],Return[$Failed]]];
runID="R"<>ToString[r]<>"S"<>ToString[step];
resA=StepA[VA,epsMax,eta,runID<>"A"];
If[resA[[1]]===$Failed,Break[]];
{lastValidObj,VB,omegaVal,hd}=resA;
globalBestObj=Min[globalBestObj,lastValidObj];
If[isVerbose,Print[Style[StringForm["Iter `1`A: Upper Bound = `2` (epsM=`3`, \[Omega]=`4`, Slack: `5`)",step,NumberForm[lastValidObj,{8,6}],NumberForm[epsMax,{5,4}],NumberForm[omegaVal,4],NumberForm[(omegaVal*epsMax)/lastValidObj,4]],Black]];
Print[Style[StringForm["        \[RightArrow] [Health A] \[Mu]:`` | h:`` | Z:`` | S:`` | Ext:`` ``",ScientificForm[hd["mu"],3],ScientificForm[hd["h"],3],ScientificForm[hd["Z"],3],ScientificForm[hd["S"],3],ScientificForm[hd["Ext"],3],If[AllTrue[Values[hd],#<10^5&],Style["[OK]",Darker[Green]],Style["[WARN > 10^5]",Red]]],GrayLevel[0.4]]];];
If[epsMax<10^-5&&Abs[valOld-lastValidObj]<tol,converged=True;Break[]];
resB=StepB[VB,epsMax,eta,runID<>"B"];
If[resB[[1]]===$Failed,Break[]];
{lastValidObj,VA,omegaVal,hd}=resB;
globalBestObj=Min[globalBestObj,lastValidObj];
If[isVerbose,Print[Style[StringForm["Iter `1`B: Converging To = `2` (epsM=`3`, \[Omega]=`4`, Slack: `5`)",step,NumberForm[lastValidObj,{8,6}],NumberForm[epsMax,{5,4}],NumberForm[omegaVal,4],NumberForm[(omegaVal*epsMax)/lastValidObj,4]],Black]];
Print[Style[StringForm["        \[RightArrow] [Health B] \[Mu]:`` | h:`` | Z:`` | S:`` | Ext:`` ``",ScientificForm[hd["mu"],3],ScientificForm[hd["h"],3],ScientificForm[hd["Z"],3],ScientificForm[hd["S"],3],ScientificForm[hd["Ext"],3],If[AllTrue[Values[hd],#<10^5&],Style["[OK]",Darker[Green]],Style["[WARN > 10^5]",Red]]],GrayLevel[0.4]]];];
If[epsMax<10^-5&&Abs[valOld-lastValidObj]<tol,converged=True;Break[]];
valOld=lastValidObj;epsMax=Max[epsMax*0.2,10^-7];eta=Min[eta * 1.2, 1.0*^6];,{step,1,nIter}];
lastValidObj,{r,1,nRestarts}];
If[globalBestObj<10^9,Print[Style[StringForm["\n>>> Final Best TCRB (Dual AP ``): ``",strategyType,NumberForm[globalBestObj,{10,8}]],Bold,Darker[Red]]];
<|"Bound"->globalBestObj|>,$Failed]];


(* ::Input:: *)
(*(* ==========================================================*)(*\:7edf\:4e00\:4f18\:5316\:6846\:67b6\:4e0e AP (\:81ea\:9002\:5e94\:591a\:9762\:4f53) \:7b97\:6cd5\:5168\:9762\:57fa\:51c6\:6d4b\:8bd5*)(* ==========================================================*)Print["[1/3] \:6b63\:5728\:521d\:59cb\:5316\:76ee\:6807\:91cf\:5b50\:4fe1\:9053..."];*)
(*{W1a,dW1a}=kraustToWdW2[Module[{K0,K1,K2,K3},K0=Cos[Pi/4] {{1,0},{0,Sqrt[1-gg]}} . MatrixExp[-I \[Omega] PauliMatrix[3]/2];*)
(*K1=Cos[Pi/4] {{0,Sqrt[gg]},{0,0}} . MatrixExp[-I \[Omega] PauliMatrix[3]/2];*)
(*K2=Sin[Pi/4] {{Sqrt[1-gg],0},{0,1}} . MatrixExp[-I \[Omega] PauliMatrix[3]/2];*)
(*K3=Sin[Pi/4] {{0,0},{Sqrt[gg],0}} . MatrixExp[-I \[Omega] PauliMatrix[3]/2];*)
(*{K0,K1,K2,K3}],{\[Omega],0.5},{gg,0.314}];*)
(**)
(*G0=IdentityMatrix[2];*)
(*qn=1; (*\:6d4b\:8bd5\:63a2\:9488\:6570\:91cf*)*)
(**)
(*strategies={"Para","FO","ICO","Sup","QCQC"};*)
(*(*strategies={"QCQC"};*)*)
(**)
(*Print["[2/3] \:6b63\:5728\:8fdb\:884c\:57fa\:51c6\:6bd4\:5bf9\:6d4b\:8bd5 (N = ",qn,") ..."];*)
(*resultsMatrix=Table[Print[Style["\n===========================================",Bold]];*)
(*Print[Style["\:5f53\:524d\:6b63\:5728\:8bc4\:4f30\:7b56\:7565: "<>stra,Bold,Magenta]];*)
(*Print[Style["===========================================\n",Bold]];*)
(*(*1. \:8fd0\:884c\:4f20\:7edf NH \:677e\:5f1b\:754c*)Print[Style["-> [\:9636\:6bb5 1] \:8ba1\:7b97 NH \:5feb\:901f\:534a\:6b63\:5b9a\:677e\:5f1b\:754c...",Blue]];*)
(*nhRes=SymmetricMetrologyUnifiedModule[W1a,dW1a,qn,G0,stra,"NH","Verbose"->False];*)
(*If[nhRes===$Failed,nhRes="Failed"];*)
(*Print["NH Bound = ",nhRes];*)
(*(*2. \:8fd0\:884c\:4e25\:683c\:81ea\:9002\:5e94\:591a\:9762\:4f53 TCRB \:903c\:8fd1*)Print[Style["\n-> [\:9636\:6bb5 2] \:542f\:52a8\:81ea\:9002\:5e94\:591a\:9762\:4f53 (AP) TCRB \:6846\:67b6...",Blue]];*)
(*apResData=SMU$DualAP$UnifiedMain[W1a,dW1a,G0,qn,stra,20,4,4,10.^-5,"Verbose"->True];*)
(*apRes=If[apResData===$Failed,"Failed",apResData["Bound"]];*)
(*{nhRes,apRes},{stra,strategies}];*)
(**)
(*(*[3/3] \:683c\:5f0f\:5316\:5e76\:8f93\:51fa\:5bf9\:6bd4\:7ed3\:679c\:8868\:683c*)*)
(*Print["\n[3/3] ======== \:7ec8\:6781\:57fa\:51c6\:6bd4\:8f83\:7ed3\:679c (NH \:677e\:5f1b vs AP \:4e25\:683c) ========"];*)
(**)
(*gridData=MapThread[Prepend[#1,#2]&,{resultsMatrix,strategies}];*)
(*header={"Strategy","NH Bound (Fast Relaxation)","AP-TCRB (Strict Lower Bound)"};*)
(*gridData=Prepend[gridData,header];*)
(**)
(*Grid[gridData,Frame->All,Background->{None,{LightGray,None}},Alignment->Center,ItemSize->{16,2}]*)


(* ::Input:: *)
(*NotebookSave[]*)
