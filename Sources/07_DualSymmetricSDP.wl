(* ::Package:: *)

(* ::Title:: *)
(*Dual SDP with Schur-Weyl Reduction*)


(* :Title:        Dual SDP with Schur-Weyl Reduction                                                       *)
(* :Context:      multiparameterMetrology`                                       *)
(* :File:         07_DualSymmetricSDP.wl                                                     *)

(* =========================================================================== *)
(*  Dual SDP with Schur-Weyl Reduction
  The flagship symmetry-reduced dual SDP solver.
  
    Public function:
      `SymmetricMetrologyUnifiedModule[W, dW, qn, G0, strategy, bound]`
  
    Strategies: "Para", "FO", "ICO", "Sup", "QCQC".
    Bounds:    "SLD", "NH", "Holevo", "DPS1", "PPT", "DPS2".
  
    Internal helpers (`SMU$...`) build the per-irrep LMI blocks, the
    cross-irrep coupling for Para / ICO, the nested QC-QC constraints,
    the Sup full-space constraint, and the optional DPS1 / PPT / DPS2
    PPT-type relaxations.

  All function names and implementations are preserved verbatim from the
  original monolithic notebook. Only the file layout has been changed so
  that the project can be loaded as a Wolfram Language paclet / package.
*)
(* =========================================================================== *)


(* ::Section::Closed:: *)
(*Dual Problem\:ff1aSymmetricMetrologyUnifiedModule(SR-DPS)*)


(* ::Input::Initialization:: *)
(* ==========================================================*)
(*SymmetricMetrologyUnified-\:6a21\:5757\:5316\:5b8c\:6574\:7248 (\:542b DPS1/PPT/DPS2)*)
(*\:652f\:6301\:7b56\:7565\:ff1aPara,ICO,FO,Sup,QCQC*)
(*\:652f\:6301\:8fb9\:754c\:ff1aSLD,NH,Holevo,DPS1/PPT,DPS2*)
(* ==========================================================*)
(*----------------------------------------------------------*)
(*\:3010\:6a21\:5757 0\:3011\:57fa\:7840\:5de5\:5177\:51fd\:6570 (Utils)& DPS2 R\:7a7a\:95f4\:6620\:5c04*)
(*----------------------------------------------------------*)
ClearAll[SMU$Log,SMU$Sanitize,SMU$CleanHerm,SMU$NumericHerm,SMU$CheckDim,SMU$PartialTransposeR,SMU$ExtractDuals];

SMU$Log[verbose_,msg__]:=If[verbose,Print[Style[StringForm[msg],Blue,Bold]],Null];

SMU$Sanitize[lam_]:="L"<>StringJoin[ToString/@Flatten[{lam}]];

SMU$CleanHerm[mat_]:=Chop[(mat+ConjugateTranspose[mat])/2];

SMU$NumericHerm[mat_]:=(mat+ConjugateTranspose[mat])/2//N;

SMU$CheckDim[mat_,label_,expectedDim_]:=Module[{dims},dims=Dimensions[mat];
If[dims=!={expectedDim,expectedDim},Print[Style[StringForm["[Error] Dimension Mismatch at ``! Expected `` but got ``",label,{expectedDim,expectedDim},dims],Red,Bold]];
Abort[];];
mat];

SMU$PartialTransposeR[mat_,tParams_,mBlock_]:=Module[{dimBlock,result,blk},dimBlock=(tParams+1)*mBlock;
result=SparseArray[{},{dimBlock,dimBlock}];
Do[blk=mat[[(v*mBlock+1);;((v+1)*mBlock),(u*mBlock+1);;((u+1)*mBlock)]];
result[[(u*mBlock+1);;((u+1)*mBlock),(v*mBlock+1);;((v+1)*mBlock)]]=blk;,{u,0,tParams},{v,0,tParams}];
result];

SMU$ExtractDuals[dualRaw_,consList_]:=Module[{consInfos,sortedDimfos,dualMatrices={},currentOffset=0,isListReturn},consInfos=MapIndexed[Module[{mat,n,isComplex,dimExp},mat=Normal[If[Head[#]===VectorGreaterEqual,#[[1,1]],#[[1]]]];
n=Length[mat];
isComplex=!FreeQ[Normal@mat,Complex];
dimExp=If[isComplex,2*n,n];
<|"Index"->#2[[1]],"n"->n,"IsComplex"->isComplex,"DimExpanded"->dimExp|>]&,consList];
isListReturn=ListQ[dualRaw]&&Length[dualRaw]==Length[consList];
If[isListReturn,dualMatrices=Table[Module[{rawBlock=dualRaw[[i]],info=consInfos[[i]]},If[info["IsComplex"],If[Dimensions[rawBlock]=={2*info["n"],2*info["n"]},2*(rawBlock[[1;;info["n"],1;;info["n"]]]+I*rawBlock[[info["n"]+1;;2*info["n"],1;;info["n"]]]),rawBlock],rawBlock]],{i,Length[consList]}];
Return[dualMatrices]];
sortedDimfos=SortBy[consInfos,{#["DimExpanded"],#["Index"]}&];
dualMatrices=ConstantArray[Null,Length[consList]];
Do[Module[{info=item,dimExp=item["DimExpanded"],n=item["n"],rawBlock,restoredBlock},rawBlock=dualRaw[[currentOffset+1;;currentOffset+dimExp,currentOffset+1;;currentOffset+dimExp]];
restoredBlock=If[info["IsComplex"],2*(rawBlock[[1;;n,1;;n]]+I*rawBlock[[n+1;;2*n,1;;n]]),rawBlock];
dualMatrices[[info["Index"]]]=restoredBlock;
currentOffset+=dimExp;],{item,sortedDimfos}];
dualMatrices];

(*DPS2 \:7279\:6709\:6620\:5c04\:5de5\:5177*)
ClearAll[SMU$E2Matrix,SMU$M2,SMU$PartialTransposeR1];

SMU$E2Matrix[dR_]:=Module[{E2,col=1,dimSym2=dR*(dR+1)/2},E2=ConstantArray[0.,{dR^2,dimSym2}];
Do[If[i==j,E2[[(i-1)*dR+i,col]]=1.;col++,E2[[(i-1)*dR+j,col]]=1./Sqrt[2.];
E2[[(j-1)*dR+i,col]]=1./Sqrt[2.];
col++];,{i,1,dR},{j,i,dR}];
SparseArray[E2]];

SMU$M2[Q_,E2_,dR_]:=(*SMU$CleanHerm*)Identity[Transpose[E2] . (KroneckerProduct[Q,IdentityMatrix[dR]]+KroneckerProduct[IdentityMatrix[dR],Q]) . E2];

SMU$PartialTransposeR1[mat_,dR_,mBlock_]:=Module[{dimZ=dR^2*mBlock,result,blk},result=SparseArray[{},{dimZ,dimZ}];
Do[blk=mat[[(j1-1)*dR*mBlock+(i2-1)*mBlock+1;;(j1-1)*dR*mBlock+i2*mBlock,(i1-1)*dR*mBlock+(j2-1)*mBlock+1;;(i1-1)*dR*mBlock+j2*mBlock]];
result[[(i1-1)*dR*mBlock+(i2-1)*mBlock+1;;(i1-1)*dR*mBlock+i2*mBlock,(j1-1)*dR*mBlock+(j2-1)*mBlock+1;;(j1-1)*dR*mBlock+j2*mBlock]]=blk;,{i1,1,dR},{i2,1,dR},{j1,1,dR},{j2,1,dR}];
result];
(* ===== \:6838\:5fc3\:5de5\:5177\:ff1a\:5e26 dIn \:5b50\:7cfb\:7edf\:4fdd\:7559\:7684\:504f\:8ff9\:6295\:5f71 ===== *)
(* 
   ComputePTRow[basisMat, VLam, dLam, VMu, dMu, m, dIn, dOut]
   \:8ba1\:7b97\:4ece lambda \:5757\:7684\:5355\:4e2a\:57fa\:5e95\:77e9\:9635 E_{ij} \:5230 (mu \[CircleTimes] dIn) \:7a7a\:95f4\:7684\:504f\:8ff9\:6620\:5c04\:7ed3\:679c\:3002
   
   \:8f93\:5165\:ff1abasisMat = mLam x mLam \:57fa\:5e95\:77e9\:9635\:ff08\:7a00\:758f\:ff09
   \:8f93\:51fa\:ff1a(mMu*dIn) x (mMu*dIn) \:6570\:503c\:77e9\:9635
*)
Clear[ComputePTRow];
ComputePTRow[basisMat_, VLam_, dLam_, VMu_, dMu_, mLevel_, dIn_, dOut_] := Module[
  {fullMat, dims2m, traced, VmuExt, projFull, projReduced, mMu},
  
  dims2m = Flatten[ConstantArray[{dIn, dOut}, mLevel]];
  
  (* \:6269\:5c55\:5230\:5168\:7a7a\:95f4 *)
  fullMat = VLam . KroneckerProduct[IdentityMatrix[dLam], basisMat] . ConjugateTranspose[VLam];
  
  (* \:504f\:8ff9\:6389\:6700\:540e\:4e00\:4e2a dOut \:5b50\:7cfb\:7edf\:ff08\:5728 2m \:4e2a {dIn,dOut} \:5b50\:7cfb\:7edf\:4e2d\:ff0c\:504f\:8ff9\:7b2c 2m \:4e2a\:ff09 *)
  traced = mpta[fullMat, {2*mLevel}, dims2m];
  (* traced \:7ef4\:5ea6\:ff1a(dTot^(m-1) * dIn) x (dTot^(m-1) * dIn) *)
  
  (* \:82e5 m == 1\:ff1atraced \:662f dIn x dIn \:77e9\:9635\:ff0c\:8fd4\:56de\:76f4\:63a5\:7ed3\:679c *)
  If[mLevel == 1,
    Return[traced]
  ];
  
  (* m > 1\:ff1a\:6295\:5f71\:5230 (mu^(m-1) \:5757) \[CircleTimes] dIn \:5b50\:7a7a\:95f4 *)
  mMu = Dimensions[VMu][[2]] / dMu;  (* VMu \:5217\:6570 = mMu * dMu\:ff0c\:6b64\:65f6 VMu \:5fc5\:5b9a\:6709\:6548 *)
  VmuExt = KroneckerProduct[VMu, IdentityMatrix[dIn]];
  (* VmuExt \:7ef4\:5ea6\:ff1a(dTot^(m-1)*dIn) x (mMu*dMu*dIn) *)
  
  projFull = ConjugateTranspose[VmuExt] . traced . VmuExt;
  (* projFull \:7ef4\:5ea6\:ff1a(mMu*dMu*dIn) x (mMu*dMu*dIn) *)
  
  (* \:5bf9 dMu \:7ef4\:5ea6\:5757\:6c42\:5e73\:5747\:ff08\:7b49\:4ef7\:4e8e\:5bf9 S_N \:4e0d\:53ef\:7ea6\:8868\:793a\:7a7a\:95f4\:6c42\:8ff9/dim\:ff09 *)
  projReduced = Sum[
    projFull[[(k-1)*mMu*dIn + 1 ;; k*mMu*dIn, (k-1)*mMu*dIn + 1 ;; k*mMu*dIn]],
    {k, dMu}
  ] / dMu;
  
  projReduced  (* \:7ef4\:5ea6\:ff1a(mMu*dIn) x (mMu*dIn) *)
];
(*----------------------------------------------------------*)
(*\:3010\:6a21\:5757 1-4\:3011\:521d\:59cb\:5316\:3001Schur\:53d8\:6362\:3001\:622a\:9762\:6620\:5c04\:4e0e\:7b26\:53f7\:53d8\:91cf*)
(*----------------------------------------------------------*)
ClearAll[SMU$Init,SMU$Schur,SMU$BuildQCrossBlock,SMU$BuildSVars];

SMU$Init[W_,dWList_,qn_,strategyType_,boundType_,verbose_]:=Module[{tParams,dTot,dDim,lenS,allsys,qnchoi,dWnList},tParams=Length[dWList];
dTot=Length[W];
dDim=Round[Sqrt[dTot]];
lenS=dTot^qn;
SMU$Log[verbose,"[Init] N=``, Dim=``, Params=``, Strategy=``, Bound=``",qn,lenS,tParams,strategyType,boundType];
allsys=Table[{T["i",i],T["o",i]},{i,qn}]//Flatten;
SMU$Log[verbose,"[Step 1] Building N-channel Operators..."];
qnchoi=If[qn==1,W,KroneckerProduct@@ConstantArray[W,qn]];
dWnList=Table[If[qn==1,dw,Sum[KroneckerProduct@@ReplacePart[ConstantArray[W,qn],k->dw],{k,1,qn}]],{dw,dWList}];
<|"tParams"->tParams,"dTot"->dTot,"dDim"->dDim,"lenS"->lenS,"allsys"->allsys,"qnchoi"->qnchoi,"dWnList"->dWnList|>];

SMUOpt$LegacySchur[qn_,dTot_,strategyType_,wp_,verbose_]:=Module[{U,labels,lambdaInfos,SchurByLevel},If[strategyType==="FO",SMU$Log[verbose,"[Step 2] Bypassing Schur Transform for FO (breaks symmetry)..."];
U=SparseArray@IdentityMatrix[dTot^qn];
lambdaInfos=<|"Full"-><|"d"->1,"m"->dTot^qn,"Indices"->Range[dTot^qn]|>|>;
Return[<|"U"->U,"lambdaInfos"->lambdaInfos,"SchurByLevel"->Missing[]|>];];
SMU$Log[verbose,"[Step 2] Schur Transform (WP: ``)...",wp];
If[strategyType==="QCQC",SchurByLevel=Association[];
Do[Module[{Um,labelsm},{Um,labelsm}=SchurTransform[m,dTot,WorkingPrecision->wp];
SchurByLevel[m]=<|"U"->Um,"infos"->AnalyzeLambdaStructure[labelsm]|>;],{m,1,qn}];
U=SchurByLevel[qn]["U"];
lambdaInfos=SchurByLevel[qn]["infos"];
<|"U"->U,"lambdaInfos"->lambdaInfos,"SchurByLevel"->SchurByLevel|>,{U,labels}=SchurTransform[qn,dTot,WorkingPrecision->wp];
lambdaInfos=AnalyzeLambdaStructure[labels];
<|"U"->U,"lambdaInfos"->lambdaInfos,"SchurByLevel"->Missing[]|>]];

SMUOpt$LegacyQCross[strategyType_,qn_,dDim_,allsys_,U_,lambdaInfos_,verbose_]:=Module[{Qj,channelOp,lambdaKeys,tasks,mappedResults,QCrossBlock},If[!MatchQ[strategyType,"Para"|"ICO"],Return[Missing[]]];
SMU$Log[verbose,"[Step 3 & 4] Preparing Projectors & Probing Cross-blocks..."];
Qj=Switch[strategyType,"Para",paraQJ[qn],"ICO",icQ[qn]//ArrayExpand];
channelOp=mPj[Qj,allsys,dDim];
lambdaKeys=Keys[lambdaInfos];
tasks=Flatten[Table[{sourceLam,row,col},{sourceLam,lambdaKeys},{row,1,lambdaInfos[sourceLam]["m"]},{col,row,lambdaInfos[sourceLam]["m"]}],2];
mappedResults=ParallelTable[Module[{sL,rr,cc,basisSmall,basisFull,mappedFull,reducedCoeff,VLocal},{sL,rr,cc}=task;
basisSmall=SparseArray[{rr,cc}->1,{lambdaInfos[sL]["m"],lambdaInfos[sL]["m"]}];
VLocal=U[[All,lambdaInfos[sL]["Indices"]]];
basisFull=VLocal . SparseArray[KroneckerProduct[IdentityMatrix[lambdaInfos[sL]["d"]],basisSmall]] . ConjugateTranspose[VLocal];
mappedFull=channelOp[basisFull];
Table[reducedCoeff=ReducedBlock[mappedFull,U,lambdaInfos[targetLam]["Indices"],lambdaInfos[targetLam]["m"],lambdaInfos[targetLam]["d"]];
If[Norm[Chop[reducedCoeff],"Frobenius"]>10^-9,If[rr==cc,{sL,targetLam,rr,cc}->reducedCoeff,{{sL,targetLam,rr,cc}->reducedCoeff,{sL,targetLam,cc,rr}->ConjugateTranspose[reducedCoeff]}],Nothing],{targetLam,lambdaKeys}]],{task,tasks}];
QCrossBlock=Association[Flatten[mappedResults]];
QCrossBlock];

(*SMU$BuildSVars[strategyType_,qn_,lambdaInfos_,SchurByLevel_]:=Module[{sVars=Association[],newVars={}},If[strategyType==="QCQC",Do[Module[{infosM=SchurByLevel[m]["infos"],lambdasM=Keys[SchurByLevel[m]["infos"]]},Do[sVars[{m,lam}]=symmat[Symbol["sL"<>ToString[m]<>SMU$Sanitize[lam]],infosM[lam]["m"]];
AppendTo[newVars,Variables[sVars[{m,lam}]]];,{lam,lambdasM}]],{m,1,qn}];,Do[sVars[lam]=symmat[Symbol["s"<>SMU$Sanitize[lam]],lambdaInfos[lam]["m"]];
AppendTo[newVars,Variables[sVars[lam]]];,{lam,Keys[lambdaInfos]}]];
<|"sVars"->sVars,"newVars"->newVars|>];*)
SMU$BuildSVars[strategyType_, qn_, lambdaInfos_, SchurByLevel_] := Module[{sVars = Association[], newVars = {}},
    If[strategyType === "QCQC",
        Do[
            Module[{infosM = SchurByLevel[m]["infos"], lambdasM = Keys[SchurByLevel[m]["infos"]]},
                Do[
                    sVars[{m, lam}] = symmat[Symbol["sL" <> ToString[m] <> SMU$Sanitize[lam]], infosM[lam]["m"]];
                    AppendTo[newVars, Variables[sVars[{m, lam}]]];
                , {lam, lambdasM}]
            ]
        , {m, 1, qn}];
    ,
        Do[
            sVars[lam] = symmat[Symbol["s" <> SMU$Sanitize[lam]], lambdaInfos[lam]["m"]];
            
            (* \:6838\:5fc3\:4fee\:590d\:ff1a\:53ea\:6709\:5728\:975e ICO \:548c Para \:7b56\:7565\:4e0b\:ff0c\:624d\:628a symmat \:751f\:6210\:7684\:53d8\:91cf\:6536\:96c6\:5230\:5168\:5c40 vars \:4e2d *)
            (* \:56e0\:4e3a ICO/Para \:4f1a\:5728 SMU$BuildLambdaConstraint \:4e2d\:91cd\:65b0\:6784\:5efa\:5e76\:6536\:96c6\:4e13\:95e8\:7684 string \:53d8\:91cf *)
            If[!MatchQ[strategyType, "Para" | "ICO"],
                AppendTo[newVars, Variables[sVars[lam]]];
            ];
            
        , {lam, Keys[lambdaInfos]}]
    ];
    <|"sVars" -> sVars, "newVars" -> newVars|>
];

(*----------------------------------------------------------*)
(*\:3010\:6a21\:5757 5\:3011\:5404\:4e2a Lambda \:5757\:7684 SDP \:7ea6\:675f\:6784\:9020 (\:533a\:5206\:57fa\:7840\:4e0eDPS2)*)
(*----------------------------------------------------------*)
ClearAll[SMU$BuildLambdaConstraint,SMU$BuildLambdaConstraintDPS2];

SMU$BuildLambdaConstraint[targetLam_,lambdaInfos_,U_,qnchoi_,dWnList_,G0_,tParams_,qn_,strategyType_,boundType_,sVars_,QCrossBlock_]:=Module[{info,mBlock,indices,dimBlock,WRed,dWRed,matConst,matMu,termH,termZ,termS,termNu,totalExpr,newVars,couplingMat,key,sLam,tgt,rIdx,cIdx,realVarName,imagVarName,dDim,allsys},info=lambdaInfos[targetLam];mBlock=info["m"];indices=info["Indices"];dimBlock=(tParams+1)*mBlock;
WRed=SMU$CleanHerm[ReducedBlock[qnchoi,U,indices,mBlock,info["d"]]];
dWRed=Table[SMU$CleanHerm[ReducedBlock[dwItem,U,indices,mBlock,info["d"]]],{dwItem,dWnList}];
matConst=SparseArray[{},{dimBlock,dimBlock}];
Do[If[G0[[kIdx,lIdx]]!=0,matConst[[(kIdx*mBlock+1);;((kIdx+1)*mBlock),(lIdx*mBlock+1);;((lIdx+1)*mBlock)]]=G0[[kIdx,lIdx]]*WRed;],{kIdx,1,tParams},{lIdx,1,tParams}];
matConst=SMU$CleanHerm[matConst];
matMu=SparseArray[{},{dimBlock,dimBlock}];
matMu[[1;;mBlock,1;;mBlock]]=IdentityMatrix[mBlock];

termH=Flatten[Table[Module[{mat=SparseArray[{},{dimBlock,dimBlock}]},If[uIdx==vIdx,mat[[1;;mBlock,(uIdx*mBlock+1);;((uIdx+1)*mBlock)]]=dWRed[[uIdx]];,mat[[1;;mBlock,(uIdx*mBlock+1);;((uIdx+1)*mBlock)]]=0.5*dWRed[[vIdx]];
mat[[1;;mBlock,(vIdx*mBlock+1);;((vIdx+1)*mBlock)]]=0.5*dWRed[[uIdx]];];
{hSym[uIdx,vIdx,"r"],SMU$CleanHerm[mat]}],{uIdx,1,tParams},{vIdx,uIdx,tParams}],1];
termZ=If[boundType=="NH",Catenate[Flatten[Table[Module[{matRe,matIm,res={},baseRe,baseIm},baseRe=SparseArray[{{aIdx,bIdx}->1.,{bIdx,aIdx}->1.},{mBlock,mBlock}];
If[aIdx==bIdx,baseRe=SparseArray[{{aIdx,aIdx}->1.},{mBlock,mBlock}]];
matRe=SparseArray[{},{dimBlock,dimBlock}];
matRe[[(jIdx*mBlock+1);;((jIdx+1)*mBlock),(kIdx*mBlock+1);;((kIdx+1)*mBlock)]]=I*baseRe;
AppendTo[res,{Symbol["zRe"<>SMU$Sanitize[targetLam]<>"j"<>ToString[jIdx]<>"k"<>ToString[kIdx]<>"r"<>ToString[aIdx]<>"c"<>ToString[bIdx]],SMU$CleanHerm[matRe]}];
If[aIdx<bIdx,baseIm=SparseArray[{{aIdx,bIdx}->1.,{bIdx,aIdx}->-1.},{mBlock,mBlock}];
matIm=SparseArray[{},{dimBlock,dimBlock}];
matIm[[(jIdx*mBlock+1);;((jIdx+1)*mBlock),(kIdx*mBlock+1);;((kIdx+1)*mBlock)]]=baseIm;
AppendTo[res,{Symbol["zIm"<>SMU$Sanitize[targetLam]<>"j"<>ToString[jIdx]<>"k"<>ToString[kIdx]<>"i"<>ToString[aIdx]<>"c"<>ToString[bIdx]],SMU$CleanHerm[matIm]}];];
res],{jIdx,0,tParams-1},{kIdx,jIdx+1,tParams},{aIdx,1,mBlock},{bIdx,aIdx,mBlock}],3]],Catenate[Flatten[Table[Module[{matRe,matIm,res={},baseRe,baseIm,jIdx=0},baseRe=SparseArray[{{aIdx,bIdx}->1.,{bIdx,aIdx}->1.},{mBlock,mBlock}];
If[aIdx==bIdx,baseRe=SparseArray[{{aIdx,aIdx}->1.},{mBlock,mBlock}]];
matRe=SparseArray[{},{dimBlock,dimBlock}];
matRe[[(jIdx*mBlock+1);;((jIdx+1)*mBlock),(kIdx*mBlock+1);;((kIdx+1)*mBlock)]]=I*baseRe;
AppendTo[res,{Symbol["zRe"<>SMU$Sanitize[targetLam]<>"j"<>ToString[jIdx]<>"k"<>ToString[kIdx]<>"r"<>ToString[aIdx]<>"c"<>ToString[bIdx]],SMU$CleanHerm[matRe]}];
If[aIdx<bIdx,baseIm=SparseArray[{{aIdx,bIdx}->1.,{bIdx,aIdx}->-1.},{mBlock,mBlock}];
matIm=SparseArray[{},{dimBlock,dimBlock}];
matIm[[(jIdx*mBlock+1);;((jIdx+1)*mBlock),(kIdx*mBlock+1);;((kIdx+1)*mBlock)]]=baseIm;
AppendTo[res,{Symbol["zIm"<>SMU$Sanitize[targetLam]<>"j"<>ToString[jIdx]<>"k"<>ToString[kIdx]<>"i"<>ToString[aIdx]<>"c"<>ToString[bIdx]],SMU$CleanHerm[matIm]}];];
res],{kIdx,1,tParams},{aIdx,1,mBlock},{bIdx,aIdx,mBlock}],2]]];

termNu=If[boundType=="Holevo",Flatten[Table[Module[{mat=SparseArray[{},{dimBlock,dimBlock}]},mat[[(jIdx*mBlock+1);;((jIdx+1)*mBlock),(kIdx*mBlock+1);;((kIdx+1)*mBlock)]]=I*WRed;
mat[[(kIdx*mBlock+1);;((kIdx+1)*mBlock),(jIdx*mBlock+1);;((jIdx+1)*mBlock)]]=-I*WRed;
 {Symbol["nuJ"<>ToString[jIdx]<>"K"<>ToString[kIdx]],SMU$CleanHerm[mat]}],{jIdx,1,tParams-1},{kIdx,jIdx+1,tParams}],1],{}];

If[MatchQ[strategyType,"Sup"|"QCQC"],
termS=SparseArray[{},{dimBlock,dimBlock}];
termS[[1;;mBlock,1;;mBlock]]=If[strategyType==="QCQC",sVars[{qn,targetLam}],sVars[targetLam]];
totalExpr=matConst+termS;,If[strategyType==="FO",dDim=Round[Sqrt[Round[Length[qnchoi]^(1/qn)]]];
allsys=Table[{T["i",i],T["o",i]},{i,qn}]//Flatten;
termS=SparseArray[{},{dimBlock,dimBlock}];
termS[[1;;mBlock,1;;mBlock]]=mPj[QJ[qn],allsys,dDim][sVars[targetLam]];
totalExpr=matConst+matMu*muVar+termS;termS={};,termS=Module[{relKeys,contribs=<||>},relKeys=Select[Keys[QCrossBlock],#[[2]]===targetLam&];
Do[{sLam,tgt,rIdx,cIdx}=key;couplingMat=QCrossBlock[key];
realVarName=Symbol["s"<>SMU$Sanitize[sLam]<>"r"<>ToString[Min[rIdx,cIdx]]<>"c"<>ToString[Max[rIdx,cIdx]]];
If[!KeyExistsQ[contribs,realVarName],contribs[realVarName]=ConstantArray[0.,{mBlock,mBlock}]];
contribs[realVarName]+=couplingMat;
If[rIdx!=cIdx,imagVarName=Symbol["s"<>SMU$Sanitize[sLam]<>"i"<>ToString[Min[rIdx,cIdx]]<>"c"<>ToString[Max[rIdx,cIdx]]];
If[!KeyExistsQ[contribs,imagVarName],contribs[imagVarName]=ConstantArray[0.,{mBlock,mBlock}]];
contribs[imagVarName]+=If[rIdx<cIdx,-I,I]*couplingMat;];,{key,relKeys}];
KeyValueMap[Function[{var,blk},mat=SparseArray[{},{dimBlock,dimBlock}];mat[[1;;mBlock,1;;mBlock]]=blk;{var,(*SMU$CleanHerm*)SMU$CleanHerm[mat]}],contribs]];
totalExpr=matConst+matMu*muVar;];];
If[Length[termH]>0,totalExpr+=termH[[All,1]] . termH[[All,2]]];
If[Length[termZ]>0,totalExpr+=termZ[[All,1]] . termZ[[All,2]]];
If[MatchQ[strategyType,"Para"|"ICO"]&&Length[termS]>0,totalExpr+=termS[[All,1]] . termS[[All,2]]];
If[Length[termNu]>0,totalExpr+=termNu[[All,1]] . termNu[[All,2]]];
newVars={muVar,If[Length[termH]>0,termH[[All,1]],{}],If[Length[termZ]>0,termZ[[All,1]],{}],If[MatchQ[strategyType,"Para"|"ICO"]&&Length[termS]>0,termS[[All,1]],{}],If[Length[termNu]>0,termNu[[All,1]],{}]};
<|"Constraint"->VectorGreaterEqual[{SparseArray@totalExpr,0},{"SemidefiniteCone",dimBlock}],"newVars"->newVars|>];

SMU$BuildLambdaConstraintDPS2[targetLam_,lambdaInfos_,U_,qnchoi_,dWnList_,G0_,tParams_,qn_,strategyType_,boundType_,sVars_,QCrossBlock_]:=
Module[{info,mBlock,indices,dR,dimSym2,dimLMI,E2,WRed,dWRed,termG,termHList,termYList,termSList,totalExpr,newVars,Q0,M2Q0,SHPExpr,
contribs=Association[],relKeys,realVarName,imagVarName,couplingMat,allsys},info=lambdaInfos[targetLam];mBlock=info["m"];indices=info["Indices"];
dR=tParams+1;dimSym2=dR*(dR+1)/2;dimLMI=dimSym2*mBlock;E2=SMU$E2Matrix[dR];
WRed=(*SMU$CleanHerm*)Identity[ReducedBlock[qnchoi,U,indices,mBlock,info["d"]]];
dWRed=Table[(*SMU$CleanHerm*)Identity[ReducedBlock[dwItem,U,indices,mBlock,info["d"]]],{dwItem,dWnList}];
Module[{Gmat=SparseArray[{},{dR,dR}]},Do[Gmat[[i+1,j+1]]=G0[[i,j]],{i,1,tParams},{j,1,tParams}];
termG=(*SMU$CleanHerm*)Identity[KroneckerProduct[SMU$M2[Gmat,E2,dR],WRed]];];
termHList={};
Do[Module[{mat,QmatU,QmatV,Qmat},If[uIdx==vIdx,Qmat=SparseArray[{{1,uIdx+1}->1./2.,{uIdx+1,1}->1./2.},{dR,dR}];
mat=KroneckerProduct[SMU$M2[Qmat,E2,dR],dWRed[[uIdx]]];,QmatU=SparseArray[{{1,uIdx+1}->1./2.,{uIdx+1,1}->1./2.},{dR,dR}];
QmatV=SparseArray[{{1,vIdx+1}->1./2.,{vIdx+1,1}->1./2.},{dR,dR}];
mat=KroneckerProduct[SMU$M2[QmatU,E2,dR],dWRed[[vIdx]]]+KroneckerProduct[SMU$M2[QmatV,E2,dR],dWRed[[uIdx]]];];
AppendTo[termHList,{hSym[uIdx,vIdx,"r"],(*SMU$CleanHerm*)Identity[mat]}];];,{uIdx,1,tParams},{vIdx,uIdx,tParams}];
termYList={};
Do[Module[{Auv,M2A,baseRe,baseIm},Auv=SparseArray[{{uIdx,vIdx}->I,{vIdx,uIdx}->-I},{dR,dR}];
M2A=SMU$M2[Auv,E2,dR];
Do[baseRe=SparseArray[{{aIdx,bIdx}->1.,{bIdx,aIdx}->1.},{mBlock,mBlock}];
If[aIdx==bIdx,baseRe=SparseArray[{{aIdx,aIdx}->1.},{mBlock,mBlock}]];
AppendTo[termYList,{Symbol["yRe"<>SMU$Sanitize[targetLam]<>"u"<>ToString[uIdx]<>"v"<>ToString[vIdx]<>"r"<>ToString[aIdx]<>"c"<>ToString[bIdx]],
(*SMU$CleanHerm*)Identity[KroneckerProduct[M2A,baseRe]]}];
If[aIdx<bIdx,baseIm=SparseArray[{{aIdx,bIdx}->I,{bIdx,aIdx}->-I},{mBlock,mBlock}];
AppendTo[termYList,{Symbol["yIm"<>SMU$Sanitize[targetLam]<>"u"<>ToString[uIdx]<>"v"<>ToString[vIdx]<>"i"<>ToString[aIdx]<>"c"<>ToString[bIdx]],
(*SMU$CleanHerm*)Identity[KroneckerProduct[M2A,baseIm]]}];];,{aIdx,1,mBlock},{bIdx,aIdx,mBlock}];];,{uIdx,1,dR-1},{vIdx,uIdx+1,dR}];
Q0=SparseArray[{{1,1}->1.},{dR,dR}];M2Q0=SMU$M2[Q0,E2,dR];
SHPExpr=SparseArray[{},{mBlock,mBlock}];allsys=Table[{T["i",i],T["o",i]},{i,qn}]//Flatten;
If[MatchQ[strategyType,"Para"|"ICO"|"FO"],SHPExpr+=muVar*IdentityMatrix[mBlock]];
If[MatchQ[strategyType,"Sup"|"QCQC"],SHPExpr+=If[strategyType==="QCQC",sVars[{qn,targetLam}],sVars[targetLam]]];
If[strategyType==="FO",SHPExpr+=mPj[QJ[qn],allsys,Round[Sqrt[Length[qnchoi]^(1/qn)]]][sVars[targetLam]]];
termSList={};
If[MatchQ[strategyType,"Para"|"ICO"],relKeys=Select[Keys[QCrossBlock],#[[2]]===targetLam&];
Do[{sLam,tgt,rIdx,cIdx}=key;couplingMat=QCrossBlock[key];
realVarName=Symbol["s"<>SMU$Sanitize[sLam]<>"r"<>ToString[Min[rIdx,cIdx]]<>"c"<>ToString[Max[rIdx,cIdx]]];
If[!KeyExistsQ[contribs,realVarName],contribs[realVarName]=ConstantArray[0.,{mBlock,mBlock}]];
contribs[realVarName]+=couplingMat;
If[rIdx!=cIdx,imagVarName=Symbol["s"<>SMU$Sanitize[sLam]<>"i"<>ToString[Min[rIdx,cIdx]]<>"c"<>ToString[Max[rIdx,cIdx]]];
If[!KeyExistsQ[contribs,imagVarName],contribs[imagVarName]=ConstantArray[0.,{mBlock,mBlock}]];
contribs[imagVarName]+=If[rIdx<cIdx,-I,I]*couplingMat;];,{key,relKeys}];
KeyValueMap[Function[{var,blk},AppendTo[termSList,{var,(*SMU$CleanHerm*)Identity[KroneckerProduct[M2Q0,blk]]}]],contribs];];
totalExpr=termG+(*SMU$CleanHerm*)Identity[KroneckerProduct[M2Q0,SHPExpr]];
If[Length[termHList]>0,totalExpr+=termHList[[All,1]] . termHList[[All,2]]];
If[Length[termYList]>0,totalExpr+=termYList[[All,1]] . termYList[[All,2]]];
If[Length[termSList]>0,totalExpr+=termSList[[All,1]] . termSList[[All,2]]];
newVars=Join[{muVar},termHList[[All,1]],termYList[[All,1]],If[Length[termSList]>0,termSList[[All,1]],{}]];
<|"Constraint"->VectorGreaterEqual[{SparseArray@totalExpr,0},{"SemidefiniteCone",dimLMI}],"newVars"->newVars|>];

(*----------------------------------------------------------*)
(*\:3010\:6a21\:5757 6-7\:3011\:5168\:7a7a\:95f4\:4e0e\:5d4c\:5957\:7ea6\:675f\:6784\:9020 (Sup/QCQC)*)
(*----------------------------------------------------------*)
ClearAll[SMU$BuildSupConstraint,SMU$BuildQCQCConstraints];

SMUOpt$LegacySup[lambdaInfos_,U_,lenS_,dDim_,qn_,allsys_,sVars_,verbose_]:=Module[{Sfull,LambdaE,channelOp,lambdaKeys,mBlock,dBlock,VLocal,sLamVar,numMat,newVars},SMU$Log[verbose,"[Step 5b] Building Full-Space Constraint for Sup..."];
lambdaKeys=Keys[lambdaInfos];Sfull=SparseArray[{},{lenS,lenS}];
Do[With[{info=lambdaInfos[lam]},mBlock=info["m"];dBlock=info["d"];
VLocal=U[[All,info["Indices"]]];sLamVar=sVars[lam];
Do[If[a==b,numMat=SMU$CleanHerm[VLocal . SparseArray[KroneckerProduct[IdentityMatrix[dBlock],SparseArray[{a,a}->1.,{mBlock,mBlock}]]] . ConjugateTranspose[VLocal]];
Sfull+=numMat*sLamVar[[a,a]];,If[a<b,numMat=Chop[VLocal . SparseArray[KroneckerProduct[IdentityMatrix[dBlock],SparseArray[{a,b}->1.,{mBlock,mBlock}]]] . ConjugateTranspose[VLocal]];
Sfull+=numMat*sLamVar[[a,b]]+ConjugateTranspose[numMat]*sLamVar[[b,a]];]],{a,1,mBlock},{b,1,mBlock}]],{lam,lambdaKeys}];
LambdaE=symmat[e,lenS];newVars=Variables[LambdaE];
channelOp=mPj[QJ[qn],allsys,dDim];
<|"Constraint"->VectorGreaterEqual[{channelOp[LambdaE]+muVar*IdentityMatrix[lenS]-Sfull,0},{"SemidefiniteCone",lenS}],"newVars"->newVars|>];

SMU$BuildQCQCConstraints[qn_,dDim_,SchurByLevel_,sVars_,verbose_]:=Module[{step5Constraints},SMU$Log[verbose,"[Step 5b] Building Nested Constraints for QCQC..."];
step5Constraints=Flatten@Table[Module[{infosSrc=SchurByLevel[m]["infos"],UmSrc=SchurByLevel[m]["U"],
lambdasSrc=Keys[SchurByLevel[m]["infos"]]},If[m==1,Module[{lhsMat=muVar*IdentityMatrix[dDim],rhsSum=SparseArray[{},{dDim,dDim}]},
Do[Module[{mLam=infosSrc[lam]["m"],dLam=infosSrc[lam]["d"],idxLam=infosSrc[lam]["Indices"],sLamVar=sVars[{1,lam}],VLam},VLam=UmSrc[[All,idxLam]];
Do[If[ei==ej,rhsSum+=SMU$CleanHerm[ComputePTRow[SparseArray[{ei,ei}->1.,{mLam,mLam}],VLam,dLam,Nothing,Nothing,1,dDim,dDim]]*sLamVar[[ei,ei]];,
If[ei<ej,Module[{contrib=Chop[ComputePTRow[SparseArray[{ei,ej}->1.,{mLam,mLam}],VLam,dLam,Nothing,Nothing,1,dDim,dDim]]},rhsSum+=contrib*sLamVar[[ei,ej]]
+ConjugateTranspose[contrib]*sLamVar[[ej,ei]];]]],{ei,mLam},{ej,mLam}]],{lam,lambdasSrc}];
{VectorGreaterEqual[{SparseArray[lhsMat-rhsSum],0},{"SemidefiniteCone",dDim}]}],
Module[{infosTgt=SchurByLevel[m-1]["infos"],UmTgt=SchurByLevel[m-1]["U"],lambdasTgt=Keys[SchurByLevel[m-1]["infos"]]},
ParallelTable[Module[{mMu=infosTgt[mu]["m"],dMu=infosTgt[mu]["d"],idxMu=infosTgt[mu]["Indices"],VMu,dimCon,lhsMat,rhsSum},VMu=UmTgt[[All,idxMu]];dimCon=mMu*dDim;
lhsMat=KroneckerProduct[sVars[{m-1,mu}],IdentityMatrix[dDim]];
rhsSum=SparseArray[{},{dimCon,dimCon}];
Do[Module[{mLam=infosSrc[lam]["m"],dLam=infosSrc[lam]["d"],idxLam=infosSrc[lam]["Indices"],sLamVar=sVars[{m,lam}],VLam},VLam=UmSrc[[All,idxLam]];
Do[If[ei==ej,rhsSum+=SMU$CleanHerm[ComputePTRow[SparseArray[{ei,ei}->1.,{mLam,mLam}],VLam,dLam,VMu,dMu,m,dDim,dDim]]*sLamVar[[ei,ei]];,If[ei<ej,
Module[{contrib=Chop[ComputePTRow[SparseArray[{ei,ej}->1.,{mLam,mLam}],VLam,dLam,VMu,dMu,m,dDim,dDim]]},rhsSum+=contrib*sLamVar[[ei,ej]]+ConjugateTranspose[contrib]*sLamVar[[ej,ei]];]]],{ei,mLam},{ej,mLam}]],{lam,lambdasSrc}];
VectorGreaterEqual[{SparseArray[lhsMat-rhsSum],0},{"SemidefiniteCone",dimCon}]],{mu,lambdasTgt}]]]],{m,1,qn}];
step5Constraints];


(*----------------------------------------------------------*)
(*\:3010\:6a21\:5757 8\:3011SDP \:6c42\:89e3& \:7ed3\:679c\:63d0\:53d6 (\:65b0\:589e\:5206\:7c7b\:7ea6\:675f\:7edf\:8ba1)*)
(*----------------------------------------------------------*)
ClearAll[SMU$Solve];
SMU$Solve[obj_,constraints_,vars_,dDim_,qn_,strategyType_,lambdaKeys_,lambdaInfos_,U_,tParams_,lenS_,returnStrat_,startTime_,verbose_]:=
Module[{rawResults,boundVal,dualMaxList,extractedDuals,Xcomplex,Popt,V,Xlam,XlamUV,XfullUV,mBlock,sol,flatCons,psdCount,eqCount},
(*1. \:5728\:6c42\:89e3\:524d\:5bf9\:7ea6\:675f\:8fdb\:884c\:6241\:5e73\:5316\:5e76\:5206\:7c7b\:7edf\:8ba1*)flatCons=Flatten[{constraints}];
psdCount=Count[flatCons,_VectorGreaterEqual];(*\:7edf\:8ba1\:534a\:6b63\:5b9a\:7ea6\:675f*)eqCount=Count[flatCons,_Equal];(*\:7edf\:8ba1\:7b49\:5f0f\:7ea6\:675f*)SMU$Log[verbose,"[Step 6] Solving SDP..."];
varsout=vars;
SMU$Log[verbose," - \:53d8\:91cf\:603b\:6570 (Variables)         : ``",Length[vars]];
SMU$Log[verbose," - \:534a\:6b63\:5b9a\:7ea6\:675f\:6570 (PSD Constraints) : ``",psdCount];
SMU$Log[verbose," - \:7b49\:5f0f\:7ea6\:675f\:6570 (Eq Constraints)    : ``",eqCount];
If[Length[flatCons]-psdCount-eqCount>0,SMU$Log[verbose," - \:5176\:4ed6\:7ea6\:675f\:6570 (Other Constraints): ``",Length[flatCons]-psdCount-eqCount]];
(*2. \:6267\:884c\:6c42\:89e3*)If[returnStrat,rawResults=SemidefiniteOptimization[obj,constraints,vars,{"PrimalMinimumValue","DualMaximizer"},Method->"MOSEK",PerformanceGoal->"Quality"(*,Tolerance->1. 10^(-10)*)];
boundVal=-(rawResults[[1]]);dualMaxList=rawResults[[2]];
SMU$Log[verbose,"[Step 7] Extracting Dual Strategy..."];
extractedDuals=SMU$ExtractDualsV3[dualMaxList,constraints];
Xcomplex=SparseArray[{},{(tParams+1)*lenS,(tParams+1)*lenS}];
Do[With[{info=lambdaInfos[lambdaKeys[[k]]]},mBlock=info["m"];Xlam=extractedDuals[[k]];V=U[[All,info["Indices"]]];
Do[XlamUV=Xlam[[(u*mBlock+1);;((u+1)*mBlock),(v*mBlock+1);;((v+1)*mBlock)]];
XfullUV=V . SparseArray[KroneckerProduct[IdentityMatrix[info["d"]],XlamUV]] . ConjugateTranspose[V];
Xcomplex[[(u*lenS+1);;((u+1)*lenS),(v*lenS+1);;((v+1)*lenS)]]+=XfullUV;,{u,0,tParams},{v,0,tParams}]],{k,Length[lambdaKeys]}];
Xcomplex=Chop[(Xcomplex+ConjugateTranspose[Xcomplex])/2,10^-8];
Popt=Xcomplex[[1;;lenS,1;;lenS]];
SMU$Log[verbose,"[Done] Total Time: `` s",SessionTime[]-startTime];
Return[<|"Bound"->boundVal,"OptimalStrategy"->Popt,"Xmat"->Xcomplex|>];,
sol=SemidefiniteOptimization[obj,constraints,vars,Method->"MOSEK",PerformanceGoal->"Quality"(*,Tolerance->1. 10^(-10)*)];
(*solout=sol;*)
SMU$Log[verbose,"[Done] Total Time: `` s",SessionTime[]-startTime];
If[NumberQ[obj/. sol],Return[-(obj/. sol)],Print[Style["Optimization Failed!",Red]];Return[$Failed]]]];

(*----------------------------------------------------------*)
(*\:3010\:6a21\:5757 9\:3011DPS1/PPT/DPS2 \:7279\:6b8a\:7ea6\:675f\:6784\:9020*)
(*----------------------------------------------------------*)
ClearAll[SMU$BuildDPS1Constraint,SMU$BuildPPTConstraint,SMU$BuildDPS2PPTConstraint];

SMU$BuildDPS1Constraint[lambdaInfos_,tParams_,verbose_]:=
Module[{lambdaKeys,zConstraints={},correctionTerms=Association[],newVars={},mBlock,dimBlock,Zmat,ZPTmat},SMU$Log[verbose,"[DPS1] Building DPS1 (PPT) Z constraints..."];
lambdaKeys=Keys[lambdaInfos];
Do[With[{lam=targetLam,info=lambdaInfos[targetLam]},mBlock=info["m"];dimBlock=(tParams+1)*mBlock;
Zmat=symmat[Symbol["zDPS"<>SMU$Sanitize[lam]],dimBlock];AppendTo[newVars,Variables[Zmat]];
AppendTo[zConstraints,VectorGreaterEqual[{SparseArray@Zmat,0},{"SemidefiniteCone",dimBlock}]];
ZPTmat=SMU$PartialTransposeR[Zmat,tParams,mBlock];
correctionTerms[targetLam]=ZPTmat;],{targetLam,lambdaKeys}];
<|"ZConstraints"->zConstraints,"CorrectionTerms"->correctionTerms,"newVars"->newVars|>];

SMU$BuildPPTConstraint[lambdaInfos_,tParams_,verbose_]:=Module[{lambdaKeys,z1Constraints={},z1PTConstraints={},correctionTerms=Association[],newVars={},mBlock,dimBlock,Z1mat,Z1PTmat},
SMU$Log[verbose,"[PPT] Building PPT (DPS k=1) Z1 constraints..."];
lambdaKeys=Keys[lambdaInfos];
Do[With[{lam=targetLam,info=lambdaInfos[targetLam]},mBlock=info["m"];dimBlock=(tParams+1)*mBlock;
Z1mat=symmat[Symbol["zPPT"<>SMU$Sanitize[lam]],dimBlock];AppendTo[newVars,Variables[Z1mat]];
Z1PTmat=SMU$PartialTransposeR[Z1mat,tParams,mBlock];
AppendTo[z1Constraints,VectorGreaterEqual[{SparseArray@Z1mat,0},{"SemidefiniteCone",dimBlock}]];
AppendTo[z1PTConstraints,VectorGreaterEqual[{SparseArray@Z1PTmat,0},{"SemidefiniteCone",dimBlock}]];
correctionTerms[targetLam]=Z1PTmat;],{targetLam,lambdaKeys}];
<|"Z1Constraints"->z1Constraints,"Z1PTConstraints"->z1PTConstraints,"CorrectionTerms"->correctionTerms,"newVars"->newVars|>];

SMU$BuildDPS2PPTConstraint[lambdaInfos_,tParams_,verbose_]:=
Module[{lambdaKeys,zConstraints={},correctionTerms=Association[],newVars={},mBlock,dR,dimZ,Zmat,ZPTmat,ZPullback,E2},
SMU$Log[verbose,"[DPS2] Building DPS2 (PPT) Z1 constraints..."];
lambdaKeys=Keys[lambdaInfos];dR=tParams+1;E2=SMU$E2Matrix[dR];
Do[With[{lam=targetLam,info=lambdaInfos[targetLam]},mBlock=info["m"];dimZ=dR^2*mBlock;
Zmat=symmat[Symbol["zDPS2"<>SMU$Sanitize[lam]],dimZ];AppendTo[newVars,Variables[Zmat]];
AppendTo[zConstraints,VectorGreaterEqual[{SparseArray@Zmat,0},{"SemidefiniteCone",dimZ}]];
ZPTmat=SMU$PartialTransposeR1[Zmat,dR,mBlock];
ZPullback=KroneckerProduct[Transpose[E2],IdentityMatrix[mBlock]] . ZPTmat . KroneckerProduct[E2,IdentityMatrix[mBlock]];
correctionTerms[targetLam]=(*SMU$CleanHerm*)Identity[ZPullback];];,{targetLam,lambdaKeys}];
<|"ZConstraints"->zConstraints,"CorrectionTerms"->correctionTerms,"newVars"->newVars|>];

(*----------------------------------------------------------*)
(*\:3010\:603b\:5165\:53e3\:51fd\:6570\:3011 SymmetricMetrologyUnifiedModule*)
(*----------------------------------------------------------*)
ClearAll[SymmetricMetrologyUnifiedModule];
Options[SymmetricMetrologyUnifiedModule]={WorkingPrecision->MachinePrecision,"Verbose"->True,"ReturnStrategy"->False};

SymmetricMetrologyUnifiedModule[W_?MatrixQ,dWList_List,qn_Integer,G0_?MatrixQ,strategyType_String:"ICO",boundType_String:"SLD",opts:OptionsPattern[]]:=Module[{wp,verbose,returnStrat,startTime,initData,tParams,dTot,dDim,lenS,allsys,qnchoi,dWnList,schurData,U,lambdaInfos,SchurByLevel,lambdaKeys,QCrossBlock,sVarData,sVars,vars={},constraints={},hSymVar,hObjectiveSum,lamResult,supResult,qcqcConstraints,dpsData,corrTerms,origMat,corrMat,dimBlock,obj,sol},startTime=SessionTime[];
wp=OptionValue[WorkingPrecision];verbose=OptionValue["Verbose"];returnStrat=OptionValue["ReturnStrategy"];
initData=SMU$Init[W,dWList,qn,strategyType,boundType,verbose];
tParams=initData["tParams"];dTot=initData["dTot"];dDim=initData["dDim"];lenS=initData["lenS"];allsys=initData["allsys"];qnchoi=initData["qnchoi"];dWnList=initData["dWnList"];
schurData=SMU$Schur[qn,dTot,strategyType,wp,verbose];
U=schurData["U"];lambdaInfos=schurData["lambdaInfos"];SchurByLevel=schurData["SchurByLevel"];lambdaKeys=Keys[lambdaInfos];
QCrossBlock=SMU$BuildQCrossBlock[strategyType,qn,dDim,allsys,U,lambdaInfos,verbose];
sVarData=SMU$BuildSVars[strategyType,qn,lambdaInfos,SchurByLevel];
sVars=sVarData["sVars"];vars=sVarData["newVars"];
SMU$Log[verbose,"[Step 5] Building Measurement Constraints..."];
hSymVar=Table[hSym[i,j,"r"],{i,tParams},{j,i,tParams}];
hObjectiveSum=Total[Table[hSym[i,i,"r"],{i,tParams}]];
AppendTo[vars,Flatten[hSymVar]];
(*\:8def\:7531 Z/DPS \:53d8\:91cf\:5904\:7406\:5206\:652f*)If[boundType==="DPS1"||boundType==="PPT",dpsData=SMU$BuildDPS1Constraint[lambdaInfos,tParams,verbose];
corrTerms=dpsData["CorrectionTerms"];AppendTo[vars,dpsData["newVars"]];,If[boundType==="DPS2",dpsData=SMU$BuildDPS2PPTConstraint[lambdaInfos,tParams,verbose];
corrTerms=dpsData["CorrectionTerms"];AppendTo[vars,dpsData["newVars"]];,corrTerms=Association[];];];
Do[If[boundType==="DPS2",lamResult=SMU$BuildLambdaConstraintDPS2[targetLam,lambdaInfos,U,qnchoi,dWnList,G0,tParams,qn,strategyType,boundType,sVars,QCrossBlock];,
lamResult=SMU$BuildLambdaConstraint[targetLam,lambdaInfos,U,qnchoi,dWnList,G0,tParams,qn,strategyType,boundType,sVars,QCrossBlock];];
AppendTo[vars,lamResult["newVars"]];
If[(boundType==="DPS1"||boundType==="PPT"||boundType==="DPS2")&&KeyExistsQ[corrTerms,targetLam],origMat=lamResult["Constraint"][[1,1]];
corrMat=corrTerms[targetLam];
dimBlock=Length[origMat];
AppendTo[constraints,VectorGreaterEqual[{SparseArray[Normal[origMat]-Normal[corrMat]],0},{"SemidefiniteCone",dimBlock}]];
Module[{zIdx=FirstPosition[lambdaKeys,targetLam][[1]]},AppendTo[constraints,dpsData["ZConstraints"][[zIdx]]];];,AppendTo[constraints,lamResult["Constraint"]];];,{targetLam,lambdaKeys}];
If[strategyType==="Sup",supResult=SMU$BuildSupConstraint[lambdaInfos,U,lenS,dDim,qn,allsys,sVars,verbose];
constraints=Join[constraints,Flatten[{supResult["Constraint"]}]];AppendTo[vars,supResult["newVars"]];];
If[strategyType==="QCQC",qcqcConstraints=SMU$BuildQCQCConstraints[qn,dDim,SchurByLevel,sVars,verbose];
constraints=Join[constraints,qcqcConstraints];];
obj=hObjectiveSum+If[MatchQ[strategyType,"QCQC"],muVar,muVar*(dDim^qn)];
vars=DeleteDuplicates[Flatten[vars]];
If[boundType==="DPS2"&&returnStrat,SMU$Log[verbose,"[Warning] Extracting Full Strategy under DPS2 mapping is currently bypassed. Bound returned only."];
returnStrat=False;];
SMU$Solve[obj,constraints,vars,dDim,qn,strategyType,lambdaKeys,lambdaInfos,U,tParams,lenS,returnStrat,startTime,verbose]];


(* ::Input:: *)
(*(* ==========================================================*)(*\:8fd0\:884c\:6d4b\:8bd5\:ff1a\:6bd4\:8f83\:5404\:7b56\:7565\:4e0e\:5404\:53c2\:6570\:754c*)(* ==========================================================*)(*1. \:5b9a\:4e49\:901a\:9053\:53c2\:6570\:548c\:521d\:6001*){W1a,dW1a}=kraustToWdW2[Module[{K0,K1,K2,K3},*)
(*K0=Cos[Pi/4] {{1,0},{0,Sqrt[1-gg]}} . MatrixExp[-I \[Omega] PauliMatrix[3]/2];*)
(*K1=Cos[Pi/4] {{0,Sqrt[gg]},{0,0}} . MatrixExp[-I \[Omega] PauliMatrix[3]/2];*)
(*K2=Sin[Pi/4] {{Sqrt[1-gg],0},{0,1}} . MatrixExp[-I \[Omega] PauliMatrix[3]/2];*)
(*K3=Sin[Pi/4] {{0,0},{Sqrt[gg],0}} . MatrixExp[-I \[Omega] PauliMatrix[3]/2];*)
(*{K0,K1,K2,K3}],{\[Omega],0.5},{gg,0.314}];*)
(**)
(*G0=IdentityMatrix[2];*)
(*qn=1;*)


(* ::Input:: *)
(*(*2. \:5b9a\:4e49\:9700\:8981\:904d\:5386\:7684\:7b56\:7565\:548c\:754c*)*)
(*strategies={"Para","ICO"};*)
(*bounds={"SLD","NH","DPS1"}; (*\:5982\:679c\:9700\:8981\:6d4b\:8bd5 DPS2\:ff0c\:53ef\:5c06\:5176\:52a0\:5165\:6b64\:5217\:8868\:ff1a{"SLD","NH","DPS1","DPS2"}*)*)
(**)
(*Print["======== \:7406\:8bba\:6d4b\:8bd5\:5f00\:59cb ========"];*)
(*Print["\:63a2\:9488\:6570\:91cf qn = ",qn];*)
(**)
(*(*3. \:4e24\:91cd Table \:5faa\:73af\:8ba1\:7b97\:ff0c\:4f7f\:7528 Monitor \:76d1\:63a7\:8fdb\:5ea6*)*)
(*totalTasks=Length[strategies]*Length[bounds];*)
(*currentTask=0;*)
(**)
(*resultsMatrix=Monitor[Table[currentTask++;*)
(*Module[{res},(*\:8c03\:7528\:7edf\:4e00\:6a21\:5757\:8ba1\:7b97\:754c\:ff0c\:5173\:95ed Verbose \:907f\:514d\:8f93\:51fa\:5237\:5c4f*)res=SymmetricMetrologyUnifiedModule[W1a,dW1a,qn,G0,stra,bnd,"Verbose"->False];*)
(*(*\:5982\:679c\:8ba1\:7b97\:5931\:8d25\:ff0c\:5c06\:7ed3\:679c\:66ff\:6362\:4e3a "Failed" \:4ee5\:4fdd\:6301\:8868\:683c\:6574\:6d01*)If[res===$Failed,res="Failed"];*)
(*res],{stra,strategies},{bnd,bounds}],Row[{"\:8fdb\:5ea6: ",currentTask," / ",totalTasks," (\:5f53\:524d: ",stra," - ",bnd,")"}]];*)
(**)
(*(*4. \:683c\:5f0f\:5316\:5e76\:8f93\:51fa\:6bd4\:8f83\:7ed3\:679c\:8868\:683c*)*)
(*Print["\n======== \:7efc\:5408\:6bd4\:8f83\:7ed3\:679c ========"];*)
(**)
(*(*\:5c06\:7b56\:7565\:540d\:79f0\:4f5c\:4e3a\:7b2c\:4e00\:5217\:62fc\:63a5\:8fdb\:53bb*)*)
(*gridData=MapThread[Prepend[#1,#2]&,{resultsMatrix,strategies}];*)
(**)
(*(*\:6dfb\:52a0\:8868\:5934*)*)
(*header=Prepend[bounds,"Strategy \\ Bound"];*)
(*gridData=Prepend[gridData,header];*)
(**)
(*(*\:6253\:5370\:7f8e\:5316\:7684\:8868\:683c*)*)
(*Grid[gridData,Frame->All,Background->{None,{LightGray,None}},Alignment->Center,ItemSize->{10,2}]*)


(* ::Input:: *)
(*SymmetricMetrologyUnifiedModule[W1a,dW1a,qn,G0,"ICO","SLD","Verbose"->False]*)
(*SymmetricMetrologyUnifiedModule[W1a,dW1a,qn,G0,"ICO","NH","Verbose"->False]*)
(*SymmetricMetrologyUnifiedModule[W1a,dW1a,qn,G0,"ICO","DPS1","Verbose"->False]*)
(*SymmetricMetrologyUnifiedModule[W1a,dW1a,qn,G0,"ICO","DPS2","Verbose"->True]*)


(* ::Input:: *)
(*SymmetricMetrologyUnifiedModule[W1a,dW1a,qn,G0,"Para","Para","Verbose"->True]*)


(* ::Subsection::Closed:: *)
(*Yuan\:6d4b\:8bd5*)


(* ::Input:: *)
(*(* ==========================================================*)(*\:8fd0\:884c\:6d4b\:8bd5\:ff1aYuan (2016) \:7406\:8bba\:89e3\:6790\:754c\:4e0e\:53cc\:91cd\:7ea6\:5316 SDP \:6570\:503c\:754c\:5bf9\:6bd4*)(* ==========================================================*)(*1. \:5b9a\:4e49 Yuan \:7684 SU(2) \:5e7a\:6b63\:901a\:9053\:53c2\:6570*)(*\:8bc4\:4f30\:70b9 x1=0,x2=0,x3=1 (\:5373 B=1),\:6f14\:5316\:65f6\:95f4 t=1*)*)
(*tVal=1.0;*)
(*x10=0.1;x20=0.1;x30=1.0;*)
(*Bval=Sqrt[x10^2+x20^2+x30^2];*)
(**)
(*(*\:5b9a\:4e49 Kraus \:7b97\:7b26\:ff08\:7eaf\:5e7a\:6b63\:6f14\:5316\:ff09*)*)
(*krausYuan={MatrixExp[-I*tVal*(x1*PauliMatrix[1]+x2*PauliMatrix[2]+x3*PauliMatrix[3])]};*)
(**)
(*(*\:3010\:5173\:952e\:4fee\:6b63\:3011\:4f7f\:7528 kraustToWdWn \:5904\:7406 3 \:4e2a\:5f85\:4f30\:53c2\:6570*)*)
(*{WYuan,dWYuan}=kraustToWdWn[krausYuan,{x1,x2,x3},{x10,x20,x30}];*)
(**)
(*(*\:5bf9\:5e94\:8ba1\:7b97\:65b9\:5dee\:4e4b\:548c\delta x_1^2+ \delta x_2^2+ \delta x_3^2*)*)
(*G0Yuan=IdentityMatrix[3];*)
(*qn=2; (*\:63a2\:9488\:6570\:91cf N=2*)*)
(**)
(*(*2. \:8ba1\:7b97 Yuan \:8bba\:6587\:4e2d\:7684\:7406\:8bba\:89e3\:6790\:6781\:9650*)*)
(*(*\:7406\:8bba\:516c\:56e0\:5b50:[1/t^2+2B^2/Sin^2(Bt)]*)*)
(*valFactor=(1/tVal^2+(2*Bval^2)/Sin[Bval*tVal]^2);*)
(**)
(*(*\:7406\:8bba Parallel \:754c (Eq.10):3/[4 N (N+2)]*valFactor*)*)
(*theoPara=(3/(4*qn*(qn+2)))*valFactor;*)
(**)
(*(*\:7406\:8bba FO (Sequential) \:754c (Eq.9):1/(4 N^2)*valFactor*)*)
(*theoFO=(1/(4*qn^2))*valFactor;*)
(**)
(*(*3. \:5b9a\:4e49\:9700\:8981\:904d\:5386\:7684\:7b56\:7565\:ff08\:5bf9\:6bd4 Para,FO \:4ee5\:53ca\:66f4\:666e\:9002\:7684 QCQC\:ff09*)*)
(*strategies={"Para","FO","ICO"};*)
(*bounds={"SLD","Holevo","DPS1"(*"DPS2" \:8fd9\:4e2a\:754c\:6839\:672c\:8dd1\:4e0d\:52a8*)};*)
(**)
(*Print["======== Yuan (2016) \:7406\:8bba\:4e0e\:6570\:503c\:5bf9\:6bd4\:6d4b\:8bd5 ========"];*)
(*Print["\:63a2\:9488\:6570\:91cf N = ",qn,", \:8bc4\:4f30\:70b9 B = ",Bval,", \:6f14\:5316\:65f6\:95f4 t = ",tVal];*)
(**)
(*(*4. \:8fd0\:884c SDP \:6570\:503c\:6c42\:89e3*)*)
(*totalTasks=Length[strategies];*)
(*currentTask=0;*)
(**)
(*resultsMatrix=Monitor[Table[currentTask++;*)
(*Module[{res},(*\:8c03\:7528\:7edf\:4e00\:6a21\:5757\:8ba1\:7b97\:754c\:ff0c\:5173\:95ed Verbose \:907f\:514d\:8f93\:51fa\:5237\:5c4f*)res=SymmetricMetrologyUnifiedModule[WYuan,dWYuan,qn,G0Yuan,stra,bounds[[1]],"Verbose"->True];*)
(*If[res===$Failed,res="Failed"];*)
(*res],{stra,strategies}],Row[{"\:8fdb\:5ea6: ",currentTask," / ",totalTasks," (\:5f53\:524d\:7b56\:7565: ",stra,")"}]];*)
(**)
(*(*5. \:683c\:5f0f\:5316\:5e76\:8f93\:51fa\:6bd4\:8f83\:7ed3\:679c\:8868\:683c*)*)
(*Print["\n======== \:7efc\:5408\:6bd4\:8f83\:7ed3\:679c ========"];*)
(**)
(*(*\:5c06\:7406\:8bba\:89e3\:6790\:754c\:4e0e\:7b56\:7565\:914d\:5bf9*)*)
(*theoreticalValues={theoPara,theoFO,"N/A (\:7406\:8bba\:672a\:77e5)"};*)
(**)
(*(*\:7ec4\:88c5\:8868\:683c\:6570\:636e\:ff1a{\:7b56\:7565,\:7406\:8bba\:89e3\:6790\:754c,SDP \:6570\:503c\:754c}*)*)
(*gridData=MapThread[{#1,#2,#3}&,{strategies,theoreticalValues,resultsMatrix}];*)
(**)
(*(*\:6dfb\:52a0\:8868\:5934*)*)
(*header={"Strategy","Theoretical Var Sum (Yuan)","Numerical SDP Bound (SLD)"};*)
(*gridData=Prepend[gridData,header];*)
(**)
(*(*\:6253\:5370\:7f8e\:5316\:7684\:8868\:683c*)*)
(*Grid[gridData,Frame->All,Background->{None,{LightGray,None}},Alignment->Center,ItemSize->{15,2}]*)


(* ::Text:: *)
(*N=3\:7684\:6d4b\:8bd5*)
