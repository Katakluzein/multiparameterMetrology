(* ::Package:: *)

(* ::Title:: *)
(*Dual Variable Extraction (V3, ordering-aware)*)


(* :Title:        Dual Variable Extraction (V3, ordering-aware)                                                       *)
(* :Context:      multiparameterMetrology`                                       *)
(* :File:         04_DualExtractionV3.wl                                                     *)

(* =========================================================================== *)
(*  Dual Variable Extraction (V3, ordering-aware)
  Robust extraction of dual matrices from the output of
    Mathematica's `SemidefiniteOptimization[..., "DualMaximizer"]`.
  
    Provides `SMU$ExtractDualsV3` which:
      * Handles both List-mode and large block-diagonal matrix returns.
      * Sorts constraints by the same rule MMA uses internally
        (non-SDP first, then SDP sorted by expanded dimension).
      * De-embeds the 2n x 2n real form back to an n x n complex
        Hermitian matrix when the constraint contains complex data.
      * Returns dual blocks in the same order as the input constraint list.

  All function names and implementations are preserved verbatim from the
  original monolithic notebook. Only the file layout has been changed so
  that the project can be loaded as a Wolfram Language paclet / package.
*)
(* =========================================================================== *)


(* ::Section:: *)
(*Extract Duals*)


(* ::Input::Initialization:: *)
ClearAll[SMU$ExtractDualsV3];

SMU$ExtractDualsV3[dualRawIn_,symbolicConsList_,verbose_:False]:=Module[{M=Length[symbolicConsList],dualMat=dualRawIn,metadata,uniqueConsList,expectedTotalDim=0,extractedBlocksCache=<||>,finalResult,currentOffset=1,isComplex,n,expandedDim,symCons,extractedBlock,isSDP,safeGetDim},(*\:7edd\:5bf9\:5b89\:5168\:7684\:7ef4\:5ea6\:63d0\:53d6\:5668*)safeGetDim[cons_]:=If[Head[cons]===VectorGreaterEqual&&Length[cons]>=2&&ListQ[cons[[2]]]&&Length[cons[[2]]]>=2,cons[[2,2]],1];
(*\:6e05\:6d17\:5305\:88c5*)While[MatchQ[dualMat,{(_Rule|_RuleDelayed)..}],dualMat=dualMat[[1,2]]];
While[ListQ[dualMat]&&Length[dualMat]==1&&(MatrixQ[dualMat[[1]]]||Head[dualMat[[1]]]===SparseArray),dualMat=dualMat[[1]]];
If[ListQ[dualMat]&&Length[dualMat]==M&&(MatrixQ[dualMat[[1]]]||Head[dualMat[[1]]]===SparseArray),Return[Table[n=safeGetDim[symbolicConsList[[k]]];
isComplex=!FreeQ[symbolicConsList[[k]],Complex];
If[isComplex&&Dimensions[dualMat[[k]]]=={2n,2n},2*(dualMat[[k,1;;n,1;;n]]+I*dualMat[[k,n+1;;2n,1;;n]]),dualMat[[k]]],{k,M}]];];
If[!(MatrixQ[dualMat]||Head[dualMat]===SparseArray),If[verbose,Print[Style["[ExtractDuals Error] \:65e0\:6cd5\:89e3\:6790\:5bf9\:5076\:8fd4\:56de\:503c\:ff0c\:542f\:52a8\:56de\:9000\:3002",Bold,Red]]];
Return[Table[n=safeGetDim[symbolicConsList[[k]]];IdentityMatrix[n]/10.0,{k,M}]];];
(*\:5143\:6570\:636e\:5206\:6790*)metadata=Table[symCons=symbolicConsList[[k]];
isComplex=!FreeQ[symCons,Complex];
isSDP=If[!FreeQ[symCons,"SemidefiniteCone"],1,0];
n=safeGetDim[symCons];
expandedDim=If[isSDP==1&&isComplex,2*n,n];
<|"OriginalIndex"->k,"ConsObj"->symCons,"n"->n,"IsComplex"->isComplex,"ExpandedDim"->expandedDim,"IsSDP"->isSDP|>,{k,M}];
(* ===\:9ed1\:76d2\:5b9a\:5f8b\:5b8c\:7f8e\:5bf9\:9f50 (V4 \:6838\:5fc3\:4fee\:590d)===*)(*\:89c4\:5219 1:IsSDP=0 \:6392\:524d\:9762\:ff0cIsSDP=1 \:6392\:540e\:9762*)(*\:89c4\:5219 2:\:5bf9\:4e8e IsSDP=0 (\:6807\:91cf/\:5411\:91cf)\:ff0c\:4e0d\:6309\:5927\:5c0f\:6392\:5e8f(\:8bbe\:4e3a0)\:ff0c\:76f4\:63a5\:987a\:5ef6 OriginalIndex*)(*\:89c4\:5219 3:\:5bf9\:4e8e IsSDP=1 (\:534a\:6b63\:5b9a)\:ff0c\:6309 ExpandedDim \:4ece\:5c0f\:5230\:5927\:6392\:ff0c\:4e00\:6837\:5927\:7684\:518d\:770b OriginalIndex*)metadata=SortBy[metadata,{#["IsSDP"],If[#["IsSDP"]==1,#["ExpandedDim"],0],#["OriginalIndex"]}&];
(*\:53bb\:91cd\:53ca\:9884\:671f\:7ef4\:5ea6\:6821\:9a8c*)uniqueConsList=DeleteDuplicates[metadata,#1["ConsObj"]===#2["ConsObj"]&];
expectedTotalDim=Total[uniqueConsList[[All,"ExpandedDim"]]];
If[Dimensions[dualMat]!={expectedTotalDim,expectedTotalDim},Print[Panel[Column[{Style["[ExtractDuals Fatal Error] \:5bf9\:5076\:77e9\:9635\:7ef4\:5ea6\:4e0e\:7406\:8bba\:9884\:671f\:4e25\:91cd\:4e0d\:7b26\:ff01",Bold,Red,14],Grid[{{"\:8f93\:5165\:7ea6\:675f\:6570:",M},{"\:5927\:77e9\:9635\:7ef4\:5ea6:",Dimensions[dualMat]}},Alignment->Left]}],Background->LightPink]];
Return[Table[n=safeGetDim[symbolicConsList[[k]]];N[IdentityMatrix[n]]/n,{k,M}]];];
(*\:6838\:5fc3\:5207\:7247\:63d0\:53d6*)Do[symCons=item["ConsObj"];
n=item["n"];
isComplex=item["IsComplex"];
expandedDim=item["ExpandedDim"];
isSDP=item["IsSDP"];
extractedBlock=dualMat[[currentOffset;;currentOffset+expandedDim-1,currentOffset;;currentOffset+expandedDim-1]];
If[isSDP==1&&isComplex,extractedBlock=2*(extractedBlock[[1;;n,1;;n]]+I*extractedBlock[[n+1;;2n,1;;n]])];
extractedBlocksCache[symCons]=extractedBlock;
currentOffset+=expandedDim;,{item,uniqueConsList}];
finalResult=Table[extractedBlocksCache[symbolicConsList[[k]]],{k,M}];
If[verbose&&expectedTotalDim>0,Print[Style["[ExtractDuals] \:6210\:529f\:89e3\:6790\:5bf9\:5076\:77e9\:9635",Darker[Green]]]];
finalResult];
