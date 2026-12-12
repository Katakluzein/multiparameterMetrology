(* ::Package:: *)

(* ::Title:: *)
(*Schur-Weyl Decomposition Toolkit*)


(* :Title:        Schur-Weyl Decomposition Toolkit                                                       *)
(* :Context:      multiparameterMetrology`                                       *)
(* :File:         06_SchurWeyl.wl                                                     *)

(* =========================================================================== *)
(*  Schur-Weyl Decomposition Toolkit
  Numerically stable construction of the Schur-Weyl basis
    using Jucys-Murphy elements and SVD-based Procrustes alignment.
  
    * `GetSwapMatrixSparse[n,d,i,j]`, `GetJMSparse[n,d,k]` JM elements.
    * `ReconstructShape` recovers the Young diagram from a content
      vector.
    * `FixSeedBasis` chooses a canonical multiplicity-space basis.
    * `SchurTransform[n, d]` returns {U, labels} block-diagonalizing the
      swap algebra.
    * `FindBlockDiagonalBasisInternal` Procrustes-aligned implementation.
    * `AnalyzeLambdaStructure` returns dimension, multiplicity, and
      indices for each irrep label.
    * `ReducedBlock`, `HookLengthDim`, `GetAllPermutationMatrices`,
      `VerifyMultiplicityBlockConsistency` for diagnostics.

  All function names and implementations are preserved verbatim from the
  original monolithic notebook. Only the file layout has been changed so
  that the project can be loaded as a Wolfram Language paclet / package.
*)
(* =========================================================================== *)


(* ::Section:: *)
(*Schur-Weyl Duality*)


(* =========================================================================*)
(*\:57fa\:7840\:5de5\:5177\:51fd\:6570 (\:4fdd\:6301\:4e0d\:53d8\:ff0c\:4f46\:786e\:4fdd\:4e0e\:9ad8\:7cbe\:5ea6\:517c\:5bb9)*)
(* =========================================================================*)
GetSwapMatrixSparse[nPart_, dDim_, i_, j_] := 
Module[{digits, newDigits, permutedIdx},
 digits = IntegerDigits[Range[0, dDim^nPart - 1], dDim, nPart];
   newDigits = digits; newDigits[[All, i]] = digits[[All, j]];
   newDigits[[All, j]] = digits[[All, i]];
   permutedIdx = FromDigits[#, dDim] & /@ newDigits;
   SparseArray[Thread[{Range[dDim^nPart], permutedIdx + 1}] -> 1, {dDim^nPart, dDim^nPart}]];

(*Jucys-Murphy (JM) \:5143\:7d20\:6784\:9020*)
(*\:539f\:7406\:ff1aJM\:5143\:7d20 J_k=Sum_{i<k} (i,k) \:662f\:4e00\:7ec4\:5728\:7fa4\:4ee3\:6570 C[S_n] \:4e2d\:76f8\:4e92\:5bf9\:6613\:7684\:7b97\:7b26\:3002*)
(*\:5b83\:4eec\:7684\:5171\:540c\:672c\:5f81\:6001\:6784\:6210\:4e86 S_n \:4e0d\:53ef\:7ea6\:8868\:793a\:7684\:6768-\:4e9a\:66fc\:8bfa\:5947 (Young-Yamanouchi) \:6b63\:4ea4\:57fa\:5e95\:3002*)
(*J_k \:7684\:672c\:5f81\:503c\:5e8f\:5217 (Content Vector) \:53ef\:4ee5\:552f\:4e00\:6807\:8bc6\:4e00\:4e2a\:6807\:51c6\:6768\:6c0f\:8868 (SYT)\:3002*)
GetJMSparse[nPart_, dDim_, k_] := Sum[GetSwapMatrixSparse[nPart, dDim, i, k], {i, 1, k - 1}];

(*\:4ece Content \:5e8f\:5217\:91cd\:6784\:6768\:6c0f\:56fe\:5f62\:72b6 Lambda*)
ReconstructShape[contents_List] := 
Module[{currentShape, r, c, val, found}, currentShape = {1};
   Do[val = contents[[k - 1]]; found = False;
    Do[If[Length[currentShape] >= r, c = currentShape[[r]] + 1;
       If[c - r == val, currentShape[[r]]++; found = True;
        Break[]]];, {r, 1, Length[currentShape]}];
    If[! found, AppendTo[currentShape, 1]];, {k, 2, Length[contents] + 1}];
   currentShape];

(* =========================================================================*)
(*\:6838\:5fc3\:903b\:8f91\:4fee\:6b63\:ff1a\:652f\:6301 WorkingPrecision*)
(* =========================================================================*)

(*\:8f85\:52a9\:51fd\:6570\:ff1a\:6839\:636e symMat \:56fa\:5b9a Seed \:5757\:7684\:57fa\:5e95*)
(*\:539f\:7406\:ff1aSchur-Weyl \:5bf9\:5076\:6027\:8868\:660e H=Sum_lam (V_lam x W_lam)\:3002*)
(*V_lam \:662f Sn \:7684\:7a7a\:95f4\:ff0cW_lam \:662f U(d) \:7684\:591a\:91cd\:6570\:7a7a\:95f4\:3002*)
(*\:5bf9\:4e8e\:7ed9\:5b9a\:7684 Lambda\:ff0c\:6211\:4eec\:9700\:8981\:5728 W_lam \:4e2d\:9009\:5b9a\:4e00\:4e2a\:53c2\:8003\:57fa\:5e95\:3002*)
(*\:8fd9\:91cc\:901a\:8fc7\:5bf9\:89d2\:5316\:4e00\:4e2a\:968f\:673a\:7684\:5168\:5c40\:5bf9\:79f0\:77e9\:9635 symMat (\:53ea\:4f5c\:7528\:5728 W_lam \:4e0a) \:6765\:552f\:4e00\:786e\:5b9a\:8fd9\:4e2a\:57fa\:5e95\:3002*)
FixSeedBasis[subBasis_, symMat_, tol_] := Module[{pMat, evals, evecs, ord},(*\:6295\:5f71 symMat \:5230\:8be5\:5b50\:7a7a\:95f4*)
pMat = subBasis . symMat . ConjugateTranspose[subBasis];
   pMat = (pMat + ConjugateTranspose[pMat])/2;
   {evals, evecs} = Eigensystem[pMat];(*Eigensystem \:4f1a\:81ea\:52a8\:7ee7\:627f pMat \:7684\:7cbe\:5ea6*)(*\:6392\:5e8f\:5e76\:89c4\:8303\:5316\:76f8\:4f4d*)
   ord = Ordering[Re[evals], All, Greater];
   evecs = evecs[[ord]];
   (*\:4f7f\:7528 tol \:5bfb\:627e\:7b2c\:4e00\:4e2a\:975e\:96f6\:5143\:7d20\:8fdb\:884c\:76f8\:4f4d\:4fee\:6b63\:ff0c\:6d88\:9664\:968f\:673a\:76f8\:4f4d\:56e0\:5b50 Exp[i*theta]*)
   evecs = Map[#*Sign[First[Select[#, Abs[#] > tol &]]] &, evecs];
   (*\:8fd4\:56de\:7269\:7406\:7a7a\:95f4\:7684\:57fa\:5411\:91cf*)evecs . subBasis];

(*\:66f4\:65b0\:540e\:7684\:4e3b\:51fd\:6570\:63a5\:53e3*)
Options[SchurTransform] = {WorkingPrecision -> MachinePrecision};
Clear[SchurTransform];
SchurTransform[nPart_Integer, dDim_Integer, opts : OptionsPattern[]] := Module[{prec, idMat}, 
  prec = OptionValue[WorkingPrecision];
  
  (* \:4e13\:95e8\:5904\:7406 nPart == 1 \:7684\:5e73\:51e1\:60c5\:51b5 *)
  If[nPart == 1,
    (* \:5bf9\:4e8e N=1\:ff0cSchur\:53d8\:6362\:5c31\:662f\:6052\:7b49\:53d8\:6362\:ff0c\:552f\:4e00\:7684\:6768\:6c0f\:8868\:662f {1} *)
    idMat = If[prec === MachinePrecision, 
      N[IdentityMatrix[dDim]], 
      N[IdentityMatrix[dDim], prec]
    ];
    Return[{idMat, ConstantArray[{1}, dDim]}];
  ];
  
  (* \:5bf9\:4e8e N >= 2 \:7684\:60c5\:51b5\:ff0c\:8c03\:7528\:5185\:90e8\:5bfb\:57fa\:51fd\:6570 *)
  FindBlockDiagonalBasisInternal[nPart, dDim, prec]
];

(* =========================================================================*)
(*\:6838\:5fc3\:7b97\:6cd5\:4fee\:6b63\:ff1a\:5f15\:5165 SVD \:5bf9\:9f50*)
(* =========================================================================*)
Clear[FindBlockDiagonalBasisInternal];
FindBlockDiagonalBasisInternal[nPart_, dDim_, wp_] :=(*FindBlockDiagonalBasisInternal[nPart,dDim,wp]=*)
Module[{jmOps, randOp, evals, evecs, contents, lambdas, symMat, uniqueLambdas, finalBasis, finalLabels, 
groupMasks, seedContent, seedIndices, seedBasis, alignedBases, queue, visited, currContent, currBasis, 
swapOp, rotated, overlap, targetIndices, targetBasisRaw, newBasis, uniqueContents, currentContents, missingContents, subB, sortedContents, tol, roundTol, u, s, v, rotationMatrix},
(*\:65b0\:589e\:5c40\:90e8\:53d8\:91cf*)(*1. \:7cbe\:5ea6\:63a7\:5236*)
If[wp === MachinePrecision, tol = 1.0*^-10; roundTol = 1.0*^-4;, tol = 10^(-wp + 5); roundTol = 10^(-wp/2);];
   Print["[Schur] Constructing Operators (d=", dDim, ", n=", nPart, ", Precision=", wp, ")..."];
   (*2. \:6784\:5efa JM \:7b97\:7b26*)
   jmOps = Table[GetJMSparse[nPart, dDim, k], {k, 2, nPart}];
   (*\:6280\:5de7\:ff1a\:4f7f\:7528\:65e0\:7406\:6570\:7cfb\:6570\:7ebf\:6027\:7ec4\:5408\:6240\:6709 JM \:7b97\:7b26\:ff0c\:53ef\:4ee5\:4e00\:6b21\:6027\:5bf9\:89d2\:5316\:533a\:5206\:6240\:6709\:4e0d\:540c\:7684 SYT*)
   randOp = Sum[N[Sqrt[k + E], wp]*jmOps[[k - 1]], {k, 2, nPart}];
(*   Print[randOp,jmOps];*)
   randOp = (randOp + ConjugateTranspose[randOp])/2;
(*   Print["[Schur] Diagonalizing JM algebra..."];*)
   {evals, evecs} = Eigensystem[randOp];
   (*\:5f3a\:529b\:6b63\:4ea4\:5316\:ff1aEigensystem \:5728\:7b80\:5e76\:65f6\:53ef\:80fd\:4e0d\:5b8c\:5168\:6b63\:4ea4\:ff0c\:5c24\:5176\:662f\:9ad8\:7cbe\:5ea6\:4e0b*)(*\:8fd9\:4e00\:6b65\:5bf9\:6d88\:9664 10^-6 \:7ea7\:522b\:7684\:8bef\:5dee\:81f3\:5173\:91cd\:8981*)
   evecs = Orthogonalize[evecs];
   (*\:8ba1\:7b97 Content\:ff1a\:5373 JM \:7b97\:7b26\:7684\:672c\:5f81\:503c\:5e8f\:5217\:ff0c\:7528\:4e8e\:552f\:4e00\:6807\:8bb0 SYT*)
   contents = Transpose[Table[Chop[Diagonal[evecs . jmOps[[k - 1]] . ConjugateTranspose[evecs]], tol], {k, 2, nPart}]];
   lambdas = ReconstructShape[Round[#]] & /@ contents;
   (*\:751f\:6210\:5bf9\:79f0\:77e9\:9635\:ff1a\:7528\:4e8e\:56fa\:5b9a\:591a\:91cd\:6570\:7a7a\:95f4 W_lam \:7684\:57fa\:5e95*)(*\:8be5\:77e9\:9635\:4e0e Sn \:5bf9\:6613\:ff0c\:56e0\:6b64\:5728 Schur \:57fa\:5e95\:4e0b\:5b83\:662f I_d_lam\otimes M_lam \:7684\:5f62\:5f0f*)
   symMat = RandomComplex[{-1 - I, 1 + I}, {dDim^nPart, dDim^nPart}, WorkingPrecision -> wp];
   symMat = (symMat + ConjugateTranspose[symMat])/2;
   (*\:6295\:5f71\:5230\:5bf9\:79f0\:5b50\:7a7a\:95f4:M->Sum_pi (P_pi M P_pi^dag)*)Do[Do[swapOp = GetSwapMatrixSparse[nPart, dDim, i, i + 1];
     symMat = (symMat + swapOp . symMat . swapOp)/2;, {i, 1, nPart - 1}], {20}];
   finalBasis = {};
   finalLabels = {};
   uniqueLambdas = DeleteDuplicates[lambdas];
   (*3. \:9010\:4e2a Lambda \:5904\:7406*)Do[indices = Flatten[Position[lambdas, lam]];
    If[Length[indices] > 0,(*\:4f7f\:7528\:9ad8\:7cbe\:5ea6 Round \:8fdb\:884c\:5206\:7ec4\:ff0c\:786e\:4fdd\:540c\:4e00 SYT \:7684\:5411\:91cf\:88ab\:5206\:5728\:4e00\:7ec4*)currentContents = Round[contents[[indices]], roundTol];
     groupMasks = GroupBy[Range[Length[indices]], currentContents[[#]] &];
     uniqueContents = Keys[groupMasks];
     (*A.\:9009\:5b9a\:79cd\:5b50 (Seed)*)(*\:5728\:8be5 Lambda \:4e0b\:9009\:4e00\:4e2a SYT \:4f5c\:4e3a\:53c2\:8003\:7cfb*)seedContent = First[Sort[uniqueContents]];
     seedIndices = indices[[groupMasks[seedContent]]];
     (*B.\:56fa\:5b9a\:79cd\:5b50\:57fa\:5e95*)(*\:5728\:79cd\:5b50\:7a7a\:95f4\:5bf9\:89d2\:5316 symMat\:ff0c\:8fd9\:4e00\:6b65\:786e\:7acb\:4e86 "\:6807\:51c6" \:7684 U(d) \:591a\:91cd\:6570\:57fa\:5e95*)seedBasis = FixSeedBasis[evecs[[seedIndices]], symMat, tol];
     alignedBases = Association[];
     alignedBases[seedContent] = seedBasis;
     visited = CreateDataStructure["HashSet"];
     visited["Insert", seedContent];
     queue = CreateDataStructure["Queue"];
     queue["Push", seedContent];
     (*C.BFS \:4f20\:64ad (Breadth-First Search)*)(*\:539f\:7406\:ff1a\:6768\:6c0f\:56fe (Young Lattice) \:662f\:8fde\:901a\:7684\:3002\:6211\:4eec\:53ef\:4ee5\:901a\:8fc7\:90bb\:4f4d\:5bf9\:6362 (k,k+1)*)
     (*\:5c06\:79cd\:5b50\:57fa\:5e95 "\:642c\:8fd0" \:5230\:5176\:4ed6\:6240\:6709 SYT \:5bf9\:5e94\:7684\:7a7a\:95f4\:3002*)(*\:5fc5\:987b\:8fd9\:6837\:505a\:624d\:80fd\:4fdd\:8bc1\:6240\:6709 block \:5185\:90e8\:7684 U(d) \:57fa\:5e95\:5b8c\:5168\:4e00\:81f4 (Phase Alignment)\:3002*)
     While[! queue["EmptyQ"], currContent = queue["Pop"];
      currBasis = alignedBases[currContent];
      Do[swapOp = GetSwapMatrixSparse[nPart, dDim, k, k + 1];
       rotated = currBasis . swapOp;
       missingContents = Select[uniqueContents, ! visited["MemberQ", #] &];
       Do[targetIndices = indices[[groupMasks[targetContent]]];
        targetBasisRaw = evecs[[targetIndices]];
        (*\:8ba1\:7b97\:91cd\:53e0\:77e9\:9635 M*)overlap = rotated . ConjugateTranspose[targetBasisRaw];
        (*\:5982\:679c\:6709\:663e\:8457\:91cd\:53e0 (\:90bb\:63a5\:7684\:6768\:6c0f\:8868)*)(*\:8fd9\:91cc\:53d6 Frobenius \:8303\:6570\:5224\:65ad\:662f\:5426\:8fde\:63a5*)If[Norm[overlap] > 0.1,(*---\:5173\:952e\:6b65\:9aa4\:ff1aOrthogonal Procrustes \:95ee\:9898---*)
        (*\:95ee\:9898\:ff1aSwap \:7b97\:7b26\:867d\:7136\:8fde\:63a5\:4e86\:4e24\:4e2a\:7a7a\:95f4\:ff0c\:4f46\:4f1a\:5f15\:5165\:975e\:5e7a\:6b63\:7cfb\:6570 (Young's Orthogonal Form \:7cfb\:6570)\:3002*)
        (*\:76ee\:6807\:ff1a\:6211\:4eec\:9700\:8981\:627e\:5230\:4e00\:4e2a\:7eaf\:5e7a\:6b63\:65cb\:8f6c R\:ff0c\:4f7f\:5f97 TargetBasis=R.RotatedBasis\:3002*)
        (*\:65b9\:6cd5\:ff1a\:5bf9\:91cd\:53e0\:77e9\:9635\:8fdb\:884c\:5947\:5f02\:503c\:5206\:89e3 (SVD)\:ff0cM=U S V^dag\:3002*)
        (*\:6700\:4f73\:65cb\:8f6c\:77e9\:9635\:4e3a R=U V^dag\:3002\:8fd9\:6837\:53ef\:4ee5\:5254\:9664\:7cfb\:6570\:7f29\:653e\:ff0c\:53ea\:4fdd\:7559\:51e0\:4f55\:5bf9\:9f50\:3002*)
        {u, s, v} = SingularValueDecomposition[overlap];
         rotationMatrix = u . ConjugateTranspose[v];
         (*\:5c06\:76ee\:6807\:7a7a\:95f4\:7684\:539f\:59cb\:57fa\:5e95\:65cb\:8f6c\:5bf9\:9f50\:5230\:5f53\:524d\:57fa\:5e95\:7684\:53c2\:7167\:7cfb*)newBasis = rotationMatrix . targetBasisRaw;
         alignedBases[targetContent] = newBasis;
         visited["Insert", targetContent];
         queue["Push", targetContent];];, {targetContent, missingContents}];, {k, 1, nPart - 1}];];
     (*D.\:6536\:96c6\:7ed3\:679c*)sortedContents = Sort[uniqueContents];
     Do[If[KeyExistsQ[alignedBases, c], subB = alignedBases[c];
        finalBasis = Join[finalBasis, subB];
        finalLabels = Join[finalLabels, ConstantArray[lam, Length[subB]]];, Print["Error: Disconnected graph component for Lambda=", lam, " Content=", c];];, {c, sortedContents}];];, {lam, uniqueLambdas}];
   {Transpose[finalBasis], finalLabels}];

(*\:5206\:6790 Lambda \:7ed3\:6784\:ff1a\:786e\:5b9a\:591a\:91cd\:6570(m)\:548c\:4e0d\:53ef\:7ea6\:7ef4\:6570(d)*)
AnalyzeLambdaStructure[labels_List] := Module[{counts, info, dIrrep, mMult}, counts = Counts[labels];
   info = Association[];
   Do[dIrrep = HookLengthDim[lam];(*S_n irrep dimension*)mMult = counts[lam]/dIrrep;(*U(d) multiplicity dimension*)(*\:83b7\:53d6\:8be5 Lambda \:5bf9\:5e94\:7684\:6240\:6709\:7d22\:5f15*)
   info[lam] = <|"d" -> dIrrep, "m" -> mMult, "Indices" -> Flatten[Position[labels, lam]]|>;, {lam, Keys[counts]}];
   info];





Clear[ReducedBlock];
ReducedBlock[mat_, U_, indices_, m_, dIrrep_] := 
  Module[{subMat, reduced},
   (* 1. \:6295\:5f71\:5e76\:65cb\:8f6c\:5230 Schur \:57fa\:5e95 *)
   (* U[[All, indices]] \:7684\:7ef4\:5ea6\:662f d^N x (m*d) *)
   (* subMat \:7684\:7ef4\:5ea6\:662f (m*d) x (m*d) *)
   subMat = ConjugateTranspose[U[[All, indices]]] . mat . U[[All, indices]];
   
   (* 2. \:5bf9 S_n \:7a7a\:95f4 (dIrrep) \:6c42\:504f\:8ff9 *)
   (* \:4f9d\:636e\:6ce8\:91ca\:ff1a\:7d22\:5f15\:7ed3\:6784\:4e3a i = (s-1)*m + u\:3002 *)
   (* \:8fd9\:610f\:5473\:7740\:77e9\:9635\:7531 dIrrep \:4e2a m*m \:7684\:5757\:6cbf\:5bf9\:89d2\:7ebf\:6392\:5217\:ff08\:4ee5\:53ca\:975e\:5bf9\:89d2\:5757\:ff09\:3002*)
   (* \:504f\:8ff9\:8fd0\:7b97 Tr_d[rho] \:7b49\:4ef7\:4e8e\:5c06\:8fd9 dIrrep \:4e2a m*m \:7684\:5bf9\:89d2\:5757\:76f8\:52a0\:3002*)
   
   reduced = Sum[
     subMat[[ 
       ((k - 1)*m + 1) ;; (k*m), 
       ((k - 1)*m + 1) ;; (k*m) 
     ]], 
     {k, 1, dIrrep}
   ];
   
   (* 3. \:5f52\:4e00\:5316 (\:9664\:4ee5 d_lambda) *)
   (* \:5bf9\:5e94\:60a8\:63d0\:4f9b\:7684\:516c\:5f0f\:ff1areduced / dIrrep *)
   reduced / dIrrep
  ];



(*S_n \:4e0d\:53ef\:7ea6\:8868\:793a\:7ef4\:5ea6 (\:94a9\:957f\:516c\:5f0f)*)
HookLengthDim[lambda_List] := Module[{n, shape, num, den}, n = Total[lambda]; shape = lambda; num = n!;
   den = Product[With[{colHeight = Length[Select[shape, # >= c &]]}, (shape[[r]] - c) + (colHeight - r) + 1], {r, 1, Length[shape]}, {c, 1, shape[[r]]}];
   num/den];



(*\:751f\:6210\:5168\:6392\:5217\:77e9\:9635\:7684\:8f85\:52a9\:51fd\:6570*)
GetAllPermutationMatrices[n_, d_] := Module[{perms, matrices}, perms = Permutations[Range[n]];
   (*\:5c06\:7f6e\:6362\:8f6c\:4e3a\:7a00\:758f\:77e9\:9635\:5217\:8868*)(*\:8fd9\:662f\:4e00\:4e2a\:7b80\:5316\:7684\:5b9e\:73b0\:ff0c\:4e3a\:4e86\:6548\:7387\:53ef\:4ee5\:7f13\:5b58*)
   Table[Module[{idxMap, newIdx}, idxMap = IntegerDigits[Range[0, d^n - 1], d, n];
     newIdx = FromDigits[#[[p]], d] & /@ idxMap;
     SparseArray[Thread[{Range[d^n], newIdx + 1}] -> 1., {d^n, d^n}]], {p, perms}]];



VerifyMultiplicityBlockConsistency[n_, d_, wp_ : MachinePrecision] := Module[{U, labels, infos, testMat, mSchur, fullBlock, subBlocks, refBlock, diffNorm, offDiagNorm, permMatrices}, Print[Style["\n=== \:7cbe\:5ea6\:9a8c\:8bc1 (n=" <> ToString[n] <> ", d=" <> ToString[d] <> ", WP=" <> ToString[wp] <> ") ===", Bold, Blue]];
   (*1. \:8ba1\:7b97\:57fa\:5e95*){U, labels} = SchurTransform[n, d, WorkingPrecision -> wp];
   infos = AnalyzeLambdaStructure[labels];
   (*2. \:751f\:6210\:7cbe\:786e\:7684 Sn \:5bf9\:79f0\:77e9\:9635 (Group Average)*)Print["[Test] Generating Exact Symmetric Matrix..."];
   testMat = RandomComplex[{-1 - I, 1 + I}, {d^n, d^n}, WorkingPrecision -> wp];
   testMat = (testMat + ConjugateTranspose[testMat])/2;
   (*\:83b7\:53d6\:6240\:6709 d^n \:7ef4\:7a7a\:95f4\:7684\:7f6e\:6362\:77e9\:9635\:5e76\:6c42\:5e73\:5747*)(*\:6ce8\:610f\:ff1an=4\:65f6\:670924\:4e2a\:77e9\:9635\:ff0c\:8ba1\:7b97\:91cf\:5f88\:5c0f\:ff1bn\:5927\:65f6\:9700\:6539\:56de\:8fed\:4ee3\:6cd5*)If[n <= 5, permMatrices = GetAllPermutationMatrices[n, d];
    testMat = Total[Map[# . testMat . Transpose[#] &, permMatrices]]/Factorial[n];,(*n\:8f83\:5927\:65f6\:56de\:9000\:5230\:8fed\:4ee3\:6295\:5f71\:ff0c\:4f46\:589e\:52a0\:8fed\:4ee3\:6b21\:6570*)Do[Do[swap = GetSwapMatrixSparse[n, d, k, k + 1];
       testMat = (testMat + swap . testMat . swap)/2;, {k, 1, n - 1}], {100}];];
   (*3. \:53d8\:6362*)mSchur = ConjugateTranspose[U] . testMat . U;
   If[wp =!= MachinePrecision, mSchur = Chop[mSchur, 10^(-wp + 5)]];
   Print[MatrixPlot@Chop@mSchur];
   (*4. \:68c0\:67e5*)Do[With[{info = infos[lam]}, m = info["m"]; dIrrep = info["d"]; indices = info["Indices"];
      fullBlock = mSchur[[indices, indices]];
      subBlocks = Partition[fullBlock, {m, m}];
      Print[Style["\nLambda: " <> ToString[lam], Bold]];
      If[dIrrep > 1, refBlock = subBlocks[[1, 1]];
       Print[MatrixPlot@Chop@fullBlock];
       (*\:68c0\:67e5\:5bf9\:89d2\:5757\:4e00\:81f4\:6027*)diffs = Table[Norm[subBlocks[[i, i]] - refBlock, "Frobenius"], {i, 2, dIrrep}];
       maxDiff = Max[diffs];
       (*\:68c0\:67e5\:975e\:5bf9\:89d2\:5757\:662f\:5426\:4e3a0*)offDiags = Flatten[Table[If[i != j, Norm[subBlocks[[i, j]], "Frobenius"], 0], {i, dIrrep}, {j, dIrrep}]];
       maxOff = Max[offDiags];
       Print["  - Max Diag Diff: ", If[maxDiff < 10^(-wp/2), Style[maxDiff, Green], Style[maxDiff, Red]]];
       Print["  - Max Off-Diag:  ", If[maxOff < 10^(-wp/2), Style[maxOff, Green], Style[maxOff, Red]]];, Print["  - (1D Irrep, trivial)"];];];, {lam, Keys[infos]}];];


(* ::Input:: *)
(*(*\:63a8\:8350\:6d4b\:8bd5\:7528\:4f8b\:ff1an=3,d=2 \:6b64\:65f6 Lambda={2,1} \:7684 d_lam=2,m_lam=2 (\:4f1a\:6709 2x2 \:7684\:5b50\:5757\:9635\:5217)*)*)
(*VerifyMultiplicityBlockConsistency[4,3,20]*)
