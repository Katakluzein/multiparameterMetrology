(* ::Package:: *)

(* ::Title:: *)
(*Basic Definitions and Random CPTP Generation*)


(* :Title:        Basic Definitions and Random CPTP Generation                                                       *)
(* :Context:      multiparameterMetrology`                                       *)
(* :File:         01_BasicDefinitions.wl                                                     *)

(* =========================================================================== *)
(*  Basic Definitions and Random CPTP Generation
  Low-level utility definitions used throughout the package.
  
    * Partial trace `PTraceTo` over the output subsystem.
    * Random Choi matrix and tangent-vector generator `rd`.
    * Conversion from amplitude operators C, dC to Choi matrices `C2Choi`.
    * Subsystem permutation `PermuteSystems`, Bloch-vector helper `blochv`.
    * Conjugation rules for symbolic helper symbols (s[i,j,"r"], etc.).
    * Differentiation rules for `Conjugate` and `Tr`.
    * Aliases `kr=KroneckerProduct`, `aj=ConjugateTranspose`, `mu`, `chn`.
    * Kraus -> Choi: `ks2choi`, `fc`.
    * Helper system labels: `asys`, `asysp`.
    * Optional alternate `MatrixPartialTrace` definition (commented).

  All function names and implementations are preserved verbatim from the
  original monolithic notebook. Only the file layout has been changed so
  that the project can be loaded as a Wolfram Language paclet / package.
*)
(* =========================================================================== *)


(* ::Section:: *)
(*Basic Definitions*)


(* ::Subsection:: *)
(*Partial Trace*)


(*\:5b9a\:4e49\:504f\:8ff9\:51fd\:6570 PTraceTo*)(*\:8f93\:5165\:7b97\:7b26 op \:7684\:7ef4\:5ea6\:662f (d*d) x (d*d)*)(*\:5047\:8bbe\:7cfb\:7edf\:987a\:5e8f\:4e3a Input (Ti)\[CircleTimes]Output (To)*)(*\:504f\:8ff9\:662f\:5bf9 To \:6c42\:8ff9\:ff0c\:7ed3\:679c\:662f\:5728 Ti \:4e0a\:7684\:7b97\:7b26*)
PTraceTo[op_,d_]:=Module[{reshaped},reshaped=ArrayReshape[op,{d,d,d,d}];
TensorContract[reshaped,{2,4}]];
d=2;
Clear[PTraceTo];
PTraceTo[op_,d_]:=TensorContract[Partition[op,{d,d}],{3,4}]
(*\:5c01\:88c5\:751f\:6210\:51fd\:6570 rd*)
Options[rd]={Seed->Automatic};


(* ::Subsection:: *)
(*Random Ensemble and derivatives \:751f\:6210\:968f\:673a\:7cfb\:7efc\:53ca\:5176\:5bfc\:6570*)


rd[d_Integer,r_Integer,OptionsPattern[]]:=Module[{seed,A,M,evals,evecs,invSqrtM,PreFactor,Cm,X,K,Kherm,Correction,dC0,Check1,Check2},(*\:8bbe\:7f6e\:968f\:673a\:79cd\:5b50*)seed=OptionValue[Seed];
If[seed=!=Automatic,SeedRandom[seed]];
(*\:6b65\:9aa4 1:\:751f\:6210\:968f\:673a CPTP \:7684 Choi \:7cfb\:7efc C*)A=RandomComplex[{-1-I,1+I},{d*d,r}];
M=PTraceTo[A . ConjugateTranspose[A],d];
(*\:8ba1\:7b97 M^{-1/2}*){evals,evecs}=Eigensystem[M];
invSqrtM=Transpose[evecs] . DiagonalMatrix[1/Sqrt[evals]] . Conjugate[evecs];
(*\:6784\:9020 C*)PreFactor=KroneckerProduct[invSqrtM,IdentityMatrix[d]];
Cm=PreFactor . A;
(*\:9a8c\:8bc1 C \:7684 CPTP \:6761\:4ef6*)Check1=PTraceTo[Cm . ConjugateTranspose[Cm],d];
(*Print["Check 1 (CPTP): ",Norm[Check1-IdentityMatrix[d]]];*)(*\:6b65\:9aa4 2:\:751f\:6210\:6ee1\:8db3\:5207\:7a7a\:95f4\:7ea6\:675f\:7684 C_dot*)X=RandomComplex[{-1-I,1+I},{d*d,r}];
K=PTraceTo[X . ConjugateTranspose[Cm],d];
Kherm=0.5 (K+ConjugateTranspose[K]);
(*\:6784\:9020 C_dot*)Correction=KroneckerProduct[Kherm,IdentityMatrix[d]] . Cm;
dC0=X-Correction;
(*\:9a8c\:8bc1 C_dot \:7684\:5207\:7a7a\:95f4\:6761\:4ef6*)Check2=PTraceTo[dC0 . ConjugateTranspose[Cm]+Cm . ConjugateTranspose[dC0],d];
(*Print["Check 2 (Tangent): ",Norm[Check2]];*)(*\:91cd\:7f6e\:968f\:673a\:79cd\:5b50\:4ee5\:907f\:514d\:5f71\:54cd\:540e\:7eed\:968f\:673a\:64cd\:4f5c\:ff08\:53ef\:9009\:ff09*)If[seed=!=Automatic,SeedRandom[]];
{Cm,dC0}];


Clear[C2Choi];
(* \:5c06\:632f\:5e45\:7b97\:7b26 C \:53ca dC \:8f6c\:6362\:4e3a Choi \:7b97\:7b26 W \:53ca dW *)
(* \:8f93\:5165: Cmat (\:77e9\:9635), dCmatList (\:77e9\:9635\:5217\:8868\:ff0c\:652f\:6301\:591a\:53c2\:6570) *)
(* \:8f93\:51fa: {W\:77e9\:9635, dW\:77e9\:9635\:5217\:8868} *)
C2Choi[Cmat_?MatrixQ, dCmatList_List] := Module[{W, dWList, cleanHerm},
    (* \:8f85\:52a9\:51fd\:6570\:ff1a\:4e25\:683c\:4fdd\:8bc1\:77e9\:9635\:7684\:5384\:7c73\:6027\:5e76\:780d\:6389\:6781\:5c0f\:6d6e\:70b9\:8bef\:5dee *)
    cleanHerm[mat_] := (mat + ConjugateTranspose[mat])/2 // Chop;
    
    (* \:8ba1\:7b97 W *)
    W = cleanHerm[Cmat . ConjugateTranspose[Cmat]];
    
    (* \:8ba1\:7b97\:591a\:53c2\:6570\:5bf9\:5e94\:7684 dW \:5217\:8868 *)
    dWList = Table[
        cleanHerm[dC . ConjugateTranspose[Cmat] + Cmat . ConjugateTranspose[dC]],
        {dC, dCmatList}
    ];
    
    {W, dWList}
];
Options[rd] = {Seed -> Automatic};

(* \:65b0\:589e\:8f93\:5165\:53c2\:6570 t_Integer: \:8868\:793a\:8981\:751f\:6210\:7684\:5bfc\:6570 dC \:7684\:6570\:91cf\:ff08\:53c2\:6570\:4e2a\:6570\:ff09\:3002
  \:8fd4\:56de\:503c: {C, dCList}\:ff0c\:5176\:4e2d dCList \:662f\:5305\:542b\:4e86 t \:4e2a dC \:77e9\:9635\:7684\:5217\:8868\:3002
*)
rd[d_Integer, r_Integer, t_Integer, OptionsPattern[]] := Module[{
    seed, A, M, evals, evecs, invSqrtM, PreFactor, Cm, dCList
},
    (* \:8bbe\:7f6e\:968f\:673a\:79cd\:5b50 *)
    seed = OptionValue[Seed];
    If[seed =!= Automatic, SeedRandom[seed]];

    (* \:6b65\:9aa4 1: \:751f\:6210\:968f\:673a CPTP \:7684 Choi \:7cfb\:7efc C *)
    A = RandomComplex[{-1 - I, 1 + I}, {d*d, r}];
    M = PTraceTo[A . ConjugateTranspose[A], d];
    
    (* \:8ba1\:7b97 M^{-1/2} *)
    {evals, evecs} = Eigensystem[M];
    invSqrtM = Transpose[evecs] . DiagonalMatrix[1/Sqrt[evals]] . Conjugate[evecs];
    
    (* \:6784\:9020 C *)
    PreFactor = KroneckerProduct[invSqrtM, IdentityMatrix[d]];
    Cm = PreFactor . A;

    (* \:6b65\:9aa4 2: \:751f\:6210 t \:4e2a\:6ee1\:8db3\:5207\:7a7a\:95f4\:7ea6\:675f\:7684 dC_i *)
    dCList = Table[
        Module[{X, K, Kherm, Correction, dC0},
            X = RandomComplex[{-1 - I, 1 + I}, {d*d, r}];
            K = PTraceTo[X . ConjugateTranspose[Cm], d];
            Kherm = 0.5 (K + ConjugateTranspose[K]);
            
            (* \:6784\:9020 C_dot *)
            Correction = KroneckerProduct[Kherm, IdentityMatrix[d]] . Cm;
            dC0 = X - Correction;
            dC0
        ],
        {t}  (* \:5faa\:73af t \:6b21\:ff0c\:751f\:6210 t \:4e2a\:5bfc\:6570 *)
    ];

    (* \:91cd\:7f6e\:968f\:673a\:79cd\:5b50\:4ee5\:907f\:514d\:5f71\:54cd\:540e\:7eed\:968f\:673a\:64cd\:4f5c *)
    If[seed =!= Automatic, SeedRandom[]];
    
    {Cm, dCList}
];


(* ==========================================*)(*1. \:7cfb\:7edf\:7f6e\:6362\:8f85\:52a9\:51fd\:6570:PermuteSystems*)(* ==========================================*)
PermuteSystems[mat_?MatrixQ,dims_List,perm_List]:=Module[{n=Length[dims],prod=Times@@dims,reshaped,permuted},reshaped=ArrayReshape[mat,Join[dims,dims]];
permuted=Transpose[reshaped,Join[perm,perm+n]];
ArrayReshape[permuted,{prod,prod}]];



blochv[r_] := Table[Tr[PauliMatrix[i] . r], {i, 3}] // Re


Conjugate[s[i_,j_,"r"]]^:=s[i,j,"r"]
Conjugate[s[i_,j_,"i"]]^:=s[i,j,"i"]


simConj[x_]:=(x//.{Abs[m_]^2:>Conjugate[m]m,Conjugate[m_+y_]:>Conjugate[m]+Conjugate[y],Conjugate[m_ y_]:>Conjugate[m] Conjugate[y]})/.Conjugate[k_]:>Simplify[Conjugate[k]]


timeinital=SessionTime[];


$Assumptions=(a[1]|omg|t|\[Theta]|\[Theta]1|\[Theta]2|\[Theta]3|\[Phi]1|\[Phi]2|\[Phi]3|\[Omega]|t|Sqrt[1-E^\[CapitalGamma]]|Sqrt[1+E^\[CapitalGamma]]|Subscript[x, 1]|Subscript[x, 2]|Subscript[x, 3]|E^ \[CapitalGamma])\[Element]Reals&&E^\[CapitalGamma]<1&&\[CapitalGamma]<0&&\[CapitalGamma]\[Element]Reals&&0<q<1/4&&0<u<1&&2/3>\[Gamma]>0;


excluded="ExcludedFunctions"/.
("DifferentiationOptions"/.SystemOptions["DifferentiationOptions"]);
newExcluded=Union[excluded,{Tr,Conjugate}];
SetSystemOptions["DifferentiationOptions"->"ExcludedFunctions"->newExcluded];


(*\:5b9a\:4e49Conjugate\:7684\:5bfc\:6570\:89c4\:5219*)
Unprotect[Conjugate];
Conjugate/:D[Conjugate[f_],x__]:=Conjugate[D[f,x]];
Protect[Conjugate];


Unprotect[Tr];
Tr/:D[Tr[f_],x__]:=Tr[D[f,x]]
Protect[Tr];


kr=KroneckerProduct;aj=ConjugateTranspose;


mu[i_,j_,d_]:=SparseArray[{i,j}->1,{d,d}];


ks2choi[Ks_]:=Module[{vecs},vecs=Flatten/@Transpose/@Ks;Sum[kr[vecs[[i]],aj[vecs[[i]]]],{i,Length[vecs]}]](*\:6211\:4f7f\:7528\:7684\:60ef\:4f8b\:662f I otimes E\:ff0c\:6240\:4ee5\:540e\:9762\:5f88\:591a\:7cfb\:7edf\:90fd\:662fioio\:7684\:987a\:5e8f*)
(*ks2choi[Ks_]:=Module[{d,\[Epsilon]},\[Epsilon]=chn@@Ks;d=Length[Ks[[1]]];Sum[kr[mu[i,j,d],\[Epsilon][mu[i,j,d]]],{i,d},{j,d}]]//Normal*)



chn[krs__]:=Sum[{krs}[[i]] . # . aj[{krs}[[i]]],{i,Length[{krs}]}]&(*\:4fe1\:9053*)


lightsimConj[x_]:=(x//.{Conjugate[m_+y_]:>Conjugate[m]+Conjugate[y],Conjugate[m_ y_]:>Conjugate[m] Conjugate[y]})


fc[Ks_]:=ks2choi[Ks];


SetAttributes[tonum,Listable]
tonum[x_]:=If[MemberQ[x,e,\[Infinity]],10^(x/.e->0)  D[x,e],x]


asys[qn_]:=Table[T["i",i],{i,qn}]~Join~Table[T["o",i],{i,qn}];
asysp[qn_]:=Table[{T["i",i],T["o",i]},{i,qn}]//Flatten


(* ::Text:: *)
(*\:5982\:679cResourceFunction\:4e0d\:53ef\:7528\:5c31\:8c03\:7528\:4e0b\:9762\:7684\:5b9a\:4e49*)
(*If ResourcesFunction is not available, use the definitions below.*)


(* ::Input:: *)
(*ClearAll[MatrixPartialTrace]*)
(*SyntaxInformation[MatrixPartialTrace] = {"ArgumentsPattern" -> {_, _, __}};*)
(*Options[MatrixPartialTrace]={Method->Automatic,"Verbose"->False};*)
(*(*Attributes[MatrixPartialTrace]={};*)*)
(*MatrixPartialTrace::usage="Compute a partial trace of a matrix.";*)
(*MatrixPartialTrace::notmat="The first argument '``' has to be a square matrix.";*)
(*MatrixPartialTrace::invmeth="Invalid value '``' of the Method option.";*)
(*MatrixPartialTrace::invdim="The third argument '``' must be a positive integer or a list of positive integers.";*)
(*MatrixPartialTrace::invdimint="The value of the third argument '``', representing the input dimension, is not consistent with the dimensions '``' of the matrix in the first argument.";*)
(*MatrixPartialTrace::incdim="The product '``' of subspace dimensions '``' in the third argument must be equal to the row/column dimension '``' of the matrix in the first argument.";*)
(*MatrixPartialTrace::invidx="The second argument '``' must be a nonzero integer or a list of nonzero integers or tokens such as All, Except or Span.";*)
(*MatrixPartialTrace::largeidx="The individual indices '``' in the second argument cannot exceed the total number '``' of subspace dimensions given in the third argument.";*)
(*MatrixPartialTrace::repidx="The indices '``' in the second argument cannot repeat.";*)
(*MatrixPartialTrace::invspan="Invalid Span specification '``' in the second argument.";*)
(*MatrixPartialTrace::invexc="Invalid Except specification '``' in the second argument.";*)
(*preprocessArguments[mat_,idx_,dims_]:=Module[{lmat=mat,lidx=idx,ldims=dims,matdims,subnum},*)
(**)
(*(* --- preprocess mat --- *)*)
(**)
(*(*if mat is not a matrix and/or is not a square matrix, throw an error*)*)
(*If[(!MatrixQ[lmat])||Unequal@@(matdims=Dimensions[lmat]),*)
(*ResourceFunction["ResourceFunctionMessage"][MatrixPartialTrace::notmat,Shallow[lmat]];Return[$Failed]*)
(*];*)
(**)
(*(* --- preprocess dims --- *)*)
(**)
(*(*if dims is an (unevaluated) symbol, throw an error*)*)
(*If[Head[ldims]==Symbol,*)
(*ResourceFunction["ResourceFunctionMessage"][MatrixPartialTrace::invdim,ldims];Return[$Failed]*)
(*];*)
(**)
(*(*if dims is a positive integer, try to create a list of subdimensions; it the resulting list is not valid, throw an error*)*)
(*If[IntegerQ[ldims],*)
(*If[Positive[ldims],*)
(*subnum=Log[ldims,First[matdims]];*)
(*If[!IntegerQ[subnum],*)
(*ResourceFunction["ResourceFunctionMessage"][MatrixPartialTrace::invdimint,ldims,matdims];Return[$Failed];,*)
(*ldims=Table[ldims,subnum];*)
(*],*)
(*ResourceFunction["ResourceFunctionMessage"][MatrixPartialTrace::invdim,ldims];Return[$Failed];*)
(*];*)
(*];*)
(**)
(*(*if dims is a list of positive integers (or the preprocessing above turned it into one), check whether the product of subdimensions gives the dimension of the input matrix and if not, throw an error; if dims is not a list of positive integers, throw an error*)*)
(*If[Head[ldims]==List&&TrueQ@AllTrue[ldims,IntegerQ[#]&&Positive[#]&],*)
(*If[Times@@ldims!=First[matdims],*)
(*ResourceFunction["ResourceFunctionMessage"][MatrixPartialTrace::incdim,Times@@ldims,ldims,First@matdims];Return[$Failed];,*)
(*subnum=Length[ldims];*)
(*];*)
(*,ResourceFunction["ResourceFunctionMessage"][MatrixPartialTrace::invdim,ldims];Return[$Failed];*)
(*];*)
(**)
(*(* --- preprocess idx --- *)*)
(**)
(*(*if idx is token All, expand it into an explicit list*)*)
(*If[lidx===All,lidx=Range[subnum]];*)
(**)
(*(*if idx is an integer, turn it into a list*)*)
(*If[IntegerQ[lidx],lidx={lidx}];*)
(**)
(*(*if idx is token Except, convert it into a list; if the resulting list is not valid, throw an error*)*)
(*If[Head[lidx]===Except,*)
(*lidx=List@@lidx;*)
(*If[MatchQ[lidx,{_Integer}|{{__Integer}}],*)
(*lidx=Select[Flatten[lidx],Abs[#]<=subnum&];*)
(*lidx=Complement[Range[subnum],Mod[lidx,subnum+1]];*)
(*,ResourceFunction["ResourceFunctionMessage"][MatrixPartialTrace::invexc,lidx];Return[$Failed];*)
(*];*)
(*];*)
(**)
(*(*if idx is token Span, convert it into a list; if the resulting list is not valid, throw an error*)*)
(*If[Head[lidx]===Span,*)
(*lidx=List@@lidx;*)
(*lidx=Quiet@Check[Range@@lidx,$Failed];*)
(*If[lidx===$Failed,ResourceFunction["ResourceFunctionMessage"][MatrixPartialTrace::invspan,lidx];Return[$Failed]];*)
(*];*)
(**)
(*(*if idx is not a list or the preprocessing above hasn't turned it into one, throw an error; otherwise do further preprocessing*)*)
(*If[Head[lidx]===List,*)
(**)
(*(*if idx is not empty and contains only nonzero integers, do further preprocessing; otherwise throw an error*)*)
(*If[lidx!={},*)
(*If[TrueQ@AllTrue[lidx,IntegerQ[#]&&(#!=0)&],*)
(**)
(*(*if idx contains integers that are out of range (both in positive and negative direction), throw an error; otherwise turn negative integers/indices into positive ones in range {1,...,number of subspaces} and sort them *)*)
(*If[!AllTrue[lidx,(Abs[#]<=subnum)&],*)
(*ResourceFunction["ResourceFunctionMessage"][MatrixPartialTrace::largeidx,lidx,subnum];Return[$Failed]*)
(*];*)
(*lidx=Sort@Mod[lidx,subnum+1];*)
(**)
(*(*if some indices in idx repeat, throw an error*)*)
(*If[!DuplicateFreeQ[lidx],*)
(*ResourceFunction["ResourceFunctionMessage"][MatrixPartialTrace::repidx,lidx];Return[$Failed]*)
(*];*)
(*,ResourceFunction["ResourceFunctionMessage"][MatrixPartialTrace::invidx,lidx];Return[$Failed]*)
(*]];*)
(*,*)
(*ResourceFunction["ResourceFunctionMessage"][MatrixPartialTrace::invidx,lidx];Return[$Failed]*)
(*];*)
(**)
(*(* --- return preprocessed arguments --- *)*)
(**)
(*{lmat,lidx,ldims,matdims,subnum}*)
(*]*)
(*ptraceSum[mat_,idx_,dims_]:=Module[{aux,lmat=mat,ldims=dims,pre,d,post},*)
(**)
(*(*partial trace over individual subsystems*)*)
(*Do[*)
(*(*for a given subsystem determine the dimension etc.*)*)
(*pre=Times@@ldims[[;;subidx-1]];*)
(*d=ldims[[subidx]];*)
(*post=Times@@ldims[[subidx+1;;]];*)
(**)
(*(*the resulting matrix is computed block-wise,*)
(*each block is a sum of appropriate blocks of the original matrix*)*)
(*aux=Table[*)
(*Sum[*)
(*lmat[[*)
(*post (d(is-1)+k-1)+1;;post(d(is-1)+k),*)
(*post (d(js-1)+k-1)+1;; post(d(js-1)+k)*)
(*]]*)
(*,{k,d}]*)
(*,{is,pre},{js,pre}*)
(*];*)
(**)
(*(*from block representation into 2D matrix representation*)*)
(*lmat=ArrayFlatten[aux];*)
(**)
(*(*drop the dimension over which we just traced over as a preparation for the next step*)*)
(*ldims=Drop[ldims,{subidx}];*)
(**)
(*,{subidx,Reverse[idx]}*)
(*];*)
(**)
(*lmat*)
(*]*)
(*ptraceTensor[mat_,idx_,dims_]:=Module[{lmat=mat,lidx=idx,resdim},*)
(**)
(*(*from 2D matrix representation into high.-dim. tensor representation*)*)
(*lmat=ArrayReshape[lmat,Flatten[{dims,dims}]];*)
(**)
(*(*the actual partial trace*)*)
(*lidx=Transpose[{idx,idx+Length[dims]}];*)
(*lmat=TensorContract[lmat,lidx];*)
(**)
(*(*in the special case, when partial trace is an actual trace that returns a number, turn the number into 2D array*)*)
(*If[Length[idx]==Length[dims],lmat=If[Head[mat]===SparseArray,SparseArray[{{lmat}}],{{lmat}}]];*)
(**)
(*(*from high.-dim. representation back into the 2D matrix representation*)*)
(*resdim=(Times@@dims)/(Times@@dims[[idx]]);*)
(*lmat=ArrayReshape[lmat,{resdim,resdim}];*)
(**)
(*(*return result*)*)
(*lmat*)
(*]*)
(*MatrixPartialTrace[mat_,idx_,dims_,OptionsPattern[]]:=Module[{method=OptionValue[Method],verbose=OptionValue["Verbose"],fun,lmat=mat,lidx=idx,ldims=dims,matdims,subnum,args},*)
(*(**)
(*inputs:*)
(* mat - input matrix; must be a square matrix*)
(*idx - an integer or a list of integers that index subspaces to be traced over; also tokens All, Except, and Span are allowed*)
(*dims - dimensions of individual subspaces entered either as a list or as a single integer; in the latter case all subspaces are assumed to have the same dimension and their number is deduced from the matrix mat dimensions;*)
(**)
(*outputs:*)
(* a square matrix that is equal to the partial trace of the input matrix;*)
(**)
(*options:*)
(* Method - possible choices: "TensorContract", "Sum", Automatic; "TensorContract" uses TensorContract internally and is fast for numerical matrices; "Sum" uses Sum internally and is fast for symbolic matrices, Automatic chooses "TensorContract" when the input matric is numerical and "Sum" when it is symbolic;*)
(*"Verbose" - possible choices: True, False; If True, then the summary of preprocessed input parameters is printed (together with the result);*)
(**)*)
(**)
(*(* --- preprocess arguments --- *)*)
(**)
(*args=preprocessArguments[mat,idx,dims];*)
(*If[args===$Failed,Return[$Failed],{lmat,lidx,ldims,matdims,subnum}=args];*)
(**)
(*(* --- preprocess options --- *)*)
(**)
(*(*choose a particular method*)*)
(*method=If[method===Automatic,*)
(*If[MatrixQ[lmat,NumberQ],"TensorContract","Sum"],*)
(*method];*)
(**)
(*(*if "Verbose" is true, print the summary of input parameters*)*)
(*If[verbose,Print[Grid[*)
(*{{Style["Summary of input parameters",Bold],SpanFromLeft},*)
(*{"matrix dimensions",matdims},*)
(*{"numeric matrix",MatrixQ[lmat,NumberQ]},*)
(*{"method",Which[lidx=={},None,lidx==Range[subnum],"Tr",True,method]},*)
(*{"number of subspaces",subnum},*)
(*{"subspace dimensions",ldims},*)
(*{"subspace indices",lidx}},*)
(*Frame->All*)
(*]]];*)
(**)
(*(* --- choose the actual function and apply it --- *)*)
(**)
(*(*when no tracing is necessary, return the input matrix*)*)
(*If[lidx=={},Return[lmat]];*)
(**)
(*(*when tracing over all subspaces, skip successive partial tracing and apply instead directly Tr*)*)
(*If[lidx==Range[subnum],Return[If[Head[mat]===SparseArray,SparseArray,Identity]@{{Tr[lmat]}}]];*)
(**)
(*(*in all other cases, choose one of the two low-level functions and apply it*)*)
(*fun=Switch[method,*)
(*"TensorContract",ptraceTensor,*)
(*"Sum",ptraceSum,*)
(*_,ResourceFunction["ResourceFunctionMessage"][MatrixPartialTrace::invmeth,method];Return[$Failed]*)
(*];*)
(*fun[lmat,lidx,ldims]*)
(*]*)
