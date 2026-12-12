(* Exact affine normalization before conversion to machine coefficients.
   Never average a genuinely asymmetric input. N<=2 caller guards remain. *)
ClearAll[Q11Zero,Q11ExactEqual,Q11AffineAudit,Q11Cone,Q11Prepared,Q11Constraint,Q11NHSolve];
Q11Zero[a_] := AllTrue[Flatten[Normal[a]],TrueQ[Expand[#]===0]&];
Q11ExactEqual[a_,b_] := Dimensions[a]===Dimensions[b]&&Q11Zero[Normal[a]-Normal[b]];
Q11AffineAudit[entries_List,vars_List] := Module[{ca,local},
 local=Intersection[vars,DeleteDuplicates[Cases[entries,_Symbol,Infinity]]];
 ca=If[local==={}, {SparseArray[entries]}, Quiet[Check[CoefficientArrays[entries,local],$Failed]]];
 Q5Require[ListQ[ca]&&1<=Length[ca]<=2,"V11 non-affine input"];
 Q5Require[AllTrue[ca,Function[z,AllTrue[Last /@ Most[ArrayRules[SparseArray[z]]],Q5RatQ]&&Q5RatQ[Last[Last[ArrayRules[SparseArray[z]]]]]]],"V11 nonrational or undeclared coefficient"];
 Total[(Length[ArrayRules[SparseArray[#]]]-1)& /@ ca]];
Q11Cone[a_,vars_List,mar_:0] := Module[{raw=Normal[a],d,ex,num,rr,nz,sk,cf},
 d=Length[raw];Q5Require[d>0&&Dimensions[raw]==={d,d}&&Q5RatQ[mar],"V11 cone dimensions/margin"];
 (* Expand exactly before N. E.g. (x+y)/3 and x/3+y/3 must not be
    rounded as different affine expressions. Reject nonzero skew, even 1e-20. *)
 ex=Map[Expand,raw,{2}];sk=Count[Flatten[MapThread[SameQ,{Flatten[raw],Flatten[Transpose[raw]]}]],False];
 Q5Require[TrueQ[ex===Transpose[ex]],"V11 nonzero exact skew or noncanonical affine symmetry"];
 ex=Map[Expand,ex-mar IdentityMatrix[d],{2}];cf=Q11AffineAudit[Flatten[ex],vars];
 (* A single upper-triangular expression is converted once, then mirrored. *)
 num=ConstantArray[0,{d,d}];Do[num[[i,j]]=If[ex[[i,j]]===0,0,N[ex[[i,j]]]];num[[j,i]]=num[[i,j]],{i,d},{j,i,d}];
 Q5Require[num===Transpose[num],"V11 machine coefficient symmetry"];
 rr=Most[ArrayRules[SparseArray[num]]];nz=Length[rr];
 Q5Require[Normal[SparseArray[rr,{d,d}]]===num,"V11 sparse/dense representation changed entries"];
 <|"Matrix"->SparseArray[rr,{d,d}],"Dense"->num,"Exact"->SparseArray[ex],"Audit"-><|"Dim"->d,"RawStructuralSkewEntries"->sk,"ExactSymmetric"->True,"MachineSymmetric"->True,"AffineCoefficients"->cf,"StoredEntries"->nz|>|>];
Q11Prepared[m_Association,mar_:0] := Catch[Module[{cs={},z},
 Q5Require[MemberQ[{1,2},Lookup[m,"N",0]]&&ListQ[m["Vars"]]&&DuplicateFreeQ[m["Vars"]],"V11 N<=2 affine model guard"];
 Q11AffineAudit[Prepend[m["Eq"],m["Objective"]],m["Vars"]];
 Do[z=Catch[Q11Cone[m["Cones"][[i]],m["Vars"],mar],"Q5Cert"];
  If[!AssociationQ[z]||!KeyExistsQ[z,"Matrix"],Throw[<|"Status"->"Rejected","ConeIndex"->i,"Dimension"->Length[m["Cones"][[i]]],"Reason"->If[AssociationQ[z],Lookup[z,"Reason","Unknown"],"UnexpectedResult"]|>,"Q5Cert"]];AppendTo[cs,z],{i,Length[m["Cones"]]}];
 <|"Status"->"Prepared","Cones"->cs,"Audit"->Lookup[cs,"Audit"],"Objective"->N[Expand[m["Objective"]]],"Eq"->(N[Expand[#]]& /@ m["Eq"])|>],"Q5Cert"];
Q11Constraint[c_,mode_] := VectorGreaterEqual[{If[mode==="Dense",c["Dense"],c["Matrix"]],0},{"SemidefiniteCone",Length[c["Dense"]]}];
Q11NHSolve[m_Association,prep_Association,mode_:"Sparse",method_:"MOSEK",tol_:Automatic] := Module[{sol,rr,raw,mn,eq,herr,val,sgn,tm=AbsoluteTime[],report,con,dat,sc,sm,mar=m["Margin"]},
 If[!MemberQ[{1,2},Lookup[m,"N",0]]||method=!="MOSEK",Return[$Failed]];
 (* Exact affine construction above; the solver receives machine coefficients only. *)
 If[Lookup[prep,"Status",None]=!="Prepared"||!MemberQ[{"Sparse","Dense"},mode],Return[Q2Fail["Q11","AffinePreparationFailed"]]];
 con=Join[Q11Constraint[#,mode]& /@ prep["Cones"],(#==0& /@ prep["Eq"])];
 Print["Q11 solve ",{m["Side"],m["Reduction"],Length[m["Vars"]],Length /@ m["Cones"],Length[m["Eq"]]}];
 sol=SemidefiniteOptimization[prep["Objective"],con,m["Vars"],{"PrimalMinimumValue","PrimalMinimizerRules","DualMaximumValue"},Method->method,PerformanceGoal->"Quality",Tolerance->tol];
 If[!ListQ[sol]||Length[sol]!=3||!SMUOpt$Finite[sol[[1]]]||!ListQ[sol[[2]]]||!SMUOpt$Finite[sol[[3]]],Return[Q2Fail["Q4","SolverResultMissing"]]];
 rr=Dispatch[sol[[2]]];
 (* Only the post-solve numeric audit assembles a full physical matrix. *)
 raw=Prepend[(N[Normal[#]/.rr]& /@ m["HistoryRaw"]),ArrayFlatten[Map[Function[x,N[Normal[x]/.rr]],m["JointBlocks"],{2}]]];If[!AllTrue[raw,MatrixQ[#,SMUOpt$Finite]&],Return[Q2Fail["Q4","IncompleteRules"]]];
 mn=Min[SMUOpt$MinEig /@ raw];herr=Max[Q2Max[#-Transpose[#]]& /@ raw];eq=Q2Max[N[m["Eq"]/.rr]];
 sc=N[Normal[#]/.rr]& /@ m["Cones"];If[!AllTrue[sc,MatrixQ[#,SMUOpt$Finite]&],Return[Q2Fail["Q5","ScaledRulesMissing"]]];sm=Min[SMUOpt$MinEig /@ sc];
 val=N[m["Objective"]/.rr];sgn=If[m["Side"]==="Dual",-1,1];
 dat=Map[Function[x,N[(x/.a_SparseArray:>Normal[a])/.rr]],m["Data"]];
 If[!AllTrue[Flatten[Values[dat]],SMUOpt$Finite],Return[Q2Fail["Q4","IncompleteCandidate"]]];
 If[TrueQ[m["Saturated"]],eq=Max[eq,Q2Max[Q4TrLast[First[dat["history"]]]]]];
 <|"Status"->If[TrueQ[SMUOpt$Finite[val]&&mn>=-10^-6&&sm-N[mar]>=-10^-6&&herr<=10^-9&&eq<=10^-6&&Max[Abs[val-sol[[1]]],Abs[val-sol[[3]]]]<=10^-6 Max[1,Abs[val]]],"NumericCandidate","Rejected"],"Value"->sgn val,"ReportedOpposite"->sgn sol[[3]],"Gap"->Abs[val-sol[[3]]],"MinEigenvalue"->mn,"EqualityResidual"->eq,"HermitianResidual"->herr,"Variables"->Length[m["Vars"]],"PSDDimensions"->(Length /@ m["Cones"]),"RawPSDDimensions"->m["PhysicalPSDDims"],"StructuralNullRows"->m["StructuralNullRows"],"BuildSeconds"->m["BuildSeconds"],"SolveAuditSeconds"->AbsoluteTime[]-tm,"Data"->dat,"Certified"->False,"AffineMode"->mode,"ScaledMinEigenvalue"->sm,"MarginResidual"->sm-N[mar],"RequestedTolerance"->If[tol===Automatic,"Automatic",N[tol]],"Margin"->N[mar],"Whiten"->m["Whiten"],"EliminatedRank"->m["EliminatedRank"]|>];
