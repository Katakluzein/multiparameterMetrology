(* Full rank real RationalAD only. Do not assemble redundant NH cones or
   a 3d-by-3d symbolic joint matrix. Histories stay fixed-order. *)
ClearAll[Q12PhysicalDual,Q12CheckBlocks,Q12ProjectBlocks];
Options[Q12PhysicalDual]={"AllowN3"->False};
Q12PhysicalDual[w_,dw_,n_Integer,OptionsPattern[]] := Module[{d,wn,dn,vars={},add,s,h,b,mu,cors={},bl,sg={1,1,-1},k,v,ys,top,raw={}},
 Q5Require[MemberQ[{1,2,3},n]&&(n<3||TrueQ[OptionValue["AllowN3"]]),"V12 physical dual N3/N4 guard"];
 Q5Require[Q5MatQ[w,4]&&Q5PSD[w]&&Det[w]>0&&ListQ[dw]&&Length[dw]==2&&AllTrue[dw,Q5MatQ[#,4]&]&&Q5TraceLast[w]==IdentityMatrix[2]&&AllTrue[dw,Q5TraceLast[#]==ConstantArray[0,{2,2}]&],"V12 full rank fixture"];d=4^n;{wn,dn}=Q4Tensor[w,dw,n];
 add[x_] := (vars=Join[vars,x["Vars"]];x["M"]);
 s=add[Q4OrbitVar[n,False,1,Range[d]]];h=DiagonalMatrix[{Unique["q12h$"],Unique["q12h$"]}];b={Unique["q12b$"],0};mu=Unique["q12mu$"];vars=Join[vars,Diagonal[h],{First[b],mu}];
 bl=Table[SparseArray[{}, {d,d}],{3},{3}];bl[[1,1]]=s;bl[[2,2]]=wn;bl[[3,3]]=wn;
 Do[k=add[Q4OrbitVar[n,True,sg[[i]] sg[[j]],Range[d]]];AppendTo[cors,k];v=If[i==1,(b[[j-1]] wn+Sum[h[[j-1,l]] dn[[l]],{l,2}])/2,SparseArray[{}, {d,d}]];
 bl[[i,j]]=SparseArray[v+k];bl[[j,i]]=Transpose[bl[[i,j]]],{i,2},{j,i+1,3}];
 ys=Table[add[Q4HistVar[4^l,True]],{l,n-1}];top=2 mu IdentityMatrix[d/2,SparseArray]-Q4TrLast[s];
 Do[AppendTo[raw,If[l==1,top,top-KroneckerProduct[ys[[l-1]],IdentityMatrix[2,SparseArray]]]];If[l>1,top=Q4TrLast[ys[[l-1]]]],{l,n,1,-1}];
 Q5Require[DuplicateFreeQ[vars],"V12 physical duplicate variables"];
 <|"N"->n,"Vars"->vars,"Objective"->Tr[h]+2^n mu,"Eq"->{},"Data"-><|"s"->s,"history"->ys,"h"->h,"b"->b,"mu"->mu,"corrections"->cors|>,"Blocks"->bl,"HistoryRaw"->raw|>];
Q12CheckBlocks[bl_,n_] := Module[{d=4^n,p=DiagonalMatrix[Q2Signs[2 n]],as={1,1,-1},perms=Q4Perms[n]},
 And@@Flatten[Table[Dimensions[bl[[i,j]]]==={d,d}&&Q11ExactEqual[bl[[i,j]],Transpose[bl[[j,i]]]]&&Q11ExactEqual[p.bl[[i,j]].p,as[[i]] as[[j]] bl[[i,j]]]&&And@@Table[Q11ExactEqual[bl[[i,j]],bl[[i,j]][[pp,pp]]],{pp,perms}],{i,3},{j,3}]]];
Q12ProjectBlocks[bl_,g_] := With[{b=g["B"]},SparseArray[ArrayFlatten[Map[SparseArray[Transpose[b].#.b]&,bl,{2}]]]];
