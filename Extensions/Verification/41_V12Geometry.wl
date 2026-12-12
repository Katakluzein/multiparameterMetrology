(* Real rational representation geometry. Generic S3 tests need no physical N3.
   S=(12), T=(23). B is the S=+1 mixed representative, W=(I-S)T B.
   Congruence of an invariant matrix on W is three times that on B. *)
ClearAll[Q12GeometryST,Q12Geometry,Q12Rep,Q12Lift,Q12Invariant,Q12RepPSD,Q12ExpandAux];
Q12GeometryST[s0_,t0_,signs_List] := Module[{d=Length[signs],s=Normal[s0],t=Normal[t0],id,p,ps,pa,pm,b,w,g,r,sg,ix,rows={},copies,all,par,cols,rr},
 Q5Require[d>0&&AllTrue[signs,MemberQ[{1,-1},#]&],"V12 geometry dimensions/signs"];id=IdentityMatrix[d];par=DiagonalMatrix[signs];
 Q5Require[Q5MatQ[s,d]&&Q5MatQ[t,d]&&Q11ExactEqual[s.s,id]&&Q11ExactEqual[t.t,id]&&Q11ExactEqual[s.t.s,t.s.t]&&Q11ExactEqual[s.par,par.s]&&Q11ExactEqual[t.par,par.t],"V12 S3 symmetric involutions/braid/parity"];
 ps=(id+s+t+s.t.s+s.t+t.s)/6;pa=(id-s-t-s.t.s+s.t+t.s)/6;pm=(id+s)/2-ps;
 Do[p=pair[[1]];Q5Require[Q11ExactEqual[p.p,p]&&Q11ExactEqual[p,Transpose[p]],"V12 projector"];
  (* Row-reduce each parity range separately; no transpose of a d-by-zero array. *)
  cols={};Do[ix=Flatten[Position[signs,q]];If[ix=!={},rr=Select[RowReduce[Transpose[p[[All,ix]]]],!Q11Zero[#]&];cols=Join[cols,rr]],{q,{1,-1}}];
  If[cols==={},Continue[]];b=Transpose[cols];g=Transpose[b].b;Q5Require[Det[g]>0,"V12 basis rank"];r=b.Inverse[g];
  sg=Table[ix=First[Select[Range[d],b[[#,j]]!=0&]];signs[[ix]],{j,Length[g]}];
  Q5Require[Q11ExactEqual[p,b.Transpose[r]]&&Q11ExactEqual[par.b,b.DiagonalMatrix[sg]],"V12 representative projector/parity"];
  copies={<|"B"->SparseArray[b],"R"->SparseArray[r],"Weight"->1|>};
  Switch[pair[[2]],"Trivial",Q5Require[Q11ExactEqual[s.b,b]&&Q11ExactEqual[t.b,b],"V12 trivial action"],"Sign",Q5Require[Q11ExactEqual[s.b,-b]&&Q11ExactEqual[t.b,-b],"V12 sign action"],"Mixed",
   w=(id-s).t.b;Q5Require[Q11ExactEqual[s.b,b]&&Q11ExactEqual[s.w,-w]&&Q11ExactEqual[t.b,(-b+w)/2]&&Q11ExactEqual[t.w,(3 b+w)/2]&&Q11Zero[Transpose[b].w]&&Q11ExactEqual[Transpose[w].w,3 g]&&Q11ExactEqual[par.w,w.DiagonalMatrix[sg]],"V12 mixed intertwiner/action/Gram/parity"];
   AppendTo[copies,<|"B"->SparseArray[w],"R"->SparseArray[w.Inverse[3 g]],"Weight"->3|>]];
  AppendTo[rows,<|"Label"->pair[[2]],"B"->SparseArray[b],"Signs"->sg,"Dim"->Length[g],"Copies"->copies|>],{pair,{{ps,"Trivial"},{pm,"Mixed"},{pa,"Sign"}}}];
 all=Flatten[Lookup[rows,"Copies"],1];Q5Require[all=!={}&&Q11ExactEqual[Total[(#["B"].Transpose[#["R"]]& /@ all)],id]&&Total[Dimensions[#["B"]][[2]]& /@ all]==d,"V12 complete physical basis"];
 Q5Require[And@@Flatten[Table[If[i==j,Q11ExactEqual[Transpose[all[[i]]["R"]].all[[j]]["B"],IdentityMatrix[Dimensions[all[[i]]["B"]][[2]]]],Q11Zero[Transpose[all[[i]]["B"]].all[[j]]["B"]]],{i,Length[all]},{j,Length[all]}]],"V12 disjoint copies"];rows];
Options[Q12Geometry]={"AllowN3"->False};
Q12Geometry[n_Integer,OptionsPattern[]] := Module[{g},
 Q5Require[MemberQ[{1,2,3},n]&&(n<3||TrueQ[OptionValue["AllowN3"]]),"V12 N3/N4 blocked before geometry"];
 If[n<3,Map[Function[z,Join[z,<|"Copies"->{<|"B"->z["B"],"R"->z["R"],"Weight"->1|>}|>]],Q11SectorBases[n]],
 g=Q12GeometryST[Q3SlotSwap[3,1,2],Q3SlotSwap[3,2,3],Q2Signs[6]];Q5Require[Lookup[g,"Dim"]=={20,20,4},"V12 N3 representative ranks"];g]];
Q12Rep[a_,aux_Integer,g_Association] := Q11Rep[a,aux,g["B"]];
Q12Lift[reps_List,aux_Integer,geo_List] := Module[{terms={},r,d=Length[geo[[1]]["B"]]},
 Q5Require[Length[reps]==Length[geo],"V12 lift count"];
 Do[Q5Require[Dimensions[reps[[i]]]==ConstantArray[aux geo[[i]]["Dim"],2],"V12 lift dimensions"];
  Do[r=KroneckerProduct[IdentityMatrix[aux,SparseArray],copy["R"]];AppendTo[terms,copy["Weight"] r.reps[[i]].Transpose[r]],{copy,geo[[i]]["Copies"]}],{i,Length[geo]}];SparseArray[Total[terms]]];
Q12Invariant[a_,aux_Integer,d_Integer,perms_List] := Module[{ix},
 Dimensions[a]==={aux d,aux d}&&And@@Table[ix=Flatten[Table[k d+p,{k,0,aux-1}]];Q11ExactEqual[a,a[[ix,ix]]],{p,perms}]];
Q12RepPSD[a_,sg_List] := Module[{z=Normal[a],ix},
 If[!Q5MatQ[z,Length[sg]]||!Q11ExactEqual[z,DiagonalMatrix[sg].z.DiagonalMatrix[sg]],False,And@@Table[ix=Flatten[Position[sg,p]];If[ix==={},True,Q5PSD[z[[ix,ix]]]],{p,{1,-1}}]]];
Q12ExpandAux[sg_List,aux_Integer] := Module[{a={1,1,-1},p},p=Switch[aux,3,a,9,Flatten[Outer[Times,a,a]],6,Flatten[Table[a[[i]] a[[j]],{i,3},{j,i,3}]],_,$Failed];Q5Require[ListQ[p],"V12 auxiliary sign dimension"];Flatten[Outer[Times,p,sg]]];
