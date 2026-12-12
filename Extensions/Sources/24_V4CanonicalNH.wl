(* Independent Sup NH, real, t=2, G=I, N<=3. No V1/V2 affine maps.
   Orbit variables in the original input-output basis. Exact structural face,
   rational projector congruence, optional joint parity. Histories stay fixed-order.
   All solver output remains numerical; verify in Python. *)
ClearAll[Q4Perms,Q4Twirl,Q4OrbitVar,Q4HistVar,Q4Projectors,Q4Basis,Q4Cones,Q4PlainCones,Q4TrLast,Q4Tensor,Q4NHModel,Q4Solve,Q4Candidate];
Q4Perms[n_Integer] := Q4Perms[n]=Table[Table[FromDigits[IntegerDigits[k,4,n][[p]],4]+1,{k,0,4^n-1}],{p,Permutations[Range[n]]}];
Q4Twirl[a_,n_Integer] := Total[(a[[#,#]]& /@ Q4Perms[n])]/Length[Q4Perms[n]];
Q4TrLast[a_] := a[[Range[1,Length[a],2],Range[1,Length[a],2]]]+a[[Range[2,Length[a],2],Range[2,Length[a],2]]];
(* target=0: no parity restriction; +/-1: P M P = target M.
   For skew variables a self-transpose orbit is identically zero. *)
Q4OrbitVar[n_Integer,skew_,target_Integer,allowed_List] := Module[{d=4^n,pp=Q4Perms[n],sg=Q2Signs[2 n],seen,rr={},vs={},o,rev,x,good},
 seen=ConstantArray[False,{d,d}];
 Do[If[seen[[i,j]]||(TrueQ[skew]&&i==j)||(target!=0&&sg[[i]]sg[[j]]!=target),Continue[]];
  o=DeleteDuplicates[({#[[i]],#[[j]]}& /@ pp)];rev=Reverse /@ o;
  Do[seen[[a[[1]],a[[2]]]]=True,{a,Join[o,rev]}];
  If[TrueQ[skew]&&Intersection[o,rev]=!={},Continue[]];
  x=Unique["q4v$"];AppendTo[vs,x];
  If[TrueQ[skew],rr=Join[rr,Thread[o->x],Thread[rev->(-x)]],rr=Join[rr,Thread[DeleteDuplicates[Join[o,rev]]->x]]],{i,allowed},{j,Select[allowed,#>=i&]}];
 <|"M"->SparseArray[rr,{d,d}],"Vars"->vs|>];
Q4HistVar[dim_Integer,par_] := Module[{z=Q2BlockVar[dim,Q2Signs[IntegerLength[dim-1,2]],True,par]},<|"M"->z["R"],"Vars"->z["Vars"]|>];
(* Exact rational projector ranges: one representative of each irrep.
   S3 mixed copy S12=+1 only; equivalence uses commutation with BOTH generators. *)
Q4Projectors[n_Integer] := Q4Projectors[n]=Module[{id=IdentityMatrix[4^n,SparseArray],a,b,c,ps,pa},
 Switch[n,1,{id},2,a=Q3SlotSwap[2,1,2];{(id+a)/2,(id-a)/2},3,a=Q3SlotSwap[3,1,2];b=Q3SlotSwap[3,2,3];c=Q3SlotSwap[3,1,3];ps=(id+a+b+c+a.b+b.a)/6;pa=(id-a-b-c+a.b+b.a)/6;{ps,(id+a)/2-ps,pa},_,$Failed]];
Q4Basis[p_,idx_List] := Module[{rows},If[idx==={},Return[ConstantArray[0,{Length[p],0}]]];
 rows=Select[RowReduce[Transpose[Normal[p[[All,idx]]]]],!AllTrue[#,TrueQ[#==0]&]&];
 If[rows==={},ConstantArray[0,{Length[p],0}],Transpose[rows]]];
(* Build joint PSD congruences with exact rational bases. All removed physical
   coordinates must first be structural zero rows in the original joint LMI.
   For Schur=false the identity projector is used; no rank threshold. *)
Q4Cones[a_,n_Integer,supp_List,schur_,par_] := Module[{d=4^n,sg=Q2Signs[2 n],as={1,1,-1},ps,cones={},idx,bs,rows,rr,cc,b,nn},
 If[!schur&&!par,idx=Join[supp[[1]],d+supp[[2]],2 d+supp[[3]]];Return[{a[[idx,idx]]}]];
 ps=If[schur,Q4Projectors[n],{IdentityMatrix[d,SparseArray]}];
 Do[bs=Table[idx=If[par,Select[supp[[i]],sg[[#]] as[[i]]==q&],supp[[i]]];Q4Basis[p,idx],{i,3}];
   nn=Length[First[#]]& /@ bs;If[Total[nn]==0,Continue[]];
   b=ConstantArray[0,{3 d,Total[nn]}];cc=0;
   Do[If[nn[[i]]>0,rr=Range[(i-1)d+1,i d];b[[rr,Range[cc+1,cc+nn[[i]]]]]=bs[[i]];cc+=nn[[i]]],{i,3}];
   b=SparseArray[b];AppendTo[cones,SparseArray[Transpose[b].a.b]],{p,ps},{q,If[par,{1,-1},{1}]}];cones];
Q4PlainCones[a_,par_] := Module[{sg=Q2Signs[IntegerLength[Length[a]-1,2]],ix},If[!par,Return[{a}]];
 Table[ix=Flatten[Position[sg,q]];a[[ix,ix]],{q,{1,-1}}]];
Q4Tensor[w_,dw_List,n_Integer] := Module[{ww,dd},ww=Q2Kron[ConstantArray[w,n]];
 dd=Table[Total[Table[Q2Kron[ReplacePart[ConstantArray[w,n],k->z]],{k,n}]],{z,dw}];{ww,dd}];
Options[Q4NHModel]={"Reduction"->"Block","AllowN3"->False};
Q4NHModel[w_?MatrixQ,dw_List,n_Integer,side_String,OptionsPattern[]] := Catch[Module[
 {red=OptionValue["Reduction"],par,schur,face,d=4^n,wN,dN,supp,jj,all,vars={},eq={},raw={},cones={},ys={},m,add,new,s,h,b,mu,bl,cor={},v,k,i,j,pj,pr,top,xx,xx0,obj,ts,tm=AbsoluteTime[],as={1,1,-1},a,z,dat,removed,chk},
 If[!MemberQ[{1,2,3},n]||(n==3&&(!TrueQ[OptionValue["AllowN3"]]||side=!="Dual"))||!MemberQ[{"Dual","Primal"},side]||!MemberQ[{"Full","Face","Block","BlockNoFace"},red],Throw[$Failed,"Q4"]];
 If[Dimensions[w]=!={4,4}||Length[dw]!=2||!AllTrue[Prepend[dw,w],MatrixQ[#,NumericQ]&]||!AllTrue[Flatten[Prepend[dw,w]],TrueQ[Im[#]==0]&&Precision[#]===Infinity&],Throw[$Failed,"Q4"]];
 If[!AllTrue[Prepend[dw,w],Dimensions[#]==={4,4}&&#===Transpose[#]&],Throw[$Failed,"Q4"]];
 If[!AllTrue[Flatten[Join[{Q4TrLast[w]-IdentityMatrix[2]},Q4TrLast /@ dw]],TrueQ[#==0]&],Throw[$Failed,"Q4"]];
 (* Exact fixtures only. No numerical chopping or approximate parity detection. *)
 {wN,dN}=Q4Tensor[w,dw,n];all=Range[d];
 par=MemberQ[{"Block","BlockNoFace"},red];schur=par;face=side==="Dual"&&MemberQ[{"Face","Block"},red];
 If[par, a=DiagonalMatrix[{1,-1,-1,1}];If[!AllTrue[Flatten[{a.w.a-w,a.dw[[1]].a-dw[[1]],a.dw[[2]].a+dw[[2]]}],TrueQ[#==0]&],Throw[$Failed,"Q4"]]];
 jj=If[face,Select[all,TrueQ[wN[[#,#]]==0]&],{}];supp=Complement[all,jj];
 If[supp==={}||!AllTrue[Flatten[wN[[jj,All]]],TrueQ[#==0]&]||!AllTrue[Flatten[(#[[jj,jj]]& /@ dN)],TrueQ[#==0]&],Throw[$Failed,"Q4"]];
 (* Support is invariant under all slot permutations. *)
 If[!AllTrue[Q4Perms[n],Sort[#[[supp]]]===supp&],Throw[$Failed,"Q4"]];
 add[z_] := (vars=Join[vars,z["Vars"]];z["M"]);
 new[sk_,sg_,al_] := add[Q4OrbitVar[n,sk,If[par,sg,0],al]];
 bl=Table[SparseArray[{}, {d,d}],{3},{3}];
 If[side==="Dual",
  s=new[False,1,all];h=Table[If[par&&i!=j,0,Unique["q4h$"]],{i,2},{j,2}];b={Unique["q4b$"],If[par,0,Unique["q4b$"]]};mu=Unique["q4mu$"];vars=Join[vars,DeleteCases[Join[Flatten[h],b,{mu}],0]];
  bl[[1,1]]=s;bl[[2,2]]=wN;bl[[3,3]]=wN;
  pj=SparseArray[Table[{i,i}->1,{i,jj}],{d,d}];pr=IdentityMatrix[d,SparseArray]-pj;
  Do[v=If[i==1,(b[[j-1]] wN+Sum[h[[j-1,k]] dN[[k]],{k,2}])/2,SparseArray[{}, {d,d}]];
    k=new[True,as[[i]]as[[j]],supp]+pj.v.pr-pr.v.pj;
    AppendTo[cor,k];bl[[i,j]]=v+k;bl[[j,i]]=Transpose[v+k],{i,2},{j,i+1,3}];
  xx=SparseArray[ArrayFlatten[bl]];removed=Join[d+jj,2 d+jj];
  If[!AllTrue[Flatten[Normal[xx[[removed,All]]]],TrueQ[Expand[#]==0]&],Throw[$Failed,"Q4"]];
  raw={xx};cones=Q4Cones[xx,n,{all,supp,supp},schur,par];
  ys=Table[add[Q4HistVar[4^i,par]],{i,n-1}];top=2 mu IdentityMatrix[d/2,SparseArray]-Q4TrLast[s];
  Do[a=If[i==1,top,top-KroneckerProduct[ys[[i-1]],IdentityMatrix[2,SparseArray]]];AppendTo[raw,a];cones=Join[cones,Q4PlainCones[a,par]];If[i>1,top=Q4TrLast[ys[[i-1]]]],{i,n,1,-1}];
  obj=Tr[h]+2^n mu;dat=<|"s"->s,"history"->ys,"h"->h,"b"->b,"mu"->mu,"corrections"->cor|>,
  (* Primal NH in physical coordinates; fixed-order normalized histories.
     X00 = permutation average of a deterministic comb normalizer. *)
  ys=Table[add[Q4HistVar[2 4^(i-1),par]],{i,n}];eq={Tr[First[ys]]-1};
  Do[eq=Join[eq,Flatten[Normal[Q4TrLast[ys[[i]]]-KroneckerProduct[ys[[i-1]],IdentityMatrix[2]]]]],{i,2,n}];
  bl[[1,1]]=Q4Twirl[KroneckerProduct[Last[ys],IdentityMatrix[2]],n];
  Do[If[i==1&&j==1,Continue[]];z=new[False,as[[i]]as[[j]],all];bl[[i,j]]=z;bl[[j,i]]=z,{i,3},{j,i,3}];
  Do[eq=Join[eq,{Tr[wN.bl[[1,i+1]]]},Table[Tr[dN[[j]].bl[[1,i+1]]]-KroneckerDelta[i,j],{j,2}]],{i,2}];
  xx=SparseArray[ArrayFlatten[bl]];raw=Join[{xx},ys];cones=Join[Q4Cones[xx,n,{all,all,all},schur,par],Flatten[Q4PlainCones[#,par]& /@ ys,1]];
  obj=Tr[wN.(bl[[2,2]]+bl[[3,3]])];dat=<|"history"->ys,"blocks"->{bl[[1,2]],bl[[1,3]],bl[[2,2]],bl[[2,3]],bl[[3,3]]}|>];
 eq=DeleteDuplicates[Select[Expand /@ eq,!TrueQ[#==0]&]];
 If[AnyTrue[eq,NumberQ]||!DuplicateFreeQ[vars]||cones==={},Throw[$Failed,"Q4"]];
 <|"N"->n,"Side"->side,"Reduction"->red,"Vars"->vars,"Objective"->Expand[obj],"Eq"->eq,"Raw"->raw,"Cones"->cones,"Data"->dat,"SupportRankUpper"->Length[supp],"StructuralNullRows"->Length[jj],"BuildSeconds"->AbsoluteTime[]-tm|>],"Q4"];
Q4Solve[m_Association,method_:"MOSEK"] := Module[{sol,rr,raw,mn,eq,herr,val,sgn,tm=AbsoluteTime[],report,con,dat},
 (* Exact affine construction above; the solver receives machine coefficients only. *)
 con=Join[SMUOpt$PSD[SparseArray[N[Normal[#]]]]& /@ m["Cones"],(N[#]==0& /@ m["Eq"])];
 Print["Q4 solve ",{m["Side"],m["Reduction"],Length[m["Vars"]],Length /@ m["Cones"],Length[m["Eq"]]}];
 sol=SemidefiniteOptimization[N[m["Objective"]],con,m["Vars"],{"PrimalMinimumValue","PrimalMinimizerRules","DualMaximumValue"},Method->method,PerformanceGoal->"Quality"];
 If[!ListQ[sol]||Length[sol]!=3||!SMUOpt$Finite[sol[[1]]]||!ListQ[sol[[2]]]||!SMUOpt$Finite[sol[[3]]],Return[Q2Fail["Q4","SolverResultMissing"]]];
 rr=Dispatch[sol[[2]]];raw=(N[Normal[#]/.rr]& /@ m["Raw"]);If[!AllTrue[raw,MatrixQ[#,SMUOpt$Finite]&],Return[Q2Fail["Q4","IncompleteRules"]]];
 mn=Min[SMUOpt$MinEig /@ raw];herr=Max[Q2Max[#-Transpose[#]]& /@ raw];eq=Q2Max[N[m["Eq"]/.rr]];
 val=N[m["Objective"]/.rr];sgn=If[m["Side"]==="Dual",-1,1];
 dat=Map[Function[x,N[(x/.a_SparseArray:>Normal[a])/.rr]],m["Data"]];
 If[!AllTrue[Flatten[Values[dat]],SMUOpt$Finite],Return[Q2Fail["Q4","IncompleteCandidate"]]];
 <|"Status"->If[TrueQ[SMUOpt$Finite[val]&&mn>=-10^-6&&herr<=10^-9&&eq<=10^-6&&Max[Abs[val-sol[[1]]],Abs[val-sol[[3]]]]<=10^-6 Max[1,Abs[val]]],"NumericCandidate","Rejected"],"Value"->sgn val,"ReportedOpposite"->sgn sol[[3]],"Gap"->Abs[val-sol[[3]]],"MinEigenvalue"->mn,"EqualityResidual"->eq,"HermitianResidual"->herr,"Variables"->Length[m["Vars"]],"PSDDimensions"->(Length /@ m["Cones"]),"RawPSDDimensions"->(Length /@ m["Raw"]),"StructuralNullRows"->m["StructuralNullRows"],"BuildSeconds"->m["BuildSeconds"],"SolveAuditSeconds"->AbsoluteTime[]-tm,"Data"->dat,"Certified"->False|>];
Q4Candidate[m_Association,res_Association,meta_Association,path_String] := If[res["Status"]==="NumericCandidate",Export[path,Join[res["Data"],<|"n"->m["N"],"fixture"->meta,"kind"->If[m["Side"]==="Dual","sup_nh_dual","sup_nh_primal"],"numeric_value"->res["Value"]|>],"RawJSON"],$Failed];
