(* V2 representation, qubit, N<=3 full contexts; direct block prototype N<=4.
   Full context retains every original variable. Symmetry is a separate mask;
   full-model residual checks do not use that mask. No changes to 01--18. *)
ClearAll[Q2Zero,Q2Max,Q2Fail,Q2Kron,Q2Signs,Q2Detect,Q2Rows,Q2Mode,Q2TensorBlocks,
 Q2Adapt,Q2Herm,Q2Prepare,Q2Affine,Q2Inventory,Q2OrbitSigns];
Q2Zero[x_] := AllTrue[Flatten[Normal[x]],Function[z,NumberQ[z]&&TrueQ[Rationalize[z,0]===0]]];
Q2Max[x_] := Max[Prepend[Abs[Flatten[Normal[x]]],0]];
Q2Fail[stage_,why_,detail_:<||>] := Join[detail,<|"Status"->"Rejected","Stage"->stage,"Reason"->why,"Certified"->False|>];
Q2Kron[x_List] := If[Length[x]==1,First[x],KroneckerProduct@@x];
Q2Signs[k_Integer?Positive] := Table[(-1)^DigitCount[j,2,1],{j,0,2^k-1}];
(* Strict input gate, no tolerance to silently change a local channel model.
   This recognizes the supplied basis only, not all possible antiunitaries. *)
Q2Detect[w_,dw_List,g_] := Module[{p=DiagonalMatrix[{1,-1,-1,1}],r,t=Length[dw],real,par,tp},
 real=Q2Zero[Im[w]]&&AllTrue[dw,Q2Zero[Im[#]]&]&&Q2Zero[Im[g]];
 r=Table[Which[Q2Zero[p.d.p-d],1,Q2Zero[p.d.p+d],-1,True,0],{d,dw}];
 par=real&&Q2Zero[p.w.p-w]&&FreeQ[r,0]&&Q2Zero[DiagonalMatrix[r].g.DiagonalMatrix[r]-g];
 tp=Q2Max[SMUOpt$TraceLast[w,2]-IdentityMatrix[2]];
 <|"RealEligible"->real,"ParityEligible"->par,"ParameterSigns"->r,
   "TPResidual"->tp,"DerivativeTPResidual"->Max[Q2Max[SMUOpt$TraceLast[#,2]]& /@ dw],
   "Basis"->"Input-output, Z tensor Z","Certified"->False|>];
(* Apply one local factor to an isometry column batch without allocating a
   4^N x 4^N channel matrix. Gather rows in fixed rest-digit order. *)
Q2Rows[n_Integer,k_Integer,q_Integer] := Module[{others=Delete[Range[n],k],digs},
 Table[digs=ConstantArray[0,n];digs=ReplacePart[digs,Thread[others->rest]];
   Table[FromDigits[ReplacePart[digs,k->a],q]+1,{a,0,q-1}],{rest,Tuples[Range[0,q-1],n-1]}]];
Q2Mode[v_,a_,rows_List] := Module[{out=ConstantArray[0,Dimensions[v]]},
 Do[out[[rr,All]]=a.v[[rr,All]],{rr,rows}];out];
Q2TensorBlocks[w_,dw_List,n_Integer,u_,infos_Association] := Module[
 {q=Length[w],rows,keys=Keys[infos],out=<||>,v,x,dx,new,ws,ds,inf,m,rr},
 rows=Table[Q2Rows[n,k,q],{k,n}];
 Do[inf=infos[l];m=inf["m"];ws=ConstantArray[0,{m,m}];ds=ConstantArray[0,{Length[dw],m,m}];
  Do[v=Normal[u[[All,inf["Indices"][[((s-1)m+1);;(s m)]]]]];x=v;dx=ConstantArray[0,Prepend[Dimensions[v],Length[dw]]];
   Do[new=Table[Q2Mode[dx[[j]],w,rows[[k]]]+Q2Mode[x,dw[[j]],rows[[k]]],{j,Length[dw]}];
      x=Q2Mode[x,w,rows[[k]]];dx=new,{k,n}];
   ws+=ConjugateTranspose[v].x;ds+=Table[ConjugateTranspose[v].dx[[j]],{j,Length[dw]}],{s,inf["d"]}];
  out[l]=<|"W"->SMUOpt$HermPart[ws/inf["d"]],"dW"->(SMUOpt$HermPart[#/inf["d"]]& /@ ds)|>,{l,keys}];out];

(* V3: deterministic, real, parity-compatible Schur basis for qubit slots.
   The rational projectors below have mutually orthogonal ranges. For N=3,
   S12=+1 mixed copy is transported to S12=-1 using S23. Same copy ordering
   in all blocks; no random complex rotation. Exact Gram-Schmidt before N[]. *)
ClearAll[Q3SlotSwap,Q3ProjectorBasis,Q3RealSchur,Q3SchurGate,Q3LevelValid,Q3ContextValid];
Q3SlotSwap[n_Integer,i_Integer,j_Integer] := Module[{d=4^n,dig,perm},
 perm=Table[dig=IntegerDigits[k,4,n];dig[[{i,j}]]=dig[[{j,i}]];FromDigits[dig,4]+1,{k,0,d-1}];
 SparseArray[Table[{perm[[k]],k}->1,{k,d}],{d,d}]];
Q3ProjectorBasis[p_?MatrixQ] := Module[{bs={},v,nn},
 Do[v=Normal[p[[All,k]]];Do[v=v-(b.v)/(b.b) b,{b,bs}];nn=v.v;
   If[!TrueQ[nn===0],AppendTo[bs,v]],{k,Length[p]}];
 If[bs==={},ConstantArray[0,{Length[p],0}],Transpose[(#/Sqrt[#.#]& /@ bs)]]];
Q3RealSchur[n_Integer,wp_:MachinePrecision] /; 1<=n<=3 := Module[
 {d=4^n,id,a,b,c,ps,pa,pm,vp,vm,parts,labels,uu,inf},
 id=IdentityMatrix[d,SparseArray];
 Switch[n,1,parts={Normal[id]};labels={{1}},
  2,a=Q3SlotSwap[2,1,2];parts=Q3ProjectorBasis /@ {(id+a)/2,(id-a)/2};labels={{2},{1,1}},
  3,a=Q3SlotSwap[3,1,2];b=Q3SlotSwap[3,2,3];c=Q3SlotSwap[3,1,3];
   ps=(id+a+b+c+a.b+b.a)/6;pa=(id-a-b-c+a.b+b.a)/6;pm=(id+a)/2-ps;
   vp=Q3ProjectorBasis[pm];vm=(2/Sqrt[3]) ((id-a)/2).b.vp;
   parts={Q3ProjectorBasis[ps],Join[vp,vm,2],Q3ProjectorBasis[pa]};labels={{3},{2,1},{1,1,1}}];
 uu=If[Length[parts]==1,First[parts],Apply[Join,Append[parts,2]]];inf=AnalyzeLambdaStructure[Flatten[MapThread[ConstantArray[#1,Dimensions[#2][[2]]]&,{labels,parts}],1]];
 If[Dimensions[uu]=!={d,d},Return[$Failed]];
 uu=If[wp===MachinePrecision,N[uu],N[uu,wp]];
 If[!Q3SchurGate[uu,inf,n],Return[$Failed]];
 <|"U"->uu,"infos"->inf|>];
(* Explicit adjacent-generator check on the entire basis, not only W. *)
Q3SchurGate[u_,inf_Association,n_Integer] := Catch[Module[{d=Length[u],a,rr,idx,m},
 Do[a=ConstantArray[0,{d,d}];Do[m=inf[l]["m"];idx=inf[l]["Indices"];
   rr=Which[Length[l]==1,{{1}},Length[l]==n,{{-1}},n==3&&l==={2,1},If[k==1,{{1,0},{0,-1}},{{-1/2,Sqrt[3]/2},{Sqrt[3]/2,1/2}}],True,Throw[False,"Q3SchurGate"]];
   a[[idx,idx]]=N[KroneckerProduct[rr,IdentityMatrix[m]]],{l,Keys[inf]}];
   If[Q2Max[Transpose[u].Q3SlotSwap[n,k,k+1].u-a]>10^-10,Throw[False,"Q3SchurGate"]],{k,n-1}];True],"Q3SchurGate"];
Q3LevelValid[z_,lev_Integer] := Module[{inf,ks,inds,d=4^lev},
 If[!AssociationQ[z]||!AssociationQ[Lookup[z,"infos",None]]||Dimensions[Lookup[z,"U",None]]=!={d,d},Return[False]];
 inf=z["infos"];ks=Keys[inf];If[ks==={}||!AllTrue[Values[inf],AssociationQ[#]&&IntegerQ[#["m"]]&&IntegerQ[#["d"]]&&#["m"]>0&&#["d"]>0&&Length[#["Indices"]]==#["m"] #["d"]&],Return[False]];
 inds=Flatten[Lookup[Values[inf],"Indices"]];Sort[inds]===Range[d]&&MatrixQ[z["U"],NumberQ]&&Q2Max[ConjugateTranspose[z["U"]].z["U"]-IdentityMatrix[d]]<=10^-9];
Q3ContextValid[c_] := Module[{ks,inf,vars,extra,expected,t,n,st},
 If[!AssociationQ[c]||!AssociationQ[Lookup[c,"Infos",None]]||!ListQ[Lookup[c,"Keys",None]],Return[False]];
 ks=c["Keys"];inf=c["Infos"];vars=c["Vars"];extra=c["V1ExtraAffine"];t=c["T"];n=c["N"];st=c["Strategy"];
 If[ks==={}||ks=!=Keys[inf]||!Q3LevelValid[<|"U"->c["U"],"infos"->inf|>,n]||!ListQ[vars]||!ListQ[extra]||!DuplicateFreeQ[vars],Return[False]];
 expected=Switch[st,"Para",Binomial[n+15,15]-Binomial[n+3,3],"ICO",Binomial[n+12,12]-1,"QCQC",Sum[Binomial[j+15,15],{j,n}],"Sup",Binomial[n+15,15]+Sum[16^j,{j,n-1}],"FO",Sum[16^j,{j,n}]]+t^2+t+1;
 Length[vars]===expected&&Length[c["V1ObjectiveCoeffs"]]===expected&&AssociationQ[c["V1BaseAffine"]]&&Keys[c["V1BaseAffine"]]===ks&&
 AllTrue[ks,Function[l,Dimensions[c["W"][l]]==={inf[l]["m"],inf[l]["m"]}&&Dimensions[c["dW"][l]]==={t,inf[l]["m"],inf[l]["m"]}&&MatrixQ[c["W"][l],NumberQ]&&AllTrue[c["dW"][l],MatrixQ[#,NumberQ]&]&&AssociationQ[c["V1BaseAffine"][l]]&&Dimensions[c["V1BaseAffine"][l]["Coeffs"]]==={inf[l]["m"]^2,expected}]]&&
 Length[extra]===Length[c["ExtraSigns"]]&&AllTrue[extra,AssociationQ[#]&&Dimensions[#["Coeffs"]]==={#["Dim"]^2,expected}&]&&FreeQ[{ks,c["Signs"],c["ExtraSigns"],c["Keep"]},_Missing|$Failed]];

(* Adapt every equivalent copy by the SAME orthogonal matrix. Check on ALL
   columns, not only an averaged reduced parity. Numerical basis construction
   does not certify exact equality; downstream full-affine checks remain. *)
Q2Adapt[u0_,infos_Association,lev_Integer,real_,par_] := Catch[Module[
 {u=Normal[u0],signs=<||>,p=Q2Signs[2 lev],inf,v,a,e,vec,order,q,sg,idx,err=0.,m},
 If[real&&!Q2Zero[Im[u]],Throw[$Failed,"Q3Adapt"]];
 Do[inf=infos[l];m=inf["m"];sg=ConstantArray[1,m];
  If[par,v=u[[All,Take[inf["Indices"],m]]];a=Transpose[v].((MapThread[Times,{p,v}]));
   a=(a+Transpose[a])/2;
   If[Q2Max[a-DiagonalMatrix[Diagonal[a]]]<=10^-13,
    sg=Sign[Diagonal[a]];q=IdentityMatrix[m],
    {e,vec}=Eigensystem[N[a]];order=Ordering[e];sg=Sign[e[[order]]];q=Transpose[Orthogonalize[vec[[order]]]]];
   If[!VectorQ[sg,TrueQ[Abs[#]==1]&]||Q2Max[Transpose[q].q-IdentityMatrix[m]]>10^-10,Throw[$Failed,"Q3Adapt"]];
   sg=Round[sg];
   Do[idx=inf["Indices"][[((s-1)m+1);;(s m)]];v=u[[All,idx]].q;
    err=Max[err,Q2Max[(MapThread[Times,{p,v}])-v.DiagonalMatrix[sg]]];u[[All,idx]]=v,{s,inf["d"]}];
   If[err>10^-10,Throw[$Failed,"Q3Adapt"]]];signs[l]=sg,{l,Keys[infos]}];
 <|"U"->u,"infos"->infos,"Signs"->signs,"ParityResidual"->err|>],"Q3Adapt"];
(* Full Hermitian variable with tagged imaginary and opposite-parity entries.
   Sparse matrix generators are not rank-truncated. *)
Q2Herm[m_Integer,sg_List] := Module[{rr={},vars={},iv={},pv={},x,y},
 Do[x=Unique["q2r$"];AppendTo[vars,x];AppendTo[rr,{i,j}->x];If[i!=j,AppendTo[rr,{j,i}->x]];
  If[sg[[i]]!=sg[[j]],AppendTo[pv,x]];
  If[i<j,y=Unique["q2i$"];AppendTo[vars,y];AppendTo[iv,y];
   rr[[-2]]={i,j}->(x+I y);rr[[-1]]={j,i}->(x-I y);
   If[sg[[i]]!=sg[[j]],AppendTo[pv,y]]],{i,m},{j,i,m}];
 <|"M"->SparseArray[rr,{m,m}],"Vars"->vars,"ImagVars"->iv,"OddVars"->pv|>];
Q2OrbitSigns[tup_List] := Module[{labels=Flatten[Tuples[Range[4],2][[tup]]]},
 {(-1)^Count[labels,3],(-1)^(Count[labels,2]+Count[labels,3])}];
Q2Affine[mat_,vars_List] := QCQCV1$Affine[mat,vars];
Options[Q2Prepare]={"Symmetry"->"Auto","DirectData"->True,"Basis"->"RealDeterministic",WorkingPrecision->MachinePrecision};
Q2Prepare[w_?MatrixQ,dw_List,n_Integer?Positive,g_?MatrixQ,st_String,OptionsPattern[]] := Catch[Module[
 {t=Length[dw],mode=OptionValue["Symmetry"],wp=OptionValue[WorkingPrecision],det,real,par,r,sd,levels=<||>,ad,top,infos,keys,u,
  s=<||>,vars={},iv={},pv={},h,b,mu,base=<||>,extra={},es={},od,os,cs,vv,lev,lam,mat,targets,it,is,maps,dim,hs=<||>,topmat,
  sig,ww,dd,dat,raw,co,dec,ext,ctx,tm=AbsoluteTime[],add,adapt,init,keep,all,levs,basis=OptionValue["Basis"],reason="None"},
 If[n>3||Dimensions[w]=!={4,4}||t<1||Dimensions[g]=!={t,t}||!MatrixQ[g,SMUOpt$Finite]||
   !Q2Zero[g-Transpose[g]]||!TrueQ[SMUOpt$MinEig[g]>0]||!MemberQ[{"Para","FO","Sup","QCQC","ICO"},st]||
   !AllTrue[Prepend[dw,w],Dimensions[#]==={4,4}&&MatrixQ[#,NumberQ]&&Q2Max[#-ConjugateTranspose[#]]<=10^-10&]||
   !TrueQ[SMUOpt$MinEig[w]>=-10^-10]||!MemberQ[{"Off","Real","Parity","Auto"},mode]||!MemberQ[{"RealDeterministic","Legacy"},basis],Throw[$Failed,"Q2Prepare"]];
 det=Q2Detect[w,dw,g];If[Max[det["TPResidual"],det["DerivativeTPResidual"]]>10^-9,Throw[$Failed,"Q2Prepare"]];
 real=mode=!="Off"&&det["RealEligible"];par=MemberQ[{"Parity","Auto"},mode]&&det["ParityEligible"];
 r=If[par,det["ParameterSigns"],ConstantArray[1,t]];
 levs=If[st==="QCQC",Range[n],{n}];
 If[basis==="Legacy"||st==="FO",sd=SMU$Schur[n,4,st,wp,False];If[!AssociationQ[sd],Throw[$Failed,"Q2Prepare"]]];
 (* Check every source layer, then build an all-or-nothing association. *)
 adapt[] := Catch[Module[{out=<||>,src,z,level},
   Do[src=If[basis==="RealDeterministic"&&st=!="FO",SMUOpt$Cached[{"V3RealSchur",level,wp},Q3RealSchur[level,wp]],
      If[st==="QCQC",sd["SchurByLevel"][level],<|"U"->sd["U"],"infos"->sd["lambdaInfos"]|>]];
    If[!Q3LevelValid[src,level],Print["Q3 invalid source level ",level];Throw[$Failed,"Q3Levels"]];
    z=Q2Adapt[src["U"],src["infos"],level,real,par];
    If[!Q3LevelValid[z,level]||!AssociationQ[Lookup[z,"Signs",None]],Print["Q3 adaptation rejected level ",level," real=",real," parity=",par];Throw[$Failed,"Q3Levels"]];
    AssociateTo[out,level->z],{level,levs}];
   If[Sort[Keys[out]]=!=levs,Throw[$Failed,"Q3Levels"]];out],"Q3Levels"];
 levels=adapt[];If[levels===$Failed&&par,par=False;r=ConstantArray[1,t];reason="ParityBasisGateFallback";levels=adapt[]];
 If[levels===$Failed&&real,real=False;par=False;r=ConstantArray[1,t];reason="RealBasisGateFallback";levels=adapt[]];
 If[!AssociationQ[levels]||Sort[Keys[levels]]=!=levs,Throw[$Failed,"Q2Prepare"]];
 top=levels[n];u=top["U"];infos=top["infos"];keys=Keys[infos];
 h=Table[Unique["q2h$"],{t},{t}];b=Table[Unique["q2b$"],{t}];mu=Unique["q2mu$"];
 pv=Join[Flatten[Table[If[r[[i]] r[[j]]==-1,{h[[i,j]]},{}],{i,t},{j,t}]],Pick[b,r,-1]];
 add[z_] := (vars=Join[vars,z["Vars"]];iv=Join[iv,z["ImagVars"]];pv=Join[pv,z["OddVars"]];z["M"]);
 If[MemberQ[{"Para","ICO"},st],
  od=QCQCV1$OrbitData[n,st,u,infos];If[!AssociationQ[od],Throw[$Failed,"Q2Prepare"]];cs=od["Coefficients"];
  vv=Table[Unique["q2p$"],{Length[cs]}];vars=Join[vars,vv];os=Q2OrbitSigns /@ od["Tuples"];
  iv=Join[iv,Pick[vv,os[[All,1]],-1]];pv=Join[pv,Pick[vv,os[[All,2]],-1]];
  base=AssociationMap[Function[l,SparseArray[mu IdentityMatrix[infos[l]["m"],SparseArray]+Total[MapThread[Function[{a,c},a c[l]],{vv,cs}]]]],keys],
  If[st==="QCQC",
   Do[is=levels[lev]["infos"];Do[s[{lev,lam}]=add[Q2Herm[is[lam]["m"],levels[lev]["Signs"][lam]]],{lam,Keys[is]}],{lev,n}];
   maps=QCQCV1$BranchData[<|"SchurByLevel"->levels|>,n,2];If[!AssociationQ[maps],Throw[$Failed,"Q2Prepare"]];
   Do[is=levels[lev]["infos"];If[lev==1,targets={"Input"},it=levels[lev-1]["infos"];targets=Keys[it]];
    Do[dim=If[lev==1,2,2 it[ta]["m"]];If[!AllTrue[Keys[is],Function[ll,Dimensions[maps[{lev,ta,ll}]]==={dim^2,is[ll]["m"]^2}]],Throw[$Failed,"Q2Prepare"]];mat=If[lev==1,mu IdentityMatrix[2,SparseArray],KroneckerProduct[s[{lev-1,ta}],IdentityMatrix[2,SparseArray]]];
     mat-=Total[Table[SparseArray[Partition[Normal[maps[{lev,ta,lam}].Flatten[Normal[s[{lev,lam}]]]],dim]],{lam,Keys[is]}]];
     AppendTo[extra,SparseArray[mat]];AppendTo[es,If[lev==1,{1,-1},Flatten[Outer[Times,levels[lev-1]["Signs"][ta],{1,-1}]]]],{ta,targets}],{lev,n}];
   base=AssociationMap[s[{n,#}]&,keys],
   (* FO and Sup: same fixed-order dual recursion, only Sup top is SW. *)
   Do[s[lam]=add[Q2Herm[infos[lam]["m"],top["Signs"][lam]]],{lam,keys}];base=s;
   topmat=2 mu IdentityMatrix[4^n/2,SparseArray];
   Do[dim=infos[lam]["m"];Do[vv=u[[All,infos[lam]["Indices"][[((k-1)dim+1);;(k dim)]]]];
    Do[cs=vv[[Range[o,4^n,2],All]];topmat-=cs.s[lam].ConjugateTranspose[cs],{o,2}],{k,infos[lam]["d"]}],{lam,keys}];
   Do[hs[lev]=add[Q2Herm[4^lev,Q2Signs[2 lev]]],{lev,n-1}];
   Do[AppendTo[extra,SparseArray[If[lev==1,topmat,topmat-KroneckerProduct[hs[lev-1],IdentityMatrix[2,SparseArray]]]]];
      AppendTo[es,Q2Signs[2 lev-1]];If[lev>1,topmat=SMUOpt$TraceLast[hs[lev-1],2]],{lev,n,1,-1}]]];
 all=Join[Flatten[h],b,{mu},vars];co=SparseArray[Join[Flatten[IdentityMatrix[t]],ConstantArray[0,t],{If[st==="QCQC",1,2^n]},ConstantArray[0,Length[vars]]]];
 If[TrueQ[OptionValue["DirectData"]],dat=Q2TensorBlocks[w,dw,n,u,infos],
  init=SMU$Init[w,dw,n,st,"SLD",False];dat=AssociationMap[Function[l,<|"W"->SMUOpt$HermPart[ReducedBlock[init["qnchoi"],u,infos[l]["Indices"],infos[l]["m"],infos[l]["d"]]],
   "dW"->(SMUOpt$HermPart[ReducedBlock[#,u,infos[l]["Indices"],infos[l]["m"],infos[l]["d"]]]& /@ init["dWnList"])|>],keys]];
 ww=Map[#["W"]&,dat];dd=Map[#["dW"]&,dat];
 dec=AssociationMap[Q2Affine[base[#],all]&,keys];ext=Q2Affine[#,all]& /@ extra;
 If[MemberQ[Values[dec],$Failed]||MemberQ[ext,$Failed],Throw[$Failed,"Q2Prepare"]];
 keep=Complement[Range[Length[all]],Flatten[Position[all,#,{1}]& /@ Join[If[real,iv,{}],If[par,pv,{}]]]];
 ctx=<|"Strategy"->st,"N"->n,"T"->t,"G"->g,"Infos"->infos,"Keys"->keys,"W"->ww,"dW"->dd,"Base"->base,"Extra"->extra,
   "h"->h,"b"->b,"mu"->mu,"Vars"->all,"Objective"->co.all,"InputW"->w,"InputDW"->dw,"BasisPrecision"->wp,
   "V1BaseAffine"->dec,"V1ExtraAffine"->ext,"V1ObjectiveCoeffs"->Normal[co],"V1ObjectiveConstant"->0,
   "Keep"->keep,"KeepReal"->Complement[Range[Length[all]],Flatten[Position[all,#,{1}]& /@ If[real,iv,{}]]],"RealPhysical"->real,"Parity"->par,"R"->r,"Signs"->top["Signs"],"ExtraSigns"->es,
   "Detect"->det,"BasisFallback"->reason,"Basis"->basis,"U"->u,"Levels"->levels,"V1PrepareSeconds"->AbsoluteTime[]-tm|>;
 If[!Q3ContextValid[ctx],Print["Q3 context structure rejected"];Throw[$Failed,"Q2Prepare"]];ctx],"Q2Prepare"];
Q2Inventory[c_Association,m_Integer?Positive] := Join[QCQCV1$Inventory[c,m],<|"FullVariables"->Length[c["Vars"]],"SymmetryVariables"->Length[c["Keep"]],
 "Real"->c["RealPhysical"],"Parity"->c["Parity"],"TopSigns"->c["Signs"],"Detection"->c["Detect"],"BasisFallback"->c["BasisFallback"]|>];
