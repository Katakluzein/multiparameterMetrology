(* Independent exact physical-coordinate verifier. Real RationalAD, G=I only.
   No optimization call, no floating PSD tolerance. N3 is opt-in, N4 unsupported.
   Numeric candidate repair is in 27_V5LocalRepair.wl. *)
ClearAll[Q5Require,Q5RatQ,Q5Rat,Q5Parse,Q5Wire,Q5Sym,Q5MatQ,Q5PSD,Q5TraceLast,Q5TraceProduct,Q5Kron,Q5Perms,Q5Twirl,Q5Fixture,Q5Tensor,Q5Support,Q5Joint,Q5PrimalJoint,Q5CheckDual,Q5CheckPrimal,Q5CheckQC,Q5Verify];
Q5Require[test_,msg_] := If[!TrueQ[test],Throw[<|"Status"->"Rejected","Reason"->msg|>,"Q5Cert"]];
Q5RatQ[x_] := MatchQ[x,_Integer|_Rational];
Q5Rat[x_?Q5RatQ] := x;
Q5Rat[x_String] := Module[{p,sign=1},
 Q5Require[StringMatchQ[x,RegularExpression["-?[0-9]+(/[0-9]+)?"]],"Invalid rational string"];
 p=StringSplit[x,"/"];If[StringStartsQ[First[p],"-"],sign=-1;p[[1]]=StringDrop[First[p],1]];
 p=FromDigits /@ p;Q5Require[Length[p]==1||Last[p]>0,"Zero denominator"];
 sign First[p]/If[Length[p]==1,1,Last[p]]];
Q5Rat[_] := (Q5Require[False,"Not an exact rational scalar"];0);
Q5Parse[x_Association] := Map[Q5Parse,x];
Q5Parse[x_List] := Q5Parse /@ x;
Q5Parse[x_] := Q5Rat[x];
Q5Wire[x_Association] := Map[Q5Wire,x];
Q5Wire[x_List] := Q5Wire /@ x;
Q5Wire[x_?Q5RatQ] := ToString[x,InputForm];
Q5Wire[x_] := x;
Q5Sym[a_] := (a+Transpose[a])/2;
Q5MatQ[a_,d_Integer] := MatrixQ[a,Q5RatQ]&&Dimensions[a]==={d,d}&&TrueQ[a==Transpose[a]];
(* Positive denominator clearing + fraction-free symmetric elimination.
   A zero pivot with nonzero remaining row has a negative principal 2x2 minor. *)
Q5PSD[a_] := TrueQ[Catch[Module[{z=Normal[a],n,den,b,prev=1,p,num,q},
 If[!MatrixQ[z,Q5RatQ]||Length[z]==0||!Q5MatQ[z,Length[z]],Throw[False, "Q6PSDExit"]];
 n=Length[z];den=Apply[LCM,Denominator /@ Flatten[z]];b=den z;
 Do[p=b[[k,k]];If[p<0,Throw[False, "Q6PSDExit"]];
  If[p==0,If[AnyTrue[Table[b[[k,j]],{j,k+1,n}],#!=0&],Throw[False, "Q6PSDExit"]];Continue[]];
  Do[num=p b[[i,j]]-b[[k,i]] b[[k,j]];q=num/prev;
   If[!IntegerQ[q],Throw[False, "Q6PSDExit"]];b[[i,j]]=q;b[[j,i]]=q,{i,k+1,n},{j,i,n}];prev=p,{k,n}];True], "Q6PSDExit"]];
Q5TraceLast[a_] := Module[{d=Length[a],odd,even},Q5Require[EvenQ[d]&&Dimensions[a]==={d,d},"Partial trace dimensions"];odd=Range[1,d,2];even=Range[2,d,2];a[[odd,odd]]+a[[even,even]]];
Q5TraceProduct[a_,b_] := Total[Flatten[a Transpose[b]]];
Q5Kron[a_List] := If[Length[a]==1,First[a],Apply[KroneckerProduct,a]];
Q5Perms[0,tail_Integer] := {Range[tail]};
Q5Perms[n_Integer,tail_Integer] := Q5Perms[n,tail]=Module[{slots=Tuples[Range[0,3],n]},
 Table[Flatten[Table[tail FromDigits[dig[[p]],4]+Range[tail],{dig,slots}]],{p,Permutations[Range[n]]}]];
Q5Twirl[a_,n_Integer,tail_:1] := Module[{ps=Q5Perms[n,tail]},Q5Require[Dimensions[a]==={4^n tail,4^n tail},"Twirl shape"];Total[(a[[#,#]]& /@ ps)]/Length[ps]];
Q5Fixture[meta_Association] := Module[{r,q,e,w,p,d,a},
 Q5Require[Lookup[meta,"name",None]==="RationalAD","Unsupported fixture (RealAD algebraic is diagnostic)"];
 {r,q,e}=Q5Rat /@ Lookup[meta,{"r","q","mix"},Missing["Fixture"]];Q5Require[0<r<1&&0<q<1&&0<=e<1,"Fixture domain"];
 p=1-r^2;w={{1,0,0,(1-2 q) r},{0,0,0,0},{0,0,p,0},{(1-2 q) r,0,0,r^2}};
 d={{0,0,0,-(1-2 q)/(2 r)},{0,0,0,0},{0,0,1,0},{-(1-2 q)/(2 r),0,0,-1}};
 a=KroneckerProduct[{{0,1},{-1,0}}/2,IdentityMatrix[2]];
 d=(1-e){d,a.w-w.a};w=(1-e)w+e IdentityMatrix[4]/2;
 Q5Require[Q5PSD[w]&&Q5TraceLast[w]==IdentityMatrix[2]&&AllTrue[d,Q5MatQ[#,4]&&Q5TraceLast[#]==ConstantArray[0,{2,2}]&],"Fixture CP/TP/tangent"];
 {w,d}];
Q5Tensor[w_,dw_,n_Integer] := {Q5Kron[ConstantArray[w,n]],Table[Total[Table[Q5Kron[ReplacePart[ConstantArray[w,n],k->z]],{k,n}]],{z,dw}]};
Q5Support[w_,dw_] := Module[{j,r,d=Length[w]},j=Select[Range[d],w[[#,#]]==0&];r=Complement[Range[d],j];
 Q5Require[r=!={}&&AllTrue[Flatten[w[[j,All]]],#==0&]&&AllTrue[Flatten[(#[[j,j]]& /@ dw)],#==0&],"Forced null face conditions"];{r,j}];
Q5Joint[a_,w_,dw_] := Module[{d=Length[w],z,b,h,k,bl},z=ConstantArray[0,{d,d}];{b,h,k}=Lookup[a,{"b","h","corrections"}];
 bl=Table[(b[[i]] w+Sum[h[[i,j]] dw[[j]],{j,2}])/2+k[[i]],{i,2}];
 ArrayFlatten[{{a["s"],bl[[1]],bl[[2]]},{Transpose[bl[[1]]],w,k[[3]]},{Transpose[bl[[2]]],Transpose[k[[3]]],w}}]];
Q5PrimalJoint[a_] := Module[{u,v,p,q,r,x,n=a["n"]},{u,v,p,q,r}=a["blocks"];
 x=Q5Twirl[KroneckerProduct[Last[a["history"]],IdentityMatrix[2]],n];ArrayFlatten[{{x,u,v},{u,p,q},{v,q,r}}]];
Q5CheckDual[a_,w_,dw_] := Module[{n=a["n"],d=Length[w],s,h,b,mu,ys,ks,top},
 {s,h,b,mu,ys,ks}=Lookup[a,{"s","h","b","mu","history","corrections"}];
 Q5Require[MemberQ[{1,2,3},n]&&d==4^n&&Q5MatQ[s,d]&&s==Q5Twirl[s,n]&&MatrixQ[h,Q5RatQ]&&Dimensions[h]==={2,2}&&VectorQ[b,Q5RatQ]&&Length[b]==2&&Q5RatQ[mu]&&ListQ[ys]&&Length[ys]==n-1&&ListQ[ks]&&Length[ks]==3,"Sup dimensions/invariance"];
 Q5Require[AllTrue[ks,MatrixQ[#,Q5RatQ]&&Dimensions[#]==={d,d}&&#==-Transpose[#]&&#==Q5Twirl[#,n]&],"Sup skew corrections/invariance"];
 Q5Require[Q5PSD[Q5Joint[a,w,dw]],"Sup joint PSD"];
 top=2 mu IdentityMatrix[d/2]-Q5TraceLast[s];
 Do[Q5Require[Q5MatQ[ys[[l]],4^l]&&Q5PSD[top-KroneckerProduct[ys[[l]],IdentityMatrix[2]]],"Sup causal cone "<>ToString[l+1]];top=Q5TraceLast[ys[[l]]],{l,n-1,1,-1}];
 Q5Require[Q5PSD[top],"Sup initial cone"];-Tr[h]-2^n mu];
Q5CheckPrimal[a_,w_,dw_] := Module[{n=a["n"],d=Length[w],ys=a["history"],bs=a["blocks"],y},
 Q5Require[MemberQ[{1,2},n]&&d==4^n&&ListQ[ys]&&Length[ys]==n&&ListQ[bs]&&Length[bs]==5,"NH primal dimensions"];
 Do[y=ys[[l]];Q5Require[Q5MatQ[y,2 4^(l-1)]&&Q5PSD[y],"NH history PSD"];
  Q5Require[If[l==1,Tr[y]==1,Q5TraceLast[y]==KroneckerProduct[ys[[l-1]],IdentityMatrix[2]]],"NH causal equality"],{l,n}];
 Q5Require[AllTrue[bs,Q5MatQ[#,d]&&#==Q5Twirl[#,n]&],"NH block symmetry/twirl"];
 Do[Q5Require[Q5TraceProduct[w,bs[[i]]]==0&&AllTrue[Range[2],Q5TraceProduct[dw[[#]],bs[[i]]]==KroneckerDelta[i,#]&],"NH exact moments"],{i,2}];
 Q5Require[Q5PSD[Q5PrimalJoint[a]],"NH joint primal PSD"];Q5TraceProduct[w,bs[[3]]+bs[[5]]]];
Q5CheckQC[a_,w_,dw_] := Module[{n=a["n"],d=Length[w],ts=a["testers"],ys=a["history"],e=a["estimates"],m,p,j,y},
 Q5Require[MemberQ[{1,2,3},n]&&d==4^n&&ListQ[ts]&&Length[ts]>0&&ListQ[ys]&&Length[ys]==n,"QCQC dimensions"];m=Length[ts];Q5Require[MatrixQ[e,Q5RatQ]&&Dimensions[e]==={m,2},"QCQC estimator dimensions"];
 Q5Require[AllTrue[ts,Q5MatQ[#,d]&&#==Q5Twirl[#,n]&&Q5PSD[#]&],"QCQC tester PSD/twirl"];
 Do[y=ys[[l]];Q5Require[Q5MatQ[y,2 4^(l-1)]&&y==Q5Twirl[y,l-1,2]&&Q5PSD[y],"QCQC history PSD/twirl"];
  Q5Require[If[l==1,Tr[y]==1,Q5TraceLast[y]==Q5Twirl[KroneckerProduct[ys[[l-1]],IdentityMatrix[2]],l-1]],"QCQC causal equality"],{l,n}];
 Q5Require[Total[ts]==Q5Twirl[KroneckerProduct[Last[ys],IdentityMatrix[2]],n],"QCQC top normalization"];
 p=Q5TraceProduct[w,#]& /@ ts;j=Table[Q5TraceProduct[z,t],{t,ts},{z,dw}];
 Q5Require[Min[p]>=0&&Total[p]==1&&Total[j]=={0,0},"QCQC probabilities/tangents"];
 Q5Require[Transpose[e].p=={0,0}&&Transpose[e].j==IdentityMatrix[2],"QCQC exact unbiasedness"];
 Sum[p[[k]] (e[[k]].e[[k]]),{k,m}]];
Options[Q5Verify]={"AllowN3"->False};
Q5Verify[x_Association,OptionsPattern[]] := Catch[Module[{n,kind,w,dw,a,b,u,l,gate,k,v,pair},
 Q5Require[Lookup[x,"version",None]==="V4-rational-NH-v1","Proof version"];n=Q5Rat[Lookup[x,"n",None]];kind=Lookup[x,"type",None];
 Q5Require[MemberQ[{1,2,3},n]&&(n<3||TrueQ[OptionValue["AllowN3"]]),"N3/N4 blocked before tensor allocation"];
 Q5Require[MemberQ[{"nh_interval","qcqc_advantage"},kind]&&(kind!="nh_interval"||n<=2),"Proof type/N"];
 Q5Require[AssociationQ[Lookup[x,"fixture",None]]&&AssociationQ[Lookup[x,"upper_witness",None]]&&AssociationQ[Lookup[x,"lower_witness",None]],"Proof missing data"];
 a=Q5Parse[KeyTake[x["upper_witness"],If[kind==="nh_interval",{"n","history","blocks"},{"n","history","testers","estimates"}]]];b=Q5Parse[KeyTake[x["lower_witness"],{"n","s","history","h","b","mu","corrections"}]];
 Q5Require[Lookup[a,"n",None]===n&&Lookup[b,"n",None]===n,"Witness N mismatch"];
 {w,dw}=Q5Fixture[x["fixture"]];{w,dw}=Q5Tensor[w,dw,n];
 u=If[kind==="nh_interval",Q5CheckPrimal[a,w,dw],Q5CheckQC[a,w,dw]];l=Q5CheckDual[b,w,dw];
 Q5Require[Q5RatQ[u]&&Q5RatQ[l],"Nonrational endpoint"];Q5Require[!(kind==="nh_interval"||n<=2)||l<=u,"Exact weak-duality contradiction"];
 Do[{k,v}=pair;If[KeyExistsQ[x,k],Q5Require[Q5Rat[x[k]]==v,"Stored scalar mismatch: "<>k]],{pair,{{"upper",u},{"lower",l},{"margin",l-u}}}];
 gate=If[kind==="nh_interval",u-l<=Max[1,Abs[u],Abs[l]]/10^7,n==3&&l>u];
 <|"Status"->"Verified","Type"->kind,"N"->n,"Upper"->u,"Lower"->l,"Width"->u-l,"Margin"->l-u,"Gate"->gate,"StrictAdvantage"->(kind==="qcqc_advantage"&&n==3&&l>u)|>],"Q5Cert"];
Q5Verify[_,OptionsPattern[]] := <|"Status"->"Rejected","Reason"->"Invalid proof object"|>;
