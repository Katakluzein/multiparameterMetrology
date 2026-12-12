(* V15 full-rank real qubit channel search. Historical sources untouched.
   p=1-r^2 is the estimated damping parameter, theta the estimated rotation.
   q, mix, alpha and rotation placement are fixed design controls. G=I. *)
ClearAll[Q15Point,Q15Fixture,Q15FullRank,Q5Fixture,Q12Point];
Q15Point[meta_Association] := Module[{name=Lookup[meta,"name",None],r,q,e,alpha,rot},
 Q5Require[MemberQ[{"RationalAD","RationalGAD"},name],"V15 fixture name"];
 Q5Require[Sort[Keys[meta]]===Sort[If[name==="RationalAD",{"name","r","q","mix"},{"name","r","q","mix","alpha","rotation"}]],"V15 unexpected fixture fields"];
 {r,q,e}=Q5Rat /@ Lookup[meta,{"r","q","mix"}];
 alpha=If[name==="RationalAD",1,Q5Rat[meta["alpha"]]];rot=If[name==="RationalAD","Input",meta["rotation"]];
 Q5Require[0<r<1&&0<q<1&&0<=e<1&&0<=alpha<=1&&MemberQ[{"Input","Output"},rot],"V15 fixture domain"];
 {name,r,q,e,alpha,rot}];
Q15Fixture[meta_Association] := Module[{name,r,q,e,alpha,rot,p,k,w,d,a,sg,zero=ConstantArray[0,{2,2}]},
 {name,r,q,e,alpha,rot}=Q15Point[meta];p=1-r^2;k=(1-2 q) r;
 w={{1-(1-alpha)p,0,0,k},{0,(1-alpha)p,0,0},{0,0,alpha p,0},{k,0,0,1-alpha p}};
 d={{-(1-alpha),0,0,-(1-2 q)/(2 r)},{0,1-alpha,0,0},{0,0,alpha,0},{-(1-2 q)/(2 r),0,0,-alpha}};
 a=If[rot==="Input",KroneckerProduct[{{0,1},{-1,0}}/2,IdentityMatrix[2]],KroneckerProduct[IdentityMatrix[2],{{0,1},{-1,0}}/2]];
 d=(1-e){d,a.w-w.a};w=(1-e)w+e IdentityMatrix[4]/2;sg=DiagonalMatrix[{1,-1,-1,1}];
 Q5Require[Q5MatQ[w,4]&&Q5PSD[w]&&Q5TraceLast[w]==IdentityMatrix[2]&&AllTrue[d,Q5MatQ[#,4]&&Q5TraceLast[#]==zero&]&&sg.w.sg==w&&sg.d[[1]].sg==d[[1]]&&sg.d[[2]].sg==-d[[2]],"V15 CP/TP/tangent/parity"];
 {w,d}];
Q5Fixture[meta_Association] := Q15Fixture[meta];
Q12Point[x_] := Q15Point[x["fixture"]];
Q15FullRank[meta_] := Module[{z=Q15Fixture[meta]},Q5Require[Det[z[[1]]]>0,"V15 singular face not supported: separate boundary task required"];z];
