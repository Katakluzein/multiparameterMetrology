(* Compose independent protocols at the SAME physical point. For a verified
   N=a tester and one-use tester, append the latter, then slot-twirl.
   This gives a strict feasible QCQC seed, not an optimality claim. *)
ClearAll[Q12Point,Q12UpperFromPair,Q12Fisher,Q12ProductUpper];
Q12Point[x_] := {x["fixture"]["name"],Q5Rat /@ Lookup[x["fixture"],{"r","q","mix"}]};
Q12UpperFromPair[x_Association] := Catch[Module[{v=Q5Verify[x],y},Q5Require[v["Status"]==="Verified"&&v["Type"]==="qcqc_advantage","V12 source QCQC proof"];
 y=Join[KeyTake[x,{"n","fixture","upper_witness","upper"}],<|"version"->"V12-rational-QCQC-upper-v1"|>];Q5Require[Q12VerifyUpper[y]["Status"]==="Verified","V12 upper-only replay"];y],"Q5Cert"];
Q12Fisher[ts_,w_,dw_] := Module[{p,j,f,idx},p=Q5TraceProduct[w,#]& /@ ts;j=Table[Q5TraceProduct[z,t],{t,ts},{z,dw}];
 Q5Require[Min[p]>=0&&Total[p]==1&&Total[j]=={0,0},"V12 Fisher probability normalization"];idx=Flatten[Position[p,_?(#>0&)]];
 Q5Require[idx=!={}&&AllTrue[Complement[Range[Length[p]],idx],j[[#]]=={0,0}&],"V12 zero probability tangent"];
 f=Total[Table[Outer[Times,j[[i]],j[[i]]]/p[[i]],{i,idx}]];Q5Require[Q5MatQ[f,2]&&f[[1,1]]>0&&Det[f]>0,"V12 nonsingular Fisher"];<|"p"->p,"j"->j,"F"->f,"Value"->Tr[Inverse[f]],"Estimates"->Table[If[p[[i]]==0,{0,0},j[[i]].Inverse[f]/p[[i]]],{i,Length[p]}]|>];
Options[Q12ProductUpper]={"AllowN3"->False};
Q12ProductUpper[x_Association,y_Association,OptionsPattern[]] := Catch[Module[{a,b,n,ax,by,w,dw,wa,da,wn,dn,ts,ys,fa,fb,fn,r,pf,vr},
 a=Q5Rat[x["n"]];b=Q5Rat[y["n"]];n=a+b;Q5Require[MemberQ[{1,2},a]&&b==1&&(n<3||TrueQ[OptionValue["AllowN3"]]),"V12 product N3/N4 guard"];
 Q5Require[Q12Point[x]===Q12Point[y]&&Q12VerifyUpper[x]["Status"]==="Verified"&&Q12VerifyUpper[y]["Status"]==="Verified","V12 verified product sources/same point"];
 ax=Q5Parse[x["upper_witness"]];by=Q5Parse[y["upper_witness"]];{w,dw}=Q5Fixture[x["fixture"]];{wa,da}=Q5Tensor[w,dw,a];{wn,dn}=Q5Tensor[w,dw,n];
 ts=Flatten[Table[Q5Twirl[KroneckerProduct[t,u],n],{t,ax["testers"]},{u,by["testers"]}],1];
 ys=Append[ax["history"],KroneckerProduct[Total[ax["testers"]],First[by["history"]]]];
 fa=Q12Fisher[ax["testers"],wa,da];fb=Q12Fisher[by["testers"],w,dw];fn=Q12Fisher[ts,wn,dn];
 Q5Require[fn["F"]==fa["F"]+fb["F"],"V12 exact Fisher additivity"];
 r=<|"n"->n,"history"->ys,"testers"->ts,"estimates"->fn["Estimates"]|>;
 Q5Require[Q5CheckQC[r,wn,dn]==fn["Value"],"V12 product QC physical constraints"];
 pf=Q5Wire[<|"version"->"V12-rational-QCQC-upper-v1","n"->n,"fixture"->x["fixture"],"upper_witness"->r,"upper"->fn["Value"]|>];vr=Q12VerifyUpper[pf,"AllowN3"->OptionValue["AllowN3"]];Q5Require[vr["Status"]==="Verified","V12 product certificate"];
 <|"Proof"->pf,"Result"->vr,"FisherA"->fa["F"],"FisherB"->fb["F"],"FisherProduct"->fn["F"],"Outcomes"->Length[ts]|>],"Q5Cert"];
