(* Real paired protocols, N<=2. Greedy exact coarsening. No numerical solver.
   Pairs are oriented by optionally replacing one representative by its parity image.
   All merged matrices are sums of verified PSD testers. *)
ClearAll[Q10PairStats,Q10FisherDiag,Q10PairCost,Q10MergeLoss,Q10Compress];
Q10PairStats[t_,w_,dw_] := Prepend[(Q5TraceProduct[#,t]& /@ dw),Q5TraceProduct[w,t]];
Q10FisherDiag[r_List] := Total[(If[First[#]==0,{0,0},2 Rest[#]^2/First[#]]& /@ r)];
Q10PairCost[f_List] := If[Length[f]==2&&Min[f]>0,Total[1/f],Infinity];
Q10MergeLoss[a_List,b_List] := If[First[a]==0||First[b]==0,{0,0},2 First[a] First[b]/(First[a]+First[b]) (Rest[a]/First[a]-Rest[b]/First[b])^2];
Q10Compress[x_Association,target_Integer] := Catch[Module[{q,n,w,dw,a,p,ts,stats,f,best,choice,i,j,sg,b,ff,v,old,new,group,orient,logs={},low,r,cost},
 q=Q5Verify[x];Q5Require[q["Status"]==="Verified"&&q["Type"]==="qcqc_advantage"&&MemberQ[{1,2},q["N"]],"V10 compression input"];
 n=q["N"];{w,dw}=Q5Fixture[x["fixture"]];{w,dw}=Q5Tensor[w,dw,n];a=Q5Parse[KeyTake[x["upper_witness"],{"n","history","testers","estimates"}]];
 Q5Require[Q9PairCheck[a,w,dw],"V10 compression paired input"];p=Q9Parity[n];ts=Take[a["testers"],Length[a["testers"]]/2];
 Q5Require[1<=target<=Length[ts],"V10 target"];
 stats=Q10PairStats[#,w,dw]& /@ ts;Q5Require[AllTrue[stats,First[#]>0||#=={0,0,0}&]&&Min[stats[[All,1]]]>=0,"V10 score domain"];
 f=Q10FisherDiag[stats];cost=Q10PairCost[f];Q5Require[Q5RatQ[cost]&&cost<=q["Upper"],"V10 Fisher cost"];
 group=Table[{k},{k,Length[ts]}];
 While[Length[ts]>target,
  best=Infinity;choice=None;
  Do[b=stats[[j]] {1,1,sg};ff=f-Q10MergeLoss[stats[[i]],b];v=Q10PairCost[ff];
   If[v<best,best=v;choice={i,j,sg,ff}],{i,1,Length[ts]-1},{j,i+1,Length[ts]},{sg,{1,-1}}];
  Q5Require[ListQ[choice]&&Q5RatQ[best],"V10 no nonsingular merge"];
  {i,j,sg,ff}=choice;old=f;orient=If[sg==1,ts[[j]],p.ts[[j]].p];ts[[i]]=ts[[i]]+orient;ts=Delete[ts,j];
  stats[[i]]=stats[[i]]+stats[[j]] {1,1,sg};stats=Delete[stats,j];group[[i]]=Join[group[[i]],sg group[[j]]];group=Delete[group,j];f=Q10FisherDiag[stats];
  Q5Require[f==ff&&Min[old-f]>=0&&best==Q10PairCost[f],"V10 exact Fisher loss identity"];
  AppendTo[logs,<|"RemainingPairs"->Length[ts],"I"->i,"J"->j,"Orientation"->sg,"Cost"->best,"FisherLoss"->old-f|>]];
 r=Q9FisherWitness[n,a["history"],Join[ts,(p.#.p& /@ ts)],w,dw];Q5Require[r["Value"]==Q10PairCost[f]&&r["Value"]>=cost,"V10 compressed Fisher verification"];
 low=<|"Witness"->Q5Parse[x["lower_witness"]],"Value"->q["Lower"],"Repair"-><|"Method"->"UnchangedNHLower"|>|>;
 new=Q5MakeProof[x["fixture"],n,"qcqc_advantage",r,low];Join[new,<|"Groups"->group,"Steps"->logs,"OriginalPairs"->Length[a["testers"]]/2,"TargetPairs"->target,"OriginalFisherCost"->cost|>]],"Q5Cert"];
