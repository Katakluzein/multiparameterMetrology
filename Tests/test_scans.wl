(* Test 2: recompute the N=1 NH bound at the first PM_TEST_LIMIT grid
   points (default 2) and compare with Data/scans. *)

Get[FileNameJoin[{DirectoryName[DirectoryName[$InputFileName]], "Scripts", "lib", "LoadFramework.wl"}]];
PMLoadCore[];
Get[FileNameJoin[{DirectoryName[DirectoryName[$InputFileName]], "Scripts", "lib", "Channels.wl"}]];

root = PMRoot[];
limit = With[{v = Environment["PM_TEST_LIMIT"]},
   If[StringQ[v] && v =!= "", ToExpression[v], 2]];

worst = 0.;

Do[
  Module[{spec, data, key, xs, maxRel = 0., nPts = 0},
    spec = $ChannelSpec[ch];
    data = Import[FileNameJoin[{root, "Data", "scans", spec["archive"]}], "WL"];
    key = "N1_" <> spec["keySweep"] <> "_NH";
    If[!KeyExistsQ[data, key],
      Print["  ", ch, ": key ", key, " absent from the archive"]; Continue[]];
    xs = Take[N[First /@ data[key]], UpTo[limit]];
    Do[
      Module[{W, dW, v, old},
        {W, dW} = ChannelChoi[ch, x];
        v = Quiet@Check[
           SymmetricMetrologyUnifiedModule[W, dW, 1, spec["G0"], "ICO", "NH",
             "Verbose" -> False], Missing["Failed"]];
        old = SelectFirst[data[key], Abs[N[First[#]] - x] <= 10^-10 &, {x, Missing["NA"]}][[2]];
        If[NumericQ[v] && NumericQ[old],
          maxRel = Max[maxRel, Abs[(v - old)/old]]; nPts++,
          Print["    point x=", x, " failed (v=", v, ", old=", old, ")"]]
        ],
      {x, xs}];
    worst = Max[worst, maxRel];
    Print["  ", ch, " N=1 NH: ", nPts, " points, max relative deviation = ",
      ScientificForm[maxRel, 3]]
    ],
  {ch, {"adp", "zrd", "bf", "su2"}}];

Print["SCAN TEST ", If[worst < 10^-6, "OK", "FAILED"],
  " (worst relative deviation ", ScientificForm[worst, 3], ")"];
