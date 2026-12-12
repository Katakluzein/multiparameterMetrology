(* Bound data for Figures 3, 4, 6.

   Every key of Data/scans/*.wl is recomputed on the same grid and written to
   Data/generated/scans/<channel>_scan.tsv
   (columns: key, N, strategy, bound, x, archived, recomputed, seconds).

   Environment:
     PM_SCAN_LIMIT   optional integer, keep only the first N grid points per key
                     (smoke tests); 0 or unset = full grid
     PM_SCAN_SKIP_TCR  set to 1 to skip TCR keys (AP search is slow)
*)

Get[FileNameJoin[{DirectoryName[$InputFileName], "lib", "LoadFramework.wl"}]];
PMLoadCore[];
Get[FileNameJoin[{DirectoryName[$InputFileName], "lib", "Channels.wl"}]];

root = PMRoot[];
dataDir = FileNameJoin[{root, "Data", "scans"}];
outDir = FileNameJoin[{root, "Data", "generated", "scans"}];
If[!DirectoryQ[outDir], CreateDirectory[outDir, CreateIntermediateDirectories -> True]];

limit = With[{v = Environment["PM_SCAN_LIMIT"]},
   If[StringQ[v] && v =!= "", ToExpression[v], 0]];
skipTCR = Environment["PM_SCAN_SKIP_TCR"] === "1";
nFilter = With[{v = Environment["PM_SCAN_N"]},
   If[StringQ[v] && v =!= "", ToExpression /@ StringSplit[v, ","], {1, 2, 3}]];
stratFilter = With[{v = Environment["PM_SCAN_STRATEGY"]},
   If[StringQ[v] && v =!= "", StringSplit[v, ","], {}]];

Do[
  Module[{spec = $ChannelSpec[ch], archive, keys, out, rows = {}, nRec = 0},
   archive = Import[FileNameJoin[{dataDir, spec["archive"]}], "WL"];
   keys = Sort@Select[Keys[archive], StringMatchQ[#, "N" ~~ DigitCharacter ~~ __] &];
   Do[Module[{toks, n, strat, bnd, xs, xsel},
      toks = StringSplit[key, "_"];
      n = ToExpression[StringDrop[toks[[1]], 1]];
      If[Length[toks] === 3,
        strat = "ICO"; bnd = toks[[3]],      (* N=1: strategies are degenerate *)
        strat = toks[[2]]; bnd = toks[[-1]]];
      If[skipTCR && bnd === "TCR", Continue[]];
      If[!MemberQ[nFilter, n], Continue[]];
      If[stratFilter =!= {} && !MemberQ[stratFilter, strat], Continue[]];
      xs = N[First /@ archive[key]];
      If[limit > 0, xs = Take[xs, UpTo[limit]]];
      Do[Module[{W, dW, g0, val, t0},
         {W, dW} = ChannelChoi[ch, x];
         g0 = spec["G0"];
         t0 = AbsoluteTime[];
         val = Quiet@Check[
            SymmetricMetrologyUnifiedModule[W, dW, n, g0, strat, bnd, "Verbose" -> False],
            Missing["Failed"]];
         AppendTo[rows, {key, n, strat, bnd, x,
            SelectFirst[archive[key], Abs[N[First[#]] - x] <= 10^-10 &, {x, Missing["NA"]}][[2]],
            val, If[NumericQ[val], Round[AbsoluteTime[] - t0, 0.1], -1]}];
         nRec++], {x, xsel = xs}]],
     {key, keys}];
   out = FileNameJoin[{outDir, ch <> "_scan.tsv"}];
   Export[out, Prepend[rows, {"key", "N", "strategy", "bound", "x", "archived",
       "recomputed", "seconds"}], "TSV"];
   Print["[", ch, "] keys=", Length[keys], " rows=", Length[rows], " -> ", out]],
  {ch, {"adp", "zrd", "bf", "su2"}}];

Print["done."];
