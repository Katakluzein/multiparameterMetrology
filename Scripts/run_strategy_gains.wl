(* Figure 7 data.  eta_r = (S_r - S_{r+1})/S_r along Para-FO-Sup-QCQC-ICO.
   Input: Data/scans.  Output: Data/generated/strategy_gains.tsv *)

root = DirectoryName[DirectoryName[$InputFileName]];
dataDir = FileNameJoin[{root, "Data", "scans"}];
outDir = FileNameJoin[{root, "Data", "generated"}];
If[!DirectoryQ[outDir], CreateDirectory[outDir, CreateIntermediateDirectories -> True]];

channels = <|
   "adp" -> <|"archive" -> "phase_ctrl_ad_p1_scan_v1_data.wl", "sweep" -> "p1"|>,
   "zrd" -> <|"archive" -> "ZRD_scan_v4_data.wl", "sweep" -> "p"|>,
   "bf" -> <|"archive" -> "BFSandwich_scan_v1_data.wl", "sweep" -> "p"|>,
   "su2" -> <|"archive" -> "su2ad_scan_v1_data.wl", "sweep" -> "gamma"|>|>;
hierarchy = {"Para", "FO", "Sup", "QCQC", "ICO"};
eta[r_, x_, y_] := If[Abs[x] > 10^-12, (x - y)/x, Missing["ZeroRef"]];

rows = {};
bounds = {"Holevo"};
Do[Module[{spec = channels[ch], data},
   data = Import[FileNameJoin[{dataDir, spec["archive"]}], "WL"];
   Do[Module[{n = nn, r = 1},
      Do[Module[{s1 = hierarchy[[r]], s2 = hierarchy[[r + 1]], sat, sbt, k1, k2, c1, c2},
         Do[Module[{bnd = bb},
            k1 = "N" <> ToString[n] <> "_" <> s1 <> "_" <> spec["sweep"] <> "_" <> bnd;
            k2 = "N" <> ToString[n] <> "_" <> s2 <> "_" <> spec["sweep"] <> "_" <> bnd;
            If[KeyExistsQ[data, k1] && KeyExistsQ[data, k2],
               c1 = Association[Rule @@@ data[k1]];
               c2 = Association[Rule @@@ data[k2]];
               Do[If[KeyExistsQ[c1, xx] && KeyExistsQ[c2, xx],
                  AppendTo[rows, {ch, n, r, s1 <> "->" <> s2, xx,
                     eta[xx, c1[xx], c2[xx]]}]],
                 {xx, Keys[c1]}]]],
           {bb, bounds}]],
        {r, 1, Length[hierarchy] - 1}]],
     {nn, {2, 3}}]],
  {ch, {"adp", "zrd", "bf", "su2"}}];

Export[FileNameJoin[{outDir, "strategy_gains.tsv"}],
   Prepend[rows, {"channel", "N", "r", "pair", "x", "eta"}], "TSV"];
Print["strategy gains: ", Length[rows], " rows -> ", FileNameJoin[{outDir, "strategy_gains.tsv"}]];
