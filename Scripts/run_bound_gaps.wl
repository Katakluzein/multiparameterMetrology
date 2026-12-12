(* Figure 5 data.  dHN_SLD = (HN-SLD)/SLD, dNH_HN = (NH-HN)/HN.
   Input: Data/scans.  Output: Data/generated/bound_gaps.tsv *)

root = DirectoryName[DirectoryName[$InputFileName]];
dataDir = FileNameJoin[{root, "Data", "scans"}];
genDir = FileNameJoin[{root, "Data", "generated"}];
outDir = FileNameJoin[{genDir}];
If[!DirectoryQ[outDir], CreateDirectory[outDir, CreateIntermediateDirectories -> True]];
useGen = Environment["PM_USE_GENERATED"] === "1";

channels = <|
   "adp" -> <|"archive" -> "phase_ctrl_ad_p1_scan_v1_data.wl", "sweep" -> "p1"|>,
   "zrd" -> <|"archive" -> "ZRD_scan_v4_data.wl", "sweep" -> "p"|>,
   "bf" -> <|"archive" -> "BFSandwich_scan_v1_data.wl", "sweep" -> "p"|>,
   "su2" -> <|"archive" -> "su2ad_scan_v1_data.wl", "sweep" -> "gamma"|>|>;

sep[x_, y_] := If[Abs[x] > 10^-12, (y - x)/x, Missing["ZeroRef"]];

rows = {};
Do[Module[{spec = channels[ch], data, ns = {1, 2, 3}},
   data = Import[FileNameJoin[{dataDir, spec["archive"]}], "WL"];
   Do[Module[{prefix, strat, sldKey, hnKey, nhKey, sld, hn, nh, xs},
      Do[Module[{k1, k2, k3},
         k1 = prefix <> "N" <> ToString[n] <> "_" <> spec["sweep"] <> "_SLD";
         If[!KeyExistsQ[data, k1], Continue[]];
         Do[Module[{stratName = st},
            sldKey = k1;
            hnKey = StringReplace[k1, "_SLD" -> "_Holevo"];
            nhKey = StringReplace[k1, "_SLD" -> "_NH"];
            If[!KeyExistsQ[data, hnKey] || !KeyExistsQ[data, nhKey], Continue[]];
            sld = Association[Rule @@@ data[sldKey]];
            hn = Association[Rule @@@ data[hnKey]];
            nh = Association[Rule @@@ data[nhKey]];
            Do[If[KeyExistsQ[hn, x] && KeyExistsQ[nh, x] && KeyExistsQ[sld, x],
               AppendTo[rows, {ch, n, stratName, x,
                  sep[sld[x], hn[x]], sep[hn[x], nh[x]]}]],
              {x, Keys[sld]}]], {st, {"ICO"}}]],
        {prefix, {""}}]],
     {n, ns}]],
  {ch, {"adp", "zrd", "bf", "su2"}}];

Export[FileNameJoin[{outDir, "bound_gaps.tsv"}],
   Prepend[rows, {"channel", "N", "strategy", "x", "dHN_SLD", "dNH_HN"}], "TSV"];
Print["bound gaps: ", Length[rows], " rows -> ", FileNameJoin[{outDir, "bound_gaps.tsv"}]];
