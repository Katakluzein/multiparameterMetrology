(* fix_append.m - repair curried Append syntax in plot script *)
$file = FileNameJoin[{
  "D:", "BaiduSyncdisk", "mathematica", "多参精密测量重构",
  "plot_N2_full5_QCQC_TCR_v2.wl"
}];

If[!FileExistsQ[$file], Print["NOT FOUND: ", $file]; Quit[]];

txt = Import[$file, "Text"];
Print["File length: ", StringLength[txt], " chars"];

(* Show the two broken lines for diagnosis *)
pos1 = StringPosition[txt, "Append[groups[[idx, \"]]][(*)];
If[pos1 =!= {}, 
  Print["Found Append at char: ", pos1[[1, 1]]];
  Print["Context: ", StringTake[txt, Max[1, pos1[[1, 1]] - 40], Min[StringLength[txt], pos1[[1, 2]] + 40]]]
];

(* The broken pattern: Append[groups[[idx, "XXX"]]], item["YYY"]] *)
(* Should be:        Append[groups[[idx, "XXX"]]]][item["YYY"]] *)

broken1 = "Append[groups[[idx, \"Labels\"]]], item[\"Label\"]]";
fixed1  = "Append[groups[[idx, \"Labels\"]]]][item[\"Label\"]]";
broken2 = "Append[groups[[idx, \"Styles\"]]], item[\"Style\"]]";
fixed2  = "Append[groups[[idx, \"Styles\"]]]][item[\"Style\"]]";

n1 = StringCount[txt, broken1];
n2 = StringCount[txt, broken2];
Print["Broken 'Labels' lines found: ", n1];
Print["Broken 'Styles' lines found: ", n2];

If[n1 > 0 || n2 > 0,
  txt = StringReplace[txt, {
    broken1 -> fixed1,
    broken2 -> fixed2
  }];
  Export[$file, txt, "Text"];
  Print["File fixed and saved."],
  Print["No broken lines found. Already fixed or different issue."]
];

(* Verify *)
txt2 = Import[$file, "Text"];
Print["After fix - 'Append[groups[[idx' count: ", 
  StringCount[txt2, "Append[groups[[idx"]]];
Print["After fix - correct '][item[' count: ", 
  StringCount[txt2, "Append[groups[[idx, \"Labels\"]]]][item["]];
