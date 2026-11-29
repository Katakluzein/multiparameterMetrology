(* fix_plot_v2.m - repair Append lines in plot_N2_full5_QCQC_TCR_v2.wl *)

$pkgRoot = "D:/BaiduSyncdisk/mathematica/多参精密测量重构";
$file = FileNameJoin[{$pkgRoot, "plot_N2_full5_QCQC_TCR_v2.wl"}];
If[!FileExistsQ[$file], Print["NOT FOUND: ", $file]; Quit[]];

Print["Reading: ", $file];
$lines = Import[$file, "Lines"];

(* Show lines containing Append[groups *)
Do[
  If[StringContainsQ[$lines[[i]], "Append[groups[[idx"]],
    Print["Line ", i, ": ", $lines[[i]]]],
  {i, Length[$lines]}
];

(* Fix: replace Append[groups[[idx,xxx]]] with Join[groups[[idx,xxx]],{item[...]}]
   The broken pattern: Append[groups[[idx, "Labels"]]], item["Label"]]
   Should be:        Join[groups[[idx, "Labels"]]], {item["Label"]}]     *)

$new = {};
Do[
  line = $lines[[i]];
  If[StringContainsQ[line, "Append[groups[[idx"]],
    (* fix this line *)
    If[StringContainsQ[line, "\"Labels\""],
      (* Labels line *)
      newLine = StringReplace[line,
        "Append[groups[[idx, \"Labels\"]]], item[\"Label\"]]" -> 
        "Join[groups[[idx, \"Labels\"]]], {item[\"Label\"]}]"],
      (* Styles line *)
      newLine = StringReplace[line,
        "Append[groups[[idx, \"Styles\"]]], item[\"Style\"]]" -> 
        "Join[groups[[idx, \"Styles\"]]], {item[\"Style\"]}]"]
    ];
    AppendTo[$new, newLine];
    Print["  Fixed -> ", newLine],
    (* keep unchanged *)
    AppendTo[$new, line]
  ],
  {i, Length[$lines]}
];

Print["Writing back..."];
Export[$file, $new, "Lines"];
Print["Done. ", Length[$new], " lines written."];
