(* fix_append2.m - copy file to temp, fix, copy back *)
$src = FileNameJoin[{
  "D:", "BaiduSyncdisk", "mathematica", "多参精密测量重构",
  "plot_N2_full5_QCQC_TCR_v2.wl"
}];
Print["Source: ", $src];
Print["Exists: ", FileExistsQ[$src]];

(* Copy to temp with simple name *)
$tmp = FileNameJoin[{$TemporaryDirectory, "plot_temp.wl"}];
CopyFile[$src, $tmp, OverwriteTarget -> True];
Print["Copied to temp: ", $tmp];

(* Read as text, fix broken Append lines *)
txt = Import[$tmp, "Text"];

(* Show lines containing Append for diagnosis *)
lines = StringSplit[txt, "\n"];
Do[
  If[StringContainsQ[lines[[i]], "Append[groups"],
    Print["Line ", i, " [Append]: ", 
      StringTake[lines[[i]], Min[120, StringLength[lines[[i]]]]]],
  {i, Length[lines]}
];

(* Fix: replace "], " with "][ " (curried Append) *)
(* The broken pattern: Append[groups[[idx,xxx]]], item[...] *)
(* Should be:         Append[groups[[idx,xxx]]][item[...] *)

(* Approach: use StringReplace with careful patterns *)
fixed = StringReplace[txt,
  {
    "Append[groups[[idx, \"Labels\"]]], item[\"Label\"]]" -> 
        "Append[groups[[idx, \"Labels\"]]]][item[\"Label\"]]",
    "Append[groups[[idx, \"Styles\"]]], item[\"Style\"]]" -> 
        "Append[groups[[idx, \"Styles\"]]]][item[\"Style\"]]"
  }
];

(* Verify fix *)
lines2 = StringSplit[fixed, "\n"];
Do[
  If[StringContainsQ[lines2[[i]], "Append[groups"],
    Print["After fix line ", i, ": ", 
      StringTake[lines2[[i]], Min[120, StringLength[lines2[[i]]]]]],
  {i, Length[lines2]}
];

(* Also check no more broken pattern remains *)
If[StringContainsQ[fixed, "Append[groups[[idx, \"Labels\"]]], item[\"Label\"]]",
  Print["WARNING: broken Labels pattern still present!"]];
If[StringContainsQ[fixed, "Append[groups[[idx, \"Styles\"]]], item[\"Style\"]]",
  Print["WARNING: broken Styles pattern still present!"]];

(* Write fixed content back to temp *)
Export[$tmp, fixed, "Text"];
Print["Temp file updated."];

(* Copy back *)
CopyFile[$tmp, $src, OverwriteTarget -> True];
Print["File copied back to: ", $src];
Print["Done."];
