$RefineEFIOnlyNoAutoRun = True;
scriptDir = If[
  StringQ[$InputFileName] && $InputFileName =!= "" && FileExistsQ[$InputFileName],
  DirectoryName[$InputFileName],
  Directory[]
];
SetDirectory[scriptDir];
Get["refine_m_scan_efi_dense_early.wl"];
Print["grid length = ", Length[DenseEarlyTimeGrid[3000.]]];
Print["first/last = ", First[DenseEarlyTimeGrid[3000.]], ", ", Last[DenseEarlyTimeGrid[3000.]]];
Print["loaded"];
