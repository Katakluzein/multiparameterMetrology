(* Test 3: four N=3 certificates verify and both margins are positive. *)
root = DirectoryName[DirectoryName[$InputFileName]];
Get[FileNameJoin[{root, "Scripts", "verify_n3_certificates.wl"}]];
report = Import[FileNameJoin[{root, "Data", "n3", "verification_report.json"}], "RawJSON"];
ok = TrueQ[report["all_four_verified"]] &&
   TrueQ[report["exact_comparison"]["QCQC_upper_lt_Sup_lower"]] &&
   TrueQ[report["exact_comparison"]["Sup_upper_lt_FO_lower"]];
Print["CERTIFICATE TEST ", If[ok, "OK", "FAILED"]];
