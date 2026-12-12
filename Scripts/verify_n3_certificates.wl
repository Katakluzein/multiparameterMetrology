(* Four N=3 certificates at the article point
   (N=3, r=79/100, p1=3759/10000, q=13/100, epsilon=3/200, Omega=0, G=I2).
   Checkers: Q12VerifyUpper, Q13VerifyLower, Q17VerifySupUpper, Q17VerifyFO.
   Output: Data/n3/verification_report.json *)

Get[FileNameJoin[{DirectoryName[$InputFileName], "lib", "LoadFramework.wl"}]];
PMLoadCore[];
PMLoadVerification[];

root = PMRoot[];
witDir = FileNameJoin[{root, "Data", "n3", "four_witnesses"}];
outFile = FileNameJoin[{root, "Data", "n3", "verification_report.json"}];

meta = <|"name" -> "RationalAD", "r" -> "79/100", "q" -> "13/100", "mix" -> "3/200"|>;
{w0, dw0} = Q5Fixture[meta];
{wV15, dwV15} = Q15FullRank[meta];
If[!(TrueQ[w0 == wV15] && TrueQ[dw0 == dwV15]),
   Print["FATAL: V5 and V15 fixtures disagree at the article point"]; Abort[]];

roles = {
   "QCQC_upper" -> {"QCQC_upper_witness.json", "V12-rational-QCQC-upper-v1", "Upper"},
   "Sup_lower" -> {"Sup_NH_lower_witness.json", "V13-rational-Sup-NH-lower-v1", "Lower"},
   "Sup_upper" -> {"Sup_upper_witness.json", "V17-rational-Sup-upper-v1", "Upper"},
   "FO_lower" -> {"FO_NH_lower_witness.json", "V17-rational-FO-NH-lower-v1", "Lower"}};

results = <||>;
Do[
  Module[{role = rl[[1]], file, proof, res, status, endpoint},
   file = FileNameJoin[{witDir, rl[[2, 1]]}];
   proof = Import[file, "RawJSON"];
   If[!AssociationQ[proof], Print["FATAL: cannot read ", file]; Abort[]];
   If[Lookup[proof, "version", None] =!= rl[[2, 2]],
      Print["FATAL: ", role, " has an unexpected version"]; Abort[]];
   res = Quiet@Check[
      Switch[role,
        "QCQC_upper", Q12VerifyUpper[proof, "AllowN3" -> True],
        "Sup_lower", Q13VerifyLower[proof, "AllowN3" -> True],
        "Sup_upper", Q17VerifySupUpper[proof, "AllowN3" -> True],
        "FO_lower", Q17VerifyFO[proof, "AllowN3" -> True]],
      $Failed];
   status = If[AssociationQ[res], Lookup[res, "Status", "NoStatus"], "NoAssociation"];
   endpoint = If[AssociationQ[res], Lookup[res, rl[[2, 3]], Missing["NA"]], Missing["NA"]];
   results[role] = <|"file" -> rl[[2, 1]],
      "sha256" -> FileHash[file, "SHA256", "HexString"],
      "status" -> status,
      "endpoint_exact" -> If[MissingQ[endpoint], "not-returned", ToString[InputForm[endpoint]]],
      "endpoint_decimal" -> If[MissingQ[endpoint], "not-returned",
         ToString[InputForm[N[endpoint, 25]]]]|>;
   Print["[", role, "] ", status, "  ", results[role]["endpoint_decimal"]]],
  {rl, roles}];

exact = Association[KeyValueMap[#1 -> ToExpression[#2["endpoint_exact"]] &, results]];
comparison = <|
   "QCQC_upper_lt_Sup_lower" -> TrueQ[exact["QCQC_upper"] < exact["Sup_lower"]],
   "Sup_upper_lt_FO_lower" -> TrueQ[exact["Sup_upper"] < exact["FO_lower"]],
   "margin_QCQC_to_Sup" -> ToString[InputForm[exact["Sup_lower"] - exact["QCQC_upper"]]],
   "margin_Sup_to_FO" -> ToString[InputForm[exact["FO_lower"] - exact["Sup_upper"]]]|>;

report = <|
   "operating_point" -> <|"N" -> 3, "fixture" -> "RationalAD", "r" -> "79/100",
      "p1" -> "3759/10000", "q" -> "13/100", "epsilon" -> "3/200",
      "Omega" -> "0", "G" -> "I_2"|>,
   "certificates" -> results,
   "exact_comparison" -> comparison,
   "all_four_verified" -> And @@ (TrueQ[#["status"] === "Verified"] & /@ Values[results])|>;

If[StringQ[ExportString[report, "RawJSON"]] && StringLength[ExportString[report, "RawJSON"]] > 10,
   Export[outFile, ExportString[report, "RawJSON"], "Text"];
   Print["Wrote: ", outFile],
   Print["ERROR: report is not JSON-serialisable"]];
Print["ALL FOUR VERIFIED: ", report["all_four_verified"]];
