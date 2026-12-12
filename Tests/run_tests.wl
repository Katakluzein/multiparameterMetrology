(* Run the three test files. *)
root = DirectoryName[DirectoryName[$InputFileName]];
Do[Module[{f = FileNameJoin[{root, "Tests", t}]},
   Print["\n=== ", t, " ==="];
   Quiet@Check[Get[f], Print["  test file raised: ", t]]],
  {t, {"test_load.wl", "test_scans.wl", "test_certificates.wl"}}];
Print["\nall tests invoked (see the per-test OK/FAILED lines above)"];
