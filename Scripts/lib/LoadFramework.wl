(* Path resolution and module loading.  All paths are derived from this file. *)

ClearAll[PMRoot, PMLoadCore, PMLoadVerification];

(* $InputFileName is dynamic: capture this file's own directory at load time. *)
PM$LibDir = If[StringQ[$InputFileName] && $InputFileName =!= "",
   DirectoryName[$InputFileName], Directory[]];
(* Scripts/lib -> Scripts -> repo root *)
PMRoot[] := PMRoot[] = DirectoryName[DirectoryName[PM$LibDir]];

PMLoadCore[] := Module[{root = PMRoot[], pkg},
   pkg = FileNameJoin[{root, "multiparameterMetrology.wl"}];
   If[!FileExistsQ[pkg], Print["FATAL: package loader not found: " <> pkg]; Abort[]];
   Get[pkg]];

PMLoadVerification[] := Module[{root = PMRoot[], files},
   files = Join[
      FileNameJoin[{root, "Extensions", "Sources", #}] & /@ {
         "19_V2Representation.wl", "24_V4CanonicalNH.wl", "25_V5ExactCertificate.wl"},
      FileNameJoin[{root, "Extensions", "Helpers", #}] & /@ {
         "37_V10OutcomeCompression.wl", "38_V10DPS2Pilot.wl",
         "39_V11CanonicalAffine.wl", "40_V11SectorDPS2.wl"},
      FileNameJoin[{root, "Extensions", "Verification", #}] & /@ {
         "41_V12Geometry.wl", "42_V12CompactDPS.wl", "43_V12PhysicalDual.wl",
         "44_V12ProductProtocol.wl", "45_V12CompactSolve.wl",
         "46_V13NHModels.wl", "47_V13NHProof.wl", "48_V13QCProtocol.wl",
         "50_V15Fixtures.wl", "56_V17FOandSup.wl", "57_V17SupCompact.wl"}];
   Do[If[!FileExistsQ[f], Print["FATAL: missing extension module: " <> f]; Abort[]];
      Get[f], {f, files}];
   files];
