(* Test 1: load the framework and build the four channels. *)
Get[FileNameJoin[{DirectoryName[DirectoryName[$InputFileName]], "Scripts", "lib", "LoadFramework.wl"}]];
Print["repo root: ", PMRoot[]];
PMLoadCore[];
Print["core symbols: SymmetricMetrologyUnifiedModule = ",
   Length[DownValues[SymmetricMetrologyUnifiedModule]] > 0];
Get[FileNameJoin[{DirectoryName[DirectoryName[$InputFileName]], "Scripts", "lib", "Channels.wl"}]];
Do[Module[{W, dW},
   {W, dW} = ChannelChoi[ch, 0.3];
   Print["channel ", ch, ": W ", Dimensions[W], "  tangents ", Length[dW]]],
  {ch, {"adp", "zrd", "bf", "su2"}}];
Print["LOAD TEST OK"];
