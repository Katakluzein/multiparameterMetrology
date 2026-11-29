(* Replot an existing ssh_6panel_m_fivepoint_ode_mc_parallel.wl output directory.
   This does not recompute data. It only reads run_config.wl and
   six_panel_m_scan_data.wl, then redraws the six-panel figure from t=1. *)

$SixPanelNoAutoRun = True;
Get[ToFileName[{"D:", "BaiduSyncdisk", "mathematica", "\:591a\:53c2\:7cbe\:5bc6\:6d4b\:91cf\:91cd\:6784"},
  "ssh_6panel_m_fivepoint_ode_mc_parallel.wl"]];

dirName = "20260618_153529_N42_g0p9_gamma0p1_t3000_fivepoint_ode_mc";
candidates = {
  ToFileName[{"D:", "BaiduSyncdisk", "mathematica", "\:591a\:53c2\:7cbe\:5bc6\:6d4b\:91cf\:91cd\:6784",
    "ssh_6panel_m_fivepoint_ode_mc_outputs", dirName}],
  ToFileName[{"D:", "BaiduSyncdisk", "ssh_6panel_m_fivepoint_ode_mc_outputs", dirName}],
  ToFileName[{"C:", "Users", "weiwj", "ssh_6panel_m_fivepoint_ode_mc_outputs", dirName}],
  ToFileName[{"C:", "Users", "weiwj", "topological_strategy_outputs",
    "ssh_6panel_m_fivepoint_ode_mc_outputs", dirName}]
};

defaultDir = SelectFirst[
  candidates,
  FileExistsQ[ToFileName[{#}, "run_config.wl"]] &&
    FileExistsQ[ToFileName[{#}, "six_panel_m_scan_data.wl"]] &,
  First[candidates]
];

outDir = If[ValueQ[$SixPanelReplotDirectory], $SixPanelReplotDirectory, defaultDir];
Print["Replot directory: ", outDir];
If[outDir === First[candidates] && !FileExistsQ[ToFileName[{outDir}, "run_config.wl"]],
  Print["Known candidate directories were:"];
  Scan[Print["  ", #] &, candidates];
];
ReplotSixPanelDirectory[outDir, 1.];
