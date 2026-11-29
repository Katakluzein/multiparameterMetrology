(* ::Package:: *)

(* ============================================================
   decompose_gap_vs_topology_structure_factor.wl

   Structure-factor diagnostics for separating two effects that are
   mixed in the SSH transition:

     1. bulk gap closing near m = t1 - t2 = 0,
     2. topological boundary modes in OBC for m < 0.

   The script compares bulk alternating drive and local two-boundary
   drive under PBC/OBC.  It plots both the steady QFI-rate per photon
   and the real-space dynamic kernel

     J_mm = Sum_ij K_ij^(J),
     K_ij^(J) =
       -4 Re[u_i^T X^-1 P_+ u_j + u_j^T X^-1 P_+ u_i],
     u_i = H_{m,i} phi_ss.

   This K_ij^(J) is the time-integrated dynamic structure factor
   entering the long-time Global QFI rate.
   ============================================================ *)

$SSHCMRunDemo = False;
$TopologicalStrategyNoAutoRun = True;

scriptDir = If[
  StringQ[$InputFileName] && $InputFileName =!= "" && FileExistsQ[$InputFileName],
  DirectoryName[$InputFileName],
  Directory[]
];
SetDirectory[scriptDir];
Get["compare_topological_drive_measurement_strategies.wl"];

ClearAll[
  SafeNumberString, LocalBondMatrixBC, LocalMassMatricesBC,
  HamiltonianDiagnostics, BulkAbsCurve, EdgeAbsCurve,
  ComputeRateRecord, ComputeKernelRecord, CurveForConfig,
  PlotRateScan, PlotRatioScan, PlotGapDiagnostics, PlotEdgeWeight,
  PlotKernelCurves, PlotKernelHeatmap, ExportTableCSV,
  RunGapVsTopologyStructureFactorDecomposition
];

SafeNumberString[x_?NumericQ] := StringReplace[
  StringTrim @ ToString[
    NumberForm[N[x], {8, 4}, NumberPadding -> {"", "0"}],
    OutputForm
  ],
  {" " -> "", "." -> "p", "-" -> "m"}
]

LocalBondMatrixBC[nCell_Integer, u_Integer, v_Integer, coeff_:1.] :=
  Module[{m = 2 nCell, dim = 4 nCell},
    SparseArray[
      {
        {u, v} -> coeff,
        {v, u} -> coeff,
        {m + u, m + v} -> coeff,
        {m + v, m + u} -> coeff
      },
      {dim, dim}
    ]
  ]

LocalMassMatricesBC[nCell_Integer, bc_String] :=
  Module[{m = 2 nCell, periodic},
    periodic = StringMatchQ[ToUpperCase[bc], "PBC" | "PERIODIC"];
    Table[
      LocalBondMatrixBC[nCell, 2 j - 1, 2 j, 1/2] +
        Which[
          j < nCell,
            LocalBondMatrixBC[nCell, 2 j, 2 j + 1, -1/2],
          periodic,
            LocalBondMatrixBC[nCell, m, 1, -1/2],
          True,
            SparseArray[{}, {4 nCell, 4 nCell}]
        ],
      {j, 1, nCell}
    ]
  ]

HamiltonianDiagnostics[nCell_Integer, g0_?NumericQ, m0_?NumericQ,
    bc_String] :=
  Block[{$SSHBoundaryCondition = bc},
    Module[{t1, t2, hx, evals, evecs, order, absVals, lowestGap,
        bulkGap, edgeSites, edgeWeight, lowVecCount},
      t1 = g0 + m0/2;
      t2 = g0 - m0/2;
      hx = N @ MakeHx[nCell, t1, t2];
      {evals, evecs} = Eigensystem[hx];
      order = Ordering[Abs[evals]];
      absVals = Abs[evals[[order]]];
      lowestGap = absVals[[1]];
      bulkGap = If[
        ToUpperCase[bc] === "OBC" && m0 < 0 && Length[absVals] >= 3,
        absVals[[3]],
        lowestGap
      ];
      edgeSites = {1, 2 nCell};
      edgeWeight[v_] := N[Total[Abs[v[[edgeSites]]]^2]/Total[Abs[v]^2]];
      lowVecCount = Min[2, Length[evecs]];
      <|
        "BC" -> bc,
        "m" -> m0,
        "Theta1" -> t1,
        "Theta2" -> t2,
        "LowestGap" -> lowestGap,
        "BulkGapExcludingEdges" -> bulkGap,
        "LowestEdgeWeight" ->
          Mean[edgeWeight /@ evecs[[order[[1 ;; lowVecCount]]]]]
      |>
    ]
  ]

BulkAbsCurve[cMat_, marginFraction_:0.25] :=
  Module[{n = Length[cMat], iMin, iMax, rMax, pairs, vals},
    iMin = Max[1, Ceiling[marginFraction n]];
    iMax = Min[n, Floor[(1 - marginFraction) n]];
    rMax = Max[1, iMax - iMin];
    Table[
      pairs = Select[Range[iMin, iMax - r], iMin <= # && # + r <= iMax &];
      vals = Abs[cMat[[#, # + r]]] & /@ pairs;
      If[Length[vals] > 0, {r, Mean[vals]}, Nothing],
      {r, 1, rMax}
    ]
  ]

EdgeAbsCurve[cMat_, side_:"Left"] :=
  Module[{n = Length[cMat], anchor},
    anchor = If[side === "Right", n, 1];
    If[side === "Right",
      Table[{r, Abs[cMat[[anchor, anchor - r]]]}, {r, 1, n - 1}],
      Table[{r, Abs[cMat[[anchor, anchor + r]]]}, {r, 1, n - 1}]
    ]
  ]

ComputeRateRecord[nCell_Integer, g0_?NumericQ, m0_?NumericQ,
    gam_?NumericQ, r0_?NumericQ, config_Association] :=
  Block[{$SSHBoundaryCondition = config["BC"]},
    Module[{t1, t2, rate},
      t1 = g0 + m0/2;
      t2 = g0 - m0/2;
      rate = ComputeQFIRateStrategy[
        nCell, t1, t2, gam, r0, config["Strategy"]
      ];
      Join[
        <|
          "ConfigKey" -> config["Key"],
          "ConfigLabel" -> config["Label"],
          "BC" -> config["BC"],
          "DriveClass" -> config["DriveClass"],
          "m" -> m0,
          "Gamma" -> gam
        |>,
        KeyTake[rate, {"Jmm", "Ncoh", "JmmPerPhoton", "Jgg", "JggPerPhoton"}]
      ]
    ]
  ]

ComputeKernelRecord[nCell_Integer, g0_?NumericQ, m0_?NumericQ,
    gam_?NumericQ, r0_?NumericQ, config_Association] :=
  Block[{$SSHBoundaryCondition = config["BC"]},
    Module[{m = 2 nCell, t1, t2, sig, rates, xmat, rvec, phiSS,
        pplus, xinv, hList, uList, puList, qList, cMat, kMat, rate,
        nCoh},
      t1 = g0 + m0/2;
      t2 = g0 - m0/2;
      sig = MakeSigma[m];
      rates = LossRateProfile[nCell, gam, Join[
        config["Strategy"], <|"T1ForLoss" -> t1, "T2ForLoss" -> t2|>
      ]];
      xmat = MakeXWithLossRates[nCell, t1, t2, rates];
      rvec = MakeDriveRByProfile[
        DriveXProfile[nCell, t1, t2, r0, config["Strategy"]]
      ];
      phiSS = ComputePhiSS[xmat, sig, rvec];
      nCoh = Re[phiSS . phiSS]/2;
      pplus = (IdentityMatrix[4 nCell] + I sig)/2;
      xinv = Inverse[xmat + 0. I];
      hList = LocalMassMatricesBC[nCell, config["BC"]];
      uList = N[(# . phiSS) & /@ hList];
      puList = N[(pplus . #) & /@ uList];
      cMat = Table[
        Re[uList[[i]] . puList[[j]]],
        {i, 1, nCell}, {j, 1, nCell}
      ];
      qList = N[(xinv . #) & /@ puList];
      kMat = Table[
        -4 Re[uList[[i]] . qList[[j]] + uList[[j]] . qList[[i]]],
        {i, 1, nCell}, {j, 1, nCell}
      ];
      rate = ComputeQFIRateStrategy[
        nCell, t1, t2, gam, r0, config["Strategy"]
      ];
      <|
        "ConfigKey" -> config["Key"],
        "ConfigLabel" -> config["Label"],
        "BC" -> config["BC"],
        "DriveClass" -> config["DriveClass"],
        "m" -> m0,
        "Gamma" -> gam,
        "Jmm" -> rate["Jmm"],
        "Ncoh" -> nCoh,
        "JmmPerPhoton" -> If[nCoh > 0, rate["Jmm"]/nCoh, Indeterminate],
        "SumJKernel" -> Total[Flatten[kMat]],
        "JKernelRelativeError" ->
          If[Abs[rate["Jmm"]] > 0,
            Abs[Total[Flatten[kMat]] - rate["Jmm"]]/Abs[rate["Jmm"]],
            Indeterminate
          ],
        "CMatrix" -> cMat,
        "JKernelMatrix" -> kMat,
        "BulkCCurve" -> BulkAbsCurve[cMat],
        "EdgeCCurve" -> EdgeAbsCurve[cMat],
        "BulkKCurve" -> BulkAbsCurve[kMat],
        "EdgeKCurve" -> EdgeAbsCurve[kMat]
      |>
    ]
  ]

CurveForConfig[records_List, key_String, yKey_String] :=
  SortBy[
    ({#["m"], #["m"] /. _?NumericQ :> #[yKey]} & /@
      Select[records, #["ConfigKey"] === key && NumericQ[#[yKey]] &&
          #[yKey] > 0 &]) /. {x_, y_} :> {x, y},
    First
  ]

PlotRateScan[records_List, configs_List, yKey_String, yLabel_String,
    outPath_String, title_String] :=
  Module[{keys, curves, colors, labels, plot},
    keys = Lookup[configs, "Key"];
    curves = (CurveForConfig[records, #, yKey] &) /@ keys;
    colors = Lookup[configs, "Color"];
    labels = Lookup[configs, "Label"];
    plot = ListLogPlot[
      curves,
      Joined -> True,
      PlotStyle -> (Directive[#, Thick] & /@ colors),
      PlotLegends -> Placed[LineLegend[colors, labels], Right],
      Frame -> True,
      FrameLabel -> {"m = t1 - t2  (m < 0: topological OBC)", yLabel},
      PlotLabel -> title,
      GridLines -> {{0}, None},
      ImageSize -> 980,
      PlotRange -> All
    ];
    Export[outPath, plot, ImageResolution -> 170];
    plot
  ]

PlotRatioScan[records_List, configs_List, outPath_String] :=
  Module[{absMList, keys, colors, labels, ratioFor, curves, plot},
    absMList = Sort @ DeleteDuplicates[Abs[Select[Lookup[records, "m"], # != 0 &]]];
    keys = Lookup[configs, "Key"];
    colors = Lookup[configs, "Color"];
    labels = Lookup[configs, "Label"];
    ratioFor[key_, mm_] := Module[{neg, pos},
      neg = SelectFirst[records,
        #["ConfigKey"] === key && Abs[#["m"] + mm] < 10^-12 &,
        Missing["NotFound"]
      ];
      pos = SelectFirst[records,
        #["ConfigKey"] === key && Abs[#["m"] - mm] < 10^-12 &,
        Missing["NotFound"]
      ];
      If[AssociationQ[neg] && AssociationQ[pos] &&
          NumericQ[neg["JmmPerPhoton"]] && NumericQ[pos["JmmPerPhoton"]] &&
          pos["JmmPerPhoton"] > 0,
        {mm, neg["JmmPerPhoton"]/pos["JmmPerPhoton"]},
        Nothing
      ]
    ];
    curves = Table[ratioFor[key, mm], {key, keys}, {mm, absMList}];
    plot = ListLogPlot[
      curves,
      Joined -> True,
      PlotMarkers -> Automatic,
      PlotStyle -> (Directive[#, Thick] & /@ colors),
      PlotLegends -> Placed[LineLegend[colors, labels], Right],
      Frame -> True,
      FrameLabel -> {
        "|m|",
        "(J_mm/N_coh at m=-|m|)/(J_mm/N_coh at m=+|m|)"
      },
      PlotLabel -> "topological sign asymmetry at fixed bulk gap |m|",
      GridLines -> {None, {1}},
      ImageSize -> 980,
      PlotRange -> All
    ];
    Export[outPath, plot, ImageResolution -> 170];
    plot
  ]

PlotGapDiagnostics[gapRecords_List, outPath_String] :=
  Module[{curves, labels, colors, plot},
    curves = {
      SortBy[
        {#["m"], Max[#["BulkGapExcludingEdges"], 10^-12]} & /@
          Select[gapRecords, #["BC"] === "PBC" &],
        First
      ],
      SortBy[
        {#["m"], Max[#["LowestGap"], 10^-12]} & /@
          Select[gapRecords, #["BC"] === "OBC" &],
        First
      ],
      SortBy[
        {#["m"], Max[#["BulkGapExcludingEdges"], 10^-12]} & /@
          Select[gapRecords, #["BC"] === "OBC" &],
        First
      ]
    };
    labels = {
      "PBC bulk gap",
      "OBC lowest gap (edge modes included)",
      "OBC bulk gap (edge modes skipped)"
    };
    colors = {RGBColor[0.1, 0.28, 0.75], RGBColor[0.82, 0.22, 0.12],
      RGBColor[0.45, 0.20, 0.65]};
    plot = ListLogPlot[
      curves,
      Joined -> True,
      PlotStyle -> (Directive[#, Thick] & /@ colors),
      PlotLegends -> Placed[LineLegend[colors, labels], Right],
      Frame -> True,
      FrameLabel -> {"m = t1 - t2", "single-particle gap"},
      PlotLabel -> "bulk gap closing versus OBC edge-mode near-zero gap",
      GridLines -> {{0}, None},
      ImageSize -> 980,
      PlotRange -> All
    ];
    Export[outPath, plot, ImageResolution -> 170];
    plot
  ]

PlotEdgeWeight[gapRecords_List, outPath_String] :=
  Module[{curves, labels, colors, plot},
    curves = {
      SortBy[
        {#["m"], #["LowestEdgeWeight"]} & /@
          Select[gapRecords, #["BC"] === "OBC" &],
        First
      ],
      SortBy[
        {#["m"], #["LowestEdgeWeight"]} & /@
          Select[gapRecords, #["BC"] === "PBC" &],
        First
      ]
    };
    labels = {"OBC lowest modes", "PBC lowest modes"};
    colors = {RGBColor[0.82, 0.22, 0.12], RGBColor[0.1, 0.28, 0.75]};
    plot = ListLinePlot[
      curves,
      Joined -> True,
      PlotMarkers -> Automatic,
      PlotStyle -> (Directive[#, Thick] & /@ colors),
      PlotLegends -> Placed[LineLegend[colors, labels], Right],
      Frame -> True,
      FrameLabel -> {"m = t1 - t2", "boundary-site weight of lowest modes"},
      PlotLabel -> "edge localization separates topology from gap closing",
      GridLines -> {{0}, None},
      ImageSize -> 980,
      PlotRange -> All
    ];
    Export[outPath, plot, ImageResolution -> 170];
    plot
  ]

PlotKernelCurves[records_List, curveKey_String, selectedKeys_List,
    outPath_String, title_String, yLabel_String, configs_List] :=
  Module[{selected, curves, labels, colorAssoc, colors, styles, plot},
    selected = Select[records, MemberQ[selectedKeys, #["ConfigKey"]] &];
    selected = SortBy[selected, {#["ConfigKey"] &, #["m"] &}];
    curves = Select[#, NumericQ[#[[1]]] && NumericQ[#[[2]]] &&
          #[[1]] > 0 && #[[2]] > 0 &] & /@ Lookup[selected, curveKey];
    labels = (#[["ConfigLabel"]] <> ", m=" <>
        ToString[NumberForm[#[["m"]], {5, 3}]]) & /@ selected;
    colorAssoc = AssociationThread[Lookup[configs, "Key"] -> Lookup[configs, "Color"]];
    colors = Lookup[colorAssoc, Lookup[selected, "ConfigKey"]];
    styles = MapThread[
      Directive[#1, Thick, If[#2["m"] < 0, Dashing[{}], Dashing[{0.025, 0.015}]]] &,
      {colors, selected}
    ];
    plot = ListLogLogPlot[
      curves,
      Joined -> True,
      PlotStyle -> styles,
      PlotLegends -> Placed[LineLegend[styles, labels], Right],
      Frame -> True,
      FrameLabel -> {"cell distance r", yLabel},
      PlotLabel -> title,
      ImageSize -> 1020,
      PlotRange -> All
    ];
    Export[outPath, plot, ImageResolution -> 170];
    plot
  ]

PlotKernelHeatmap[record_Association, outPath_String] :=
  Module[{kMat, floor, plot},
    kMat = record["JKernelMatrix"];
    floor = Max[Abs[kMat]] 10^-12;
    plot = MatrixPlot[
      Log10[Abs[kMat] + floor],
      PlotLegends -> Automatic,
      Frame -> True,
      FrameLabel -> {"j", "i"},
      PlotLabel -> record["ConfigLabel"] <> ", m=" <>
        ToString[NumberForm[record["m"], {5, 3}]] <>
        ", log10 |K_ij^(J)|",
      ImageSize -> 760
    ];
    Export[outPath, plot, ImageResolution -> 170];
    plot
  ]

ExportTableCSV[path_String, rows_List, keys_List] :=
  Export[path, Prepend[(Lookup[#, keys] & /@ rows), keys], "CSV"]

RunGapVsTopologyStructureFactorDecomposition[] := Module[
  {nCell = 64, g0 = 0.9, gamma = 0.02, r0 = 0.5,
   mAbsList, mList, configs, outRoot, outDir, rateRecords,
   gapRecords, kernelMList, kernelRecords, kernelSummaryRows,
   ratioRows, keysForRateCSV, keysForGapCSV, keysForKernelCSV,
   repNeg, repPos},

  mAbsList = {0.015, 0.02, 0.03, 0.045, 0.06, 0.09, 0.12, 0.18,
    0.26, 0.36};
  mList = Join[-Reverse[mAbsList], mAbsList];

  configs = {
    <|"Key" -> "pbc_bulk_pi", "BC" -> "PBC",
      "Label" -> "PBC bulk pi drive", "DriveClass" -> "bulk",
      "Color" -> RGBColor[0.10, 0.28, 0.75],
      "Strategy" -> <|"Name" -> "pbc_bulk_pi", "Drive" -> "Alternating",
        "Loss" -> "Uniform", "Readout" -> "All"|>|>,
    <|"Key" -> "obc_bulk_pi", "BC" -> "OBC",
      "Label" -> "OBC bulk pi drive", "DriveClass" -> "bulk",
      "Color" -> RGBColor[0.45, 0.20, 0.65],
      "Strategy" -> <|"Name" -> "obc_bulk_pi", "Drive" -> "Alternating",
        "Loss" -> "Uniform", "Readout" -> "All"|>|>,
    <|"Key" -> "pbc_two_site", "BC" -> "PBC",
      "Label" -> "PBC two-site drive", "DriveClass" -> "local",
      "Color" -> RGBColor[0.35, 0.35, 0.35],
      "Strategy" -> <|"Name" -> "pbc_two_site", "Drive" -> "BothBoundarySites",
        "Loss" -> "Uniform", "Readout" -> "All"|>|>,
    <|"Key" -> "obc_boundary", "BC" -> "OBC",
      "Label" -> "OBC boundary drive", "DriveClass" -> "local",
      "Color" -> RGBColor[0.85, 0.25, 0.10],
      "Strategy" -> <|"Name" -> "obc_boundary", "Drive" -> "BothBoundarySites",
        "Loss" -> "Uniform", "Readout" -> "Edges"|>|>
  };

  outRoot = FileNameJoin[{Directory[], "topological_strategy_outputs",
      "gap_vs_topology_structure_factor"}];
  CreateDirectory[outRoot, CreateIntermediateDirectories -> True];
  outDir = FileNameJoin[{outRoot,
      DateString[{"Year", "Month", "Day", "_", "Hour", "Minute", "Second"}]}];
  CreateDirectory[outDir, CreateIntermediateDirectories -> True];

  Print["Output directory: ", outDir];
  Print["N=", nCell, ", g=", g0, ", gamma=", gamma, ", r0=", r0];

  Print["Computing rate scans ..."];
  rateRecords = Flatten[
    Table[
      ComputeRateRecord[nCell, g0, mm, gamma, r0, cfg],
      {cfg, configs}, {mm, mList}
    ],
    1
  ];

  Print["Computing Hamiltonian gap diagnostics ..."];
  gapRecords = Flatten[
    Table[
      HamiltonianDiagnostics[nCell, g0, mm, bc],
      {bc, {"PBC", "OBC"}}, {mm, mList}
    ],
    1
  ];

  Print["Computing representative dynamic kernels ..."];
  kernelMList = {-0.06, 0.06};
  kernelRecords = Flatten[
    Table[
      ComputeKernelRecord[nCell, g0, mm, gamma, r0, cfg],
      {cfg, configs}, {mm, kernelMList}
    ],
    1
  ];

  keysForRateCSV = {"ConfigKey", "ConfigLabel", "BC", "DriveClass", "m",
    "Gamma", "Jmm", "Ncoh", "JmmPerPhoton", "Jgg", "JggPerPhoton"};
  keysForGapCSV = {"BC", "m", "Theta1", "Theta2", "LowestGap",
    "BulkGapExcludingEdges", "LowestEdgeWeight"};
  keysForKernelCSV = {"ConfigKey", "ConfigLabel", "BC", "DriveClass", "m",
    "Gamma", "Jmm", "Ncoh", "JmmPerPhoton", "SumJKernel",
    "JKernelRelativeError"};
  ExportTableCSV[FileNameJoin[{outDir, "rate_scan_summary.csv"}],
    rateRecords, keysForRateCSV];
  ExportTableCSV[FileNameJoin[{outDir, "gap_diagnostics_summary.csv"}],
    gapRecords, keysForGapCSV];
  kernelSummaryRows = KeyDrop[#, {"CMatrix", "JKernelMatrix", "BulkCCurve",
        "EdgeCCurve", "BulkKCurve", "EdgeKCurve"}] & /@ kernelRecords;
  ExportTableCSV[FileNameJoin[{outDir, "kernel_summary.csv"}],
    kernelSummaryRows, keysForKernelCSV];
  Export[FileNameJoin[{outDir, "kernel_records.wl"}], kernelRecords, "WL"];

  Print["Plotting scans ..."];
  PlotRateScan[rateRecords, configs, "JmmPerPhoton",
    "J_mm / N_coh",
    FileNameJoin[{outDir, "Jmm_per_photon_vs_m_gap_vs_topology.png"}],
    "steady Global QFI rate per coherent photon"];
  PlotRateScan[rateRecords, configs, "Jmm",
    "J_mm",
    FileNameJoin[{outDir, "Jmm_vs_m_gap_vs_topology.png"}],
    "steady Global QFI rate"];
  PlotRatioScan[rateRecords, configs,
    FileNameJoin[{outDir, "topological_sign_ratio_per_photon.png"}]];
  PlotGapDiagnostics[gapRecords,
    FileNameJoin[{outDir, "gap_diagnostics_vs_m.png"}]];
  PlotEdgeWeight[gapRecords,
    FileNameJoin[{outDir, "edge_mode_weight_vs_m.png"}]];

  Print["Plotting dynamic structure-factor kernels ..."];
  PlotKernelCurves[kernelRecords, "BulkKCurve",
    {"pbc_bulk_pi", "obc_bulk_pi"},
    FileNameJoin[{outDir, "bulk_dynamic_kernel_pm006.png"}],
    "bulk dynamic kernel: gap-closing part is almost sign-symmetric",
    "|K_ij^(J)| averaged over bulk pairs",
    configs];
  PlotKernelCurves[kernelRecords, "EdgeKCurve",
    {"pbc_two_site", "obc_boundary"},
    FileNameJoin[{outDir, "edge_dynamic_kernel_pm006.png"}],
    "edge dynamic kernel: OBC boundary drive isolates topology",
    "|K_1,1+r^(J)|",
    configs];
  PlotKernelCurves[kernelRecords, "BulkCCurve",
    {"pbc_bulk_pi", "obc_bulk_pi"},
    FileNameJoin[{outDir, "bulk_static_Cmm_pm006.png"}],
    "equal-time C_mm is short-ranged compared with the dynamic kernel",
    "|C_mm(i,i+r)| averaged over bulk pairs",
    configs];
  PlotKernelCurves[kernelRecords, "EdgeCCurve",
    {"pbc_two_site", "obc_boundary"},
    FileNameJoin[{outDir, "edge_static_Cmm_pm006.png"}],
    "equal-time edge C_mm control",
    "|C_mm(1,1+r)|",
    configs];

  repNeg = SelectFirst[kernelRecords,
    #["ConfigKey"] === "obc_boundary" && Abs[#["m"] + 0.06] < 10^-12 &];
  repPos = SelectFirst[kernelRecords,
    #["ConfigKey"] === "obc_boundary" && Abs[#["m"] - 0.06] < 10^-12 &];
  PlotKernelHeatmap[repNeg,
    FileNameJoin[{outDir, "heatmap_obc_boundary_m_neg006.png"}]];
  PlotKernelHeatmap[repPos,
    FileNameJoin[{outDir, "heatmap_obc_boundary_m_pos006.png"}]];

  Export[
    FileNameJoin[{outDir, "README.txt"}],
    StringRiffle[
      {
        "Structure-factor decomposition for SSH continuous-measurement QFI.",
        "Negative m is the OBC topological phase because |t1| < |t2|.",
        "Bulk pi drive under PBC/OBC diagnoses the bulk gap-closing contribution.",
        "Two-site local drive under PBC is the no-edge control for OBC boundary drive.",
        "K_ij^(J) is the time-integrated dynamic structure factor whose double sum is J_mm.",
        "Equal-time C_mm is exported as a control and is not the main source of the long-time QFI enhancement.",
        "Parameters: N=" <> ToString[nCell] <> ", g=" <> ToString[g0] <>
          ", gamma=" <> ToString[gamma] <> ", r0=" <> ToString[r0] <> "."
      },
      "\n"
    ],
    "Text"
  ];

  Print["Done. Output directory: ", outDir];
  outDir
]

If[! TrueQ[$GapVsTopologyNoAutoRun],
  RunGapVsTopologyStructureFactorDecomposition[]
]

