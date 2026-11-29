$SSHCMRunDemo = False;
$TopologicalStrategyNoAutoRun = True;
$SSHBoundaryCondition = "OBC";

scriptDir = If[
  StringQ[$InputFileName] && $InputFileName =!= "" && FileExistsQ[$InputFileName],
  DirectoryName[$InputFileName],
  Directory[]
];
SetDirectory[scriptDir];
Get["compare_topological_drive_measurement_strategies.wl"];

ClearAll[
  ColorSeries, SafeNumberString, FixedTotalDriveXProfile,
  ComputeRGScaledQFIRecord, ReferencePowerCurve,
  PlotRGScalingChecks, RunRGScalingLimitQFICheck
];

ColorSeries[n_Integer] := ColorData["LakeColors"] /@
  If[n == 1, {0.5}, Subdivide[0.05, 0.95, n - 1]]

SafeNumberString[x_?NumericQ] := StringReplace[
  StringTrim @ ToString[
    NumberForm[N[x], {8, 4}, NumberPadding -> {"", "0"}],
    OutputForm
  ],
  {" " -> "", "." -> "p", "-" -> "m"}
]

FixedTotalDriveXProfile[
    nCell_Integer, t1_?NumericQ, t2_?NumericQ,
    r0_?NumericQ, driveKey_String] :=
  Module[{profiles, raw},
    profiles = EdgeProfiles[nCell, t1, t2];
    raw = Lookup[profiles, driveKey, profiles["BothEdges"]];
    NormalizeProfile[raw, r0]
  ]

ComputeRGScaledQFIRecord[
    nCell_Integer, g0_?NumericQ, mu_?NumericQ, kappa_?NumericQ,
    r0_?NumericQ, tauList_List, driveKey_String,
    gammaMode_String:"Scaled"] :=
  Module[{v = g0, m0, gam, t1, t2, sig, dim, rates, xmat, xPart,
      rvec, phiSS, km, pplus, u, vv, evals, evecs, vmat,
      coeffLeft, coeffRight, modeWeights, qCurve, jmm, nCoh,
      tList, gammaLabel},

    m0 = mu v/nCell;
    gam = If[gammaMode === "Fixed", kappa, kappa v/nCell];
    gammaLabel = If[gammaMode === "Fixed",
      "fixed gamma=" <> ToString[kappa],
      "scaled kappa=" <> ToString[kappa]
    ];
    t1 = g0 + m0/2;
    t2 = g0 - m0/2;

    sig = MakeSigma[2 nCell];
    dim = 4 nCell;
    rates = ConstantArray[gam, 2 nCell];
    xmat = MakeXWithLossRates[nCell, t1, t2, rates];
    xPart = FixedTotalDriveXProfile[nCell, t1, t2, r0, driveKey];
    rvec = MakeDriveRByProfile[xPart];
    phiSS = ComputePhiSS[xmat, sig, rvec];
    km = MakeKm[nCell];
    pplus = (IdentityMatrix[dim] + I sig)/2;
    u = km . phiSS;
    vv = pplus . u;

    {evals, evecs} = Eigensystem[N[xmat + 0. I]];
    vmat = Transpose[evecs];
    coeffLeft = N[u . vmat];
    coeffRight = LinearSolve[vmat, N[vv]];
    modeWeights = coeffLeft coeffRight;

    jmm = -8 Re @ Total[modeWeights/evals];
    nCoh = Re[phiSS . phiSS]/2;
    tList = (nCell/v) tauList;
    qCurve = Table[
      Module[{tt = N[t], tau = N[tauList[[i]]], q},
        q = 8 Re @ Total[
          modeWeights *
            ((Exp[evals tt] - 1 - evals tt)/(evals^2))
        ];
        {tau, If[NumericQ[q] && q > 0, q, Indeterminate],
          If[NumericQ[q] && q > 0, q/nCell^4, Indeterminate]}
      ],
      {i, 1, Length[tList]}, {t, {tList[[i]]}}
    ] // Flatten[#, 1] &;

    <|
      "N" -> nCell,
      "L" -> nCell,
      "g" -> g0,
      "v" -> v,
      "mu" -> mu,
      "kappa" -> kappa,
      "gamma" -> gam,
      "GammaMode" -> gammaMode,
      "GammaLabel" -> gammaLabel,
      "m" -> m0,
      "Theta1" -> t1,
      "Theta2" -> t2,
      "DriveKey" -> driveKey,
      "DriveNorm" -> Norm[xPart],
      "Jmm" -> jmm,
      "JmmScaledL3" -> jmm/nCell^3,
      "Ncoh" -> nCoh,
      "NcohScaledL2" -> nCoh/nCell^2,
      "JmmPerPhoton" -> If[nCoh > 0, jmm/nCoh, Indeterminate],
      "JmmPerPhotonScaledL" ->
        If[nCoh > 0, (jmm/nCoh)/nCell, Indeterminate],
      "QCurve" -> qCurve,
      "QScaledCurve" -> Select[qCurve[[All, {1, 3}]],
        NumericQ[#[[2]]] && #[[2]] > 0 &]
    |>
  ]

ReferencePowerCurve[data_List, power_?NumericQ] :=
  Module[{clean, ref, x0, y0},
    clean = Select[data, #[[1]] > 0 && #[[2]] > 0 &];
    If[Length[clean] == 0, Return[{}]];
    ref = clean[[Ceiling[Length[clean]/2]]];
    {x0, y0} = ref;
    ({#[[1]], y0 (#[[1]]/x0)^power} & /@ clean)
  ]

PlotRGScalingChecks[scaledRecords_List, fixedGammaRecords_List,
    outDir_String] :=
  Module[{nVals, colors, scaledByN, qCurves, qLabels, qPlot,
      jData, nData, effData, jPlot, nPlot, effPlot, fixedJData,
      compareJPlot, rawJData, rawJPlot, refL3, refL},

    nVals = scaledRecords[[All, "N"]];
    colors = ColorSeries[Length[scaledRecords]];
    qCurves = scaledRecords[[All, "QScaledCurve"]];
    qLabels = ("L=" <> ToString[#]) & /@ nVals;

    qPlot = ListLinePlot[
      qCurves,
      Joined -> True,
      PlotStyle -> (Directive[#, Thick] & /@ colors),
      PlotLegends -> Placed[qLabels, Right],
      ScalingFunctions -> {"Log", "Log"},
      Frame -> True,
      FrameLabel -> {"tau = v t / L", "Q_mm(tau L/v, L) / L^4"},
      PlotRange -> All,
      ImageSize -> 980,
      PlotLabel -> "RG scaling collapse: fixed mu=mL/v and kappa=gamma L/v"
    ];
    Export[FileNameJoin[{outDir, "rg_Qmm_over_L4_vs_tau.png"}],
      qPlot, ImageResolution -> 170];

    jData = ({#["N"], #["JmmScaledL3"]} & /@ scaledRecords);
    nData = ({#["N"], #["NcohScaledL2"]} & /@ scaledRecords);
    effData = ({#["N"], #["JmmPerPhotonScaledL"]} & /@ scaledRecords);
    rawJData = ({#["N"], #["Jmm"]} & /@ scaledRecords);
    refL3 = ReferencePowerCurve[rawJData, 3];
    refL = ReferencePowerCurve[({#["N"], #["JmmPerPhoton"]} & /@ scaledRecords), 1];

    jPlot = ListLogLogPlot[
      {jData},
      Joined -> True,
      PlotStyle -> {Directive[ColorData["LakeColors"][0.75], Thick]},
      PlotMarkers -> Automatic,
      Frame -> True,
      FrameLabel -> {"L", "J_mm / L^3"},
      PlotRange -> All,
      ImageSize -> 820,
      PlotLabel -> "Scaled rate should approach constant"
    ];
    Export[FileNameJoin[{outDir, "rg_Jmm_over_L3.png"}],
      jPlot, ImageResolution -> 170];

    nPlot = ListLogLogPlot[
      {nData},
      Joined -> True,
      PlotStyle -> {Directive[ColorData["LakeColors"][0.55], Thick]},
      PlotMarkers -> Automatic,
      Frame -> True,
      FrameLabel -> {"L", "N_coh / L^2"},
      PlotRange -> All,
      ImageSize -> 820,
      PlotLabel -> "Fixed total drive: N_coh scales as L^2"
    ];
    Export[FileNameJoin[{outDir, "rg_Ncoh_over_L2.png"}],
      nPlot, ImageResolution -> 170];

    effPlot = ListLogLogPlot[
      {({#["N"], #["JmmPerPhoton"]} & /@ scaledRecords), refL},
      Joined -> True,
      PlotStyle -> {
        Directive[ColorData["LakeColors"][0.35], Thick],
        Directive[GrayLevel[0.35], Dashed, Thick]
      },
      PlotLegends -> Placed[{"J_mm/N_coh", "reference proportional to L"}, Right],
      Frame -> True,
      FrameLabel -> {"L", "J_mm / N_coh"},
      PlotRange -> All,
      ImageSize -> 820,
      PlotLabel -> "Per-photon efficiency grows approximately as L"
    ];
    Export[FileNameJoin[{outDir, "rg_per_photon_efficiency_vs_L.png"}],
      effPlot, ImageResolution -> 170];

    rawJPlot = ListLogLogPlot[
      {rawJData, refL3},
      Joined -> True,
      PlotStyle -> {
        Directive[ColorData["LakeColors"][0.75], Thick],
        Directive[GrayLevel[0.35], Dashed, Thick]
      },
      PlotLegends -> Placed[{"J_mm", "reference proportional to L^3"}, Right],
      Frame -> True,
      FrameLabel -> {"L", "J_mm"},
      PlotRange -> All,
      ImageSize -> 820,
      PlotLabel -> "Raw rate in the RG scaling limit"
    ];
    Export[FileNameJoin[{outDir, "rg_raw_Jmm_vs_L.png"}],
      rawJPlot, ImageResolution -> 170];

    fixedJData = ({#["N"], #["JmmScaledL3"]} & /@ fixedGammaRecords);
    compareJPlot = ListLogLogPlot[
      {jData, fixedJData},
      Joined -> True,
      PlotStyle -> {
        Directive[ColorData["LakeColors"][0.8], Thick],
        Directive[ColorData["LakeColors"][0.25], Thick]
      },
      PlotLegends -> Placed[
        {"scaled gamma: gamma L/v fixed", "fixed gamma: gamma constant"},
        Right
      ],
      Frame -> True,
      FrameLabel -> {"L", "J_mm / L^3"},
      PlotRange -> All,
      ImageSize -> 900,
      PlotLabel -> "Fixed gamma leaves the RG scaling window"
    ];
    Export[FileNameJoin[{outDir, "rg_scaled_gamma_vs_fixed_gamma.png"}],
      compareJPlot, ImageResolution -> 170];

    <|
      "QCollapse" -> qPlot,
      "JScaled" -> jPlot,
      "NScaled" -> nPlot,
      "Efficiency" -> effPlot,
      "RawJ" -> rawJPlot,
      "ScaledVsFixedGamma" -> compareJPlot
    |>
  ]

RunRGScalingLimitQFICheck[] := Module[
  {g0 = 0.9, v, mu = -1., kappa = 1., fixedGamma = 0.02,
   r0 = 0.5, driveKey = "BothEdges", nList, tauList,
   outRoot, outDir, scaledRecords, fixedGammaRecords, plots, rows},

  v = g0;
  nList = {24, 32, 48, 64, 96};
  tauList = LogSpacedGrid[0.05, 80., 140];

  outRoot = FileNameJoin[{Directory[], "topological_strategy_outputs",
      "rg_scaling_limit_qfi"}];
  If[!DirectoryQ[outRoot],
    CreateDirectory[outRoot, CreateIntermediateDirectories -> True]
  ];
  outDir = FileNameJoin[{outRoot,
      DateString[{"Year", "Month", "Day", "_", "Hour", "Minute", "Second"}]}];
  CreateDirectory[outDir, CreateIntermediateDirectories -> True];

  Print["Output directory: ", outDir];
  Print["RG scaling limit: mu=mL/v=", mu, ", kappa=gamma L/v=", kappa,
    ", drive=", driveKey, ", fixed total drive norm r0=", r0];

  scaledRecords = Table[
    Print["\n--- scaled gamma record, L=", nCell, " ---"];
    ComputeRGScaledQFIRecord[
      nCell, g0, mu, kappa, r0, tauList, driveKey, "Scaled"
    ],
    {nCell, nList}
  ];

  fixedGammaRecords = Table[
    Print["\n--- fixed gamma record, L=", nCell, " ---"];
    ComputeRGScaledQFIRecord[
      nCell, g0, mu, fixedGamma, r0, tauList, driveKey, "Fixed"
    ],
    {nCell, nList}
  ];

  plots = PlotRGScalingChecks[scaledRecords, fixedGammaRecords, outDir];

  rows = Join[
    ({#["GammaMode"], #["N"], #["mu"], #["kappa"], #["m"],
        #["gamma"], #["DriveNorm"], #["Jmm"], #["JmmScaledL3"],
        #["Ncoh"], #["NcohScaledL2"], #["JmmPerPhoton"],
        #["JmmPerPhotonScaledL"]} & /@ scaledRecords),
    ({#["GammaMode"], #["N"], #["mu"], fixedGamma, #["m"],
        #["gamma"], #["DriveNorm"], #["Jmm"], #["JmmScaledL3"],
        #["Ncoh"], #["NcohScaledL2"], #["JmmPerPhoton"],
        #["JmmPerPhotonScaledL"]} & /@ fixedGammaRecords)
  ];
  Export[
    FileNameJoin[{outDir, "rg_scaling_summary.csv"}],
    Prepend[
      rows,
      {"GammaMode", "L", "mu", "kappa_or_fixed_gamma", "m", "gamma",
       "DriveNorm", "Jmm", "JmmOverL3", "Ncoh", "NcohOverL2",
       "JmmPerPhoton", "JmmPerPhotonOverL"}
    ],
    "CSV"
  ];

  Put[
    <|
      "g" -> g0,
      "v" -> v,
      "mu" -> mu,
      "kappa" -> kappa,
      "fixedGamma" -> fixedGamma,
      "R0" -> r0,
      "DriveKey" -> driveKey,
      "DriveNormalization" -> "fixed total x-quadrature drive norm",
      "BoundaryCondition" -> "OBC",
      "NList" -> nList,
      "TauList" -> tauList,
      "ScaledGammaRecords" -> scaledRecords,
      "FixedGammaRecords" -> fixedGammaRecords,
      "OutputDirectory" -> outDir,
      "Note" -> "Checks the RG finite-size scaling limit mL/v fixed, gamma L/v fixed, t v/L fixed. With fixed total drive norm, predictions are Jmm~L^3, Ncoh~L^2, Qmm(t=L tau/v)~L^4, Jmm/Ncoh~L."
    |>,
    FileNameJoin[{outDir, "rg_scaling_data.wl"}]
  ];

  Print["Finished RG scaling limit QFI check: ", outDir];
  outDir
]

RunRGScalingLimitQFICheck[];
