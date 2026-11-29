(* ::Package:: *)

(* ============================================================
   calibrate_global_qfi_structure_vs_fidelity.wl

   Cross-check Global QFI computed in two independent ways:
     A. structure-factor triangular integration
     B. fidelity finite difference from the general quadratic
        Gaussian closed equations for eta, m and V

   This is intended as a calibration script.  Keep N modest first;
   the fidelity path propagates a full 2M x 2M covariance.
   ============================================================ *)

$TopologicalStrategyNoAutoRun = True;

scriptDir = If[
  StringQ[$InputFileName] && $InputFileName =!= "" && FileExistsQ[$InputFileName],
  DirectoryName[$InputFileName],
  Directory[]
];
SetDirectory[scriptDir];
Get["compare_topological_drive_measurement_strategies.wl"];

ClearAll[
  CalibrationStrategy, GlobalFidelityEtaPath, GlobalQFIMCurveFidelity,
  GlobalFidelityMMCurve,
  MMColumn, CompareStructureAndFidelityGlobalQFI, RunGlobalQFICalibration
];

CalibrationStrategy[] := <|
  "Name" -> "edge_profile_uniform_loss_edge_readout",
  "Label" -> "edge-profile drive/readout, uniform loss",
  "Drive" -> "BothEdges",
  "Loss" -> "Uniform",
  "Readout" -> "EdgeProfile"
|>

GlobalFidelityEtaPath[
    nCell_Integer,
    t1L_?NumericQ, t2L_?NumericQ,
    t1R_?NumericQ, t2R_?NumericQ,
    gam_?NumericQ, r0_?NumericQ,
    tMax_?NumericQ, nStep_Integer,
    strategy_Association] :=
  Module[{mSite = 2 nCell, dim, sig, rates, hL, hR,
          hbar, dH, rL, rR, rbar, dr, mr, xmat, ymat,
          times, dtMain, subSteps = 4, dtSub,
          deriv, rk4Step, state, path, k},

    dim = 2 mSite;
    sig = MakeSigma[mSite];

    (* Keep the physical output coupling fixed at the midpoint for this
       calibration.  This matches the usual parameter-estimation setting:
       theta changes the Hamiltonian, not the monitored bath. *)
    rates = LossRateProfile[nCell, gam, Join[strategy,
      <|"T1ForLoss" -> (t1L + t1R)/2., "T2ForLoss" -> (t2L + t2R)/2.|>]];

    hL = MakeH[nCell, t1L, t2L];
    hR = MakeH[nCell, t1R, t2R];
    hbar = (hL + hR)/2.;
    dH = hL - hR;

    rL = MakeDriveRByProfile[DriveXProfile[nCell, t1L, t2L, r0, strategy]];
    rR = MakeDriveRByProfile[DriveXProfile[nCell, t1R, t2R, r0, strategy]];
    rbar = (rL + rR)/2.;
    dr = rL - rR;

    mr = DiagonalMatrix[Join[rates, rates]/2.];
    xmat = sig . hbar - mr;
    ymat = -sig . mr . sig;
    times = TimeGrid[tMax, nStep];
    dtMain = N[tMax/nStep];
    dtSub = N[dtMain/subSteps];

    deriv[m_, v_, eta_] :=
      Module[{dm, dv, deta},
        dm = xmat . m + sig . rbar - I v . (dH . m + dr);
        dv = xmat . v + v . Transpose[xmat] + ymat -
          I v . dH . v + (I/4.) Transpose[sig] . dH . sig;
        deta = I (dr . m + 0.5 m . (dH . m) + 0.5 Tr[dH . v]);
        {dm, dv, deta}
      ];

    rk4Step[{m_, v_, eta_}, h_] :=
      Module[{k1, k2, k3, k4},
        k1 = deriv[m, v, eta];
        k2 = deriv[
          m + (h/2.) k1[[1]],
          v + (h/2.) k1[[2]],
          eta + (h/2.) k1[[3]]
        ];
        k3 = deriv[
          m + (h/2.) k2[[1]],
          v + (h/2.) k2[[2]],
          eta + (h/2.) k2[[3]]
        ];
        k4 = deriv[
          m + h k3[[1]],
          v + h k3[[2]],
          eta + h k3[[3]]
        ];
        {
          m + (h/6.) (k1[[1]] + 2 k2[[1]] + 2 k3[[1]] + k4[[1]]),
          v + (h/6.) (k1[[2]] + 2 k2[[2]] + 2 k3[[2]] + k4[[2]]),
          eta + (h/6.) (k1[[3]] + 2 k2[[3]] + 2 k3[[3]] + k4[[3]])
        }
      ];

    state = {
      ConstantArray[0. + 0. I, dim],
      0.5 IdentityMatrix[dim] + 0. I,
      0. + 0. I
    };
    path = ConstantArray[0., {nStep + 1, 2}];
    path[[1]] = {times[[1]], 0.};

    Do[
      Do[
        state = rk4Step[state, dtSub],
        {sub, 1, subSteps}
      ];
      path[[k + 1]] = {times[[k + 1]], Re[state[[3]]]},
      {k, 1, nStep}
    ];

    path
  ]

GlobalQFIMCurveFidelity[
    nCell_Integer, t1_?NumericQ, t2_?NumericQ, gam_?NumericQ,
    r0_?NumericQ, tMax_?NumericQ, nStep_Integer,
    strategy_Association, delta_:10^-3] :=
  Module[{times, eta, eta11pp, eta11pm, eta11mp, eta11mm,
          eta22pp, eta22pm, eta22mp, eta22mm,
          eta12pp, eta12pm, eta12mp, eta12mm,
          q11, q12, q22},

    eta[a1L_, a2L_, a1R_, a2R_] :=
      GlobalFidelityEtaPath[nCell, a1L, a2L, a1R, a2R, gam, r0,
        tMax, nStep, strategy][[All, 2]];

    times = TimeGrid[tMax, nStep];

    eta11pp = eta[t1 + delta, t2, t1 + delta, t2];
    eta11pm = eta[t1 + delta, t2, t1 - delta, t2];
    eta11mp = eta[t1 - delta, t2, t1 + delta, t2];
    eta11mm = eta[t1 - delta, t2, t1 - delta, t2];

    eta22pp = eta[t1, t2 + delta, t1, t2 + delta];
    eta22pm = eta[t1, t2 + delta, t1, t2 - delta];
    eta22mp = eta[t1, t2 - delta, t1, t2 + delta];
    eta22mm = eta[t1, t2 - delta, t1, t2 - delta];

    eta12pp = eta[t1 + delta, t2, t1, t2 + delta];
    eta12pm = eta[t1 + delta, t2, t1, t2 - delta];
    eta12mp = eta[t1 - delta, t2, t1, t2 + delta];
    eta12mm = eta[t1 - delta, t2, t1, t2 - delta];

    q11 = -4 (eta11pp - eta11pm - eta11mp + eta11mm)/(4 delta^2);
    q22 = -4 (eta22pp - eta22pm - eta22mp + eta22mm)/(4 delta^2);
    q12 = -4 (eta12pp - eta12pm - eta12mp + eta12mm)/(4 delta^2);

    Transpose[{times, q11, q12, q22}]
  ]

GlobalFidelityMMCurve[
    nCell_Integer, t1_?NumericQ, t2_?NumericQ, gam_?NumericQ,
    r0_?NumericQ, tMax_?NumericQ, nStep_Integer,
    strategy_Association, delta_:10^-3] :=
  Module[{times, etaPlusMinus, etaMinusPlus, qmm},
    times = TimeGrid[tMax, nStep];
    etaPlusMinus = GlobalFidelityEtaPath[
      nCell,
      t1 + delta/4., t2 - delta/4.,
      t1 - delta/4., t2 + delta/4.,
      gam, r0, tMax, nStep, strategy
    ];
    etaMinusPlus = GlobalFidelityEtaPath[
      nCell,
      t1 - delta/4., t2 + delta/4.,
      t1 + delta/4., t2 - delta/4.,
      gam, r0, tMax, nStep, strategy
    ];
    qmm = 4. (etaPlusMinus[[All, 2]] + etaMinusPlus[[All, 2]])/delta^2;
    Transpose[{times, qmm}]
  ]

MMColumn[curve_List] := TransformQFIMCurveGM[curve][[All, {1, 3}]]

CompareStructureAndFidelityGlobalQFI[
    nCell_Integer, t1_?NumericQ, t2_?NumericQ, gam_?NumericQ,
    r0_?NumericQ, tMax_?NumericQ, nStep_Integer,
    strategy_Association, delta_:10^-3] :=
  Module[{structure, fidelity, smm, fmm, joined, rel, maxRel, plot},

    Print["Computing structure-factor Global QFI..."];
    structure = ComputeGlobalQFIMCurveStrategy[
      nCell, t1, t2, gam, r0, tMax, nStep, strategy];

    Print["Computing fidelity finite-difference Global QFI..."];
    fidelity = GlobalFidelityMMCurve[
      nCell, t1, t2, gam, r0, tMax, nStep, strategy, delta];

    smm = MMColumn[structure];
    fmm = fidelity;
    joined = MapThread[{#1[[1]], #1[[2]], #2[[2]],
        If[Abs[#2[[2]]] > 10^-12, Abs[#1[[2]] - #2[[2]]]/Abs[#2[[2]]], 0.]} &,
      {smm, fmm}];
    rel = Select[joined[[All, 4]], NumericQ[#] && # < Infinity &];
    maxRel = If[Length[rel] > 0, Max[rel], Missing["NoRelativeErrors"]];

    plot = ListLinePlot[
      {Select[smm, #[[1]] > 0 && #[[2]] > 0 &],
       Select[fmm, #[[1]] > 0 && #[[2]] > 0 &]},
      Frame -> True,
      FrameLabel -> {"t", "Global QFI  Q^G_mm(t)"},
      PlotLegends -> Placed[{"structure factor", "fidelity finite difference"}, Right],
      PlotStyle -> {Directive[RGBColor[0.05, 0.25, 0.70], Thick],
        Directive[RGBColor[0.85, 0.20, 0.10], Dashed, Thick]},
      ScalingFunctions -> {"Log", "Log"},
      PlotRange -> All,
      ImageSize -> 900
    ];

    <|
      "StructureCurve" -> structure,
      "FidelityCurve" -> fidelity,
      "StructureMM" -> smm,
      "FidelityMM" -> fmm,
      "ComparisonTable" -> joined,
      "MaxRelativeError" -> maxRel,
      "Plot" -> plot
    |>
  ]

RunGlobalQFICalibration[] :=
  Module[{outDir, strategy, nCell, g, mass, t1, t2, gam, r0,
          tMax, nStep, delta, result, rows},

    outDir = FileNameJoin[{scriptDir, "topological_strategy_outputs",
       "global_qfi_structure_vs_fidelity_calibration",
       DateString[{"Year", "Month", "Day", "_", "Hour", "Minute", "Second"}]}];
    CreateDirectory[outDir, CreateIntermediateDirectories -> True];

    strategy = CalibrationStrategy[];
    nCell = 4;
    g = 0.9;
    mass = -0.1;
    t1 = g + mass/2.;
    t2 = g - mass/2.;
    gam = 0.05;
    r0 = 0.5;
    tMax = 8.;
    nStep = 32;
    delta = 10^-3;

    Print["Output directory: ", outDir];
    Print["Calibration parameters: N=", nCell, ", g=", g, ", m=", mass,
      ", theta1=", t1, ", theta2=", t2, ", gamma=", gam,
      ", tMax=", tMax, ", nStep=", nStep, ", delta=", delta];

    result = CompareStructureAndFidelityGlobalQFI[
      nCell, t1, t2, gam, r0, tMax, nStep, strategy, delta];

    rows = Prepend[result["ComparisonTable"],
      {"t", "Qmm_structure", "Qmm_fidelity", "relative_error"}];

    Export[FileNameJoin[{outDir, "calibration_result.wl"}], result];
    Export[FileNameJoin[{outDir, "qmm_structure_vs_fidelity.csv"}], rows];
    Export[FileNameJoin[{outDir, "qmm_structure_vs_fidelity.png"}], result["Plot"], ImageResolution -> 180];

    Print["Max relative error = ", result["MaxRelativeError"]];
    Print["Saved calibration files in: ", outDir];
    result
  ]

If[! TrueQ[$GlobalQFICalibrationNoAutoRun], RunGlobalQFICalibration[]];
