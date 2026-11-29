(* ::Package:: *)

(* ==========================================================
   SSH_Nscan.wl
   N-scaling analysis for SSH continuous measurement QFI
   
   Usage:
     Get["SSH_continuous_measurement_QFI.wl"]
     Get["SSH_Nscan.wl"]   (* this file *)
     RunNScalingAnalysis[{2,4,8,16,32,64}]
   ========================================================== *)

Get["d:\\BaiduSyncdisk\\mathematica\\\:591a\:53c2\:7cbe\:5bc6\:6d4b\:91cf\:91cd\:6784\\SSH_continuous_measurement_QFI.wl"];

(* ---------- S12.1  Compute full QFI curve ---------- *)


ComputeQFIMCurve[
    nCell_Integer,
    t1_?NumericQ, t2_?NumericQ,
    gam_?NumericQ, r0_?NumericQ,
    tMax_?NumericQ, nStep_Integer] :=
  Module[{M2 = 4 nCell, dt,
      sigmat, Xmat, K1, K2, rvec,
      nTau, phiTab, GTab,
      S11Tab, S12Tab, S22Tab,
      Q11vec, Q12vec, Q22vec,
      tList, n, ka, kb, idxLate,
      phiE, phiL, Gmat,
      cum11, cum12, cum22},

    dt     = tMax / nStep;
    sigmat = MakeSigma[2 nCell];
    Xmat   = MakeX[nCell, t1, t2, gam];
    K1     = MakeK1[nCell];
    K2     = MakeK2[nCell];
    rvec   = MakeDriveR[nCell, r0];
    nTau   = nStep + 1;

    Print["    N=", nCell, "  X-dim=", M2,
          "  tMax=", tMax, "  nStep=", nStep];

    (* Precompute phi(tau) table *)
    Print["    Precomputing phi(t) table..."];
    phiTab = Table[ComputePhi[Xmat, sigmat, rvec, (k - 1) dt],
                   {k, 1, nTau}];

    (* Precompute G(s) = Exp[X s] P_+ table *)
    Print["    Precomputing G(s) table..."];
    GTab = Table[ComputeGreen[Xmat, sigmat, (k - 1) dt],
                   {k, 1, nTau}];

    (* Precompute S_ab[ka,kb] table (triangular region only) *)
    Print["    Precomputing S_ab table..."];
    S11Tab = ConstantArray[0., {nTau, nTau}];
    S12Tab = ConstantArray[0., {nTau, nTau}];
    S22Tab = ConstantArray[0., {nTau, nTau}];

    Do[
      phiE = phiTab[[ka]];
      Do[
        idxLate = ka + kb - 1;
        If[idxLate > nTau, Break[]];
        phiL  = phiTab[[idxLate]];
        Gmat  = GTab[[kb]];
        S11Tab[[ka, kb]] = ComputeS[phiL, phiE, K1, K1, Gmat, nCell];
        S12Tab[[ka, kb]] = ComputeS[phiL, phiE, K1, K2, Gmat, nCell];
        S22Tab[[ka, kb]] = ComputeS[phiL, phiE, K2, K2, Gmat, nCell];
        ,
        {kb, 1, nTau}
      ];
      ,
      {ka, 1, nTau}
    ];

    (* Accumulate Q(t) for each t_n = n*dt *)
    Print["    Accumulating Q(t) curve..."];
    tList  = Range[0., tMax, dt];
    Q11vec = ConstantArray[0., nTau];
    Q12vec = ConstantArray[0., nTau];
    Q22vec = ConstantArray[0., nTau];

    Do[
      cum11 = 0.; cum12 = 0.; cum22 = 0.;
      (* Sum over ka,kb with ka+kb-1 <= n+1 *)
      Do[
        Do[
          cum11 += S11Tab[[ka, kb]];
          cum12 += S12Tab[[ka, kb]];
          cum22 += S22Tab[[ka, kb]];
          ,
          {kb, 1, n + 2 - ka}
        ];
        ,
        {ka, 1, n + 1}
      ];
      Q11vec[[n + 1]] = 8 nCell dt^2 cum11;
      Q12vec[[n + 1]] = 8 nCell dt^2 cum12;
      Q22vec[[n + 1]] = 8 nCell dt^2 cum22;
      If[Mod[n, 10] == 0,
         Print["    n=", n, "/", nStep, " done"]];
      ,
      {n, 1, nStep}
    ];

    Print["    Done N=", nCell];
    Transpose[{tList, Q11vec, Q12vec, Q22vec}]
  ]

(* ---------- S12.2  Main entry: N-scaling scan ---------- *)

RunNScalingAnalysis[
    nList_List,
    t1_:1.0, t2_:0.8,
    gam_:0.1, r0_:0.5,
    tMax_:10., nStep_Integer:40] :=
  Module[{allCurves = {}, allRates = {}, nCell, curve, rate,
          Q11, Q12, Q22, Jmm, Jgg},

    Print["\n===== N-scaling scan started ====="];
    Print["N list: ", nList];
    Print["tMax=", tMax, "  nStep=", nStep];
    Print["(theta1,theta2)=(", t1, ",", t2,
          ")  gamma=", gam, "  r0=", r0, "\n"];

    Do[
      Print["--- N = ", nCell, " ---"];

      (* Compute QFI curve *)
      Print["    Computing QFI curve..."];
      curve = ComputeQFIMCurve[
                 nCell, t1, t2, gam, r0, tMax, nStep];
      AppendTo[allCurves, {nCell, curve}];

      (* Compute steady-state QFI rate *)
      Print["    Computing steady-state rate..."];
      rate = ComputeQFIRate[nCell, t1, t2, gam, r0];
      Q11 = rate[[2, 1]]; Q12 = rate[[2, 2]]; Q22 = rate[[2, 3]];
      Jmm  = (Q11 + Q22 - 2 Q12) / 4;
      Jgg  = (Q11 + Q22 + 2 Q12);
      AppendTo[allRates, {nCell, Q11, Q12, Q22, Jmm, Jgg}];

      Print["  J_mm = ", Jmm // N, "  J_gg = ", Jgg // N, "\n"];
      ,
      {nCell, nList}
    ];

    (* Output rate table *)
    Print["\nSteady-state QFI rate (all N):"];
    Print[TableForm[
      allRates[[All, {1, 5, 6}]],
      TableHeadings -> {None, {"N", "J_mm", "J_gg"}}
    ]];

    (* Auto-generate plots *)
    Print["\nGenerating Q_mm(t) N-scaling plot..."];
    PlotNScalingQmm[allCurves, allRates, tMax];

    Print["\nGenerating Q_gg(t) N-scaling plot..."];
    PlotNScalingQgg[allCurves, allRates, tMax];

    Print["\n===== N-scaling scan completed ====="];

    {allCurves, allRates}
  ]

(* ---------- S12.3  Plot: Q_mm(t) ---------- *)

PlotNScalingQmm[allCurves_, allRates_, tMax_, opts___] :=
  Module[{nValues   = allCurves[[All, 1]],
      curvesMM, colors, rateLines, legend,
      plt1, plt2, i, n, curveData, tVal, Q11, Q12, Q22},

    (* SunsetColors : map Log2(N) to [0,1] *)
    colors = ColorData["SunsetColors"] /@
               Rescale[Log[2, nValues]];

    (* Extract Q_mm(t) = (Q11+Q22-2*Q12)/4 *)
    curvesMM = Table[
      curveData = allCurves[[i, 2]];
      Table[
        tVal = curveData[[n, 1]];
        Q11  = curveData[[n, 2]];
        Q12  = curveData[[n, 3]];
        Q22  = curveData[[n, 4]];
        {tVal, (Q11 + Q22 - 2 Q12) / 4},
        {n, 1, Length[curveData]}
      ],
      {i, 1, Length[allCurves]}
    ];

    (* Steady-state J_mm reference lines *)
    rateLines = Table[
      Line[{{0, allRates[[i, 5]]}, {tMax, allRates[[i, 5]]}}],
      {i, 1, Length[allRates]}
    ];

    legend = LineLegend[
      colors,
      Row[{"N = ", #}] & /@ nValues,
      LegendLabel -> "System size",
      LegendLayout -> "Column"
    ];

    Print["Q_{mm}(t) N-scaling plot:"];
    plt1 = ListLinePlot[
      curvesMM,
      PlotStyle -> (Thick /@ colors),
      PlotLegends -> legend,
      Frame -> True,
      FrameLabel -> {
        Style["t / (1/\[Gamma]_0)", 14],
        Style["Q_{mm}(t)", 14]
      },
      PlotRange -> All,
      ImageSize -> 500,
      opts
    ];

    (* Overlay steady-state reference lines (dashed) *)
    plt2 = Graphics[{
      Dashing[{0.02, 0.01}],
      Thickness[0.005],
      Table[{colors[[i]], rateLines[[i]]}, {i, 1, Length[rateLines]}]
    }];

    Show[plt1, plt2, PlotRange -> All] // Print;
    Print["(dashed lines = steady-state QFI rate J_mm)"];
  ]

(* ---------- S12.4  Plot: Q_gg(t) ---------- *)

PlotNScalingQgg[allCurves_, allRates_, tMax_, opts___] :=
  Module[{nValues   = allCurves[[All, 1]],
      curvesGG, colors, rateLines, legend,
      plt1, plt2, i, n, curveData, tVal, Q11, Q12, Q22},

    colors = ColorData["SunsetColors"] /@
               Rescale[Log[2, nValues]];

    (* Extract Q_gg(t) = Q11+Q22+2*Q12 *)
    curvesGG = Table[
      curveData = allCurves[[i, 2]];
      Table[
        tVal = curveData[[n, 1]];
        Q11  = curveData[[n, 2]];
        Q12  = curveData[[n, 3]];
        Q22  = curveData[[n, 4]];
        {tVal, Q11 + Q22 + 2 Q12},
        {n, 1, Length[curveData]}
      ],
      {i, 1, Length[allCurves]}
    ];

    (* Steady-state J_gg reference lines *)
    rateLines = Table[
      Line[{{0, allRates[[i, 6]]}, {tMax, allRates[[i, 6]]}}],
      {i, 1, Length[allRates]}
    ];

    legend = LineLegend[
      colors,
      Row[{"N = ", #}] & /@ nValues,
      LegendLabel -> "System size",
      LegendLayout -> "Column"
    ];

    Print["Q_{gg}(t) N-scaling plot:"];
    plt1 = ListLinePlot[
      curvesGG,
      PlotStyle -> (Thick /@ colors),
      PlotLegends -> legend,
      Frame -> True,
      FrameLabel -> {
        Style["t / (1/\[Gamma]_0)", 14],
        Style["Q_{gg}(t)", 14]
      },
      PlotRange -> All,
      ImageSize -> 500,
      opts
    ];

    (* Overlay steady-state reference lines *)
    plt2 = Graphics[{
      Dashing[{0.02, 0.01}],
      Thickness[0.005],
      Table[{colors[[i]], rateLines[[i]]}, {i, 1, Length[rateLines]}]
    }];

    Show[plt1, plt2, PlotRange -> All] // Print;
    Print["(dashed lines = steady-state QFI rate J_gg)"];
  ]

(* ---------- S12.5  N x m joint scan: steady-state QFI rate vs m ---------- *)

RunNScalingMScan[
    nList_List,
    g_:0.9, gam_:0.1, r0_:0.5,
    mMin_:-1, mMax_:1, mStep_:0.02] :=
  Module[{mList, allData = {}, nCell, scanData, i,
          qmat, evQFI, condNum, detVal, minEV},

    mList = Range[mMin, mMax, mStep];

    Print["\n===== N x m scan (steady-state QFI rate) ====="];
    Print["N list: ", nList];
    Print["g=", g, "  gamma=", gam, "  r0=", r0];
    Print["m range: [", mMin, ", ", mMax, "]  step=", mStep,
          "  (", Length[mList], " points)\n"];

    Do[
      Print["--- N = ", nCell, " ---"];
      scanData = ScanQFIRateVsMass[nCell, g, gam, r0, mList];

      (* Singularity check at m=0 (critical point) *)
      Print["    [Singularity check at m=0]"];
      qmat = ComputeQFIRate[nCell, g + 0./2, g - 0./2, gam, r0];
      qmat = qmat[[2]];
      qmat = {{qmat[[1]], qmat[[2]]}, {qmat[[2]], qmat[[3]]}};
      evQFI   = Eigenvalues[qmat];
      detVal  = Det[qmat];
      minEV   = Min[Abs[evQFI]];
      condNum = If[Max[Abs[evQFI]] > 0,
        Max[Abs[evQFI]]/Max[{minEV, 10.^-300}],
        Infinity];
      Print["      QFIM  = ", MatrixForm[qmat // N]];
      Print["      eigenvalues = ", evQFI // N];
      Print["      |det|     = ", Abs[detVal] // ScientificForm];
      Print["      condition = ", condNum // N];
      Print["      min|ev|   = ", minEV // ScientificForm];
      If[minEV < 10^-6,
        Print["      *** WARNING: near-singular QFIM ***"]
      ];

      AppendTo[allData, {nCell, scanData}];
      Print["  Done N=", nCell, "  (", Length[mList], " m-points)\n"];
      ,
      {nCell, nList}
    ];

    Print["\nSteady-state J_mm(m) summary:"];
    Print[TableForm[
      Table[
        {allData[[i, 1]],
         allData[[i, 2, 1, 1]],
         allData[[i, 2, 1, 5]],
         allData[[i, 2, -1, 1]],
         allData[[i, 2, -1, 5]]},
        {i, 1, Length[allData]}
      ],
      TableHeadings -> {None, {"N", "m_min", "Jmm(min)", "m_max", "Jmm(max)"}}
    ]];

    Print["\nGenerating J_mm(m) plot (log scale)..."];
    PlotNScalingMScanJmm[allData];

    Print["\nGenerating J_gg(m) plot..."];
    PlotNScalingMScanJgg[allData];

    Print["\n===== N x m scan completed ====="];
    allData
  ]


(* ---------- S12.6  Plot: J_mm vs m for multiple N (log10 scale) ---------- *)

PlotNScalingMScanJmm[allData_, opts___] :=
  Module[{nValues = allData[[All, 1]],
      colors, legend, plt,
      mVals, logCurves, i},

    colors = ColorData["SunsetColors"] /@
               Rescale[Log[2, nValues]];

    mVals = allData[[1, 2, All, 1]];

    (* Manual log10 transform -- no ScalingFunctions dependency *)
    logCurves = Table[
      Transpose[{mVals, Log10[Abs[allData[[i, 2, All, 5]]]]}],
      {i, 1, Length[allData]}
    ];

    legend = LineLegend[
      colors,
      Row[{"N = ", #}] & /@ nValues,
      LegendLabel -> Style["System size", 11],
      LegendLayout -> "Column",
      LegendMarkerSize -> 15
    ];

    Print["J_{mm}(m) vs m  (log10 scale):"];
    plt = ListLinePlot[
      logCurves,
      PlotStyle -> Table[Directive[Thick, colors[[i]]],
                        {i, Length[allData]}],
      PlotLegends -> Placed[legend, {Right, Center}],
      Frame -> True,
      FrameLabel -> {
        Style["m = \[Theta]_1 - \[Theta]_2", 14],
        Style["log\!\(\*SubscriptBox[\(J\), \(mm\)]\)", 14]
      },
      FrameTicks -> {
        Range[-0.5, 0.5, 0.1],
        Table[{k, Superscript[10, k]}, {k, -2, 6, 2}]
      },
      PlotRange -> {{-0.5, 0.5}, {-3., 7.}},
      ImageSize -> 550,
      GridLines -> {
        Automatic,
        Table[{k, GrayLevel[0.85]},
             {k, Join[Range[-2, 6, 1], {-0.5, 0.5, 1.5, 2.5, 3.5, 4.5, 5.5}]}]
      },
      opts
    ];
    Print[plt];
  ]


(* ---------- S12.7  Plot: J_gg vs m for multiple N (log10 scale) ---------- *)

PlotNScalingMScanJgg[allData_, opts___] :=
  Module[{nValues = allData[[All, 1]],
      colors, legend, plt,
      mVals, logCurves, i},

    colors = ColorData["SunsetColors"] /@
               Rescale[Log[2, nValues]];

    mVals = allData[[1, 2, All, 1]];

    logCurves = Table[
      Transpose[{mVals, Log10[Abs[allData[[i, 2, All, 6]]]]}],
      {i, 1, Length[allData]}
    ];

    legend = LineLegend[
      colors,
      Row[{"N = ", #}] & /@ nValues,
      LegendLabel -> Style["System size", 11],
      LegendLayout -> "Column",
      LegendMarkerSize -> 15
    ];

    Print["J_{gg}(m) vs m  (log10 scale):"];
    plt = ListLinePlot[
      logCurves,
      PlotStyle -> Table[Directive[Thick, colors[[i]]],
                        {i, Length[allData]}],
      PlotLegends -> Placed[legend, {Right, Center}],
      Frame -> True,
      FrameLabel -> {
        Style["m = \[Theta]_1 - \[Theta]_2", 14],
        Style["log\!\(\*SubscriptBox[\(J\), \(gg\)]\)", 14]
      },
      FrameTicks -> {
        Range[-0.5, 0.5, 0.1],
        Table[{k, Superscript[10, k]}, {k, -3, 4, 1}]
      },
      PlotRange -> {{-0.5, 0.5}, {-4., 5.}},
      ImageSize -> 550,
      GridLines -> {
        Automatic,
        Table[{k, GrayLevel[0.85]}, {k, Range[-3, 4, 1]}]
      },
      opts
    ];
    Print[plt];
  ]


(*Print["\n=== SSH_Nscan.wl loaded ===\n"];
Print["Available commands:\n"];
Print["  RunNScalingAnalysis[{2,4,8,16,32,64}]     -- Q(t) curve + steady-state lines\n";
Print["  RunNScalingMScan[{2,4,8,16,32,64}]        -- J_mm(m) & J_gg(m) multi-N (log scale)\n"];*)

RunNScalingMScan[{16,32,64,128,256,512}]



