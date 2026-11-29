(* ::Package:: *)

(* ============================================================
   run_ssh_dark_state_uniform_drive_qfi_fi.wl

   SSH continuous-measurement metrology after dark-state-style
   boundary-state preparation.

   Physics setup:
     - single-particle SSH hopping in an open chain;
     - dark-state preparation inspired by Yang et al.:
         loss on the B sublattice;
     - homodyne readout of the lossy B-sublattice output channels;
     - uniform coherent drive on every mode, x quadrature only;
     - odd chain:  L = 2 N - 1;
       even chain: L = 2 N.

   Important regularization:
     With exact B-only loss, the target boundary mode is a true dark
     mode. A uniform drive generally overlaps with it, so the linear
     Gaussian model has no finite steady state.  For steady-state QFI
     rates we therefore include a tiny optional loss on the A sublattice
     (darkLeakFraction * gammaB).  Set darkLeakFraction -> 0 only for
     finite-time, non-steady checks.

   Outputs:
     ssh_dark_state_uniform_drive_outputs/<timestamp>/
       dark_state_uniform_drive_data.wl
       *_qfi_fi_vs_t_m_scan.png
       *_environment_qfi_vs_t_m_scan.png
       *_steady_qfi_rate_vs_m_N_scan.png
       *_steady_environment_qfi_rate_vs_m_N_scan.png
       *_steady_fi_rate_vs_m_N_scan.png
       *_edge_overlap_vs_m_N_scan.png
   ============================================================ *)

(* Do not ClearAll["Global`*"] here: external runners may set
   $SSHDSRunFull=False before loading this file for definitions-only tests. *)

scriptDir = If[
  StringQ[$InputFileName] && $InputFileName =!= "" && FileExistsQ[$InputFileName],
  DirectoryName[$InputFileName],
  Directory[]
];
SetDirectory[scriptDir];

(* ---------------- User parameters ---------------- *)

runFullScan = If[ValueQ[$SSHDSRunFull], TrueQ[$SSHDSRunFull], True];
computeTimeCurves = If[ValueQ[$SSHDSComputeTimeCurves], TrueQ[$SSHDSComputeTimeCurves], True];
computeSteadyScans = If[ValueQ[$SSHDSComputeSteadyScans], TrueQ[$SSHDSComputeSteadyScans], True];

nPaperTime = 64;
nPaperScanList = {16, 24, 32, 48, 64, 96, 128};

g0 = 0.9;
mTimeList = {-0.18, -0.10, -0.05, 0.05, 0.10, 0.18};
mSteadyList = N @ Sort @ DeleteDuplicates @ Join[
  Range[-0.30, -0.001, 0.001],
  Range[0.001, 0.019, 0.001],
  Range[0.02, 0.095, 0.005],
  Range[0.10, 0.30, 0.01]
];

gammaB = 0.02;
darkLeakFraction = 0.02;  (* A-sublattice loss = darkLeakFraction * gammaB. *)
r0 = 0.5;                (* uniform drive amplitude on every site. *)

tMax = 5000.;
nStep = 240;
plotDenseUntil = 300.;
plotLogTailPoints = 80;
deltaTheta = 10^-3;

colorScheme = "custom ocean";
outRoot = FileNameJoin[{Directory[], "ssh_dark_state_uniform_drive_outputs"}];
timestamp = DateString[{"Year", "Month", "Day", "_", "Hour", "Minute", "Second"}];
outDir = If[ValueQ[$SSHDSOutDir] && StringQ[$SSHDSOutDir],
  $SSHDSOutDir,
  FileNameJoin[{outRoot, timestamp}]
];

(* ---------------- Linear Gaussian SSH utilities ---------------- *)

ChainLength[nPaper_Integer, parity_String] := Switch[ToLowerCase[parity],
  "odd", 2 nPaper - 1,
  "even", 2 nPaper,
  _, 2 nPaper
]

MakeSigmaModes[modeCount_Integer] :=
  ArrayFlatten[{
    {ConstantArray[0., {modeCount, modeCount}], IdentityMatrix[modeCount]},
    {-IdentityMatrix[modeCount], ConstantArray[0., {modeCount, modeCount}]}
  }] // N

SSHSingleParticleMatrix[modeCount_Integer, t1_?NumericQ, t2_?NumericQ] :=
  Module[{h = ConstantArray[0., {modeCount, modeCount}], hop},
    Do[
      hop = If[OddQ[j], t1, t2];
      h[[j, j + 1]] = hop;
      h[[j + 1, j]] = hop,
      {j, 1, modeCount - 1}
    ];
    h
  ]

SSHQuadratureH[modeCount_Integer, t1_?NumericQ, t2_?NumericQ] :=
  Module[{h = SSHSingleParticleMatrix[modeCount, t1, t2]},
    ArrayFlatten[{
      {h, ConstantArray[0., {modeCount, modeCount}]},
      {ConstantArray[0., {modeCount, modeCount}], h}
    }]
  ]

SSHQuadratureK[modeCount_Integer, which_String] :=
  Module[{h = ConstantArray[0., {modeCount, modeCount}], oddBondQ},
    oddBondQ = ToLowerCase[which] === "t1";
    Do[
      If[OddQ[j] === oddBondQ,
        h[[j, j + 1]] = 1.;
        h[[j + 1, j]] = 1.;
      ],
      {j, 1, modeCount - 1}
    ];
    ArrayFlatten[{
      {h, ConstantArray[0., {modeCount, modeCount}]},
      {ConstantArray[0., {modeCount, modeCount}], h}
    }]
  ]

UniformDriveR[modeCount_Integer, amp_?NumericQ] :=
  Join[ConstantArray[N[amp], modeCount], ConstantArray[0., modeCount]]

BSubLatticeSites[modeCount_Integer] := Select[Range[modeCount], EvenQ]
ASubLatticeSites[modeCount_Integer] := Select[Range[modeCount], OddQ]

DarkStateLossRates[modeCount_Integer, gamB_?NumericQ, leakFraction_?NumericQ] :=
  Module[{rates = ConstantArray[N[leakFraction gamB], modeCount]},
    rates[[BSubLatticeSites[modeCount]]] = N[gamB];
    rates
  ]

MakeXWithRates[modeCount_Integer, t1_?NumericQ, t2_?NumericQ, rates_List] :=
  Module[{sig = MakeSigmaModes[modeCount], h = SSHQuadratureH[modeCount, t1, t2]},
    sig . h - DiagonalMatrix[Join[rates, rates]/2.]
  ]

ReadoutMatrixB[modeCount_Integer, rates_List, phase_:0.] :=
  Table[
    Module[{row = ConstantArray[0., 2 modeCount]},
      row[[site]] = Sqrt[2 rates[[site]]] Cos[phase];
      row[[modeCount + site]] = Sqrt[2 rates[[site]]] Sin[phase];
      row
    ],
    {site, BSubLatticeSites[modeCount]}
  ] // N

TimeGridLocal[tmax_?NumericQ, steps_Integer] := N[Subdivide[0., tmax, steps]]

ComputePhiSSLocal[xmat_?MatrixQ, sigmat_?MatrixQ, rvec_List] :=
  LinearSolve[-xmat, sigmat . rvec]

ComputePhiLocal[xmat_?MatrixQ, sigmat_?MatrixQ, rvec_List, t_?NumericQ] :=
  Module[{phiSS = ComputePhiSSLocal[xmat, sigmat, rvec]},
    phiSS - MatrixExp[xmat t] . phiSS
  ]

ComputeGreenLocal[xmat_?MatrixQ, sigmat_?MatrixQ, s_?NumericQ] :=
  Module[{dim = Length[xmat]},
    MatrixExp[xmat s] . ((IdentityMatrix[dim] + I sigmat)/2)
  ]

ComputeSLocal[phiLate_List, phiEarly_List, ka_?MatrixQ, kb_?MatrixQ,
    gmat_?MatrixQ, nPaper_Integer] :=
  Module[{term1, term2},
    term1 = phiLate . (ka . (gmat . (kb . phiEarly)));
    term2 = phiLate . (kb . (gmat . (ka . phiEarly)));
    Re[term1 + term2]/(2 nPaper)
  ]

TransformCurveGM[curve_List] :=
  ({#[[1]], #[[2]] + #[[4]] + 2 #[[3]],
      (#[[2]] + #[[4]] - 2 #[[3]])/4,
      (#[[2]] - #[[4]])/2} & /@ curve)

DirectionCurve[curve_List, direction_String:"m"] :=
  Module[{gm = TransformCurveGM[curve]},
    Switch[ToLowerCase[direction],
      "g" | "gg", gm[[All, {1, 2}]],
      "m" | "mm", gm[[All, {1, 3}]],
      "gm" | "mg", gm[[All, {1, 4}]],
      _, gm[[All, {1, 3}]]
    ]
  ]

TransformRateGM[rate_Association] :=
  Module[{j11 = rate["J11"], j12 = rate["J12"], j22 = rate["J22"]},
    Join[rate, <|
      "Jgg" -> j11 + j22 + 2 j12,
      "Jmm" -> (j11 + j22 - 2 j12)/4,
      "Jgm" -> (j11 - j22)/2
    |>]
  ]

PositiveCurve[curve_List] :=
  Select[curve, NumericQ[#[[1]]] && NumericQ[#[[2]]] && #[[1]] > 0 && #[[2]] > 0 &]

SparsePlotCurve[curve_List, denseUntil_:plotDenseUntil, tailPoints_:plotLogTailPoints] :=
  Module[{early, late, lateTimes, chosenLate, chosen},
    If[Length[curve] <= tailPoints, Return[curve]];
    early = Select[curve, #[[1]] <= denseUntil &];
    late = Select[curve, #[[1]] > denseUntil &];
    If[Length[late] <= tailPoints,
      Return[DeleteDuplicatesBy[Join[early, late], First]]
    ];
    lateTimes = LogSpacedGridLocal[late[[1, 1]], late[[-1, 1]], tailPoints];
    chosenLate = late[[DeleteDuplicates[
        First /@ (Ordering[Abs[late[[All, 1]] - #], 1] & /@ lateTimes)
      ]]];
    chosen = DeleteDuplicatesBy[Join[early, chosenLate, {Last[curve]}], First];
    SortBy[chosen, First]
  ]

OceanColor[x_?NumericQ] := Blend[
  {
    RGBColor[0.03, 0.19, 0.32],
    RGBColor[0.00, 0.39, 0.55],
    RGBColor[0.00, 0.62, 0.70],
    RGBColor[0.46, 0.78, 0.70],
    RGBColor[0.93, 0.86, 0.52]
  },
  Clip[x, {0, 1}]
]

OceanColors[count_Integer?Positive] :=
  Table[OceanColor[If[count == 1, 0.55, (i - 1)/(count - 1)]],
    {i, 1, count}]

LogSpacedGridLocal[tMin_?NumericQ, tMax_?NumericQ, n_Integer:240] :=
  Exp[Subdivide[Log[tMin], Log[tMax], n - 1]]

ReferenceSlopeCurvesLocal[curves_List, n_Integer:240] :=
  Module[{nonempty, tMin, tMax, ref, targetT, idx, tRef, yRef, tVals},
    nonempty = Select[curves, Length[#] > 0 &];
    If[Length[nonempty] == 0, Return[{}]];
    tMin = Min[Flatten[nonempty[[All, All, 1]]]];
    tMax = Max[Flatten[nonempty[[All, All, 1]]]];
    If[tMin <= 0 || tMax <= tMin, Return[{}]];

    ref = First[nonempty];
    targetT = Sqrt[tMin tMax];
    idx = First @ Ordering[Abs[ref[[All, 1]] - targetT], 1];
    {tRef, yRef} = ref[[idx]];
    If[tRef <= 0 || yRef <= 0, Return[{}]];

    tVals = LogSpacedGridLocal[tMin, tMax, n];
    {
      ({#, (yRef/tRef) #} & /@ tVals),
      ({#, (yRef/tRef^2) #^2} & /@ tVals)
    }
  ]

(* ---------------- QFI and detected FI ---------------- *)

ComputeGlobalQFICurveDark[
    nPaper_Integer, parity_String, mv_?NumericQ,
    gamB_?NumericQ, leakFraction_?NumericQ, driveAmp_?NumericQ,
    tmax_?NumericQ, steps_Integer] :=
  Module[{modeCount, t1, t2, rates, sig, xmat, k1, k2, rvec,
          dt, nTau, phiTab, gTab, s11, s12, s22,
          q11, q12, q22, times, n, ka, kbMax, scale},
    modeCount = ChainLength[nPaper, parity];
    t1 = g0 + mv/2; t2 = g0 - mv/2;
    rates = DarkStateLossRates[modeCount, gamB, leakFraction];
    sig = MakeSigmaModes[modeCount];
    xmat = MakeXWithRates[modeCount, t1, t2, rates];
    k1 = SSHQuadratureK[modeCount, "t1"];
    k2 = SSHQuadratureK[modeCount, "t2"];
    rvec = UniformDriveR[modeCount, driveAmp];

    dt = N[tmax/steps];
    nTau = steps + 1;
    scale = 8 nPaper dt^2;

    Print["  Global QFI: ", parity, ", N=", nPaper, ", L=", modeCount,
      ", m=", mv, ", gammaB=", gamB, ", leak=", leakFraction gamB];

    phiTab = Table[ComputePhiLocal[xmat, sig, rvec, (k - 1) dt], {k, 1, nTau}];
    gTab = Table[ComputeGreenLocal[xmat, sig, (k - 1) dt], {k, 1, nTau}];

    s11 = Table[
      If[ka + kb - 1 <= nTau,
        ComputeSLocal[phiTab[[ka + kb - 1]], phiTab[[ka]], k1, k1, gTab[[kb]], nPaper],
        0.],
      {ka, 1, nTau}, {kb, 1, nTau}];
    s12 = Table[
      If[ka + kb - 1 <= nTau,
        ComputeSLocal[phiTab[[ka + kb - 1]], phiTab[[ka]], k1, k2, gTab[[kb]], nPaper],
        0.],
      {ka, 1, nTau}, {kb, 1, nTau}];
    s22 = Table[
      If[ka + kb - 1 <= nTau,
        ComputeSLocal[phiTab[[ka + kb - 1]], phiTab[[ka]], k2, k2, gTab[[kb]], nPaper],
        0.],
      {ka, 1, nTau}, {kb, 1, nTau}];

    times = TimeGridLocal[tmax, steps];
    q11 = ConstantArray[0., nTau];
    q12 = ConstantArray[0., nTau];
    q22 = ConstantArray[0., nTau];

    Do[
      Do[
        kbMax = Min[n + 2 - ka, nTau];
        If[kbMax >= 1,
          q11[[n + 1]] += Total[s11[[ka, 1 ;; kbMax]]];
          q12[[n + 1]] += Total[s12[[ka, 1 ;; kbMax]]];
          q22[[n + 1]] += Total[s22[[ka, 1 ;; kbMax]]];
        ],
        {ka, 1, n + 1}
      ];
      q11[[n + 1]] *= scale;
      q12[[n + 1]] *= scale;
      q22[[n + 1]] *= scale,
      {n, 1, steps}
    ];

    Transpose[{times, q11, q12, q22}]
  ]

ComputeDetectedFICurveDark[
    nPaper_Integer, parity_String, mv_?NumericQ,
    gamB_?NumericQ, leakFraction_?NumericQ, driveAmp_?NumericQ,
    tmax_?NumericQ, steps_Integer, delta_?NumericQ] :=
  Module[{modeCount, t1, t2, sig, rvec, rates0, readout, times, dt,
          pathFor, driftFor, h1p, h1m, h2p, h2m, dh1, dh2,
          acc11 = 0., acc12 = 0., acc22 = 0., curve},
    modeCount = ChainLength[nPaper, parity];
    t1 = g0 + mv/2; t2 = g0 - mv/2;
    sig = MakeSigmaModes[modeCount];
    rvec = UniformDriveR[modeCount, driveAmp];
    rates0 = DarkStateLossRates[modeCount, gamB, leakFraction];
    readout = ReadoutMatrixB[modeCount, rates0, 0.];
    times = TimeGridLocal[tmax, steps];
    dt = N[tmax/steps];

    Print["  Detected FI: ", parity, ", N=", nPaper, ", L=", modeCount,
      ", m=", mv, ", channels=", Length[readout]];

    pathFor[ta_, tb_] := Module[{rates, xmat},
      rates = DarkStateLossRates[modeCount, gamB, leakFraction];
      xmat = MakeXWithRates[modeCount, ta, tb, rates];
      Table[ComputePhiLocal[xmat, sig, rvec, times[[k]]], {k, 1, Length[times]}]
    ];
    driftFor[ta_, tb_] := (readout . # & /@ pathFor[ta, tb]);

    h1p = driftFor[t1 + delta, t2];
    h1m = driftFor[t1 - delta, t2];
    h2p = driftFor[t1, t2 + delta];
    h2m = driftFor[t1, t2 - delta];
    dh1 = (h1p - h1m)/(2 delta);
    dh2 = (h2p - h2m)/(2 delta);

    curve = Table[
      If[k > 1,
        acc11 += dt (dh1[[k]] . dh1[[k]]);
        acc12 += dt (dh1[[k]] . dh2[[k]]);
        acc22 += dt (dh2[[k]] . dh2[[k]]);
      ];
      {times[[k]], acc11, acc12, acc22},
      {k, 1, Length[times]}
    ];
    curve
  ]

ComputeEnvironmentQFICurveDark[
    nPaper_Integer, parity_String, mv_?NumericQ,
    gamB_?NumericQ, leakFraction_?NumericQ, driveAmp_?NumericQ,
    tmax_?NumericQ, steps_Integer, delta_?NumericQ] :=
  Module[{modeCount, t1, t2, sig, rvec, rates, times, dt, mrDiag, pathFor,
          phi1p, phi1m, phi2p, phi2m, dphi1, dphi2,
          acc11 = 0., acc12 = 0., acc22 = 0., curve},
    modeCount = ChainLength[nPaper, parity];
    t1 = g0 + mv/2; t2 = g0 - mv/2;
    sig = MakeSigmaModes[modeCount];
    rvec = UniformDriveR[modeCount, driveAmp];
    rates = DarkStateLossRates[modeCount, gamB, leakFraction];
    times = TimeGridLocal[tmax, steps];
    dt = N[tmax/steps];
    mrDiag = Join[rates, rates]/2.;

    Print["  Environment QFI: ", parity, ", N=", nPaper, ", L=", modeCount,
      ", m=", mv];

    pathFor[ta_, tb_] := Module[{rates, xmat},
      rates = DarkStateLossRates[modeCount, gamB, leakFraction];
      xmat = MakeXWithRates[modeCount, ta, tb, rates];
      Table[ComputePhiLocal[xmat, sig, rvec, times[[k]]], {k, 1, Length[times]}]
    ];

    phi1p = pathFor[t1 + delta, t2];
    phi1m = pathFor[t1 - delta, t2];
    phi2p = pathFor[t1, t2 + delta];
    phi2m = pathFor[t1, t2 - delta];
    dphi1 = (phi1p - phi1m)/(2 delta);
    dphi2 = (phi2p - phi2m)/(2 delta);

    curve = Table[
      If[k > 1,
        acc11 += 4 dt Re[dphi1[[k]] . (mrDiag * dphi1[[k]])];
        acc12 += 4 dt Re[dphi1[[k]] . (mrDiag * dphi2[[k]])];
        acc22 += 4 dt Re[dphi2[[k]] . (mrDiag * dphi2[[k]])];
      ];
      {times[[k]], acc11, acc12, acc22},
      {k, 1, Length[times]}
    ];
    curve
  ]

ComputeGlobalQFIRateDark[
    nPaper_Integer, parity_String, mv_?NumericQ,
    gamB_?NumericQ, leakFraction_?NumericQ, driveAmp_?NumericQ] :=
  Module[{modeCount, t1, t2, rates, sig, xmat, k1, k2, rvec, phiSS,
          xinv, pplus, psi, j11, j12, j22, nCoh},
    modeCount = ChainLength[nPaper, parity];
    t1 = g0 + mv/2; t2 = g0 - mv/2;
    rates = DarkStateLossRates[modeCount, gamB, leakFraction];
    sig = MakeSigmaModes[modeCount];
    xmat = MakeXWithRates[modeCount, t1, t2, rates];
    k1 = SSHQuadratureK[modeCount, "t1"];
    k2 = SSHQuadratureK[modeCount, "t2"];
    rvec = UniformDriveR[modeCount, driveAmp];
    phiSS = ComputePhiSSLocal[xmat, sig, rvec];
    xinv = Inverse[xmat + 0. I];
    pplus = (IdentityMatrix[2 modeCount] + I sig)/2;
    psi[ka_, kb_] := phiSS . (ka . (xinv . (pplus . (kb . phiSS))));
    j11 = -4 Re[psi[k1, k1] + psi[k1, k1]];
    j12 = -4 Re[psi[k1, k2] + psi[k2, k1]];
    j22 = -4 Re[psi[k2, k2] + psi[k2, k2]];
    nCoh = Re[phiSS . phiSS]/2;
    TransformRateGM[<|
      "Parity" -> parity, "N" -> nPaper, "L" -> modeCount,
      "m" -> mv, "Theta1" -> t1, "Theta2" -> t2,
      "GammaB" -> gamB, "DarkLeak" -> leakFraction gamB,
      "J11" -> j11, "J12" -> j12, "J22" -> j22,
      "Ncoh" -> nCoh
    |>]
  ]

ComputeEnvironmentQFIRateDark[
    nPaper_Integer, parity_String, mv_?NumericQ,
    gamB_?NumericQ, leakFraction_?NumericQ, driveAmp_?NumericQ,
    delta_?NumericQ] :=
  Module[{modeCount, t1, t2, sig, rvec, rates, mrDiag,
          phiSSFor, phi1p, phi1m, phi2p, phi2m, dphi1, dphi2},
    modeCount = ChainLength[nPaper, parity];
    t1 = g0 + mv/2; t2 = g0 - mv/2;
    sig = MakeSigmaModes[modeCount];
    rvec = UniformDriveR[modeCount, driveAmp];
    rates = DarkStateLossRates[modeCount, gamB, leakFraction];
    mrDiag = Join[rates, rates]/2.;

    phiSSFor[ta_, tb_] := Module[{rates, xmat},
      rates = DarkStateLossRates[modeCount, gamB, leakFraction];
      xmat = MakeXWithRates[modeCount, ta, tb, rates];
      ComputePhiSSLocal[xmat, sig, rvec]
    ];

    phi1p = phiSSFor[t1 + delta, t2]; phi1m = phiSSFor[t1 - delta, t2];
    phi2p = phiSSFor[t1, t2 + delta]; phi2m = phiSSFor[t1, t2 - delta];
    dphi1 = (phi1p - phi1m)/(2 delta);
    dphi2 = (phi2p - phi2m)/(2 delta);

    TransformRateGM[<|
      "Parity" -> parity, "N" -> nPaper, "L" -> modeCount,
      "m" -> mv, "Theta1" -> t1, "Theta2" -> t2,
      "GammaB" -> gamB, "DarkLeak" -> leakFraction gamB,
      "J11" -> 4 Re[dphi1 . (mrDiag * dphi1)],
      "J12" -> 4 Re[dphi1 . (mrDiag * dphi2)],
      "J22" -> 4 Re[dphi2 . (mrDiag * dphi2)]
    |>]
  ]

ComputeDetectedFIRateDark[
    nPaper_Integer, parity_String, mv_?NumericQ,
    gamB_?NumericQ, leakFraction_?NumericQ, driveAmp_?NumericQ,
    delta_?NumericQ] :=
  Module[{modeCount, t1, t2, sig, rvec, rates0, readout,
          phiSSFor, drift, h1p, h1m, h2p, h2m, dh1, dh2},
    modeCount = ChainLength[nPaper, parity];
    t1 = g0 + mv/2; t2 = g0 - mv/2;
    sig = MakeSigmaModes[modeCount];
    rvec = UniformDriveR[modeCount, driveAmp];
    rates0 = DarkStateLossRates[modeCount, gamB, leakFraction];
    readout = ReadoutMatrixB[modeCount, rates0, 0.];
    phiSSFor[ta_, tb_] := Module[{rates, xmat},
      rates = DarkStateLossRates[modeCount, gamB, leakFraction];
      xmat = MakeXWithRates[modeCount, ta, tb, rates];
      ComputePhiSSLocal[xmat, sig, rvec]
    ];
    drift[ta_, tb_] := readout . phiSSFor[ta, tb];
    h1p = drift[t1 + delta, t2]; h1m = drift[t1 - delta, t2];
    h2p = drift[t1, t2 + delta]; h2m = drift[t1, t2 - delta];
    dh1 = (h1p - h1m)/(2 delta);
    dh2 = (h2p - h2m)/(2 delta);
    TransformRateGM[<|
      "Parity" -> parity, "N" -> nPaper, "L" -> modeCount,
      "m" -> mv, "Theta1" -> t1, "Theta2" -> t2,
      "GammaB" -> gamB, "DarkLeak" -> leakFraction gamB,
      "J11" -> dh1 . dh1, "J12" -> dh1 . dh2, "J22" -> dh2 . dh2
    |>]
  ]

(* ---------------- Edge-state overlap diagnostics ---------------- *)

LowestEdgeSubspace[modeCount_Integer, t1_?NumericQ, t2_?NumericQ, count_Integer] :=
  Module[{vals, vecs, idx},
    {vals, vecs} = Eigensystem[N[SSHSingleParticleMatrix[modeCount, t1, t2]]];
    idx = Take[Ordering[Abs[vals]], count];
    Normalize /@ vecs[[idx]]
  ]

EdgeProjector[modeCount_Integer, t1_?NumericQ, t2_?NumericQ, parity_String] :=
  Module[{count = If[ToLowerCase[parity] === "odd", 1, 2], vecs},
    vecs = LowestEdgeSubspace[modeCount, t1, t2, count];
    Total[Outer[Times, #, Conjugate[#]] & /@ vecs]
  ]

CoherentAlpha[phi_List] :=
  Module[{m = Length[phi]/2},
    (phi[[1 ;; m]] + I phi[[m + 1 ;; 2 m]])/Sqrt[2]
  ]

EdgeOverlapMetrics[
    nPaper_Integer, parity_String, mv_?NumericQ,
    gamB_?NumericQ, leakFraction_?NumericQ, driveAmp_?NumericQ] :=
  Module[{modeCount, t1, t2, rates, sig, xmat, rvec, phiSS, alpha,
          proj, edgeAlpha, edgeWeight, edgeProb, dens, densityCosine,
          alphaPerpNorm, coherentFidelity},
    modeCount = ChainLength[nPaper, parity];
    t1 = g0 + mv/2; t2 = g0 - mv/2;
    rates = DarkStateLossRates[modeCount, gamB, leakFraction];
    sig = MakeSigmaModes[modeCount];
    xmat = MakeXWithRates[modeCount, t1, t2, rates];
    rvec = UniformDriveR[modeCount, driveAmp];
    phiSS = ComputePhiSSLocal[xmat, sig, rvec];
    alpha = CoherentAlpha[phiSS];
    proj = EdgeProjector[modeCount, t1, t2, parity];
    edgeAlpha = proj . alpha;
    edgeWeight = If[Norm[alpha] > 0, Re[Conjugate[edgeAlpha] . edgeAlpha]/
        Re[Conjugate[alpha] . alpha], Indeterminate];
    edgeProb = Re[Diagonal[proj]];
    edgeProb = If[Total[edgeProb] > 0, edgeProb/Total[edgeProb], edgeProb];
    dens = Abs[alpha]^2;
    dens = If[Total[dens] > 0, dens/Total[dens], dens];
    densityCosine = If[Norm[dens] Norm[edgeProb] > 0,
      (dens . edgeProb)/(Norm[dens] Norm[edgeProb]), Indeterminate];
    alphaPerpNorm = Sqrt[Max[0, Re[Conjugate[alpha - edgeAlpha] . (alpha - edgeAlpha)]]];
    coherentFidelity = Exp[-alphaPerpNorm^2];
    <|
      "Parity" -> parity, "N" -> nPaper, "L" -> modeCount,
      "m" -> mv, "Theta1" -> t1, "Theta2" -> t2,
      "EdgeDisplacementWeight" -> edgeWeight,
      "DensityCosine" -> densityCosine,
      "AlphaPerpNorm" -> alphaPerpNorm,
      "CoherentEdgeFidelityEstimate" -> coherentFidelity
    |>
  ]

(* ---------------- Plot helpers ---------------- *)

PlotCombinedTimeScan[timeData_List, parity_String] :=
  Module[{globalCurves, detectedCurves, valid, mVals, colors, dataCurves,
          dataStyles, dataLabels, refs, refStyles, refLabels, title},
    globalCurves = SparsePlotCurve /@
      (PositiveCurve /@ (DirectionCurve[#["GlobalCurve"], "m"] & /@ timeData));
    detectedCurves = SparsePlotCurve /@
      (PositiveCurve /@ (DirectionCurve[#["DetectedCurve"], "m"] & /@ timeData));
    valid = Flatten @ Position[
      MapThread[Length[#1] > 0 && Length[#2] > 0 &, {globalCurves, detectedCurves}],
      True, {1}, Heads -> False
    ];
    If[Length[valid] == 0, Return[Graphics[Text["No positive QFI/FI data"]]]];

    globalCurves = globalCurves[[valid]];
    detectedCurves = detectedCurves[[valid]];
    mVals = (#["m"] & /@ timeData[[valid]]);
    colors = OceanColors[Length[valid]];
    dataCurves = Flatten[Transpose[{globalCurves, detectedCurves}], 1];
    dataStyles = Flatten[
      Table[
        {Directive[colors[[i]], Thick], Directive[colors[[i]], Dashed, Thick]},
        {i, 1, Length[colors]}
      ],
      1
    ];
    dataLabels = Flatten[
      Table[
        {
          Row[{"m=", NumberForm[mVals[[i]], {4, 2}], " QFI"}],
          Row[{"m=", NumberForm[mVals[[i]], {4, 2}], " FI"}]
        },
        {i, 1, Length[mVals]}
      ]
    ];

    refs = ReferenceSlopeCurvesLocal[globalCurves];
    refStyles = {Directive[GrayLevel[0.45], Dashed, Thick],
      Directive[GrayLevel[0.45], Dotted, Thick]}[[;; Length[refs]]];
    refLabels = {"SQL: ~ t", "HL: ~ t^2"}[[;; Length[refs]]];
    title = parity <> " chain, Global QFI and detected FI in m direction, N=" <>
      ToString[nPaperTime] <> ", direct integral to t=" <> ToString[tMax];
    ListLinePlot[
      Join[dataCurves, refs],
      PlotStyle -> Join[dataStyles, refStyles],
      PlotLegends -> Placed[
        LineLegend[Join[dataStyles, refStyles], Join[dataLabels, refLabels],
          LegendLayout -> "Column"],
        Right
      ],
      Frame -> True,
      FrameLabel -> {"t", "Q_mm(t), F_mm(t)"},
      PlotLabel -> title,
      ScalingFunctions -> {"Log", "Log"},
      PlotRange -> All,
      ImageSize -> 980
    ]
  ]

PlotEnvironmentTimeScan[timeData_List, parity_String] :=
  Module[{environmentCurves, valid, mVals, colors, dataCurves,
          dataStyles, dataLabels, refs, refStyles, refLabels, title},
    environmentCurves = SparsePlotCurve /@
      (PositiveCurve /@ (DirectionCurve[#["EnvironmentCurve"], "m"] & /@ timeData));
    valid = Flatten @ Position[Map[Length[#] > 0 &, environmentCurves], True, {1}, Heads -> False];
    If[Length[valid] == 0, Return[Graphics[Text["No positive environment QFI data"]]]];

    environmentCurves = environmentCurves[[valid]];
    mVals = (#["m"] & /@ timeData[[valid]]);
    colors = OceanColors[Length[valid]];
    dataCurves = environmentCurves;
    dataStyles = Directive[#, Thick] & /@ colors;
    dataLabels = Table[
      Row[{"m=", NumberForm[mVals[[i]], {4, 2}], " Environment QFI"}],
      {i, 1, Length[mVals]}
    ];

    refs = ReferenceSlopeCurvesLocal[environmentCurves];
    refStyles = {Directive[GrayLevel[0.45], Dashed, Thick],
      Directive[GrayLevel[0.45], Dotted, Thick]}[[;; Length[refs]]];
    refLabels = {"SQL: ~ t", "HL: ~ t^2"}[[;; Length[refs]]];
    title = parity <> " chain, Environment QFI in m direction, N=" <>
      ToString[nPaperTime] <> ", direct integral to t=" <> ToString[tMax];
    ListLinePlot[
      Join[dataCurves, refs],
      PlotStyle -> Join[dataStyles, refStyles],
      PlotLegends -> Placed[
        LineLegend[Join[dataStyles, refStyles], Join[dataLabels, refLabels],
          LegendLayout -> "Column"],
        Right
      ],
      Frame -> True,
      FrameLabel -> {"t", "Q_mm^E(t)"},
      PlotLabel -> title,
      ScalingFunctions -> {"Log", "Log"},
      PlotRange -> All,
      ImageSize -> 980
    ]
  ]

PlotRateScan[rateData_List, parity_String, key_String, ylabel_String] :=
  Module[{groups, curves, labels, colors},
    groups = GatherBy[Select[rateData, #["Parity"] === parity &], #["N"] &];
    groups = SortBy[groups, First[#]["N"] &];
    curves = SortBy[({#["m"], #["Jmm"]} & /@ #), First] & /@ groups;
    labels = Row[{"N=", First[#]["N"]}] & /@ groups;
    colors = OceanColors[Length[curves]];
    ListLinePlot[
      curves,
      PlotStyle -> (Directive[#, Thick] & /@ colors),
      PlotLegends -> Placed[
        LineLegend[(Directive[#, Thick] & /@ colors), labels, LegendLayout -> "Column"],
        Right
      ],
      Frame -> True,
      FrameLabel -> {"m = t1 - t2", ylabel},
      PlotLabel -> parity <> " chain, " <> ylabel,
      GridLines -> {{0}, None},
      ScalingFunctions -> {"Linear", "Log"},
      PlotRange -> All,
      ImageSize -> 900
    ]
  ]

PlotOverlapScan[overlapData_List, parity_String] :=
  Module[{groups, curves, labels, colors},
    groups = GatherBy[Select[overlapData, #["Parity"] === parity &], #["N"] &];
    groups = SortBy[groups, First[#]["N"] &];
    curves = SortBy[({#["m"], #["EdgeDisplacementWeight"]} & /@ #), First] & /@ groups;
    labels = Row[{"N=", First[#]["N"]}] & /@ groups;
    colors = OceanColors[Length[curves]];
    ListLinePlot[
      curves,
      PlotStyle -> (Directive[#, Thick] & /@ colors),
      PlotLegends -> Placed[
        LineLegend[(Directive[#, Thick] & /@ colors), labels, LegendLayout -> "Column"],
        Right
      ],
      Frame -> True,
      FrameLabel -> {"m = t1 - t2", "edge displacement weight"},
      PlotLabel -> parity <> " chain, steady coherent displacement overlap with edge subspace",
      GridLines -> {{0}, None},
      PlotRange -> {0, 1.05},
      ImageSize -> 900
    ]
  ]

(* ---------------- Run ---------------- *)

If[! DirectoryQ[outDir], CreateDirectory[outDir, CreateIntermediateDirectories -> True]];

If[TrueQ[runFullScan],
  Print["Output directory: ", outDir];
  Print["Parameters: g0=", g0, ", gammaB=", gammaB,
    ", darkLeak=", darkLeakFraction gammaB, ", r0=", r0,
    ", tMax=", tMax, ", nStep=", nStep];
  Print["computeTimeCurves=", computeTimeCurves,
    ", computeSteadyScans=", computeSteadyScans];

  timeData = If[TrueQ[computeTimeCurves],
    Association @ Table[
      parity -> Table[
        Module[{global, environment, detected},
          global = ComputeGlobalQFICurveDark[nPaperTime, parity, mv,
            gammaB, darkLeakFraction, r0, tMax, nStep];
          environment = ComputeEnvironmentQFICurveDark[nPaperTime, parity, mv,
            gammaB, darkLeakFraction, r0, tMax, nStep, deltaTheta];
          detected = ComputeDetectedFICurveDark[nPaperTime, parity, mv,
            gammaB, darkLeakFraction, r0, tMax, nStep, deltaTheta];
          <|"Parity" -> parity, "N" -> nPaperTime, "m" -> mv,
            "GlobalCurve" -> global, "EnvironmentCurve" -> environment,
            "DetectedCurve" -> detected|>
        ],
        {mv, mTimeList}
      ],
      {parity, {"odd", "even"}}
    ],
    <||>
  ];

  globalRateData = If[TrueQ[computeSteadyScans],
    Flatten[
      Table[
        ComputeGlobalQFIRateDark[nv, parity, mv, gammaB, darkLeakFraction, r0],
        {parity, {"odd", "even"}}, {nv, nPaperScanList}, {mv, mSteadyList}
      ],
      2
    ],
    {}
  ];

  environmentRateData = If[TrueQ[computeSteadyScans],
    Flatten[
      Table[
        ComputeEnvironmentQFIRateDark[nv, parity, mv, gammaB, darkLeakFraction, r0, deltaTheta],
        {parity, {"odd", "even"}}, {nv, nPaperScanList}, {mv, mSteadyList}
      ],
      2
    ],
    {}
  ];

  detectedRateData = If[TrueQ[computeSteadyScans],
    Flatten[
      Table[
        ComputeDetectedFIRateDark[nv, parity, mv, gammaB, darkLeakFraction, r0, deltaTheta],
        {parity, {"odd", "even"}}, {nv, nPaperScanList}, {mv, mSteadyList}
      ],
      2
    ],
    {}
  ];

  overlapData = If[TrueQ[computeSteadyScans],
    Flatten[
      Table[
        EdgeOverlapMetrics[nv, parity, mv, gammaB, darkLeakFraction, r0],
        {parity, {"odd", "even"}}, {nv, nPaperScanList}, {mv, mSteadyList}
      ],
      2
    ],
    {}
  ];

  resultData =
    <|"Parameters" -> <|"g0" -> g0, "GammaB" -> gammaB,
        "DarkLeakFraction" -> darkLeakFraction,
        "DarkLeakRate" -> darkLeakFraction gammaB, "r0" -> r0,
        "NTime" -> nPaperTime, "NScanList" -> nPaperScanList,
        "mTimeList" -> mTimeList, "mSteadyList" -> mSteadyList,
        "tMax" -> tMax, "nStep" -> nStep,
        "Scheme" -> "B-sublattice loss/readout, uniform x drive"|>,
      "TimeData" -> timeData, "GlobalRateData" -> globalRateData,
      "EnvironmentRateData" -> environmentRateData,
      "DetectedRateData" -> detectedRateData, "OverlapData" -> overlapData|>;

  Export[FileNameJoin[{outDir, "dark_state_uniform_drive_data.wl"}], resultData];
  Export[FileNameJoin[{outDir, "dark_state_uniform_drive_data.wdx"}], resultData];
  darkStateUniformDriveData = resultData;
  DumpSave[FileNameJoin[{outDir, "dark_state_uniform_drive_data.mx"}],
    darkStateUniformDriveData];

  Do[
    If[TrueQ[computeTimeCurves],
      Export[FileNameJoin[{outDir, parity <> "_qfi_fi_vs_t_m_scan.png"}],
        PlotCombinedTimeScan[timeData[parity], parity],
        ImageResolution -> 180];
      Export[FileNameJoin[{outDir, parity <> "_environment_qfi_vs_t_m_scan.png"}],
        PlotEnvironmentTimeScan[timeData[parity], parity],
        ImageResolution -> 180]
    ];
    If[TrueQ[computeSteadyScans],
      Export[FileNameJoin[{outDir, parity <> "_steady_qfi_rate_vs_m_N_scan.png"}],
        PlotRateScan[globalRateData, parity, "Jmm", "steady Global QFI rate J_mm"],
        ImageResolution -> 180];
      Export[FileNameJoin[{outDir, parity <> "_steady_environment_qfi_rate_vs_m_N_scan.png"}],
        PlotRateScan[environmentRateData, parity, "Jmm", "steady Environment QFI rate J_mm"],
        ImageResolution -> 180];
      Export[FileNameJoin[{outDir, parity <> "_steady_fi_rate_vs_m_N_scan.png"}],
        PlotRateScan[detectedRateData, parity, "Jmm", "steady detected FI rate J_mm"],
        ImageResolution -> 180];
      Export[FileNameJoin[{outDir, parity <> "_edge_overlap_vs_m_N_scan.png"}],
        PlotOverlapScan[overlapData, parity],
        ImageResolution -> 180]
    ],
    {parity, {"odd", "even"}}
  ];

  Print["Finished. Output directory: ", outDir],

  Print["runFullScan=False; definitions loaded only."]
]
