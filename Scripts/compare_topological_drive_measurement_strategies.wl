(* ::Package:: *)

(* ============================================================
   compare_topological_drive_measurement_strategies.wl

   Strategy comparison for using SSH topology, especially OBC
   edge-state physics, rather than only projecting onto the bulk
   k=pi critical mode.

   The script reuses the existing Gaussian QFI utilities, but keeps
   all strategy-specific drive/loss/readout code local to this file.

   Outputs:
     topological_strategy_outputs/<timestamp>/
       strategy_summary.wl
       rate_data.wl
       curve_data.wl
       *.png
   ============================================================ *)

$SSHCMRunDemo = False;
$SSHBoundaryCondition = "OBC";

scriptDir = If[
  StringQ[$InputFileName] && $InputFileName =!= "" && FileExistsQ[$InputFileName],
  DirectoryName[$InputFileName],
  Directory[]
];
SetDirectory[scriptDir];
Get["SSH_continuous_measurement_trajectory_FI.wl"];

ClearAll[
  NormalizeProfile, XProfile, PProfile, MakeDriveRByProfile,
  EdgeProfiles, RandomStaticProfile, RandomSiteSet,
  DriveXProfile, LossRateProfile, ReadoutEtaProfile,
  RandomPositiveProfile,
  SiteReadoutRow, MakeReadoutMatrix,
  MakeXWithLossRates, PhotonNumberFromRVec, ComputePhiPathWithR,
  HomodyneDriftPathWithReadout, ComputeDetectedFICurveStrategy,
  ComputeGlobalQFIMCurveStrategy, ComputeQFIRateStrategy,
  ComputeDetectedFIRateStrategy, AppendAsymptoticTailQFIM,
  AddLongTimeTailsToCurveData,
  StrategyTag, StrategyLabel, DirectionColumn, ExtractDirectionCurve,
  LogSpacedGrid, ReferenceSlopeCurves,
  MakeStrategyComparisonPlots, ExtendExistingTopologicalStrategyOutput,
  RunTopologicalStrategyComparison
];

NormalizeProfile[v_List, target_?NumericQ] := Module[{nv = Norm[N[v]]},
  If[nv == 0 || !NumericQ[nv],
    N[v],
    N[target v/nv]
  ]
]

XProfile[v_List, nCell_Integer, r0_?NumericQ] :=
  NormalizeProfile[v, r0 Sqrt[2 nCell]]

PProfile[v_List, nCell_Integer, r0_?NumericQ] :=
  NormalizeProfile[v, r0 Sqrt[2 nCell]]

MakeDriveRByProfile[xPart_List, pPart_List:Automatic] := Module[{m = Length[xPart]},
  Join[N[xPart], If[pPart === Automatic, ConstantArray[0., m], N[pPart]]]
]

EdgeProfiles[nCell_Integer, t1_?NumericQ, t2_?NumericQ] :=
  Module[{m = 2 nCell, ratio, left, right, both, alt},
    ratio = If[Abs[t2] > 10^-12, Abs[t1/t2], 0.];
    ratio = Min[ratio, 0.999];

    left = ConstantArray[0., m];
    Do[
      left[[2 j - 1]] = (-ratio)^(j - 1),
      {j, 1, nCell}
    ];

    right = ConstantArray[0., m];
    Do[
      right[[2 j]] = (-ratio)^(nCell - j),
      {j, 1, nCell}
    ];

    both = left + right;
    alt = Table[
      If[OddQ[k], (-1)^((k + 1)/2), (-1)^(k/2)],
      {k, 1, m}
    ];

    <|
      "LeftEdge" -> left,
      "RightEdge" -> right,
      "BothEdges" -> both,
      "EdgeDifference" -> left - right,
      "Alternating" -> alt,
      "Uniform" -> ConstantArray[1., m],
      "LeftBoundarySite" -> UnitVector[m, 1],
      "RightBoundarySite" -> UnitVector[m, m],
      "BothBoundarySites" -> UnitVector[m, 1] + UnitVector[m, m],
      "BoundaryDifference" -> UnitVector[m, 1] - UnitVector[m, m]
    |>
  ]

RandomStaticProfile[nCell_Integer, seed_Integer] :=
  BlockRandom[
    SeedRandom[seed];
    RandomVariate[NormalDistribution[0, 1], 2 nCell]
  ]

RandomSiteSet[nCell_Integer, seed_Integer, count_Integer] :=
  BlockRandom[
    SeedRandom[seed];
    Sort @ RandomSample[Range[2 nCell], count]
  ]

RandomPositiveProfile[n_Integer, seed_Integer] :=
  BlockRandom[
    SeedRandom[seed];
    RandomVariate[GammaDistribution[2, 1], n]
  ]

DriveXProfile[nCell_Integer, t1_?NumericQ, t2_?NumericQ,
    r0_?NumericQ, strategy_Association] :=
  Module[{profiles, driveKey, raw, seed, edgeEnvelope, sites},
    profiles = EdgeProfiles[nCell, t1, t2];
    driveKey = Lookup[strategy, "Drive", "Alternating"];
    seed = Lookup[strategy, "DriveSeed", 1001];
    raw = Switch[driveKey,
      "RandomBulk",
        RandomStaticProfile[nCell, seed],

      "RandomEdgeWeighted",
        edgeEnvelope = Abs[profiles["BothEdges"]];
        RandomStaticProfile[nCell, seed] *
          (0.10 + If[Max[edgeEnvelope] > 0, edgeEnvelope/Max[edgeEnvelope], edgeEnvelope]),

      "RandomTwoSites",
        sites = Lookup[strategy, "DriveSites",
          RandomSiteSet[nCell, seed, 2]];
        Sum[(-1)^(i - 1) UnitVector[2 nCell, sites[[i]]],
          {i, 1, Length[sites]}],

      _,
        Lookup[profiles, driveKey, profiles["Alternating"]]
    ];
    XProfile[raw, nCell, r0]
  ]

LossRateProfile[nCell_Integer, gam_?NumericQ, strategy_Association] :=
  Module[{m = 2 nCell, lossKey, rates, edgeSites, bulk, edge,
          profile, profNorm},
    lossKey = Lookup[strategy, "Loss", "Uniform"];
    edgeSites = {1, m};
    Switch[lossKey,
      "Uniform",
        rates = ConstantArray[gam, m],

      "EdgeOnly",
        rates = ConstantArray[Lookup[strategy, "BulkLeakFraction", 0.02] gam, m];
        rates[[edgeSites]] = Lookup[strategy, "EdgeLossFactor", 1.0] gam,

      "EdgeEnhanced",
        bulk = Lookup[strategy, "BulkLossFraction", 0.15] gam;
        edge = Lookup[strategy, "EdgeLossFactor", 1.0] gam;
        rates = ConstantArray[bulk, m];
        rates[[edgeSites]] = edge,

      "EdgeWeak",
        bulk = Lookup[strategy, "BulkLossFraction", 0.02] gam;
        edge = Lookup[strategy, "EdgeLossFactor", 0.25] gam;
        rates = ConstantArray[bulk, m];
        rates[[edgeSites]] = edge,

      "EdgeProfile",
        profile = Abs[EdgeProfiles[nCell, Lookup[strategy, "T1ForLoss", 0.8],
            Lookup[strategy, "T2ForLoss", 1.0]]["BothEdges"]];
        profNorm = If[Max[profile] > 0, profile/Max[profile], profile];
        bulk = Lookup[strategy, "BulkLossFraction", 0.05] gam;
        edge = Lookup[strategy, "EdgeLossFactor", 1.0] gam;
        rates = bulk + (edge - bulk) profNorm,

      "EdgeProfileProb",
        profile = Abs[EdgeProfiles[nCell, Lookup[strategy, "T1ForLoss", 0.8],
            Lookup[strategy, "T2ForLoss", 1.0]]["BothEdges"]]^2;
        profNorm = If[Total[profile] > 0, profile/Total[profile], profile];
        bulk = Lookup[strategy, "BulkLossFraction", 0.02] gam;
        edge = Lookup[strategy, "EdgeLossFactor", 1.0] gam;
        rates = bulk + edge profNorm,

      "BSublatticeDark",
        rates = ConstantArray[Lookup[strategy, "ALeakFraction", 0.02] gam, m];
        rates[[Select[Range[m], EvenQ]]] = Lookup[strategy, "BLossFactor", 1.0] gam,

      "RandomStrength",
        profile = RandomPositiveProfile[m, Lookup[strategy, "LossSeed", 5101]];
        profNorm = If[Total[profile] > 0, profile/Total[profile], profile];
        rates = gam m profNorm,

      _,
        rates = ConstantArray[gam, m]
    ];
    N[rates]
  ]

ReadoutEtaProfile[nCell_Integer, t1_?NumericQ, t2_?NumericQ,
    strategy_Association] :=
  Module[{m = 2 nCell, readoutKey, eta, profiles, profile},
    readoutKey = Lookup[strategy, "Readout", "All"];
    profiles = EdgeProfiles[nCell, t1, t2];
    Switch[readoutKey,
      "All",
        eta = ConstantArray[1., m],

      "Edges",
        eta = ConstantArray[0., m];
        eta[[{1, m}]] = 1.,

      "LeftEdge",
        eta = UnitVector[m, 1],

      "RightEdge",
        eta = UnitVector[m, m],

      "EdgeProfile",
        profile = Abs[profiles["BothEdges"]];
        eta = If[Max[profile] > 0, profile/Max[profile], profile],

      "EdgeProfileProb",
        profile = Abs[profiles["BothEdges"]]^2;
        eta = If[Total[profile] > 0, profile/Total[profile], profile],

      "BoundaryDifference",
        eta = ConstantArray[0., m];
        eta[[{1, m}]] = 1.,

      "BSubLattice",
        eta = ConstantArray[0., m];
        eta[[Select[Range[m], EvenQ]]] = 1.,

      "ASubLattice",
        eta = ConstantArray[0., m];
        eta[[Select[Range[m], OddQ]]] = 1.,

      "RandomStrength",
        profile = RandomPositiveProfile[m, Lookup[strategy, "ReadoutSeed", 6101]];
        eta = If[Total[profile] > 0, profile/Total[profile], profile],

      _,
        eta = ConstantArray[1., m]
    ];
    N[eta]
  ]

SiteReadoutRow[m_Integer, gamRates_List, site_Integer, weight_:1.,
    phase_:0.] :=
  Module[{row = ConstantArray[0., 2 m]},
    row[[site]] = N[weight Sqrt[2 gamRates[[site]]] Cos[phase]];
    row[[m + site]] = N[weight Sqrt[2 gamRates[[site]]] Sin[phase]];
    row
  ]

MakeReadoutMatrix[nCell_Integer, t1_?NumericQ, t2_?NumericQ,
    gamRates_List, strategy_Association] :=
  Module[{m = 2 nCell, readoutKey, eta, phase, profiles, profile,
          sites, weights, seed, count},
    readoutKey = Lookup[strategy, "Readout", "All"];
    phase = Lookup[strategy, "Phase", 0.];
    profiles = EdgeProfiles[nCell, t1, t2];
    Switch[readoutKey,
      "All",
        Table[SiteReadoutRow[m, gamRates, ell, 1., phase], {ell, 1, m}],

      "Edges",
        Table[SiteReadoutRow[m, gamRates, ell, 1., phase], {ell, {1, m}}],

      "EdgeProfile",
        profile = Abs[profiles["BothEdges"]];
        eta = If[Max[profile] > 0, profile/Max[profile], profile];
        Table[
          SiteReadoutRow[m, gamRates, ell, Sqrt[eta[[ell]]], phase],
          {ell, Select[Range[m], eta[[#]] > 10^-10 &]}
        ],

      "EdgeProfileProb",
        profile = Abs[profiles["BothEdges"]]^2;
        eta = If[Total[profile] > 0, profile/Total[profile], profile];
        Table[
          SiteReadoutRow[m, gamRates, ell, Sqrt[eta[[ell]]], phase],
          {ell, Select[Range[m], eta[[#]] > 10^-12 &]}
        ],

      "BoundaryCollectiveSum",
        {SiteReadoutRow[m, gamRates, 1, 1., phase] +
          SiteReadoutRow[m, gamRates, m, 1., phase]},

      "BoundaryDifference",
        {SiteReadoutRow[m, gamRates, 1, 1., phase] -
          SiteReadoutRow[m, gamRates, m, 1., phase]},

      "BSubLattice",
        Table[SiteReadoutRow[m, gamRates, ell, 1., phase],
          {ell, Select[Range[m], EvenQ]}],

      "ASubLattice",
        Table[SiteReadoutRow[m, gamRates, ell, 1., phase],
          {ell, Select[Range[m], OddQ]}],

      "RandomStrength",
        profile = RandomPositiveProfile[m, Lookup[strategy, "ReadoutSeed", 6101]];
        eta = If[Total[profile] > 0, profile/Total[profile], profile];
        Table[
          SiteReadoutRow[m, gamRates, ell, Sqrt[eta[[ell]]], phase],
          {ell, Select[Range[m], eta[[#]] > 10^-12 &]}
        ],

      "EdgeCollective",
        profile = profiles["BothEdges"];
        profile = If[Norm[profile] > 0, Sqrt[2] profile/Norm[profile], profile];
        {Total[
          Table[SiteReadoutRow[m, gamRates, ell, profile[[ell]], phase],
            {ell, 1, m}]
        ]},

      "RandomTwoSeparate",
        seed = Lookup[strategy, "ReadoutSeed", 2001];
        sites = Lookup[strategy, "ReadoutSites", RandomSiteSet[nCell, seed, 2]];
        Table[SiteReadoutRow[m, gamRates, ell, 1., phase], {ell, sites}],

      "RandomTwoCollectiveSum",
        seed = Lookup[strategy, "ReadoutSeed", 2001];
        sites = Lookup[strategy, "ReadoutSites", RandomSiteSet[nCell, seed, 2]];
        {Total[Table[SiteReadoutRow[m, gamRates, ell, 1., phase], {ell, sites}]]},

      "RandomTwoCollectiveDiff",
        seed = Lookup[strategy, "ReadoutSeed", 2001];
        sites = Lookup[strategy, "ReadoutSites", RandomSiteSet[nCell, seed, 2]];
        weights = {1., -1.};
        {Total[
          Table[SiteReadoutRow[m, gamRates, sites[[i]], weights[[i]], phase],
            {i, 1, Length[sites]}]
        ]},

      "RandomFourCollective",
        seed = Lookup[strategy, "ReadoutSeed", 2001];
        count = Lookup[strategy, "ReadoutCount", 4];
        sites = Lookup[strategy, "ReadoutSites", RandomSiteSet[nCell, seed, count]];
        weights = BlockRandom[
          SeedRandom[Lookup[strategy, "ReadoutWeightSeed", seed + 17]];
          RandomChoice[{-1., 1.}, Length[sites]]
        ];
        {Total[
          Table[SiteReadoutRow[m, gamRates, sites[[i]], weights[[i]], phase],
            {i, 1, Length[sites]}]
        ]},

      _,
        Table[SiteReadoutRow[m, gamRates, ell, 1., phase], {ell, 1, m}]
    ]
  ]

MakeXWithLossRates[nCell_Integer, t1_?NumericQ, t2_?NumericQ,
    gamRates_List] :=
  Module[{m = 2 nCell, sig, hmat, damp},
    sig = MakeSigma[m];
    hmat = MakeH[nCell, t1, t2];
    damp = DiagonalMatrix[Join[gamRates, gamRates]/2.];
    sig . hmat - damp
  ]

PhotonNumberFromRVec[xmat_, sigmat_, rvec_] :=
  Module[{phiSS = ComputePhiSS[xmat, sigmat, rvec]},
    Re[phiSS . phiSS]/2
  ]

ComputePhiPathWithR[xmat_, sigmat_, rvec_, tMax_?NumericQ, nStep_Integer] :=
  Module[{dt = N[tMax/nStep]},
    Table[ComputePhi[xmat, sigmat, rvec, (k - 1) dt], {k, 1, nStep + 1}]
  ]

HomodyneDriftPathWithReadout[phiPath_List, readoutMatrix_List] :=
  (readoutMatrix . # & /@ phiPath)

ComputeDetectedFICurveStrategy[
    nCell_Integer, t1_?NumericQ, t2_?NumericQ, gam_?NumericQ,
    r0_?NumericQ, tMax_?NumericQ, nStep_Integer,
    strategy_Association, delta_:10^-3] :=
  Module[{m = 2 nCell, sigmat, times, dt, rvec,
          baseRates, readoutMatrix,
          pathFor, driftFor, h1p, h1m, h2p, h2m, dh1, dh2,
          fimCurve, acc11 = 0., acc12 = 0., acc22 = 0., k},

    sigmat = MakeSigma[m];
    times = TimeGrid[tMax, nStep];
    dt = N[tMax/nStep];
    rvec = MakeDriveRByProfile[
      DriveXProfile[nCell, t1, t2, r0, strategy]
    ];
    baseRates = LossRateProfile[nCell, gam, Join[strategy,
      <|"T1ForLoss" -> t1, "T2ForLoss" -> t2|>]];
    readoutMatrix = MakeReadoutMatrix[nCell, t1, t2, baseRates, strategy];

    pathFor[ta_, tb_] := Module[{rates, xmat},
      rates = LossRateProfile[nCell, gam, Join[strategy,
        <|"T1ForLoss" -> ta, "T2ForLoss" -> tb|>]];
      xmat = MakeXWithLossRates[nCell, ta, tb, rates];
      ComputePhiPathWithR[xmat, sigmat, rvec, tMax, nStep]
    ];

    driftFor[ta_, tb_] :=
      HomodyneDriftPathWithReadout[pathFor[ta, tb], readoutMatrix]
    ;

    h1p = driftFor[t1 + delta, t2];
    h1m = driftFor[t1 - delta, t2];
    h2p = driftFor[t1, t2 + delta];
    h2m = driftFor[t1, t2 - delta];

    dh1 = (h1p - h1m)/(2 delta);
    dh2 = (h2p - h2m)/(2 delta);

    fimCurve = Table[
      If[k > 1,
        acc11 += dt (dh1[[k]] . dh1[[k]]);
        acc12 += dt (dh1[[k]] . dh2[[k]]);
        acc22 += dt (dh2[[k]] . dh2[[k]]);
      ];
      {times[[k]], acc11, acc12, acc22},
      {k, 1, nStep + 1}
    ];

    fimCurve
  ]

ComputeGlobalQFIMCurveStrategy[
    nCell_Integer, t1_?NumericQ, t2_?NumericQ, gam_?NumericQ,
    r0_?NumericQ, tMax_?NumericQ, nStep_Integer,
    strategy_Association] :=
  Module[{dt, sigmat, gamRates, xmat, k1, k2, rvec, nTau,
          phiTab, gTab, s11Tab, s12Tab, s22Tab,
          q11Vec, q12Vec, q22Vec, tList, scale, n, ka, kbMax},

    dt = N[tMax/nStep];
    sigmat = MakeSigma[2 nCell];
    gamRates = LossRateProfile[nCell, gam, Join[strategy,
      <|"T1ForLoss" -> t1, "T2ForLoss" -> t2|>]];
    xmat = MakeXWithLossRates[nCell, t1, t2, gamRates];
    k1 = MakeK1[nCell];
    k2 = MakeK2[nCell];
    rvec = MakeDriveRByProfile[
      DriveXProfile[nCell, t1, t2, r0, strategy]
    ];
    nTau = nStep + 1;
    scale = 8 nCell dt^2;

    Print[
      "    Global QFI strategy=", StrategyTag[strategy],
      ", N=", nCell, ", dim=", 4 nCell,
      ", tMax=", tMax, ", nStep=", nStep
    ];

    phiTab = Table[
      ComputePhi[xmat, sigmat, rvec, (k - 1) dt],
      {k, 1, nTau}
    ];

    gTab = Table[
      ComputeGreen[xmat, sigmat, (k - 1) dt],
      {k, 1, nTau}
    ];

    s11Tab = Table[
      If[ka + kb - 1 <= nTau,
        ComputeS[phiTab[[ka + kb - 1]], phiTab[[ka]], k1, k1,
          gTab[[kb]], nCell],
        0.
      ],
      {ka, 1, nTau}, {kb, 1, nTau}
    ];

    s12Tab = Table[
      If[ka + kb - 1 <= nTau,
        ComputeS[phiTab[[ka + kb - 1]], phiTab[[ka]], k1, k2,
          gTab[[kb]], nCell],
        0.
      ],
      {ka, 1, nTau}, {kb, 1, nTau}
    ];

    s22Tab = Table[
      If[ka + kb - 1 <= nTau,
        ComputeS[phiTab[[ka + kb - 1]], phiTab[[ka]], k2, k2,
          gTab[[kb]], nCell],
        0.
      ],
      {ka, 1, nTau}, {kb, 1, nTau}
    ];

    tList = TimeGrid[tMax, nStep];
    q11Vec = ConstantArray[0., nTau];
    q12Vec = ConstantArray[0., nTau];
    q22Vec = ConstantArray[0., nTau];

    Do[
      Do[
        kbMax = Min[n + 2 - ka, nTau];
        If[kbMax >= 1,
          q11Vec[[n + 1]] += Total[s11Tab[[ka, 1 ;; kbMax]]];
          q12Vec[[n + 1]] += Total[s12Tab[[ka, 1 ;; kbMax]]];
          q22Vec[[n + 1]] += Total[s22Tab[[ka, 1 ;; kbMax]]];
        ],
        {ka, 1, n + 1}
      ];
      q11Vec[[n + 1]] *= scale;
      q12Vec[[n + 1]] *= scale;
      q22Vec[[n + 1]] *= scale,
      {n, 1, nStep}
    ];

    Transpose[{tList, q11Vec, q12Vec, q22Vec}]
  ]

ComputeQFIRateStrategy[
    nCell_Integer, t1_?NumericQ, t2_?NumericQ, gam_?NumericQ,
    r0_?NumericQ, strategy_Association] :=
  Module[{m2 = 4 nCell, sigmat, gamRates, xmat, k1, k2, rvec,
          phiSS, xinv, pplus, psiTerm, j11, j12, j22,
          jgg, jmm, jgm, nCoh},

    sigmat = MakeSigma[2 nCell];
    gamRates = LossRateProfile[nCell, gam, Join[strategy,
      <|"T1ForLoss" -> t1, "T2ForLoss" -> t2|>]];
    xmat = MakeXWithLossRates[nCell, t1, t2, gamRates];
    k1 = MakeK1[nCell];
    k2 = MakeK2[nCell];
    rvec = MakeDriveRByProfile[
      DriveXProfile[nCell, t1, t2, r0, strategy]
    ];

    phiSS = ComputePhiSS[xmat, sigmat, rvec];
    xinv = Inverse[xmat + 0. I];
    pplus = (IdentityMatrix[m2] + I sigmat)/2;

    psiTerm[ka_, kb_] := phiSS . (ka . (xinv . (pplus . (kb . phiSS))));

    j11 = -4 Re[psiTerm[k1, k1] + psiTerm[k1, k1]];
    j12 = -4 Re[psiTerm[k1, k2] + psiTerm[k2, k1]];
    j22 = -4 Re[psiTerm[k2, k2] + psiTerm[k2, k2]];

    jgg = j11 + j22 + 2 j12;
    jmm = (j11 + j22 - 2 j12)/4;
    jgm = (j11 - j22)/2;
    nCoh = Re[phiSS . phiSS]/2;

    <|
      "Strategy" -> StrategyTag[strategy],
      "Label" -> StrategyLabel[strategy],
      "N" -> nCell,
      "Theta1" -> t1,
      "Theta2" -> t2,
      "g" -> (t1 + t2)/2,
      "m" -> t1 - t2,
      "J11" -> j11,
      "J12" -> j12,
      "J22" -> j22,
      "Jgg" -> jgg,
      "Jmm" -> jmm,
      "Jgm" -> jgm,
      "Ncoh" -> nCoh,
      "JggPerPhoton" -> If[nCoh > 0, jgg/nCoh, Indeterminate],
      "JmmPerPhoton" -> If[nCoh > 0, jmm/nCoh, Indeterminate]
    |>
  ]

ComputeDetectedFIRateStrategy[
    nCell_Integer, t1_?NumericQ, t2_?NumericQ, gam_?NumericQ,
    r0_?NumericQ, strategy_Association, delta_:10^-3] :=
  Module[{m = 2 nCell, sigmat, rvec, baseRates, readoutMatrix,
          phiSSFor, driftSS, h1p, h1m, h2p, h2m, dh1, dh2},

    sigmat = MakeSigma[m];
    rvec = MakeDriveRByProfile[
      DriveXProfile[nCell, t1, t2, r0, strategy]
    ];
    baseRates = LossRateProfile[nCell, gam, Join[strategy,
      <|"T1ForLoss" -> t1, "T2ForLoss" -> t2|>]];
    readoutMatrix = MakeReadoutMatrix[nCell, t1, t2, baseRates, strategy];

    phiSSFor[ta_, tb_] := Module[{rates, xmat},
      rates = LossRateProfile[nCell, gam, Join[strategy,
        <|"T1ForLoss" -> ta, "T2ForLoss" -> tb|>]];
      xmat = MakeXWithLossRates[nCell, ta, tb, rates];
      ComputePhiSS[xmat, sigmat, rvec]
    ];
    driftSS[ta_, tb_] := readoutMatrix . phiSSFor[ta, tb];

    h1p = driftSS[t1 + delta, t2];
    h1m = driftSS[t1 - delta, t2];
    h2p = driftSS[t1, t2 + delta];
    h2m = driftSS[t1, t2 - delta];

    dh1 = (h1p - h1m)/(2 delta);
    dh2 = (h2p - h2m)/(2 delta);

    <|
      "J11" -> dh1 . dh1,
      "J12" -> dh1 . dh2,
      "J22" -> dh2 . dh2
    |>
  ]

AppendAsymptoticTailQFIM[curve_List, rate_Association,
    tailTMax_?NumericQ, tailPoints_Integer:120] :=
  Module[{last, t0, q0, tVals, j11, j12, j22},
    If[Length[curve] == 0, Return[curve]];
    last = Last[curve];
    t0 = last[[1]];
    If[tailTMax <= t0, Return[curve]];
    q0 = last[[2 ;; 4]];
    {j11, j12, j22} = Lookup[rate, {"J11", "J12", "J22"}, 0.];
    tVals = Rest @ LogSpacedGrid[t0, tailTMax, tailPoints + 1];
    Join[
      curve,
      ({#, q0[[1]] + j11 (# - t0),
           q0[[2]] + j12 (# - t0),
           q0[[3]] + j22 (# - t0)} & /@ tVals)
    ]
  ]

AddLongTimeTailsToCurveData[curveData_List,
    nCell_Integer, t1_?NumericQ, t2_?NumericQ, gam_?NumericQ,
    r0_?NumericQ, tailTMax_?NumericQ, tailPoints_Integer:120] :=
  Table[
    Module[{strat = entry["Parameters"], globalRate, detectedRate},
      globalRate = ComputeQFIRateStrategy[nCell, t1, t2, gam, r0, strat];
      detectedRate = ComputeDetectedFIRateStrategy[nCell, t1, t2, gam, r0, strat];
      Join[
        entry,
        <|
          "ExactGlobalCurve" -> entry["GlobalCurve"],
          "ExactDetectedCurve" -> entry["DetectedCurve"],
          "GlobalCurve" -> AppendAsymptoticTailQFIM[
            entry["GlobalCurve"], globalRate, tailTMax, tailPoints
          ],
          "DetectedCurve" -> AppendAsymptoticTailQFIM[
            entry["DetectedCurve"], detectedRate, tailTMax, tailPoints
          ],
          "GlobalAsymptoticRate" -> globalRate,
          "DetectedAsymptoticRate" -> detectedRate,
          "TailTMax" -> tailTMax,
          "TailPoints" -> tailPoints
        |>
      ]
    ],
    {entry, curveData}
  ]

StrategyTag[strategy_Association] := Lookup[strategy, "Name", "strategy"]
StrategyLabel[strategy_Association] := Lookup[strategy, "Label", StrategyTag[strategy]]

DirectionColumn[direction_String] :=
  Switch[direction,
    "g" | "G" | "gg" | "Qgg", 2,
    "m" | "M" | "mm" | "Qmm", 3,
    "gm" | "mg" | "Qgm", 4,
    _, 3
  ]

ExtractDirectionCurve[curve_List, direction_String] :=
  TransformQFIMCurveGM[curve][[All, {1, DirectionColumn[direction]}]]

LogSpacedGrid[tMin_?NumericQ, tMax_?NumericQ, n_Integer:240] :=
  Exp[Subdivide[Log[tMin], Log[tMax], n - 1]]

ReferenceSlopeCurves[curves_List, n_Integer:240] :=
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

    tVals = LogSpacedGrid[tMin, tMax, n];
    {
      ({#, (yRef/tRef) #} & /@ tVals),
      ({#, (yRef/tRef^2) #^2} & /@ tVals)
    }
  ]

MakeStrategyComparisonPlots[curveData_List, rateData_List, outDir_String,
    direction_String:"m"] :=
  Module[{colors, rateColors, labels, globalCurves, detectedCurves,
          validPositions, rateGroups, qLabel, jKey, jpKey, pltGlobal,
          pltDetected, pltRate, pltPerPhoton, rateSeries, perPhotonSeries,
          globalRefs, detectedRefs, refStyles, refLabels},

    labels = Lookup[curveData, "Label"];
    qLabel = If[direction === "g", "g", "m"];
    jKey = If[direction === "g", "Jgg", "Jmm"];
    jpKey = If[direction === "g", "JggPerPhoton", "JmmPerPhoton"];

    globalCurves =
      PositiveDirectionCurve[ExtractDirectionCurve[#["GlobalCurve"], direction]] & /@
        curveData;
    detectedCurves =
      PositiveDirectionCurve[ExtractDirectionCurve[#["DetectedCurve"], direction]] & /@
        curveData;
    validPositions = Flatten @ Position[
      MapThread[Length[#1] > 0 && Length[#2] > 0 &, {globalCurves, detectedCurves}],
      True, {1}, Heads -> False
    ];
    If[Length[validPositions] == 0, Return[$Failed]];
    labels = labels[[validPositions]];
    globalCurves = globalCurves[[validPositions]];
    detectedCurves = detectedCurves[[validPositions]];
    colors = ColorData[97] /@ Range[Length[globalCurves]];
    globalRefs = ReferenceSlopeCurves[globalCurves];
    detectedRefs = ReferenceSlopeCurves[detectedCurves];
    refStyles = {
      Directive[GrayLevel[0.35], Dashed, Thick],
      Directive[GrayLevel[0.35], Dotted, Thick]
    };
    refLabels = {"SQL ref, proportional to t", "HL ref, proportional to t^2"};

    pltGlobal = ListLinePlot[
      Join[globalCurves, globalRefs],
      PlotStyle -> Join[
        (Directive[#, Thick] & /@ colors),
        refStyles[[;; Length[globalRefs]]]
      ],
      PlotLegends -> Placed[
        Join[labels, refLabels[[;; Length[globalRefs]]]],
        Right
      ],
      Frame -> True,
      FrameLabel -> {"t", "Global QFI Q_" <> qLabel <> qLabel <> "(t)"},
      PlotRange -> All,
      ScalingFunctions -> {"Log", "Log"},
      ImageSize -> 960
    ];

    pltDetected = ListLinePlot[
      Join[detectedCurves, detectedRefs],
      PlotStyle -> Join[
        (Directive[#, Thick] & /@ colors),
        refStyles[[;; Length[detectedRefs]]]
      ],
      PlotLegends -> Placed[
        Join[labels, refLabels[[;; Length[detectedRefs]]]],
        Right
      ],
      Frame -> True,
      FrameLabel -> {"t", "Detected homodyne FI F_" <> qLabel <> qLabel <> "(t)"},
      PlotRange -> All,
      ScalingFunctions -> {"Log", "Log"},
      ImageSize -> 960
    ];

    rateGroups = GatherBy[rateData, #["Strategy"] &];
    rateColors = ColorData[97] /@ Range[Length[rateGroups]];
    rateSeries = Table[
      SortBy[
        Select[({#["m"], #[jKey]} & /@ group),
          NumericQ[#[[1]]] && NumericQ[#[[2]]] && #[[2]] > 0 &],
        First
      ],
      {group, rateGroups}
    ];

    perPhotonSeries = Table[
      SortBy[
        Select[({#["m"], #[jpKey]} & /@ group),
          NumericQ[#[[1]]] && NumericQ[#[[2]]] && #[[2]] > 0 &],
        First
      ],
      {group, rateGroups}
    ];

    pltRate = ListLinePlot[
      rateSeries,
      PlotStyle -> (Directive[#, Thick] & /@ rateColors),
      PlotLegends -> Placed[(First[#]["Label"] & /@ rateGroups), Right],
      Frame -> True,
      FrameLabel -> {"m = theta1 - theta2", "QFI rate " <> jKey},
      GridLines -> {{0}, None},
      PlotRange -> All,
      ScalingFunctions -> {"Linear", "Log"},
      ImageSize -> 960
    ];

    pltPerPhoton = ListLinePlot[
      perPhotonSeries,
      PlotStyle -> (Directive[#, Thick] & /@ rateColors),
      PlotLegends -> Placed[(First[#]["Label"] & /@ rateGroups), Right],
      Frame -> True,
      FrameLabel -> {"m = theta1 - theta2", "per-photon rate " <> jpKey},
      GridLines -> {{0}, None},
      PlotRange -> All,
      ScalingFunctions -> {"Linear", "Log"},
      ImageSize -> 960
    ];

    Export[FileNameJoin[{outDir, "global_QFI_vs_t_" <> qLabel <> ".png"}], pltGlobal, ImageResolution -> 160];
    Export[FileNameJoin[{outDir, "detected_FI_vs_t_" <> qLabel <> ".png"}], pltDetected, ImageResolution -> 160];
    Export[FileNameJoin[{outDir, "QFI_rate_vs_m_" <> qLabel <> ".png"}], pltRate, ImageResolution -> 160];
    Export[FileNameJoin[{outDir, "QFI_rate_per_photon_vs_m_" <> qLabel <> ".png"}], pltPerPhoton, ImageResolution -> 160];

    <|
      "GlobalQFIPlot" -> pltGlobal,
      "DetectedFIPlot" -> pltDetected,
      "RatePlot" -> pltRate,
      "PerPhotonRatePlot" -> pltPerPhoton
    |>
  ]

ExtendExistingTopologicalStrategyOutput[inputDir_String, tailTMax_:20000.,
    tailPoints_:160] :=
  Module[{summary, curveData, rateData, nCell, t1, t2, gam, r0,
          outRoot, outDir, extendedCurveData, plots},
    summary = Get[FileNameJoin[{inputDir, "strategy_summary.wl"}]];
    curveData = Get[FileNameJoin[{inputDir, "curve_data.wl"}]];
    rateData = Get[FileNameJoin[{inputDir, "rate_data.wl"}]];

    nCell = summary["N"];
    t1 = summary["Theta1"];
    t2 = summary["Theta2"];
    gam = summary["Gamma"];
    r0 = summary["R0"];

    outRoot = DirectoryName[inputDir];
    outDir = FileNameJoin[{outRoot,
      DateString[{"Year", "Month", "Day", "_", "Hour", "Minute", "Second"}] <>
        "_tail" <> ToString[Round[tailTMax]]
    }];
    CreateDirectory[outDir, CreateIntermediateDirectories -> True];

    Print["Extending existing output: ", inputDir];
    Print["Extended output directory: ", outDir];
    Print["Exact curves end at TMax=", summary["TMax"],
      "; asymptotic SQL tails extend to ", tailTMax];

    extendedCurveData = AddLongTimeTailsToCurveData[
      curveData, nCell, t1, t2, gam, r0, tailTMax, tailPoints
    ];

    Put[
      Join[
        summary,
        <|
          "SourceOutputDirectory" -> inputDir,
          "ExactTMax" -> summary["TMax"],
          "TailTMax" -> tailTMax,
          "TailPoints" -> tailPoints,
          "OutputDirectory" -> outDir,
          "Note" -> "QFI/FI curves contain exact finite-time data up to ExactTMax plus steady-rate SQL asymptotic tails."
        |>
      ],
      FileNameJoin[{outDir, "strategy_summary.wl"}]
    ];
    Put[extendedCurveData, FileNameJoin[{outDir, "curve_data.wl"}]];
    Put[rateData, FileNameJoin[{outDir, "rate_data.wl"}]];

    plots = MakeStrategyComparisonPlots[extendedCurveData, rateData, outDir, "m"];
    Print["Finished extended plots. Output directory: ", outDir];
    outDir
  ]

RunTopologicalStrategyComparison[] :=
  Module[{nCell = 64, g0 = 0.9, m0 = -0.12, t1, t2,
          gam = 0.02, r0 = 0.5, tMax = 2000., nStep = 160,
          tailTMax = 20000., tailPoints = 160,
          mList, strategies, outRoot, outDir, curveData, exactCurveData,
          rateData, plots},

    t1 = g0 + m0/2;
    t2 = g0 - m0/2;
    mList = Join[
      Range[-0.5, -0.22, 0.04],
      Range[-0.20, -0.08, 0.02],
      Range[-0.07, 0.07, 0.01],
      Range[0.08, 0.20, 0.02],
      Range[0.22, 0.5, 0.04]
    ] // N // DeleteDuplicates // Sort;

    strategies = {
      <|
        "Name" -> "bulk_pi_reference",
        "Label" -> "bulk pi drive, all ports",
        "Drive" -> "Alternating",
        "Loss" -> "Uniform",
        "Readout" -> "All"
      |>,
      <|
        "Name" -> "uniform_bulk_control",
        "Label" -> "uniform bulk drive, all ports",
        "Drive" -> "Uniform",
        "Loss" -> "Uniform",
        "Readout" -> "All"
      |>,
      <|
        "Name" -> "two_boundary_sites",
        "Label" -> "two boundary sites, edge readout",
        "Drive" -> "BothBoundarySites",
        "Loss" -> "Uniform",
        "Readout" -> "Edges"
      |>,
      <|
        "Name" -> "edge_state_matched",
        "Label" -> "edge-state matched, edge-profile readout",
        "Drive" -> "BothEdges",
        "Loss" -> "Uniform",
        "Readout" -> "EdgeProfile"
      |>,
      <|
        "Name" -> "edge_ports_enhanced",
        "Label" -> "edge-state drive, edge-enhanced ports",
        "Drive" -> "BothEdges",
        "Loss" -> "EdgeEnhanced",
        "Readout" -> "EdgeProfile",
        "BulkLossFraction" -> 0.12,
        "EdgeLossFactor" -> 1.0
      |>,
      <|
        "Name" -> "weak_edge_ports",
        "Label" -> "edge-state drive, weak edge ports",
        "Drive" -> "BothEdges",
        "Loss" -> "EdgeWeak",
        "Readout" -> "EdgeProfile",
        "BulkLossFraction" -> 0.02,
        "EdgeLossFactor" -> 0.30
      |>,
      <|
        "Name" -> "edge_difference",
        "Label" -> "edge difference drive/readout",
        "Drive" -> "EdgeDifference",
        "Loss" -> "EdgeEnhanced",
        "Readout" -> "Edges",
        "BulkLossFraction" -> 0.12,
        "EdgeLossFactor" -> 1.0
      |>,
      <|
        "Name" -> "edge_collective_sum",
        "Label" -> "edge-state drive, collective edge readout",
        "Drive" -> "BothEdges",
        "Loss" -> "Uniform",
        "Readout" -> "EdgeCollective"
      |>,
      <|
        "Name" -> "boundary_collective_sum",
        "Label" -> "boundary sites, collective sum readout",
        "Drive" -> "BothBoundarySites",
        "Loss" -> "Uniform",
        "Readout" -> "BoundaryCollectiveSum"
      |>,
      <|
        "Name" -> "random_bulk_all_seed3101",
        "Label" -> "random static drive A, all ports",
        "Drive" -> "RandomBulk",
        "DriveSeed" -> 3101,
        "Loss" -> "Uniform",
        "Readout" -> "All"
      |>,
      <|
        "Name" -> "random_bulk_pair_separate",
        "Label" -> "random drive A, random two ports separate",
        "Drive" -> "RandomBulk",
        "DriveSeed" -> 3101,
        "Loss" -> "Uniform",
        "Readout" -> "RandomTwoSeparate",
        "ReadoutSeed" -> 4101
      |>,
      <|
        "Name" -> "random_bulk_pair_collective_sum",
        "Label" -> "random drive A, same two ports sum",
        "Drive" -> "RandomBulk",
        "DriveSeed" -> 3101,
        "Loss" -> "Uniform",
        "Readout" -> "RandomTwoCollectiveSum",
        "ReadoutSeed" -> 4101
      |>,
      <|
        "Name" -> "random_bulk_pair_collective_diff",
        "Label" -> "random drive A, same two ports difference",
        "Drive" -> "RandomBulk",
        "DriveSeed" -> 3101,
        "Loss" -> "Uniform",
        "Readout" -> "RandomTwoCollectiveDiff",
        "ReadoutSeed" -> 4101
      |>,
      <|
        "Name" -> "random_edge_weighted_collective",
        "Label" -> "random edge-weighted drive, edge collective",
        "Drive" -> "RandomEdgeWeighted",
        "DriveSeed" -> 3201,
        "Loss" -> "Uniform",
        "Readout" -> "EdgeCollective"
      |>,
      <|
        "Name" -> "random_two_site_drive_same_sum",
        "Label" -> "random two-site drive/readout sum",
        "Drive" -> "RandomTwoSites",
        "DriveSeed" -> 3301,
        "Loss" -> "Uniform",
        "Readout" -> "RandomTwoCollectiveSum",
        "ReadoutSeed" -> 3301
      |>,
      <|
        "Name" -> "random_bulk_four_collective",
        "Label" -> "random static drive B, four-port collective",
        "Drive" -> "RandomBulk",
        "DriveSeed" -> 3401,
        "Loss" -> "Uniform",
        "Readout" -> "RandomFourCollective",
        "ReadoutSeed" -> 4401
      |>
    };

    outRoot = FileNameJoin[{scriptDir, "topological_strategy_outputs"}];
    CreateDirectory[outRoot, CreateIntermediateDirectories -> True];
    outDir = FileNameJoin[{outRoot, DateString[{"Year", "Month", "Day", "_", "Hour", "Minute", "Second"}]}];
    CreateDirectory[outDir, CreateIntermediateDirectories -> True];

    Print["Output directory: ", outDir];
    Print["N=", nCell, ", g=", g0, ", m0=", m0, ", gamma=", gam, ", r0=", r0];
    Print["Topological OBC point for QFI-vs-t: theta1=", t1, ", theta2=", t2];

    exactCurveData = Table[
      Module[{global, detected},
        Print["\n--- Strategy: ", StrategyLabel[strat], " ---"];
        global = ComputeGlobalQFIMCurveStrategy[
          nCell, t1, t2, gam, r0, tMax, nStep, strat
        ];
        detected = ComputeDetectedFICurveStrategy[
          nCell, t1, t2, gam, r0, tMax, nStep, strat, 10^-3
        ];
        <|
          "Strategy" -> StrategyTag[strat],
          "Label" -> StrategyLabel[strat],
          "Parameters" -> strat,
          "GlobalCurve" -> global,
          "DetectedCurve" -> detected
        |>
      ],
      {strat, strategies}
    ];
    curveData = AddLongTimeTailsToCurveData[
      exactCurveData, nCell, t1, t2, gam, r0, tailTMax, tailPoints
    ];

    rateData = Flatten[
      Table[
        Module[{ta = g0 + mv/2, tb = g0 - mv/2},
          ComputeQFIRateStrategy[nCell, ta, tb, gam, r0, strat]
        ],
        {strat, strategies}, {mv, mList}
      ],
      1
    ];

    Put[
      <|
        "N" -> nCell,
        "g0" -> g0,
        "m0" -> m0,
        "Theta1" -> t1,
        "Theta2" -> t2,
        "Gamma" -> gam,
        "R0" -> r0,
        "TMax" -> tailTMax,
        "ExactTMax" -> tMax,
        "NStep" -> nStep,
        "TailTMax" -> tailTMax,
        "TailPoints" -> tailPoints,
        "Note" -> "QFI/FI curves contain exact finite-time data up to ExactTMax plus steady-rate SQL asymptotic tails.",
        "MList" -> mList,
        "Strategies" -> strategies,
        "OutputDirectory" -> outDir
      |>,
      FileNameJoin[{outDir, "strategy_summary.wl"}]
    ];
    Put[exactCurveData, FileNameJoin[{outDir, "curve_data_exact_only.wl"}]];
    Put[curveData, FileNameJoin[{outDir, "curve_data.wl"}]];
    Put[rateData, FileNameJoin[{outDir, "rate_data.wl"}]];

    plots = MakeStrategyComparisonPlots[curveData, rateData, outDir, "m"];

    Print["\nFinished. Output directory: ", outDir];
    outDir
  ]

If[!ValueQ[$TopologicalStrategyNoAutoRun] || !TrueQ[$TopologicalStrategyNoAutoRun],
  RunTopologicalStrategyComparison[]
]
