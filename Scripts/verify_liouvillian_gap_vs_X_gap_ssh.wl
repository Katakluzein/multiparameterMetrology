(* ::Package:: *)

(* Verify Delta_L = Delta_X for the passive open-chain SSH model.
   We compare:
     1. Delta_X from the quadrature drift matrix X;
     2. Delta_L from an exact reduced Liouvillian acting on the
        vacuum + one-particle sector.

   The script focuses on OBC chains and compares:
     - uniform all-site loss;
     - B-sublattice-only loss.

   It also checks whether odd-length chains with B-only loss have
   exact gap closing. *)

scriptDir = If[
  StringQ[$InputFileName] && $InputFileName =!= "" && FileExistsQ[$InputFileName],
  DirectoryName[$InputFileName],
  Directory[]
];
SetDirectory[scriptDir];

ClearAll[
  ChainLength, MakeSigmaModes, SSHSingleParticleMatrix, SSHQuadratureH,
  QuadratureXFromRates, UniformLossRates, BOnlyLossRates,
  ReducedHilbertHamiltonian, CollapseOperatorsReduced,
  BasisMatrix, LiouvillianApply, LiouvillianMatrix,
  DeltaXRecord, DeltaLRecord, GapRecord,
  MakeTheta1CurvePlot, MakeScatterPlot,
  SummarizeZeroClosings, ExportSummaryText
];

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
    N[h]
  ]

SSHQuadratureH[modeCount_Integer, t1_?NumericQ, t2_?NumericQ] :=
  Module[{h = SSHSingleParticleMatrix[modeCount, t1, t2]},
    ArrayFlatten[{
      {h, ConstantArray[0., {modeCount, modeCount}]},
      {ConstantArray[0., {modeCount, modeCount}], h}
    }]
  ]

QuadratureXFromRates[modeCount_Integer, t1_?NumericQ, t2_?NumericQ, rates_List] :=
  Module[{sig = MakeSigmaModes[modeCount], hq = SSHQuadratureH[modeCount, t1, t2]},
    sig . hq - DiagonalMatrix[Join[rates, rates]/2.]
  ]

UniformLossRates[modeCount_Integer, gam_?NumericQ] :=
  ConstantArray[N[gam], modeCount]

BOnlyLossRates[modeCount_Integer, gam_?NumericQ] :=
  Table[If[EvenQ[j], N[gam], 0.], {j, 1, modeCount}]

ReducedHilbertHamiltonian[h_?MatrixQ] :=
  Module[{m = Length[h], d, hred},
    d = m + 1;
    hred = ConstantArray[0., {d, d}];
    hred[[2 ;; d, 2 ;; d]] = N[h];
    hred
  ]

CollapseOperatorsReduced[rates_List] :=
  Module[{m = Length[rates], d = Length[rates] + 1, cops, c},
    cops = Table[
      c = ConstantArray[0., {d, d}];
      If[rates[[j]] > 0,
        c[[1, j + 1]] = Sqrt[N[rates[[j]]]];
      ];
      c,
      {j, 1, m}
    ];
    Select[cops, Norm[#] > 0 &]
  ]

BasisMatrix[d_Integer, i_Integer, j_Integer] :=
  ReplacePart[ConstantArray[0., {d, d}], {i, j} -> 1.]

LiouvillianApply[rho_?MatrixQ, hred_?MatrixQ, cops_List] :=
  Module[{term},
    term = -I (hred . rho - rho . hred);
    Do[
      term += c . rho . ConjugateTranspose[c] -
        1/2 (ConjugateTranspose[c] . c . rho + rho . ConjugateTranspose[c] . c),
      {c, cops}
    ];
    Chop[term]
  ]

LiouvillianMatrix[hred_?MatrixQ, cops_List] :=
  Module[{d = Length[hred], basis, images},
    basis = Flatten[Table[BasisMatrix[d, i, j], {i, 1, d}, {j, 1, d}], 1];
    images = (Flatten[LiouvillianApply[#, hred, cops]] &) /@ basis;
    Transpose[images]
  ]

DeltaXRecord[modeCount_Integer, t1_?NumericQ, t2_?NumericQ, rates_List, tol_:10^-10] :=
  Module[{xmat, eigs, deltaX, zeroMult},
    xmat = QuadratureXFromRates[modeCount, t1, t2, rates];
    eigs = N[Eigenvalues[xmat]];
    deltaX = Max[0., -Max[Re[eigs]]];
    zeroMult = Count[eigs, z_ /; Abs[z] < tol];
    <|"DeltaX" -> deltaX, "ZeroMultX" -> zeroMult|>
  ]

DeltaLRecord[hsp_?MatrixQ, rates_List, tol_:10^-10] :=
  Module[{hred, cops, lmat, eigs, zeroMult, positiveGaps, deltaL},
    hred = ReducedHilbertHamiltonian[hsp];
    cops = CollapseOperatorsReduced[rates];
    lmat = LiouvillianMatrix[hred, cops];
    eigs = N[Eigenvalues[lmat]];
    zeroMult = Count[eigs, z_ /; Abs[z] < tol];
    positiveGaps = Select[-Re[eigs], # > tol &];
    deltaL = If[zeroMult > 1, 0., If[Length[positiveGaps] == 0, 0., Min[positiveGaps]]];
    <|"DeltaL" -> deltaL, "ZeroMultL" -> zeroMult|>
  ]

GapRecord[nPaper_Integer, parity_String, lossName_String, ratesFn_, gam_?NumericQ,
    t1_?NumericQ, t2_?NumericQ] :=
  Module[{modeCount, rates, hsp, xrec, lrec},
    modeCount = ChainLength[nPaper, parity];
    rates = ratesFn[modeCount, gam];
    hsp = SSHSingleParticleMatrix[modeCount, t1, t2];
    xrec = DeltaXRecord[modeCount, t1, t2, rates];
    lrec = DeltaLRecord[hsp, rates];
    Join[
      <|
        "NPaper" -> nPaper,
        "Parity" -> parity,
        "ModeCount" -> modeCount,
        "LossName" -> lossName,
        "Gamma" -> gam,
        "Theta1" -> t1,
        "Theta2" -> t2,
        "m" -> t1 - t2
      |>,
      xrec,
      lrec,
      <|"GapDifference" -> xrec["DeltaX"] - lrec["DeltaL"]|>
    ]
  ]

MakeTheta1CurvePlot[data_List, outFile_String, title_String] :=
  Module[{curveX, curveL, plt},
    curveX = SortBy[({#["Theta1"], #["DeltaX"]} & /@ data), First];
    curveL = SortBy[({#["Theta1"], #["DeltaL"]} & /@ data), First];
    plt = ListLinePlot[
      {curveX, curveL},
      PlotStyle -> {
        Directive[RGBColor[0.05, 0.35, 0.70], Thick],
        Directive[RGBColor[0.80, 0.25, 0.10], Dashed, Thick]
      },
      PlotLegends -> {"Delta_X", "Delta_L"},
      Frame -> True,
      FrameLabel -> {"theta1 (theta2 fixed)", "gap"},
      PlotLabel -> title,
      PlotRange -> All,
      ImageSize -> 900
    ];
    Export[outFile, plt, ImageResolution -> 180];
    plt
  ]

MakeScatterPlot[data_List, outFile_String] :=
  Module[{pts, maxVal, plt},
    pts = ({#["DeltaX"], #["DeltaL"]} & /@ data);
    maxVal = Max[10^-6, Max[Flatten[pts]]];
    plt = Show[
      ListPlot[
        pts,
        PlotStyle -> Directive[RGBColor[0.00, 0.45, 0.55], PointSize[0.018]],
        Frame -> True,
        FrameLabel -> {"Delta_X", "Delta_L"},
        PlotRange -> {{0, maxVal}, {0, maxVal}},
        ImageSize -> 760
      ],
      Graphics[{Directive[GrayLevel[0.45], Dashed, Thick], Line[{{0, 0}, {maxVal, maxVal}}]}]
    ];
    Export[outFile, plt, ImageResolution -> 180];
    plt
  ]

SummarizeZeroClosings[data_List, tol_:10^-9] :=
  Module[{zeroData},
    zeroData = Select[data, #["DeltaX"] < tol || #["DeltaL"] < tol &];
    GatherBy[zeroData, {#["LossName"], #["Parity"], #["Gamma"]} &]
  ]

ExportSummaryText[groups_List, outFile_String] :=
  Module[{lines},
    lines = Flatten[
      Table[
        With[{grp = groups[[k]], head = First[groups[[k]]]},
          Join[
            {
              "Loss=" <> head["LossName"] <>
              ", Parity=" <> head["Parity"] <>
              ", gamma=" <> ToString[head["Gamma"]] <>
              ", zero-count=" <> ToString[Length[grp]]
            },
            ("  theta1=" <> ToString[NumberForm[#["Theta1"], {4, 2}]] <>
              ", theta2=" <> ToString[NumberForm[#["Theta2"], {4, 2}]] <>
              ", DeltaX=" <> ToString[ScientificForm[#["DeltaX"], 4]] <>
              ", DeltaL=" <> ToString[ScientificForm[#["DeltaL"], 4]] &) /@ grp,
            {""}
          ]
        ],
        {k, 1, Length[groups]}
      ]
    ];
    Export[outFile, StringRiffle[lines, "\n"], "Text"]
  ]

nPaper = 3;
theta2Fixed = 1.0;
theta1List = N[Range[0., 1.4, 0.05]];
thetaGrid = N[Range[0., 1.4, 0.2]];
gammaList = {0.02, 0.10, 0.30};
lossSpecs = {
  <|"Name" -> "uniform_all_sites", "Label" -> "uniform all-site loss",
    "Rates" -> UniformLossRates|>,
  <|"Name" -> "B_only", "Label" -> "B-site-only loss",
    "Rates" -> BOnlyLossRates|>
};

outRoot = FileNameJoin[{scriptDir, "liouvillian_gap_ssh_outputs"}];
CreateDirectory[outRoot, CreateIntermediateDirectories -> True];
outDir = FileNameJoin[{outRoot, DateString[{"Year", "Month", "Day", "_", "Hour", "Minute", "Second"}]}];
CreateDirectory[outDir, CreateIntermediateDirectories -> True];

Print["Output directory: ", outDir];
Print["Chain choice: nPaper=", nPaper, " => odd L=", ChainLength[nPaper, "odd"],
  ", even L=", ChainLength[nPaper, "even"]];

curveData = Flatten[
  Table[
    GapRecord[nPaper, parity, loss["Name"], loss["Rates"], gam, t1, theta2Fixed],
    {loss, lossSpecs}, {parity, {"odd", "even"}}, {gam, gammaList}, {t1, theta1List}
  ],
  3
];

gridData = Flatten[
  Table[
    GapRecord[nPaper, parity, loss["Name"], loss["Rates"], gam, t1, t2],
    {loss, lossSpecs}, {parity, {"odd", "even"}}, {gam, gammaList},
    {t1, thetaGrid}, {t2, thetaGrid}
  ],
  4
];

Export[
  FileNameJoin[{outDir, "theta1_curve_gap_data.csv"}],
  Prepend[
    (Lookup[#, {"NPaper", "Parity", "ModeCount", "LossName", "Gamma",
      "Theta1", "Theta2", "m", "DeltaX", "DeltaL", "GapDifference",
      "ZeroMultX", "ZeroMultL"}] & /@ curveData),
    {"NPaper", "Parity", "ModeCount", "LossName", "Gamma",
      "Theta1", "Theta2", "m", "DeltaX", "DeltaL", "GapDifference",
      "ZeroMultX", "ZeroMultL"}
  ]
];

Export[
  FileNameJoin[{outDir, "theta_grid_gap_data.csv"}],
  Prepend[
    (Lookup[#, {"NPaper", "Parity", "ModeCount", "LossName", "Gamma",
      "Theta1", "Theta2", "m", "DeltaX", "DeltaL", "GapDifference",
      "ZeroMultX", "ZeroMultL"}] & /@ gridData),
    {"NPaper", "Parity", "ModeCount", "LossName", "Gamma",
      "Theta1", "Theta2", "m", "DeltaX", "DeltaL", "GapDifference",
      "ZeroMultX", "ZeroMultL"}
  ]
];

Do[
  subset = Select[curveData,
    #["LossName"] == loss["Name"] && #["Parity"] == parity && #["Gamma"] == gam &];
  MakeTheta1CurvePlot[
    subset,
    FileNameJoin[{outDir,
      loss["Name"] <> "_" <> parity <> "_gamma" <>
      StringReplace[ToString[NumberForm[gam, {3, 2}]], "." -> "p"] <>
      "_gap_vs_theta1.png"}],
    loss["Label"] <> ", " <> parity <> " chain, gamma=" <> ToString[gam] <>
      ", theta2=" <> ToString[theta2Fixed]
  ],
  {loss, lossSpecs}, {parity, {"odd", "even"}}, {gam, gammaList}
];

MakeScatterPlot[
  curveData,
  FileNameJoin[{outDir, "scatter_DeltaL_vs_DeltaX.png"}]
];

zeroGroups = SummarizeZeroClosings[gridData];
ExportSummaryText[
  zeroGroups,
  FileNameJoin[{outDir, "zero_closing_summary.txt"}]
];

summaryLines = {
  "Verification summary for SSH OBC passive loss model",
  "nPaper=" <> ToString[nPaper] <>
    ", odd L=" <> ToString[ChainLength[nPaper, "odd"]] <>
    ", even L=" <> ToString[ChainLength[nPaper, "even"]],
  "theta1 scan uses theta2=" <> ToString[theta2Fixed],
  "gamma list = " <> ToString[gammaList],
  "",
  "Maximum |DeltaX - DeltaL| over theta1 scans = " <>
    ToString[ScientificForm[Max[Abs[Lookup[curveData, "GapDifference"]]], 6]],
  "Maximum |DeltaX - DeltaL| over theta grid = " <>
    ToString[ScientificForm[Max[Abs[Lookup[gridData, "GapDifference"]]], 6]],
  "",
  "Exact or tolerance-level gap closings are summarized in zero_closing_summary.txt"
};

Export[
  FileNameJoin[{outDir, "summary.txt"}],
  StringRiffle[summaryLines, "\n"],
  "Text"
];

Print["Max |DeltaX - DeltaL| on theta1 scan = ",
  ScientificForm[Max[Abs[Lookup[curveData, "GapDifference"]]], 6]];
Print["Max |DeltaX - DeltaL| on theta grid = ",
  ScientificForm[Max[Abs[Lookup[gridData, "GapDifference"]]], 6]];
Print["Finished. Output directory: ", outDir];
