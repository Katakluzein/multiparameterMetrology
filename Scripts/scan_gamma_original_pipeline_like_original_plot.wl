$SSHCMRunDemo = False;
$SSHBoundaryCondition = "OBC";

Get["SSH_continuous_measurement_trajectory_FI.wl"];

ClearAll[
  DirectionCurveMOriginal, GammaColor, GammaBarLegend,
  ReferenceCurvesForPlot, PlotGammaOriginalPipeline
];

DirectionCurveMOriginal[curve_List] := PositiveDirectionCurve[
  DirectionQFICurve[curve, "m"], Automatic
]

GammaColor[gam_?NumericQ, gammaList_List] := Module[{gmin, gmax, x},
  gmin = Min[gammaList];
  gmax = Max[gammaList];
  x = If[gmax == gmin, 0.5, (Log[gam] - Log[gmin])/(Log[gmax] - Log[gmin])];
  ColorData["LakeColors"][x]
]

GammaBarLegend[gammaList_List] := BarLegend[
  {"LakeColors", Log /@ {Min[gammaList], Max[gammaList]}},
  Ticks -> ({Log[#], NumberForm[#, {4, 3}]} & /@ gammaList),
  LegendLabel -> Style["\[Gamma]", 16],
  LegendMarkerSize -> {18, 200}
]

ReferenceCurvesForPlot[curves_List, tMax_?NumericQ] := Module[
  {valid, refCurve, midIdx, tRef, yRef, tMin, tSamples, sqlLine, hlLine},
  valid = Select[curves, Length[#] > 0 &];
  If[Length[valid] == 0, Return[{}]];
  refCurve = First[valid];
  midIdx = Ceiling[Length[refCurve]/2];
  {tRef, yRef} = refCurve[[midIdx]];
  tMin = First[refCurve][[1]];
  tSamples = Exp[Subdivide[Log[tMin], Log[tMax], 240]];
  sqlLine = ({#, (yRef/tRef) #} & /@ tSamples);
  hlLine = ({#, (yRef/tRef^2) #^2} & /@ tSamples);
  {sqlLine, hlLine}
]

PlotGammaOriginalPipeline[data_List, gammaList_List, outPath_String] :=
  Module[{globalCurves, classicalCurves, colors, curves, styles, refs,
      tMax, basePlt, plt},
    globalCurves = DirectionCurveMOriginal /@ Lookup[data, "GlobalCurve"];
    classicalCurves = DirectionCurveMOriginal /@ Lookup[data, "ClassicalCurve"];
    colors = GammaColor[#, gammaList] & /@ gammaList;
    curves = Riffle[globalCurves, classicalCurves];
    styles = Flatten[
      ({Directive[#, Thick], Directive[#, Thick, Dashed]} & /@ colors),
      1
    ];
    tMax = Max[Flatten[globalCurves[[All, All, 1]]]];
    refs = ReferenceCurvesForPlot[Join[globalCurves, classicalCurves], tMax];

    basePlt = ListLinePlot[
      Join[curves, refs],
      PlotStyle -> Join[
        styles,
        {Directive[Dashed, GrayLevel[0.45], Thick],
         Directive[Dotted, GrayLevel[0.45], Thick]}[[;; Length[refs]]]
      ],
      PlotLegends -> None,
      Frame -> True,
      FrameLabel -> {
        Style["t", 18, Italic],
        Style["F_mm(t)", 18, Italic]
      },
      PlotLabel -> Style[
        "m direction: Global QFI vs Classical FI, original pipeline, gamma scan",
        16
      ],
      PlotRange -> All,
      ScalingFunctions -> {"Log", "Log"},
      ImageSize -> 980
    ];

    plt = Legended[
      basePlt,
      Placed[
        Column[{
          GammaBarLegend[gammaList],
          Spacer[8],
          SwatchLegend[
            {Directive[Thick, GrayLevel[0.15]],
             Directive[Thick, Dashed, GrayLevel[0.15]],
             Directive[Dashed, GrayLevel[0.45]],
             Directive[Dotted, GrayLevel[0.45]]},
            {"Global QFI (solid)", "Classical FI (dashed)",
             "SQL proportional to t", "HL proportional to t^2"},
            LegendFunction -> "Frame",
            LegendLayout -> "Column",
            LegendMarkerSize -> {32, 12}
          ]
        }],
        Right
      ]
    ];
    Export[outPath, plt, ImageResolution -> 170];
    plt
  ]

nCell = 64;
t1 = 1.0;
t2 = 0.8;
r0 = 0.5;
tMax = 500.;
nStep = 160;
nTraj = 1;
gammaList = {0.01, 0.02, 0.05, 0.1, 0.2};

outRoot = FileNameJoin[{Directory[], "topological_strategy_outputs",
    "gamma_original_pipeline_like_original"}];
CreateDirectory[outRoot, CreateIntermediateDirectories -> True];
outDir = FileNameJoin[{outRoot,
    DateString[{"Year", "Month", "Day", "_", "Hour", "Minute", "Second"}]}];
CreateDirectory[outDir, CreateIntermediateDirectories -> True];

Print["Output directory: ", outDir];
Print["Original pipeline OBC gamma scan, N=", nCell,
  ", theta1=", t1, ", theta2=", t2, ", r0=", r0,
  ", tMax=", tMax, ", nStep=", nStep];
Print["Gamma list: ", gammaList];

data = Table[
  Module[{globalCurve, classicalResult},
    Print["  gamma = ", gam];
    globalCurve = ComputeGlobalQFIMCurve[nCell, t1, t2, gam, r0, tMax, nStep];
    classicalResult = EstimateClassicalFICurve[
      nTraj, nCell, t1, t2, gam, r0, tMax, nStep,
      "Eta" -> 1.0,
      "Phase" -> 0.0,
      "DeltaTheta" -> 10^-3
    ];
    <|
      "Gamma" -> gam,
      "GlobalCurve" -> globalCurve,
      "ClassicalCurve" -> classicalResult["FisherCurveTheta1Theta2"],
      "ClassicalResult" -> classicalResult
    |>
  ],
  {gam, gammaList}
];

Put[
  <|"N" -> nCell, "Theta1" -> t1, "Theta2" -> t2,
    "R0" -> r0, "BoundaryCondition" -> "OBC",
    "GammaList" -> gammaList, "TMax" -> tMax, "NStep" -> nStep,
    "Data" -> data|>,
  FileNameJoin[{outDir, "original_pipeline_gamma_scan_data.wl"}]
];

PlotGammaOriginalPipeline[
  data, gammaList,
  FileNameJoin[{outDir, "original_pipeline_gamma_compare_Fmm.png"}]
];

Print["Finished original-pipeline gamma scan: ", outDir];
