(* ------------------------------------------------------------------------- *)
(*  Plot 5  BFSandwich  N=1  Delta curves                              *)
(* ------------------------------------------------------------------------- *)
(*  x-axis: p in [0.05, 0.59]                                           *)
(* ------------------------------------------------------------------------- *)

Print[Style["\n  Plot 5: BFSandwich N=1 Delta curves", Bold, Darker[Cyan]]];

Module[{
    (* === USER MODIFY BELOW ============================== *)
    xRange        = {{0.05, 0.59}, Automatic},
    lineThickness = 0.005,
    (* ================================================================ *)
    dHNSLD, dNHHN,
    dHNSLDSt, dNHHNSt,
    lineData, lineStyles, lineLabels,
    finalPlot, legend, fname
  },
  
  dHNSLD = SeparationCurveN1["p", "HN", "SLD"];
  dNHHN  = SeparationCurveN1["p", "NH", "HN"];
  
  dHNSLDSt = Directive[ColorData[97][1], Thickness[lineThickness]];
  dNHHNSt  = Directive[ColorData[97][2], Thickness[lineThickness]];
    
  lineData = {}; lineStyles = {}; lineLabels = {};
    
  If[Length[dHNSLD] > 0,
    AppendTo[lineData, dHNSLD];
    AppendTo[lineStyles, dHNSLDSt];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{HN/SLD}}"]]
  ];
    
  If[Length[dNHHN] > 0,
    AppendTo[lineData, dNHHN];
    AppendTo[lineStyles, dNHHNSt];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{NH/HN}}"]]
  ];
    
  If[Length[lineData] === 0,
    Print[Style["  [SKIP] No data", Orange]]; Return[]
  ];
    
  finalPlot = ListLinePlot[lineData,
    PlotStyle -> lineStyles,
    Frame -> True,
    FrameStyle -> Directive[Black, Thickness[0.001]],
    FrameLabel -> {
      {SafeTeX["\\Delta"], None},
      {SafeTeX["\\mathrm{p}"],
       Style[SafeTeX["\\mathrm{BFSandwich},\,N=1"], 11, GrayLevel[0.4]]}
    },
    FrameTicks -> {{Automatic, None}, {Automatic, None}},
    GridLines -> {None, Automatic},
    GridLinesStyle -> Directive[GrayLevel[0.87], Thickness[0.001]],
    PlotRange -> xRange,
    ImageSize -> {700, 440},
    Background -> White,
    BaseStyle -> {FontFamily -> "Times", FontSize -> 12}
  ];
    
  legend = Grid[
    Table[{
      Graphics[{lineStyles[[i]], Thick, Line[{{0, 0.5}, {1, 0.5}}],
        ImageSize -> {40, 14}],
      lineLabels[[i]]},
      {i, Length[lineData]}
    ],
    Spacings -> {0, 0.6}, Alignment -> Left,
    BaseStyle -> {FontSize -> 11}
  ];
    
  finalPlot = Legended[finalPlot, Placed[Framed[legend,
    RoundingRadius -> 3,
    FrameStyle -> Directive[GrayLevel[0.7], Thin],
    Background -> White, FrameMargins -> 4],
    {After, Center}]];
    
  fname = FileNameJoin[{$figDir, "BFSandwich_N1_Delta.pdf"}];
  Export[fname, finalPlot];
  Print[Style["  [Saved] " <> fname, Darker[Green]]];
    
  finalPlot
];

(* ------------------------------------------------------------------------- *)
(*  Plot 6  BFSandwich  N=2 ICO  Delta curves                           *)
(* ------------------------------------------------------------------------- *)

Print[Style["\n  Plot 6: BFSandwich N=2 ICO Delta curves", Bold, Darker[Cyan]]];

Module[{
    (* === USER MODIFY BELOW ============================== *)
    xRange        = {{0.05, 0.59}, Automatic},
    lineThickness = 0.005,
    scatterSize   = 0.015,
    (* ================================================================ *)
    icoSLD, icoHN, icoNH, icoTCR,
    dHNSLD, dNHHN, dTCRSLD, dTCRHN,
    dHNSLDSt, dNHHNSt, dTCRSLDSt, dTCRHNSt,
    lineData, lineStyles, lineLabels,
    scatData, scatStyles, scatLabels,
    linePlot, scatPlot, finalPlot, legend, fname
  },
  
  icoSLD = Lookup[$dataStore, "N2_ICO_p_SLD", {}];
  icoHN  = Lookup[$dataStore, "N2_ICO_p_HN",  {}];
  icoNH  = Lookup[$dataStore, "N2_ICO_p_NH",  {}];
  icoTCR = Lookup[$dataStore, "N2_ICO_p_TCR", {}];
    
  dHNSLD  = If[Length[icoSLD] > 0 && Length[icoHN] > 0,
             SeparationCurve["N2_ICO_p_SLD", "N2_ICO_p_HN"], {}];
  dNHHN   = If[Length[icoHN] > 0  && Length[icoNH] > 0,
             SeparationCurve["N2_ICO_p_HN", "N2_ICO_p_NH"], {}];
  dTCRSLD = If[Length[icoTCR] > 0 && Length[icoSLD] > 0,
             SeparationCurve["N2_ICO_p_SLD", "N2_ICO_p_TCR"], {}];
  dTCRHN  = If[Length[icoTCR] > 0 && Length[icoHN] > 0,
             SeparationCurve["N2_ICO_p_HN", "N2_ICO_p_TCR"], {}];
    
  dHNSLDSt  = Directive[ColorData[97][5], Thickness[lineThickness]];
  dNHHNSt   = Directive[ColorData[97][5], Dashed, Thickness[lineThickness]];
  dTCRSLDSt = Directive[Lighter[ColorData[97][5], 0.3], DotDashed, Thickness[lineThickness]];
  dTCRHNSt  = Directive[ColorData[97][5], PointSize[scatterSize]];
    
  lineData = {}; lineStyles = {}; lineLabels = {};
  scatData = {}; scatStyles = {}; scatLabels = {};
    
  If[Length[dHNSLD] > 0,
    AppendTo[lineData, dHNSLD];
    AppendTo[lineStyles, dHNSLDSt];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{HN/SLD}}^{\\mathrm{ICO}}"]]
  ];
  If[Length[dNHHN] > 0,
    AppendTo[lineData, dNHHN];
    AppendTo[lineStyles, dNHHNSt];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{NH/HN}}^{\\mathrm{ICO}}"]]
  ];
  If[Length[dTCRSLD] > 0,
    AppendTo[lineData, dTCRSLD];
    AppendTo[lineStyles, dTCRSLDSt];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{TCR/SLD}}^{\\mathrm{ICO}}"]]
  ];
  If[Length[dTCRHN] > 0,
    AppendTo[scatData, dTCRHN];
    AppendTo[scatStyles, dTCRHNSt];
    AppendTo[scatLabels, SafeTeX["\\Delta_{\\mathrm{TCR/HN}}^{\\mathrm{ICO}}"]]
  ];
    
  If[Length[lineData] + Length[scatData] === 0,
    Print[Style["  [SKIP] No data", Orange]]; Return[]
  ];
    
  linePlot = ListLinePlot[lineData, PlotStyle -> lineStyles, PlotRange -> All];
  If[Length[scatData] > 0,
    scatPlot = ListPlot[scatData, PlotStyle -> scatStyles, PlotRange -> All];
    linePlot = Show[linePlot, scatPlot];
  ];
    
  finalPlot = Show[linePlot,
    Frame -> True,
    FrameStyle -> Directive[Black, Thickness[0.001]],
    FrameLabel -> {
      {SafeTeX["\\Delta"], None},
      {SafeTeX["\\mathrm{p}"],
       Style[SafeTeX["\\mathrm{BFSandwich},\,N=2,\\,\\mathrm{ICO}"], 11, GrayLevel[0.4]]}
    },
    FrameTicks -> {{Automatic, None}, {Automatic, None}},
    GridLines -> {None, Automatic},
    GridLinesStyle -> Directive[GrayLevel[0.87], Thickness[0.001]],
    PlotRange -> xRange,
    ImageSize -> {700, 440},
    Background -> White,
    BaseStyle -> {FontFamily -> "Times", FontSize -> 12}
  ];
    
  legend = Grid[
    Join[
      Table[{
        Graphics[{lineStyles[[i]], Thick, Line[{{0, 0.5}, {1, 0.5}}],
          ImageSize -> {40, 14}],
        lineLabels[[i]]}, {i, Length[lineData]}],
      Table[{
        Graphics[{scatStyles[[j]], AbsolutePointSize[5],
          Point[{0.5, 0.5}]}, ImageSize -> {40, 14}],
        scatLabels[[j]]}, {j, Length[scatData]}]
    ],
    Spacings -> {0, 0.6}, Alignment -> Left,
    BaseStyle -> {FontSize -> 11}
  ];
    
  finalPlot = Legended[finalPlot, Placed[Framed[legend,
    RoundingRadius -> 3, FrameStyle -> Directive[GrayLevel[0.7], Thin],
    Background -> White, FrameMargins -> 4],
    {After, Center}]];
    
  fname = FileNameJoin[{$figDir, "BFSandwich_N2_ICO_Delta.pdf"}];
  Export[fname, finalPlot];
  Print[Style["  [Saved] " <> fname, Darker[Green]]];
    
  finalPlot
];

(* ------------------------------------------------------------------------- *)
(*  Plot 7  BFSandwich  N=3 ICO  Delta curves                           *)
(* ------------------------------------------------------------------------- *)

Print[Style["\n  Plot 7: BFSandwich N=3 ICO Delta curves", Bold, Darker[Cyan]]];

Module[{
    (* === USER MODIFY BELOW ============================== *)
    xRange        = {{0.05, 0.59}, Automatic},
    lineThickness = 0.005,
    (* ================================================================ *)
    icoSLD, icoHN, icoNH,
    dHNSLD, dNHHN,
    dHNSLDSt, dNHHNSt,
    lineData, lineStyles, lineLabels,
    finalPlot, legend, fname
  },
  
  icoSLD = Lookup[$dataStore, "N3_ICO_p_SLD", {}];
  icoHN  = Lookup[$dataStore, "N3_ICO_p_HN",  {}];
  icoNH  = Lookup[$dataStore, "N3_ICO_p_NH",  {}];
    
  dHNSLD = If[Length[icoSLD] > 0 && Length[icoHN] > 0,
            SeparationCurve["N3_ICO_p_SLD", "N3_ICO_p_HN"], {}];
  dNHHN  = If[Length[icoHN] > 0  && Length[icoNH] > 0,
            SeparationCurve["N3_ICO_p_HN", "N3_ICO_p_NH"], {}];
    
  dHNSLDSt = Directive[ColorData[97][5], Thickness[lineThickness]];
  dNHHNSt  = Directive[ColorData[97][5], Dashed, Thickness[lineThickness]];
    
  lineData = {}; lineStyles = {}; lineLabels = {};
  
  If[Length[dHNSLD] > 0,
    AppendTo[lineData, dHNSLD];
    AppendTo[lineStyles, dHNSLDSt];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{HN/SLD}}^{\\mathrm{ICO}}"]]
  ];
  If[Length[dNHHN] > 0,
    AppendTo[lineData, dNHHN];
    AppendTo[lineStyles, dNHHNSt];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{NH/HN}}^{\\mathrm{ICO}}"]]
  ];
    
  If[Length[lineData] === 0,
    Print[Style["  [SKIP] No data", Orange]]; Return[]
  ];
    
  finalPlot = ListLinePlot[lineData,
    PlotStyle -> lineStyles,
    Frame -> True,
    FrameStyle -> Directive[Black, Thickness[0.001]],
    FrameLabel -> {
      {SafeTeX["\\Delta"], None},
      {SafeTeX["\\mathrm{p}"],
       Style[SafeTeX["\\mathrm{BFSandwich},\,N=3,\\,\\mathrm{ICO}"], 11, GrayLevel[0.4]]}
    },
    FrameTicks -> {{Automatic, None}, {Automatic, None}},
    GridLines -> {None, Automatic},
    GridLinesStyle -> Directive[GrayLevel[0.87], Thickness[0.001]],
    PlotRange -> xRange,
    ImageSize -> {700, 440},
    Background -> White,
    BaseStyle -> {FontFamily -> "Times", FontSize -> 12}
  ];
    
  legend = Grid[
    Table[{
      Graphics[{lineStyles[[i]], Thick, Line[{{0, 0.5}, {1, 0.5}}],
        ImageSize -> {40, 14}],
      lineLabels[[i]]},
      {i, Length[lineData]}
    ],
    Spacings -> {0, 0.6}, Alignment -> Left,
    BaseStyle -> {FontSize -> 11}
  ];
    
  finalPlot = Legended[finalPlot, Placed[Framed[legend,
    RoundingRadius -> 3,
    FrameStyle -> Directive[GrayLevel[0.7], Thin],
    Background -> White, FrameMargins -> 4],
    {After, Center}]];
    
  fname = FileNameJoin[{$figDir, "BFSandwich_N3_ICO_Delta.pdf"}];
  Export[fname, finalPlot];
  Print[Style["  [Saved] " <> fname, Darker[Green]]];
    
  finalPlot
];

(* ------------------------------------------------------------------------- *)
(*  Plot 8  BFSandwich  Cross-N  Delta comparison                       *)
(* ------------------------------------------------------------------------- *)

Print[Style["\n  Plot 8: BFSandwich Cross-N Delta comparison", Bold, Darker[Cyan]]];

Module[{
    (* === USER MODIFY BELOW ============================== *)
    xRange        = {{0.05, 0.59}, Automatic},
    lineThickness = 0.005,
    (* ================================================================ *)
    dN1, dN2, dN3,
    dN1St, dN2St, dN3St,
    lineData, lineStyles, lineLabels,
    finalPlot, legend, fname
  },
  
  dN1 = SeparationCurveN1["p", "HN", "SLD"];
  dN2 = If[Length[Lookup[$dataStore, "N2_ICO_p_SLD", {}]] > 0 &&
            Length[Lookup[$dataStore, "N2_ICO_p_HN", {}]] > 0,
           SeparationCurve["N2_ICO_p_SLD", "N2_ICO_p_HN"], {}];
  dN3 = If[Length[Lookup[$dataStore, "N3_ICO_p_SLD", {}]] > 0 &&
            Length[Lookup[$dataStore, "N3_ICO_p_HN", {}]] > 0,
           SeparationCurve["N3_ICO_p_SLD", "N3_ICO_p_HN"], {}];
    
  dN1St = Directive[ColorData[97][1], Thickness[lineThickness]];
  dN2St = Directive[ColorData[97][5], Thickness[lineThickness]];
  dN3St = Directive[ColorData[97][5], Dashed, Thickness[lineThickness]];
    
  lineData = {}; lineStyles = {}; lineLabels = {};
    
  If[Length[dN1] > 0,
    AppendTo[lineData, dN1];
    AppendTo[lineStyles, dN1St];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{HN/SLD}}^{N=1}"]]
  ];
  If[Length[dN2] > 0,
    AppendTo[lineData, dN2];
    AppendTo[lineStyles, dN2St];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{HN/SLD}}^{N=2,\\mathrm{ICO}}"]]
  ];
  If[Length[dN3] > 0,
    AppendTo[lineData, dN3];
    AppendTo[lineStyles, dN3St];
    AppendTo[lineLabels, SafeTeX["\\Delta_{\\mathrm{HN/SLD}}^{N=3,\\mathrm{ICO}}"]]
  ];
    
  If[Length[lineData] === 0,
    Print[Style["  [SKIP] No data", Orange]]; Return[]
  ];
    
  finalPlot = ListLinePlot[lineData,
    PlotStyle -> lineStyles,
    Frame -> True,
    FrameStyle -> Directive[Black, Thickness[0.001]],
    FrameLabel -> {
      {SafeTeX["\\Delta_{\\mathrm{HN/SLD}}"], None},
      {SafeTeX["\\mathrm{p}"],
       Style[SafeTeX["\\mathrm{BFSandwich},\\,Cross\\,N"], 11, GrayLevel[0.4]]}
    },
    FrameTicks -> {{Automatic, None}, {Automatic, None}},
    GridLines -> {None, Automatic},
    GridLinesStyle -> Directive[GrayLevel[0.87], Thickness[0.001]],
    PlotRange -> xRange,
    ImageSize -> {700, 440},
    Background -> White,
    BaseStyle -> {FontFamily -> "Times", FontSize -> 12}
  ];
    
  legend = Grid[
    Table[{
      Graphics[{lineStyles[[i]], Thick, Line[{{0, 0.5}, {1, 0.5}}],
        ImageSize -> {40, 14}],
      lineLabels[[i]]},
      {i, Length[lineData]}
    ],
    Spacings -> {0, 0.6}, Alignment -> Left,
    BaseStyle -> {FontSize -> 11}
  ];
    
  finalPlot = Legended[finalPlot, Placed[Framed[legend,
    RoundingRadius -> 3, FrameStyle -> Directive[GrayLevel[0.7], Thin],
    Background -> White, FrameMargins -> 4],
    {After, Center}]];
    
  fname = FileNameJoin[{$figDir, "BFSandwich_CrossN_Delta.pdf"}];
  Export[fname, finalPlot];
  Print[Style["  [Saved] " <> fname, Darker[Green]]];
    
  finalPlot
];

