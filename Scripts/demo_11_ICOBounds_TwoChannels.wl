(* ::Package:: *)

(* ::Title:: *)
(*Demo : ICO-bound benchmarks for two qubit channels (GAD & Perp. Dephasing)*)


(* :Title:        Demo for file 11_ICOBounds.wl - reproduces the GAD &
                  Perpendicular-Dephasing benchmarks                                                              *)
(* :Context:      multiparameterMetrology`                                                                         *)
(* :File:         demo_11_ICOBounds_TwoChannels.wl                                                                 *)

(* =========================================================================== *)
(*  This demo reproduces the two cross-paper benchmark plots used in
  the manuscript, with two qubit models that exhibit qualitatively
  different scaling behaviour:

    (a)  Generalised amplitude damping (GAD) - SQL-limited.
    (b)  Perpendicular dephasing            - HL-attainable.

  For each model and for each N in {2, 3} we compute four numbers:

      1. F_HL  :=  N^2 F_1^Para                 (Heisenberg ICO bound, Thm 1)
      2. F_SR  :=  ICOSRQFIBound[...]           (structurally refined ICO bound, Thm 2)
      3. F_Gen :=  exact ICO  QFI               (from the symmetric SDP)
      4. F_Par :=  exact Para QFI               (from the symmetric SDP)

  All QFI values are obtained from the SLD bound returned by
  `SymmetricMetrologyUnifiedModule[W, dW, qn, G0, strategy, "SLD"]`,
  which for a single parameter equals 1 / F.  We therefore take the
  reciprocal to recover the QFI itself.

  The {W, dW} Choi data is produced from a *symbolic* Kraus list via
  the single-parameter helper

      kraustToWdWn[ksls, {sym}, {val}]      -> {W, {dW}}

  (provided below).
*)
(* =========================================================================== *)


(* ::Section:: *)
(*1. Load the package*)


(*  Adjust `$packageRoot` to the location of `multiparameterMetrology.wl`
    on your machine.                                                       *)

$packageRoot = "D:\\BaiduSyncdisk\\mathematica\\\:591a\:53c2\:7cbe\:5bc6\:6d4b\:91cf\:91cd\:6784";

If[!FileExistsQ[FileNameJoin[{$packageRoot, "multiparameterMetrology.wl"}]],
    Print[Style["ERROR: multiparameterMetrology.wl not found at " <> $packageRoot,
                Red, Bold]];
    Abort[]
];

Get[FileNameJoin[{$packageRoot, "multiparameterMetrology.wl"}]];
Print[Style[" Package loaded.", Bold, Darker[Blue]]];


(* ::Section:: *)
(*2. Choi data builder*)


(*  Single-parameter (kraustToWdW2 is just sugar that delegates here). *)

Clear[kraustToWdWn, kraustToWdW2];

kraustToWdWn[ksls_, syms_List, vals_List] := Module[
    {subs, choi, W, dWList},
    subs = Thread[syms -> vals];
    choi = ks2choi[ksls] // simConj;
    W    = N[(choi /. subs) // Normal];
    W    = (W + ConjugateTranspose[W]) / 2;
    dWList = Table[
        Module[{dw = N[(D[choi, syms[[k]]] /. subs) // Normal]},
            (dw + ConjugateTranspose[dw]) / 2
        ],
        {k, Length[syms]}
    ];
    {W, dWList}
];

kraustToWdW2[ksls_, {p1_, v1_}, {p2_, v2_}] :=
    kraustToWdWn[ksls, {p1, p2}, {v1, v2}];


(*  Single-parameter convenience: returns the *single* dW (not a list). *)

kraustToWdW1[ksls_, sym_, val_] := Module[
    {wd},
    wd = kraustToWdWn[ksls, {sym}, {val}];
    {wd[[1]], wd[[2, 1]]}
];


(* ::Section:: *)
(*3. QFI helper via the SLD bound returned by SymmetricMetrologyUnifiedModule*)


(*  For a single parameter, with G0 = {{1}} the SLD Cramer-Rao bound
    equals 1/F.  We invert it.                                             *)

ClearAll[QFIviaSLD];
QFIviaSLD[W_, dW_, qn_, strategy_String] := Module[
    {res},
    res = SymmetricMetrologyUnifiedModule[
              W, {dW}, qn, {{1.}}, strategy, "SLD",
              "Verbose" -> False];
    If[NumericQ[res] && res > 0, 1./res, Indeterminate]
];


(* ::Section:: *)
(*4. Convenience: build the four-number record for a single (channel, qn, p)*)


(*
   buildRecord[ksls, paramSym, paramVal, qn]  ->
       <| "p"     -> paramVal,
          "HL"    -> qn^2 * F^Para_1,
          "SR"    -> ICOSRQFIBound[...],
          "Gen"   -> F^Gen_qn,
          "Para"  -> F^Para_qn  |>
*)

ClearAll[buildRecord];
buildRecord[ksls_, paramSym_, paramVal_, qn_, scanPoints_:40] := Module[
    {nKs, dKs, ensemble, W, dW, F1Para, FGen, FPara, FSR},
    (* Numerical Kraus list and its derivative w.r.t. the *signal*. *)
    nKs = ksls /. (paramSym -> paramVal);
    dKs = D[ksls, paramSym] /. (paramSym -> paramVal);
    ensemble = {nKs, dKs};
    (* Single-channel Choi + derivative w.r.t. the signal.  These two
       arrays feed both the N=1 Para SDP and (via the internal tensor
       expansion of `SymmetricMetrologyUnifiedModule`) the N=qn SDPs. *)
    {W, dW} = kraustToWdW1[ksls, paramSym, paramVal];
    F1Para = QFIviaSLD[W, dW, 1,  "Para"];
    FGen   = QFIviaSLD[W, dW, qn, "ICO" ];
    FPara  = QFIviaSLD[W, dW, qn, "Para"];
    (* Structural refined bound (Wei-Li-Pang Thm 2). *)
    FSR = ICOSRQFIBound[ensemble, 2, qn, scanPoints];
    <|"p"   -> paramVal,
      "HL"  -> qn^2 * F1Para,
      "SR"  -> FSR,
      "Gen" -> FGen,
      "Para"-> FPara|>
];


(* ::Section:: *)
(*5. Channel definitions*)


(*  --- Model (a): generalised amplitude damping with a Z-rotation
    signal applied *after* the noise.  We freeze the temperature angle
    tt = Pi/4 and let `gg` -> `nui` be the only varying parameter.  The
    signal is `ww`. ---                                                  *)

Clear[buildGADKraus];
buildGADKraus[nui_?NumericQ, wwVal_:0.5] := Module[
    {kG0, kG1, kG2, kG3, Uw, K0, K1, K2, K3},
    kG0 = Cos[Pi/4] {{1, 0}, {0, Sqrt[1 - gg]}};
    kG1 = Cos[Pi/4] {{0, Sqrt[gg]}, {0, 0}};
    kG2 = Sin[Pi/4] {{Sqrt[1 - gg], 0}, {0, 1}};
    kG3 = Sin[Pi/4] {{0, 0}, {Sqrt[gg], 0}};
    Uw  = MatrixExp[-I ww PauliMatrix[3]];
    K0  = kG0 . Uw;   K1 = kG1 . Uw;
    K2  = kG2 . Uw;   K3 = kG3 . Uw;
    ({K0, K1, K2, K3} /. {gg -> nui, ww -> ww})  (* ww remains symbolic *)
];


(*  --- Model (b): perpendicular dephasing.  Noise is sigma_x error
    with probability 1-p applied *before* the Z-rotation.  `pp` -> `nui`
    is the varying noise level.                                          *)

Clear[buildPerpDephKraus];
buildPerpDephKraus[nui_?NumericQ] := Module[
    {kD1, kD2, Uw, K1, K2},
    kD1 = Sqrt[pp]   IdentityMatrix[2];
    kD2 = Sqrt[1-pp] PauliMatrix[1];
    Uw  = MatrixExp[-I ww PauliMatrix[3]];
    K1  = Uw . kD1;
    K2  = Uw . kD2;
    ({K1, K2} /. {pp -> nui})
];


(* =========================================================================== *)
(* \:6570\:636e\:76ee\:5f55\:4e0e\:6587\:4ef6\:8def\:5f84 *)
$dataDir  = FileNameJoin[{$packageRoot, "scan_data_demo11"}];
$dataFile = FileNameJoin[{$dataDir, "demo11_ICOBounds_TwoChannels.wl"}];
If[!DirectoryQ[$dataDir], CreateDirectory[$dataDir]];

(* \:5c1d\:8bd5\:4ece\:78c1\:76d8\:52a0\:8f7d\:5df2\:6709\:6570\:636e *)
$dataLoaded = False;
If[FileExistsQ[$dataFile],
    Print[Style["[Demo11] Found existing data, loading: " <> $dataFile, Darker[Green]]];
    Module[{loaded = Quiet @ Check[Import[$dataFile, "WL"], $Failed]},
        If[AssociationQ[loaded] &&
           AllTrue[{"GAD2","GAD3","PD2","PD3","pList"}, KeyExistsQ[loaded, #]&],
            GAD2  = loaded["GAD2"];
            GAD3  = loaded["GAD3"];
            PD2   = loaded["PD2"];
            PD3   = loaded["PD3"];
            pList = loaded["pList"];
            $dataLoaded = True;
            Print[Style["[Demo11] Data loaded successfully (" <>
                        ToString[Length[pList]] <> " points).", Darker[Green]]],
            Print[Style["[Demo11] WARNING: data file corrupt or incomplete, will recompute.",
                        Orange]]
        ]
    ]
];


(* ::Section:: *)
(*6. Sweep p for both channels, both N=2 and N=3*)


step  = 0.05;
pList = Range[0.01, 0.96, step];
If[!$dataLoaded,
    Print["[GAD ]  N = 2  sweep ..."];
    GAD2 = Table[buildRecord[buildGADKraus[nui], ww, 0.5, 2, 40], {nui, pList}];

    Print["[GAD ]  N = 3  sweep ..."];
    GAD3 = Table[buildRecord[buildGADKraus[nui], ww, 0.5, 3, 20], {nui, pList}];

    Print["[Dphi]  N = 2  sweep ..."];
    PD2  = Table[buildRecord[buildPerpDephKraus[nui], ww, 0.5, 2, 40], {nui, pList}];

    Print["[Dphi]  N = 3  sweep ..."];
    PD3  = Table[buildRecord[buildPerpDephKraus[nui], ww, 0.5, 3, 20], {nui, pList}];
];


If[!$dataLoaded,
    Print[Style["[Demo11] Saving data to: " <> $dataFile, GrayLevel[0.4]]];
    Export[$dataFile,
        <| "GAD2"  -> GAD2,
           "GAD3"  -> GAD3,
           "PD2"   -> PD2,
           "PD3"   -> PD3,
           "pList" -> pList |>,
        "WL"];
    Print[Style["[Demo11] Data saved.", Darker[Green]]]
];


(* ::Section:: *)
(*7. Re-format into the eight {p, value} curves that the plot expects*)


(*  Curve order, matching the original notebook:
        1. HL  (N=2)            5. HL  (N=3)
        2. SR  (N=2)            6. SR  (N=3)
        3. Gen (N=2)            7. Gen (N=3)
        4. Para(N=2)            8. Para(N=3)
*)

ClearAll[extract];
(*extract[recs_, key_] := Transpose[{recs[[All, "p"]], recs[[All, key]]}];*)
(* \:65b0\:7248\:ff08\:6b63\:786e\:ff0c\:663e\:5f0f\:4f20\:5165 x \:8f74\:5217\:8868\:ff09*)
extract[recs_, key_, xList_] := Transpose[{xList, recs[[All, key]]}];

dataGAD = {
    extract[GAD2, "HL",   pList],
    extract[GAD2, "SR",   pList],
    extract[GAD2, "Gen",  pList],
    extract[GAD2, "Para", pList],
    extract[GAD3, "HL",   pList],
    extract[GAD3, "SR",   pList],
    extract[GAD3, "Gen",  pList],
    extract[GAD3, "Para", pList]
};

dataPD = {
    extract[PD2, "HL",   pList],
    extract[PD2, "SR",   pList],
    extract[PD2, "Gen",  pList],
    extract[PD2, "Para", pList],
    extract[PD3, "HL",   pList],
    extract[PD3, "SR",   pList],
    extract[PD3, "Gen",  pList],
    extract[PD3, "Para", pList]
};


(* ::Section:: *)
(*8. Plot - identical styling to the original notebook*)


cldata = ColorData[116, "ColorList"];

stylePalette = {
    Lighter @ cldata[[3]],
    cldata[[3]],
    Darker  @ cldata[[3]],
    Darker  @ Darker @ cldata[[3]],
    Lighter @ cldata[[4]],
    cldata[[4]],
    Darker  @ cldata[[4]],
    Darker  @ Darker @ cldata[[4]]
};

joinedFlags = {True, True, False, False, True, True, False, False};


ClearAll[makePlot];
makePlot[data_, panelTag_] := ListPlot[
    data,
    PlotMarkers       -> {Automatic, Medium},
    InterpolationOrder -> 2,
    AxesLabel         -> {TraditionalForm[p], "QFI"},
    LabelStyle        -> Medium,
    PlotStyle         -> stylePalette,
    PlotLegends       -> None,
    ImageSize         -> 480,
    PlotRange         -> {{0, 1}, {0, 37.2}},
    Joined            -> joinedFlags,
    AspectRatio       -> 0.7,
    Epilog            -> {
        Inset[
            Style[panelTag, FontSize -> 27, Black,
                  FontFamily -> "Times"],
            Scaled[{0.05, 0.05}], {Left, Bottom}
        ]
    }
];

plotGAD = makePlot[dataGAD, "(a)"];
plotPD  = makePlot[dataPD,  "(b)"];


(*  --- Optional: combined legend (commented out by default) ---     *)

(*
nmag = 1.2;
legendItems = LineLegend[
    {"HL bound (N=2)",   "SR bound (N=2)",
     "F_2^Gen",          "F_2^Para",
     "HL bound (N=3)",   "SR bound (N=3)",
     "F_3^Gen",          "F_3^Para"},
    LegendLayout   -> "Row",
    LegendFunction -> (Framed[#, RoundingRadius -> 4,
                              FrameStyle -> LightGray] &)];
plotGADwithLegend = Show[plotGAD, PlotLegends -> Placed[legendItems, Bottom]];
plotPDwithLegend  = Show[plotPD,  PlotLegends -> Placed[legendItems, Bottom]];
*)


(* ::Section:: *)
(*9. Display & (optional) export*)


Print[Row[{plotGAD, plotPD}, " "]];

(*
Export["cpBoundGAD.pdf", plotGAD];
Export["cpBoundDp.pdf",  plotPD];
*)


Print[Style[" Demo finished.", Bold, Darker[Blue]]];
