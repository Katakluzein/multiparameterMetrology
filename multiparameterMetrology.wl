(* ::Package:: *)

(* :Title:        multiparameterMetrology                                       *)
(* :Context:      multiparameterMetrology`                                       *)
(* :Author:       日出东方                                                  *)
(* :Summary:      A Wolfram Language toolbox for multi-parameter quantum        *)
(*                precision-measurement bounds with Schur-Weyl                  *)
(*                symmetry reduction.                                            *)
(* :Keywords:     quantum metrology, Choi matrix, SDP, Schur-Weyl,              *)
(*                Cramer-Rao, Holevo bound, NH bound, DPS, TCRB                  *)
(* :Mathematica Version:  13.0 or later (uses MOSEK via                          *)
(*                        SemidefiniteOptimization)                              *)

(* =========================================================================== *)
(*                                                                              *)
(*  multiparameterMetrology                                                     *)
(*                                                                              *)
(*  Unified framework for multi-parameter precision-measurement bounds:         *)
(*                                                                              *)
(*    * Direct full-Choi-space SDPs (no symmetry reduction).                    *)
(*    * Schur-Weyl symmetry-reduced dual and primal SDPs.                       *)
(*    * Adaptive-polytope (AP) see-saw algorithms for tight Cramer-Rao          *)
(*      bounds (TCRB) on every causal-structure class.                          *)
(*    * All major bounds: SLD, Holevo, NH, DPS1, PPT, DPS2.                     *)
(*    * All major causal-structure strategies: parallel (Para), first-order      *)
(*      sequential (FO), indefinite causal order (ICO), super-channels          *)
(*      (Sup), and quantum circuits with quantum control of causal order        *)
(*      (QCQC).                                                                  *)
(*                                                                              *)
(*  This file is a thin loader; the implementation lives under Sources/.        *)
(*                                                                              *)
(*  Loading                                                                      *)
(*  -------                                                                      *)
(*    Get["/path/to/multiparameterMetrology/multiparameterMetrology.wl"]         *)
(*  or, if the package is on $Path:                                              *)
(*    Needs["multiparameterMetrology`"]                                          *)
(*                                                                              *)
(*  All public symbols live in the Global` context (the original code uses      *)
(*  Global` symbols throughout). The loader simply executes each source         *)
(*  module in order at load time.                                                *)
(*                                                                              *)
(* =========================================================================== *)


BeginPackage["multiparameterMetrology`"];

multiparameterMetrology::usage =
"multiparameterMetrology is a Wolfram Language package that bundles a complete \
toolbox for computing Cramer-Rao-style precision bounds in multi-parameter \
quantum metrology. See README.md for an overview.";

EndPackage[];


(* --------------------------------------------------------------------------- *)
(*  Locate this file's directory and load every source module in order.        *)
(*  We use Get rather than Needs because each Sources/*.wl is a flat script    *)
(*  (no BeginPackage) that defines symbols in the Global` context, exactly    *)
(*  as the original notebook did.                                              *)
(* --------------------------------------------------------------------------- *)

Module[{root, sources},
  root = DirectoryName[$InputFileName];
  sources = {
    "Sources/01_BasicDefinitions.wl",
    "Sources/02_ProjectionCharacterizations.wl",
    "Sources/03_ChannelDecomposition.wl",
    "Sources/04_DualExtractionV3.wl",
    "Sources/05_DirectChoiSDP.wl",
    "Sources/06_SchurWeyl.wl",
    "Sources/07_DualSymmetricSDP.wl",
    "Sources/08_PrimalSymmetricSDP.wl",
    "Sources/09_AdaptivePolytopeDual.wl",
    "Sources/10_AdaptivePolytopePrimal.wl",
    "Sources/11_ICOBounds.wl",
    "Sources/12_StructuredOptimization.wl",
    "Sources/17_APNumeric.wl"
  };
  Print[Style[
    "[multiparameterMetrology] Loading " <> ToString[Length[sources]] <>
    " source modules from " <> root <> "...",
    Bold, Darker[Blue]]];
  Do[
    Module[{path = FileNameJoin[{root, src}]},
      If[!FileExistsQ[path],
        Print[Style["  [Error] Missing file: " <> path, Red]];
        Abort[];
      ];
      Get[path];
    ],
    {src, sources}
  ];
  Print[Style["[multiparameterMetrology] All modules loaded successfully.",
    Bold, Darker[Green]]];
];
