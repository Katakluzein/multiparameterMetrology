(* Channel definitions: Kraus operators, estimated parameters, fixed design
   parameters.  ChannelChoi[ch, x] -> {W, dW} at sweep value x. *)

If[!ValueQ[fc], PMLoadCore[]];

ClearAll[kraustToWdW, PhaseCtrlADKrausSymbolic, ZRDKrausSymbolic,
   BFKrausSymbolic, SU2ADKrausSymbolic, ChannelChoi, $ChannelSpec, $FixedParams];

kraustToWdW[Ks_, paramRules_List] := Module[{Wsym, Wval, dWval},
   Wsym = fc[Ks];
   Wval = (Wsym /. paramRules) // N;
   Wval = (Wval + ConjugateTranspose[Wval])/2;
   dWval = Table[Module[{dw},
      dw = (D[Wsym, paramRules[[k, 1]]] /. paramRules) // N;
      (dw + ConjugateTranspose[dw])/2], {k, Length[paramRules]}];
   {Wval, dWval}];

(* --- phase-controlled amplitude damping, q = 1/4, sweep p1, omega fixed --- *)
PhaseCtrlADKrausSymbolic[] := Module[{q = 0.25, Uom},
   Uom = MatrixExp[-I \[Omega] PauliMatrix[2]/2];
   {Sqrt[1 - q] {{1, 0}, {0, Sqrt[1 - p1]}} . Uom,
    Sqrt[1 - q] {{0, Sqrt[p1]}, {0, 0}} . Uom,
    Sqrt[q] {{1, 0}, {0, -Sqrt[1 - p1]}} . Uom,
    Sqrt[q] {{0, -Sqrt[p1]}, {0, 0}} . Uom}];

(* --- Z rotation + depolarising, sweep p (pp), theta fixed --- *)
ZRDKrausSymbolic := {
   Sqrt[1 - 3 pp/4] {{Exp[-I tt/2], 0}, {0, Exp[I tt/2]}},
   Sqrt[pp/4] {{0, Exp[I tt/2]}, {Exp[-I tt/2], 0}},
   Sqrt[pp/4] {{0, -I Exp[I tt/2]}, {I Exp[-I tt/2], 0}},
   Sqrt[pp/4] {{Exp[-I tt/2], 0}, {0, -Exp[I tt/2]}}};

(* --- bit-flip sandwich, sweep p (pp), theta fixed --- *)
BFKrausSymbolic := Module[{B0, B1, U},
   B0 = Sqrt[1 - pp] IdentityMatrix[2];
   B1 = Sqrt[pp] PauliMatrix[1];
   U = MatrixExp[-I tt/2 PauliMatrix[3]];
   {B0 . U . B0, B0 . U . B1, B1 . U . B0, B1 . U . B1}];

(* --- SU(2) rotation + amplitude damping, sweep gamma --- *)
SU2ADKrausSymbolic[gamma_] := Module[{U},
   U = MatrixExp[-I/2 (om1 PauliMatrix[1] + om2 PauliMatrix[2] + om3 PauliMatrix[3])];
   {{{1, 0}, {0, Sqrt[1 - gamma]}} . U, {{0, Sqrt[gamma]}, {0, 0}} . U}];

(* fixed design parameters, as in the paper *)
$FixedParams = <|
   "adp" -> <|\[Omega] -> 0.5|>,
   "zrd" -> <|tt -> 0.5|>,
   "bf" -> <|tt -> 1.0|>,
   "su2" -> <|om1 -> 0.5, om2 -> 0.3, om3 -> 0.4|>|>;

$ChannelSpec = <|
   "adp" -> <|"sweep" -> "p1", "sweepSymbol" -> p1, "G0" -> IdentityMatrix[2],
     "archive" -> "phase_ctrl_ad_p1_scan_v1_data.wl", "keySweep" -> "p1"|>,
   "zrd" -> <|"sweep" -> "p", "sweepSymbol" -> pp, "G0" -> IdentityMatrix[2],
     "archive" -> "ZRD_scan_v4_data.wl", "keySweep" -> "p"|>,
   "bf" -> <|"sweep" -> "p", "sweepSymbol" -> pp, "G0" -> IdentityMatrix[2],
     "archive" -> "BFSandwich_scan_v1_data.wl", "keySweep" -> "p"|>,
   "su2" -> <|"sweep" -> "gamma", "sweepSymbol" -> gamma, "G0" -> IdentityMatrix[3],
     "archive" -> "su2ad_scan_v1_data.wl", "keySweep" -> "gamma"|>|>;

ChannelChoi[ch_String, x_?NumericQ] := Module[{spec = $ChannelSpec[ch], rules, ks},
   rules = Append[KeyValueMap[#1 -> #2 &, $FixedParams[ch]], spec["sweepSymbol"] -> x];
   ks = Switch[ch,
      "adp", PhaseCtrlADKrausSymbolic[],
      "zrd", ZRDKrausSymbolic,
      "bf", BFKrausSymbolic,
      "su2", SU2ADKrausSymbolic[x]];
   If[ch === "su2", rules = DeleteCases[rules, gamma -> _]];
   kraustToWdW[ks, rules]];
