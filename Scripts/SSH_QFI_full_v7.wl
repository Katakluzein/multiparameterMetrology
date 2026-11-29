(* ::Package:: *)

(* ============================================================
   SSH_QFI_full_v7.wl
   \:57fa\:4e8ev6, \:5185\:5b58\:63a7\:5236\:6539\:8fdb:
     - \:65b0\:589e $nKernels \:5168\:5c40\:53c2\:6570\:63a7\:5236\:5e76\:884c\:6838\:6570
     - ComputeQFIMCurve \:5185\:90e8\:6839\:636e nCell \:81ea\:9002\:5e94\:9650\:6838:
       N >= 64 \:65f6\:5173\:95ed\:591a\:4f59 kernel, \:7b97\:5b8c\:6062\:590d
     - G(s) \:8868\:548c S_ab \:8868\:4ecd\:6309\:884c ParallelTable
     - \:5916\:5c42 RunNScalingAnalysis/MScan \:4fdd\:6301 Table(\:4e32\:884c)
   ============================================================ *)

(* ============================================================
   S0: \:5168\:5c40\:53c2\:6570\:8bbe\:7f6e
   ============================================================ *)
$N      = 4;        (* \:539f\:80de\:6570 *)
$theta1 = 1.0;      (* \:80de\:5185\:8dc3\:8fc1\:ff08\:5f85\:4f30\:53c2\:6570 1\:ff09 *)
$theta2 = 0.8;      (* \:80de\:95f4\:8dc3\:8fc1\:ff08\:5f85\:4f30\:53c2\:6570 2\:ff09, m = t1 - t2 = 0.2 *)
$gamma  = 0.1;      (* \:5168\:8282\:70b9\:5747\:5300\:635f\:8017\:7387 *)
$r0     = 0.5;      (* \:76f8\:5e72\:9a71\:52a8\:5e45\:5ea6\:ff08\:4ea4\:9519\:9a71\:52a8\:ff0c\:6295\:5f71\:5230 k=pi \:4e34\:754c\:6a21\:ff09 *)
$tMax   = 1000.0;   (* \:6709\:9650\:65f6\:95f4 QFIM \:7684\:603b\:79ef\:5206\:65f6\:95f4 *)
$Nt     = 256;      (* \:65f6\:95f4\:79bb\:6563\:6b65\:6570, dt = 1000/256 \[TildeTilde] 3.906 *)
$nKernels = 20;      (* \:5e76\:884c\:6838\:6570\:4e0a\:9650; N>=64 \:65f6\:6bcf\:4e2a\:6838\:6301\:6709 phiTab+GTab+3\:5f20S_ab \:8868\:7684\:526f\:672c, \:5185\:5b58 \[TildeTilde] nTau\.b2\[Times]3\[Times]8\[Times]4\[Times]nKernels bytes; \:8bbe\:4e3a 2~4 \:907f\:514d\:7206\:5185\:5b58 *)


(* ============================================================
   S0.1: \:81ea\:52a8\:542f\:52a8\:5e76\:884c\:6838
   ============================================================ *)
Quiet@Check[
  LaunchKernels[$nKernels];
  Print["Launched ", $nKernels, " kernels ($KernelCount = ", $KernelCount, ")"],
  Print["Using existing ", $KernelCount, " kernels"]
];


(* ============================================================
   S1: \:77e9\:9635\:6784\:9020\:51fd\:6570\:ff08\:65e0\:53d8\:5316\:ff09
   ============================================================ *)

MakeSigma[dim_Integer] :=
  ArrayFlatten[{
    {ConstantArray[0, {dim, dim}], IdentityMatrix[dim]},
    {-IdentityMatrix[dim], ConstantArray[0, {dim, dim}]}
  }] // N

MakeHx[nCell_Integer, t1_?NumericQ, t2_?NumericQ] :=
  Module[{M = 2 nCell, Hx},
    Hx = ConstantArray[0., {M, M}];
    Do[
      Hx[[2 j - 1, 2 j]] = t1;
      Hx[[2 j, 2 j - 1]] = t1,
      {j, 1, nCell}
    ];
    Do[
      Hx[[2 j, 2 j + 1]] = t2;
      Hx[[2 j + 1, 2 j]] = t2,
      {j, 1, nCell - 1}
    ];
    Hx
  ]

MakeH[nCell_Integer, t1_?NumericQ, t2_?NumericQ] :=
  Module[{Hx = MakeHx[nCell, t1, t2], M = 2 nCell},
    ArrayFlatten[{
      {Hx, ConstantArray[0., {M, M}]},
      {ConstantArray[0., {M, M}], Hx}
    }]
  ]

MakeX[nCell_Integer, t1_?NumericQ, t2_?NumericQ, gam_?NumericQ] :=
  Module[{M2 = 4 nCell,
           sig = MakeSigma[2 nCell],
           Hmat = MakeH[nCell, t1, t2]},
    sig . Hmat - (gam / 2) IdentityMatrix[M2]
  ]

MakeK1[nCell_Integer] := MakeH[nCell, 1., 0.]
MakeK2[nCell_Integer] := MakeH[nCell, 0., 1.]
MakeKm[nCell_Integer] := (MakeK1[nCell] - MakeK2[nCell]) / 2
MakeKg[nCell_Integer] :=  MakeK1[nCell] + MakeK2[nCell]


(* ============================================================
   S2: \:76f8\:5e72\:9a71\:52a8\:5411\:91cf r\:ff08\:65e0\:53d8\:5316\:ff09
   ============================================================ *)
MakeDriveR[nCell_Integer, r0_?NumericQ] :=
  Module[{M = 2 nCell, xPart, pPart},
    xPart = Table[
      If[OddQ[k], r0 (-1)^((k + 1) / 2), r0 (-1)^(k / 2)],
      {k, 1, M}
    ];
    pPart = ConstantArray[0., M];
    Join[xPart, pPart]
  ]


(* ============================================================
   S3: \:4e00\:9636\:6f14\:5316\:ff08\:65e0\:53d8\:5316\:ff09
   ============================================================ *)
ComputePhiSS[Xmat_, sigmat_, rvec_] :=
  LinearSolve[-Xmat, sigmat . rvec]

ComputePhi[Xmat_, sigmat_, rvec_, t_?NumericQ] :=
  Module[{phiSS = ComputePhiSS[Xmat, sigmat, rvec]},
    phiSS - MatrixExp[Xmat t] . phiSS
  ]


(* ============================================================
   S4: \:4e24\:65f6 Green \:51fd\:6570\:ff08\:65e0\:53d8\:5316\:ff09
   ============================================================ *)
ComputeGreen[Xmat_, sigmat_, s_?NumericQ] :=
  Module[{M2 = Length[Xmat]},
    MatrixExp[Xmat s] . ((IdentityMatrix[M2] + I sigmat) / 2)
  ]


(* ============================================================
   S5: \:7ed3\:6784\:56e0\:5b50 S_ab\:ff08\:65e0\:53d8\:5316\:ff09
   ============================================================ *)
ComputeS[phiLate_, phiEarly_, Ka_, Kb_, Gmat_, nCell_Integer] :=
  Module[{term1, term2},
    term1 = phiLate . (Ka . (Gmat . (Kb . phiEarly)));
    term2 = phiLate . (Kb . (Gmat . (Ka . phiEarly)));
    Re[term1 + term2] / (2 nCell)
  ]


(* ============================================================
   S6: \:6709\:9650\:65f6\:95f4 QFIM
     v7: ComputeQFIM \:5728 "single" \:6a21\:5f0f\:4e0b\:5355\:72ec\:8c03\:7528, \:7528 ParallelTable
     \:ff08\:65e0\:5916\:5c42\:5e76\:884c, \:53ef\:5b89\:5168\:4f7f\:7528\:5168\:90e8\:6838\:ff09
   ============================================================ *)
ClearAll[ComputeQFIM];
ComputeQFIM[
    nCell_Integer,
    t1_?NumericQ, t2_?NumericQ,
    gam_?NumericQ, r0_?NumericQ,
    tMax_?NumericQ, nStep_Integer] :=
  Module[{ M2 = 4 nCell, dt,
      sigmat, Xmat, K1, K2, rvec,
      phiTab, GTab,
      nTau, idxLate,
      s11, s12, s22},

    dt     = tMax / nStep;
    sigmat = MakeSigma[2 nCell];
    Xmat   = MakeX[nCell, t1, t2, gam];
    K1     = MakeK1[nCell];
    K2     = MakeK2[nCell];
    rvec   = MakeDriveR[nCell, r0];
    nTau   = nStep + 1;

    (* \:9884\:8ba1\:7b97 phi \:8868 *)
    Print["    Precomputing phi table (", nTau, " points)..."];
    phiTab = Table[
      ComputePhi[Xmat, sigmat, rvec, (k - 1) dt],
      {k, 1, nTau}
    ];

    (* \:9884\:8ba1\:7b97 G \:8868\:ff08\:5e76\:884c\:ff09 *)
    Print["    Precomputing G(s) table (parallel)..."];
    GTab = ParallelTable[
      ComputeGreen[Xmat, sigmat, (k - 1) dt],
      {k, 1, nTau}
    ];

    (* \:4e09\:4e2a S_ab \:7528 ParallelSum \:5e76\:884c\:6c42\:548c *)
    Print["    Computing S_ab (parallel)..."];
    s11 = ParallelSum[
      Module[{phiE = phiTab[[ka]], idxL, phiL, Gm},
        Sum[
          idxL = ka + kb - 1;
          If[idxL > nTau, 0,
            phiL = phiTab[[idxL]];
            Gm = GTab[[kb]];
            ComputeS[phiL, phiE, K1, K1, Gm, nCell]
          ],
          {kb, 1, nTau}
        ]
      ],
      {ka, 1, nTau}
    ];

    s12 = ParallelSum[
      Module[{phiE = phiTab[[ka]], idxL, phiL, Gm},
        Sum[
          idxL = ka + kb - 1;
          If[idxL > nTau, 0,
            phiL = phiTab[[idxL]];
            Gm = GTab[[kb]];
            ComputeS[phiL, phiE, K1, K2, Gm, nCell]
          ],
          {kb, 1, nTau}
        ]
      ],
      {ka, 1, nTau}
    ];

    s22 = ParallelSum[
      Module[{phiE = phiTab[[ka]], idxL, phiL, Gm},
        Sum[
          idxL = ka + kb - 1;
          If[idxL > nTau, 0,
            phiL = phiTab[[idxL]];
            Gm = GTab[[kb]];
            ComputeS[phiL, phiE, K2, K2, Gm, nCell]
          ],
          {kb, 1, nTau}
        ]
      ],
      {ka, 1, nTau}
    ];

    {{"Q11", "Q12", "Q22"}, 8 nCell dt^2 {s11, s12, s22}}
  ]


(* ============================================================
   S7: \:7a33\:6001 QFI rate\:ff08\:65e0\:53d8\:5316\:ff0c\:672c\:8eab\:5f88\:5feb\:ff09
   ============================================================ *)
ComputeQFIRate[
    nCell_Integer,
    t1_?NumericQ, t2_?NumericQ,
    gam_?NumericQ, r0_?NumericQ] :=
  Module[{ M2 = 4 nCell,
      sigmat, Xmat, K1, K2, rvec,
      phiSS, Xinv, Pplus,
      J11, J12, J22,
      Ncoh},

    sigmat = MakeSigma[2 nCell];
    Xmat   = MakeX[nCell, t1, t2, gam];
    K1     = MakeK1[nCell];
    K2     = MakeK2[nCell];
    rvec   = MakeDriveR[nCell, r0];

    phiSS  = ComputePhiSS[Xmat, sigmat, rvec];
    Xinv   = Inverse[Xmat + 0. I];
    Pplus  = (IdentityMatrix[M2] + I sigmat) / 2;

    psiTerm[Ka_, Kb_] := phiSS . (Ka . (Xinv . (Pplus . (Kb . phiSS))));

    J11 = -4 Re[psiTerm[K1, K1] + psiTerm[K1, K1]];
    J12 = -4 Re[psiTerm[K1, K2] + psiTerm[K2, K1]];
    J22 = -4 Re[psiTerm[K2, K2] + psiTerm[K2, K2]];

    Ncoh = phiSS . phiSS / 2;
    Print["  \:7a33\:6001\:76f8\:5e72\:6fc0\:53d1\:6570 N_coh = ", Ncoh // NumberForm[#, {6, 4}]&];
    Print["  \:6bcf\:539f\:80de\:76f8\:5e72\:6fc0\:53d1\:6570 n_coh_bar = ",
           (Ncoh / nCell) // NumberForm[#, {6, 4}]&];

    {{"J11", "J12", "J22"}, {J11, J12, J22}}
  ]


(* ============================================================
   S8: \:53c2\:6570\:57fa\:5e95\:53d8\:6362\:ff08\:65e0\:53d8\:5316\:ff09
   ============================================================ *)
TransformQFIM[Q11_, Q12_, Q22_] := {
  "Qgg" -> Q11 + Q22 + 2 Q12,
  "Qmm" -> (Q11 + Q22 - 2 Q12) / 4,
  "Qgm" -> (Q11 - Q22) / 2
}


(* ============================================================
   S9: \:626b\:63cf m\:ff08\:65e0\:53d8\:5316\:ff09
   ============================================================ *)
ScanQFIRateVsMass[
    nCell_Integer, g_?NumericQ,
    gam_?NumericQ, r0_?NumericQ,
    mList_List] :=
  Table[
    Module[{t1 = g + mv/2, t2 = g - mv/2, res, Q11, Q12, Q22, tf},
      tf    = ComputeQFIRate[nCell, t1, t2, gam, r0];
      Q11   = tf[[2, 1]]; Q12 = tf[[2, 2]]; Q22 = tf[[2, 3]];
      {mv, Q11, Q12, Q22,
       (Q11 + Q22 - 2 Q12) / 4,
       Q11 + Q22 + 2 Q12}
    ],
    {mv, mList}
  ]


(* ============================================================
   S10: \:4e00\:81f4\:6027\:68c0\:9a8c\:ff08\:65e0\:53d8\:5316\:ff09
   ============================================================ *)
RunConsistencyChecks[nCell_Integer, t1_?NumericQ, t2_?NumericQ,
                     gam_?NumericQ, r0_?NumericQ] :=
  Module[{ M2 = 4 nCell,
      sigmat, Xmat, K1, K2, rvec0, rvec, phiSS, phiTest, Gtest},

    sigmat = MakeSigma[2 nCell];
    Xmat   = MakeX[nCell, t1, t2, gam];
    K1     = MakeK1[nCell];
    K2     = MakeK2[nCell];

    Print["=== \:4e00\:81f4\:6027\:68c0\:9a8c\:5f00\:59cb ==="];

    rvec0  = ConstantArray[0., M2];
    phiSS  = ComputePhiSS[Xmat, sigmat, rvec0];
    phiTest = ComputePhi[Xmat, sigmat, rvec0, 5.0];
    Print["[1] r=0 \:65f6 |phi_ss|_inf = ", Max[Abs[phiSS]] // N,
          "\:ff08\:671f\:671b\:ff1a\[TildeTilde] 0\:ff09"];
    Print["[1] r=0 \:65f6 |phi(t=5)|_inf = ", Max[Abs[phiTest]] // N,
          "\:ff08\:671f\:671b\:ff1a\[TildeTilde] 0\:ff09"];

    Gtest = ComputeGreen[Xmat, sigmat, 0.0];
    Print["[2] |Re[G(0)] - I/2|_F = ",
          Norm[Re[Gtest] - IdentityMatrix[M2]/2, "Frobenius"] // N,
          "\:ff08\:671f\:671b\:ff1a\[TildeTilde] 0\:ff09"];
    Print["[2] |Im[G(0)] - sigma/2|_F = ",
          Norm[Im[Gtest] - sigmat/2, "Frobenius"] // N,
          "\:ff08\:671f\:671b\:ff1a\[TildeTilde] 0\:ff09"];

    Print["[3] |[K1, sigma]|_F = ",
          Norm[K1 . sigmat - sigmat . K1, "Frobenius"] // N,
          "\:ff08\:671f\:671b\:ff1a\[TildeTilde] 0\:ff09"];
    Print["[3] |[K2, sigma]|_F = ",
          Norm[K2 . sigmat - sigmat . K2, "Frobenius"] // N,
          "\:ff08\:671f\:671b\:ff1a\[TildeTilde] 0\:ff09"];

    Module[{evals = Eigenvalues[Xmat + 0. I]},
      Print["[4] X \:672c\:5f81\:503c\:5b9e\:90e8\:6700\:5927\:503c = ", Max[Re[evals]] // N,
            "\:ff08\:671f\:671b\:ff1a< 0\:ff09"]
    ];

    Print["[5] |K1+K2 - H(t1=1,t2=1)|_F = ",
          Norm[K1 + K2 - MakeH[nCell, 1., 1.], "Frobenius"] // N,
          "\:ff08\:671f\:671b\:ff1a= 0\:ff09"];

    Print["=== \:4e00\:81f4\:6027\:68c0\:9a8c\:7ed3\:675f ==="];
  ]


(* ============================================================
   S11: QFI \:65f6\:95f4\:66f2\:7ebf\:ff08ComputeQFIMCurve\:ff09
     v7 \:6539\:52a8:
       1. \:5927 N(>=64) \:65f6\:81ea\:9002\:5e94\:9650\:6838: \:7b97\:524d\:5173\:591a\:4f59 kernel, \:7b97\:5b8c\:6062\:590d
       2. GTab -> ParallelTable\:ff08\:5e76\:884c\:9884\:8ba1\:7b97\:ff09
       3. \:4e09\:5f20 S_ab -> ParallelTable \:6309\:884c\:5e76\:884c\:ff08\:6700\:5927\:74f6\:9888\:ff09
       4. Q(t) \:7d2f\:79ef\:4fdd\:6301\:4e32\:884c Do
   ============================================================ *)
ClearAll[ComputeQFIMCurve];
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
      tList, n, ka, nRows, kmax,
      rowSums11, rowSums12, rowSums22,
      scale,
      kernelsBefore, kernelsNeed, kernelsToClose, kernelsToLaunch,
      result},

    (* === \:81ea\:9002\:5e94\:6838\:6570\:63a7\:5236 === *)
    kernelsBefore = $KernelCount;
    (* \:5927 N \:65f6\:9650\:5236\:6838\:6570: phiTab/GTab \:5404 nTau \:4e2a M2\[Times]M2 \:590d\:77e9\:9635, 3\:5f20 S_ab \:5404 nTau\.b2 \:5b9e\:6570 *)
    (* \:5185\:5b58\:4f30\:7b97: \:6bcf\:6838 \[TildeTilde] 2*nTau*M2\.b2*16 + 3*nTau\.b2*8 bytes *)
    (* N=128, M2=512, nTau=257: \:6bcf\:6838 \[TildeTilde] 2*257*512\.b2*16 + 3*257\.b2*8 \[TildeTilde] 1.1 GB *)
    (* N=256, M2=1024, nTau=257: \:6bcf\:6838 \[TildeTilde] 2*257*1024\.b2*16 + 3*257\.b2*8 \[TildeTilde] 4.3 GB *)
    If[nCell >= 64,
      kernelsNeed = If[nCell >= 256, 2, 4];
      If[kernelsBefore > kernelsNeed,
        kernelsToClose = kernelsBefore - kernelsNeed;
        CloseKernels[kernelsToClose];
        Print["    [mem] N=", nCell, ": \:9650\:5236\:6838\:6570 ",
              kernelsBefore, " -> ", $KernelCount, " (\:9632\:6b62\:7206\:5185\:5b58)"];
      ]
    ];

    dt     = tMax / nStep;
    sigmat = MakeSigma[2 nCell];
    Xmat   = MakeX[nCell, t1, t2, gam];
    K1     = MakeK1[nCell];
    K2     = MakeK2[nCell];
    rvec   = MakeDriveR[nCell, r0];
    nTau   = nStep + 1;
    scale  = 8 nCell dt^2;

    Print["    N=", nCell, "  X-dim=", M2,
          "  tMax=", tMax, "  nStep=", nStep,
          "  kernels=", $KernelCount];

    (* \:9884\:8ba1\:7b97 phi(t) \:8868\:ff08\:4e32\:884c\:ff09 *)
    Print["    Precomputing phi(t) table (", nTau, " points)..."];
    phiTab = Table[
      ComputePhi[Xmat, sigmat, rvec, (k - 1) dt],
      {k, 1, nTau}
    ];

    (* \:9884\:8ba1\:7b97 G(s) \:8868\:ff08\:5e76\:884c\:ff09 *)
    Print["    Precomputing G(s) table (parallel)..."];
    GTab = ParallelTable[
      ComputeGreen[Xmat, sigmat, (k - 1) dt],
      {k, 1, nTau}
    ];

    (* \:8ba1\:7b97 S_ab \:8868\:ff1a\:6309\:884c\:5e76\:884c\:ff08\:6bcf\:884c ka \:72ec\:7acb\:ff09 *)
    Print["    Computing S_ab table (parallel by row)..."];
    S11Tab = ParallelTable[
      Module[{phiE = phiTab[[ka]], row11},
        row11 = Table[
          Module[{idxL = ka + kb - 1},
            If[idxL <= nTau,
              ComputeS[phiTab[[idxL]], phiE, K1, K1, GTab[[kb]], nCell],
              0.
            ]
          ],
          {kb, 1, nTau}
        ];
        row11
      ],
      {ka, 1, nTau}
    ];

    S12Tab = ParallelTable[
      Module[{phiE = phiTab[[ka]], row12},
        row12 = Table[
          Module[{idxL = ka + kb - 1},
            If[idxL <= nTau,
              ComputeS[phiTab[[idxL]], phiE, K1, K2, GTab[[kb]], nCell],
              0.
            ]
          ],
          {kb, 1, nTau}
        ];
        row12
      ],
      {ka, 1, nTau}
    ];

    S22Tab = ParallelTable[
      Module[{phiE = phiTab[[ka]], row22},
        row22 = Table[
          Module[{idxL = ka + kb - 1},
            If[idxL <= nTau,
              ComputeS[phiTab[[idxL]], phiE, K2, K2, GTab[[kb]], nCell],
              0.
            ]
          ],
          {kb, 1, nTau}
        ];
        row22
      ],
      {ka, 1, nTau}
    ];

    (*
      \:5411\:91cf\:5316 Q(t) \:7d2f\:79ef:
      Q_ab(n) = scale * Sum_{ka=1}^{n+1} Sum_{kb=1}^{n+2-ka} S_ab[[ka,kb]]
      \:7b49\:4ef7\:4e8e\:5bf9\:4e0a\:4e09\:89d2\:90e8\:5206\:505a\:524d\:7f00\:548c\:3002
    *)
    Print["    Accumulating Q(t) curve..."];
    tList   = Range[0., tMax, dt];
    Q11vec  = ConstantArray[0., nTau];
    Q12vec  = ConstantArray[0., nTau];
    Q22vec  = ConstantArray[0., nTau];

    Do[
      Module[{},
        nRows = n + 1;
        rowSums11 = rowSums12 = rowSums22 = ConstantArray[0., nRows];
        Do[
          kmax = Min[n + 2 - ka, nTau];
          If[kmax >= 1,
            rowSums11[[ka]] = Total[S11Tab[[ka, 1 ;; kmax]]];
            rowSums12[[ka]] = Total[S12Tab[[ka, 1 ;; kmax]]];
            rowSums22[[ka]] = Total[S22Tab[[ka, 1 ;; kmax]]];
          ],
          {ka, 1, nRows}
        ];
        Q11vec[[n + 1]] = scale * Total[rowSums11];
        Q12vec[[n + 1]] = scale * Total[rowSums12];
        Q22vec[[n + 1]] = scale * Total[rowSums22];
        If[Mod[n, 50] == 0,
           Print["    n=", n, "/", nStep, " done"]];
      ],
      {n, 1, nStep}
    ];

    result = Transpose[{tList, Q11vec, Q12vec, Q22vec}];
    Print["    Done N=", nCell];

    (* === \:6062\:590d\:6838\:6570 === *)
    If[nCell >= 64 && kernelsBefore > kernelsNeed,
      kernelsToLaunch = kernelsBefore - $KernelCount;
      If[kernelsToLaunch > 0,
        LaunchKernels[kernelsToLaunch];
        Print["    [mem] N=", nCell, ": \:6062\:590d\:6838\:6570 ",
              $KernelCount - kernelsToLaunch, " -> ", $KernelCount];
      ]
    ];

    result
  ]


(* ============================================================
   S12: N-scaling QFI \:66f2\:7ebf\:626b\:63cf
     v6 \:6539\:52a8: \:5916\:5c42 ParallelTable -> Table\:ff08\:4e32\:884c\:ff09
     \:5185\:5c42 ComputeQFIMCurve \:5185\:90e8\:7528 ParallelTable \:5e76\:884c S_ab
   ============================================================ *)
ClearAll[RunNScalingAnalysis];
RunNScalingAnalysis[
    nList_List,
    t1_:1.0, t2_:0.8,
    gam_:0.1, r0_:0.5,
    tMax_:10., nStep_Integer:40] :=

  Module[{allCurves},
    Print["\n===== N-scaling scan started ====="];
    Print["N list: ", nList];
    Print["tMax=", tMax, "  nStep=", nStep];
    Print["(theta1,theta2)=(", t1, ",", t2,
          ")  gamma=", gam, "  r0=", r0, "\n"];

    (* \:4e32\:884c\:904d\:5386 N, \:5185\:5c42 ComputeQFIMCurve \:81ea\:5df1\:5e76\:884c S_ab *)
    allCurves = Table[
      Module[{curve},
        Print["--- N = ", nCell, " ---"];
        curve = ComputeQFIMCurve[nCell, t1, t2, gam, r0, tMax, nStep];
        {nCell, curve}
      ],
      {nCell, nList}
    ];

    Print["\nGenerating Q_mm(t) N-scaling plot..."];
    PlotNScalingQmm[allCurves, tMax];

    Print["\nGenerating Q_gg(t) N-scaling plot..."];
    PlotNScalingQgg[allCurves, tMax];

    Print["\n===== N-scaling scan completed ====="];
    allCurves
  ]


(* ============================================================
   S13: Plot Q_mm(t) N-scaling\:ff08\:9ed8\:8ba4\:989c\:8272 + SQL/HL \:53c2\:8003\:7ebf\:ff09
   ============================================================ *)
PlotNScalingQmm[allCurves_, tMax_, opts___] :=
  Module[{nValues   = allCurves[[All, 1]],
      curvesMM, plt1, i, n, curveData, tVal,
      refCurve, midIdx, tRef, yRef,
      sqlLine, hlLine},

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

    (* SQL/HL reference lines: anchored to midpoint of first curve *)
    refCurve = curvesMM[[1]];
    midIdx   = Ceiling[Length[refCurve] / 2];
    {tRef, yRef} = refCurve[[midIdx]];
    sqlLine = Table[{t, (yRef / tRef) * t},
               {t, tMax / 100, tMax}];
    hlLine  = Table[{t, (yRef / tRef^2) * t^2},
               {t, tMax / 100, tMax}];

    Print["Q_{mm}(t) N-scaling plot (Log scale):"];
    plt1 = ListLinePlot[
      Join[curvesMM, {sqlLine, hlLine}],
      PlotStyle -> Join[
        Table[Thick, Length[curvesMM]],
        {{Dashed, GrayLevel[0.5]}, {Dotted, GrayLevel[0.5]}}
      ],
      PlotLegends -> Join[
        Table[Row[{"N = ", nValues[[i]]}], {i, Length[nValues]}],
        {"SQL: \[Proportional]t", "HL: \[Proportional]t\[Superscript]2"}
      ],
      Frame -> True,
      FrameLabel -> {
        Style["t", 14],
        Style["Q_{mm}(t)", 14]
      },
      PlotRange -> All,
      ScalingFunctions -> {"Log", "Log"},
      ImageSize -> 500,
      opts
    ];

    Print[plt1];
  ]


(* ============================================================
   S14: Plot Q_gg(t) N-scaling\:ff08\:9ed8\:8ba4\:989c\:8272 + SQL/HL \:53c2\:8003\:7ebf\:ff09
   ============================================================ *)
PlotNScalingQgg[allCurves_, tMax_, opts___] :=
  Module[{nValues   = allCurves[[All, 1]],
      curvesGG, plt1, i, n, curveData, tVal,
      refCurve, midIdx, tRef, yRef,
      sqlLine, hlLine},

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

    (* SQL/HL reference lines: anchored to midpoint of first curve *)
    refCurve = curvesGG[[1]];
    midIdx   = Ceiling[Length[refCurve] / 2];
    {tRef, yRef} = refCurve[[midIdx]];
    sqlLine = Table[{t, (yRef / tRef) * t},
               {t, tMax / 100, tMax}];
    hlLine  = Table[{t, (yRef / tRef^2) * t^2},
               {t, tMax / 100, tMax}];

    Print["Q_{gg}(t) N-scaling plot (Log scale):"];
    plt1 = ListLinePlot[
      Join[curvesGG, {sqlLine, hlLine}],
      PlotStyle -> Join[
        Table[Thick, Length[curvesGG]],
        {{Dashed, GrayLevel[0.5]}, {Dotted, GrayLevel[0.5]}}
      ],
      PlotLegends -> Join[
        Table[Row[{"N = ", nValues[[i]]}], {i, Length[nValues]}],
        {"SQL: \[Proportional]t", "HL: \[Proportional]t\[Superscript]2"}
      ],
      Frame -> True,
      FrameLabel -> {
        Style["t", 14],
        Style["Q_{gg}(t)", 14]
      },
      PlotRange -> All,
      ScalingFunctions -> {"Log", "Log"},
      ImageSize -> 500,
      opts
    ];

    Print[plt1];
  ]


(* ============================================================
   S15: N x m \:8054\:5408\:626b\:63cf
     v6 \:6539\:52a8: \:5916\:5c42 ParallelTable -> Table\:ff08\:4e32\:884c\:ff09
     \:5185\:5c42 ComputeQFIRate / ScanQFIRateVsMass \:672c\:8eab\:5f88\:5feb, \:65e0\:9700\:5185\:5c42\:5e76\:884c
   ============================================================ *)
ClearAll[RunNScalingMScan];
RunNScalingMScan[
    nList_List,
    g_:0.9, gam_:0.1, r0_:0.5,
    mMin_:-1, mMax_:1, mStep_:0.02] :=

  Module[{mList = Range[mMin, mMax, mStep], allData, i,
          qmat, evQFI, condNum, detVal, minEV},

    Print["\n===== N x m scan (steady-state QFI rate) ====="];
    Print["N list: ", nList];
    Print["g=", g, "  gamma=", gam, "  r0=", r0];
    Print["m range: [", mMin, ", ", mMax, "]  step=", mStep,
          "  (", Length[mList], " points)\n"];

    (* \:4e32\:884c\:904d\:5386 N *)
    allData = Table[
      Module[{scanData},
        Print["--- N = ", nCell, " ---"];
        scanData = ScanQFIRateVsMass[nCell, g, gam, r0, mList];

        (* \:5947\:70b9\:68c0\:9a8c *)
        Module[{qr, qm2, ev2, det2, minE2, cond2},
          qr = ComputeQFIRate[nCell, g + 0./2, g - 0./2, gam, r0];
          qr = qr[[2]];
          qm2 = {{qr[[1]], qr[[2]]}, {qr[[2]], qr[[3]]}};
          ev2   = Eigenvalues[qm2];
          det2  = Det[qm2];
          minE2 = Min[Abs[ev2]];
          cond2 = If[Max[Abs[ev2]] > 0,
            Max[Abs[ev2]]/Max[{minE2, 10.^-300}],
            Infinity];
          Print["      QFIM eigenvalues = ", ev2 // N];
          Print["      |det| = ", Abs[det2] // ScientificForm,
                "  condition = ", cond2 // N,
                "  min|ev| = ", minE2 // ScientificForm];
          If[minE2 < 10^-6,
            Print["      *** WARNING: near-singular QFIM ***"]
          ];
        ];

        {nCell, scanData}
      ],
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


(* ============================================================
   S16: Plot J_mm vs m for multiple N\:ff08\:9ed8\:8ba4\:989c\:8272\:ff09
   ============================================================ *)
PlotNScalingMScanJmm[allData_, opts___] :=
  Module[{nValues = allData[[All, 1]],
      plt, mVals, logCurves, i},

    mVals = allData[[1, 2, All, 1]];

    logCurves = Table[
      Transpose[{mVals, Log10[Abs[allData[[i, 2, All, 5]]]]}],
      {i, 1, Length[allData]}
    ];

    Print["J_{mm}(m) vs m  (log10 scale):"];
    plt = ListLinePlot[
      logCurves,
      PlotStyle -> Thick,
      PlotLegends -> Placed[
        Table[Row[{"N = ", nValues[[i]]}], {i, Length[nValues]}],
        {Right, Center}],
      Frame -> True,
      FrameLabel -> {
        Style["m = \[Theta]_1 - \[Theta]_2", 14],
        Style["log\!\(\*SubscriptBox[\(J\), \(mm\)]\)", 14]
      },
      FrameTicks -> {
        Range[-1, 1, 0.2],
        Table[{k, Superscript[10, k]}, {k, -2, 6, 2}]
      },
      PlotRange -> {{-1, 1}, {-3., 7.}},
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


(* ============================================================
   S17: Plot J_gg vs m for multiple N\:ff08\:9ed8\:8ba4\:989c\:8272\:ff09
   ============================================================ *)
PlotNScalingMScanJgg[allData_, opts___] :=
  Module[{nValues = allData[[All, 1]],
      plt, mVals, logCurves, i},

    mVals = allData[[1, 2, All, 1]];

    logCurves = Table[
      Transpose[{mVals, Log10[Abs[allData[[i, 2, All, 6]]]]}],
      {i, 1, Length[allData]}
    ];

    Print["J_{gg}(m) vs m  (log10 scale):"];
    plt = ListLinePlot[
      logCurves,
      PlotStyle -> Thick,
      PlotLegends -> Placed[
        Table[Row[{"N = ", nValues[[i]]}], {i, Length[nValues]}],
        {Right, Center}],
      Frame -> True,
      FrameLabel -> {
        Style["m = \[Theta]_1 - \[Theta]_2", 14],
        Style["log\!\(\*SubscriptBox[\(J\), \(gg\)]\)", 14]
      },
      FrameTicks -> {
        Range[-1, 1, 0.2],
        Table[{k, Superscript[10, k]}, {k, -3, 4, 1}]
      },
      PlotRange -> {{-1, 1}, {-4., 5.}},
      ImageSize -> 550,
      GridLines -> {
        Automatic,
        Table[{k, GrayLevel[0.85]}, {k, Range[-3, 4, 1]}]
      },
      opts
    ];
    Print[plt];
  ]


(* ============================================================
   S18: \:4e3b\:8fd0\:884c\:5165\:53e3
   ============================================================ *)
$runMode = "all";

Switch[$runMode,
  "single",
    Print["========================================"];
    Print["SSH \:8fde\:7eed\:6d4b\:91cf QFIM \:6570\:503c\:8ba1\:7b97 \[LongDash]\[LongDash] \:5355\:70b9\:6a21\:5f0f"];
    Print["\:53c2\:6570\:ff1aN=", $N, ", theta1=", $theta1, ", theta2=", $theta2,
          ", gamma=", $gamma, ", r0=", $r0];
    Print["========================================\n"];

    RunConsistencyChecks[$N, $theta1, $theta2, $gamma, $r0];

    Print["\n--- \:7a33\:6001 QFI Rate\:ff08resolvent \:516c\:5f0f\:ff0c\:5f0f 5.11\:ff09---"];
    Module[{rateRes = ComputeQFIRate[$N, $theta1, $theta2, $gamma, $r0],
            Q11, Q12, Q22},
      Q11 = rateRes[[2, 1]]; Q12 = rateRes[[2, 2]]; Q22 = rateRes[[2, 3]];
      Print["J11 = ", Q11 // N, "  J12 = ", Q12 // N, "  J22 = ", Q22 // N];
      Print["\:53c2\:6570\:53d8\:6362\:5230 (g,m)\:ff1a"];
      Print[TransformQFIM[Q11, Q12, Q22]]
    ];

    Print["\n--- \:6709\:9650\:65f6\:95f4 QFIM\:ff08tMax=", $tMax, ", Nt=", $Nt, "\:ff09---"];
    Module[{qfimRes = ComputeQFIM[$N, $theta1, $theta2, $gamma, $r0, $tMax, $Nt],
            Q11, Q12, Q22},
      Q11 = qfimRes[[2, 1]]; Q12 = qfimRes[[2, 2]]; Q22 = qfimRes[[2, 3]];
      Print["Q11 = ", Q11, "  Q12 = ", Q12, "  Q22 = ", Q22];
      Print["\:53c2\:6570\:53d8\:6362\:5230 (g,m)\:ff1a"];
      Print[TransformQFIM[Q11, Q12, Q22]];
      Print["\n\:6709\:9650\:65f6\:95f4\:4f30\:8ba1\:7684 rate Q_ab/t\:ff1a"];
      Print["J11 ~ ", Q11 / $tMax, "  J12 ~ ", Q12 / $tMax,
            "  J22 ~ ", Q22 / $tMax]
    ];

    Print["\n--- \:626b\:63cf m = theta1-theta2\:ff08\:56fa\:5b9a g=", ($theta1+$theta2)/2, "\:ff09---"];
    Module[{ g = ($theta1 + $theta2) / 2,
        mList = Range[-1, 1, 0.05],
        scanData, JmmData, JggData},
      Print["\:8ba1\:7b97 m \:626b\:63cf\:4e2d...\:ff08\:5171 ", Length[mList], " \:4e2a\:70b9\:ff09"];
      scanData = ScanQFIRateVsMass[$N, g, $gamma, $r0, mList];
      Print["m \:626b\:63cf\:7ed3\:679c\:ff08\:5217\:ff1am, J11, J12, J22, Jmm, Jgg\:ff09\:ff1a"];
      Print[TableForm[scanData,
        TableHeadings -> {None, {"m", "J11", "J12", "J22", "Jmm", "Jgg"}}]];
      JmmData = scanData[[All, {1, 5}]];
      JggData = scanData[[All, {1, 6}]];
      Print["Jmm\:ff08\:8d28\:91cf\:65b9\:5411 QFI rate\:ff09vs m\:ff1a"];
      ListLinePlot[{JmmData, JggData},
        AxesLabel -> {"m = \[Theta]1-\[Theta]2", "QFI rate"},
        PlotLegends -> {"J_mm", "J_gg"},
        PlotLabel ->
          Row[{"N=", $N, ", g=", g, ", \[Gamma]=", $gamma, ", r0=", $r0}],
        PlotStyle -> {{Blue, Thick}, {Red, Thick}},
        GridLines -> {{{0, {Dashed, Gray}}}, None},
        Frame -> True, FrameLabel -> {"m", "QFI rate"},
        ImageSize -> 450
      ] // Print
    ],

  "nscaling",
    RunNScalingAnalysis[
      {2, 4, 8, 16, 32, 64, 128},
      $theta1, $theta2,
      $gamma, $r0,
      $tMax, $Nt
    ],

  "nmscan",
    RunNScalingMScan[
      {2, 4, 8, 16, 32, 64, 128},
      ($theta1 + $theta2)/2,
      $gamma, $r0,
      -1, 1, 0.02
    ],

  "all",
    Print["========================================"];
    Print["SSH \:8fde\:7eed\:6d4b\:91cf QFIM \[LongDash]\[LongDash] \:5168\:6a21\:5f0f\:8fd0\:884c\:ff08\:5e76\:884c\:7248 v7\:ff09"];
    Print["========================================\n"];
    Print["[1/3] \:5355\:70b9\:8ba1\:7b97..."];
    RunConsistencyChecks[$N, $theta1, $theta2, $gamma, $r0];
    Module[{rateRes = ComputeQFIRate[$N, $theta1, $theta2, $gamma, $r0]},
      Print["J11=", rateRes[[2,1]]//N, " J12=", rateRes[[2,2]]//N, " J22=", rateRes[[2,3]]//N]
    ];
    Print["\n[2/3] N-scaling Q(t) curves..."];
    RunNScalingAnalysis[{8, 16, 32, 64, 128}, $theta1, $theta2, $gamma, $r0, $tMax, $Nt];
    Print["\n[3/3] N x m joint scan..."];
    RunNScalingMScan[{8, 16, 32, 64, 128}, ($theta1 + $theta2)/2, $gamma, $r0, -1, 1, 0.02];
    Print["\n===== \:5168\:90e8\:5b8c\:6210 ====="]
]


(* ============================================================
   \:53ef\:7528\:547d\:4ee4\:901f\:67e5:

   RunConsistencyChecks[N, t1, t2, gam, r0]    \[LongDash]\[LongDash] \:4e00\:81f4\:6027\:68c0\:9a8c
   ComputeQFIRate[N, t1, t2, gam, r0]          \[LongDash]\[LongDash] \:7a33\:6001 QFI rate
   ComputeQFIM[N, t1, t2, gam, r0, tMax, Nt]   \[LongDash]\[LongDash] \:6709\:9650\:65f6\:95f4 QFIM
   ComputeQFIMCurve[N, t1, t2, gam, r0, tMax, Nt] \[LongDash]\[LongDash] QFI \:65f6\:95f4\:66f2\:7ebf
   ScanQFIRateVsMass[N, g, gam, r0, mList]     \[LongDash]\[LongDash] m \:626b\:63cf
   RunNScalingAnalysis[{2,4,8,...}]            \[LongDash]\[LongDash] N-scaling Q(t) \:66f2\:7ebf
   RunNScalingMScan[{2,4,8,...}]               \[LongDash]\[LongDash] N x m \:8054\:5408\:626b\:63cf

   \:4fee\:6539 $runMode \:5207\:6362\:81ea\:52a8\:6267\:884c\:6a21\:5f0f:
     "single" | "nscaling" | "nmscan" | "all"

   \:5e76\:884c\:7b56\:7565\:8bf4\:660e (v7):
     \:5916\:5c42 (RunNScalingAnalysis/RunNScalingMScan) \:7528 Table\:ff08\:4e32\:884c\:ff09
     \:5185\:5c42 (ComputeQFIMCurve/ComputeQFIM) \:7528 ParallelTable/ParallelSum
     \:5185\:5b58\:4fdd\:62a4: N>=64 \:65f6\:81ea\:9002\:5e94\:5173\:6838, \:7b97\:5b8c\:6062\:590d
       - N>=256: \:9650\:5236 2 \:6838
       - N>=128: \:9650\:5236 4 \:6838
       - N<64:   \:7528\:5168\:90e8\:6838 ($nKernels)
     Mathematica \:4e0d\:5141\:8bb8\:5d4c\:5957\:5e76\:884c, \:56e0\:6b64\:53ea\:5728\:6700\:5185\:4e00\:5c42\:5e76\:884c
   ============================================================ *)
