(* ::Package:: *)

(* ============================================================
   SSH_continuous_measurement_QFI.wl
   \:8fde\:7eed\:6d4b\:91cf\:4e0b SSH \:94fe\:7684 QFIM \:6570\:503c\:8ba1\:7b97
   
   \:7406\:8bba\:6765\:6e90\:ff1a\:9879\:76ee\:ff1a\:62d3\:6251\:76f8\:53d8\[Times]\:8fde\:7eed\:7cbe\:5bc6\:6d4b\:91cf.md
   
   \:4e3b\:8981\:516c\:5f0f\:53c2\:8003\:ff1a
     \:5f0f (3.13)  phi \:7684 ODE\:ff1a  d phi/dt = X phi + sigma r
                \:89e3\:6790\:89e3\:ff08\:771f\:7a7a\:521d\:6001\:ff09\:ff1aphi(t) = phi_ss - Exp[Xt] phi_ss
                \:7a33\:6001\:ff1aphi_ss = -X^{-1} sigma r
     
     \:5f0f (4.14)  Green \:51fd\:6570\:ff08\:771f\:7a7a\:ff0cGamma=I/2 \:4e0d\:53d8\:ff09\:ff1a
                G(tau+s, tau) = Exp[X s] P_+,  P_+ = 1/2(I + i sigma)
     
     \:5f0f (4.28)  \:7ed3\:6784\:56e0\:5b50\:ff08\:88ab\:52a8 SSH + \:771f\:7a7a\:635f\:8017 + \:76f8\:5e72\:9a71\:52a8\:ff0c\:7b80\:5316\:7248\:ff09\:ff1a
                S_ab(tau,s,L) = (1/2L) Re[
                  phi^T(tau+s) K_a G K_b phi(tau)
                + phi^T(tau+s) K_b G K_a phi(tau) ]
     
     \:5f0f (4.8)   QFIM\:ff08\:5bf9\:79f0\:4e09\:89d2\:79ef\:5206\:533a\:57df 0<=tau, 0<=s<=t-tau\:ff09\:ff1a
                Q_ab(t,L) = 8L Int_0^t dtau Int_0^{t-tau} ds S_ab(tau,s,L)
     
     \:5f0f (5.11)  \:7a33\:6001 QFI rate\:ff08resolvent \:516c\:5f0f\:ff09\:ff1a
                J_ab(L) = -4 Re[ phi_ss^T K_a X^{-1} P_+ K_b phi_ss
                                + phi_ss^T K_b X^{-1} P_+ K_a phi_ss ]
     
     \:5f0f (7.3)   \:53c2\:6570\:53d8\:6362 (theta1,theta2) -> (g,m)\:ff1a
                g = (theta1+theta2)/2,  m = theta1-theta2
                Q_gg = Q11+Q22+2 Q12
                Q_mm = (Q11+Q22-2 Q12)/4
                Q_gm = (Q11-Q22)/2
   
   \:8bbe\:5b9a\:ff08\:7b2c\:4e00\:7248\:ff0c\:88ab\:52a8 SSH + \:5168\:7ad9\:70b9\:5747\:5300\:771f\:7a7a\:635f\:8017 + \:76f8\:5e72\:9a71\:52a8\:ff09\:ff1a
     X = sigma H - (gamma/2) I_{2M}
     Y = (gamma/2) I_{2M}
     Gamma_phi(t) = (1/2) I_{2M}  \:ff08\:771f\:7a7a\:ff0c\:65f6\:95f4\:65e0\:5173\:ff09
     G(tau+s,tau) = Exp[X s] P_+
   
   \:5411\:91cf\:7ea6\:5b9a\:ff08\:957f\:5ea6 2M = 4N\:ff09\:ff1a
     \:524d M \:5206\:91cf\:ff1ax_{a1}, x_{b1}, x_{a2}, x_{b2}, ..., x_{aN}, x_{bN}
     \:540e M \:5206\:91cf\:ff1ap_{a1}, p_{b1}, p_{a2}, p_{b2}, ..., p_{aN}, p_{bN}
   ============================================================ *)

(* ============================================================
   S0: \:5168\:5c40\:53c2\:6570\:8bbe\:7f6e\:ff08\:4fee\:6539\:8fd9\:91cc\:6765\:6539\:53d8\:8ba1\:7b97\:914d\:7f6e\:ff09
   ============================================================ *)
$N      = 4;        (* \:539f\:80de\:6570 *)
$theta1 = 1.0;      (* \:80de\:5185\:8dc3\:8fc1\:ff08\:5f85\:4f30\:53c2\:6570 1\:ff09 *)
$theta2 = 0.8;      (* \:80de\:95f4\:8dc3\:8fc1\:ff08\:5f85\:4f30\:53c2\:6570 2\:ff09\:ff0cm = t1 - t2 = 0.2 *)
$gamma  = 0.1;      (* \:5168\:7ad9\:70b9\:5747\:5300\:635f\:8017\:7387 *)
$r0     = 0.5;      (* \:76f8\:5e72\:9a71\:52a8\:5e45\:5ea6\:ff08\:4ea4\:9519\:9a71\:52a8\:ff0c\:6295\:5f71\:5230 k=pi \:4e34\:754c\:6a21\:ff09 *)
$tMax   = 10.0;     (* \:6709\:9650\:65f6\:95f4 QFIM \:7684\:603b\:79ef\:5206\:65f6\:95f4 *)
$Nt     = 40;       (* \:65f6\:95f4\:79bb\:6563\:6b65\:6570\:ff08\:589e\:5927\:53ef\:63d0\:9ad8\:7cbe\:5ea6\:ff0c\:4f46\:8ba1\:7b97\:53d8\:6162\:ff09 *)

(* ============================================================
   S1: \:77e9\:9635\:6784\:9020\:51fd\:6570
   ============================================================ *)

(* \:8f9b\:77e9\:9635 sigma\:ff0c\:5c3a\:5bf8 2M x 2M\:ff08\:8fd9\:91cc M = 2N\:ff0c\:6240\:4ee5 sigma \:662f 4N x 4N\:ff09 *)
MakeSigma[dim_Integer] :=
  ArrayFlatten[{
    {ConstantArray[0, {dim, dim}], IdentityMatrix[dim]},
    {-IdentityMatrix[dim], ConstantArray[0, {dim, dim}]}
  }] // N

(* SSH \:8dc3\:8fc1\:77e9\:9635 H_x\:ff0c\:5c3a\:5bf8 M x M = 2N x 2N
   \:6a21\:5f0f\:987a\:5e8f\:ff1a(a_1, b_1, a_2, b_2, ..., a_N, b_N) *)
MakeHx[nCell_Integer, t1_?NumericQ, t2_?NumericQ] :=
  Module[{M = 2 nCell, Hx},
    Hx = ConstantArray[0., {M, M}];
    (* \:80de\:5185\:952e t1\:ff1a\:8fde\:63a5 a_j <-> b_j\:ff0c\:7d22\:5f15 (2j-1, 2j) *)
    Do[
      Hx[[2 j - 1, 2 j]] = t1;
      Hx[[2 j, 2 j - 1]] = t1,
      {j, 1, nCell}
    ];
    (* \:80de\:95f4\:952e t2\:ff1a\:8fde\:63a5 b_j <-> a_{j+1}\:ff0c\:7d22\:5f15 (2j, 2j+1) *)
    Do[
      Hx[[2 j, 2 j + 1]] = t2;
      Hx[[2 j + 1, 2 j]] = t2,
      {j, 1, nCell - 1}
    ];
    Hx
  ]

(* \:5168\:7cfb\:7edf\:54c8\:5bc6\:987f\:91cf\:77e9\:9635 H\:ff0c\:5c3a\:5bf8 2M x 2M = 4N x 4N
   H = BlockDiagonal[H_x, H_x]\:ff08x \:548c p \:8c61\:9650\:76f8\:540c\:7ed3\:6784\:ff09 *)
MakeH[nCell_Integer, t1_?NumericQ, t2_?NumericQ] :=
  Module[{Hx = MakeHx[nCell, t1, t2], M = 2 nCell},
    ArrayFlatten[{
      {Hx, ConstantArray[0., {M, M}]},
      {ConstantArray[0., {M, M}], Hx}
    }]
  ]

(* \:6f02\:79fb\:77e9\:9635 X = sigma H - (gamma/2) I\:ff0c\:5c3a\:5bf8 4N x 4N *)
MakeX[nCell_Integer, t1_?NumericQ, t2_?NumericQ, gam_?NumericQ] :=
  Module[{M2 = 4 nCell,
           sig = MakeSigma[2 nCell],
           Hmat = MakeH[nCell, t1, t2]},
    sig . Hmat - (gam / 2) IdentityMatrix[M2]
  ]

(* \:751f\:6210\:5143\:77e9\:9635 K1 = dH/d theta1\:ff0c\:5c3a\:5bf8 4N x 4N
   K1 \:5bf9\:5e94\:80de\:5185\:952e\:7b97\:7b26\:4e4b\:548c sum_j (a_j^dag b_j + h.c.)
   \:5728\:4e8c\:6b21\:578b\:77e9\:9635\:610f\:4e49\:4e0b\:5c31\:662f MakeH[N, 1, 0] *)
MakeK1[nCell_Integer] := MakeH[nCell, 1., 0.]

(* \:751f\:6210\:5143\:77e9\:9635 K2 = dH/d theta2 *)
MakeK2[nCell_Integer] := MakeH[nCell, 0., 1.]

(* \:8d28\:91cf\:65b9\:5411\:548c\:80fd\:6807\:65b9\:5411\:7684\:751f\:6210\:5143\:ff08\:5f0f 7.4\:ff09 *)
MakeKm[nCell_Integer] := (MakeK1[nCell] - MakeK2[nCell]) / 2
MakeKg[nCell_Integer] :=  MakeK1[nCell] + MakeK2[nCell]

(* ============================================================
   S2: \:76f8\:5e72\:9a71\:52a8\:5411\:91cf r\:ff0c\:5c3a\:5bf8 4N
   \:4ea4\:9519\:9a71\:52a8\:ff1ax \:8c61\:9650\:65bd\:52a0 r0 * (-1)^(\:539f\:80de\:7f16\:53f7)\:ff0cp \:8c61\:9650\:4e3a\:96f6
   \:8fd9\:6837\:9a71\:52a8\:5728\:52a8\:91cf\:7a7a\:95f4\:4e2d\:4e3b\:8981\:6fc0\:53d1 k=pi \:9644\:8fd1\:7684\:4e34\:754c\:6a21
   ============================================================ *)
MakeDriveR[nCell_Integer, r0_?NumericQ] :=
  Module[{M = 2 nCell, xPart, pPart},
    (* x \:5206\:91cf\:ff1a\:5bf9 j=1..N\:ff0ca_j \:5728\:4f4d\:7f6e 2j-1\:ff0cb_j \:5728\:4f4d\:7f6e 2j
       \:65bd\:52a0\:4ea4\:9519\:7b26\:53f7 (-1)^j *)
    xPart = Table[
      If[OddQ[k], r0 (-1)^((k + 1) / 2), r0 (-1)^(k / 2)],
      {k, 1, M}
    ];
    (* p \:5206\:91cf\:4e3a\:96f6 *)
    pPart = ConstantArray[0., M];
    Join[xPart, pPart]
  ]

(* ============================================================
   S3: \:4e00\:9636\:77e9\:6f14\:5316\:ff08\:89e3\:6790\:89e3\:ff09
   phi(t) = phi_ss - Exp[Xt] phi_ss  \:ff08\:771f\:7a7a\:521d\:6001 phi(0)=0\:ff09
   phi_ss = -X^{-1} sigma r
   ============================================================ *)
ComputePhiSS[Xmat_, sigmat_, rvec_] :=
  LinearSolve[-Xmat, sigmat . rvec]

ComputePhi[Xmat_, sigmat_, rvec_, t_?NumericQ] :=
  Module[{phiSS = ComputePhiSS[Xmat, sigmat, rvec]},
    phiSS - MatrixExp[Xmat t] . phiSS
  ]

(* ============================================================
   S4: \:4e24\:65f6 Green \:51fd\:6570\:ff08\:771f\:7a7a\:ff09
   G(tau+s, tau) = Exp[X s] P_+,  P_+ = (I + i sigma) / 2
   ============================================================ *)
ComputeGreen[Xmat_, sigmat_, s_?NumericQ] :=
  Module[{M2 = Length[Xmat]},
    MatrixExp[Xmat s] . ((IdentityMatrix[M2] + I sigmat) / 2)
  ]

(* ============================================================
   S5: \:7ed3\:6784\:56e0\:5b50 S_ab(tau, s, L)\:ff08\:5f0f 4.28\:ff09
   \:53c2\:6570\:ff1a
     phiLate  = phi(tau+s)
     phiEarly = phi(tau)
     Ka, Kb   = \:751f\:6210\:5143\:77e9\:9635
     Gmat     = G(tau+s, tau)
     nCell    = \:539f\:80de\:6570 L
   \:8fd4\:56de\:5b9e\:6570\:6807\:91cf
   ============================================================ *)
ComputeS[phiLate_, phiEarly_, Ka_, Kb_, Gmat_, nCell_Integer] :=
  Module[{term1, term2},
    term1 = phiLate . (Ka . (Gmat . (Kb . phiEarly)));
    term2 = phiLate . (Kb . (Gmat . (Ka . phiEarly)));
    Re[term1 + term2] / (2 nCell)
  ]

(* ============================================================
   S6: \:6709\:9650\:65f6\:95f4 QFIM\:ff08\:5f0f 4.8\:ff0c\:6570\:503c\:79ef\:5206\:ff09
   Q_ab(t,L) = 8L Int_0^t dtau Int_0^{t-tau} ds S_ab(tau,s,L)
   \:4f7f\:7528\:77e9\:5f62\:6c42\:79ef
   ============================================================ *)
ComputeQFIM[
    nCell_Integer,
    t1_?NumericQ, t2_?NumericQ,
    gam_?NumericQ, r0_?NumericQ,
    tMax_?NumericQ, nStep_Integer] :=
  Module[{ M2 = 4 nCell, dt,
      sigmat, Xmat, K1, K2, rvec,
      tauVals, sVals,
      phiTab,   (* \:9884\:8ba1\:7b97\:7684 phi \:8868\:ff0cList \:7d22\:5f15\:5bf9\:5e94\:65f6\:523b *)
      Q11 = 0., Q12 = 0., Q22 = 0.,
      phiE, phiL, Gmat, s11, s12, s22,
      nTau, ns, idxLate},

    dt     = tMax / nStep;
    sigmat = MakeSigma[2 nCell];
    Xmat   = MakeX[nCell, t1, t2, gam];
    K1     = MakeK1[nCell];
    K2     = MakeK2[nCell];
    rvec   = MakeDriveR[nCell, r0];

    (* \:65f6\:95f4\:7f51\:683c\:ff1a0, dt, 2dt, ..., nStep*dt *)
    (* \:7528\:5217\:8868\:ff081-indexed\:ff09\:ff0cindex k \:5bf9\:5e94\:65f6\:523b (k-1)*dt *)
    nTau  = nStep + 1;  (* \:65f6\:523b\:6570 *)
    phiTab = Table[ComputePhi[Xmat, sigmat, rvec, (k - 1) dt],
                   {k, 1, nTau}];

    (* \:53cc\:91cd\:6c42\:548c\:ff1atau = (ka-1)*dt, s = (kb-1)*dt, \:6761\:4ef6 tau+s <= tMax *)
    Do[
      phiE = phiTab[[ka]];
      Do[
        (* \:8f83\:665a\:65f6\:523b\:7684\:5217\:8868\:7d22\:5f15 *)
        idxLate = ka + kb - 1;
        If[idxLate > nTau, Break[]];
        phiL = phiTab[[idxLate]];
        Gmat = ComputeGreen[Xmat, sigmat, (kb - 1) dt];
        s11  = ComputeS[phiL, phiE, K1, K1, Gmat, nCell];
        s12  = ComputeS[phiL, phiE, K1, K2, Gmat, nCell];
        s22  = ComputeS[phiL, phiE, K2, K2, Gmat, nCell];
        Q11 += s11;
        Q12 += s12;
        Q22 += s22,
        {kb, 1, nTau}
      ],
      {ka, 1, nTau}
    ];

    (* \:4e58\:4ee5 (dt)^2 \:548c 8L *)
    {{"Q11", "Q12", "Q22"}, 8 nCell dt^2 {Q11, Q12, Q22}}
  ]

(* ============================================================
   S7: \:7a33\:6001 QFI rate\:ff08\:5f0f 5.11\:ff0cresolvent \:516c\:5f0f\:ff09
   J_ab = -4 Re[ phi_ss^T Ka X^{-1} P_+ Kb phi_ss
               + phi_ss^T Kb X^{-1} P_+ Ka phi_ss ]
   \:4e0d\:9700\:8981\:65f6\:95f4\:79ef\:5206\:ff0c\:76f4\:63a5\:77e9\:9635\:8fd0\:7b97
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

    (* \:8f85\:52a9\:51fd\:6570\:ff1a\:8ba1\:7b97 phi^T Ka X^{-1} P_+ Kb phi *)
    psiTerm[Ka_, Kb_] := phiSS . (Ka . (Xinv . (Pplus . (Kb . phiSS))));

    J11 = -4 Re[psiTerm[K1, K1] + psiTerm[K1, K1]];  (* a=b=1\:ff0c\:4e24\:9879\:76f8\:540c *)
    J12 = -4 Re[psiTerm[K1, K2] + psiTerm[K2, K1]];
    J22 = -4 Re[psiTerm[K2, K2] + psiTerm[K2, K2]];  (* a=b=2\:ff0c\:4e24\:9879\:76f8\:540c *)

    (* \:7a33\:6001\:76f8\:5e72\:8d44\:6e90 *)
    Ncoh = phiSS . phiSS / 2;
    Print["  \:7a33\:6001\:76f8\:5e72\:6fc0\:53d1\:6570 N_coh = ", Ncoh // NumberForm[#, {6, 4}]&];
    Print["  \:6bcf\:539f\:80de\:76f8\:5e72\:6fc0\:53d1\:6570 n_coh_bar = ",
           (Ncoh / nCell) // NumberForm[#, {6, 4}]&];

    {{"J11", "J12", "J22"}, {J11, J12, J22}}
  ]

(* ============================================================
   S8: \:53c2\:6570\:57fa\:5e95\:53d8\:6362\:ff08\:5f0f 7.3\:ff09
   (Q11, Q12, Q22) in (theta1, theta2) basis
   -> (Qgg, Qmm, Qgm) in (g, m) basis
   ============================================================ *)
TransformQFIM[Q11_, Q12_, Q22_] := {
  "Qgg" -> Q11 + Q22 + 2 Q12,
  "Qmm" -> (Q11 + Q22 - 2 Q12) / 4,
  "Qgm" -> (Q11 - Q22) / 2
}

(* ============================================================
   S9: \:626b\:63cf m = theta1 - theta2\:ff0c\:56fa\:5b9a g = (theta1+theta2)/2
   \:8fd4\:56de\:8868\:ff1a{m, J11, J12, J22, Jmm, Jgg}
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
       (* Jmm = (Q11+Q22-2 Q12)/4 *)
       (Q11 + Q22 - 2 Q12) / 4,
       (* Jgg = Q11+Q22+2 Q12 *)
       Q11 + Q22 + 2 Q12}
    ],
    {mv, mList}
  ]

(* ============================================================
   S10: \:4e00\:81f4\:6027\:68c0\:9a8c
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

    (* \:68c0\:9a8c 1\:ff1ar = 0 \:65f6 phi_ss = 0 *)
    rvec0  = ConstantArray[0., M2];
    phiSS  = ComputePhiSS[Xmat, sigmat, rvec0];
    phiTest = ComputePhi[Xmat, sigmat, rvec0, 5.0];
    Print["[1] r=0 \:65f6 |phi_ss|_inf = ", Max[Abs[phiSS]] // N,
          "\:ff08\:671f\:671b\:ff1a\[TildeTilde] 0\:ff09"];
    Print["[1] r=0 \:65f6 |phi(t=5)|_inf = ", Max[Abs[phiTest]] // N,
          "\:ff08\:671f\:671b\:ff1a\[TildeTilde] 0\:ff09"];

    (* \:68c0\:9a8c 2\:ff1aG(s=0) \:7684\:5b9e\:90e8 = I/2 *)
    Gtest = ComputeGreen[Xmat, sigmat, 0.0];
    Print["2 |Re[G(0)] - I/2|_F = ",
          Norm[Re[Gtest] - IdentityMatrix[M2]/2, "Frobenius"] // N,
          "\:ff08\:671f\:671b\:ff1a\[TildeTilde] 0\:ff09"];
    Print["2 |Im[G(0)] - sigma/2|_F = ",
          Norm[Im[Gtest] - sigmat/2, "Frobenius"] // N,
          "\:ff08\:671f\:671b\:ff1a\[TildeTilde] 0\:ff09"];

    (* \:68c0\:9a8c 3\:ff1a[K1, sigma] = 0\:ff08\:6570\:5b88\:6052\:ff0c\:88ab\:52a8\:4e8c\:6b21\:578b\:ff09 *)
    Print["3 |[K1, sigma]|_F = ",
          Norm[K1 . sigmat - sigmat . K1, "Frobenius"] // N,
          "\:ff08\:671f\:671b\:ff1a\[TildeTilde] 0\:ff09"];
    Print["3 |[K2, sigma]|_F = ",
          Norm[K2 . sigmat - sigmat . K2, "Frobenius"] // N,
          "\:ff08\:671f\:671b\:ff1a\[TildeTilde] 0\:ff09"];

    (* \:68c0\:9a8c 4\:ff1aX \:6240\:6709\:672c\:5f81\:503c\:5b9e\:90e8 < 0\:ff08\:7cfb\:7edf\:7a33\:5b9a\:ff09 *)
    Module[{evals = Eigenvalues[Xmat + 0. I]},
      Print["4 X \:672c\:5f81\:503c\:5b9e\:90e8\:6700\:5927\:503c = ", Max[Re[evals]] // N,
            "\:ff08\:671f\:671b\:ff1a< 0\:ff09"]
    ];

    (* \:68c0\:9a8c 5\:ff1aK1 + K2 = H\:ff08\:54c8\:5bc6\:987f\:91cf\:7ebf\:6027\:6027\:ff09 *)
    Print["5 |K1+K2 - H(t1=1,t2=1)|_F = ",
          Norm[K1 + K2 - MakeH[nCell, 1., 1.], "Frobenius"] // N,
          "\:ff08\:671f\:671b\:ff1a= 0\:ff09"];

    Print["=== \:4e00\:81f4\:6027\:68c0\:9a8c\:7ed3\:675f ==="];
  ]

(* ============================================================
   S11: \:4e3b\:8fd0\:884c\:5165\:53e3
   ============================================================ *)

Print["========================================"];
Print["SSH \:8fde\:7eed\:6d4b\:91cf QFIM \:6570\:503c\:8ba1\:7b97"];
Print["\:53c2\:6570\:ff1aN=", $N, ", theta1=", $theta1, ", theta2=", $theta2,
      ", gamma=", $gamma, ", r0=", $r0];
Print["========================================\n"];

(* --- \:4e00\:81f4\:6027\:68c0\:9a8c --- *)
RunConsistencyChecks[$N, $theta1, $theta2, $gamma, $r0]

(* --- \:7a33\:6001 QFI rate --- *)
Print["\n--- \:7a33\:6001 QFI Rate\:ff08resolvent \:516c\:5f0f\:ff0c\:5f0f 5.11\:ff09---"];
Module[{rateRes = ComputeQFIRate[$N, $theta1, $theta2, $gamma, $r0],
        Q11, Q12, Q22},
  Q11 = rateRes[[2, 1]]; Q12 = rateRes[[2, 2]]; Q22 = rateRes[[2, 3]];
  Print["J11 = ", Q11 // N, "  J12 = ", Q12 // N, "  J22 = ", Q22 // N];
  Print["\:53c2\:6570\:53d8\:6362\:5230 (g,m)\:ff1a"];
  Print[TransformQFIM[Q11, Q12, Q22]]
]

(* --- \:6709\:9650\:65f6\:95f4 QFIM\:ff08\:8f83\:6162\:ff0c\:53ef\:9009\:62e9\:8f83\:5c0f\:7684 Nt \:505a\:5feb\:901f\:68c0\:9a8c\:ff09--- *)
Print["\n--- \:6709\:9650\:65f6\:95f4 QFIM\:ff08tMax=", $tMax, ", Nt=", $Nt, "\:ff09---"];
Module[{qfimRes = ComputeQFIM[$N, $theta1, $theta2, $gamma, $r0, $tMax, $Nt],
        Q11, Q12, Q22},
  Q11 = qfimRes[[2, 1]]; Q12 = qfimRes[[2, 2]]; Q22 = qfimRes[[2, 3]];
  Print["Q11 = ", Q11, "  Q12 = ", Q12, "  Q22 = ", Q22];
  Print["\:53c2\:6570\:53d8\:6362\:5230 (g,m)\:ff1a"];
  Print[TransformQFIM[Q11, Q12, Q22]];

  (* QFI rate \:5bf9\:6bd4\:ff1aJ = Q/t *)
  Print["\n\:6709\:9650\:65f6\:95f4\:4f30\:8ba1\:7684 rate Q_ab/t\:ff1a"];
  Print["J11 ~ ", Q11 / $tMax, "  J12 ~ ", Q12 / $tMax,
        "  J22 ~ ", Q22 / $tMax]
]

(* --- \:626b\:63cf m \:7684 QFI rate --- *)
Print["\n--- \:626b\:63cf m = theta1-theta2\:ff08\:56fa\:5b9a g=", ($theta1+$theta2)/2, "\:ff09---"];
Module[{ g = ($theta1 + $theta2) / 2,
    mList = Range[-0.5, 0.5, 0.05],
    scanData, JmmData, JggData},
  Print["\:8ba1\:7b97 m \:626b\:63cf\:4e2d...\:ff08\:5171 ", Length[mList], " \:4e2a\:70b9\:ff09"];
  scanData = ScanQFIRateVsMass[$N, g, $gamma, $r0, mList];

  (* \:8f93\:51fa\:8868\:683c *)
  Print["m \:626b\:63cf\:7ed3\:679c\:ff08\:5217\:ff1am, J11, J12, J22, Jmm, Jgg\:ff09\:ff1a"];
  Print[TableForm[scanData,
    TableHeadings -> {None, {"m", "J11", "J12", "J22", "Jmm", "Jgg"}}]];

  (* Jmm vs m \:56fe *)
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
]
