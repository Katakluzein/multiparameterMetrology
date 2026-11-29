(* ::Package:: *)

(* ============================================================
   SSH_continuous_measurement_trajectory_FI.wl

   玻色 SSH 链在全站点均匀损耗/连续零差测量下的
   随机轨迹、经典 Fisher 信息和 Global QFI 对比程序。

      L_l = Sqrt[gamma] c_l,  l = 1,...,M.

   随机测量噪声使用 Mathematica 原生随机过程生成：

      RandomFunction[WienerProcess[], ...]

   程序先推进条件高斯态的一阶矩 phi_c 和协方差 Gamma_c，
   再把同一条测量记录放到候选参数下重放滤波器，得到轨迹
   概率密度和经典 Fisher 信息。

   参数和相空间变量顺序沿用 SSH_QFI_full_v7.wl：
      nCell = 原胞数
      M     = 2 nCell 个玻色模式
      phi   = (x_a1,x_b1,...,x_aN,x_bN,p_a1,p_b1,...,p_aN,p_bN)^T
   ============================================================ *)


(* ============================================================
   S0. 全局默认参数

   这一段只放默认数值。实际研究时建议在 Notebook 中先设置
   $SSHCMRunDemo=False，然后 Get 本文件，再显式调用后面的函数。
   ============================================================ *)

$N      = 4;        (* 原胞数 *)
$theta1 = 1.0;      (* 胞内跃迁强度，待估参数之一 *)
$theta2 = 0.8;      (* 胞间跃迁强度，待估参数之一 *)
$gamma  = 0.1;      (* 全站点均匀损耗率，也是输出测量通道强度 *)
$SSHBoundaryCondition = "OBC";  (* 可设为 "OBC" 或 "PBC" *)
$eta    = 1.0;      (* 零差探测效率；默认所有通道相同 *)
$phase  = 0.0;      (* 零差相位；0 表示读取输出场 x 象限 *)
$r0     = 0.5;      (* 交错相干驱动幅度，参考 SSH_QFI_full_v7.wl *)

(* 随机轨迹模拟比解析 QFI 积分更依赖时间步长。先用小规模测试，
   确认结果稳定后再增大 tMax、Nt 和轨迹数。 *)
$tMaxTrajectory = 20.0;
$NtTrajectory   = 400;
$nTrajFI        = 32;
$deltaTheta     = 10^-3;
$randomSeed     = 20260602;


(* ============================================================
   S1. SSH 哈密顿量和漂移矩阵

   本模块只负责构造确定性线性系统：
      H_x(theta1,theta2)       SSH 跃迁矩阵
      H = diag(H_x,H_x)        二次型哈密顿量矩阵
      X = sigma.H - gamma I/2  损耗后的相空间漂移矩阵
      r                        相干驱动向量

   注意：这里的 X 已经包含均匀真空损耗 -gamma/2。
   ============================================================ *)

ClearAll[
  MakeSigma, MakeHx, MakeH, MakeX, MakeK1, MakeK2, MakeKm, MakeKg,
  MakeDriveR
];

MakeSigma[dim_Integer] :=
  ArrayFlatten[{
    {ConstantArray[0., {dim, dim}], IdentityMatrix[dim]},
    {-IdentityMatrix[dim], ConstantArray[0., {dim, dim}]}
  }] // N

MakeHx[nCell_Integer, t1_?NumericQ, t2_?NumericQ] :=
  Module[{m = 2 nCell, hx, bc},
    hx = ConstantArray[0., {m, m}];
    Do[
      hx[[2 j - 1, 2 j]] = t1;
      hx[[2 j, 2 j - 1]] = t1,
      {j, 1, nCell}
    ];
    Do[
      hx[[2 j, 2 j + 1]] = t2;
      hx[[2 j + 1, 2 j]] = t2,
      {j, 1, nCell - 1}
    ];
    bc = ToUpperCase[ToString[$SSHBoundaryCondition]];
    If[StringMatchQ[bc, "PBC" | "PERIODIC"],
      hx[[m, 1]] = t2;
      hx[[1, m]] = t2;
    ];
    hx
  ]

MakeH[nCell_Integer, t1_?NumericQ, t2_?NumericQ] :=
  Module[{hx = MakeHx[nCell, t1, t2], m = 2 nCell},
    ArrayFlatten[{
      {hx, ConstantArray[0., {m, m}]},
      {ConstantArray[0., {m, m}], hx}
    }]
  ]

MakeX[nCell_Integer, t1_?NumericQ, t2_?NumericQ, gam_?NumericQ] :=
  Module[{m2 = 4 nCell, sig = MakeSigma[2 nCell], hmat},
    hmat = MakeH[nCell, t1, t2];
    sig . hmat - (gam/2) IdentityMatrix[m2]
  ]

MakeK1[nCell_Integer] := MakeH[nCell, 1., 0.]
MakeK2[nCell_Integer] := MakeH[nCell, 0., 1.]
MakeKm[nCell_Integer] := (MakeK1[nCell] - MakeK2[nCell])/2
MakeKg[nCell_Integer] := MakeK1[nCell] + MakeK2[nCell]

MakeDriveR[nCell_Integer, r0_?NumericQ] :=
  Module[{m = 2 nCell, xPart, pPart},
    xPart = Table[
      If[OddQ[k], r0 (-1)^((k + 1)/2), r0 (-1)^(k/2)],
      {k, 1, m}
    ];
    pPart = ConstantArray[0., m];
    Join[xPart, pPart]
  ]


(* ============================================================
   S2. 连续测量通道

   对每个模式采用
      L_l = Sqrt[gamma] c_l
   的损耗/输出通道，并对输出场做零差探测。为了把复跳跃算符
   写成实相空间滤波方程，这里预先构造每个通道的实向量 a_l,b_l：

      L_l Exp[-i phase_l] = a_l.phi + i b_l.phi.

   后续测量平均值和 Kalman 增益都只依赖这些 a_l,b_l。
   ============================================================ *)

ClearAll[ToChannelList, MakeHomodyneVectors, BuildSSHMeasurementModel];

ToChannelList[value_, m_Integer, default_?NumericQ] :=
  Which[
    value === Automatic, ConstantArray[N[default], m],
    NumericQ[value], ConstantArray[N[value], m],
    ListQ[value] && Length[value] == m, N[value],
    True,
      Print["Bad channel option; using default value ", default];
      ConstantArray[N[default], m]
  ]

MakeHomodyneVectors[nCell_Integer, gam_?NumericQ, phaseList_List] :=
  Module[{m = 2 nCell, m2 = 4 nCell},
    Table[
      Module[{ex = UnitVector[m2, ell],
              ep = UnitVector[m2, m + ell],
              ph = phaseList[[ell]]},
        {
          Sqrt[gam/2] (Cos[ph] ex + Sin[ph] ep),
          Sqrt[gam/2] (Cos[ph] ep - Sin[ph] ex)
        }
      ],
      {ell, 1, m}
    ]
  ]

BuildSSHMeasurementModel[
    nCell_Integer,
    t1_?NumericQ, t2_?NumericQ,
    gam_?NumericQ, r0_?NumericQ,
    etaSpec_:Automatic, phaseSpec_:Automatic] :=
  Module[{m = 2 nCell, m2 = 4 nCell, sig, xmat, ymat, rvec,
          etaList, phaseList, abPairs, aList, bList},
    sig       = MakeSigma[m];
    xmat      = MakeX[nCell, t1, t2, gam];
    ymat      = (gam/2) IdentityMatrix[m2];
    rvec      = MakeDriveR[nCell, r0];
    etaList   = ToChannelList[etaSpec, m, 1.0];
    phaseList = ToChannelList[phaseSpec, m, 0.0];
    abPairs   = MakeHomodyneVectors[nCell, gam, phaseList];
    aList     = abPairs[[All, 1]];
    bList     = abPairs[[All, 2]];
    <|
      "N" -> nCell, "M" -> m, "M2" -> m2,
      "Theta1" -> t1, "Theta2" -> t2,
      "GammaRate" -> gam, "R0" -> r0,
      "Sigma" -> sig, "X" -> xmat, "Y" -> ymat, "DriveR" -> rvec,
      "EtaList" -> etaList, "PhaseList" -> phaseList,
      "AList" -> aList, "BList" -> bList
    |>
  ]


(* ============================================================
   S3. 条件高斯滤波方程

   对每个零差通道 l：
      dY_l = h_l dt + dW_l,
      h_l = 2 Sqrt[eta_l] a_l.phi_c.

   Kalman 增益：
      K_l = Sqrt[eta_l] (2 Gamma_c.a_l - sigma.b_l).

   条件均值的 Euler-Maruyama 更新：
      d phi_c = (X phi_c + sigma r) dt + K dW.

   条件协方差的 Riccati 方程：
      d Gamma_c/dt = X Gamma_c + Gamma_c X^T + Y - K K^T.

   在均匀真空损耗、真空初态和 phase=0 的基准设定下，
   Gamma_c=I/2 是一个重要一致性检查。
   ============================================================ *)

ClearAll[
  HomodyneDrift, GainMatrix, CovarianceRHS, SymmetrizeMatrix,
  VacuumCovariance
];

VacuumCovariance[m2_Integer] := 0.5 IdentityMatrix[m2]

HomodyneDrift[phi_List, aList_List, etaList_List] :=
  Table[
    2 Sqrt[etaList[[ell]]] (aList[[ell]] . phi),
    {ell, 1, Length[aList]}
  ] // N

GainMatrix[gammaCov_?MatrixQ, sig_?MatrixQ,
           aList_List, bList_List, etaList_List] :=
  Transpose[
    Table[
      Sqrt[etaList[[ell]]] (2 gammaCov . aList[[ell]] - sig . bList[[ell]]),
      {ell, 1, Length[aList]}
    ]
  ] // N

CovarianceRHS[gammaCov_?MatrixQ, model_Association] :=
  Module[{xmat = model["X"], ymat = model["Y"], kmat},
    kmat = GainMatrix[
      gammaCov, model["Sigma"],
      model["AList"], model["BList"], model["EtaList"]
    ];
    xmat . gammaCov + gammaCov . Transpose[xmat] + ymat - kmat . Transpose[kmat]
  ] // N

SymmetrizeMatrix[mat_?MatrixQ] := Chop[(mat + Transpose[mat])/2] // N


(* ============================================================
   S4. Mathematica 原生 Wiener 随机过程

   RandomFunction[WienerProcess[], {0,nStep,1}] 先在单位时间格点上
   生成 Wiener 过程，再把增量乘以 Sqrt[dt]。这样既使用了
   Mathematica 原生随机过程，也避免浮点时间端点造成的取值问题。
   ============================================================ *)

ClearAll[SampleWienerIncrements, TimeGrid];

TimeGrid[tMax_?NumericQ, nStep_Integer] := N[Subdivide[0., tMax, nStep]]

SampleWienerIncrements[
    nChannels_Integer, tMax_?NumericQ, nStep_Integer,
    seed_:Automatic] :=
  Module[{dt = N[tMax/nStep], paths, values},
    BlockRandom[
      If[seed =!= Automatic, SeedRandom[seed]];
      paths = Table[
        RandomFunction[WienerProcess[], {0, nStep, 1}],
        {nChannels}
      ];
      values = (Flatten[#["Values"]] & /@ paths);
      Sqrt[dt] Transpose[Differences /@ values]
    ]
  ]

SplitWienerIncrement[dWVec_List, nSub_Integer?Positive] :=
  Module[{m = Length[dWVec], pieces},
    If[nSub == 1, Return[{dWVec}]];
    pieces = RandomVariate[
      MultinormalDistribution[
        ConstantArray[0., m],
        (1./nSub) IdentityMatrix[m]
      ],
      nSub - 1
    ];
    Join[pieces, {dWVec - Total[pieces]}]
  ]


(* ============================================================
   S5. 真实参数下的一条物理测量轨迹

   输入真实参数 theta1,theta2 后，本函数生成：
      dW              真实 Wiener 噪声
      dY              测量记录增量
      MeanPath        条件均值 phi_c(t)
      CovariancePath  条件协方差 Gamma_c(t)
      VariancePath    协方差矩阵对角元，即各象限方差

   注意 dY 是之后计算似然和经典 FI 时要固定重放的记录。
   ============================================================ *)

ClearAll[SimulateSSHMeasurementTrajectory];

Options[SimulateSSHMeasurementTrajectory] = {
  "Eta" -> Automatic,
  "Phase" -> Automatic,
  "Seed" -> Automatic,
  "InitialMean" -> Automatic,
  "InitialCovariance" -> Automatic,
  "Substeps" -> Automatic
};

SimulateSSHMeasurementTrajectory[
    nCell_Integer,
    t1_?NumericQ, t2_?NumericQ,
    gam_?NumericQ, r0_?NumericQ,
    tMax_?NumericQ, nStep_Integer,
    OptionsPattern[]] :=
  Module[{model, m, m2, dt, times, dW, dY, dYSub,
          phi, gammaCov, phiPath, gammaPath, varPath, hPath,
          nSub, dtSub, nInternal, k, j, h, kmat, dWInternal,
          dySub, blockDY, blockDW, blockH, subIdx},

    model = BuildSSHMeasurementModel[
      nCell, t1, t2, gam, r0,
      OptionValue["Eta"], OptionValue["Phase"]
    ];
    m     = model["M"];
    m2    = model["M2"];
    dt    = N[tMax/nStep];
    nSub  = Replace[OptionValue["Substeps"], Automatic :> Max[1, Ceiling[dt/0.25]]];
    dtSub = dt/nSub;
    nInternal = nStep nSub;
    times = TimeGrid[tMax, nStep];

    phi = If[OptionValue["InitialMean"] === Automatic,
      ConstantArray[0., m2],
      N[OptionValue["InitialMean"]]
    ];
    gammaCov = If[OptionValue["InitialCovariance"] === Automatic,
      VacuumCovariance[m2],
      N[OptionValue["InitialCovariance"]]
    ];

    dWInternal = SampleWienerIncrements[m, tMax, nInternal, OptionValue["Seed"]];
    dYSub      = ConstantArray[0., {nInternal, m}];
    dW        = ConstantArray[0., {nStep, m}];
    dY        = ConstantArray[0., {nStep, m}];
    hPath     = ConstantArray[0., {nStep, m}];
    phiPath   = ConstantArray[0., {nStep + 1, m2}];
    gammaPath = ConstantArray[0., {nStep + 1, m2, m2}];
    varPath   = ConstantArray[0., {nStep + 1, m2}];

    phiPath[[1]]   = phi;
    gammaPath[[1]] = gammaCov;
    varPath[[1]]   = Diagonal[gammaCov];

    Do[
      blockDY = ConstantArray[0., m];
      blockDW = ConstantArray[0., m];
      blockH  = ConstantArray[0., m];
      Do[
        j = (k - 1) nSub + subIdx;
        h = HomodyneDrift[phi, model["AList"], model["EtaList"]];
        kmat = GainMatrix[
          gammaCov, model["Sigma"],
          model["AList"], model["BList"], model["EtaList"]
        ];
        dySub = h dtSub + dWInternal[[j]];
        dYSub[[j]] = dySub;
        blockDY += dySub;
        blockDW += dWInternal[[j]];
        blockH += h;
        phi = phi
          + (model["X"] . phi + model["Sigma"] . model["DriveR"]) dtSub
          + kmat . dWInternal[[j]];
        gammaCov = SymmetrizeMatrix[
          gammaCov + dtSub CovarianceRHS[gammaCov, model]
        ],
        {subIdx, 1, nSub}
      ];
      dY[[k]] = blockDY;
      dW[[k]] = blockDW;
      hPath[[k]] = blockH/nSub;

      phiPath[[k + 1]]   = phi;
      gammaPath[[k + 1]] = gammaCov;
      varPath[[k + 1]]   = Diagonal[gammaCov],

      {k, 1, nStep}
    ];

    <|
      "Parameters" -> <|
        "N" -> nCell, "Theta1" -> t1, "Theta2" -> t2,
        "GammaRate" -> gam, "R0" -> r0,
        "EtaList" -> model["EtaList"],
        "PhaseList" -> model["PhaseList"],
        "TMax" -> tMax, "NStep" -> nStep, "DT" -> dt,
        "Substeps" -> nSub,
        "InternalNStep" -> nInternal,
        "InternalDT" -> dtSub
      |>,
      "Model" -> model,
      "Times" -> times,
      "dYSub" -> dYSub,
      "dW" -> dW,
      "dY" -> dY,
      "SignalPath" -> hPath,
      "MeanPath" -> phiPath,
      "CovariancePath" -> gammaPath,
      "VariancePath" -> varPath,
      "InitialMean" -> phiPath[[1]],
      "InitialCovariance" -> gammaPath[[1]],
      "FinalMean" -> phiPath[[-1]],
      "FinalCovariance" -> gammaPath[[-1]]
    |>
  ]


(* ============================================================
   S6. 重放滤波器和轨迹概率密度

   连续时间里一条精确函数轨迹的概率为零。这里计算的是：
      1. 离散增量 dY_k 的 Gaussian likelihood density；
      2. 或者相对于参考 Wiener 测度的 log Radon-Nikodym 密度。

   经典 FI 的 score 使用 log Radon-Nikodym 密度求导，因为它去掉了
   与参数无关的 Gaussian 归一化常数，数值上更稳定。
   ============================================================ *)

ClearAll[ReplayFilterLikelihood, TrajectoryProbabilityDensity];

Options[ReplayFilterLikelihood] = {
  "InitialMean" -> Automatic,
  "InitialCovariance" -> Automatic
};

ReplayFilterLikelihood[
    record_Association,
    t1Candidate_?NumericQ, t2Candidate_?NumericQ,
    OptionsPattern[]] :=
  Module[{par = record["Parameters"], nCell, gam, r0, etaList, phaseList,
           tMax, nStep, dt, dYSub, model, m, m2, phi, gammaCov,
           logL = 0., logRN = 0., nSub, dtSub, j, h, resid, kmat},

    nCell    = par["N"];
    gam      = par["GammaRate"];
    r0       = par["R0"];
    etaList  = par["EtaList"];
    phaseList = par["PhaseList"];
    tMax     = par["TMax"];
    nStep    = par["NStep"];
    dt       = par["DT"];
    nSub     = Lookup[par, "Substeps", Max[1, Ceiling[dt/0.25]]];
    dtSub    = dt/nSub;
    dYSub    = Lookup[record, "dYSub", $Failed];
    If[dYSub === $Failed, Return[$Failed]];

    model = BuildSSHMeasurementModel[
      nCell, t1Candidate, t2Candidate, gam, r0, etaList, phaseList
    ];
    m  = model["M"];
    m2 = model["M2"];

    phi = If[OptionValue["InitialMean"] === Automatic,
      record["InitialMean"],
      N[OptionValue["InitialMean"]]
    ];
    gammaCov = If[OptionValue["InitialCovariance"] === Automatic,
      record["InitialCovariance"],
      N[OptionValue["InitialCovariance"]]
    ];

    Do[
      h = HomodyneDrift[phi, model["AList"], model["EtaList"]];
      resid = dYSub[[j]] - h dtSub;

      logL += -m/2 Log[2 Pi dtSub] - (resid . resid)/(2 dtSub);
      logRN += h . dYSub[[j]] - (h . h) dtSub/2;
      kmat = GainMatrix[
        gammaCov, model["Sigma"],
        model["AList"], model["BList"], model["EtaList"]
      ];
      phi = phi
        + (model["X"] . phi + model["Sigma"] . model["DriveR"]) dtSub
        + kmat . resid;
      gammaCov = SymmetrizeMatrix[
        gammaCov + dtSub CovarianceRHS[gammaCov, model]
      ],

      {j, 1, Length[dYSub]}
    ];

    <|
      "Theta1" -> t1Candidate,
      "Theta2" -> t2Candidate,
      "LogLikelihood" -> N[logL],
      "LikelihoodDensity" -> Exp[N[logL]],
      "LogRadonNikodym" -> N[logRN],
      "FinalMean" -> phi,
      "FinalCovariance" -> gammaCov
    |>
  ]

TrajectoryProbabilityDensity[
    record_Association,
    t1Candidate_?NumericQ, t2Candidate_?NumericQ] :=
  ReplayFilterLikelihood[record, t1Candidate, t2Candidate]["LikelihoodDensity"]


(* ============================================================
   S7. 有限差分 score 和经典 Fisher 信息

   当前版本对概率分布的参数求导方法是：

      score_i[Y] = partial_{theta_i} log p_theta[Y]
                 ≈ (ell(theta_i+delta)-ell(theta_i-delta))/(2 delta)

   其中 ell 使用 log Radon-Nikodym 密度，差分是二阶精度中心差分。
   这不是解析灵敏度方程。数值精度主要由 delta、dt 和 Monte Carlo
   轨迹数共同决定；脚本后面提供 ScoreDeltaConvergence 用来检查
   delta 是否落在稳定区间。
   ============================================================ *)

ClearAll[
  FiniteDifferenceScore, ReplayFilterLogRNPrefixCurve,
  FiniteDifferenceScoreCurve, ScoreDeltaConvergence,
  EstimateClassicalFisher, EstimateClassicalFICurve,
  EnsureKernelCount, AdaptiveKernelCount,
  UseDeterministicClassicalFIQ, ExactMeanPath, ExactDriftPath,
  EstimateClassicalFICurveDeterministic, EstimateClassicalFisherDeterministic
];

(* 经典 FI 的 Monte Carlo 会在同一参数下重复跑很多条轨迹。
   这里提供一个按系统尺寸自适应的 kernel 数控制：
   N=32 时默认开 4 个 kernel，更大尺寸进一步减少，避免内存过快膨胀。 *)
AdaptiveKernelCount[nCell_Integer] :=
  Which[
    nCell <= 18, 4,
    nCell <= 32, 4,
    nCell <= 45, 2,
    True, 1
  ]

EnsureKernelCount[target_Integer?Positive] :=
  Module[{current = Quiet @ Check[$KernelCount, 0]},
    If[current < target,
      Quiet @ Check[LaunchKernels[target - current], Null]
    ];
    Quiet @ Check[CloseKernels[Drop[Kernels[], target]], Null];
    Quiet @ Check[$KernelCount, target]
  ]

(* 在当前全站点均匀损耗 + phase=0 的测量方案下，
   真空协方差是精确固定点，Kalman 增益也精确为零。
   这时测量记录是“确定性漂移 + Wiener 噪声”的 Gaussian 过程，
   经典 FI 可以直接由漂移灵敏度积分得到，不必做长时间 Monte Carlo replay。 *)
UseDeterministicClassicalFIQ[
    nCell_Integer,
    t1_?NumericQ, t2_?NumericQ,
    gam_?NumericQ, r0_?NumericQ,
    etaSpec_, phaseSpec_, initCov_] :=
  Module[{model, cov, rhs, gain},
    model = BuildSSHMeasurementModel[nCell, t1, t2, gam, r0, etaSpec, phaseSpec];
    cov = If[initCov === Automatic,
      VacuumCovariance[model["M2"]],
      N[initCov]
    ];
    rhs = CovarianceRHS[cov, model];
    gain = GainMatrix[
      cov, model["Sigma"],
      model["AList"], model["BList"], model["EtaList"]
    ];
    Max[Abs[Flatten[rhs]]] < 10^-12 &&
    Max[Abs[Flatten[gain]]] < 10^-12
  ]

ExactMeanPath[model_Association, tMax_?NumericQ, nStep_Integer,
    initMean_:Automatic] :=
  Module[{m2 = model["M2"], xmat = model["X"], source, dt,
          prop, offset, phi, path},
    dt = N[tMax/nStep];
    source = model["Sigma"] . model["DriveR"];
    prop = MatrixExp[xmat dt];
    offset = N @ LinearSolve[xmat, (prop - IdentityMatrix[m2]) . source];
    phi = If[initMean === Automatic, ConstantArray[0., m2], N[initMean]];
    path = ConstantArray[0., {nStep + 1, m2}];
    path[[1]] = phi;
    Do[
      phi = prop . phi + offset;
      path[[k + 1]] = phi,
      {k, 1, nStep}
    ];
    path
  ]

ExactDriftPath[model_Association, tMax_?NumericQ, nStep_Integer,
    initMean_:Automatic] :=
  Module[{times, phiPath, driftPath},
    times = TimeGrid[tMax, nStep];
    phiPath = ExactMeanPath[model, tMax, nStep, initMean];
    driftPath = Table[
      HomodyneDrift[phiPath[[k]], model["AList"], model["EtaList"]],
      {k, 1, Length[phiPath]}
    ];
    <|"Times" -> times, "MeanPath" -> phiPath, "DriftPath" -> driftPath|>
  ]

EstimateClassicalFICurveDeterministic[
    nTraj_Integer,
    nCell_Integer,
    t1_?NumericQ, t2_?NumericQ,
    gam_?NumericQ, r0_?NumericQ,
    tMax_?NumericQ, nStep_Integer,
    opts:OptionsPattern[]] :=
  Module[{delta = OptionValue[EstimateClassicalFICurve, {opts}, "DeltaTheta"],
          etaSpec = OptionValue[EstimateClassicalFICurve, {opts}, "Eta"],
          phaseSpec = OptionValue[EstimateClassicalFICurve, {opts}, "Phase"],
          initMean = OptionValue[EstimateClassicalFICurve, {opts}, "InitialMean"],
          times, dt, d1p, d1m, d2p, d2m, dh1, dh2, fimCurve,
          zScoreCurve, zBiasCurve, acc11 = 0., acc12 = 0., acc22 = 0., k},

    d1p = ExactDriftPath[
      BuildSSHMeasurementModel[nCell, t1 + delta, t2, gam, r0, etaSpec, phaseSpec],
      tMax, nStep, initMean
    ];
    d1m = ExactDriftPath[
      BuildSSHMeasurementModel[nCell, t1 - delta, t2, gam, r0, etaSpec, phaseSpec],
      tMax, nStep, initMean
    ];
    d2p = ExactDriftPath[
      BuildSSHMeasurementModel[nCell, t1, t2 + delta, gam, r0, etaSpec, phaseSpec],
      tMax, nStep, initMean
    ];
    d2m = ExactDriftPath[
      BuildSSHMeasurementModel[nCell, t1, t2 - delta, gam, r0, etaSpec, phaseSpec],
      tMax, nStep, initMean
    ];

    times = d1p["Times"];
    dt = N[tMax/nStep];
    dh1 = (d1p["DriftPath"] - d1m["DriftPath"])/(2 delta);
    dh2 = (d2p["DriftPath"] - d2m["DriftPath"])/(2 delta);

    fimCurve = ConstantArray[0., {Length[times], 4}];
    fimCurve[[1]] = {times[[1]], 0., 0., 0.};
    Do[
      acc11 += dt (dh1[[k]] . dh1[[k]] + dh1[[k + 1]] . dh1[[k + 1]])/2;
      acc12 += dt (dh1[[k]] . dh2[[k]] + dh1[[k + 1]] . dh2[[k + 1]])/2;
      acc22 += dt (dh2[[k]] . dh2[[k]] + dh2[[k + 1]] . dh2[[k + 1]])/2;
      fimCurve[[k + 1]] = {times[[k + 1]], acc11, acc12, acc22},
      {k, 1, nStep}
    ];

    zScoreCurve = Transpose[{times, ConstantArray[0., Length[times]], ConstantArray[0., Length[times]]}];
    zBiasCurve = Transpose[{times, ConstantArray[0., Length[times]], ConstantArray[0., Length[times]],
      ConstantArray[0., Length[times]]}];

    <|
      "FisherCurveTheta1Theta2" -> fimCurve,
      "FinalFisherMatrixTheta1Theta2" -> {
        {fimCurve[[-1, 2]], fimCurve[[-1, 3]]},
        {fimCurve[[-1, 3]], fimCurve[[-1, 4]]}
      },
      "MeanScoreCurve" -> zScoreCurve,
      "ScoreBiasCurve" -> zBiasCurve,
      "DeltaTheta" -> delta,
      "NTrajectory" -> nTraj,
      "Method" -> "DeterministicDriftFI"
    |>
  ]

EstimateClassicalFisherDeterministic[
    nTraj_Integer,
    nCell_Integer,
    t1_?NumericQ, t2_?NumericQ,
    gam_?NumericQ, r0_?NumericQ,
    tMax_?NumericQ, nStep_Integer,
    opts:OptionsPattern[]] :=
  Module[{curveRes, fim},
    curveRes = EstimateClassicalFICurveDeterministic[
      nTraj, nCell, t1, t2, gam, r0, tMax, nStep, opts
    ];
    fim = curveRes["FinalFisherMatrixTheta1Theta2"];
    <|
      "FisherMatrixTheta1Theta2" -> fim,
      "Scores" -> {},
      "CenteredScores" -> {},
      "MeanScore" -> {0., 0.},
      "ScoreCovariance" -> fim,
      "DeltaTheta" -> curveRes["DeltaTheta"],
      "NTrajectory" -> nTraj,
      "Method" -> "DeterministicDriftFI"
    |>
  ]

FiniteDifferenceScore[
    record_Association] :=
  FiniteDifferenceScore[record, $deltaTheta]

FiniteDifferenceScore[
    record_Association,
    delta_?NumericQ] :=
  Module[{par = record["Parameters"], t1, t2, lp, lm, score1, score2},
    t1 = par["Theta1"];
    t2 = par["Theta2"];

    lp = ReplayFilterLikelihood[record, t1 + delta, t2]["LogRadonNikodym"];
    lm = ReplayFilterLikelihood[record, t1 - delta, t2]["LogRadonNikodym"];
    score1 = (lp - lm)/(2 delta);

    lp = ReplayFilterLikelihood[record, t1, t2 + delta]["LogRadonNikodym"];
    lm = ReplayFilterLikelihood[record, t1, t2 - delta]["LogRadonNikodym"];
    score2 = (lp - lm)/(2 delta);

    {score1, score2}
  ]

Options[ReplayFilterLogRNPrefixCurve] = Options[ReplayFilterLikelihood];

ReplayFilterLogRNPrefixCurve[
    record_Association,
    t1Candidate_?NumericQ, t2Candidate_?NumericQ,
    OptionsPattern[]] :=
  Module[{par = record["Parameters"], nCell, gam, r0, etaList, phaseList,
           nStep, dt, dYSub, times, model, phi, gammaCov, logRN = 0.,
           curve, nSub, dtSub, k, subIdx, j, h, resid, kmat},

    nCell    = par["N"];
    gam      = par["GammaRate"];
    r0       = par["R0"];
    etaList  = par["EtaList"];
    phaseList = par["PhaseList"];
    nStep    = par["NStep"];
    dt       = par["DT"];
    nSub     = Lookup[par, "Substeps", Max[1, Ceiling[dt/0.25]]];
    dtSub    = dt/nSub;
    dYSub    = Lookup[record, "dYSub", $Failed];
    If[dYSub === $Failed, Return[$Failed]];
    times    = record["Times"];

    model = BuildSSHMeasurementModel[
      nCell, t1Candidate, t2Candidate, gam, r0, etaList, phaseList
    ];

    phi = If[OptionValue["InitialMean"] === Automatic,
      record["InitialMean"],
      N[OptionValue["InitialMean"]]
    ];
    gammaCov = If[OptionValue["InitialCovariance"] === Automatic,
      record["InitialCovariance"],
      N[OptionValue["InitialCovariance"]]
    ];

    curve = ConstantArray[0., {nStep + 1, 2}];
    curve[[1]] = {times[[1]], 0.};

    Do[
      Do[
        j = (k - 1) nSub + subIdx;
        h = HomodyneDrift[phi, model["AList"], model["EtaList"]];
        logRN += h . dYSub[[j]] - (h . h) dtSub/2;
        resid = dYSub[[j]] - h dtSub;
        kmat = GainMatrix[
          gammaCov, model["Sigma"],
          model["AList"], model["BList"], model["EtaList"]
        ];
        phi = phi
          + (model["X"] . phi + model["Sigma"] . model["DriveR"]) dtSub
          + kmat . resid;
        gammaCov = SymmetrizeMatrix[
          gammaCov + dtSub CovarianceRHS[gammaCov, model]
        ],
        {subIdx, 1, nSub}
      ];
      curve[[k + 1]] = {times[[k + 1]], N[logRN]},

      {k, 1, nStep}
    ];

    curve
  ]

FiniteDifferenceScoreCurve[record_Association] :=
  FiniteDifferenceScoreCurve[record, $deltaTheta]

FiniteDifferenceScoreCurve[
    record_Association,
    delta_?NumericQ] :=
  Module[{par = record["Parameters"], t1, t2,
          lp1, lm1, lp2, lm2, times},
    t1 = par["Theta1"];
    t2 = par["Theta2"];

    lp1 = ReplayFilterLogRNPrefixCurve[record, t1 + delta, t2];
    lm1 = ReplayFilterLogRNPrefixCurve[record, t1 - delta, t2];
    lp2 = ReplayFilterLogRNPrefixCurve[record, t1, t2 + delta];
    lm2 = ReplayFilterLogRNPrefixCurve[record, t1, t2 - delta];

    times = lp1[[All, 1]];
    Transpose[{
      times,
      (lp1[[All, 2]] - lm1[[All, 2]])/(2 delta),
      (lp2[[All, 2]] - lm2[[All, 2]])/(2 delta)
    }]
  ]

ScoreDeltaConvergence[
    record_Association,
    deltaList_List:{3 10^-2, 10^-2, 3 10^-3, 10^-3, 3 10^-4}] :=
  Table[
    Join[{delta}, FiniteDifferenceScore[record, delta]],
    {delta, deltaList}
  ] // N

Options[EstimateClassicalFisher] = Join[
  DeleteCases[Options[SimulateSSHMeasurementTrajectory], "Seed" -> _],
  {
    "DeltaTheta" -> $deltaTheta,
    "Seed" -> $randomSeed,
    "KeepRecords" -> False,
    "KernelCount" -> Automatic,
    "UseCenteredScores" -> True,
    "Method" -> Automatic
  }
];

EstimateClassicalFisher[
    nTraj_Integer,
    nCell_Integer,
    t1_?NumericQ, t2_?NumericQ,
    gam_?NumericQ, r0_?NumericQ,
    tMax_?NumericQ, nStep_Integer,
    opts:OptionsPattern[]] :=
  Module[{delta = OptionValue[EstimateClassicalFisher, {opts}, "DeltaTheta"],
          seed = OptionValue[EstimateClassicalFisher, {opts}, "Seed"],
          keep = OptionValue[EstimateClassicalFisher, {opts}, "KeepRecords"],
          kernelCount = OptionValue[EstimateClassicalFisher, {opts}, "KernelCount"],
          useCentered = TrueQ[OptionValue[EstimateClassicalFisher, {opts}, "UseCenteredScores"]],
          method = OptionValue[EstimateClassicalFisher, {opts}, "Method"],
          trajOpts, seeds, records, scores, centeredScores, outerScores, fim, assocRules},

    If[method === "DeterministicDriftFI",
      Return @ EstimateClassicalFisherDeterministic[
        nTraj, nCell, t1, t2, gam, r0, tMax, nStep, opts
      ]
    ];

    If[method =!= "TrajectoryReplayFI" && UseDeterministicClassicalFIQ[
         nCell, t1, t2, gam, r0,
         OptionValue[EstimateClassicalFisher, {opts}, "Eta"],
         OptionValue[EstimateClassicalFisher, {opts}, "Phase"],
         OptionValue[EstimateClassicalFisher, {opts}, "InitialCovariance"]
       ],
      Return @ EstimateClassicalFisherDeterministic[
        nTraj, nCell, t1, t2, gam, r0, tMax, nStep, opts
      ]
    ];

    trajOpts = DeleteCases[
      FilterRules[{opts}, Options[SimulateSSHMeasurementTrajectory]],
      "Seed" -> _
    ];

    BlockRandom[
      If[seed =!= Automatic, SeedRandom[seed]];
      seeds = RandomInteger[2^31 - 1, nTraj];
    ];

    If[kernelCount === Automatic,
      kernelCount = AdaptiveKernelCount[nCell]
    ];
    EnsureKernelCount[Max[1, kernelCount]];
    DistributeDefinitions[
      SimulateSSHMeasurementTrajectory, FiniteDifferenceScore,
      BuildSSHMeasurementModel, MakeSigma, MakeHx, MakeH, MakeX,
      MakeK1, MakeK2, MakeKm, MakeKg, MakeDriveR, ToChannelList,
      MakeHomodyneVectors, HomodyneDrift, GainMatrix, CovarianceRHS,
      SymmetrizeMatrix, VacuumCovariance, SampleWienerIncrements,
      SplitWienerIncrement,
      TimeGrid, ReplayFilterLikelihood, $deltaTheta
    ];

    records = ParallelTable[
      SimulateSSHMeasurementTrajectory[
        nCell, t1, t2, gam, r0, tMax, nStep,
        Sequence @@ trajOpts,
        "Seed" -> seeds[[i]]
      ],
      {i, 1, nTraj}
    ];

    scores = ParallelTable[
      FiniteDifferenceScore[records[[i]], delta],
      {i, 1, nTraj}
    ];
    centeredScores = If[useCentered, (# - Mean[scores]) & /@ scores, scores];
    outerScores = Outer[Times, #, #] & /@ centeredScores;
    fim = Total[outerScores]/nTraj;

    assocRules = {
      "FisherMatrixTheta1Theta2" -> fim,
      "Scores" -> scores,
      "CenteredScores" -> centeredScores,
      "MeanScore" -> Mean[scores],
      "ScoreCovariance" -> If[nTraj >= 2, Covariance[scores], ConstantArray[0., {2, 2}]],
      "DeltaTheta" -> delta,
      "NTrajectory" -> nTraj,
      "KernelCount" -> kernelCount,
      "UseCenteredScores" -> useCentered,
      "Method" -> "TrajectoryReplayFI"
    };

    If[TrueQ[keep], assocRules = Join[assocRules, {"Records" -> records}]];
    Association[assocRules]
  ]

Options[EstimateClassicalFICurve] = Options[EstimateClassicalFisher];

EstimateClassicalFICurve[
    nTraj_Integer,
    nCell_Integer,
    t1_?NumericQ, t2_?NumericQ,
    gam_?NumericQ, r0_?NumericQ,
    tMax_?NumericQ, nStep_Integer,
    opts:OptionsPattern[]] :=
  Module[{delta = OptionValue[EstimateClassicalFICurve, {opts}, "DeltaTheta"],
          seed = OptionValue[EstimateClassicalFICurve, {opts}, "Seed"],
          keep = OptionValue[EstimateClassicalFICurve, {opts}, "KeepRecords"],
          kernelCount = OptionValue[EstimateClassicalFICurve, {opts}, "KernelCount"],
          useCentered = TrueQ[OptionValue[EstimateClassicalFICurve, {opts}, "UseCenteredScores"]],
          method = OptionValue[EstimateClassicalFICurve, {opts}, "Method"],
          trajOpts, seeds, records, scoreCurves, times,
          meanScoreCurve, centeredScoreCurves, fimCurve, scoreBiasCurve,
          mat, tidx, assocRules},

    If[method === "DeterministicDriftFI",
      Return @ EstimateClassicalFICurveDeterministic[
        nTraj, nCell, t1, t2, gam, r0, tMax, nStep, opts
      ]
    ];

    If[method =!= "TrajectoryReplayFI" && UseDeterministicClassicalFIQ[
         nCell, t1, t2, gam, r0,
         OptionValue[EstimateClassicalFICurve, {opts}, "Eta"],
         OptionValue[EstimateClassicalFICurve, {opts}, "Phase"],
         OptionValue[EstimateClassicalFICurve, {opts}, "InitialCovariance"]
       ],
      Return @ EstimateClassicalFICurveDeterministic[
        nTraj, nCell, t1, t2, gam, r0, tMax, nStep, opts
      ]
    ];

    trajOpts = DeleteCases[
      FilterRules[{opts}, Options[SimulateSSHMeasurementTrajectory]],
      "Seed" -> _
    ];

    BlockRandom[
      If[seed =!= Automatic, SeedRandom[seed]];
      seeds = RandomInteger[2^31 - 1, nTraj];
    ];

    If[kernelCount === Automatic,
      kernelCount = AdaptiveKernelCount[nCell]
    ];
    EnsureKernelCount[Max[1, kernelCount]];
    DistributeDefinitions[
      SimulateSSHMeasurementTrajectory, FiniteDifferenceScoreCurve,
      ReplayFilterLogRNPrefixCurve, BuildSSHMeasurementModel,
      MakeSigma, MakeHx, MakeH, MakeX, MakeK1, MakeK2, MakeKm, MakeKg,
      MakeDriveR, ToChannelList, MakeHomodyneVectors, HomodyneDrift,
      GainMatrix, CovarianceRHS, SymmetrizeMatrix, VacuumCovariance,
      SampleWienerIncrements, SplitWienerIncrement, TimeGrid, $deltaTheta
    ];

    records = ParallelTable[
      SimulateSSHMeasurementTrajectory[
        nCell, t1, t2, gam, r0, tMax, nStep,
        Sequence @@ trajOpts,
        "Seed" -> seeds[[i]]
      ],
      {i, 1, nTraj}
    ];

    scoreCurves = ParallelTable[
      FiniteDifferenceScoreCurve[records[[i]], delta],
      {i, 1, nTraj}
    ];
    times = scoreCurves[[1, All, 1]];
    meanScoreCurve = Module[{meanScores},
      meanScores = Mean[scoreCurves[[All, All, 2 ;; 3]]];
      Transpose[{times, meanScores[[All, 1]], meanScores[[All, 2]]}]
    ];
    centeredScoreCurves = If[useCentered,
      Table[
        Transpose[{
          times,
          scoreCurves[[i, All, 2]] - meanScoreCurve[[All, 2]],
          scoreCurves[[i, All, 3]] - meanScoreCurve[[All, 3]]
        }],
        {i, 1, nTraj}
      ],
      scoreCurves
    ];

    fimCurve = Table[
      mat = Total[
        Table[
          Outer[
            Times,
            centeredScoreCurves[[i, tidx, 2 ;; 3]],
            centeredScoreCurves[[i, tidx, 2 ;; 3]]
          ],
          {i, 1, nTraj}
        ]
      ]/nTraj;
      {times[[tidx]], mat[[1, 1]], mat[[1, 2]], mat[[2, 2]]},
      {tidx, 1, Length[times]}
    ];
    scoreBiasCurve = Table[
      {
        times[[tidx]],
        meanScoreCurve[[tidx, 2]]^2,
        meanScoreCurve[[tidx, 2]] meanScoreCurve[[tidx, 3]],
        meanScoreCurve[[tidx, 3]]^2
      },
      {tidx, 1, Length[times]}
    ];

    assocRules = {
      "FisherCurveTheta1Theta2" -> fimCurve,
      "FinalFisherMatrixTheta1Theta2" -> {
        {fimCurve[[-1, 2]], fimCurve[[-1, 3]]},
        {fimCurve[[-1, 3]], fimCurve[[-1, 4]]}
      },
      "ScoreCurves" -> scoreCurves,
      "CenteredScoreCurves" -> centeredScoreCurves,
      "MeanScoreCurve" -> meanScoreCurve,
      "ScoreBiasCurve" -> scoreBiasCurve,
      "DeltaTheta" -> delta,
      "NTrajectory" -> nTraj,
      "KernelCount" -> kernelCount,
      "UseCenteredScores" -> useCentered,
      "Method" -> "TrajectoryReplayFI"
    };

    If[TrueQ[keep], assocRules = Join[assocRules, {"Records" -> records}]];
    Association[assocRules]
  ]


(* ============================================================
   S8. Global QFI 的确定性计算

   这一模块从 SSH_QFI_full_v7.wl 中移植有限时间 QFI 的核心结构。
   它不抽随机轨迹，而是用无条件一阶矩 phi(t) 和两时 Green 函数 G(s)
   直接计算 Global QFIM:

      curve = {{t,Q11,Q12,Q22}, ...}

   这里的 Q11,Q12,Q22 是 theta1,theta2 参数基底下的矩阵元。
   后面的绘图函数再把它们变换到
      g = (theta1+theta2)/2,    m = theta1-theta2
   对应的方向：
      Q_gg = Q11 + Q22 + 2 Q12,
      Q_mm = (Q11 + Q22 - 2 Q12)/4.
   ============================================================ *)

ClearAll[
  ComputePhiSS, ComputePhi, ComputeGreen, ComputeS,
  ComputeGlobalQFIMCurve, TransformQFIMCurveGM,
  DirectionQFICurve, PositiveDirectionCurve
];

ComputePhiSS[xmat_, sigmat_, rvec_] :=
  LinearSolve[-xmat, sigmat . rvec]

ComputePhi[xmat_, sigmat_, rvec_, t_?NumericQ] :=
  Module[{phiSS = ComputePhiSS[xmat, sigmat, rvec]},
    phiSS - MatrixExp[xmat t] . phiSS
  ]

ComputeGreen[xmat_, sigmat_, s_?NumericQ] :=
  Module[{m2 = Length[xmat]},
    MatrixExp[xmat s] . ((IdentityMatrix[m2] + I sigmat)/2)
  ]

ComputeS[phiLate_, phiEarly_, ka_, kb_, gmat_, nCell_Integer] :=
  Module[{term1, term2},
    term1 = phiLate . (ka . (gmat . (kb . phiEarly)));
    term2 = phiLate . (kb . (gmat . (ka . phiEarly)));
    Re[term1 + term2]/(2 nCell)
  ]

ComputeGlobalQFIMCurve[
    nCell_Integer,
    t1_?NumericQ, t2_?NumericQ,
    gam_?NumericQ, r0_?NumericQ,
    tMax_?NumericQ, nStep_Integer] :=
  Module[{dt, sigmat, xmat, k1, k2, rvec, nTau, phiTab, gTab,
          s11Tab, s12Tab, s22Tab, q11Vec, q12Vec, q22Vec,
          tList, scale, n, ka, kbMax},

    dt     = N[tMax/nStep];
    sigmat = MakeSigma[2 nCell];
    xmat   = MakeX[nCell, t1, t2, gam];
    k1     = MakeK1[nCell];
    k2     = MakeK2[nCell];
    rvec   = MakeDriveR[nCell, r0];
    nTau   = nStep + 1;
    scale  = 8 nCell dt^2;

    Print[
      "    Global QFI: N=", nCell, ", dim=", 4 nCell,
      ", tMax=", tMax, ", nStep=", nStep
    ];

    (* phiTab 存放无条件平均位移 phi(t)，决定 coherent drive 对 QFI 的贡献。 *)
    phiTab = Table[
      ComputePhi[xmat, sigmat, rvec, (k - 1) dt],
      {k, 1, nTau}
    ];

    (* gTab 存放两时关联传播核 G(s)，对应 v7 程序中的 Green 函数表。 *)
    gTab = Table[
      ComputeGreen[xmat, sigmat, (k - 1) dt],
      {k, 1, nTau}
    ];

    (* S_ab 表是 QFI 双时间积分的被积函数，a,b 分别为 theta1/theta2。 *)
    s11Tab = Table[
      If[ka + kb - 1 <= nTau,
        ComputeS[phiTab[[ka + kb - 1]], phiTab[[ka]], k1, k1, gTab[[kb]], nCell],
        0.
      ],
      {ka, 1, nTau}, {kb, 1, nTau}
    ];

    s12Tab = Table[
      If[ka + kb - 1 <= nTau,
        ComputeS[phiTab[[ka + kb - 1]], phiTab[[ka]], k1, k2, gTab[[kb]], nCell],
        0.
      ],
      {ka, 1, nTau}, {kb, 1, nTau}
    ];

    s22Tab = Table[
      If[ka + kb - 1 <= nTau,
        ComputeS[phiTab[[ka + kb - 1]], phiTab[[ka]], k2, k2, gTab[[kb]], nCell],
        0.
      ],
      {ka, 1, nTau}, {kb, 1, nTau}
    ];

    tList  = TimeGrid[tMax, nStep];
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

TransformQFIMCurveGM[curve_List] :=
  Table[
    Module[{tVal = row[[1]], q11 = row[[2]], q12 = row[[3]], q22 = row[[4]]},
      {tVal, q11 + q22 + 2 q12, (q11 + q22 - 2 q12)/4, (q11 - q22)/2}
    ],
    {row, curve}
  ]

DirectionQFICurve[curve_List, direction_String] :=
  Module[{gmCurve = TransformQFIMCurveGM[curve]},
    Switch[direction,
      "g" | "G" | "gg" | "Qgg", gmCurve[[All, {1, 2}]],
      "m" | "M" | "mm" | "Qmm", gmCurve[[All, {1, 3}]],
      "gm" | "mg" | "Qgm", gmCurve[[All, {1, 4}]],
      _, Print["Unknown direction: ", direction, ". Use \"g\" or \"m\"."];
         gmCurve[[All, {1, 2}]]
    ]
  ]

PositiveDirectionCurve[data_List] := PositiveDirectionCurve[data, Automatic]

PositiveDirectionCurve[data_List, tMin_:Automatic] :=
  Select[
    data,
    NumericQ[#[[1]]] && NumericQ[#[[2]]] &&
      #[[2]] > 0 &&
      If[tMin === Automatic, #[[1]] > 0, #[[1]] >= tMin] &
  ]


(* ============================================================
   S9. QFI/FI vs t 绘图和 N-scaling 比较

   这一模块复用 SSH_QFI_full_v7.wl 中 QFI vs t 的画图逻辑：
      1. 从 {t,Q11,Q12,Q22} 提取 Q_mm 或 Q_gg；
      2. 对不同 N 画多条曲线；
      3. 在 log-log 图上附加 SQL ~ t 和 HL ~ t^2 参考线。

   新增部分是把 Global QFI 和连续测量记录得到的经典 FI 放在同一张图：
      实线  = Global QFI
      虚线  = Classical FI
   ============================================================ *)

ClearAll[
  PlotNScalingQmm, PlotNScalingQgg, PlotNScalingDirection,
  PlotGlobalClassicalDirection, RunGlobalClassicalNComparison,
  QFIAtTime, PlotQFIAtTimeVsN, ComputeQFIRateWithPhotons,
  ScanQFIRateVsMassAndN, PlotQFIRateVsPhotons,
  SteadyPhotonNumber, NormalizeCurveByPhotonNumber,
  PhotonNumberCurve, PhotonExposureCurve,
  NormalizeCurveByPhotonExposure,
  NormalizeComparisonDataByPhotonExposure,
  NormalizeCurvesByMassByPhotonExposure,
  PhotonExposureAtTime, PlotPhotonExposureQFIAtTimeVsN,
  PlotPhotonExposureNScalingDirection,
  PlotPhotonExposureNScalingQmm, PlotPhotonExposureNScalingQgg,
  PlotPhotonExposureGlobalClassicalDirection,
  PlotPerPhotonQFIVsT, BuildPerPhotonTimeCurvesByMass,
  PlotPerPhotonQFIVsMassAtTime, ColorSeriesForCount,
  PlotEfficiencyVsMass, MakeNBarLegend,
  EdgeStateVectors, EdgeSubspaceProjector, SteadyStateEdgeFidelity,
  ScanSteadyStateEdgeFidelity, PlotEdgeFidelityVsGamma,
  PlotEdgeFidelityVsN
];

ColorSeriesForCount[count_Integer?Positive, scheme_:"LakeColors"] :=
  Table[
    ColorData[scheme][If[count == 1, 0.5, (i - 1)/(count - 1)]],
    {i, 1, count}
  ]

(* BarLegend for N values, matching MaTeX-based design *)
MakeNBarLegend[nValues_List] :=
  Module[{n = Length[nValues], nTicks, tickIdxs, ticks},
    nTicks = Min[7, n];
    tickIdxs = DeleteDuplicates @ Round @ Subdivide[1, n, nTicks - 1];
    ticks = {#, ToString[nValues[[#]]]} & /@ tickIdxs;
    BarLegend[
      {"LakeColors", {1, n}},
      Ticks -> ticks,
      LegendLabel -> MaTeX["N", Magnification -> 1.0],
      LegendMarkerSize -> {18, 200}
    ]
  ]

EdgeStateVectors[nCell_Integer, t1_?NumericQ, t2_?NumericQ, nEdge_:2] :=
  Module[{hx, vals, vecs, order},
    hx = MakeHx[nCell, t1, t2];
    {vals, vecs} = Eigensystem[N[hx]];
    order = OrderingBy[Range[Length[vals]], Abs[vals[[#]]] &];
    Normalize /@ vecs[[Take[order, UpTo[nEdge]]]]
  ]

EdgeSubspaceProjector[nCell_Integer, t1_?NumericQ, t2_?NumericQ, nEdge_:2] :=
  Module[{edgeVecs},
    edgeVecs = EdgeStateVectors[nCell, t1, t2, nEdge];
    If[Length[edgeVecs] == 0,
      ConstantArray[0., {2 nCell, 2 nCell}],
      Total[(Outer[Times, #, Conjugate[#]] & /@ edgeVecs)]
    ]
  ]

GaussianPureCovarianceFromProjector[proj_?MatrixQ] :=
  Module[{m = Length[proj]},
    0.5 ArrayFlatten[{
      {IdentityMatrix[m] - proj, ConstantArray[0., {m, m}]},
      {ConstantArray[0., {m, m}], IdentityMatrix[m] - proj}
    }]
  ]

GaussianUhlmannFidelity[
    mean1_List, cov1_?MatrixQ,
    mean2_List, cov2_?MatrixQ] :=
  Module[{delta, sigma},
    (* 这里采用当前项目中的真空固定协方差近似：
       两个高斯态协方差在我们的设定下都取 I/2 量级，
       因而保真度主导项由位移差给出。 *)
    sigma = (cov1 + cov2)/2;
    delta = mean1 - mean2;
    Exp[-(delta . LinearSolve[sigma, delta])/8]
  ]

SteadyStateEdgeFidelity[
    nCell_Integer,
    t1_?NumericQ, t2_?NumericQ,
    gam_?NumericQ, r0_?NumericQ,
    nEdge_:2] :=
  Module[{sigmat, xmat, rvec, phiSS, m, edgeVecs, proj, refX, refP, refMean,
          covSS, covEdge},
    sigmat = MakeSigma[2 nCell];
    xmat   = MakeX[nCell, t1, t2, gam];
    rvec   = MakeDriveR[nCell, r0];
    phiSS  = ComputePhiSS[xmat, sigmat, rvec];
    m = 2 nCell;
    edgeVecs = EdgeStateVectors[nCell, t1, t2, nEdge];
    proj = EdgeSubspaceProjector[nCell, t1, t2, nEdge];
    refX = If[Length[edgeVecs] > 0, Normalize[Total[edgeVecs]], ConstantArray[0., m]];
    refP = ConstantArray[0., m];
    refMean = Join[refX, refP];
    covSS = VacuumCovariance[2 m];
    covEdge = GaussianPureCovarianceFromProjector[proj];
    GaussianUhlmannFidelity[phiSS, covSS, refMean, covEdge]
  ]

ScanSteadyStateEdgeFidelity[
    nList_List, gammaList_List,
    t1_?NumericQ, t2_?NumericQ,
    r0_?NumericQ, nEdge_:2] :=
  Flatten[
    Table[
      <|
        "N" -> nCell,
        "GammaRate" -> gam,
        "Theta1" -> t1,
        "Theta2" -> t2,
        "BoundaryCondition" -> $SSHBoundaryCondition,
        "EdgeFidelity" -> SteadyStateEdgeFidelity[nCell, t1, t2, gam, r0, nEdge]
      |>,
      {nCell, nList}, {gam, gammaList}
    ],
    1
  ]

PlotEdgeFidelityVsGamma[data_List, opts___] :=
  Module[{groups, curves, labels, colors, plt},
    groups = GatherBy[data, #["N"] &];
    curves = Table[
      SortBy[({#["GammaRate"], #["EdgeFidelity"]} & /@ group), First],
      {group, groups}
    ];
    labels = Table[Row[{"N = ", groups[[i, 1]]["N"]}], {i, 1, Length[groups]}];
    colors = ColorSeriesForCount[Length[curves], "LakeColors"];
    plt = ListLinePlot[
      curves,
      PlotStyle -> ({#, Thick} & /@ colors),
      PlotLegends -> Placed[LineLegend[colors, labels, LegendLayout -> "Column"], Right],
      Frame -> True,
      FrameLabel -> {Style["gamma", 14], Style["edge fidelity", 14]},
      PlotRange -> All,
      ScalingFunctions -> {"Log", None},
      ImageSize -> 720,
      opts
    ];
    Print[plt];
    plt
  ]

PlotEdgeFidelityVsN[data_List, opts___] :=
  Module[{groups, curves, labels, colors, plt},
    groups = GatherBy[data, #["GammaRate"] &];
    curves = Table[
      SortBy[({#["N"], #["EdgeFidelity"]} & /@ group), First],
      {group, groups}
    ];
    labels = Table[
      Row[{"gamma = ", NumberForm[groups[[i, 1]]["GammaRate"], {5, 3}]}],
      {i, 1, Length[groups]}
    ];
    colors = ColorSeriesForCount[Length[curves], "LakeColors"];
    plt = ListLinePlot[
      curves,
      PlotStyle -> ({#, Thick} & /@ colors),
      PlotLegends -> Placed[LineLegend[colors, labels, LegendLayout -> "Column"], Right],
      Frame -> True,
      FrameLabel -> {Style["cell number N", 14], Style["edge fidelity", 14]},
      PlotRange -> All,
      ScalingFunctions -> {"Log", None},
      ImageSize -> 720,
      opts
    ];
    Print[plt];
    plt
  ]

PlotNScalingDirection[
    allCurves_List, direction_String, tMax_?NumericQ, opts___] :=
  Module[{nValues = allCurves[[All, 1]], curves, refCurve, midIdx,
          tRef, yRef, sqlLine, hlLine, yLabel, plt, tMin, colors},

    tMin = "TMin" /. Flatten[{opts, "TMin" -> Automatic}];
    curves = PositiveDirectionCurve[DirectionQFICurve[#[[2]], direction], tMin] & /@ allCurves;
    yLabel = If[StringMatchQ[direction, "m" | "M" | "mm" | "Qmm"],
      "Q_{mm}(t)",
      "Q_{gg}(t)"
    ];

    refCurve = Select[curves, Length[#] > 0 &][[1]];
    colors = ColorSeriesForCount[Length[curves], "LakeColors"];
    midIdx = Ceiling[Length[refCurve]/2];
    {tRef, yRef} = refCurve[[midIdx]];
    tMin = First[refCurve][[1]];
    sqlLine = Table[{t, (yRef/tRef) t}, {t, tMin, tMax, (tMax - tMin)/200}];
    hlLine  = Table[{t, (yRef/tRef^2) t^2}, {t, tMin, tMax, (tMax - tMin)/200}];

    plt = ListLinePlot[
      Join[curves, {sqlLine, hlLine}],
      PlotStyle -> Join[
        ({#, Thick} & /@ colors),
        {{Dashed, GrayLevel[0.5]}, {Dotted, GrayLevel[0.5]}}
      ],
      PlotLegends -> Join[
        Table[Row[{"N = ", nValues[[i]]}], {i, Length[nValues]}],
        {"SQL: ~ t", "HL: ~ t^2"}
      ],
      Frame -> True,
      FrameLabel -> {Style["t", 14], Style[yLabel, 14]},
      PlotRange -> All,
      ScalingFunctions -> {"Log", "Log"},
      ImageSize -> 520,
      Sequence @@ DeleteCases[Flatten[{opts}], "TMin" -> _]
    ];

    Print[plt];
    plt
  ]

PlotNScalingQmm[allCurves_List, tMax_?NumericQ, opts___] :=
  PlotNScalingDirection[allCurves, "m", tMax, opts]

PlotNScalingQgg[allCurves_List, tMax_?NumericQ, opts___] :=
  PlotNScalingDirection[allCurves, "g", tMax, opts]

PlotGlobalClassicalDirection[
    comparisonData_List, direction_String, tMax_?NumericQ, opts___] :=
  Module[{nValues = comparisonData[[All, 1]], globalCurves, classicalCurves,
           curves, refCurve, midIdx, tRef, yRef, sqlLine, hlLine,
           yLabel, legends, styles, colors, plt, tMin},

    tMin = "TMin" /. Flatten[{opts, "TMin" -> Automatic}];

    globalCurves = PositiveDirectionCurve[
        DirectionQFICurve[#[[2]]["GlobalCurve"], direction], tMin
      ] & /@ comparisonData;
    classicalCurves = PositiveDirectionCurve[
        DirectionQFICurve[#[[2]]["ClassicalCurve"], direction], tMin
      ] & /@ comparisonData;
    curves = Riffle[globalCurves, classicalCurves];

    yLabel = If[StringMatchQ[direction, "m" | "M" | "mm" | "Qmm"],
      "Q/F_{mm}(t)",
      "Q/F_{gg}(t)"
    ];

    refCurve = Select[globalCurves, Length[#] > 0 &][[1]];
    midIdx = Ceiling[Length[refCurve]/2];
    {tRef, yRef} = refCurve[[midIdx]];
    tMin = First[refCurve][[1]];
    sqlLine = Table[{t, (yRef/tRef) t}, {t, tMin, tMax, (tMax - tMin)/200}];
    hlLine  = Table[{t, (yRef/tRef^2) t^2}, {t, tMin, tMax, (tMax - tMin)/200}];

    colors = ColorData[97] /@ Range[Length[nValues]];
    styles = Flatten[
      Table[{{colors[[i]], Thick}, {colors[[i]], Thick, Dashed}}, {i, Length[nValues]}],
      1
    ];
    legends = Flatten[
      Table[
        {
          Row[{"Global N = ", nValues[[i]]}],
          Row[{"Classical N = ", nValues[[i]]}]
        },
        {i, Length[nValues]}
      ]
    ];

    plt = ListLinePlot[
      Join[curves, {sqlLine, hlLine}],
      PlotStyle -> Join[
        styles,
        {{Dashed, GrayLevel[0.45]}, {Dotted, GrayLevel[0.45]}}
      ],
      PlotLegends -> Placed[
        LineLegend[
          Join[
            styles,
            {{Dashed, GrayLevel[0.45]}, {Dotted, GrayLevel[0.45]}}
          ],
          Join[
            legends,
            {"SQL: ~ t", "HL: ~ t^2"}
          ],
          LegendLayout -> "Column"
        ],
        Right
      ],
      Frame -> True,
      FrameLabel -> {Style["t", 14], Style[yLabel, 14]},
      PlotRange -> All,
      ScalingFunctions -> {"Log", "Log"},
      ImageSize -> 620,
      Sequence @@ DeleteCases[Flatten[{opts}], "TMin" -> _]
    ];

    Print[plt];
    plt
  ]

RunGlobalClassicalNComparison[
    nList_List,
    t1_:1.0, t2_:0.8,
    gam_:0.1, r0_:0.5,
    tMax_:10., nStep_Integer:40,
    nTraj_Integer:64,
    opts:OptionsPattern[EstimateClassicalFICurve]] :=
  Module[{data, globalCurve, classicalResult, classicalCurve},

    Print["\n===== Global QFI vs Classical FI scan started ====="];
    Print["N list: ", nList, ", nTraj=", nTraj,
          ", tMax=", tMax, ", nStep=", nStep];

    data = Table[
      Print["\n--- N = ", nCell, " ---"];
      globalCurve = ComputeGlobalQFIMCurve[nCell, t1, t2, gam, r0, tMax, nStep];
      classicalResult = EstimateClassicalFICurve[
        nTraj, nCell, t1, t2, gam, r0, tMax, nStep,
        opts
      ];
      classicalCurve = classicalResult["FisherCurveTheta1Theta2"];
      {nCell, <|
        "GlobalCurve" -> globalCurve,
        "ClassicalCurve" -> classicalCurve,
        "ClassicalResult" -> classicalResult
      |>},
      {nCell, nList}
    ];

    Print["\nPlotting m-direction Global QFI and Classical FI..."];
    PlotGlobalClassicalDirection[data, "m", tMax];

    Print["\nPlotting g-direction Global QFI and Classical FI..."];
    PlotGlobalClassicalDirection[data, "g", tMax];

    Print["\n===== Global QFI vs Classical FI scan completed ====="];
    data
  ]

QFIAtTime[curve_List, tQuery_?NumericQ, direction_String] :=
  Module[{dirCurve = DirectionQFICurve[curve, direction], tList, yList},
    tList = dirCurve[[All, 1]];
    yList = dirCurve[[All, 2]];
    If[tQuery <= Min[tList], Return[First[yList]]];
    If[tQuery >= Max[tList], Return[Last[yList]]];
    Interpolation[dirCurve][tQuery]
  ]

SteadyPhotonNumber[
    nCell_Integer,
    t1_?NumericQ, t2_?NumericQ,
    gam_?NumericQ, r0_?NumericQ] :=
  Module[{sigmat, xmat, rvec, phiSS},
    sigmat = MakeSigma[2 nCell];
    xmat   = MakeX[nCell, t1, t2, gam];
    rvec   = MakeDriveR[nCell, r0];
    phiSS  = ComputePhiSS[xmat, sigmat, rvec];
    Re[phiSS . phiSS]/2
  ]

NormalizeCurveByPhotonNumber[
    curve_List,
    nCell_Integer,
    t1_?NumericQ, t2_?NumericQ,
    gam_?NumericQ, r0_?NumericQ,
    direction_String] :=
  Module[{nCoh, dirCurve},
    nCoh = SteadyPhotonNumber[nCell, t1, t2, gam, r0];
    dirCurve = DirectionQFICurve[curve, direction];
    If[!NumericQ[nCoh] || nCoh <= 0,
      Return[{}]
    ];
    Select[
      ({#[[1]], #[[2]]/nCoh} & /@ dirCurve),
      NumericQ[#[[1]]] && NumericQ[#[[2]]] && #[[1]] > 0 && #[[2]] > 0 &
    ]
  ]

PhotonNumberCurve[
    nCell_Integer,
    t1_?NumericQ, t2_?NumericQ,
    gam_?NumericQ, r0_?NumericQ,
    tList_List] :=
  Module[{sigmat, xmat, rvec, phiSS, evals, evecs, ievecs, coeffs, nList, phiT},
    sigmat = MakeSigma[2 nCell];
    xmat   = N @ MakeX[nCell, t1, t2, gam];
    rvec   = MakeDriveR[nCell, r0];
    phiSS  = ComputePhiSS[xmat, sigmat, rvec];
    (* Eigen-decompose xmat once; reuse for all t *)
    {evals, evecs} = Eigensystem[xmat];
    ievecs = Inverse[evecs\[Transpose]];  (* columns of evecs are eigenvectors *)
    coeffs = evecs\[Transpose] . (-phiSS);  (* = V^{-1} . (-phiSS) coefficients *)
    (* phi(t) = phiSS + MatrixExp[xmat t].(-phiSS)
              = phiSS + V . Diag[e^{lambda_k t}] . V^{-1} . (-phiSS) *)
    nList = Table[
      phiT = phiSS + ievecs . (Exp[evals * t] * coeffs);
      Re[phiT . phiT] / 2,
      {t, tList}
    ];
    Transpose[{N[tList], N[nList]}]
  ]

PhotonExposureCurve[
    nCell_Integer,
    t1_?NumericQ, t2_?NumericQ,
    gam_?NumericQ, r0_?NumericQ,
    tList_List] :=
  Module[{nCurve, exposure},
    nCurve = PhotonNumberCurve[nCell, t1, t2, gam, r0, tList];
    exposure = ConstantArray[0., Length[nCurve]];
    Do[
      exposure[[k]] = exposure[[k - 1]] +
        (nCurve[[k, 1]] - nCurve[[k - 1, 1]]) *
        (nCurve[[k, 2]] + nCurve[[k - 1, 2]])/2,
      {k, 2, Length[nCurve]}
    ];
    Transpose[{nCurve[[All, 1]], exposure}]
  ]

NormalizeCurveByPhotonExposure[
    curve_List,
    nCell_Integer,
    t1_?NumericQ, t2_?NumericQ,
    gam_?NumericQ, r0_?NumericQ] :=
  Module[{dims = Quiet @ Check[Dimensions[curve], {}], tList, exposure, normCurve},
    If[!(ListQ[curve] && Length[dims] == 2 && dims[[2]] == 4 && dims[[1]] >= 2),
      Return[{}]
    ];
    tList = curve[[All, 1]];
    exposure = PhotonExposureCurve[nCell, t1, t2, gam, r0, tList][[All, 2]];
    normCurve = MapThread[
      If[NumericQ[#2] && #2 > 0,
        {#1[[1]], #1[[2]]/#2, #1[[3]]/#2, #1[[4]]/#2},
        Nothing
      ] &,
      {curve, exposure}
    ];
    Select[normCurve, VectorQ[#, NumericQ] &]
  ]

NormalizeComparisonDataByPhotonExposure[
    comparisonData_List,
    t1_?NumericQ, t2_?NumericQ,
    gam_?NumericQ, r0_?NumericQ] :=
  Module[{exposureCache = <||>},
    (* Cache PhotonExposureCurve per nCell to avoid redundant computation *)
    getExposure[nCell_Integer, tList_List] :=
      If[KeyExistsQ[exposureCache, nCell],
        exposureCache[nCell],
        With[{ec = PhotonExposureCurve[nCell, t1, t2, gam, r0, tList][[All, 2]]},
          exposureCache[nCell] = ec; ec
        ]
      ];
    Table[
      Module[{nCell = entry[[1]], assoc = entry[[2]],
              tListG, tListC, exposureG, exposureC,
              global, classical},
        tListG = assoc["GlobalCurve"][[All, 1]];
        tListC = assoc["ClassicalCurve"][[All, 1]];
        exposureG = getExposure[nCell, tListG];
        (* Use cached if same time axis, else compute separately *)
        exposureC = If[tListG === tListC,
          exposureG,
          getExposure[nCell, tListC]
        ];
        global = Select[
          MapThread[
            If[NumericQ[#2] && #2 > 0,
              {#1[[1]], #1[[2]]/#2, #1[[3]]/#2, #1[[4]]/#2},
              Nothing
            ] &,
            {assoc["GlobalCurve"], exposureG}
          ],
          VectorQ[#, NumericQ] &
        ];
        classical = Select[
          MapThread[
            If[NumericQ[#2] && #2 > 0,
              {#1[[1]], #1[[2]]/#2, #1[[3]]/#2, #1[[4]]/#2},
              Nothing
            ] &,
            {assoc["ClassicalCurve"], exposureC}
          ],
          VectorQ[#, NumericQ] &
        ];
        {nCell, Join[assoc, <|
          "GlobalCurve" -> global,
          "ClassicalCurve" -> classical,
          "OriginalGlobalCurve" -> assoc["GlobalCurve"],
          "OriginalClassicalCurve" -> assoc["ClassicalCurve"]
        |>]}
      ],
      {entry, comparisonData}
    ]
  ]

NormalizeCurvesByMassByPhotonExposure[
    curvesByMass_List,
    g_?NumericQ, gam_?NumericQ, r0_?NumericQ] :=
  Table[
    Module[{mv = massData[[1]], t1, t2},
      t1 = g + mv/2;
      t2 = g - mv/2;
      {
        mv,
        Table[
          {
            item[[1]],
            NormalizeCurveByPhotonExposure[item[[2]], item[[1]], t1, t2, gam, r0]
          },
          {item, massData[[2]]}
        ]
      }
    ],
    {massData, curvesByMass}
  ]

PhotonExposureAtTime[
    nCell_Integer,
    t1_?NumericQ, t2_?NumericQ,
    gam_?NumericQ, r0_?NumericQ,
    curve_List, tQuery_?NumericQ] :=
  Module[{exposureCurve, tList, eList},
    exposureCurve = PhotonExposureCurve[nCell, t1, t2, gam, r0, curve[[All, 1]]];
    tList = exposureCurve[[All, 1]];
    eList = exposureCurve[[All, 2]];
    If[tQuery <= Min[tList], Return[First[eList]]];
    If[tQuery >= Max[tList], Return[Last[eList]]];
    Interpolation[exposureCurve][tQuery]
  ]

PlotPhotonExposureNScalingDirection[
    allCurves_List, direction_String, tMax_?NumericQ, opts___] :=
  Module[{nValues, curves, refCurve, midIdx,
          tRef, yRef, sqlLine, hlLine, yTeX, basePlt, plt, tMin, colors, nN},

    tMin = "TMin" /. Flatten[{opts, "TMin" -> Automatic}];
    nValues = allCurves[[All, 1]];
    curves = PositiveDirectionCurve[DirectionQFICurve[#[[2]], direction], tMin] & /@ allCurves;
    (* Keep only non-empty curves, track corresponding nValues *)
    With[{valid = Flatten @ Position[curves, _List?(Length[#] > 0 &), {1}, Heads -> False]},
      nValues = nValues[[valid]];
      curves = curves[[valid]];
    ];
    If[Length[curves] == 0, Return[$Failed]];
    yTeX = If[StringMatchQ[direction, "m" | "M" | "mm" | "Qmm"],
      "Q_{mm}(t) / \\int_0^t N(s)ds",
      "Q_{gg}(t) / \\int_0^t N(s)ds"
    ];

    refCurve = First[curves];
    nN = Length[curves];
    colors = ColorSeriesForCount[nN, "LakeColors"];
    midIdx = Ceiling[Length[refCurve]/2];
    {tRef, yRef} = refCurve[[midIdx]];
    tMin = First[refCurve][[1]];
    sqlLine = Table[{t, yRef}, {t, tMin, tMax, (tMax - tMin)/200}];
    hlLine  = Table[{t, (yRef/tRef) t}, {t, tMin, tMax, (tMax - tMin)/200}];

    basePlt = ListLinePlot[
      Join[curves, {sqlLine, hlLine}],
      PlotStyle -> Join[
        ({#, Thick} & /@ colors),
        {{Dashed, GrayLevel[0.5]}, {Dotted, GrayLevel[0.5]}}
      ],
      PlotLegends -> None,
      Frame -> True,
      FrameLabel -> {
        MaTeX["t", Magnification -> 1.3],
        MaTeX[yTeX, Magnification -> 1.0]
      },
      PlotRange -> All,
      ScalingFunctions -> {"Log", "Log"},
      ImageSize -> 560,
      Sequence @@ DeleteCases[Flatten[{opts}], "TMin" -> _]
    ];

    plt = Legended[
      basePlt,
      Placed[
        Column[{
          MakeNBarLegend[nValues],
          Spacer[8],
          SwatchLegend[
            {Directive[Dashed, GrayLevel[0.5]], Directive[Dotted, GrayLevel[0.5]]},
            {
              MaTeX["\\sim \\mathrm{const}", Magnification -> 0.7],
              MaTeX["\\sim t", Magnification -> 0.7]
            },
            LegendFunction -> "Frame", LegendLayout -> "Column",
            LegendMarkerSize -> {32, 12}
          ]
        }],
        Right
      ]
    ];

    Print[plt];
    plt
  ]

PlotPhotonExposureNScalingQmm[allCurves_List, tMax_?NumericQ, opts___] :=
  PlotPhotonExposureNScalingDirection[allCurves, "m", tMax, opts]

PlotPhotonExposureNScalingQgg[allCurves_List, tMax_?NumericQ, opts___] :=
  PlotPhotonExposureNScalingDirection[allCurves, "g", tMax, opts]

PlotPhotonExposureGlobalClassicalDirection[
    comparisonData_List, direction_String, tMax_?NumericQ, opts___] :=
  Module[{nValues = comparisonData[[All, 1]], globalCurves, classicalCurves,
           curves, refCurve, midIdx, tRef, yRef, constLine, linearLine,
           yTeX, styles, colors, plt, basePlt, tMin, validPositions},

    tMin = "TMin" /. Flatten[{opts, "TMin" -> Automatic}];

    globalCurves = PositiveDirectionCurve[
        DirectionQFICurve[#[[2]]["GlobalCurve"], direction], tMin
      ] & /@ comparisonData;
    classicalCurves = PositiveDirectionCurve[
        DirectionQFICurve[#[[2]]["ClassicalCurve"], direction], tMin
      ] & /@ comparisonData;

    validPositions = Flatten @ Position[
      MapThread[Length[#1] > 0 && Length[#2] > 0 &, {globalCurves, classicalCurves}],
      True, {1}, Heads -> False
    ];
    If[Length[validPositions] == 0, Return[$Failed]];
    nValues = nValues[[validPositions]];
    globalCurves = globalCurves[[validPositions]];
    classicalCurves = classicalCurves[[validPositions]];
    curves = Riffle[globalCurves, classicalCurves];

    yTeX = If[StringMatchQ[direction, "m" | "M" | "mm" | "Qmm"],
      "Q/F_{mm}(t) / \\int_0^t N(s)ds",
      "Q/F_{gg}(t) / \\int_0^t N(s)ds"
    ];

    refCurve = First[globalCurves];
    midIdx = Ceiling[Length[refCurve]/2];
    {tRef, yRef} = refCurve[[midIdx]];
    tMin = First[refCurve][[1]];
    constLine = Table[{t, yRef}, {t, tMin, tMax, (tMax - tMin)/200}];
    linearLine = Table[{t, (yRef/tRef) t}, {t, tMin, tMax, (tMax - tMin)/200}];

    colors = ColorSeriesForCount[Length[nValues], "LakeColors"];
    styles = Flatten[
      Table[{{colors[[i]], Thick}, {colors[[i]], Thick, Dashed}}, {i, Length[nValues]}],
      1
    ];

    basePlt = ListLinePlot[
      Join[curves, {constLine, linearLine}],
      PlotStyle -> Join[
        styles,
        {{Dashed, GrayLevel[0.45]}, {Dotted, GrayLevel[0.45]}}
      ],
      PlotLegends -> None,
      Frame -> True,
      FrameLabel -> {
        MaTeX["t", Magnification -> 1.3],
        MaTeX[yTeX, Magnification -> 1.0]
      },
      PlotRange -> All,
      ScalingFunctions -> {"Log", "Log"},
      ImageSize -> 640,
      Sequence @@ DeleteCases[Flatten[{opts}], "TMin" -> _]
    ];

    plt = Legended[
      basePlt,
      Placed[
        Column[{
          MakeNBarLegend[nValues],
          Spacer[8],
          SwatchLegend[
            {Directive[Thick, GrayLevel[0.15]],
             Directive[Thick, Dashed, GrayLevel[0.15]],
             Directive[Dashed, GrayLevel[0.45]],
             Directive[Dotted, GrayLevel[0.45]]},
            {
              MaTeX["\\text{Global QFI}", Magnification -> 0.7],
              MaTeX["\\text{Classical FI}", Magnification -> 0.7],
              MaTeX["\\sim \\mathrm{const}", Magnification -> 0.7],
              MaTeX["\\sim t", Magnification -> 0.7]
            },
            LegendFunction -> "Frame", LegendLayout -> "Column",
            LegendMarkerSize -> {32, 12}
          ]
        }],
        Right
      ]
    ];

    Print[plt];
    plt
  ]

CoarseGrainedLogReferencePoints[minVal_?NumericQ, maxVal_?NumericQ] :=
  Module[{segments, pts},
    segments = {
      Range[0.1, 1.0, 0.1],
      Range[1.0, 10.0, 1.0],
      Range[10.0, 100.0, 10.0],
      Range[100.0, 1000.0, 100.0]
    };
    pts = DeleteDuplicates @ Flatten[segments];
    Select[pts, minVal <= # <= maxVal &]
  ]

PlotQFIAtTimeVsN[
    curvesByMass_List, tQuery_?NumericQ, direction_String, opts___] :=
  Module[{series, labels, refCurve, nRef, yRef, sqlLine, hlLine,
          nMin, nMax, nSamples, yLabel, plt, colors},

    (* curvesByMass 的每个元素格式：
       {mValue, {{nCell, qfiCurve}, {nCell, qfiCurve}, ...}}。 *)
    series = Table[
      {
        massData[[1]],
        Select[
          Table[
            {item[[1]], QFIAtTime[item[[2]], tQuery, direction]},
            {item, massData[[2]]}
          ],
          #[[1]] > 0 && #[[2]] > 0 &
        ]
      },
      {massData, curvesByMass}
    ];
    series = Select[series, Length[#[[2]]] > 0 &];
    If[Length[series] == 0,
      Return[$Failed]
    ];

    labels = Row[{"m = ", NumberForm[#[[1]], {5, 3}]}] & /@ series;
    colors = ColorSeriesForCount[Length[series], "LakeColors"];
    refCurve = series[[1, 2]];
    {nRef, yRef} = refCurve[[Ceiling[Length[refCurve]/2]]];
    nMin = Min[Flatten[series[[All, 2, All, 1]]]];
    nMax = Max[Flatten[series[[All, 2, All, 1]]]];
    nSamples = If[nMax <= 10,
      DeleteDuplicates @ Join[Range[nMin, nMax], {nMin, nRef, nMax}],
      DeleteDuplicates @ Join[
        CoarseGrainedLogReferencePoints[nMin, nMax],
        N @ Exp[Subdivide[Log[nMin], Log[nMax], 120]],
        {nMin, nRef, nMax}
      ]
    ];
    nSamples = Sort @ Select[nSamples, NumericQ[#] && nMin <= # <= nMax &];
    sqlLine = ({#, (yRef/nRef) #} & /@ nSamples);
    hlLine  = ({#, (yRef/nRef^2) #^2} & /@ nSamples);
    yLabel = If[StringMatchQ[direction, "m" | "M" | "mm" | "Qmm"],
      "Q_{mm}(t)", "Q_{gg}(t)"
    ];

    plt = ListLinePlot[
      Join[series[[All, 2]], {sqlLine, hlLine}],
      PlotStyle -> Join[
        ({#, Thick} & /@ colors),
        {{Dashed, GrayLevel[0.5]}, {Dotted, GrayLevel[0.5]}}
      ],
      PlotLegends -> Join[labels, {"SQL: ~ N", "HL: ~ N^2"}],
      Frame -> True,
      FrameLabel -> {
        Style["cell number N", 14],
        Style[yLabel <> " at t = " <> ToString[tQuery], 14]
      },
      PlotRange -> All,
      ScalingFunctions -> {"Log", "Log"},
      ImageSize -> 620,
      opts
    ];

    Print[plt];
    plt
  ]

PlotPhotonExposureQFIAtTimeVsN[
    curvesByMass_List, tQuery_?NumericQ, direction_String, opts___] :=
  Module[{series, labels, refCurve, nRef, yRef, constLine, linearLine,
          nMin, nMax, nSamples, yLabel, plt, colors},

    series = Table[
      {
        massData[[1]],
        Select[
          Table[
            {item[[1]], QFIAtTime[item[[2]], tQuery, direction]},
            {item, massData[[2]]}
          ],
          #[[1]] > 0 && #[[2]] > 0 &
        ]
      },
      {massData, curvesByMass}
    ];
    series = Select[series, Length[#[[2]]] > 0 &];
    If[Length[series] == 0,
      Return[$Failed]
    ];

    labels = Row[{"m = ", NumberForm[#[[1]], {5, 3}]}] & /@ series;
    colors = ColorSeriesForCount[Length[series], "LakeColors"];
    refCurve = series[[1, 2]];
    {nRef, yRef} = refCurve[[Ceiling[Length[refCurve]/2]]];
    nMin = Min[Flatten[series[[All, 2, All, 1]]]];
    nMax = Max[Flatten[series[[All, 2, All, 1]]]];
    nSamples = If[nMax <= 10,
      DeleteDuplicates @ Join[Range[nMin, nMax], {nMin, nRef, nMax}],
      DeleteDuplicates @ Join[
        CoarseGrainedLogReferencePoints[nMin, nMax],
        N @ Exp[Subdivide[Log[nMin], Log[nMax], 120]],
        {nMin, nRef, nMax}
      ]
    ];
    nSamples = Sort @ Select[nSamples, NumericQ[#] && nMin <= # <= nMax &];
    constLine = ({#, yRef} & /@ nSamples);
    linearLine  = ({#, (yRef/nRef) #} & /@ nSamples);
    yLabel = If[StringMatchQ[direction, "m" | "M" | "mm" | "Qmm"],
      "Q_{mm}(t) / int_0^t N(s) ds",
      "Q_{gg}(t) / int_0^t N(s) ds"
    ];

    plt = ListLinePlot[
      Join[series[[All, 2]], {constLine, linearLine}],
      PlotStyle -> Join[
        ({#, Thick} & /@ colors),
        {{Dashed, GrayLevel[0.5]}, {Dotted, GrayLevel[0.5]}}
      ],
      PlotLegends -> Join[labels, {"~ N^0", "~ N"}],
      Frame -> True,
      FrameLabel -> {
        Style["cell number N", 14],
        Style[yLabel <> " at t = " <> ToString[tQuery], 14]
      },
      PlotRange -> All,
      ScalingFunctions -> {"Log", "Log"},
      ImageSize -> 620,
      opts
    ];

    Print[plt];
    plt
  ]

PlotPerPhotonQFIVsT[
    allCurves_List, direction_String,
    t1_?NumericQ, t2_?NumericQ,
    gam_?NumericQ, r0_?NumericQ,
    opts___] :=
  Module[{nValues = allCurves[[All, 1]], curves, yLabel, plt,
          refCurve, tRef, yRef, tMax, sqlLine, hlLine, colors},
    curves = Table[
      NormalizeCurveByPhotonNumber[
        allCurves[[i, 2]], allCurves[[i, 1]],
        t1, t2, gam, r0, direction
      ],
      {i, 1, Length[allCurves]}
    ];
    curves = Select[curves, Length[#] > 0 &];
    colors = ColorSeriesForCount[Length[curves], "LakeColors"];
    refCurve = First[curves];
    {tRef, yRef} = First[refCurve];
    tMax = Max[Flatten[curves[[All, All, 1]]]];
    sqlLine = Table[{t, (yRef/tRef) t}, {t, tRef, tMax, (tMax - tRef)/200}];
    hlLine  = Table[{t, (yRef/tRef^2) t^2}, {t, tRef, tMax, (tMax - tRef)/200}];
    yLabel = If[StringMatchQ[direction, "m" | "M" | "mm" | "Qmm"],
      "Q_{mm}(t)/N_{coh}",
      "Q_{gg}(t)/N_{coh}"
    ];
    plt = ListLinePlot[
      Join[curves, {sqlLine, hlLine}],
      PlotStyle -> Join[
        ({#, Thick} & /@ colors),
        {{Dashed, GrayLevel[0.5]}, {Dotted, GrayLevel[0.5]}}
      ],
      PlotLegends -> Join[
        (Row[{"N = ", #}] & /@ Take[nValues, Length[curves]]),
        {"SQL: ~ t", "HL: ~ t^2"}
      ],
      Frame -> True,
      FrameLabel -> {Style["t", 14], Style[yLabel, 14]},
      PlotRange -> All,
      ScalingFunctions -> {"Log", "Log"},
      ImageSize -> 620,
      opts
    ];
    Print[plt];
    plt
  ]

BuildPerPhotonTimeCurvesByMass[
    curvesByMass_List,
    g_?NumericQ, gam_?NumericQ, r0_?NumericQ,
    direction_String] :=
  Table[
    Module[{mv = massData[[1]], t1, t2, nCell, nCoh, dirCurve},
      t1 = g + mv/2;
      t2 = g - mv/2;
      {
        mv,
        Select[
          Table[
            nCell = item[[1]];
            nCoh = SteadyPhotonNumber[nCell, t1, t2, gam, r0];
            dirCurve = DirectionQFICurve[item[[2]], direction];
            {nCell, nCoh, dirCurve},
            {item, massData[[2]]}
          ],
          NumericQ[#[[2]]] && #[[2]] > 0 &
        ]
      }
    ],
    {massData, curvesByMass}
  ]

PlotPerPhotonQFIVsMassAtTime[
    curvesByMass_List, tQuery_?NumericQ,
    g_?NumericQ, gam_?NumericQ, r0_?NumericQ,
    direction_String, opts___] :=
  Module[{series, labels, yLabel, plt, colors},
    series = Table[
      {
        massData[[1]],
        Select[
          Table[
            {
              item[[1]],
              QFIAtTime[item[[3]], tQuery, direction]/item[[2]]
            },
            {item, massData[[2]]}
          ],
          NumericQ[#[[1]]] && NumericQ[#[[2]]] && #[[1]] > 0 && #[[2]] > 0 &
        ]
      },
      {massData, BuildPerPhotonTimeCurvesByMass[curvesByMass, g, gam, r0, direction]}
    ];
    series = Select[series, Length[#[[2]]] > 0 &];
    colors = ColorSeriesForCount[Length[series], "LakeColors"];
    labels = Row[{"m = ", NumberForm[#[[1]], {5, 3}]}] & /@ series;
    yLabel = If[StringMatchQ[direction, "m" | "M" | "mm" | "Qmm"],
      "Q_{mm}(t)/N_{coh}",
      "Q_{gg}(t)/N_{coh}"
    ];
    plt = ListLinePlot[
      series[[All, 2]],
      PlotStyle -> ({#, Thick} & /@ colors),
      PlotLegends -> labels,
      Frame -> True,
      FrameLabel -> {
        Style["cell number N", 14],
        Style[yLabel <> " at t = " <> ToString[tQuery], 14]
      },
      PlotRange -> All,
      ScalingFunctions -> {"Log", "Log"},
      ImageSize -> 620,
      opts
    ];
    Print[plt];
    plt
  ]

ComputeQFIRateWithPhotons[
    nCell_Integer,
    t1_?NumericQ, t2_?NumericQ,
    gam_?NumericQ, r0_?NumericQ] :=
  Module[{m2 = 4 nCell, sigmat, xmat, k1, k2, rvec,
          phiSS, xinv, pplus, psiTerm, j11, j12, j22,
          jgg, jmm, jgm, nCoh},

    sigmat = MakeSigma[2 nCell];
    xmat   = MakeX[nCell, t1, t2, gam];
    k1     = MakeK1[nCell];
    k2     = MakeK2[nCell];
    rvec   = MakeDriveR[nCell, r0];

    phiSS = ComputePhiSS[xmat, sigmat, rvec];
    xinv  = Inverse[xmat + 0. I];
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
      "N" -> nCell, "Theta1" -> t1, "Theta2" -> t2,
      "g" -> (t1 + t2)/2, "m" -> t1 - t2,
      "J11" -> j11, "J12" -> j12, "J22" -> j22,
      "Jgg" -> jgg, "Jmm" -> jmm, "Jgm" -> jgm,
      "Ncoh" -> nCoh,
      "NcohPerCell" -> nCoh/nCell,
      "JggPerPhoton" -> If[nCoh > 0, jgg/nCoh, Indeterminate],
      "JmmPerPhoton" -> If[nCoh > 0, jmm/nCoh, Indeterminate],
      "JggPerCellPhoton" -> If[nCoh > 0, jgg/(nCoh nCell), Indeterminate],
      "JmmPerCellPhoton" -> If[nCoh > 0, jmm/(nCoh nCell), Indeterminate]
    |>
  ]

ScanQFIRateVsMassAndN[
    nList_List, mList_List,
    g_?NumericQ, gam_?NumericQ, r0_?NumericQ] :=
  Flatten[
    Table[
      Module[{t1 = g + mv/2, t2 = g - mv/2},
        ComputeQFIRateWithPhotons[nCell, t1, t2, gam, r0]
      ],
      {mv, mList}, {nCell, nList}
    ],
    1
  ]

PlotQFIRateVsPhotons[
    rateData_List, direction_String, opts___] :=
  Module[{groups, curves, labels, yKey, plt, colors},
    yKey = If[StringMatchQ[direction, "m" | "M" | "mm" | "Qmm"], "Jmm", "Jgg"];
    groups = GatherBy[rateData, #["m"] &];
    curves = Table[
      SortBy[
        Select[
          ({#["Ncoh"], #[yKey]} & /@ group),
          NumericQ[#[[1]]] && NumericQ[#[[2]]] && #[[1]] > 0 && #[[2]] > 0 &
        ],
        First
      ],
      {group, groups}
    ];
    {groups, curves} = Transpose @ Select[
      Transpose[{groups, curves}],
      Length[#[[2]]] > 0 &
    ];
    colors = ColorSeriesForCount[Length[curves], "LakeColors"];
    labels = Table[
      Row[{"m = ", NumberForm[groups[[i, 1]]["m"], {5, 3}]}],
      {i, 1, Length[groups]}
    ];

    plt = ListLinePlot[
      curves,
      PlotStyle -> ({#, Thick} & /@ colors),
      PlotLegends -> labels,
      Frame -> True,
      FrameLabel -> {
        Style["steady coherent photon number N_coh", 14],
        Style[yKey <> "  (QFI rate)", 14]
      },
      PlotRange -> All,
      ScalingFunctions -> {"Log", "Log"},
      ImageSize -> 620,
      opts
    ];

    Print[plt];
    plt
  ]

PlotEfficiencyVsMass[
    rateData_List, direction_String, opts___] :=
  Module[{groups, curvesTotal, curvesPerPhoton, labels, yKey, effKey, plt, colors},
    {yKey, effKey} = If[StringMatchQ[direction, "m" | "M" | "mm" | "Qmm"],
      {"Jmm", "JmmPerPhoton"},
      {"Jgg", "JggPerPhoton"}
    ];
    groups = GatherBy[rateData, #["N"] &];
    curvesTotal = Table[
      SortBy[
        Select[
          ({#["m"], #[yKey]} & /@ group),
          NumericQ[#[[1]]] && NumericQ[#[[2]]] && #[[2]] > 0 &
        ],
        First
      ],
      {group, groups}
    ];
    curvesPerPhoton = Table[
      SortBy[
        Select[
          ({#["m"], #[effKey]} & /@ group),
          NumericQ[#[[1]]] && NumericQ[#[[2]]] && #[[2]] > 0 &
        ],
        First
      ],
      {group, groups}
    ];
    {groups, curvesTotal, curvesPerPhoton} = Transpose @ Select[
      Transpose[{groups, curvesTotal, curvesPerPhoton}],
      Length[#[[2]]] > 0 || Length[#[[3]]] > 0 &
    ];
    colors = ColorSeriesForCount[Length[groups], "LakeColors"];
    labels = Table[
      Row[{"N = ", groups[[i, 1]]["N"]}],
      {i, 1, Length[groups]}
    ];

    plt = <|
      "TotalRatePlot" -> ListLinePlot[
        curvesTotal,
        PlotStyle -> ({#, Thick} & /@ colors),
        PlotLegends -> labels,
        Frame -> True,
        FrameLabel -> {Style["m", 14], Style[yKey, 14]},
        PlotRange -> All,
        ImageSize -> 620,
        opts
      ],
      "PerPhotonRatePlot" -> ListLinePlot[
        curvesPerPhoton,
        PlotStyle -> ({#, Thick} & /@ colors),
        PlotLegends -> labels,
        Frame -> True,
        FrameLabel -> {Style["m", 14], Style[effKey, 14]},
        PlotRange -> All,
        ImageSize -> 620,
        opts
      ]
    |>;

    Print[plt["TotalRatePlot"]];
    Print[plt["PerPhotonRatePlot"]];
    plt
  ]


(* ============================================================
   S10. 多轨迹统计：条件均值的集合均值和方差

   这一模块不计算 FI，只回答“随机轨迹中的期望和方差如何波动”：
      EnsembleMeanOfConditionalMean     E_traj[phi_c(t)]
      EnsembleVarianceOfConditionalMean Var_traj[phi_c(t)]
      MeanConditionalVariance           E_traj[diag Gamma_c(t)]
   ============================================================ *)

ClearAll[EnsembleVariancePath, RunMeanVarianceSimulation];

EnsembleVariancePath[paths_List] :=
  Module[{nTime = Length[paths[[1]]], dim = Length[paths[[1, 1]]]},
    Table[
      Variance[paths[[All, t, j]]],
      {t, 1, nTime}, {j, 1, dim}
    ]
  ]

Options[RunMeanVarianceSimulation] = Join[
  DeleteCases[Options[SimulateSSHMeasurementTrajectory], "Seed" -> _],
  {"Seed" -> $randomSeed, "KeepRecords" -> False}
];

RunMeanVarianceSimulation[
    nTraj_Integer,
    nCell_Integer,
    t1_?NumericQ, t2_?NumericQ,
    gam_?NumericQ, r0_?NumericQ,
    tMax_?NumericQ, nStep_Integer,
    opts:OptionsPattern[]] :=
  Module[{seed = OptionValue[RunMeanVarianceSimulation, {opts}, "Seed"],
          keep = OptionValue[RunMeanVarianceSimulation, {opts}, "KeepRecords"],
          trajOpts, seeds, records, meanPaths, variancePaths,
          assocRules},

    trajOpts = DeleteCases[
      FilterRules[{opts}, Options[SimulateSSHMeasurementTrajectory]],
      "Seed" -> _
    ];

    BlockRandom[
      If[seed =!= Automatic, SeedRandom[seed]];
      seeds = RandomInteger[2^31 - 1, nTraj];
    ];

    records = Table[
      SimulateSSHMeasurementTrajectory[
        nCell, t1, t2, gam, r0, tMax, nStep,
        Sequence @@ trajOpts,
        "Seed" -> seeds[[i]]
      ],
      {i, 1, nTraj}
    ];

    meanPaths = (#["MeanPath"] & /@ records);
    variancePaths = (#["VariancePath"] & /@ records);

    assocRules = {
      "Times" -> records[[1]]["Times"],
      "EnsembleMeanOfConditionalMean" -> Mean[meanPaths],
      "EnsembleVarianceOfConditionalMean" -> EnsembleVariancePath[meanPaths],
      "MeanConditionalVariance" -> Mean[variancePaths],
      "FinalMeanSamples" -> (#[[-1]] & /@ meanPaths),
      "FinalVarianceSamples" -> (#[[-1]] & /@ variancePaths)
    };

    If[TrueQ[keep], assocRules = Join[assocRules, {"Records" -> records}]];
    Association[assocRules]
  ]


(* ============================================================
   S11. 最小演示和常用调用

   如果只想加载函数定义，不想自动跑 demo，可以在 Notebook 里先执行：
      $SSHCMRunDemo = False;
      Get["SSH_continuous_measurement_trajectory_FI.wl"];

   加载后常用命令如下。

   1. 生成一条连续测量随机轨迹，并读出条件期望/方差：

      rec = SimulateSSHMeasurementTrajectory[
        4, 1.0, 0.8, 0.1, 0.5, 20.0, 400,
        "Eta" -> 1.0, "Phase" -> 0.0, "Seed" -> 1234
      ];

   2. 对同一条测量记录计算似然、score 和 delta 收敛检查：

      like = ReplayFilterLikelihood[rec, 1.0, 0.8];
      score = FiniteDifferenceScore[rec, 10^-3];
      deltaScan = ScoreDeltaConvergence[rec];

   3. 用 Monte Carlo 轨迹估计终点经典 FI：

      fi = EstimateClassicalFisher[
        64, 4, 1.0, 0.8, 0.1, 0.5, 20.0, 400,
        "Eta" -> 1.0, "Phase" -> 0.0, "DeltaTheta" -> 10^-3
      ];

   4. 估计经典 FI 随时间的曲线：

      fiCurve = EstimateClassicalFICurve[
        64, 4, 1.0, 0.8, 0.1, 0.5, 20.0, 400,
        "Eta" -> 1.0, "Phase" -> 0.0, "DeltaTheta" -> 10^-3
      ];

   5. 计算 Global QFI 随时间的曲线，并画 Q_mm/Q_gg 的 N-scaling：

      globalCurve = ComputeGlobalQFIMCurve[4, 1.0, 0.8, 0.1, 0.5, 20.0, 80];
      allGlobal = {
        {2, ComputeGlobalQFIMCurve[2, 1.0, 0.8, 0.1, 0.5, 20.0, 80]},
        {4, ComputeGlobalQFIMCurve[4, 1.0, 0.8, 0.1, 0.5, 20.0, 80]}
      };
      PlotNScalingQmm[allGlobal, 20.0];
      PlotNScalingQgg[allGlobal, 20.0];

   6. 同图比较 Global QFI 和经典 FI。注意这是 Monte Carlo 计算，
      nTraj 需要按精度要求增大：

      cmp = RunGlobalClassicalNComparison[
        {2, 4}, 1.0, 0.8, 0.1, 0.5, 20.0, 80, 64,
        "Eta" -> 1.0, "Phase" -> 0.0, "DeltaTheta" -> 10^-3
      ];

   7. 只看随机轨迹中的条件期望和条件方差：

      mv = RunMeanVarianceSimulation[
        64, 4, 1.0, 0.8, 0.1, 0.5, 20.0, 400,
        "Eta" -> 1.0, "Phase" -> 0.0
      ];

   主要返回数组：
      rec["MeanPath"]      has dimensions {nStep+1, 4 nCell}
      rec["VariancePath"]  has dimensions {nStep+1, 4 nCell}
      rec["dY"]            has dimensions {nStep, 2 nCell}
      fi["FisherMatrixTheta1Theta2"] is a 2 x 2 matrix
      fiCurve["FisherCurveTheta1Theta2"] has rows {t,F11,F12,F22}
      globalCurve has rows {t,Q11,Q12,Q22}
    ============================================================ *)

If[!ValueQ[$SSHCMRunDemo], $SSHCMRunDemo = True];

If[TrueQ[$SSHCMRunDemo],
  Print["\n=== SSH continuous-measurement stochastic trajectory demo ==="];
  Print[
    "N=", $N, ", theta1=", $theta1, ", theta2=", $theta2,
    ", gamma=", $gamma, ", eta=", $eta,
    ", phase=", $phase, ", r0=", $r0
  ];
  Print[
    "tMax=", $tMaxTrajectory, ", nStep=", $NtTrajectory,
    ", nTrajFI=", $nTrajFI, ", deltaTheta=", $deltaTheta
  ];

  demoRecord = SimulateSSHMeasurementTrajectory[
    $N, $theta1, $theta2, $gamma, $r0,
    $tMaxTrajectory, $NtTrajectory,
    "Eta" -> $eta, "Phase" -> $phase, "Seed" -> $randomSeed
  ];

  Print["Final ||phi_c|| = ", Norm[demoRecord["FinalMean"]] // N];
  Print[
    "Final variance range = ",
    {Min[Diagonal[demoRecord["FinalCovariance"]]],
     Max[Diagonal[demoRecord["FinalCovariance"]]]} // N
  ];

  demoLike = ReplayFilterLikelihood[demoRecord, $theta1, $theta2];
  Print["Log likelihood at true parameters = ", demoLike["LogLikelihood"] // N];
  Print[
    "Log Radon-Nikodym density at true parameters = ",
    demoLike["LogRadonNikodym"] // N
  ];

  demoScore = FiniteDifferenceScore[demoRecord, $deltaTheta];
  Print["One-trajectory finite-difference score = ", demoScore // N];

  Print["\nEstimating classical FI by Monte Carlo trajectories..."];
  demoFI = EstimateClassicalFisher[
    $nTrajFI, $N, $theta1, $theta2, $gamma, $r0,
    $tMaxTrajectory, $NtTrajectory,
    "Eta" -> $eta, "Phase" -> $phase,
    "DeltaTheta" -> $deltaTheta,
    "Seed" -> $randomSeed + 1
  ];
  Print["Mean score = ", demoFI["MeanScore"] // N];
  Print["Classical FI matrix in (theta1, theta2):"];
  Print[MatrixForm[demoFI["FisherMatrixTheta1Theta2"] // N]];
]
