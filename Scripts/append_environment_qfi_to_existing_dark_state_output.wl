$SSHDSRunFull = False;

scriptDir = If[
  StringQ[$InputFileName] && $InputFileName =!= "" && FileExistsQ[$InputFileName],
  DirectoryName[$InputFileName],
  Directory[]
];
SetDirectory[scriptDir];
Get["run_ssh_dark_state_uniform_drive_qfi_fi.wl"];

targetDir = If[ValueQ[$SSHDSTargetDir] && StringQ[$SSHDSTargetDir],
  $SSHDSTargetDir,
  FileNameJoin[{Directory[], "ssh_dark_state_uniform_drive_outputs", "20260615_113802"}]
];

dataFile = FileNameJoin[{targetDir, "dark_state_uniform_drive_data.wl"}];
If[! FileExistsQ[dataFile],
  Print["Data file not found: ", dataFile];
  Quit[1]
];

data = Get[dataFile];
params = data["Parameters"];
timeData = data["TimeData"];
globalRateData = data["GlobalRateData"];
environmentTimeDataExisting = Lookup[data, "EnvironmentTimeData", <||>];

If[Length[timeData] == 0 && Length[globalRateData] == 0,
  Print["No time or steady-rate data found in: ", targetDir];
  Quit[1]
];

environmentTimeData = If[AssociationQ[timeData] && Length[timeData] > 0,
  Association @ KeyValueMap[
    (#1 -> Table[
      Module[{rec = #2[[k]], environment},
        environment = ComputeEnvironmentQFICurveDark[
          rec["N"], rec["Parity"], rec["m"],
          params["GammaB"], params["DarkLeakFraction"], params["r0"],
          params["tMax"], params["nStep"], deltaTheta
        ];
        Join[rec, <|"EnvironmentCurve" -> environment|>]
      ],
      {k, 1, Length[#2]}
    ]) &,
    timeData
  ],
  Association @ Table[
    parity -> Table[
      Module[{global, environment},
        global = ComputeGlobalQFICurveDark[
          params["NTime"], parity, mv,
          params["GammaB"], params["DarkLeakFraction"], params["r0"],
          params["tMax"], params["nStep"]
        ];
        environment = ComputeEnvironmentQFICurveDark[
          params["NTime"], parity, mv,
          params["GammaB"], params["DarkLeakFraction"], params["r0"],
          params["tMax"], params["nStep"], deltaTheta
        ];
        <|"Parity" -> parity, "N" -> params["NTime"], "m" -> mv,
          "GlobalCurve" -> global, "EnvironmentCurve" -> environment|>
      ],
      {mv, params["mTimeList"]}
    ],
    {parity, {"odd", "even"}}
  ]
];

environmentRateData = If[ListQ[globalRateData] && Length[globalRateData] > 0,
  ComputeEnvironmentQFIRateDark[
      #["N"], #["Parity"], #["m"],
      params["GammaB"], params["DarkLeakFraction"], params["r0"], deltaTheta
    ] & /@ globalRateData,
  Lookup[data, "EnvironmentRateData", {}]
];

updatedData = Join[data, <|
  "TimeData" -> If[AssociationQ[timeData] && Length[timeData] > 0, environmentTimeData, timeData],
  "EnvironmentTimeData" -> environmentTimeData,
  "EnvironmentRateData" -> environmentRateData
|>];

Export[FileNameJoin[{targetDir, "dark_state_uniform_drive_data.wl"}], updatedData];
Export[FileNameJoin[{targetDir, "dark_state_uniform_drive_data.wdx"}], updatedData];
darkStateUniformDriveData = updatedData;
DumpSave[FileNameJoin[{targetDir, "dark_state_uniform_drive_data.mx"}],
  darkStateUniformDriveData];

Do[
  If[AssociationQ[environmentTimeData] && KeyExistsQ[environmentTimeData, parity] &&
      Length[environmentTimeData[parity]] > 0,
    Export[FileNameJoin[{targetDir, parity <> "_environment_qfi_vs_t_m_scan.png"}],
      PlotEnvironmentTimeScan[environmentTimeData[parity], parity],
      ImageResolution -> 180]
  ];
  If[ListQ[environmentRateData] && Length[environmentRateData] > 0,
    Export[FileNameJoin[{targetDir, parity <> "_steady_environment_qfi_rate_vs_m_N_scan.png"}],
      PlotRateScan[environmentRateData, parity, "Jmm", "steady Environment QFI rate J_mm"],
      ImageResolution -> 180]
  ],
  {parity, {"odd", "even"}}
];

Print["Appended environment QFI data and plots in: ", targetDir];
