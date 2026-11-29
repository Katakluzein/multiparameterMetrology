(* ::Package:: *)

(* Replot existing dark-state uniform-drive data without recomputing QFI/FI. *)

$SSHDSRunFull = False;

scriptDir = If[
  StringQ[$InputFileName] && $InputFileName =!= "" && FileExistsQ[$InputFileName],
  DirectoryName[$InputFileName],
  Directory[]
];
SetDirectory[scriptDir];
Get["run_ssh_dark_state_uniform_drive_qfi_fi.wl"];

replotDir = If[ValueQ[$SSHDSReplotDir] && StringQ[$SSHDSReplotDir],
  $SSHDSReplotDir,
  Module[{root = FileNameJoin[{Directory[], "ssh_dark_state_uniform_drive_outputs"}],
      dirs},
    dirs = Select[FileNames["*", root], DirectoryQ];
    dirs = Select[dirs, FileExistsQ[FileNameJoin[{#, "dark_state_uniform_drive_data.wl"}]] &];
    If[Length[dirs] == 0,
      Print["No existing output directories with dark_state_uniform_drive_data.wl found under ", root];
      Quit[1]
    ];
    First @ Reverse @ SortBy[dirs, FileDate]
  ]
];

dataFile = FileNameJoin[{replotDir, "dark_state_uniform_drive_data.wl"}];
If[! FileExistsQ[dataFile],
  Print["Data file not found: ", dataFile];
  Quit[1]
];

data = Get[dataFile];
timeData = data["TimeData"];

Do[
  Export[
    FileNameJoin[{replotDir, parity <> "_qfi_fi_vs_t_m_scan.png"}],
    PlotCombinedTimeScan[timeData[parity], parity],
    ImageResolution -> 180
  ],
  {parity, {"odd", "even"}}
];

Print["Replotted combined QFI/FI time scans in: ", replotDir];
