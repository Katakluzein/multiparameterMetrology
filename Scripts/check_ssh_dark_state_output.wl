outDir = FileNameJoin[
  {Directory[], "ssh_dark_state_uniform_drive_outputs", "20260615_113802"}
];

wdxFile = FileNameJoin[{outDir, "dark_state_uniform_drive_data.wdx"}];
mxFile = FileNameJoin[{outDir, "dark_state_uniform_drive_data.mx"}];

data = Import[wdxFile];
Print["WDX head: ", Head[data]];
Print["TimeData length: ", Length[data["TimeData"]]];
Print["GlobalRateData length: ", Length[data["GlobalRateData"]]];
Print["DetectedRateData length: ", Length[data["DetectedRateData"]]];
Print["OverlapData length: ", Length[data["OverlapData"]]];
Print["mSteadyList length: ", Length[data["Parameters"]["mSteadyList"]]];
Print["m points with |m| <= 0.01: ",
  InputForm @ Select[data["Parameters"]["mSteadyList"], Abs[#] <= 0.01 &]
];

Clear[darkStateUniformDriveData];
Get[mxFile];
Print["MX head: ", Head[darkStateUniformDriveData]];
Print["MX GlobalRateData length: ",
  Length[darkStateUniformDriveData["GlobalRateData"]]
];
