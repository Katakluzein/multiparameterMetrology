$SSHDSRunFull = True;
$SSHDSComputeTimeCurves = False;
$SSHDSComputeSteadyScans = True;
$SSHDSOutDir = FileNameJoin[
  {Directory[], "ssh_dark_state_uniform_drive_outputs", "20260615_113802"}
];
Get["run_ssh_dark_state_uniform_drive_qfi_fi.wl"];
