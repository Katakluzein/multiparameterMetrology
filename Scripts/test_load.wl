Print["Testing SSH_Nscan.wl load..."];
Check[(Get["SSH_Nscan.wl"]; True, 
  Print["ERROR: ", $MessageList]; 
  False]
];
Print["If you see this, load succeeded."];
Quit[];
