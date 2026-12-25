Get[FileNameJoin[{DirectoryName[$InputFileName], "derive.wl"}]];
If[TrueQ[allChecks], Exit[0], Exit[1]];
