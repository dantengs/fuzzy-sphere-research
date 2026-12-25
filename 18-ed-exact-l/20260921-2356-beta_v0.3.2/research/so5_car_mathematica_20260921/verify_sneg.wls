(* SNEG is loaded from a pinned local source copy, not installed globally. *)
snegOutputDirectory = DirectoryName[$InputFileName]; started = AbsoluteTime[];
Get[FileNameJoin[{snegOutputDirectory, "vendor", "sneg.m"}]];
snegfermionoperators[f]; ordering[f] = EMPTY;
dim = 4;
antisymmetric[prefix_] := Table[Which[i < j, Symbol[prefix <> ToString[i] <> ToString[j]], i > j, -Symbol[prefix <> ToString[j] <> ToString[i]], True, 0], {i, dim}, {j, dim}];
a = antisymmetric["aa"]; b = antisymmetric["bb"];
t = Table[Symbol["tt" <> ToString[i] <> ToString[j]], {i, dim}, {j, dim}];
variables = DeleteDuplicates[Cases[{a, b, t}, s_Symbol /; Context[s] == "Global`", Infinity]];
Apply[snegcomplexconstants, variables];
pdag[m_] := Sum[m[[i, j]] nc[f[CR, i], f[CR, j]], {i, 1, dim - 1}, {j, i + 1, dim}];
q[m_] := Sum[m[[i, j]] nc[f[CR, i], f[AN, j]], {i, dim}, {j, dim}];
pairRemainder = Expand[commutator[conj[pdag[a]], pdag[b]] - Tr[ConjugateTranspose[a].b]/2 + q[b.ConjugateTranspose[a]]];
oneRemainder = Expand[commutator[q[t], pdag[b]] - pdag[t.b + b.Transpose[t]]];
checks = <|"symbolic_pair_commutator" -> TrueQ[pairRemainder == 0], "symbolic_onebody_pair_commutator" -> TrueQ[oneRemainder == 0]|>;
Print[checks];
Export[FileNameJoin[{snegOutputDirectory, "sneg_results.json"}], <|"kernel" -> $Version, "sneg_version" -> $SnegVersion, "checks" -> checks, "independent_symbolic_complex_coefficients" -> Length[variables], "pair_remainder" -> ToString[pairRemainder, InputForm], "onebody_remainder" -> ToString[oneRemainder, InputForm], "elapsed_seconds" -> (AbsoluteTime[] - started)|>, "RawJSON"];
If[And @@ Values[checks], Print["SNEG_SYMBOLIC_COMPLETE"]; Exit[0], Exit[1]];
