(* Exact N8 two-particle witness for the actual quartics() coefficients.
   Establishes operator factorization; not a half-filled spectrum test. *)
out = DirectoryName[$InputFileName]; started = AbsoluteTime[];
orbitals = 8; modes = 32; pairs = Subsets[Range[modes], {2}];
index = AssociationThread[(ToString[#, InputForm] & /@ pairs) -> Range[Length[pairs]]];
canonical[i_, j_] := If[i == j, {0, 0}, {Lookup[index, ToString[Sort[{i, j}], InputForm]], Sign[j - i]}];
cg[m_, n_] := Sqrt[Binomial[7, m] Binomial[7, n]/Binomial[14, m + n]];
assemble[kind_] := Module[{rules, target, source, r, flavorTerms},
 flavorTerms = If[kind == "density", Flatten[Table[{f, g, g, f}, {f, 0, 3}, {g, 0, 3}], 1], Flatten[Table[Join[x, y], {x, {{2, 0}, {3, 1}}}, {y, {{0, 2}, {1, 3}}}], 1]];
 rules = Flatten[Table[r = m + n - s; If[0 <= r < 8,
 Table[target = canonical[4 m + fl[[1]] + 1, 4 n + fl[[2]] + 1];
 source = canonical[4 r + fl[[4]] + 1, 4 s + fl[[3]] + 1];
 If[target[[1]] == 0 || source[[1]] == 0, Nothing,
 {target[[1]], source[[1]]} -> cg[m, n] cg[r, s] target[[2]] source[[2]]], {fl, flavorTerms}], Nothing], {m, 0, 7}, {n, 0, 7}, {s, 0, 7}], 3];
 SparseArray[Normal[Merge[rules, Total]], {Length[pairs], Length[pairs]}]
];
qVector[mu_, f_, g_] := Module[{entries, k}, entries = Table[If[m + n - 7 == mu,
 k = canonical[4 m + f + 1, 4 n + g + 1]; If[k[[1]] == 0, Nothing, k[[1]] -> k[[2]] cg[m, n]], Nothing], {m, 0, 7}, {n, 0, 7}];
 Normal[SparseArray[Normal[Merge[Flatten[entries], Total]], {Length[pairs]}]]];
densityDirect = assemble["density"]; pairDirect = assemble["pair"];
densityFactorized = Total[Flatten[Table[With[{v = qVector[mu, f, g]}, 2 SparseArray[Outer[Times, v, v]]], {mu, -7, 7}, {f, 0, 2}, {g, f + 1, 3}], 2]];
pairFactorized = Total[Table[With[{v = 2 (qVector[mu, 0, 2] + qVector[mu, 1, 3])}, SparseArray[Outer[Times, v, v]]/4], {mu, -7, 7}]];
zeroQ[x_] := And @@ (TrueQ[Simplify[#] == 0] & /@ Flatten[Normal[x]]);
checks = <|"N8_Hdensity_factorization_exact" -> zeroQ[densityDirect - densityFactorized], "N8_Hpair_quarter_PdagP_exact" -> zeroQ[pairDirect - pairFactorized], "Hdensity_hermitian" -> zeroQ[densityDirect - Transpose[densityDirect]], "Hpair_hermitian" -> zeroQ[pairDirect - Transpose[pairDirect]]|>;
Print[checks];
Export[FileNameJoin[{out, "h_factorization_results.json"}], <|"checks" -> checks, "N" -> 8, "particle_number" -> 2, "dimension" -> Length[pairs], "elapsed_seconds" -> (AbsoluteTime[] - started), "kernel" -> $Version, "max_memory_used_bytes" -> MaxMemoryUsed[]|>, "RawJSON"];
If[And @@ Values[checks], Print["H_FACTORIZATION_COMPLETE"]; Exit[0], Exit[1]];
