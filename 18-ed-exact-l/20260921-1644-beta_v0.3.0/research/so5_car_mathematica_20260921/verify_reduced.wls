(* Closed matrix-element kernels and direct total-L four-particle Gram on N8.
   Sparse Fock expansion below is an independent test witness only. *)
keepKernel = True; Get[FileNameJoin[{DirectoryName[$InputFileName], "verify_car.wls"}]];
reducedStart = AbsoluteTime[];
ClearAll[oneElement, pairElement];
oneElement[as_, bs_, t_] := Sum[overlap[as, ReplacePart[bs, i -> (t.bs[[i]] + bs[[i]].Transpose[t])]], {i, Length[bs]}];
pairElement[as_, bs_, u_, v_] := Module[{n = Length[bs]},
 Sum[contract[v, bs[[i]]] overlap[as, Prepend[Delete[bs, i], u]], {i, n}] -
 Sum[overlap[as, Prepend[Prepend[Delete[bs, {{i}, {j}}],
   bs[[i]].ConjugateTranspose[v].bs[[j]] + bs[[j]].ConjugateTranspose[v].bs[[i]]], u]], {i, 1, n - 1}, {j, i + 1, n}]
];
braMatrices = {a, b}; ketMatrices = {b, b};
braVector = pairOp[a].pairOp[b].vacuum; ketVector = pairOp[b].pairOp[b].vacuum;
record["onebody_matrix_element_exact", oneElement[braMatrices, ketMatrices, t] == Conjugate[braVector].oneBody[t].ketVector];
twoOneBodyElement[as_, bs_, t_, u_] := Sum[oneElement[as, ReplacePart[bs, i -> (u.bs[[i]] + bs[[i]].Transpose[u])], t], {i, Length[bs]}];
record["two_onebody_matrix_element_exact", twoOneBodyElement[braMatrices, ketMatrices, t, ConjugateTranspose[t]] == Conjugate[braVector].oneBody[t].oneBody[ConjugateTranspose[t]].ketVector];
record["pair_scattering_matrix_element_exact", pairElement[braMatrices, ketMatrices, a, b] == Conjugate[braVector].pairOp[a].ConjugateTranspose[pairOp[b]].ketVector];
(* Quartic ci^dag cj^dag ck cl = Pdag[Eij] P[Elk]. *)
elementary[i_, j_] := Outer[Times, UnitVector[d, i], UnitVector[d, j]] - Outer[Times, UnitVector[d, j], UnitVector[d, i]];
record["quartic_order_and_sign_exact", pairElement[braMatrices, ketMatrices, elementary[1, 3], elementary[6, 2]] == Conjugate[braVector].creators[[1]].creators[[3]].annihilators[[2]].annihilators[[6]].ketVector];
orbital[l_, mu_] := orbital[l, mu] = Table[If[m + n - 7 == mu, ClebschGordan[{7/2, m - 7/2}, {7/2, n - 7/2}, {l, mu}], 0], {m, 0, 7}, {n, 0, 7}];
fourOverlap[a_, b_, c_, d_] := 64 (Tr[ConjugateTranspose[a].c] Tr[ConjugateTranspose[b].d] + Tr[ConjugateTranspose[a].d] Tr[ConjugateTranspose[b].c] - Tr[ConjugateTranspose[a].c.ConjugateTranspose[b].d]);
record["32_to_8_matrix_factorization", Simplify[fourOverlap[orbital[1, 1], orbital[3, 0], orbital[3, 1], orbital[5, 0]] - overlap[{pairMatrix[1, 1], pairMatrix[3, 0]}, {pairMatrix[3, 1], pairMatrix[5, 0]}]] == 0];
orbitalOverlap[{}, {}] = 1;
orbitalOverlap[as_List, bs_List] := Module[{first = First[as], rest = Rest[as], n = Length[bs]}, Simplify[
 Sum[8 Tr[ConjugateTranspose[first].bs[[i]]] orbitalOverlap[rest, Delete[bs, i]], {i, n}] -
 Sum[orbitalOverlap[rest, Prepend[Delete[bs, {{i}, {j}}], 4 (bs[[i]].ConjugateTranspose[first].bs[[j]] + bs[[j]].ConjugateTranspose[first].bs[[i]])]], {i, 1, n - 1}, {j, i + 1, n}]]];
record["N8_six_particle_8x8_recursion_exact", Simplify[orbitalOverlap[orbital @@@ cases[[3]], orbital @@@ cases[[4]]] - inner[states[[3]], states[[4]]]] == 0];
channels = Select[Tuples[{1, 3, 5, 7}, 2], Abs[#[[1]] - #[[2]]] <= 2 <= Total[#] &];
couplingTerms[{la_, lb_}, magnetic_] := Table[If[Abs[magnetic - ma] <= lb,
 With[{coefficient = ClebschGordan[{la, ma}, {lb, magnetic - ma}, {2, magnetic}]},
 If[coefficient == 0, Nothing, {coefficient, la, ma, lb, magnetic - ma}]], Nothing], {ma, -la, la}];
gramElement[x_, y_] := Simplify[Total[Flatten[Table[c[[1]] e[[1]] fourOverlap[orbital[c[[2]], c[[3]]], orbital[c[[4]], c[[5]]], orbital[e[[2]], e[[3]]], orbital[e[[4]], e[[5]]]], {c, x}, {e, y}]]]];
gramForM[magnetic_] := Module[{terms = couplingTerms[#, magnetic] & /@ channels}, Table[gramElement[x, y], {x, terms}, {y, terms}]];
gramSeconds = AbsoluteTiming[gram2 = gramForM[2]; gram0 = gramForM[0];][[1]];
record["N8_four_particle_L2_M_independent_exact", zeroQ[gram2 - gram0]];
record["N8_four_particle_Gram_Hermitian_exact", zeroQ[gram2 - ConjugateTranspose[gram2]]];
(* Exact independent character count for partitions (2,2) and (4). *)
schur[shape_, q_] := Module[{height, hook}, Expand[Cancel[q^Sum[(i - 1) shape[[i]], {i, Length[shape]}] Times @@ Flatten[Table[
 height = Count[shape, x_ /; x >= j]; hook = shape[[i]] - j + height - i + 1;
 (1 - q^(8 + j - i))/(1 - q^hook), {i, Length[shape]}, {j, shape[[i]]}]]]]];
character = schur[{2, 2}, q] + schur[{4}, q];
expectedRank = Coefficient[character, q, 16] - Coefficient[character, q, 17];
gramRank = MatrixRank[gram2]; record["N8_four_particle_L2_rank_matches_character", gramRank == expectedRank];
record["N8_Gram_exact_characteristic_polynomial", Expand[CharacteristicPolynomial[gram2, z] - z^3 (z - 160)^4 (z - 64)^3] == 0];
(* Fock witness only for the first coupled channel, including exchange terms. *)
firstTerms = couplingTerms[First[channels], 2];
coupledWitness = Merge[Table[Map[term[[1]] # &, wedgeState[{pairMatrix[term[[2]], term[[3]]], pairMatrix[term[[4]], term[[5]]]}]], {term, firstTerms}], Simplify[Total[#]] &];
record["N8_coupled_Gram_entry_Fock_exact", Simplify[inner[coupledWitness, coupledWitness] - gram2[[1, 1]]] == 0];
(* Gram-Schmidt acts on only ten coupled-channel coefficients, not Fock rows. *)
orthogonalCoefficients = {};
Do[v = UnitVector[Length[channels], k];
 Do[v = Simplify[v - w (Conjugate[w].gram2.v)], {w, orthogonalCoefficients}];
 normSquared = Simplify[Conjugate[v].gram2.v];
 If[normSquared != 0, AppendTo[orthogonalCoefficients, Simplify[v/Sqrt[normSquared]]]], {k, Length[channels]}];
coefficientMatrix = Transpose[orthogonalCoefficients];
record["N8_direct_seven_state_orthonormal_basis", Length[orthogonalCoefficients] == 7 && zeroQ[ConjugateTranspose[coefficientMatrix].gram2.coefficientMatrix - IdentityMatrix[7]]];
Put[<|"channels" -> channels, "coefficients" -> coefficientMatrix, "particle_number" -> 4, "N" -> 8, "L" -> 2, "SO5" -> "singlet", "C_projected" -> False|>, FileNameJoin[{out, "direct_four_particle_basis.wl"}]];
Export[FileNameJoin[{out, "direct_four_particle_basis.csv"}], Map[ToString[#, InputForm] &, coefficientMatrix, {2}], "CSV"];
Export[FileNameJoin[{out, "direct_four_particle_basis_float64.csv"}], N[coefficientMatrix], "CSV"];
Export[FileNameJoin[{out, "four_particle_L2_gram_float64.csv"}], N[gram2], "CSV"];
Export[FileNameJoin[{out, "reduced_results.json"}], <|"checks" -> checks, "channels" -> channels, "exact_rank" -> gramRank, "character_rank" -> expectedRank, "gram_eigenvalues_40digits" -> ToString[N[Eigenvalues[gram2], 40], InputForm], "gram_seconds" -> gramSeconds, "elapsed_seconds" -> (AbsoluteTime[] - reducedStart), "kernel" -> $Version, "max_memory_used_bytes" -> MaxMemoryUsed[]|>, "RawJSON"];
Export[FileNameJoin[{out, "four_particle_L2_gram.csv"}], Map[ToString[#, InputForm] &, gram2, {2}], "CSV"];
Put[<|"channels" -> channels, "M2" -> gram2, "M0" -> gram0|>, FileNameJoin[{out, "four_particle_L2_gram.wl"}]];
If[And @@ Values[checks], Print["REDUCED_KERNEL_COMPLETE"]; Exit[0], Exit[1]];
