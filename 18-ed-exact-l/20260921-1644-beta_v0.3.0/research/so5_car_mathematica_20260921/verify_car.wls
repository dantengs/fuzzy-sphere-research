(* Exact CAR and overlap tests. N8 means 32 one-particle modes, j=7/2.
   Pdag[A]=1/2 Sum[Aij ci^dag cj^dag]; A is antisymmetric.
   No complete half-filled basis or Hamiltonian is constructed here. *)
ClearAll[create, pairOp, oneBody, overlap, contract, pairMatrix, wedgeState, pairTerms, inner];
out = DirectoryName[$InputFileName]; started = AbsoluteTime[];
checks = <||>; record[name_, value_] := (AssociateTo[checks, name -> TrueQ[value]]; Print[name, ": ", value]);
create[d_, k_] := SparseArray[Table[
  If[BitGet[s, k - 1] == 0,
    {s + 2^(k - 1) + 1, s + 1} -> (-1)^DigitCount[BitAnd[s, 2^(k - 1) - 1], 2, 1], Nothing],
  {s, 0, 2^d - 1}], {2^d, 2^d}];
d = 6; creators = Table[create[d, k], {k, d}]; annihilators = ConjugateTranspose /@ creators;
pairOp[a_] := Sum[a[[i, j]] creators[[i]].creators[[j]], {i, 1, d - 1}, {j, i + 1, d}];
oneBody[t_] := Sum[t[[i, j]] creators[[i]].annihilators[[j]], {i, d}, {j, d}];
zeroQ[x_] := And @@ (TrueQ[Simplify[#] == 0] & /@ Flatten[Normal[x]]);
SeedRandom[52021]; raw = RandomInteger[{-2, 2}, {d, d}] + I RandomInteger[{-2, 2}, {d, d}]; a = raw - Transpose[raw];
raw = RandomInteger[{-2, 2}, {d, d}] + I RandomInteger[{-2, 2}, {d, d}]; b = raw - Transpose[raw];
t = RandomInteger[{-2, 2}, {d, d}] + I RandomInteger[{-2, 2}, {d, d}];
pa = ConjugateTranspose[pairOp[a]]; pb = pairOp[b]; e = oneBody[t];
record["CAR_all_36", And @@ Flatten[Table[zeroQ[annihilators[[i]].creators[[j]] + creators[[j]].annihilators[[i]] - KroneckerDelta[i, j] IdentityMatrix[2^d]], {i, d}, {j, d}]]];
record["pair_commutator_complex_exact", zeroQ[pa.pb - pb.pa - (Tr[ConjugateTranspose[a].b]/2 IdentityMatrix[2^d] - oneBody[b.ConjugateTranspose[a]])]];
record["onebody_pair_complex_exact", zeroQ[e.pb - pb.e - pairOp[t.b + b.Transpose[t]]]];
contract[a_, b_] := Tr[ConjugateTranspose[a].b]/2;
overlap[{}, {}] = 1;
overlap[as_List, bs_List] := Module[{first = First[as], rest = Rest[as], n = Length[bs], singles, exchanges},
  singles = Sum[contract[first, bs[[i]]] overlap[rest, Delete[bs, i]], {i, n}];
  exchanges = Sum[overlap[rest, Prepend[Delete[bs, {{i}, {j}}],
      bs[[i]].ConjugateTranspose[first].bs[[j]] + bs[[j]].ConjugateTranspose[first].bs[[i]]]],
    {i, 1, n - 1}, {j, i + 1, n}];
  Simplify[singles - exchanges]
];
vacuum = UnitVector[2^d, 1];
record["three_pair_complex_exact", overlap[{a, b, a}, {b, a, b}] == Conjugate[pairOp[a].pairOp[b].pairOp[a].vacuum].(pairOp[b].pairOp[a].pairOp[b].vacuum)];
symplecticJ = {{0, 0, 1, 0}, {0, 0, 0, 1}, {-1, 0, 0, 0}, {0, -1, 0, 0}};
(* Factor two is necessary to reproduce the project's ordered double sum. *)
pairMatrix[l_, mu_] := pairMatrix[l, mu] = 2 KroneckerProduct[Table[
  If[m + n - 7 == mu, ClebschGordan[{7/2, m - 7/2}, {7/2, n - 7/2}, {l, mu}], 0], {m, 0, 7}, {n, 0, 7}], symplecticJ];
record["N8_allowed_pair_antisymmetry", And @@ Flatten[Table[zeroQ[pairMatrix[l, mu] + Transpose[pairMatrix[l, mu]]], {l, {1, 3, 5, 7}}, {mu, -l, l}]]];
record["N8_pair_norm_squared_8", And @@ Flatten[Table[Simplify[contract[pairMatrix[l, mu], pairMatrix[l, mu]]] == 8, {l, {1, 3, 5, 7}}, {mu, -l, l}]]];
pairTerms[a_] := Flatten[Table[If[a[[i, j]] == 0, Nothing, {2^(i - 1) + 2^(j - 1), a[[i, j]]}], {i, 1, 31}, {j, i + 1, 32}], 1];
wedgeState[matrices_] := Fold[Function[{state, matrix}, Module[{terms, contributions},
  terms = pairTerms[matrix];
  contributions = Flatten[Table[If[BitAnd[entry[[1]], term[[1]]] != 0, Nothing,
    With[{occupied = Select[Range[0, 31], BitGet[entry[[1]], #] == 1 &]},
      (entry[[1]] + term[[1]]) -> entry[[2]] term[[2]] (-1)^Total[DigitCount[BitAnd[term[[1]], 2^# - 1], 2, 1] & /@ occupied]]],
    {entry, List @@@ Normal[state]}, {term, terms}], 1];
  Select[Map[Simplify, Merge[contributions, Total]], # != 0 &]
]], <|0 -> 1|>, matrices];
inner[x_, y_] := Simplify[Total[KeyValueMap[Conjugate[#2] Lookup[y, #1, 0] &, x]]];
cases = {{{1, 1}, {3, 0}}, {{3, 1}, {5, 0}}, {{1, 1}, {3, 0}, {5, 0}}, {{3, 1}, {3, 0}, {3, 0}}};
states = (wedgeState[pairMatrix @@@ #] &) /@ cases;
rows = {};
Do[If[Length[cases[[i]]] == Length[cases[[j]]],
  recurrence = overlap[pairMatrix @@@ cases[[i]], pairMatrix @@@ cases[[j]]];
  witness = inner[states[[i]], states[[j]]];
  record["N8_overlap_" <> ToString[i] <> "_" <> ToString[j], Simplify[recurrence - witness] == 0];
  AppendTo[rows, <|"bra" -> cases[[i]], "ket" -> cases[[j]], "recurrence_exact" -> ToString[recurrence, InputForm], "fock_exact" -> ToString[witness, InputForm]|>]], {i, 4}, {j, i, 4}];
record["N8_Pauli_third_power_zero", overlap[ConstantArray[pairMatrix[7, 7], 3], ConstantArray[pairMatrix[7, 7], 3]] == 0];
Export[FileNameJoin[{out, "results.json"}], <|"kernel" -> $Version, "checks" -> checks, "overlaps" -> rows, "fock_support_sizes" -> (Length /@ states), "elapsed_seconds" -> (AbsoluteTime[] - started), "max_memory_used_bytes" -> MaxMemoryUsed[], "scope" -> "Exact CAR on six modes and N8-shell four/six-particle overlaps; not half-filled N8 acceptance"|>, "RawJSON"];
Put[<|"checks" -> checks, "overlaps" -> rows|>, FileNameJoin[{out, "exact_results.wl"}]];
If[And @@ Values[checks], Print["LOCAL_ALGEBRA_COMPLETE"]; If[!TrueQ[keepKernel], Exit[0]], Exit[1]];
