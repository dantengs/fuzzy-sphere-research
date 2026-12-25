(* Independent occupation-polynomial character vs Julia mode-by-mode DP.
   All SO(5) labels, including zero multiplicities, at L=0,1,2. *)
ClearAll[q, x, y, z, occupationPolynomial, canonicalWeightPolynomial, weightPolynomial];
outputDirectory = DirectoryName[$InputFileName];
reference = Import[FileNameJoin[{outputDirectory, "all_blocks.json"}], "RawJSON"];
key[n_, ell_, a_, b_] := ToString[{n, ell, a, b}, InputForm];
referenceRows = Association[Table[key[r["N"], r["L"], r["highest_weight_a"], r["highest_weight_b"]] -> r, {r, reference["rows"]}]];
roots = {{1, -1}, {0, 2}, {1, 1}, {2, 0}};
weylTerms = Prepend[Table[{Total[Pick[roots, IntegerDigits[mask, 2, 4], 1]], (-1)^DigitCount[mask, 2, 1]}, {mask, 1, 15}], {{0, 0}, 1}];
modeWeight[i_, n_] := {2 Quotient[i - 1, 4] - (n - 1), {1, 0, -1, 0}[[Mod[i - 1, 4] + 1]], {0, 1, 0, -1}[[Mod[i - 1, 4] + 1]]};
cImage[i_, n_] := 4 (n - 1 - Quotient[i - 1, 4]) + Mod[i - 1 + 2, 4] + 1;
cPhase[occupied_, n_] := Module[{ordered = Sort[occupied], images, inversions},
 images = cImage[#, n] & /@ ordered;
 inversions = Sum[Boole[images[[i]] > images[[j]]], {i, Length[images]}, {j, i + 1, Length[images]}];
 (-1)^(inversions + Total[images - 1] + Total[(Quotient[# - 1, 4] + Boole[Mod[# - 1, 4] < 2]) & /@ ordered])];
monomial[weight_] := z^weight[[1]] x^weight[[2]] y^weight[[3]];
cCharacter[n_] := Module[{pairs, base, constant, signs, double},
 pairs = Select[Table[{i, cImage[i, n]}, {i, 4 n}], #[[1]] < #[[2]] &];
 base = pairs[[All, 2]]; constant = cPhase[base, n];
 signs = Table[cPhase[ReplacePart[base, k -> pairs[[k, 1]]], n]/constant, {k, Length[pairs]}];
 Do[double = ReplacePart[base, {i -> pairs[[i, 1]], j -> pairs[[j, 1]]}];
 If[cPhase[double, n] != constant signs[[i]] signs[[j]], Exit[1]], {i, Length[pairs]}, {j, i + 1, Length[pairs]}];
 Expand[z^(n^2) x^n y^n constant Times @@ Table[monomial[modeWeight[pairs[[k, 2]], n]] + signs[[k]] monomial[modeWeight[pairs[[k, 1]], n]], {k, Length[pairs]}]]
];
checks = {};
Do[
 started = AbsoluteTime[];
 Clear[occupationPolynomial, canonicalWeightPolynomial, weightPolynomial];
 (* f_k counts one-flavour k-particle occupations by sum of orbital indices. *)
 singleFlavor = ConstantArray[0, n + 1]; singleFlavor[[1]] = 1;
 Do[Do[singleFlavor[[k + 1]] = Expand[singleFlavor[[k + 1]] + q^m singleFlavor[[k]]], {k, m + 1, 1, -1}], {m, 0, n - 1}];
 occupationPolynomial[counts_List] := occupationPolynomial[counts] = Expand[Times @@ (singleFlavor[[# + 1]] & /@ counts)];
 canonicalWeightPolynomial[a_, b_] := canonicalWeightPolynomial[a, b] = If[a > n || OddQ[a + b], 0,
  Total[Table[With[{other = n - k - (a + b)/2}, If[0 <= k + a <= n && 0 <= other <= n && 0 <= other + b <= n,
     occupationPolynomial[Sort[{k + a, k, other + b, other}]], 0]], {k, 0, n}]]];
 weightPolynomial[a_, b_] := canonicalWeightPolynomial @@ Sort[Abs[{a, b}], Greater];
 cp = cCharacter[n];
 cWeight[m_, a_, b_] := Coefficient[Coefficient[Coefficient[cp, z, n^2 + m], x, n + a], y, n + b];
 checked = 0; nonzero = 0; exported = {};
 Do[
  poly = Total[Table[term[[2]] weightPolynomial[a + term[[1, 1]], b + term[[1, 2]]], {term, weylTerms}]];
  multiplicity = Coefficient[poly, q, n (n - 1) + ell] - Coefficient[poly, q, n (n - 1) + ell + 1];
  cTrace = Total[Table[term[[2]] (cWeight[2 ell, a + term[[1, 1]], b + term[[1, 2]]] - cWeight[2 ell + 2, a + term[[1, 1]], b + term[[1, 2]]]), {term, weylTerms}]];
  row = Lookup[referenceRows, key[n, ell, a, b], <|"SO_only_matrix_dimension" -> 0, "C_trace_in_multiplicity_space" -> 0|>];
  If[!TrueQ[multiplicity == row["SO_only_matrix_dimension"] && cTrace == row["C_trace_in_multiplicity_space"]], Print["MISMATCH ", {n, ell, a, b, multiplicity, cTrace}, " ", row]; Exit[2]];
  checked++; If[multiplicity > 0, nonzero++];
  AppendTo[exported, <|"L" -> ell, "highest_weight" -> {a, b}, "multiplicity" -> multiplicity, "C_trace" -> cTrace|>],
  {ell, 0, 2}, {a, 0, n}, {b, 0, a}];
 Export[FileNameJoin[{outputDirectory, "mathematica_N" <> ToString[n] <> ".json"}], exported, "RawJSON"];
 AppendTo[checks, <|"N" -> n, "labels_checked_including_zeros" -> checked, "nonzero_SO_blocks" -> nonzero, "all_multiplicities_and_C_traces_agree" -> True, "seconds" -> (AbsoluteTime[] - started)|>];
 Print[Last[checks]],
 {n, {9, 10, 11, 12}}];
Export[FileNameJoin[{outputDirectory, "mathematica_verification.json"}], <|"kernel" -> $Version, "checks" -> checks, "status" -> "ALL_BLOCKS_EXACT_AGREEMENT"|>, "RawJSON"];
Print["ALL_BLOCKS_VERIFIED"]; Exit[0];
