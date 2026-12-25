(* Independent exact character calculation in Mathematica. No H or eigensolver.
   Fock C convention is copied mathematically from transform_C, not fitted to counts. *)
ClearAll[schur, modeWeight, cImage, cPhase, cCharacter, z, x, y, q];
outputDirectory = DirectoryName[$InputFileName];
schur[shape_, n_, variable_] := Module[{height, hook},
 Expand[Cancel[variable^Sum[(i - 1) shape[[i]], {i, Length[shape]}] Times @@ Flatten[Table[
 height = Count[shape, u_ /; u >= j]; hook = shape[[i]] - j + height - i + 1;
 (1 - variable^(n + j - i))/(1 - variable^hook), {i, Length[shape]}, {j, shape[[i]]}]]]]];
modeWeight[i_, n_] := {2 Quotient[i - 1, 4] - (n - 1), {1, 0, -1, 0}[[Mod[i - 1, 4] + 1]], {0, 1, 0, -1}[[Mod[i - 1, 4] + 1]]};
cImage[i_, n_] := 4 (n - 1 - Quotient[i - 1, 4]) + Mod[i - 1 + 2, 4] + 1;
cPhase[occupied_, n_] := Module[{ordered = Sort[occupied], images, inversions},
 images = cImage[#, n] & /@ ordered;
 inversions = Sum[Boole[images[[i]] > images[[j]]], {i, Length[images]}, {j, i + 1, Length[images]}];
 (-1)^(inversions + Total[images - 1] + Total[(Quotient[# - 1, 4] + Boole[Mod[# - 1, 4] < 2]) & /@ ordered])];
monomial[weight_] := z^weight[[1]] x^weight[[2]] y^weight[[3]];
cCharacter[n_] := Module[{pairs, base, constant, signs, swapped, double, polynomial},
 pairs = Select[Table[{i, cImage[i, n]}, {i, 4 n}], #[[1]] < #[[2]] &];
 base = pairs[[All, 2]]; constant = cPhase[base, n];
 signs = Table[cPhase[ReplacePart[base, k -> pairs[[k, 1]]], n]/constant, {k, Length[pairs]}];
 (* Fermion phase is quadratic in occupations. Every quadratic coefficient
    vanishes here; single/double flips therefore establish product factorization. *)
 Do[double = ReplacePart[base, {i -> pairs[[i, 1]], j -> pairs[[j, 1]]}];
 If[cPhase[double, n] != constant signs[[i]] signs[[j]], Print["NONFACTORIZING_C_PHASE"]; Exit[1]],
 {i, Length[pairs]}, {j, i + 1, Length[pairs]}];
 polynomial = constant Times @@ Table[monomial[modeWeight[pairs[[k, 2]], n]] + signs[[k]] monomial[modeWeight[pairs[[k, 1]], n]], {k, Length[pairs]}];
 Expand[z^(n^2) x^n y^n polynomial]
];
roots = {{1, -1}, {0, 2}, {1, 1}, {2, 0}};
weylTerms = Table[{Total[Pick[roots, IntegerDigits[mask, 2, 4], 1]], (-1)^DigitCount[mask, 2, 1]}, {mask, 1, 15}];
weylTerms = Prepend[weylTerms, {{0, 0}, 1}];
rows = Table[Module[{start = AbsoluteTime[], orbitalCharacter, singletCount, cp, cWeight, cTrace, plus, minus, old},
 orbitalCharacter = Total[Table[schur[Join[ConstantArray[4, a], ConstantArray[2, n - 2 a]], n, q], {a, 0, Floor[n/2]}]];
 singletCount = Coefficient[orbitalCharacter, q, n (n - 1) + 2] - Coefficient[orbitalCharacter, q, n (n - 1) + 3];
 cp = cCharacter[n];
 cWeight[m_, a_, b_] := Coefficient[Coefficient[Coefficient[cp, z, n^2 + m], x, n + a], y, n + b];
 cTrace = Total[Table[term[[2]] (cWeight[4, Sequence @@ term[[1]]] - cWeight[6, Sequence @@ term[[1]]]), {term, weylTerms}]];
 plus = (singletCount + cTrace)/2; minus = (singletCount - cTrace)/2;
 old = Import[FileNameJoin[{outputDirectory, "dimensions_N" <> ToString[n] <> ".json"}], "RawJSON"];
 If[!TrueQ[singletCount == old["singlet_before_C"] && cTrace == old["C_trace_in_L2_singlet"] && plus == old["stress_singlet"]], Print["COUNT_MISMATCH ", n, " ", {singletCount, cTrace, plus}]; Exit[2]];
 Print["N=", n, " singlet=", singletCount, " Ctrace=", cTrace, " C+=", plus];
 <|"N" -> n, "singlet_before_C" -> singletCount, "C_trace" -> cTrace, "C_plus" -> plus, "C_minus" -> minus, "seconds" -> (AbsoluteTime[] - start)|>
], {n, {4, 6, 8, 9, 10}}];
(* X1/X2/X preserve J and hence act trivially on all singlets. *)
jMatrix = {{0, 0, 1, 0}, {0, 0, 0, 1}, {-1, 0, 0, 0}, {0, -1, 0, 0}};
signedPermutation[p_, signs_] := Transpose[Table[signs[[i]] UnitVector[4, p[[i]]], {i, 4}]];
xs = {signedPermutation[{3, 2, 1, 4}, {-1, 1, 1, 1}], signedPermutation[{1, 4, 3, 2}, {1, -1, 1, 1}], signedPermutation[{2, 1, 4, 3}, {1, 1, 1, 1}]};
xInvariant = And @@ ((#.jMatrix.Transpose[#] == jMatrix) & /@ xs);
If[!TrueQ[xInvariant], Exit[3]];
(* C has particle-hole coefficient R_orbital tensor J. For traceless T,
   T B+B T^T=0 ensures C E(T) C^-1=E(T), allowing inserted Weyl characters. *)
orbitalCCommutes = And @@ Table[Module[{rotation, lz, lp, zero},
 rotation = Table[If[i == n + 1 - k, (-1)^(k - 1), 0], {i, n}, {k, n}];
 lz = DiagonalMatrix[Range[0, n - 1] - (n - 1)/2];
 lp = Table[If[i == k + 1, Sqrt[(n - k) k], 0], {i, n}, {k, n}];
 zero = ConstantArray[0, {n, n}];
 Simplify[lz.rotation + rotation.Transpose[lz]] == zero && Simplify[lp.rotation + rotation.Transpose[lp]] == zero
], {n, {4, 6, 8, 9, 10}}];
sx = {{0, 1}, {1, 0}}; sy = {{0, -I}, {I, 0}}; sz = {{1, 0}, {0, -1}}; unit = IdentityMatrix[2];
gamma = {KroneckerProduct[unit, sx], KroneckerProduct[unit, sz], KroneckerProduct[sx, sy], KroneckerProduct[sy, sy], KroneckerProduct[sz, sy]};
generators = Flatten[Table[-I (gamma[[a]].gamma[[b]] - gamma[[b]].gamma[[a]])/(4 Sqrt[2]), {a, 1, 4}, {b, a + 1, 5}], 1];
internalCCommutes = And @@ ((Simplify[#.jMatrix + jMatrix.Transpose[#]] == ConstantArray[0, {4, 4}]) & /@ generators);
If[!TrueQ[orbitalCCommutes && internalCCommutes], Print["C_NOT_SCALAR"]; Exit[4]];
Export[FileNameJoin[{outputDirectory, "mathematica_verification.json"}], <|"kernel" -> $Version, "rows" -> rows, "X_generators_preserve_J" -> xInvariant, "C_commutes_orbital_generators" -> orbitalCCommutes, "C_commutes_internal_generators" -> internalCCommutes, "status" -> "EXACT_AGREEMENT"|>, "RawJSON"];
Print["EXACT_CHARACTER_VERIFICATION_COMPLETE"]; Exit[0];
