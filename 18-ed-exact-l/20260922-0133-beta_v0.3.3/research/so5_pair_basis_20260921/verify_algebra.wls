(* Exact, fresh-kernel verification of the Sp(4) singlet construction.
   Orbital N, particle number 2N; no numerical fitting is used. *)
ClearAll[pauliX, pauliY, pauliZ, unit2, gamma, generators, symplecticJ,
  pairInvariance, unit4, pairGenerators, pairCasimir, wedgeBasis, wedgeCasimir,
  schurPrincipal, singletRows, norb, count4, shape, polynomial, q];
outDirectory = DirectoryName[$InputFileName];
pauliX = {{0, 1}, {1, 0}};
pauliY = {{0, -I}, {I, 0}};
pauliZ = {{1, 0}, {0, -1}};
unit2 = IdentityMatrix[2]; unit4 = IdentityMatrix[4];
gamma = {KroneckerProduct[unit2, pauliX], KroneckerProduct[unit2, pauliZ],
  KroneckerProduct[pauliX, pauliY], KroneckerProduct[pauliY, pauliY],
  KroneckerProduct[pauliZ, pauliY]};
generators = Flatten[Table[-I (gamma[[a]].gamma[[b]] - gamma[[b]].gamma[[a]])/(4 Sqrt[2]),
  {a, 1, 4}, {b, a + 1, 5}], 1];
symplecticJ = {{0, 0, 1, 0}, {0, 0, 0, 1}, {-1, 0, 0, 0}, {0, -1, 0, 0}};
pairInvariance = And @@ (Simplify[#.symplecticJ + symplecticJ.Transpose[#]] == ConstantArray[0, {4, 4}] & /@ generators);
pairGenerators = (KroneckerProduct[#, unit4] + KroneckerProduct[unit4, #] &) /@ generators;
pairCasimir = Simplify[Total[(#.# &) /@ pairGenerators]];
wedgeBasis = Transpose[Flatten[Table[
  Flatten[KroneckerProduct[UnitVector[4, a], UnitVector[4, b]] -
    KroneckerProduct[UnitVector[4, b], UnitVector[4, a]]]/Sqrt[2],
  {a, 1, 3}, {b, a + 1, 4}], 1]];
wedgeCasimir = Simplify[Transpose[wedgeBasis].pairCasimir.wedgeBasis];
wedgeEigenvalues = Sort[Eigenvalues[wedgeCasimir]];
If[!TrueQ[pairInvariance] || wedgeEigenvalues =!= {0, 2, 2, 2, 2, 2},
  Print["FAILED pair convention: ", pairInvariance, " ", wedgeEigenvalues]; Exit[1]];

(* Skew Howe + GL(4)/Sp(4) spherical partitions: the orbital diagrams
   with a singlet are exactly (4^a,2^(N-2a)), each once. *)
schurPrincipal[diagram_, n_, variable_] := Module[{cells, nLambda, factors, height, hook},
  cells = Flatten[Table[{i, j}, {i, Length[diagram]}, {j, diagram[[i]]}], 1];
  nLambda = Sum[(i - 1) diagram[[i]], {i, Length[diagram]}];
  factors = Table[
    height = Count[diagram, x_ /; x >= cell[[2]]];
    hook = diagram[[cell[[1]]]] - cell[[2]] + height - cell[[1]] + 1;
    (1 - variable^(n + cell[[2]] - cell[[1]]))/(1 - variable^hook), {cell, cells}];
  Expand[Cancel[variable^nLambda Times @@ factors]]
];
singletRows = Flatten[Table[
  Table[
    shape = Join[ConstantArray[4, count4], ConstantArray[2, norb - 2 count4]];
    polynomial = schurPrincipal[shape, norb, q];
    If[!PolynomialQ[polynomial, q], Print["FAILED polynomial"]; Exit[2]];
    multiplicities = Table[
      Coefficient[polynomial, q, norb (norb - 1) + ell] -
      Coefficient[polynomial, q, norb (norb - 1) + ell + 1], {ell, 0, Floor[norb^2/2]}];
    If[!And @@ (IntegerQ[#] && # >= 0 & /@ multiplicities), Exit[3]];
    If[Sum[(2 ell + 1) multiplicities[[ell + 1]], {ell, 0, Length[multiplicities] - 1}] =!=
       (polynomial /. q -> 1), Exit[4]];
    <|"N" -> norb, "shape" -> shape, "dimension" -> (polynomial /. q -> 1),
      "multiplicities_by_L" -> multiplicities|>, {count4, 0, Floor[norb/2]}],
  {norb, 2, 12}], 1];
Export[FileNameJoin[{outDirectory, "algebra_results.json"}],
  <|"kernel" -> $Version, "pair_invariance_exact" -> pairInvariance,
    "wedge2_C2_eigenvalues" -> wedgeEigenvalues, "rows" -> singletRows|>, "RawJSON"];
Print["PASS exact pair invariance and wedge2 decomposition; Young-character results N2..12 exported."];
Exit[0];
