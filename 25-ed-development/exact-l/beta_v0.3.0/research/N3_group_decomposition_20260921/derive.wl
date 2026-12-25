(* N=3: exact six-fermion character and explicit L=2 SO(5) singlets. *)
ClearAll[modeWeight, weightCount, multiplicity, pairTerms, applyPair, combine,
  pairState, inner, raising, cImage, cPhase];
outputDirectory = DirectoryName[$InputFileName];
occupiedStates = Subsets[Range[12], {6}];
modeWeight[i_] := {Quotient[i - 1, 4] - 1,
  {1, 0, -1, 0}[[Mod[i - 1, 4] + 1]],
  {0, 1, 0, -1}[[Mod[i - 1, 4] + 1]]};
weights = (Total[modeWeight /@ #] &) /@ occupiedStates;
weightCount[m_, a_, b_] := Count[weights, {m, a, b}];
positiveRoots = {{1, -1}, {0, 2}, {1, 1}, {2, 0}};
weylTerms = Table[{Total[Prepend[Pick[positiveRoots,
  IntegerDigits[k, 2, 4], 1], {0, 0}]], (-1)^DigitCount[k, 2, 1]}, {k, 0, 15}];
multiplicity[l_, a_, b_] := Total[Table[s[[2]] (
  weightCount[l, a + s[[1, 1]], b + s[[1, 2]]] -
  weightCount[l + 1, a + s[[1, 1]], b + s[[1, 2]]]), {s, weylTerms}]];
labels = {{0, 0}, {1, 1}, {2, 0}, {2, 2}, {3, 3}, {3, 1}};
dimensions = ((#[[1]] - #[[2]] + 1) (#[[2]] + 1) (#[[1]] + 2)
  (#[[1]] + #[[2]] + 3)/6 &) /@ labels;
counts = Table[multiplicity[l, Sequence @@ label], {l, 0, 4}, {label, labels}];
Print["Multiplicity table = ", counts];
Print["Dimension closure = ", Total[Table[(2 l + 1) counts[[l + 1]].dimensions, {l, 0, 4}]]];

(* Ordered Fock states c_1^dagger ... c_12^dagger |0> fix all signs. *)
jMatrix = {{0, 0, 1, 0}, {0, 0, 0, 1}, {-1, 0, 0, 0}, {0, -1, 0, 0}};
pairTerms[l_, mu_] := pairTerms[l, mu] = Select[Flatten[Table[
  { {i, k}, If[Total[modeWeight /@ {i, k}][[1]] == mu,
    2 ClebschGordan[{1, modeWeight[i][[1]]}, {1, modeWeight[k][[1]]}, {l, mu}]
    jMatrix[[Mod[i - 1, 4] + 1, Mod[k - 1, 4] + 1]], 0]},
  {i, 1, 11}, {k, i + 1, 12}], 1], Last[#] != 0 &];
combine[terms_] := Select[({#[[1, 1]], Simplify[Total[#[[All, 2]]]]} &) /@
  GatherBy[terms, First], Last[#] != 0 &];
applyPair[terms_, state_] := combine[Flatten[Table[
  If[Intersection[p[[1]], v[[1]]] != {}, Nothing,
    {Sort[Join[p[[1]], v[[1]]]], p[[2]] v[[2]]
      (-1)^Total[Table[Count[v[[1]], u_ /; u < i], {i, p[[1]]}]]}],
  {p, terms}, {v, state}], 1]];
pairState[sequence_] := Fold[applyPair[pairTerms @@ #2, #1] &, {{{}, 1}}, sequence];
stateA = pairState[{{2, 2}, {0, 0}, {0, 0}}];
stateB = combine[Join[
  ({#[[1]], 2 Sqrt[2/7] #[[2]]} & /@ pairState[{{2, 2}, {2, 0}, {0, 0}}]),
  ({#[[1]], -Sqrt[3/7] #[[2]]} & /@ pairState[{{2, 1}, {2, 1}, {0, 0}}])]];
toVector[state_] := Table[Total[Cases[state, {s_, c_} /; s == occ :> c]], {occ, occupiedStates}];
vectors = toVector /@ {stateA, stateB};
gram = Simplify[vectors.Transpose[vectors]];
orthonormal = Simplify[Orthogonalize[vectors]];
Print["Gram = ", gram];
Print["Orthogonalization coefficients = ", Simplify[orthonormal.Transpose[vectors].Inverse[gram]]];

(* Direct highest-weight tests, independent of character counting. *)
raising[state_, transitions_] := combine[Flatten[Table[
  Module[{i = tr[[1]], k = tr[[2]], after},
   If[!MemberQ[v[[1]], k] || MemberQ[DeleteCases[v[[1]], k], i], Nothing,
    after = DeleteCases[v[[1]], k];
    {Sort[Append[after, i]], v[[2]] tr[[3]]
      (-1)^(Count[v[[1]], u_ /; u < k] + Count[after, u_ /; u < i])}]],
  {v, state}, {tr, transitions}], 1]];
orbitalRaising = Flatten[Table[{4 (m + 1) + f, 4 m + f, Sqrt[2]}, {m, 0, 1}, {f, 4}], 1];
rootOne = Flatten[Table[{{4 m + 1, 4 m + 2, 1}, {4 m + 4, 4 m + 3, -1}}, {m, 0, 2}], 1];
rootTwo = Table[{4 m + 2, 4 m + 4, 1}, {m, 0, 2}];
highestWeightChecks = Table[raising[state, tr] == {}, {state, {stateA, stateB}},
  {tr, {orbitalRaising, rootOne, rootTwo}}];
cgCheck = {ClebschGordan[{2, 2}, {2, 0}, {2, 2}], ClebschGordan[{2, 1}, {2, 1}, {2, 2}]};
allChecks = Total[Table[(2 l + 1) counts[[l + 1]].dimensions, {l, 0, 4}]] == 924 &&
  MatrixRank[gram] == 2 && And @@ Flatten[highestWeightChecks] &&
  Simplify[orthonormal.Transpose[orthonormal]] == IdentityMatrix[2];
Print["Highest weight checks = ", highestWeightChecks, "; all checks = ", allChecks];
Print["Singlet weight counts M=0..5 = ", Table[Total[Table[s[[2]] weightCount[m, Sequence @@ s[[1]]], {s, weylTerms}]], {m, 0, 5}]];
Print["q00 counts M=2,3 = ", {weightCount[2, 0, 0], weightCount[3, 0, 0]}];
Export[FileNameJoin[{outputDirectory, "exact_results.json"}], <|
 "labels" -> labels, "irrepDimensions" -> dimensions, "multiplicitiesL0to4" -> counts,
 "gram" -> Map[ToString[#, InputForm] &, gram, {2}],
 "orthonormalCoefficients" -> Map[ToString[#, InputForm] &, Simplify[orthonormal.Transpose[vectors].Inverse[gram]], {2}],
 "highestWeightChecks" -> highestWeightChecks, "allChecks" -> allChecks|>, "RawJSON"];
Export[FileNameJoin[{outputDirectory, "L2_singlet_fock_coefficients.csv"}],
 Prepend[Table[{ToString[occupiedStates[[i]], InputForm], ToString[vectors[[1, i]], InputForm],
 ToString[vectors[[2, i]], InputForm], ToString[orthonormal[[1, i]], InputForm],
 ToString[orthonormal[[2, i]], InputForm]}, {i, Length[occupiedStates]}],
 {"occupied_modes", "A", "B", "normalized_1", "normalized_2"}]];
notebook = Notebook[{
 Cell["N=3: SO(3) x SO(5) decomposition", "Title"],
 Cell["Twelve single-particle modes, six fermions. Run the exact calculation first. Labels (a,b) use Sp(4) orthogonal weight coordinates; the table entries are multiplicities, not full multiplet dimensions.", "Text"],
 Cell[BoxData[ToBoxes[Defer[Get[FileNameJoin[{NotebookDirectory[], "derive.wl"}]]]]], "Input"],
 Cell["Irrep dimensions and multiplicities L=0,...,4", "Section"],
 Cell[BoxData[ToBoxes[{labels, dimensions, counts}]], "Output"],
 Cell["Explicit L=2 singlets: A=P00^2 P22|0>; B=P00 (2 Sqrt[2/7] P22 P20-Sqrt[3/7] P21^2)|0>. The accompanying CSV lists every Fock coefficient.", "Text"],
 Cell[BoxData[ToBoxes[gram]], "Output"],
 Cell[BoxData[ToBoxes[Simplify[orthonormal.Transpose[vectors].Inverse[gram]]]], "Output"],
 Cell["Each row above gives an orthonormal state as a linear combination of A and B. Checks test L+ and both internal simple-root raising operators directly using fermion signs.", "Text"],
 Cell[BoxData[ToBoxes[{highestWeightChecks, allChecks}]], "Output"]},
 WindowTitle -> "N3 exact group decomposition"];
Put[notebook, FileNameJoin[{outputDirectory, "N3_group_decomposition.nb"}]];
