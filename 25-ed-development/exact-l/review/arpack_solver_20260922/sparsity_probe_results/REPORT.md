# 已保存 SO5 目标矩阵稀疏度实测

Job2738 completed. Existing matrices only; no basis construction, Hamiltonian assembly, truncation or eigensolve. Same-node one-thread matvec, warmed median of 7. CSC uses Julia SparseArrays, not the FuzzifiED OpenMP kernel.

|case|dimension|exact nonzero fraction|fraction above 1e-8|dense ms|CSC ms|CSC/dense storage|
|---|---:|---:|---:|---:|---:|---:|
|N10_scalar|8270|100.000000000%|99.999994151%|17.5358|47.9300|2.000121|
|N10_vector|22242|100.000000000%|99.999970488%|132.3645|353.8126|2.000045|
|N8_singlet|991|100.000000000%|100.000000000%|0.1827|0.6209|2.001010|
|N8_tensor|2402|100.000000000%|99.999965336%|1.1321|4.0314|2.000416|
|N8_vector|2319|100.000000000%|100.000000000%|0.9525|3.7417|2.000431|

All tested H matrices are exactly full in the currently saved SO5 basis. Hd and Hp were also counted; raw reports retain their distributions. Thresholds are descriptive only, no matrix elements were dropped. These results do not rule out a different structured symmetry basis or compare against the original Exact-L factorized operator. The old-space nonzero count and matched action costs were not measured by this probe.