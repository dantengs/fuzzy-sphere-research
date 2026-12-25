# Status delta: rbm-exact-l-n9-preflight-v1

- `backend_ready = false`.
- `benefit_evidence_ready = true` for both additive and discrete-resolved q00
  exact-`L` dimension census at `N=9`.
- A runnable four-flavour small-N exact-`L` highest-weight oracle now exists.
- A correctly normalized two-body scalar pair projector and cross-pair-transfer
  oracle now exist and are checked against the full m-scheme construction.
- The N=9 census reproduces the independent q00 `M=0` dimension 29,549,824 and
  reconstructs the all-`M` Hilbert dimension from exact-`L` multiplicities.
  Fixed-flavour convolution and an independent per-mode charge DP agree for
  every `M` count.
- Fixed-L `C=P*Ry` and D8 character projection now gives
  `q00_P+_W+++_Ry+,L=0 = 14,238` and reconstructs all 20 registered N=9 q00
  m-scheme dimensions.  The like-for-like vector-dimension ratio is 66.18x.
- The N=4, Ne=8 q00 global-Fock oracle uses FuzzifiED orbital-major mode order.
  It reproduces 264 exported Hden Terms and 176 Hpair Terms term-by-term, then
  validates the pair-channel model identities, Hermiticity, rotation, Cartan
  preservation, pair-transfer occupancy edges, and a 26-dimensional exact-L0
  projection.

The precise production blocker is now the reduced backend itself: no
four-flavour CFP/reduced-tensor matvec or compact `C/D8` basis consumes these
validated oracles.  N=6 regression, N=8 multiplicity stress, reduced
`C2_Sp`/SO(5) copies, and rectangular source-to-target operators are also
unimplemented.  Neither the 66.18x census ratio nor the N=4 dense oracle is a
production timing result.
