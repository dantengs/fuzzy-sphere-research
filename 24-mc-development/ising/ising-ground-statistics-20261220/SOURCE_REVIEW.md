# Ground statistics r2 | independent source review

CLEAN. No empirical MC values, errors or trends in context. The coordinator has historical exposure. This is a prospective follow-up. **ready_for_production = true** and **ready_for_comparison = true** for the pinned source. No blockers. Compare only after both roles are locked. Static diff, hashes and AST inspection only. No numerical execution or output access.

## Findings

- The base sampler and comparator match the previously reviewed bytes. ground.py:14,148–152 changes only KEEP, the seed root and version metadata. ground_compare.py:15–17,148–168 binds the sampler commit, version, count and exact seed [2026123001,5,p,b,d,c]. Use the sampler SHA for REV. The comparator commit is separate. Task ((4p+b)*2+d)*4+c retains nine points, four depths, two steps, and cold/hot starts at both 512 and 2048 warmups. No kernel, trial, phase reweighting, observable or scientific gate changes.
- ground.py:117–139,162–180 and ground_compare.py:168–196 use 131072 ordered measurements including repeats and disjoint halves of 65536. Block lengths 128 and 256 give 1024 and 512 full blocks, 512 and 256 per half. Primary length is 256. The existing explicit ESS floors remain unchanged. Since ESS = length/g, g ≤ 64 implies at least 2048 full and 1024 per half for correctly generated summaries.
- All 3456 observable rows, 36 reference slots, 2160 contrasts (1872 mandatory) and 144 spreads remain scheduled. Half, start/warmup, time-step, deep projection, continuous finite and ground checks are unchanged. No pooling. The six ordered columns s, sE, sx, log modulus, condition and acceptance suffice to independently reconstruct the phase ratios, joint jackknife, support, autocorrelation and local diagnostics. The comparator consumes saved summaries. Follow PLAN_STATISTICS.md and recompute independently on epyc9755 before scalar cleanup.
- 288 chains schedule 37,748,736 retained and 368,640 warmup sweeps. Summed depths are 32,400 layers. Equal depth weighting of both warmups gives 32,400 × (131,072 + 1,280) = 4,288,204,800 proposals plus 32,400 initial exponentials. Longest task is 320 × (131,072 + 2,048) = 42,598,400 proposals. Two QR advances per layer plus half a path per measured sweep. Six complex128 columns require 12 MiB per complete task and 3.375 GiB total before overhead. Verify allocation time, storage and fresh paths separately.
- ED target identity follows from the unchanged contract, reference pin and diagnostics. Same N=Ne=5, H, filled plus D, total beta grid and H,X/5 targets. Both steps share each continuous target. Global ground, support and finite projection remain separate. No ED files inspected.
- The previously passed synthetic preflight applies to identical functions and dependencies on normal epyc9755 with Python 3.9.25, NumPy 2.0.2 and SciPy 1.13.1. It does not test longer-run resources or establish convergence. Fourfold SE reduction from 16 times the samples assumes stationary finite long-run variance. Fixed blocks can miss slow modes or rare poles. More samples cannot remove shared discretization or projection bias or guarantee standardized tests pass.

## Verified pins and SHA256

Base d9024c80e1955f33236037ea2b7bc945ec2f7e45  
Sampler fee053a99b2f94d134de9dda417a5c2642627e66  
Comparator adb40a76b43dc2ee9de8320f59a3be2542370e9a  
ED target 58f44b35f02e865319e8653f6f7ba7d528c1aece

```
567285f04d6cffe5679741068dc98a34e53cacd4c0add50a0ffb2e6221240543  ground.py
4d21d76245d1323351faf2a58b919be76dfb17eadf095690dbb9a4bba0fa8839  ground_compare.py
b28771f868a71b30c1584c2bfd6a25ed6574de4f71d2757d5f58ff3805c25b32  test_ground.py
bade183fde6cf369e3d826115b549787470a40a417dc44a55e7a32691097002f  physics.py
80da7ffeabec775bf084cd3c4dd1ed1028359fc821a0c2721829c849ecc526fd  estimates.py
12208b248c9cb68a9dd8a2003423acad5d5d0728769be89d4af3a125d01d379f  PLAN_STATISTICS.md
f930809b0d3f69505b757cf2d415f713727d99f5bd4d5393b97a89889d460886  PLAN_GROUND.md
3892ff2bd2bfab69a528fe454ce53c37c23b08e656b33590e49b1ec9a5e960a3  GROUND_CONTRACT.md
b8d15e87b9642609354a726ce08f2ca0e896d097d26f394f7e1430cf4eca12ad  USER_SCOPE.md
3b3174d838ef29a987294550a5f2d4fb5382cac06a9328d0d4ce74caecc7708b  REFERENCE_DIAGNOSTICS.md
b44944cce9a7081d1341d1e1ff0e1e3f6d0309319a7529f37c00ab3b2534ebc0  base/ground.py
f00364307d795f9bae64f15ab0e222863566802c38df99ff0b9d00f5e8d32f53  base/ground_compare.py
```