# Independent standalone source review

2026-12-21 UTC. This review used only the result-free contracts, source,
fixed protocols and synthetic fixtures. It leaves the original Python
implementation and the default extension unchanged. Only ROOT may authorize
the next gate for a named pilot. All empirical files stay sealed.

## Scope and evidence

The standalone program is an optional engineering comparison. It accepts
only the original scalar or vector pilot. It uses the same C++ measurement
kernel as the extension and NumPy's statically linked random distribution
routines. A local PCG64 adapter advances the prepared initial state.
One Poisson call per layer replaces the Python vector call. The claim
under test is finite-stream agreement and output identity on the named
pilots. The calling interfaces differ. Only synthetic checks cover the
terminal generator state. No restart, additional independent samples or
general equivalence claim follows.

The preparer builds the folded model, represented rate, transfer, trial,
insertion, restoration factor and initial generator state before the first
draw. The pack contains no samples or estimates. The Python and NumPy
version fields identify the preparation environment. The deployment
manifest must separately identify the executable, compiler, headers,
static archives, flags and resolved shared libraries. A valid internal
checksum alone cannot certify the seed, model or rate. The independent
pack reconstruction and whole-file locks are required.

## Checks

- The dedicated `check-pack` executable shares the production parser and
  input and output path validation. The checker cannot enter the sampling
  branch. `check_cli.py` verifies success without output creation, rejects
  invalid arguments and paths, and tests damaged checksums and malformed
  payloads with freshly computed checksums. It retains private fixtures,
  command lines, return statuses and both output streams. Final symlink
  rejection was inspected in the source. The sealed fixtures use regular
  files and directories only.
- The synthetic probe compares raw words, cached halves, uniform variates,
  Poisson calls, bounded labels, state advancement, rounding, serialization,
  summation and partial records. The signed model checks and independent
  pack construction use no production draws.
- Replay launches the original script and standalone binary separately,
  including all discards. The comparison checks every file byte and
  independently reconstructs all records and summaries. Timed launches
  additionally include the default extension and repeat the same workload
  in fixed balanced order. Every output remains bound to the replay.
- Direct process times include startup and file close. They exclude
  compilation, model preparation and independent pack verification.
  Report those separately. Repeated launches can share filesystem caches.
  A fresh process does not imply cold storage or a fresh random stream.

## Source lock

The following SHA-256 values identify the reviewed implementation and
the no-draw negative checks. Build and runtime acceptance remain separate.

| File | SHA-256 |
| --- | --- |
| `../PLAN.md` | `e44bfd2dfd3b4e6cb3d87c20402266b4d6bffcb0f54f54e2cd2c59cc1a2ee061` |
| `../Makefile` | `5c34e4f04629bb26cb3cab07ba946d8e233dd188d494f4e7c8d13934fc399b6d` |
| `../prepare.py` | `4a37af1dbf1138c27545438a4ad268cab34a69e3d755327dbd9ea11adfc2aa0c` |
| `../pack.hpp` | `f08c4fc8d4b7f585eceb1f3138a469d1ce58412876427e2bfac0c2bd31c4b5c0` |
| `../runner.cpp` | `8b7c98c51150d685ed0ea9f43b6f23666bf2d179863695ab280dded6050f5582` |
| `../engine.hpp` | `e1d11a4020f9b1b064b728c17ae655856e872ef5ee5c31d076e8ae513cd7c066` |
| `../numeric.hpp` | `06de8d6e8acf8dbeff0849dee01b66dca79fdea0a1c205de91a60da0b43c8bda` |
| `check_cli.py` | `83d84d594ef58ed32b0bd93956008b08002a082134ddbd70df298625b674d29b` |
| `../validation/PROTOCOL.md` | `63093e2fe7079fa73c3da6cd4ff8986c3a072bcdd7d3472efc6c6bb5b87c796b` |
| `../validation/gate.py` | `90e78f95a2fea8b2d5c148923924ff15a5be867607c512ce35aac3cf36760cd7` |
| `../validation/conformance.py` | `02325615628e9b78a5874286aa8fa0280831603de1487e30d23de44167f16fd9` |
| `../validation/probe.cpp` | `7d0f1cd9f812c10f1bef68b73dad25bce5f64c78cfe7814d4f62d391df91d507` |

The controller uses the script name to select the original and v1 sectors.
Only the standalone executable receives a separate sector argument.
The target copy and pack are read-only. After all direct processes exit,
the controller rechecks each file set against its individual lock and the
frozen Python comparison. G1 and G2 report operational status only. For G3,
use the four matched rounds and the reporting rules in
[`PROTOCOL.md`](../validation/PROTOCOL.md).
