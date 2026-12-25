# Independent ED scheduling addendum

**CLEAN continued.** No exposure to MC or ED outcomes, errors, trends or other reviews. Static review only. No execution or check outcome assessed.

**Supported after successful minimal check.** No source blocker. The new user authorization lets root’s ED operator prepare and seal the three existing continuous references on allocated epyc9755 resources without waiting for MC readiness. Parallel here means independent of MC timing. The original check-only review remains intact. No change to the single coupling, size, model, trials, tolerances, projection or failure rules. This gives no MC pass, pilot permission, escalation, comparison or unblinding authority.

Reconfirmed branch codex/ising-onegap-fuzzified and HEAD 0f02ab686aa56bfeb524eeb5f88b6025b29b9630. Rehashed standalone ONEGAP_CONTRACT.md SHA-256 a44f2d47d6242fb23070f7e46e8e5bf1a17552641e7c59b4b43cce2a8c47327a, matching onegap.jl:86. The reported CRLF/LF difference concerns byte identity only. Keep the original authoritative digest and records. Verify the actual staged snapshot externally because onegap.jl:88,93 checks hash syntax and emits supplied metadata.

## Unchanged CLI

Use RUNTIME_NOTES.md offline environment and Julia 1.11.7 project-r4 with FuzzifiED 2.0.1. In the following invocation template SCRIPT is the absolute frozen experiments/ising_fuzzified_benchmark/onegap.jl path, OUT a new nonexistent child of an existing private parent, and STAGE one literal argument. Allocate distinct sealed stdout and stderr files outside OUT for each attempt. The operator supplies isolation and checks process and scheduler status.

```sh
"$EDBASE/runtime/julia-1.11.7/bin/julia" \
  --startup-file=no --history-file=no --compiled-modules=no --threads=1 \
  --project="$EDBASE/project-r4" "$SCRIPT" "$OUT" \
  0f02ab686aa56bfeb524eeb5f88b6025b29b9630 "$STAGE" >"$SEALED_STDOUT" 2>"$SEALED_STDERR"
```

onegap.jl:87-109,139 accepts exactly the positional output, commit and stage arguments and creates OUT itself. Require successful job and process plus verified meta, assembly and terminal check,pass for the prerequisite check. The CLI does not enforce prior-stage success. For reference preparation invoke separately in declared order with stage 0.5, then 1, then 2, each in a fresh directory. No MC input or time-step argument is needed. Each invocation repeats assembly and trials, resolves both targets and computes one continuous total β with half-time β/2 (onegap.jl:69-83,101-131).

## Per-attempt decision

Within isolation require successful job and process, matching pins, versions, conventions and stage, and exactly the complete ordered reference.csv records meta, assembly, global, odd, gap, finite, complete. Require both support fields supported and matching finite β and β/2. Reject missing, malformed, partial, extra or failed records. Require all three accepted references before marking the set ready. Numerical resolution estimates remain uncertified.

onegap.jl:42-59,111-135 permits intermediate rows before support rejection. Unresolved, absent_or_unresolved or cluster_only cannot qualify. Exceptions inside the try are recorded and rethrown. Startup, argument, output creation, close or interrupted-job failures may lack a failure row (onegap.jl:2,87-96,132-139). Preserve every attempt including partial artifacts and sealed streams. Surface failure and phase when known to the operator without exposing scientific contents. Stop on failure for review. No silent substitution, retry, changed settings or workaround. Lock successful artifacts independently and keep them unavailable to MC.
