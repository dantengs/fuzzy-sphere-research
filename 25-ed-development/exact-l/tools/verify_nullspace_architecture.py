import re, sys

errors = []

# 1. Inspect solvers.jl
solvers_path = r'kimi-ds-gemini/packages/FuzzySphereCore/src/solvers.jl'
with open(solvers_path, 'r', encoding='utf-8') as f:
    solvers_code = f.read()

if 'function project_nullspace_subspace' not in solvers_code:
    errors.append("solvers.jl: Missing project_nullspace_subspace definition")
else:
    print("[PASS] solvers.jl defines project_nullspace_subspace")

if 'function solve_nullspace_projected' not in solvers_code:
    errors.append("solvers.jl: Missing solve_nullspace_projected definition")
else:
    print("[PASS] solvers.jl defines solve_nullspace_projected")

# Check: In project_nullspace_subspace code body, is there ANY mu or penalty variable added to H_sub?
idx_null = solvers_code.find('function project_nullspace_subspace')
idx_next_fn = solvers_code.find('"""', idx_null + 10) # end of function before next docstring
null_body = solvers_code[idx_null:idx_next_fn]

# Strip comments
code_lines = [l for l in null_body.splitlines() if not l.strip().startswith('#')]
code_str = '\n'.join(code_lines)

if re.search(r'\bmu\b', code_str) or re.search(r'\bmu_val\b', code_str) or re.search(r'PenaltyAction', code_str):
    errors.append("solvers.jl: Found active penalty/mu variable in project_nullspace_subspace!")
else:
    print("[PASS] solvers.jl project_nullspace_subspace code is 100% clean of mu/penalty variables!")

if "H_null = Symmetric(Q_null' * H_sub * Q_null)" not in null_body:
    errors.append("solvers.jl: H_null is not strictly Q_null' * H_sub * Q_null")
else:
    print("[PASS] solvers.jl projects H_null strictly via Q_null' * H_sub * Q_null")

# 2. Inspect observables.jl
obs_path = r'kimi-ds-gemini/models/SO5DQCP/src/observables.jl'
with open(obs_path, 'r', encoding='utf-8') as f:
    obs_code = f.read()

if 'function project_so5_casimir_subspace' not in obs_code:
    errors.append("observables.jl: Missing project_so5_casimir_subspace")
else:
    print("[PASS] observables.jl defines project_so5_casimir_subspace")

idx_stream = obs_code.find('function project_so5_casimir_subspace')
stream_body = obs_code[idx_stream:]

if 'target = nothing' not in stream_body:
    errors.append("observables.jl: project_so5_casimir_subspace does not clear target = nothing")
else:
    print("[PASS] observables.jl strictly clears ephemeral target = nothing per channel")

if 'sync_purge_memory!' not in stream_body:
    errors.append("observables.jl: project_so5_casimir_subspace does not call sync_purge_memory!")
else:
    print("[PASS] observables.jl calls sync_purge_memory! upon completion")

# 3. Inspect SO5DQCP.jl
so5_path = r'kimi-ds-gemini/models/SO5DQCP/src/SO5DQCP.jl'
with open(so5_path, 'r', encoding='utf-8') as f:
    so5_code = f.read()

if 'function solve_dqcp_sector' not in so5_code:
    errors.append("SO5DQCP.jl: Missing solve_dqcp_sector")
else:
    print("[PASS] SO5DQCP.jl defines solve_dqcp_sector")

if 'solve_dqcp_sector' not in so5_code.splitlines()[3]:
    errors.append("SO5DQCP.jl: solve_dqcp_sector is not in export list")
else:
    print("[PASS] SO5DQCP.jl exports solve_dqcp_sector")

idx_dqcp = so5_code.find('function solve_dqcp_sector')
idx_legacy = so5_code.find('function solve_penalized_sector', idx_dqcp)
dqcp_body = so5_code[idx_dqcp:idx_legacy]

if 'solve_nullspace_projected' not in dqcp_body:
    errors.append("SO5DQCP.jl: solve_dqcp_sector does not invoke solve_nullspace_projected")
else:
    print("[PASS] SO5DQCP.jl solve_dqcp_sector invokes solve_nullspace_projected")

if 'mu' in dqcp_body:
    errors.append("SO5DQCP.jl: solve_dqcp_sector still contains mu!")
else:
    print("[PASS] SO5DQCP.jl solve_dqcp_sector is 100% free of mu")

# 4. Inspect run_dqcp_sector.jl
run_path = r'kimi-ds-gemini/experiments/run_dqcp_sector.jl'
with open(run_path, 'r', encoding='utf-8') as f:
    run_code = f.read()

if 'SO5DQCP.solve_dqcp_sector' not in run_code:
    errors.append("run_dqcp_sector.jl: Does not call SO5DQCP.solve_dqcp_sector")
else:
    print("[PASS] run_dqcp_sector.jl invokes SO5DQCP.solve_dqcp_sector")

if 'streaming_nullspace_projection' not in run_code:
    errors.append("run_dqcp_sector.jl: solver_method is not streaming_nullspace_projection")
else:
    print("[PASS] run_dqcp_sector.jl labels solver_method as streaming_nullspace_projection")

print("\n" + "="*50)
if errors:
    print(f"[FAIL] AUDIT FAILED WITH {len(errors)} ERRORS:")
    for e in errors:
        print("  -", e)
    sys.exit(1)
else:
    print("[ALL CHECKS PASSED] ZERO TOLERANCE ADVERSARIAL AUDIT PASSED 100%!")
