"""Define full-spectrum acceptance and serial job units, not a solved spectrum."""
from pathlib import Path
import json,hashlib,tomllib
ROOT=Path(__file__).resolve().parent
rows=json.loads((ROOT/'so5_blocks.json').read_text())
summary=json.loads((ROOT/'full_inventory.json').read_text())
point=tomllib.loads((ROOT.parent/'o5_v0.0.4/couplings.toml').read_text())
jobs=[]
for row in sorted(rows,key=lambda r:(r['L'],r['parity'],r['lambda1'],r['lambda2'])):
    m=row['multiplicity'];a=row['lambda1'];b=row['lambda2'];L=row['L'];p=row['parity']
    jobs.append(dict(id=f'L{L:02d}_R{a}_{b}_P{p:+d}',L=L,SO5_highest_weight=[a,b],parity=p,
        required_eigenvalues=m,representation_dimension=row['irrep_dim'],
        exact_symmetry_degeneracy_per_eigenvalue=(2*L+1)*row['irrep_dim'],
        save_eigenvectors=False,status='pending_backend',single_dense_matrix_bytes=8*m*m))
plan=dict(version='o5_v0.0.5',status='not_executable_missing_full_SO5_backend',Norb=10,Ne=10,
    objective='ALL eigenvalues of the entire N=10 Hilbert space, losslessly represented with exact symmetry degeneracies',
    U1=point['U1'],h1=point['h1'],coupling_audit_sha256=point['audit_sha256'],
    parallel_jobs=1,execution_order='L ascending; internal blocks sequential within each L',
    process_lifecycle='fresh worker per (L,R,p); save and validate block, wait for worker EXIT, then launch next block',
    retain_in_controller='paths, hashes, dimensions and completion receipts only; no basis/operator/eigenvector arrays',
    never_replace_full_spectrum_with='lowest12, a fixed Ritz window, spectral density, or selected L sectors',
    completed_blocks=0,completed_weighted_eigenvalue_count=0,
    expected_blocks=len(jobs),expected_multiplicity_eigenvalues=sum(j['required_eigenvalues'] for j in jobs),
    expected_weighted_eigenvalue_count=summary['full_hilbert_dimension'],
    completeness_conditions=[
        'Every listed (L,R,p) block has a validated full-spectrum solve, not only an iterative convergence flag',
        'Block output count equals its exact multiplicity; source/coupling/basis identities and numerical checks agree',
        'Sum(count * (2L+1) * dimR) equals 75394027566; include every block exactly once',
        'General R labels cannot be inferred uniquely from C2 alone; use a complete representation identifier'],
    missing_implementation=[
        'General SO5-irrep basis and Hamiltonian matrix/operator for all2037 blocks',
        'Validated full-eigenvalue backend for the largest multiplicity block; current low-state Krylov runner is insufficient'],jobs=jobs)
assert sum(j['required_eigenvalues']*j['exact_symmetry_degeneracy_per_eigenvalue'] for j in jobs)==summary['full_hilbert_dimension']
(ROOT/'serial_full_spectrum_plan.json').write_text(json.dumps(plan,indent=2)+'\n')
print({k:plan[k] for k in ['status','expected_blocks','expected_multiplicity_eigenvalues','expected_weighted_eigenvalue_count']})
