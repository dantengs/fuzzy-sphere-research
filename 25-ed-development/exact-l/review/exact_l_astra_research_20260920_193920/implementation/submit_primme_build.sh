#!/usr/bin/env bash
set -euo pipefail

base=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914
run="$base/runs/n8-astra-primme1"
deploy="$base/deployments/n8-astra-impl3"
candidate="$run/candidate"
payload="$run/primme_payload_20260920.tar.gz"

[[ -d "$deploy" && -f "$payload" ]]
[[ ! -e "$run/job_id.txt" ]] || { echo 'PRIMME build job already submitted' >&2; exit 2; }

expected=(
    packages/FuzzySphereCore/Project.toml
    packages/FuzzySphereCore/src/FuzzySphereCore.jl
    packages/FuzzySphereCore/src/solvers.jl
    packages/FuzzySphereCore/src/primme_backend.jl
    packages/FuzzySphereCore/deps/primme_shim.c
    packages/FuzzySphereCore/deps/build_primme.sh
    packages/FuzzySphereCore/deps/PRIMME_BUILD.md
    packages/FuzzySphereCore/deps/primme-v3.2.3.tar.gz
    test/test_primme_backend.jl
)
members=( $(tar -tzf "$payload") )
[[ "${#members[@]}" -eq "${#expected[@]}" ]]
for file in "${expected[@]}"; do
    printf '%s\n' "${members[@]}" | grep -Fxq -- "$file"
done

overlay_complete=false
if [[ ! -e "$candidate" ]]; then
    cp -a -- "$deploy" "$candidate"
elif [[ -f "$candidate/packages/FuzzySphereCore/deps/primme_shim.c" ]]; then
    for file in "${expected[@]}"; do [[ -f "$candidate/$file" ]]; done
    overlay_complete=true
else
    cmp -s -- "$deploy/packages/FuzzySphereCore/src/solvers.jl" \
        "$candidate/packages/FuzzySphereCore/src/solvers.jl" || {
        echo 'existing candidate does not match the frozen impl3 base' >&2
        exit 2
    }
fi

if [[ "$overlay_complete" != true ]]; then
    chmod u+w -- "$candidate" "$candidate/packages" "$candidate/packages/FuzzySphereCore" \
        "$candidate/packages/FuzzySphereCore/src"
    mkdir -p -- "$candidate/packages/FuzzySphereCore/deps" "$candidate/test" "$run/logs"
    chmod u+w -- "$candidate/packages/FuzzySphereCore/deps" "$candidate/test" "$candidate/Manifest.toml"
    for file in "${expected[@]}"; do
        [[ ! -e "$candidate/$file" ]] || chmod u+w -- "$candidate/$file"
    done
    tar -xzf "$payload" -C "$candidate" --overwrite --no-same-owner
fi
actual_hash=$(sha256sum -- "$candidate/packages/FuzzySphereCore/deps/primme-v3.2.3.tar.gz")
actual_hash="${actual_hash%% *}"
[[ "$actual_hash" == 72fc4952ef9958b79a12de098384ff88995b7bcb1082958cd37aab05773a8a4 ]]
rm -f -- "$payload"

sbatch_script="$run/primme_build.sbatch"
cat > "$sbatch_script" <<'SBATCH'
#!/usr/bin/env bash
#SBATCH --job-name=primme-build
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --hint=nomultithread
#SBATCH --threads-per-core=1
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --exclude=example-node-384-0,example-node-384-1,example-node-384-2,example-node-384-3,example-node-384-4
#SBATCH --output=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/runs/n8-astra-primme1/logs/primme-build-%j.out
#SBATCH --error=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/runs/n8-astra-primme1/logs/primme-build-%j.err
set -euo pipefail

base=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914
run="$base/runs/n8-astra-primme1"
candidate="$run/candidate"
julia=/cluster/releases/current/software/julia/1.11.7/bin/julia
openblas=/cluster/releases/current/software/julia/1.11.7/lib/julia/libopenblas64_.so
source_archive="$candidate/packages/FuzzySphereCore/deps/primme-v3.2.3.tar.gz"
source_root="$run/primme-source"
source_name=$(tar -tzf "$source_archive" | awk -F/ 'NR==1 {print $1}')
primme_source="$source_root/$source_name"

export JULIA_DEPOT_PATH="$base/runs/n8-astra-impl1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot:"
export JULIA_PKG_OFFLINE=true JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1

mkdir -p -- "$source_root"
tar -xzf "$source_archive" -C "$source_root"
test -f "$primme_source/include/primme.h"
test -x "$julia" && test -f "$openblas"

printf 'offline_manifest_resolve_start=%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
"$julia" --startup-file=no --history-file=no --compiled-modules=no --threads=4 \
    --project="$candidate" -e 'using Pkg; Pkg.offline(true); Pkg.resolve()'

printf 'primme_build_start=%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
bash "$candidate/packages/FuzzySphereCore/deps/build_primme.sh" "$primme_source" "$openblas"

printf 'backend_test_start=%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
"$julia" --startup-file=no --history-file=no --compiled-modules=no --threads=4 \
    --project="$candidate" "$candidate/test/test_primme_backend.jl"
printf 'all_steps_passed=%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
SBATCH

chmod u+x -- "$sbatch_script"
cd -- "$run"
job=$(sbatch --parsable "$sbatch_script")
job="${job%%;*}"
[[ "$job" =~ ^[0-9]+$ ]]
printf '%s\n' "$job" > "$run/job_id.txt"
printf 'job=%s\ncandidate=%s\nlogs=%s/logs\n' "$job" "$candidate" "$run"
squeue -j "$job" -o '%i %T %N %C %j'
scontrol show job "$job" -o
