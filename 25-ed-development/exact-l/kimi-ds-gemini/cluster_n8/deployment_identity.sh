#!/bin/bash

# Shared fail-closed verifier for the frozen N=8 deployment snapshot.
# This file is itself covered by the cluster_n8 source-root inventory.

n8_identity_die() {
    printf 'ERROR: deployment identity verification failed: %s\n' "$*" >&2
    exit 2
}

n8_identity_read_toml_string() {
    local key="$1"
    local identity_file="$2"
    awk -v wanted="$key" '
        /^[[:space:]]*#/ { next }
        {
            line = $0
            equals = index(line, "=")
            if (equals == 0) next
            name = substr(line, 1, equals - 1)
            gsub(/^[[:space:]]+|[[:space:]]+$/, "", name)
            if (name != wanted) next
            count++
            value = substr(line, equals + 1)
            gsub(/^[[:space:]]+|[[:space:]]+$/, "", value)
            if (value !~ /^"[^"]*"$/) {
                invalid = 1
                next
            }
            value = substr(value, 2, length(value) - 2)
            if (value == "") invalid = 1
            result = value
        }
        END {
            if (count != 1 || invalid) exit 1
            print result
        }
    ' "$identity_file"
}

n8_verify_deployment_identity() {
    local deploy="$1"
    local output_dir="$2"
    local identity_file="$deploy/deployment_identity.toml"
    local source_manifest="$deploy/deployment_sources.sha256"
    local recomputed="$output_dir/deployment_sources.recomputed.sha256"
    local verification_log="$output_dir/deployment_identity_check.log"
    local manifest_digest identity_manifest_digest
    local deployment_id base_commit
    local root required
    local roots=(Project.toml Manifest.toml test models packages experiments scripts cluster cluster_n8)
    local required_files=(
        experiments/n8_legacy_regression.jl
        experiments/n8_atlas_regression.jl
        experiments/n8_q11_global_regression.jl
        experiments/legacy_n8_q11_export.jl
        cluster/measure.py
        cluster_n8/n8_q00_raw240.sbatch
        cluster_n8/n8_q00_atlas.sbatch
        cluster_n8/n8_q11_two_stage.sbatch
        cluster_n8/deployment_identity.sh
    )

    [[ -d "$deploy" && -d "$output_dir" ]] || n8_identity_die "deployment or job output directory is missing"
    [[ -f "$identity_file" && -r "$identity_file" && ! -L "$identity_file" ]] ||
        n8_identity_die "required read-only file is missing: $identity_file"
    [[ -f "$source_manifest" && -r "$source_manifest" && ! -L "$source_manifest" ]] ||
        n8_identity_die "required read-only file is missing: $source_manifest"
    command -v sha256sum >/dev/null 2>&1 || n8_identity_die "sha256sum is unavailable"
    command -v find >/dev/null 2>&1 || n8_identity_die "find is unavailable"
    command -v sort >/dev/null 2>&1 || n8_identity_die "sort is unavailable"
    command -v xargs >/dev/null 2>&1 || n8_identity_die "xargs is unavailable"
    command -v cmp >/dev/null 2>&1 || n8_identity_die "cmp is unavailable"

    for root in "${roots[@]}"; do
        if [[ "$root" == *.toml ]]; then
            [[ -f "$deploy/$root" && -r "$deploy/$root" && ! -L "$deploy/$root" ]] ||
                n8_identity_die "required source root is missing: $root"
        else
            [[ -d "$deploy/$root" && -r "$deploy/$root" && ! -L "$deploy/$root" ]] ||
                n8_identity_die "required source root is missing: $root"
        fi
    done
    for required in "${required_files[@]}"; do
        [[ -f "$deploy/$required" && -r "$deploy/$required" ]] ||
            n8_identity_die "required N=8 source is missing: $required"
    done

    [[ ! -w "$deploy" && ! -w "$identity_file" && ! -w "$source_manifest" ]] ||
        n8_identity_die "deployment root and identity files must be read-only"
    if ! (
        cd -- "$deploy"
        find Project.toml Manifest.toml test models packages experiments scripts cluster cluster_n8 \
            \( -type l -o \( \( -type f -o -type d \) -perm /222 \) \) -print -quit
    ) > "$output_dir/deployment_mutability_check.txt" 2>> "$verification_log"; then
        n8_identity_die "could not verify deployment symlinks and write permissions; see $verification_log"
    fi
    [[ ! -s "$output_dir/deployment_mutability_check.txt" ]] ||
        n8_identity_die "deployment source roots contain a symlink or writable path; see deployment_mutability_check.txt"

    if ! (
        cd -- "$deploy"
        find Project.toml Manifest.toml test models packages experiments scripts cluster cluster_n8 \
            -type f -print0 |
            LC_ALL=C sort -z |
            xargs -0 -r sha256sum
    ) > "$recomputed" 2> "$verification_log"; then
        n8_identity_die "could not recompute the source list and hashes; see $verification_log"
    fi
    if ! cmp -s -- "$recomputed" "$source_manifest"; then
        n8_identity_die "the frozen source manifest differs from the current source roots; see $recomputed"
    fi
    if ! (cd -- "$deploy" && sha256sum --check --quiet -- deployment_sources.sha256) \
        >> "$verification_log" 2>&1; then
        n8_identity_die "one or more deployment source hashes failed; see $verification_log"
    fi

    deployment_id="$(n8_identity_read_toml_string deployment_id "$identity_file")" ||
        n8_identity_die "identity must contain one quoted deployment_id string"
    base_commit="$(n8_identity_read_toml_string base_commit "$identity_file")" ||
        n8_identity_die "identity must contain one quoted base_commit string"
    identity_manifest_digest="$(n8_identity_read_toml_string source_manifest_sha256 "$identity_file")" ||
        n8_identity_die "identity must contain one quoted source_manifest_sha256 string"
    [[ "$deployment_id" =~ ^[A-Za-z0-9._-]+$ ]] ||
        n8_identity_die "deployment_id contains unsupported characters"
    [[ "$base_commit" =~ ^[[:xdigit:]]{7,64}$ ]] ||
        n8_identity_die "base_commit must be a 7-64 digit hexadecimal commit ID"
    [[ "$identity_manifest_digest" =~ ^[[:xdigit:]]{64}$ ]] ||
        n8_identity_die "source_manifest_sha256 must be a 64-digit hexadecimal SHA-256"
    manifest_digest="$(sha256sum -- "$source_manifest" | awk '{print $1}')" ||
        n8_identity_die "could not hash deployment_sources.sha256"
    [[ "${manifest_digest,,}" == "${identity_manifest_digest,,}" ]] ||
        n8_identity_die "identity source_manifest_sha256 does not match deployment_sources.sha256"

    export N8_DEPLOYMENT_ID="$deployment_id"
    export N8_SOURCE_MANIFEST_SHA256="${manifest_digest,,}"
    export N8_BASE_COMMIT="${base_commit,,}"
    {
        printf 'deployment_id=%s\n' "$N8_DEPLOYMENT_ID"
        printf 'source_manifest_sha256=%s\n' "$N8_SOURCE_MANIFEST_SHA256"
        printf 'base_commit=%s\n' "$N8_BASE_COMMIT"
        printf 'source_roots=%s\n' "${roots[*]}"
        printf 'source_manifest_status=verified\n'
    } >> "$verification_log"
}
