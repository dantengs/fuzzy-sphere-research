import os

path = "kimi-ds-gemini/experiments/run_dqcp_sector.jl"
with open(path, "r", encoding="utf-8") as f:
    text = f.read()

# 1. Update save_checkpoint_raw signature and contents
old_save = """function save_checkpoint_raw(path::String; values::Vector{Float64}, residuals::Vector{Float64}, c2_dev::Vector{Float64}, ed_seconds::Float64, sector_dim::Int)
    open(path, "w") do io
        println(io, "sector_dim = ")
        println(io, "ed_seconds = ")
        println(io, "values = [", join([@sprintf("%.17e", v) for v in values], ", "), "]")
        println(io, "residuals = [", join([@sprintf("%.17e", r) for r in residuals], ", "), "]")
        println(io, "c2_dev = [", join([@sprintf("%.17e", c) for c in c2_dev], ", "), "]")
        flush(io)
    end
end"""

new_save = """function save_checkpoint_raw(path::String; values::Vector{Float64}, residuals::Vector{Float64}, c2_dev::Vector{Float64}, casimir_residuals::Vector{Float64}=Float64[], ed_seconds::Float64, sector_dim::Int, fingerprint::Dict=Dict())
    open(path, "w") do io
        println(io, "sector_dim = ")
        println(io, "ed_seconds = ")
        println(io, "values = [", join([@sprintf("%.17e", v) for v in values], ", "), "]")
        println(io, "residuals = [", join([@sprintf("%.17e", r) for r in residuals], ", "), "]")
        println(io, "c2_dev = [", join([@sprintf("%.17e", c) for c in c2_dev], ", "), "]")
        println(io, "casimir_residuals = [", join([@sprintf("%.17e", r) for r in casimir_residuals], ", "), "]")
        # F07: Strict Request Fingerprint stored in checkpoint
        for (k, v) in fingerprint
            println(io, "req_ = ")
        end
        flush(io)
    end
end"""

# 2. Update checkpoint load logic to enforce F07 fingerprint match
old_load = """    if isfile(checkpoint_file)
        println("[CHECKPOINT] Found existing checkpoint: ")
        println("[CHECKPOINT] Resuming post-processing from saved diagonalization results...")
        try
            ckpt = TOML.parsefile(checkpoint_file)
            values = Float64.(ckpt["values"])
            residuals = Float64.(ckpt["residuals"])
            c2_dev = Float64.(ckpt["c2_dev"])
            ed_seconds = Float64(ckpt["ed_seconds"])
            sector_dim = Int(ckpt["sector_dim"])
            resumed = true
            println("[CHECKPOINT] Successfully loaded  eigenvalues (dim=, ed_seconds=). Skipping ED!")
            flush(stdout)
        catch err
            @warn "[CHECKPOINT] Failed to parse existing checkpoint, will recompute: "
            resumed = false
        end
    end"""

new_load = """    if isfile(checkpoint_file)
        println("[CHECKPOINT] Found existing checkpoint: ")
        try
            ckpt = TOML.parsefile(checkpoint_file)
            # F07 FIX: Enforce exact Request Fingerprint validation
            req_match = (get(ckpt, "req_N", nothing) == N &&
                         get(ckpt, "req_two_L", nothing) == two_L &&
                         get(ckpt, "req_q1", nothing) == q1 &&
                         get(ckpt, "req_q2", nothing) == q2 &&
                         isapprox(get(ckpt, "req_u1", NaN), u1; atol=1e-7) &&
                         isapprox(get(ckpt, "req_v1", NaN), v1; atol=1e-7) &&
                         isapprox(get(ckpt, "req_target_casimir", NaN), target_casimir; atol=1e-7))
            if !req_match
                @warn "[CHECKPOINT REJECTED] Request fingerprint mismatch! Old parameters differ from requested. Recomputing from scratch."
                resumed = false
            else
                values = Float64.(ckpt["values"])
                residuals = Float64.(ckpt["residuals"])
                c2_dev = Float64.(ckpt["c2_dev"])
                ed_seconds = Float64(ckpt["ed_seconds"])
                sector_dim = Int(ckpt["sector_dim"])
                resumed = true
                println("[CHECKPOINT] Validated fingerprint matches! Resuming  eigenvalues. Skipping ED.")
                flush(stdout)
            end
        catch err
            @warn "[CHECKPOINT] Failed to parse existing checkpoint, will recompute: "
            resumed = false
        end
    end"""

# 3. Update checkpoint save call and cleanup logic
old_save_call = """        # Immediate atomic checkpoint save
        save_checkpoint_raw(checkpoint_file; values=values, residuals=residuals, c2_dev=c2_dev, ed_seconds=ed_seconds, sector_dim=sector_dim)"""

new_save_call = """        # Immediate atomic checkpoint save with fingerprint and casimir residuals
        fp = Dict("N" => N, "two_L" => two_L, "q1" => q1, "q2" => q2, "u1" => u1, "v1" => v1, "nev" => nev, "target_casimir" => target_casimir, "method" => string(method))
        cas_res = hasfield(typeof(sol), :casimir_residuals) ? sol.casimir_residuals : Float64[]
        save_checkpoint_raw(checkpoint_file; values=values, residuals=residuals, c2_dev=c2_dev, casimir_residuals=cas_res, ed_seconds=ed_seconds, sector_dim=sector_dim, fingerprint=fp)"""

old_cleanup = """        # Clean up checkpoint upon complete and successful execution
        if isfile(checkpoint_file)
            rm(checkpoint_file; force=true)
            println("[CHECKPOINT] Full computation and post-processing successfully completed. Checkpoint cleaned up: ")
            flush(stdout)
        end"""

new_cleanup = """        # F08 FIX: Only delete checkpoint if physical validity passed AND values non-empty!
        if is_physically_valid && !isempty(values) && length(values) >= min(nev, sector_dim)
            if isfile(checkpoint_file)
                rm(checkpoint_file; force=true)
                println("[CHECKPOINT] Full computation and post-processing successfully completed. Checkpoint cleaned up: ")
                flush(stdout)
            end
        else
            println("[CHECKPOINT RETAINED] Physical validation failed or output incomplete. Retaining checkpoint at  for post-mortem diagnostics.")
            flush(stdout)
        end"""

assert old_save in text, "old_save not matched"
assert old_load in text, "old_load not matched"
assert old_save_call in text, "old_save_call not matched"
assert old_cleanup in text, "old_cleanup not matched"

text = text.replace(old_save, new_save).replace(old_load, new_load).replace(old_save_call, new_save_call).replace(old_cleanup, new_cleanup)

with open(path, "w", encoding="utf-8") as f:
    f.write(text)
print("run_dqcp_sector.jl patched successfully!")
