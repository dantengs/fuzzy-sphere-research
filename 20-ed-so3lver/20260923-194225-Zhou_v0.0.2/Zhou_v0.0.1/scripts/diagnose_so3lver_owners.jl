# One-call channel-owner diagnostic. This is deliberately separate from the
# production matvec and is never used in the timed throughput loop.
using Statistics

function diagnose_so3lver_owners(cpop::CompOperator{T}, x::Vector{T};
                                num_th::Int=Threads.nthreads(), priority::Bool=false) where T
    t_all = time_ns()
    nwk = length(cpop.wklist)
    nsec = size(cpop.cpspf.idsec, 2)
    count = zeros(Int64, nsec)
    for (_, d, e) in cpop.wklist
        count[cpop.rowid[d][e]] += 1
    end
    incoming_ptr = Vector{Int64}(undef, nsec + 1)
    incoming_ptr[1] = 1
    for isec in 1:nsec
        incoming_ptr[isec + 1] = incoming_ptr[isec] + count[isec]
    end
    incoming_wk = Vector{Int64}(undef, nwk)
    next_incoming = copy(@view incoming_ptr[1:nsec])
    for iwk in 1:nwk
        _, d, e = cpop.wklist[iwk]
        isec = cpop.rowid[d][e]
        incoming_wk[next_incoming[isec]] = iwk
        next_incoming[isec] += 1
    end
    owners = Tuple{Int64,Int64}[]
    estimates = Int64[]
    for isec in 1:nsec
        count[isec] == 0 && continue
        for ich in eachindex(cpop.cpspf.chs[isec])
            nout = cpop.cpspf.ptr_st[isec][ich + 1] - cpop.cpspf.ptr_st[isec][ich]
            nout == 0 && continue
            push!(owners, (isec, ich))
            push!(estimates, count[isec] * nout)
        end
    end
    if priority
        order = sortperm(1:length(owners); by=i -> (-estimates[i], i))
        owners = owners[order]
        estimates = estimates[order]
    end
    index_build_ns = time_ns() - t_all

    nth = max(1, min(num_th, length(owners)))
    owner_ns = zeros(Int64, length(owners))
    worker_busy_ns = zeros(Int64, nth)
    worker_task_count = zeros(Int64, nth)
    output = zeros(T, cpop.cpspf.dim)
    isempty(owners) && return Dict{String,Any}(
        "priority" => priority, "reverse_index_build_ns" => index_build_ns,
        "owner_count" => 0, "worker_busy_ns" => worker_busy_ns,
        "worker_task_count" => worker_task_count, "output_relative_error" => 0.0)

    maxblk = maximum((ptrs[i + 1] - ptrs[i] for ptrs in cpop.cpspf.ptr_st
                      for i in 1:(length(ptrs) - 1)); init=1)
    next_owner = Threads.Atomic{Int64}(0)
    previous_blas_threads = BLAS.get_num_threads()
    BLAS.set_num_threads(1)
    try
        @sync for worker in 1:nth
            Threads.@spawn begin
                scratch = Vector{T}(undef, maxblk)
                scr2 = T[]
                idli = Vector{Int64}(undef, cpop.cpspd.np)
                idlj = similar(idli)
                blocks = Vector{Matrix{T}}(undef, cpop.cpspd.np)
                while true
                    task = Threads.atomic_add!(next_owner, 1) + 1
                    task > length(owners) && break
                    started = time_ns()
                    isec, ich = owners[task]
                    idseci = @view cpop.cpspf.idsec[:, isec]
                    irng = cpop.cpspf.ptr_st[isec][ich]:(cpop.cpspf.ptr_st[isec][ich + 1] - 1)
                    destination = @view output[irng]
                    tmp = @view scratch[1:length(irng)]
                    for p in 1:cpop.cpspd.np
                        li = cpop.cpspf.chs[isec][ich][1, p]
                        idli[p] = cpop.cpspf.sgsp[p].l_lookup[idseci[p]][li]
                    end
                    for iinc in incoming_ptr[isec]:(incoming_ptr[isec + 1] - 1)
                        iwk = incoming_wk[iinc]
                        jsec, d, e = cpop.wklist[iwk]
                        idsecj = @view cpop.cpspd.idsec[:, jsec]
                        coeff = cpop.coeff[d]
                        idel_sg = @view cpop.idel[d][:, e]
                        mat9j_e = cpop.mat9j[d][e]
                        for jch in eachindex(cpop.cpspd.chs[jsec])
                            fac9j = mat9j_e[ich, jch]
                            abs(fac9j) < √eps(Float64) && continue
                            jrng = cpop.cpspd.ptr_st[jsec][jch]:(cpop.cpspd.ptr_st[jsec][jch + 1] - 1)
                            for p in 1:cpop.cpspd.np
                                lj = cpop.cpspd.chs[jsec][jch][1, p]
                                idlj[p] = cpop.cpspd.sgsp[p].l_lookup[idsecj[p]][lj]
                                blocks[p] = cpop.sgop[p, d].elmat[idel_sg[p]][idli[p], idlj[p]]
                            end
                            FuzzifiED.SO3lver._KronMul!(tmp, blocks, (@view x[jrng]), scr2)
                            destination .+= (coeff * fac9j) .* tmp
                        end
                    end
                    elapsed = time_ns() - started
                    owner_ns[task] = elapsed
                    worker_busy_ns[worker] += elapsed
                    worker_task_count[worker] += 1
                end
            end
        end
    finally
        BLAS.set_num_threads(previous_blas_threads)
    end
    total_ns = time_ns() - t_all
    expected = *(cpop, x; num_th=nth)
    relative_error = norm(output - expected) / max(norm(expected), eps())
    relative_error <= 1e-10 || error("diagnostic matvec differs from production")
    ordered = sortperm(owner_ns; rev=true)
    top = ordered[1:min(10, length(ordered))]
    quantiles = quantile(Float64.(owner_ns), [0.0, 0.5, 0.9, 0.99, 1.0])
    return Dict{String,Any}(
        "priority" => priority,
        "reverse_index_build_ns" => index_build_ns,
        "total_wall_ns" => total_ns,
        "owner_count" => length(owners),
        "owner_keys" => [[isec, ich] for (isec, ich) in owners],
        "owner_elapsed_ns" => owner_ns,
        "owner_estimated_cost" => estimates,
        "worker_busy_ns" => worker_busy_ns,
        "worker_task_count" => worker_task_count,
        "owner_elapsed_quantiles_ns" => quantiles,
        "top_owner_keys" => [[owners[i][1], owners[i][2]] for i in top],
        "top_owner_elapsed_ns" => owner_ns[top],
        "top_owner_estimated_cost" => estimates[top],
        "output_relative_error" => relative_error,
    )
end
