"""
    mps_parity_sparse(psi)

Exact four-mode particle-hole expectation for a real, QN-conserving MPS.
Keep the MPS tensors and transfer environments block sparse. The local PH
gate is a signed permutation with only 16 nonzero entries; its blocks have
different Ne/Lz fluxes, so construct it with `checkflux=false`. This relaxes
only the gate's single-flux check, not the wavefunction's exact charges.

The definition is identical to `mps_parity`: PH has no orbital reversal,
the empty Fock vacuum maps to the filled state, and the physical sign is
fixed externally using the half-filled vacuum. No compression is applied.
The residual formula requires the existing real MPS gauge and half filling.
"""
function mps_parity_sparse(psi)
    length(psi)>0 && length(psi)%4==0 || error("four flavours per orbital required")
    hasqns(psi) || error("mps_parity_sparse requires QN-conserving MPS tensors")
    env=ITensor(1.0)
    for a in 1:4:length(psi)
        A=psi[a]
        for i in a+1:a+3; A*=psi[i]; end
        ss=[siteind(psi,i) for i in a:a+3]
        entries=zeros(Float64,ntuple(_->2,8))
        for b in UInt64(0):UInt64(15)
            c,sg=ph_image(b,1)
            vin=[Int((b>>(j-1))&1)+1 for j in 1:4]
            vout=[Int((c>>(j-1))&1)+1 for j in 1:4]
            entries[vcat(vout,vin)...]=sg
        end
        gate=ITensor(entries,prime.(ss)...,dag.(ss)...;checkflux=false)
        env=(env*A)*gate*dag(prime(A))
    end
    p=real(scalar(env))/real(inner(psi,psi))
    (;mean=p,residual=sqrt(max(0.0,1-p^2)))
end
