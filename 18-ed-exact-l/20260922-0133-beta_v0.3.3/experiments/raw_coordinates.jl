using FuzzySphereCore, LinearAlgebra
import SO5DQCP
if !isdefined(@__MODULE__,:DQCP_ONLY_E2E) || !getfield(@__MODULE__,:DQCP_ONLY_E2E)
    import O5Vector
end

_raw_config(config,key)=config isa AbstractDict ? config[key] : getproperty(config,Symbol(key))

"""Freeze every local highest-weight basis before serializing basis.jls.
Every sector worker must load that same seed, rather than repeat a local SVD.
Serialize before preparation populates the optional angular/RME caches.
"""
function raw_basis(config)
    model=String(_raw_config(config,"model")); N=Int(_raw_config(config,"N"))
    if model=="o5"
        seed=O5Vector.ExactLContext(N)
        for n in 0:N
            O5Vector.NativeO5.hw(seed.orbit,n)
        end
        return seed
    elseif model=="dqcp"
        seed=SO5DQCP.Tower(N)
        SO5DQCP.prepare_highest_weights!(seed)
        return seed
    end
    throw(ArgumentError("unknown raw model $model"))
end

function _raw_sector(sector)
    name=String(sector)
    name in ("scalar","descendant","stress","vector") || throw(ArgumentError("unknown raw sector $name"))
    (L=name=="descendant" ? 1 : name=="stress" ? 2 : 0, vector=name=="vector")
end

"""Prepare a physical sector using the saved local basis gauge; choose no coupling."""
function raw_prepare(config,sector,seed)
    model=String(_raw_config(config,"model")); N=Int(_raw_config(config,"N"))
    seed.N==N || throw(DimensionMismatch("raw basis seed has another N"))
    L,vector=_raw_sector(sector)
    parallel=Threads.nthreads()>1
    if model=="o5"
        p=O5Vector.prepare_exact_l(N;L,q1=vector ? 1 : 0,parity=vector ? 1 : 0,context=seed)
        if parallel
            family=AffineFamily([RowSparseAction(A;parallel) for A in p.family.terms],p.family.coefficients)
            return merge(p,(;family))
        end
        return p
    elseif model=="dqcp"
        s=SO5DQCP.build_sector(N;two_L=2L,q1=vector ? 1 : 0,q2=vector ? 1 : 0,tower=seed)
        U=SO5DQCP.compact_isometry(s;C=(vector ? -1 : 1)*(-1)^L,
            X1=vector ? nothing : 1,X2=vector ? nothing : 1,X=vector ? -1 : 1)
        family=SO5DQCP.affine_family(s;compact=true,isometry=U,parallel)
        C2=IsometryAction(SO5DQCP.so5_casimir(s;parallel),U)
        return (;space=s,U,family,observables=(;C2),L)
    end
    throw(ArgumentError("unknown raw model $model"))
end

"""Save actual row order and symmetry isometry, without H or mutable angular caches."""
function raw_coordinates(p,model)
    s=p.space
    if String(model)=="o5"
        return (model="o5",N=s.N,L=s.L,M=s.M,q1=s.sector.q1,q2=s.sector.q2,
            parity=s.sector.parity,ry=s.sector.ry,states=s.states)
    elseif String(model)=="dqcp"
        return (model="dqcp",N=s.N,two_L=s.two_L,q1=s.q1,q2=s.q2,dim=s.dim,
            channels=s.channels,groups=s.groups,U=p.U)
    end
    throw(ArgumentError("unknown raw model $model"))
end

"""Restore only the saved coordinates needed for physical matrix elements.
All O5 restored spaces share the supplied seed context. DQCP density, charged
vector and contact-moment consumers regenerate small RMEs from the frozen tower;
they do not need Hamiltonian tasks or preassembled transition tables.
"""
function raw_restore(config,c,seed)
    model=String(_raw_config(config,"model")); N=Int(_raw_config(config,"N"))
    c.model==model && c.N==N && seed.N==N || throw(DimensionMismatch("raw coordinate model/N mismatch"))
    if model=="o5"
        sector=O5Vector.Sector(c.q1,c.q2,c.parity,c.ry)
        space=O5Vector.ExactLSpace(N,c.L,c.M,sector,c.states,seed)
        return (;space)
    elseif model=="dqcp"
        lookup=Dict((SO5DQCP.cluster_key(SO5DQCP.cluster13(ch)),SO5DQCP.cluster_key(SO5DQCP.cluster24(ch)))=>i
                    for (i,ch) in enumerate(c.channels))
        tables=SO5DQCP.LazyTransitionTables(Dict(),Dict(),Dict(),Dict())
        lazy=SO5DQCP.LazyFourSector(N,c.q1,c.q2,c.two_L,c.dim,seed,c.channels,lookup,
            tables,Pair{Int,Float64}[],Dict(),0.0)
        space=SO5DQCP.BlockLazySector(N,c.q1,c.q2,c.two_L,c.dim,c.channels,c.groups,
            SO5DQCP.BlockTask[],SO5DQCP.BlockTask[],SO5DQCP.BlockTask[],lazy)
        return (;space,U=c.U,L=c.two_L÷2)
    end
    throw(ArgumentError("unknown raw model $model"))
end
