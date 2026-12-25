module O5Vector

using FuzzifiED
using FuzzySphereCore: AffineFamily
using LinearAlgebra
using SparseArrays

export Sector, Space, model_terms, build_space, affine_hamiltonian, prepare, transition

"""SO(5) Cartan charges, vector-flavour parity, and Ry(pi) at Lz=0."""
struct Sector
    q1::Int
    q2::Int
    parity::Int
    ry::Int
    function Sector(q1=0, q2=0, parity=0, ry=1)
        parity in (0, 1) || throw(ArgumentError("parity must be 0 or 1"))
        ry in (-1, 1) || throw(ArgumentError("ry must be -1 or 1"))
        new(q1, q2, parity, ry)
    end
end

struct Space
    N::Int
    sector::Sector
    basis::FuzzifiED.Basis
end
Base.length(space::Space) = space.basis.dim

function matrix_unit(i, j)
    A = zeros(6, 6)
    A[i, j] = 1
    A
end

"""
Build the six-flavour, filling-one Hamiltonian terms with R²=N.
H = H_density - U1 H_gradient + h1 H_field; the gradient term already
contains the negative spherical Laplacian eigenvalues -l(l+1)/N.
C2 uses T(vector)=1 and hence C2(vector)=2.
"""
function model_terms(N::Integer)
    N >= 3 || throw(ArgumentError("Norb must be at least 3"))
    N = Int(N)
    U = Matrix{ComplexF64}(I, 6, 6)
    for i in (1, 3)
        U[i:i+1, i:i+1] = [1 1; im -im] / sqrt(2)
    end
    generators = [U' * (matrix_unit(i,j)-matrix_unit(j,i)) * U
                  for i in 1:4 for j in i+1:5]
    vectors = [U' * (matrix_unit(i,6)+matrix_unit(6,i)) * U for i in 1:5]
    density = GetDensityObs(N, 6; norm_r2=Float64(N), mom_incr=true)
    vector_obs = [GetDensityObs(N, 6, M; norm_r2=Float64(N), mom_incr=true)
                  for M in vectors]
    field_obs = GetDensityObs(N, 6, matrix_unit(6,6); norm_r2=Float64(N), mom_incr=true)
    gradient_obs = vector_obs' * [Laplacian(v; norm_r2=Float64(N)) for v in vector_obs]
    return (; N, density=SimplifyTerms(GetIntegral(density' * density; norm_r2=Float64(N))),
            gradient=SimplifyTerms(GetIntegral(gradient_obs; norm_r2=Float64(N))),
            field=GetPolTerms(N, 6, matrix_unit(6,6)),
            L2=GetL2Terms(N,6), C2=2GetC2Terms(N,6,generators),
            density_obs=density, field_obs, vector_obs)
end

"""Nf=6, Ne=Norb, Lz=0; no Weyl projection is assumed."""
function build_space(N::Integer; q1=0, q2=0, parity=0, ry=1,
                     sector=Sector(q1,q2,parity,ry), num_th=1)
    N >= 3 || throw(ArgumentError("Norb must be at least 3"))
    N = Int(N)
    qns = [GetNeQNDiag(6N), GetLz2QNDiag(N,6),
           GetFlavQNDiag(N,6,Dict(1=>1,2=>-1)),
           GetFlavQNDiag(N,6,Dict(3=>1,4=>-1),2),
           GetFlavQNDiag(N,6,Dict(f=>1 for f in 1:5),0,2)]
    confs = Confs(6N, [N,0,sector.q1,sector.q2,sector.parity], qns;
                  num_th, disp_std=false)
    basis = Basis(confs,[sector.ry],[GetRotyQNOffd(N,6)];num_th,disp_std=false)
    return Space(N,sector,basis)
end

# FuzzifiED stores the lower Hermitian triangle. Expand once for the generic
# sparse backend; never densify the many-body Hamiltonian during assembly.
function sparse_operator(source, target, terms; hermitian=false, num_th=1)
    isempty(terms) && return spzeros(ComplexF64,length(target),length(source))
    op = Operator(source.basis,target.basis,terms; red_q=hermitian ? 1 : 0,
                  sym_q=hermitian ? 1 : 0)
    raw = OpMat{ComplexF64}(op;num_th,disp_std=false)
    # Native assembly does not promise sorted row IDs. Julia's CSC algebra does;
    # canonicalize once rather than handing it an invalid CSC representation.
    columns = Vector{Int}(undef,length(raw.rowid))
    for j in 1:raw.dimd
        columns[raw.colptr[j]:raw.colptr[j+1]-1] .= j
    end
    A = sparse(raw.rowid,columns,raw.elval,raw.dimf,raw.dimd)
    return hermitian ? sparse(Hermitian(A,:L)) : A
end

function affine_hamiltonian(space::Space; terms=model_terms(space.N), num_th=1)
    terms.N == space.N || throw(DimensionMismatch("term orbital count differs from space"))
    matrices = [sparse_operator(space,space,getproperty(terms,label);hermitian=true,num_th)
                for label in (:density,:gradient,:field)]
    AffineFamily(matrices, theta -> [1.0,-theta.U1,theta.h1])
end

function prepare(N::Integer; q1=0,q2=0,parity=0,ry=1,
                 sector=Sector(q1,q2,parity,ry), terms=model_terms(N),num_th=1)
    space = build_space(N;sector,num_th)
    family = affine_hamiltonian(space;terms,num_th)
    observables = (; L2=sparse_operator(space,space,terms.L2;hermitian=true,num_th),
                     C2=sparse_operator(space,space,terms.C2;hermitian=true,num_th))
    (;space,family,observables,terms)
end

"""
Rectangular O_lm with rows in target and columns in source, preserving complex
phases. Channels are :density, :field, and Cartesian :vector (component=1:5).
These are raw spherical-harmonic components at R²=N, not normalized CFT OPEs.
Both spaces currently have Lz=0, so only m=0 is supported.
"""
function transition(source::Space,target::Space;channel=:field,l=1,m=0,
                    component=5,terms=model_terms(source.N),num_th=1)
    source.N == target.N == terms.N || throw(DimensionMismatch("orbital counts differ"))
    m == 0 || throw(ArgumentError("Lz=0 spaces require m=0"))
    0 <= l < source.N || throw(ArgumentError("require 0 ≤ l < Norb"))
    1 <= component <= 5 || throw(ArgumentError("vector component must be in 1:5"))
    obs = channel == :density ? terms.density_obs :
          channel == :field ? terms.field_obs :
          channel == :vector ? terms.vector_obs[component] :
          throw(ArgumentError("unknown insertion channel $channel"))
    sparse_operator(source,target,SimplifyTerms(GetComponent(obs,l,m));num_th)
end

include("conformal.jl")
include("exact_l.jl")

end
