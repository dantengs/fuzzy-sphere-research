from pathlib import Path
import hashlib,json
HERE=Path(__file__).resolve().parent
WORK=HERE.parents[2]
BASE=WORK/'n12_kk_ope_20261002/vendor/FuzzifiED.jl'
CAND=HERE/'candidate/FuzzifiED.jl'
rel=Path('src/so3lver/core/comp_operator.jl')
original=(BASE/rel).read_bytes()
assert hashlib.sha256(original).hexdigest()=='192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da'
text=original.decode()
newline='\r\n' if '\r\n' in text else '\n'
text=text.replace('\r\n','\n')
old='''                    output = @view stf[irng]
                    tmp = @view scratch[1 : length(irng)]
'''
assert text.count(old)==1
text=text.replace(old,'')
old='''                            _KronMul!(tmp, blocks, (@view std[jrng]), scr2)
                            output .+= (coeff * fac9j) .* tmp'''
new='''                            _CompKronAccumulate!(stf, irng, scratch, blocks,
                                                 std, jrng, scr2, coeff * fac9j)'''
assert text.count(old)==1;text=text.replace(old,new)
helper='''# Typed boundary for the repeated contraction/accumulation kernel. The outer
# task still exclusively owns irng, and scratch/scr2 remain task-private.
# Views are created and consumed within this concrete kernel; no broadcast
# expression or view wrapper escapes the hot outer channel loop.
function _CompKronAccumulate!(stf::Vector{T}, irng::UnitRange{Int64},
                              scratch::Vector{T}, blocks::Vector{Matrix{T}},
                              std::Vector{T}, jrng::UnitRange{Int64},
                              scr2::Vector{T}, factor::T) where T
    tmp = @view scratch[1:length(irng)]
    _KronMul!(tmp, blocks, (@view std[jrng]), scr2)
    offset = first(irng) - 1
    @inbounds for i in eachindex(irng)
        stf[offset+i] += factor * scratch[i]
    end
    return nothing
end

'''
needle='function _KronMul!(y :: AbstractVector{T}, As, x :: AbstractVector{T}, scr :: Vector{T}) where T'
assert text.count(needle)==1;text=text.replace(needle,helper+needle)
(CAND/rel).write_bytes(text.replace('\n',newline).encode())
manifest=HERE/'candidate/env/Manifest.toml'
m=manifest.read_text(encoding='utf-8');m=m.replace(str(BASE).replace('\\','/'),str(CAND).replace('\\','/'))
assert str(CAND).replace('\\','/') in m
manifest.write_text(m,encoding='utf-8')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def tree(root):
    fs=sorted(root.rglob('*.jl'),key=lambda f:str(f)) # Julia String sort, not WindowsPath case-fold sort
    return hashlib.sha256('\n'.join(str(f.relative_to(root)).replace('\\','/')+':'+sha(f) for f in fs).encode()).hexdigest()
basefiles={str(f.relative_to(BASE)):sha(f) for f in BASE.rglob('*') if f.is_file()}
candfiles={str(f.relative_to(CAND)):sha(f) for f in CAND.rglob('*') if f.is_file()}
assert basefiles.keys()==candfiles.keys()
changed=[f for f in basefiles if basefiles[f]!=candfiles[f]]
assert changed==[str(rel)]
out=dict(changed_files=changed,baseline_tree_sha256=tree(BASE/'src'),candidate_tree_sha256=tree(CAND/'src'),
 baseline_comp_sha256=sha(BASE/rel),candidate_comp_sha256=sha(CAND/rel),
 baseline_seg_sha256=sha(BASE/'src/so3lver/core/seg_operator.jl'),candidate_seg_sha256=sha(CAND/'src/so3lver/core/seg_operator.jl'))
(HERE/'candidate/source_identity.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
