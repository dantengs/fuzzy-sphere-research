"""Fresh, read-only cluster exports, transmitted in memory; no remote writes."""
from pathlib import Path
import base64, hashlib, json, subprocess, sys
ROOT=Path(__file__).resolve().parent
SSH=r'C:\Windows\System32\OpenSSH\ssh.exe'
JULIA='/cluster/releases/current/software/julia/1.11.7/bin/julia'
BASE='/nfs/work/researcher/Tcc_v0.0.1_20261011'
RUN=BASE+'/results/supp_v0116_20261012/N12'
FULL=BASE+'/results/fullQ_mainchain_20261028/N12'
def sha(x):return hashlib.sha256(x).hexdigest()
def replace_once(s,a,b):
    assert s.count(a)==1,a
    return s.replace(a,b)
def unpack(archive,out):
    receipts={}
    with archive.open('rb') as f:
        assert f.readline()==b'BLIND_EXPORT_V1\n'
        while True:
            line=f.readline()
            if line==b'END\n':break
            _,name,size,digest=line.rstrip(b'\n').split(b'\t')
            name=base64.b64decode(name).decode();rel=Path(name)
            assert not rel.is_absolute() and '..' not in rel.parts
            data=f.read(int(size));assert len(data)==int(size) and f.read(1)==b'\n'
            assert sha(data)==digest.decode()
            p=out/rel;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(data)
            receipts[name]={'bytes':len(data),'sha256':sha(data)}
        assert not f.read()
    return receipts
def run_julia(label,source,remote,out):
    archive=ROOT/'downloads'/f'{label}.stream'
    if archive.exists():raise RuntimeError('Refuse overwrite '+str(archive))
    cmd=[SSH,'-o','BatchMode=yes','-o','ConnectTimeout=20','ResearchCluster',
         f'{JULIA} --startup-file=no --compiled-modules=no --history-file=no - {remote} /__memory__/N12']
    (ROOT/'source_snapshot'/f'export_{label}_memory.jl').write_text(source,encoding='utf-8',newline='\n')
    with archive.open('wb') as stdout,(ROOT/'logs'/f'fetch_{label}.stderr').open('wb') as stderr:
        p=subprocess.run(cmd,input=source.encode(),stdout=stdout,stderr=stderr,timeout=240)
    if p.returncode:raise RuntimeError(f'{label} export failed; see stderr')
    return unpack(archive,out)
TAIL='''main(ARGS[1], ARGS[2])
println(stdout, "BLIND_EXPORT_V1")
for path in sort(collect(keys(MEMORY_FILES)))
    data=MEMORY_FILES[path];name=relpath(path,ARGS[2])
    println(stdout,"FILE\\t",base64encode(name),"\\t",length(data),"\\t",bytes2hex(sha256(data)))
    write(stdout,data);write(stdout,UInt8(10))
end
println(stdout,"END")'''
def fetch():
    kk=(ROOT.parent/'N12_mainchain_blind_20261028/readonly_export_kk.jl').read_text(encoding='utf-8')
    # This is source only: it already replaces every disk write with IOBuffer.
    assert 'BLIND_EXPORT_V1' in kk and 'mkpath(' not in kk
    krec=run_julia('kk',kk,RUN,ROOT/'inputs/kk/N12')
    s=(ROOT/'source_snapshot/cluster/export_ope_edges.jl').read_text(encoding='utf-8')
    s=replace_once(s,'using Serialization, SHA','using Serialization, SHA, Base64\nconst MEMORY_FILES=Dict{String,Vector{UInt8}}()')
    s=replace_once(s,'load(p) = deserialize(joinpath(p, "payload.jls"))','''function load(p)
        b=read(joinpath(p,"payload.jls")); expected=strip(read(joinpath(p,"sha256.txt"),String))
        bytes2hex(sha256(b))==expected || error("checkpoint SHA mismatch: "*p)
        deserialize(IOBuffer(b))
    end''')
    s=replace_once(s,'    mkpath(joinpath(out, "ope_edges")); E = Any[]','    E = Any[]')
    s=replace_once(s,'        open(bin, "w") do io; for M in x.overlaps; write(io, Float64.(M)); end; end',
       '        io=IOBuffer();for M in x.overlaps;write(io,Float64.(M));end;MEMORY_FILES[bin]=take!(io)')
    s=replace_once(s,'bytes2hex(open(sha256, bin))','bytes2hex(sha256(MEMORY_FILES[bin]))')
    s=replace_once(s,'    open(io -> jw(io, meta), joinpath(out, "ope_meta.json"), "w")',
       '    io=IOBuffer();jw(io,meta);MEMORY_FILES[joinpath(out,"ope_meta.json")]=take!(io)')
    s=replace_once(s,'    println("exported ",','    println(stderr, "exported ",')
    s=replace_once(s,'main(ARGS[1], ARGS[2])',TAIL)
    assert 'mkpath(' not in s and ', "w")' not in s
    orec=run_julia('ope',s,FULL,ROOT/'inputs/ope/N12')
    script=r'''
import os,json,base64,hashlib,re
B='/nfs/work/researcher/Tcc_v0.0.1_20261011'
files={};provenance={}
def add(src,dest):
    b=open(src,'rb').read();files[dest]=base64.b64encode(b).decode()
    provenance[dest]={'source':src,'source_sha256':hashlib.sha256(b).hexdigest()}
for n in ['parity.csv','parity_kk.csv']:
    add(B+'/results/parity_20261013/N12/'+n,'physics/N12/'+n)
add(B+'/results/supp_v0116_20261012/N12/coverage_run.toml','physics/N12/coverage_run.toml')
p=B+'/results/ope3_20261013/N12/ope3.toml'
if not os.path.isfile(p):
    import glob
    candidates=glob.glob(B+'/results/*/N12/ope3.toml')
    candidates=[x for x in candidates if 'shadow' not in x]
    if len(candidates)!=1:raise RuntimeError('Cannot uniquely resolve ope3: '+repr(candidates))
    p=candidates[0]
b=open(p,'rb').read();text=b.decode()
allowed=['phi_normalization','vacuum_expectation_Os','Z_T','Z_S_raw','beta','N','g','alpha','E0','run']
clean='\n'.join(line for line in text.splitlines() if any(re.match('^'+re.escape(k)+r'\s*=',line) for k in allowed))+'\n'
files['physics/N12/ope3.toml']=base64.b64encode(clean.encode()).decode()
provenance['physics/N12/ope3.toml']={'source':p,'source_sha256':hashlib.sha256(b).hexdigest(),'whitelist':allowed,'named_fields_excluded':True}
for n in ['run_manifest.toml','export_verification.toml']:
    add(B+'/results/fullQ_mainchain_20261028/N12/'+n,'ope/N12/'+n)
for n in ['fullq-5813.out','fullq-5813.mem.tsv']:
    add(B+'/review/n12_mainchain_blind_20261028/'+n,'receipts/'+n)
print(json.dumps({'files':files,'provenance':provenance}))
'''
    p=subprocess.run([SSH,'-o','BatchMode=yes','ResearchCluster','python3 -'],input=script.encode(),capture_output=True,timeout=60)
    if p.returncode:raise RuntimeError(p.stderr.decode(errors='replace'))
    data=json.loads(p.stdout)
    for name,b64 in data['files'].items():
        dest=ROOT/'inputs'/name;dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(base64.b64decode(b64))
    receipt=dict(remote_filesystem_writes=False,remote_raw_eigenvectors_read=False,kk=krec,ope=orec,metadata=data['provenance'])
    (ROOT/'FETCH_RECEIPT.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
    print('Fresh export complete:',len(krec),'KK files;',len(orec),'OPE files; calibration whitelist applied.')
if __name__=='__main__':fetch()
