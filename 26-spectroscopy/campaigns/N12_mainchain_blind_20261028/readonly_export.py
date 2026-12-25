"""Read small Julia checkpoints on ResearchCluster, returning an in-memory export.

Remote source has no filesystem writes. Local archive/files are new task output.
"""
from pathlib import Path
import argparse,base64,hashlib,json,subprocess

ROOT=Path(__file__).resolve().parent
ORIGINAL=ROOT.parent/'N12_blind_dual_gate_20261025/source_snapshot/cluster/export_kk.jl'
SSH=r'C:\Windows\System32\OpenSSH\ssh.exe'
JULIA='/cluster/releases/current/software/julia/1.11.7/bin/julia'
RUNS={'shadow':'/nfs/work/researcher/Tcc_v0.0.1_20261011/results/N12_shadow_20261024',
      'mainchain':'/nfs/work/researcher/Tcc_v0.0.1_20261011/results/supp_v0116_20261012/N12'}

def build():
    s=ORIGINAL.read_text(encoding='utf-8')
    def replace(old,new):
        nonlocal s
        assert s.count(old)==1,old
        s=s.replace(old,new)
    replace('using Serialization, SHA, Printf','using Serialization, SHA, Printf, Base64\nconst MEMORY_FILES = Dict{String,Vector{UInt8}}()')
    replace('    mkpath(joinpath(out, "edges"))','    # All outputs below are memory buffers; no directory is created.')
    replace('''        open(bin, "w") do io
            write(io, Float64.(e.overlaps[1])); write(io, Float64.(e.overlaps[2])); write(io, Float64.(e.image_gram))
        end''','''        io = IOBuffer()
        write(io, Float64.(e.overlaps[1])); write(io, Float64.(e.overlaps[2])); write(io, Float64.(e.image_gram))
        MEMORY_FILES[bin] = take!(io)''')
    replace('bytes2hex(open(sha256, bin))','bytes2hex(sha256(MEMORY_FILES[bin]))')
    replace('    open(io -> jw(io, meta), joinpath(out, "meta.json"), "w")',
            '    io = IOBuffer(); jw(io, meta); MEMORY_FILES[joinpath(out, "meta.json")] = take!(io)')
    replace('    println("exported ",','    println(stderr, "exported ",')
    replace('main(ARGS[1], ARGS[2])','''main(ARGS[1], ARGS[2])
println(stdout, "BLIND_EXPORT_V1")
for path in sort(collect(keys(MEMORY_FILES)))
    data = MEMORY_FILES[path]; name = relpath(path, ARGS[2])
    println(stdout, "FILE\\t", base64encode(name), "\\t", length(data), "\\t", bytes2hex(sha256(data)))
    write(stdout, data); write(stdout, UInt8(10))
end
println(stdout, "END")''')
    assert 'mkpath(' not in s and 'open(bin, "w")' not in s and ', "w")' not in s
    path=ROOT/'readonly_export_kk.jl'
    path.write_text(s,encoding='utf-8',newline='\n')
    return path

def unpack(label):
    archive=ROOT/'downloads'/f'{label}.stream'
    out=ROOT/'exported'/label/'kk/N12'
    if out.exists() and any(out.iterdir()):raise ValueError('refuse overwrite '+str(out))
    files={}
    with archive.open('rb') as f:
        assert f.readline()==b'BLIND_EXPORT_V1\n'
        while True:
            line=f.readline()
            if line==b'END\n':break
            fields=line.rstrip(b'\n').split(b'\t')
            assert len(fields)==4 and fields[0]==b'FILE',line[:200]
            name=base64.b64decode(fields[1]).decode('utf-8')
            rel=Path(name)
            assert not rel.is_absolute() and '..' not in rel.parts
            assert name=='meta.json' or (name.startswith('edges/') and name.endswith('.f64'))
            size=int(fields[2]);assert 0<=size<100_000_000
            data=f.read(size);assert len(data)==size and f.read(1)==b'\n'
            digest=hashlib.sha256(data).hexdigest();assert digest==fields[3].decode()
            path=out/rel;path.parent.mkdir(parents=True,exist_ok=True);path.write_bytes(data)
            files[name]={'bytes':size,'sha256':digest}
        assert not f.read()
    meta=json.loads((out/'meta.json').read_text(encoding='utf-8'))
    receipt={'run':RUNS[label],'local_output':str(out),'files':files,
        'blocks':list(meta['blocks']),'edge_count':len(meta['edges']),
        'remote_filesystem_writes':False,'remote_raw_eigenvectors_loaded':False,
        'adapter_sha256':hashlib.sha256((ROOT/'readonly_export_kk.jl').read_bytes()).hexdigest()}
    (ROOT/f'{label}_export_receipt.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
    print('Exported',label,len(files),'files,',len(meta['blocks']),'blocks,',len(meta['edges']),'edges')

def run(label):
    script=build();downloads=ROOT/'downloads';downloads.mkdir(exist_ok=True)
    archive=downloads/f'{label}.stream'
    if archive.exists():raise ValueError('archive exists; use --unpack-only or a new output root')
    command=[SSH,'-o','BatchMode=yes','-o','ConnectTimeout=20','ResearchCluster',
        f'{JULIA} --startup-file=no --compiled-modules=no --history-file=no - {RUNS[label]} /__blind_memory__/N12']
    with script.open('rb') as stdin,archive.open('wb') as stdout,(downloads/f'{label}.stderr').open('wb') as stderr:
        result=subprocess.run(command,stdin=stdin,stdout=stdout,stderr=stderr,timeout=240)
    if result.returncode:raise RuntimeError('SSH/Julia failed; see local stderr file')
    unpack(label)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('label',choices=list(RUNS));p.add_argument('--unpack-only',action='store_true')
    args=p.parse_args()
    if args.unpack_only:unpack(args.label)
    else:run(args.label)
