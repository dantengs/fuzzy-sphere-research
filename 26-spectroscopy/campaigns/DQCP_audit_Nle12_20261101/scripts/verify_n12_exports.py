# 用 10-28 的内存导出器（只读、不写集群）重新导出 N12 主链 KK/OPE，并与本地副本逐字节比较。
import base64, hashlib, json, os, subprocess, sys
A = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = r'E:\CodeXFiles\fuzzy sphere计算事务\N12_latest_blind_20261028\source_snapshot'
JULIA = '/cluster/releases/current/software/julia/1.11.7/bin/julia'
BASE = '/nfs/work/researcher/Tcc_v0.0.1_20261011'
JOBS = [('kk', SRC + r'\export_kk_memory.jl', BASE + '/results/supp_v0116_20261012/N12', A + '/data/N12/blind_inputs/kk'),
        ('ope', SRC + r'\export_ope_memory.jl', BASE + '/results/fullQ_mainchain_20261028/N12', A + '/data/N12/blind_inputs/ope')]
res = {}
for label, src, remote, local in JOBS:
    cmd = ['ssh', '-o', 'BatchMode=yes', 'ResearchCluster', f'{JULIA} --startup-file=no --compiled-modules=no --history-file=no - {remote} /__memory__/N12']
    p = subprocess.run(cmd, input=open(src, 'rb').read(), stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=900)
    if p.returncode:
        print(label, 'failed', p.stderr[-800:].decode(errors='replace')); sys.exit(1)
    b = p.stdout; i = 0
    assert b.startswith(b'BLIND_EXPORT_V1\n'); i = 16
    n = same = 0; diffs = []
    while True:
        j = b.index(b'\n', i); line = b[i:j]; i = j + 1
        if line == b'END': break
        _, name, size, digest = line.split(b'\t')
        name = base64.b64decode(name).decode(); size = int(size)
        data = b[i:i + size]; i += size + 1
        assert hashlib.sha256(data).hexdigest() == digest.decode()
        n += 1
        q = os.path.join(local, name)
        ok = os.path.exists(q) and open(q, 'rb').read() == data
        same += ok
        if not ok: diffs.append(name)
    res[label] = dict(files=n, identical=same, diffs=diffs)
    print(label, res[label])
json.dump(res, open(A + '/catalog/n12_reexport_check.json', 'w'), indent=1)
