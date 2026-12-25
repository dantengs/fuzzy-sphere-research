# 下载集群有、本地没有的数据文件，按 N 放进数据副本，校验 SHA，追加到 file_manifest。
import base64, csv, hashlib, io, os, re, subprocess, sys, tarfile, tempfile
import pandas as pd
A = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
cat = A + '/catalog/'; PULL = sys.argv[1]
d = pd.read_csv(cat + 'cluster_only_files.csv', encoding='utf-8-sig')
d = d[~d.path.str.contains('\n')]
open(PULL + '/cluster_only.list', 'w', encoding='utf-8', newline='\n').write('\n'.join(d.path) + '\n')
L = PULL + '/cluster_only.list'
subprocess.run(['scp', '-q', L, 'ResearchCluster:/nfs/work/researcher/review/audit_Nle12_20261101/pull/cluster_only.list'], check=True)
subprocess.run(['ssh', 'ResearchCluster', 'cd /nfs/work/researcher && nice -n 19 tar czf review/audit_Nle12_20261101/pull/cluster_only.tgz --ignore-failed-read -T review/audit_Nle12_20261101/pull/cluster_only.list'], check=False)
subprocess.run(['scp', '-q', 'ResearchCluster:/nfs/work/researcher/review/audit_Nle12_20261101/pull/cluster_only.tgz', PULL + '/cluster_only.tgz'], check=True)
NTOK = re.compile(r'(?:^|[/_\-.])(?:N|n|nm|norb|N_)(\d{1,2})(?=$|[/_\-.]|[a-z]*[/_.])')
want = dict(zip(d.path, d.sha256))
rows = []; bad = 0; miss = set(want)
with tarfile.open(PULL + '/cluster_only.tgz') as t:
    for m in t:
        if not m.isfile() or m.name not in want: continue
        b = t.extractfile(m).read(); h = hashlib.sha256(b).hexdigest()
        miss.discard(m.name)
        if h != want[m.name]: bad += 1; continue
        toks = [int(x) for x in NTOK.findall(m.name) if 3 <= int(x) <= 12]
        base = f'N{toks[-1]:02d}' if toks else 'multi_N'
        root = re.sub(r'[^\w.\-]', '_', re.match(r'^(Tcc_v0\.0\.1_20261011/[^/]+/[^/]+|review/[^/]+|[^/]+)', m.name).group(1))[:60]
        rel = f"{base}/raw/cluster_only__{root}/{h[:8]}__{os.path.basename(m.name)}"[:220]
        dst = A + '/data/' + rel
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        open(dst, 'wb').write(b)
        rows.append([h, len(b), toks[-1] if toks else 'multi', 'cluster_only', root, 'cluster_only', rel, 1, 'cluster:/nfs/work/researcher/' + m.name])
print('downloaded', len(rows), 'bad sha', bad, 'missing from tar', len(miss))
with open(cat + 'file_manifest.csv', 'a', encoding='utf-8', newline='') as g:
    csv.writer(g).writerows(rows)
