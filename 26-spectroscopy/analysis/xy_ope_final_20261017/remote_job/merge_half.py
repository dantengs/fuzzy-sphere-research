from pathlib import Path
import csv,json,hashlib
r=Path('/nfs/work/researcher/Tcc_XY_Final_20261017')
a=r/'N10/xy_blocks_raw.csv';b=r/'N10_half/xy_blocks_raw.csv';old=r/'N10/xy_blocks_integer.csv'
assert not old.exists()
with a.open(newline='') as f:ra=list(csv.DictReader(f))
with b.open(newline='') as f:rb=list(csv.DictReader(f))
assert ra and rb and set(ra[0])==set(rb[0])
assert {x['sector'] for x in ra}=={'s0_s0','s1_s1','s2_s2'}
assert {x['sector'] for x in rb}=={'half'}
assert all(int(x['N'])==10 for x in ra+rb)
receipt=dict(integer_rows=len(ra),half_rows=len(rb),integer_sha256=hashlib.sha256(a.read_bytes()).hexdigest(),half_sha256=hashlib.sha256(b.read_bytes()).hexdigest(),
             latest_half_input='/nfs/work/researcher/Tcc_v0.0.1_20261011/results/ope3_20261016/N10_L4',
             initial_job=4209,initial_verifier='failed_expected_four_sectors_because_old_half_input_was_cleaned',repair='reuse_integer_data_extract_only_latest_half_sector')
temp=a.with_suffix('.tmp')
with temp.open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(ra[0]));w.writeheader();w.writerows(ra+rb)
a.rename(old);temp.rename(a)
(r/'N10/merge_receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
print(json.dumps(receipt,indent=2))
