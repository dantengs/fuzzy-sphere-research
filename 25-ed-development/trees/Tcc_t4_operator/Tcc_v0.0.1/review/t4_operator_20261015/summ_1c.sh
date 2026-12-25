for n in $@; do A=$(grep -E "^alpha" ../../../results/ope3_20261012/N$n/ope3.toml | awk '{print $3}'); E=$(grep -E "^E0" ../../../results/ope3_20261012/N$n/ope3.toml | awk '{print $3}')
for s in 0; do python3 analyze_1c.py c/N$n $A $E $s > c/N$n/analysis_s$s.json; python3 -c "
import json; d=json.load(open('c/N$n/analysis_s$s.json'))
print('N$n s=$s D=%.4f K=%.3f RD_Q=%.3f/%.3f l224Q=%.4f l442Q=%.4f others=%s'%(d['Delta_D'],d['K_pure'],d['RD_Q_meas'],d['RD_Q_pure'],d['l224_Q'],d['l442_Q'],d['others'][:3]))
for k in d:
  if k.startswith(('O0','O1','3op')):
    r=d[k]; print('  %-8s dz=%7.3f l224=%9.4f l444=%10.3f l442=%9.4f %s'%(k,r['dz'],r['l224'],r['l444'],r['l442'],('beta=%.4f zrel=%.4f'%(r['beta'],r['z_rel'])) if 'beta' in r else ''))
"; done; done
