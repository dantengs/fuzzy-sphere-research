#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONPATH="$PWD/../source_8924d773"
/nfs/work/researcher/venv_dqcp_v2/bin/python -B -u - <<'PY'
from migrate import *
from dqcp_v2.current_reanalysis import analyze_manifest,confirm
import math
p=path(SNAP,'theta_deep')
require(sha(p)==read(HERE/'dispatch.json')['frozen']['theta_deep'],"snapshot changed")
d=read(p)
verify_code(d)
require(d['status']=='COMPLETED_CURRENT_ARM' and set(d['planned_chain_ids'])==set(d['completed_chain_ids'])==ALL,'wrong coverage')
main=HERE/'checks/recovered_main.json'
require(sha(main)==read(HERE/'checks/main_receipt.json')['manifest_sha256'],'changed main')
m=analyze_manifest(main)
t=analyze_manifest(p)
ctl=confirm({'main':m,'theta_deep':t},('main','theta_deep'))
cmp=ctl['controls']['theta_deep']
fit=t['fits']['current']
r=read(HERE/'checks/main_receipt.json')
out={'role':'two_arm_diagnostic_only','count':t['completed'],'manifest_sha256':sha(p),'fit':fit,'ED':r['ED'],'z':(fit['value']-r['ED'])/fit['se'],'comparison':cmp,'strict_flags':ctl['flags'],'numerical_agreement_only':cmp['independent_statistical_agreement'] and cmp['bound']<=cmp['budget']}
write(HERE/'checks/deep_receipt.json',out)
print(out['count'],fit['value'],fit['se'],fit['failed_checks'],cmp)
PY
