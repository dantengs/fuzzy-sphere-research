"""Compare an independent 16-chain copy with one compacted chain; no source writes."""
import hashlib
import json
import os
from pathlib import Path
import shutil
import sys

from frontend import analysis
from analyze_checkpoints import load_group

BASE = Path('/nfs/work/researcher/dqcp_pilot_20261212.vARv0M')
PLAN = BASE/'pilot_first'
NAME = 'pilot_N8_g1p0_theta13p76_gaussian'
ORIGINAL = PLAN/NAME
ARCHIVE = BASE/'archive_staging/validation/n8g1_theta13p76_chain0_v2'
TEST = BASE/'archive_staging/group_probe_n8_20261213_v1'
PIN = 'e1aba0c74d6d912b9c1ba42890c948b1e1486fee0bb68c83ef057889c0d76c7f'
ARCHIVE_PIN = '2da033e7d2bcb43de51c61e0df46b06b24adaafea2f43d005f512f6b58a1c5cb'


def filehash(path):
    h=hashlib.sha256()
    with path.open('rb') as source:
        for block in iter(lambda:source.read(1024*1024),b''): h.update(block)
    return h.hexdigest()


def digest(value):
    return hashlib.sha256(json.dumps(value,sort_keys=True,allow_nan=False,separators=(',', ':')).encode()).hexdigest()


def main():
    if filehash(PLAN/'campaign.json') != PIN: raise ValueError('campaign pin mismatch')
    if filehash(Path(str(ARCHIVE)+'.verified.json')) != ARCHIVE_PIN:
        raise ValueError('archive verification pin mismatch')
    TEST.mkdir()  # exclusive; no reuse or cleanup
    copy_point=TEST/NAME; copy_point.mkdir()
    shutil.copy2(PLAN/'campaign.json', TEST/'campaign.json')
    shutil.copytree(ORIGINAL/'audit',copy_point/'audit')
    # Real copies rather than hard links so this experiment cannot mutate the source.
    for i in range(16):
        src=ARCHIVE if i==0 else ORIGINAL/f'chain-{i}'
        shutil.copytree(src,copy_point/f'chain-{i}',symlinks=False)
    orig=[ORIGINAL/f'chain-{i}' for i in range(16)]
    copied=[copy_point/f'chain-{i}' for i in range(16)]
    before=analysis.analyze(orig, top_k=10)
    after=analysis.analyze(copied, top_k=10)
    if before != after: raise ValueError('whole group analysis differs')
    # This also exercises campaign pin, exact 16-chain IDs and each success audit.
    group_before, streams_before=load_group(orig, [(0.48,0.80)], PIN)
    group_after, streams_after=load_group(copied, [(0.48,0.80)], PIN)
    if group_before != group_after or streams_before != streams_after:
        raise ValueError('registered group diagnostics differ')
    result=dict(status='PASS',source=str(ORIGINAL),copy=str(copy_point),
                copied_chains=16,compacted_chain=0,campaign_sha256=PIN,
                archive_manifest_sha256=filehash(Path(str(ARCHIVE)+'.verified.json')),
                whole_analysis_sha256=digest(before),group_diagnostics_sha256=digest(group_before),
                scope='one N8 pilot group; source and checkpoint data unchanged')
    output=TEST/'result.json'
    with output.open('x') as out:
        json.dump(result,out,sort_keys=True,indent=2);out.write('\n');out.flush();os.fsync(out.fileno())
    print(json.dumps(result))


if __name__=='__main__': main()
