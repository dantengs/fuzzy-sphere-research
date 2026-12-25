"""Repeat the guard evaluation at exactly the unguarded audit's seven endpoint pairs."""
from pathlib import Path
import os
import sys
import native_hooks as H
import spin_probe as spin
import json

root=H.root
lib=root/'guarded'/'libguard.so'
i=int(sys.argv[2])
anchor_record=json.loads((root/f'precision_{i}.json').read_text())
p=anchor_record['pair_index']
dest=root/'guarded'/'fixed_pairs'
dest.mkdir(exist_ok=True)
os.chdir(dest)
class Guard(spin.SpinBatch):
    def __init__(self,n,path):
        super().__init__(n,lib)
spin.SpinBatch=Guard
# Freeze the endpoint index in an otherwise byte-identical copy of the direct-product audit.
source=(root/'audit_mp.py').read_text()
selection="p=gaps[worst]['pair_index']"
assert source.count(selection)==1
exec(compile(source.replace(selection,'p='+str(p)),str(root/'audit_mp.py'),'exec'))
assert report['selected_pair']==anchor_record['selected_pair']
