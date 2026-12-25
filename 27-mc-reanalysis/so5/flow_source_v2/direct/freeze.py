"""Create a code+input lock once, before accessing any fit outputs."""
import direct
from pathlib import Path
assert not Path("CODE.lock.json").exists()
names=["PLAN.md","PLAN.lock.json","paper.pdf","input.csv","read_pdf.py","direct.py","freeze.py","extraction.json","fig2b_check.csv"]
direct.write("CODE.lock.json",dict(utc=direct.stamp(),files=direct.fingerprint(names)))
