"""Download explicit arXiv v3, compare to the existing PDF, extract source text.

Run with the bundled Python, which provides pypdf. Does not write original files.
"""
from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json
import urllib.request
from pypdf import PdfReader

ROOT=Path(__file__).resolve().parent
LOCAL=Path(r"E:\CodeXFiles\fuzzy sphere计算优化\analysis\paper_tables_ope_spectrum_audit_20261012\papers\2306.16435.pdf")
URL="https://arxiv.org/pdf/2306.16435v3"
CURRENT=ROOT/"arxiv_2306.16435v3_current.pdf"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    if not CURRENT.exists():
        CURRENT.write_bytes(urllib.request.urlopen(URL,timeout=45).read())
    else:
        # Existing explicit-version bytes can be re-verified offline.
        print("Using saved explicit-version PDF; delete only this downloaded copy to force refresh.")
    doc=PdfReader(CURRENT)
    receipt={"url":URL,"local_path":str(LOCAL),"saved_current_path":str(CURRENT),
             "checked_utc":datetime.now(timezone.utc).isoformat(),
             "local_sha256":digest(LOCAL),"current_sha256":digest(CURRENT),
             "byte_identical":LOCAL.read_bytes()==CURRENT.read_bytes(),
             "current_bytes":CURRENT.stat().st_size,"pages":len(doc.pages),
             "page_boxes_pt":[list(map(float,p.mediabox)) for p in doc.pages],
             "metadata":dict(doc.metadata)}
    assert receipt["byte_identical"]
    assert len(doc.pages)==19
    for i,page in enumerate(doc.pages):
        (ROOT/f"page_{i+1:02d}.txt").write_text(page.extract_text(),encoding="utf-8")
    (ROOT/"source_verification_receipt.json").write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding="utf-8")
    print(json.dumps(receipt,ensure_ascii=False,indent=2))


if __name__=="__main__":
    main()
