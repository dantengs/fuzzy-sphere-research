"""Only artificial data in memory. Never read or write a scientific output."""
from io import BytesIO
import json
import sys
from pathlib import Path

import numpy as np
import pypdfium2 as pdfium
import pypdfium2.raw as raw
from PIL import Image, ImageFilter
from PyPDF2 import PdfReader, PdfWriter, Transformation

sys.path[:0]=[str(p) for p in Path(__file__).resolve().parents[:2]]
import brief
import cap_chart
import verify_render as read
import verify_brief as printed


def fixtures(mode):
    rows,signals=[],[]
    for n in range(3,13):
        ok="" if n>8 else str(n%3!=1)
        r=dict(N=str(n),verified_low_modes=ok)
        for i,k in enumerate(("d8_s","d8_j","d8_t","d8_DeltaS_J","d8_DeltaS_T","d8_ratio",
                              "r0_over_s","rS_over_s","rJ_over_j","rT_over_t")):
            value=-.91+((7*n+i*17)%61)/32
            if mode==1 and n<8:
                value=.01*(n-4)+i*.001
            if mode==2:
                value=0 if i<7 else .004*(n-5)
            r[k]=str(value)
        for k in ("DeltaS_J","DeltaS_T","ratio"):
            r["d7_"+k]=r["d8_"+k]
            r["d2_"+k]=str(float(r["d8_"+k])+.5) if not mode else r["d8_"+k]
            r["explicit_"+k]=str(float(r["d8_"+k])+.02*(n%3)) if ok else ""
        if n==4:
            r["rJ_over_j"]=""
        rows.append(r)
        v={k:str(1/n) for k in ("m","connected","weight","r0_over_connected",
                               "explicit_m","explicit_weight","transformed_DeltaS_J","transformed_DeltaS_T")}
        v.update(N=str(n),verified_low_modes=ok)
        if not ok:
            v["explicit_m"]=v["explicit_weight"]=""
        signals.append(v)
    return rows,signals


def numeric_controls():
    """Synthetic arithmetic only. No spectral files or solver functions."""
    a,b,z=[],[],[]
    for n in range(3,13):
        bad=n in (4,7)
        status={"N":str(n),"flags":"ARTIFICIAL" if bad else "",
                "verified_low_modes":str(not bad) if n<=8 else ""}
        row=dict(status)
        substitute=dict(leg="0",cut="1e-8",depth="8",N=str(n),connected_sq="16",
                        study_digest_match="True",m="1",connected="4",weight=".0625",
                        r0_over_connected=".5",contact_flags="")
        gaps=dict(s="4",j="8",t="16",DeltaS_J="1",DeltaS_T=".75",ratio=str(4/3))
        for p in ("d8_","d7_","explicit_"):
            row.update({p+k:"" if p=="explicit_" and n>8 else v for k,v in gaps.items()})
        for p in ("","transformed_"):
            substitute.update({p+k:v for k,v in gaps.items()})
        for key,d in zip("0SJT","ssjt"):
            row["r2_"+key]="4"
            row["r"+key+"_over_"+d]=str(2/int(gaps[d]))
        extra={k:"" if n>8 else v for k,v in
               (("explicit_norm","4"),("explicit_m","2"),("explicit_weight",".25"))}
        a.append(row)
        b.append(dict(substitute,**status,**extra))
        z.append(substitute)
    printed.arithmetic(a,b,z)
    for edits in [((0,1,"flags",""),),
                  ((0,1,"flags",""),(1,1,"flags","")),
                  ((0,9,"d8_DeltaS_J","-1"),),
                  ((1,9,"weight",".25"),(2,9,"weight",".25")),
                  ((0,8,"explicit_t","8"),)]:
        series=[[dict(r) for r in batch] for batch in (a,b,z)]
        for batch,i,key,x in edits:
            series[batch][i][key]=x
        try:
            printed.arithmetic(*series)
        except AssertionError:
            continue
        raise RuntimeError("substitution accepted")


def run():
    numeric_controls()
    read.np,read.Image,read.ImageFilter,read.pdfium=np,Image,ImageFilter,pdfium
    printed.pdfium,printed.raw=pdfium,raw
    for mode in range(3):
        rows,signals=fixtures(mode)
        chart=cap_chart.figure(rows)
        panels=json.loads(chart["DeltaS-points.json"])
        with Image.open(BytesIO(chart["DeltaS.png"])) as im:
            print("png",mode,read.audit(im,panels,188/72,True))
            if mode==0:
                try:
                    read.audit(Image.new("RGB",im.size,"white"),panels,188/72,True)
                except AssertionError:
                    pass
                else:
                    raise RuntimeError("blank sheet")
                changed=json.loads(chart["DeltaS-points.json"])
                changed[0]["series"][1]["coordinates"][-1][1]+=1
                try:
                    read.audit(im,changed,188/72,True)
                except AssertionError:
                    pass
                else:
                    raise RuntimeError("moved point")
        book=brief.format_pages(rows,signals,chart["DeltaS.pdf"],"0"*64)
        doc=pdfium.PdfDocument(book)
        assert len(doc)==3
        printed.pages(doc,rows,signals,"0"*64)
        native=pdfium.PdfDocument(chart["DeltaS.pdf"])
        a,b=printed.render(doc[1]),printed.render(native[0])
        assert a.size==b.size and a.tobytes()==b.tobytes()
        native.close()
        if mode==0:
            for edit in ({"d8_DeltaS_J":"11.22"},{"verified_low_modes":"False"}):
                proposed=rows[:-1]+[dict(rows[-1],**edit)]
                try:
                    printed.pages(doc,proposed,signals,"0"*64)
                except AssertionError:
                    pass
                else:
                    raise RuntimeError("wrong display accepted")
        for i in range(3):
            page=doc[i]
            if i==1:
                image=page.render(scale=5)
                print("pdf",mode,read.audit(image.to_pil(),panels,5))
                image.close()
            else:
                text=page.get_textpage()
                s=text.get_text_bounded()
                assert ("标量 S" if i==0 else "算符归属") in s
                assert s.count("未通过")>=1 if not i else True
                text.close()
            page.close()
        doc.close()
        if mode==0:
            changed_page=PdfReader(BytesIO(chart["DeltaS.pdf"])).pages[0]
            changed_page.add_transformation(Transformation().translate(tx=7,ty=0))
            changed_data=BytesIO()
            writer=PdfWriter()
            writer.add_page(changed_page)
            writer.write(changed_data)
            doc=pdfium.PdfDocument(changed_data.getvalue())
            page=doc[0]
            image=page.render(scale=5)
            try:
                read.audit(image.to_pil(),panels,5)
            except AssertionError:
                pass
            else:
                raise RuntimeError("shifted PDF")
            finally:
                image.close()
                page.close()
                doc.close()
    print("LAYOUT PASS 3 display sets 1 arithmetic set 10 negative tests")


if __name__=="__main__":
    if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode):
        raise RuntimeError
    run()
