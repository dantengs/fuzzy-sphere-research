"""Post-render geometry, glyph coverage and contact sheets for visual review."""
from pathlib import Path
import json
from PIL import Image, ImageOps, ImageDraw
import pdfplumber
from pypdf import PdfReader
from reportlab.pdfbase.ttfonts import TTFont

ROOT = Path(__file__).resolve().parent
OUT = ROOT/'output'
PRE = ROOT/'tmp/previews'
fonts = [TTFont('Q'+str(i), 'C:/Windows/Fonts/'+f) for i,f in enumerate(['times.ttf','timesbd.ttf','timesi.ttf'])]
report = {'geometry_outliers': [], 'missing_glyphs': [], 'pages_rendered': {}, 'contact_sheets': []}
for file in (OUT/'pdf').glob('*.pdf'):
    with pdfplumber.open(file) as doc:
        for n,page in enumerate(doc.pages,1):
            for ch in page.chars:
                if ch['x0'] < 24 or ch['x1'] > page.width-24 or ch['top'] < 15 or ch['bottom'] > page.height-12:
                    report['geometry_outliers'].append([file.name,n,ch['text'],ch['x0'],ch['x1'],ch['top'],ch['bottom']])
    reader = PdfReader(file)
    used = set(''.join(p.extract_text() for p in reader.pages))
    for ch in sorted(used):
        if not ch.isspace() and not all(ord(ch) in f.face.charToGlyph for f in fonts):
            report['missing_glyphs'].append([file.name,ch,hex(ord(ch))])

for prefix in ['spectrum','ope']:
    paths = sorted(PRE.glob(prefix+'-*.png'))
    report['pages_rendered'][prefix]=len(paths)
    for start in range(0,len(paths),12):
        sheet = Image.new('RGB',(1480,900),'#dce2e7')
        draw = ImageDraw.Draw(sheet)
        for j,path in enumerate(paths[start:start+12]):
            im=Image.open(path).convert('RGB')
            im.thumbnail((360,260))
            x=(j%4)*370+(370-im.width)//2
            y=(j//4)*300+22
            sheet.paste(im,(x,y))
            draw.text(((j%4)*370+12,(j//4)*300+5),path.stem,fill='black')
        dest=PRE/f'contact_{prefix}_{start//12+1}.jpg'
        sheet.save(dest,quality=92)
        report['contact_sheets'].append(str(dest))
assert report['pages_rendered']=={'spectrum':35,'ope':39}
(OUT/'VISUAL_QA.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(report,ensure_ascii=False,indent=2))
