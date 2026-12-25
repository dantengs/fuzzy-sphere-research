from pathlib import Path
import re,html,json
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib import colors
from reportlab.lib.enums import TA_JUSTIFY
from reportlab.platypus import SimpleDocTemplate,Paragraph,Spacer,PageBreak
from reportlab.lib.pagesizes import A4
from pypdf import PdfReader
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
OUT=ROOT/'output/pdf';OUT.mkdir(parents=True,exist_ok=True)
name='SO5约化后OPE计算与旧版等价性'
pdfmetrics.registerFont(TTFont('YaHei','C:/Windows/Fonts/msyh.ttc',subfontIndex=0))
pdfmetrics.registerFont(TTFont('YaHeiBold','C:/Windows/Fonts/msyhbd.ttc',subfontIndex=0))
pdfmetrics.registerFont(TTFont('MathSymbols','C:/Windows/Fonts/seguisym.ttf'))
styles={
 'body':ParagraphStyle('body',fontName='YaHei',fontSize=10.3,leading=17.2,spaceAfter=10,textColor=colors.HexColor('#263747'),wordWrap='CJK',splitLongWords=True),
 'h1':ParagraphStyle('h1',fontName='YaHeiBold',fontSize=20,leading=29,spaceAfter=15,textColor=colors.HexColor('#163e60'),wordWrap='CJK'),
 'h2':ParagraphStyle('h2',fontName='YaHeiBold',fontSize=15,leading=22,spaceAfter=16,textColor=colors.HexColor('#163e60'),wordWrap='CJK'),
}
def footer(c,d):
    w,h=A4;c.setStrokeColor(colors.HexColor('#bfd0db'));c.line(44,42,w-44,42)
    c.setFont('YaHei',8);c.setFillColor(colors.HexColor('#62788a'))
    c.drawString(44,28,'SO(5)约化后的微观OPE比值 | 源码审查与接入设计')
    c.drawRightString(w-44,28,str(d.page))
    if d.page>1:
        c.setFont('YaHei',8);c.drawString(44,h-28,'beta_v0.3.2 · 2026-09-21')
text=(HERE/(name+'.md')).read_text(encoding='utf-8')
story=[]
for pi,page in enumerate(text.split('<!-- page -->')):
    if pi:story.append(PageBreak())
    for para in re.split(r'\n\s*\n',page.strip()):
        style='body'
        if para.startswith('# '):style='h1';para=para[2:]
        elif para.startswith('## '):style='h2';para=para[3:]
        para=para.replace('\n',' ').replace('Õ','O_red')
        glyphs=pdfmetrics.getFont('YaHei').face.charWidths
        fallback=pdfmetrics.getFont('MathSymbols').face.charWidths
        missing={c for c in para if ord(c) not in glyphs and ord(c) not in fallback}
        assert not missing,missing
        para=''.join(html.escape(c) if ord(c) in glyphs else '<font name="MathSymbols">'+html.escape(c)+'</font>' for c in para)
        para=re.sub(r'\*\*(.*?)\*\*',r'<font name="YaHeiBold">\1</font>',para)
        story.append(Paragraph(para,styles[style]))
doc=SimpleDocTemplate(str(OUT/(name+'.pdf')),pagesize=A4,rightMargin=44,leftMargin=44,topMargin=49,bottomMargin=55,
    title=name,author='项目源码审查',pageCompression=1)
doc.build(story,onFirstPage=footer,onLaterPages=footer)
reader=PdfReader(OUT/(name+'.pdf'))
audit={'pages':len(reader.pages),'text_lengths':[len(p.extract_text()) for p in reader.pages],'pdf':str(OUT/(name+'.pdf'))}
(HERE/'pdf_text_audit.json').write_text(json.dumps(audit,ensure_ascii=False,indent=2),encoding='utf-8')
print(audit)
