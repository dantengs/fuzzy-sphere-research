"""Convert the already-authored archive to requested Markdown, without computation."""
from pathlib import Path
from datetime import datetime, timezone, timedelta
import hashlib, json, re
from docx import Document
from docx.oxml.ns import qn
from docx.table import Table
from docx.text.paragraph import Paragraph

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
doc=Document(HERE/'dqcp_dmrg_v001_conversation_report_zh.docx')
OUT=HERE/'dqcp_dmrg_v001_conversation_report_zh.md'

def math_text(node):
    tag=node.tag.split('}')[-1]
    if tag=='r':
        s=''.join(node.itertext())
        # m:r contains m:t, not Word's property text.
        s=''.join(n.text or '' for n in node.iter(qn('m:t')))
        for a,b in [('Δ',r'\Delta'),('λ',r'\lambda'),('−','-'),('²','^{2}'),('₂','_{2}')]: s=s.replace(a,b)
        s=s.replace('(stress)',r'(\mathrm{stress})')
        return s
    if tag=='sSub':
        base=math_text(node.find(qn('m:e')))
        sub=math_text(node.find(qn('m:sub')))
        if len(sub)>1 and sub.isalpha(): sub=r'\mathrm{'+sub+'}'
        return base+'_{'+sub+'}'
    if tag=='f': return r'\frac{'+math_text(node.find(qn('m:num')))+'}{'+math_text(node.find(qn('m:den')))+'}'
    return ''.join(math_text(child) for child in node)

def text(p):
    parts=[]
    for ch in p:
        if ch.tag==qn('w:hyperlink'):
            label=''.join(n.text or '' for n in ch.iter(qn('w:t')))
            rid=ch.get(qn('r:id')); url=doc.part.rels[rid].target_ref
            if label.endswith('  '+url): label=label[:-len(url)-2]
            parts.append('['+label.replace('[','').replace(']','')+']('+url+')')
        elif ch.tag in (qn('m:oMath'),qn('m:oMathPara')):
            parts.append('\n$$\n'+math_text(ch)+'\n$$\n')
        else:
            parts.append(''.join((n.text or '') if n.tag==qn('w:t') else '\n' for n in ch.iter() if n.tag in (qn('w:t'),qn('w:br')) and n.get(qn('w:type'))!='page'))
    return ''.join(parts).strip()

lines=[];toc=[]
for element in doc.element.body:
    if element.tag==qn('w:p'):
        para=Paragraph(element,doc);value=text(element)
        if not value: continue
        style=para.style.name
        if style=='Title':
            lines.append('# '+value.replace('\n',' '))
        elif style=='Heading 1':
            number=re.match(r'(\d+) ',value)
            if number:
                anchor='section-'+number.group(1)
                lines.append('<a id="'+anchor+'"></a>\n\n## '+value)
                toc.append((value,anchor))
            else: lines.append('## '+value)
        elif style=='Heading 2': lines.append('### '+value)
        else: lines.append(value)
    elif element.tag==qn('w:tbl'):
        table=Table(element,doc)
        rows=[[cell.text.replace('|',r'\|').replace('\n','<br>') for cell in row.cells] for row in table.rows]
        rendered=['| '+' | '.join(rows[0])+' |','| '+' | '.join(['---']*len(rows[0]))+' |']
        rendered+=['| '+' | '.join(row)+' |' for row in rows[1:]]
        lines.append('\n'.join(rendered))

body='\n\n'.join(lines)+'\n'
toc_text='## 阅读索引\n\n- [1 结论和归档范围](#section-1)\n'+'\n'.join('- ['+name+'](#'+anchor+')' for name,anchor in toc)
intro='> **归档状态：用户已取消计算，不自动续算。** 本文为最终 Markdown 记录；旧 Word/PDF 属于撰写过程产物。\n> 数据截止至 2026 年 10 月 16 日 12:48 取消时；本次整理未恢复数值计算。\n\n证据附件：[文件与 SHA256 清单](evidence_manifest.json) · [源码快照哈希](source_snapshot.sha256)。'
body=body.replace('dqcp_dmrg v0.0.1    2026年10月16日归档','dqcp_dmrg v0.0.1    2026年10月16日归档\n\n'+intro+'\n\n'+toc_text)
body=body.replace('正文第2至16节给出逐项依据','正文第2至17节给出逐项依据')
body=body.replace('本报告记录本次对话形成的研究目标','<a id="section-1"></a>\n\n## 1 结论和归档范围\n\n本报告记录本次对话形成的研究目标',1)
body=body.replace('本页','本节')
OUT.write_text(body,encoding='utf-8')

manifest_path=HERE/'evidence_manifest.json'
manifest=json.loads(manifest_path.read_text(encoding='utf-8'))
for name in ['README.md','docs/export_report_markdown.py','docs/dqcp_dmrg_v001_conversation_report_zh.md']:
    manifest['files_sha256'][name]=hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
manifest['final_document']=OUT.name
manifest['generated_beijing']=datetime.now(timezone(timedelta(hours=8))).isoformat()
manifest_path.write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
assert body.count('\n## ')>=17
assert '11.199681686645377' in body and '2.9458907233' in body and '取消' in body
print(OUT)
print('characters',len(body),'section_count',len(toc),'tables',len(doc.tables))
