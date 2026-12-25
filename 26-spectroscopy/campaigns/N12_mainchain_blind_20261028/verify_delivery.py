from pathlib import Path
from zipfile import ZipFile
import xml.etree.ElementTree as ET
import json,hashlib,math
ROOT=Path(__file__).resolve().parent
BOOK=ROOT/'outputs/N12_mainchain_20261028/N12_mainchain_spectrum_blind_gate090_vs085.xlsx'
NS={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def col(i):
 s=''
 while i>=0:s=chr(i%26+65)+s;i=i//26-1
 return s
def run():
 payload=json.loads((ROOT/'workbook_payload.json').read_text(encoding='utf-8'))
 checked=0
 with ZipFile(BOOK) as z:
  strings=[]
  if 'xl/sharedStrings.xml' in z.namelist():strings=[''.join(s.itertext()) for s in ET.fromstring(z.read('xl/sharedStrings.xml')).findall('s:si',NS)]
  for si,spec in enumerate(payload['sheets'],1):
   xml=ET.fromstring(z.read(f'xl/worksheets/sheet{si}.xml'))
   cells={c.attrib['r']:c for c in xml.findall('.//s:c',NS)}
   def value(c):
    if c is None:return None
    t=c.attrib.get('t');v=c.find('s:v',NS)
    assert t!='e'
    if t=='s':return strings[int(v.text)]
    if t=='inlineStr':return ''.join(c.find('s:is',NS).itertext())
    if t=='str':return v.text if v is not None else None
    return float(v.text) if v is not None and v.text is not None else None
   for ri,row in enumerate([spec['headers'],*spec['rows']],5):
    for ci,want in enumerate(row):
     got=value(cells.get(f'{col(ci)}{ri}'))
     if want is None:assert got is None
     elif isinstance(want,(int,float)):assert isinstance(got,(int,float)) and math.isclose(want,got,rel_tol=1e-12,abs_tol=1e-12),(spec['name'],ri,ci,want,got)
     else:assert got==want or (want=='' and got is None),(spec['name'],ri,ci,want,got)
     checked+=1
   for c in cells.values():value(c)
 for tag in ('090','085'):
  p=ROOT/f'runs/gate{tag}';m=json.loads((p/'MANIFEST.json').read_text(encoding='utf-8'))
  for f,h in m['outputs'].items():assert sha(p/f)==h
  for f,h in m['code'].items():assert sha(ROOT/'source_snapshot'/f)==h
  for f,h in m['input_files_sha256'].items():assert sha(Path(f))==h
 result={'cells_compared':checked,'errors':0,'source_and_input_hashes_verified':True,
  'workbook_sha256':sha(BOOK),'scope':'spectrum-only as explicitly selected by user; no fullQ submission'}
 (ROOT/'delivery_checks.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
 print(json.dumps(result))
if __name__=='__main__':run()
