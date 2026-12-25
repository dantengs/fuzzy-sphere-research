from pathlib import Path
from zipfile import ZipFile
import xml.etree.ElementTree as ET
import hashlib,json,math

ROOT=Path(__file__).resolve().parent
BOOK=ROOT/'outputs/N12_blind_20261025/N12_blind_PD_gate090_vs085.xlsx'
NS={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def col(i):
    s=''
    while i>=0:s=chr(65+i%26)+s;i=i//26-1
    return s

def run():
    payload=json.loads((ROOT/'workbook_payload.json').read_text(encoding='utf-8'))
    checked=0
    with ZipFile(BOOK) as z:
        strings=[]
        if 'xl/sharedStrings.xml' in z.namelist():
            strings=[''.join(s.itertext()) for s in ET.fromstring(z.read('xl/sharedStrings.xml')).findall('s:si',NS)]
        for si,spec in enumerate(payload['sheets'],1):
            xml=ET.fromstring(z.read(f'xl/worksheets/sheet{si}.xml'))
            cells={c.attrib['r']:c for c in xml.findall('.//s:c',NS)}
            def value(c):
                if c is None:return None
                t=c.attrib.get('t');v=c.find('s:v',NS)
                assert t!='e',ET.tostring(c)
                if t=='s':return strings[int(v.text)]
                if t=='inlineStr':return ''.join(c.find('s:is',NS).itertext())
                if t=='str':return v.text if v is not None else None
                return float(v.text) if v is not None and v.text is not None else None
            for ri,row in enumerate([spec['headers'],*spec['rows']],5):
                for ci,expected in enumerate(row):
                    actual=value(cells.get(f'{col(ci)}{ri}'))
                    if expected is None:assert actual is None,(spec['name'],ri,ci,actual)
                    elif isinstance(expected,(int,float)):
                        assert isinstance(actual,(int,float)) and math.isclose(expected,actual,rel_tol=1e-12,abs_tol=1e-12),(spec['name'],ri,ci,expected,actual)
                    else:assert actual==expected or (expected=='' and actual is None),(spec['name'],ri,ci,expected,actual)
                    checked+=1
            for c in cells.values():value(c)
            assert xml.find('.//s:pane',NS) is not None
    plan=json.loads((ROOT/'frozen_plan.json').read_text(encoding='utf-8'))
    for f,h in plan['source_sha256'].items():assert sha(ROOT/'source_snapshot'/f)==h
    for v in plan['configs'].values():assert sha(Path(v['path']))==v['sha256']
    for tag in ('090','085'):
        path=ROOT/'runs'/('gate'+tag);m=json.loads((path/'MANIFEST.json').read_text(encoding='utf-8'))
        for f,h in m['outputs'].items():assert sha(path/f)==h
    result={'cells_compared':checked,'formula_and_data_errors':0,'frozen_source_and_config_unchanged':True,
        'two_blind_output_manifests_verified':True,'workbook_sha256':sha(BOOK),
        'independent_classification_check_sha256':sha(ROOT/'independent_threshold_check.json'),
        'independent_review_sha256':sha(ROOT/'independent_formal_review.json')}
    (ROOT/'delivery_checks.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(result))

if __name__=='__main__':run()
