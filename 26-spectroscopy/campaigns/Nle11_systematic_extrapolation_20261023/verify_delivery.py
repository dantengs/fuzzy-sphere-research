from pathlib import Path
from zipfile import ZipFile
import hashlib,json,math
import xml.etree.ElementTree as ET

ROOT=Path(__file__).resolve().parent
BOOK=ROOT/'outputs/Nle11_extrapolated_20261023/Nle11_systematic_extrapolation.xlsx'
NS={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}

def col(i):
    out=''
    while i>=0:out=chr(i%26+65)+out;i=i//26-1
    return out

def run():
    analysis=json.loads((ROOT/'analysis.json').read_text(encoding='utf-8'))
    for f,h in analysis['code_sha256'].items():assert hashlib.sha256((ROOT/f).read_bytes()).hexdigest()==h
    for f,key in [('protocol.json','protocol_sha256'),('inputs.json','inputs_sha256')]:
        assert hashlib.sha256((ROOT/f).read_bytes()).hexdigest()==analysis[key]
    payload=json.loads((ROOT/'result_tables.json').read_text(encoding='utf-8'))
    byid={r['id']:r for r in analysis['results']}
    for sheet in payload['sheets']:
        if sheet['kind'] not in ('spectrum','ope'):continue
        for row in sheet['rows']:
            r=byid[row[0].split('/')[0]]
            estimate,error=(row[8],row[9]) if sheet['kind']=='spectrum' else (row[4],row[5])
            assert estimate-error<=r['diagnostic_envelope'][0]+1e-12
            assert estimate+error>=r['diagnostic_envelope'][1]-1e-12
            assert r['stable']
    failed={r[0] for s in payload['sheets'] if s['kind']=='failed' for r in s['rows']}
    assert failed=={r['id'] for r in analysis['results'] if not r['stable']}
    compared=0
    with ZipFile(BOOK) as z:
        strings=[]
        if 'xl/sharedStrings.xml' in z.namelist():
            strings=[''.join(s.itertext()) for s in ET.fromstring(z.read('xl/sharedStrings.xml')).findall('s:si',NS)]
        for si,spec in enumerate(payload['sheets'],1):
            xml=ET.fromstring(z.read(f'xl/worksheets/sheet{si}.xml'))
            cells={c.attrib['r']:c for c in xml.findall('.//s:c',NS)}
            def val(cell):
                if cell is None:return None
                t=cell.attrib.get('t');v=cell.find('s:v',NS)
                assert t!='e'
                if t=='s':return strings[int(v.text)]
                if t=='inlineStr':return ''.join(cell.find('s:is',NS).itertext())
                if t=='str':return v.text if v is not None else None
                return float(v.text) if v is not None and v.text is not None else None
            for ri,row in enumerate([spec['headers'],*spec['rows']],5):
                for ci,expected in enumerate(row):
                    actual=val(cells.get(f'{col(ci)}{ri}'))
                    if expected is None:assert actual is None
                    elif isinstance(expected,(int,float)):assert isinstance(actual,(int,float)) and math.isclose(expected,actual,rel_tol=1e-12,abs_tol=1e-12),(spec['name'],ri,ci,expected,actual)
                    else:assert actual==expected,(spec['name'],ri,ci,expected,actual)
                    compared+=1
            assert xml.find('.//s:pane',NS) is not None
    result={'saved_workbook_cells_compared':compared,'rounding_contains_systematic_envelope':True,
        'failed_rows_have_no_reported_limit':True,'source_code_and_input_hashes_match':True,'errors':0,
        'xlsx_sha256':hashlib.sha256(BOOK.read_bytes()).hexdigest()}
    (ROOT/'delivery_checks.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    print(json.dumps(result))

if __name__=='__main__':run()
