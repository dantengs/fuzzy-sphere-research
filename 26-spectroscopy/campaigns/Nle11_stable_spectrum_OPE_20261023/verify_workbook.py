"""Check saved workbook values/formulas against the prepared scientific payload."""
from pathlib import Path
from zipfile import ZipFile
import xml.etree.ElementTree as ET
import json
import math

ROOT=Path(__file__).resolve().parent
PATH=ROOT/'outputs/Nle11_stable_20261023/Nle11_stable_spectrum_OPE.xlsx'
NS={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}


def col(i):
    ans=''
    while i>=0:
        ans=chr(i%26+65)+ans
        i=i//26-1
    return ans


def run():
    payload=json.loads((ROOT/'workbook_payload.json').read_text(encoding='utf-8'))
    compared=0
    with ZipFile(PATH) as z:
        strings=[]
        if 'xl/sharedStrings.xml' in z.namelist():
            for si in ET.fromstring(z.read('xl/sharedStrings.xml')).findall('s:si',NS):
                strings.append(''.join(si.itertext()))
        for i,spec in enumerate(payload['sheets'],1):
            xml=ET.fromstring(z.read(f'xl/worksheets/sheet{i}.xml'))
            cells={c.attrib['r']:c for c in xml.findall('.//s:c',NS)}
            def value(c):
                if c is None:return None
                if c.attrib.get('t')=='e':raise ValueError(f'Excel error: {ET.tostring(c)}')
                v=c.find('s:v',NS)
                if c.attrib.get('t')=='s':return strings[int(v.text)]
                if c.attrib.get('t')=='inlineStr':return ''.join(c.find('s:is',NS).itertext())
                if c.attrib.get('t')=='str':return v.text if v is not None else None
                if v is None or v.text is None:return None
                return float(v.text)
            for ri,row in enumerate(spec['rows'],6):
                for ci,expected in enumerate(row):
                    c=cells.get(f'{col(ci)}{ri}')
                    actual=value(c)
                    if expected is None:
                        assert actual is None or (ci==18 and actual=='n.a.' and c.find('s:f',NS) is not None),(spec['name'],ri,ci,actual)
                    elif isinstance(expected,(int,float)):
                        assert isinstance(actual,(int,float)),(spec['name'],ri,ci,actual)
                        assert math.isclose(actual,expected,rel_tol=1e-12,abs_tol=1e-12),(spec['name'],ri,ci,expected,actual)
                    elif c is not None and c.find('s:f',NS) is not None:
                        # Descriptive count cells are replaced with native formulas.
                        assert actual is not None
                    else:
                        # Ratio n.a. is the intentional formula result replacing a null.
                        assert actual==expected,(spec['name'],ri,ci,expected,actual)
                    compared+=1
            for c in cells.values():value(c)
            assert xml.find('.//s:pane',NS) is not None
            assert xml.find('.//s:tableParts',NS) is not None
    print(json.dumps({'saved_workbook_checked':str(PATH),'cells_compared':compared,'sheet_count':len(payload['sheets']),'errors':0}))


if __name__=='__main__':
    run()
