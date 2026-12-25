"""Portable archive, saved-workbook, and replay checks. Read-only source access."""
import argparse,csv,hashlib,json,math,posixpath,re,unittest,zipfile
from pathlib import Path
import xml.etree.ElementTree as ET

FILES=['spectrum/common_tracks.csv','spectrum/stable_numerical.csv','tables/ope_final.csv',
    'tables/ope_integer_final.csv','tables/ope_half_local_final.csv','ope/routes.csv','ope/normalized_named_core.csv',
    'ope/route_comparisons.csv','kk_candidates/projected_fits/new_projected_primary_fits.csv',
    'historical_97/channel_reprocessing.csv','historical_97/point_reprocessing.csv',
    'family_diagnostics/conditional_family_spacing.csv','descendant_responses/response_fits.csv']

def safe(name):
    if name.startswith(('/','\\')) or '..' in name.replace('\\','/').split('/') or ':' in name:raise ValueError('Unsafe archive member')
    return name
def equal_number(a,b):
    if math.isnan(a) or math.isnan(b):return math.isnan(a) and math.isnan(b)
    if math.isinf(a) or math.isinf(b):return a==b
    return abs(a-b)<=1e-10*max(1,abs(a),abs(b))
def canonical(value,root):
    patterns=sorted({str(root),root.as_posix()},key=len,reverse=True)
    return re.sub('(?:'+'|'.join(re.escape(p) for p in patterns)+r')(?=[\\/]|$)',lambda _:'<PACKAGE>',str(value))

def manifest_coverage(names,manifest):
    prefix='N5_N10_corrected/'
    if not isinstance(manifest,dict) or not manifest:raise ValueError('Missing or empty archive digest inventory')
    for key,digest in manifest.items():
        safe(key)
        if key=='PACKAGE_SHA256.json' or not re.fullmatch('[0-9a-f]{64}',str(digest)):raise ValueError('Invalid archive digest record')
    expected={prefix+k for k in manifest}|{prefix+'PACKAGE_SHA256.json'}
    actual={n for n in names if not n.endswith('/')}
    if actual!=expected:raise ValueError('Archive SHA inventory does not exactly cover all members')

def decode_cell(c,shared,ns):
    if c is None:return None
    if c.find('s:f',ns) is not None:raise ValueError('Formula found in promised static workbook')
    kind=c.attrib.get('t');v=c.find('s:v',ns);text=v.text if v is not None else None
    if kind=='e':raise ValueError('Saved Excel error cell')
    if kind=='s':return shared[int(text)]
    if kind=='inlineStr':return ''.join(t.text or '' for t in c.findall('.//s:t',ns))
    if kind=='str':return text or ''
    if kind=='b':return text=='1'
    if kind in (None,'n'):return float(text) if text not in (None,'') else None
    raise ValueError('Unsupported saved-cell type: '+str(kind))
def equal_cell(a,b,roota,rootb):
    if a==b:return True
    if a=='' or b=='':return False
    try:return equal_number(float(a),float(b))
    except (ValueError,TypeError):pass
    if str(a).startswith(('[','{')) and str(b).startswith(('[','{')):
        try:return equal_nested(json.loads(a),json.loads(b),roota,rootb)
        except json.JSONDecodeError:pass
    return canonical(a,roota)==canonical(b,rootb)
def equal_nested(a,b,ra,rb):
    if isinstance(a,dict) and isinstance(b,dict):return a.keys()==b.keys() and all(equal_nested(a[k],b[k],ra,rb) for k in a)
    if isinstance(a,list) and isinstance(b,list):return len(a)==len(b) and all(equal_nested(x,y,ra,rb) for x,y in zip(a,b))
    if isinstance(a,(int,float)) and isinstance(b,(int,float)):return equal_number(a,b)
    if isinstance(a,str) and isinstance(b,str):return canonical(a,ra)==canonical(b,rb)
    return a==b

class DeliveryChecks(unittest.TestCase):
    def test_archive_positive(self):self.assertEqual(safe('root/code/main.py'),'root/code/main.py')
    def test_archive_negative(self):
        with self.assertRaises(ValueError):safe('../bad')
    def test_numeric_tolerance(self):self.assertTrue(equal_number(1,1+1e-11));self.assertFalse(equal_number(1,1.01))
    def test_blank_not_zero(self):self.assertFalse(equal_cell('','0',Path('a'),Path('b')))
    def test_paths_only_normalized(self):self.assertTrue(equal_cell('A/source.csv','B/source.csv',Path('A'),Path('B')))
    def test_path_prefix_boundary(self):self.assertEqual(canonical('AB/source',Path('A')),'AB/source')
    def test_manifest_positive(self):manifest_coverage(['N5_N10_corrected/a','N5_N10_corrected/PACKAGE_SHA256.json'],{'a':'a'*64})
    def test_manifest_empty_rejected(self):
        with self.assertRaises(ValueError):manifest_coverage(['N5_N10_corrected/a'],{})
    def test_manifest_omission_rejected(self):
        with self.assertRaises(ValueError):manifest_coverage(['N5_N10_corrected/a','N5_N10_corrected/b','N5_N10_corrected/PACKAGE_SHA256.json'],{'a':'a'*64})
    def test_ooxml_scalar_types(self):
        ns={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'};uri=ns['s']
        for kind,val,expected in [('str','identity','identity'),('n','1.25',1.25),('b','0',False)]:
            c=ET.fromstring(f'<c xmlns="{uri}" t="{kind}"><v>{val}</v></c>');self.assertEqual(decode_cell(c,[],ns),expected)
    def test_static_formula_rejected(self):
        ns={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
        with self.assertRaises(ValueError):decode_cell(ET.fromstring(f'<c xmlns="{ns["s"]}"><f>1+1</f><v>2</v></c>'),[],ns)

def check_archive(p):
    with zipfile.ZipFile(p) as z:
        names=z.namelist()
        if len(set(names))!=len(names):raise ValueError('Duplicate ZIP member')
        for n in names:safe(n)
        if z.testzip() is not None:raise ValueError('ZIP CRC failed')
        manifest=json.loads(z.read('N5_N10_corrected/PACKAGE_SHA256.json'))
        manifest_coverage(names,manifest)
        for name,digest in manifest.items():
            if hashlib.sha256(z.read('N5_N10_corrected/'+name)).hexdigest()!=digest:raise ValueError('ZIP digest failed: '+name)
    return dict(status='PASS',checked_member_hashes=len(manifest),archive_sha256=hashlib.sha256(Path(p).read_bytes()).hexdigest())

def check_workbook(p,views_file):
    ns={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
    views=json.loads(Path(views_file).read_text(encoding='utf-8'))
    with zipfile.ZipFile(p) as z:
        workbook=ET.fromstring(z.read('xl/workbook.xml'));sheet_nodes=workbook.findall('s:sheets/s:sheet',ns);names=[r.attrib['name'] for r in sheet_nodes]
        if names!=[s['name'] for s in views['sheets']]:raise ValueError('Saved sheet order/name mismatch')
        shared=[]
        if 'xl/sharedStrings.xml' in z.namelist():
            ss=ET.fromstring(z.read('xl/sharedStrings.xml'))
            shared=[''.join(t.text or '' for t in node.findall('.//s:t',ns)) for node in ss]
        cells_checked=0
        rels=ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))
        targets={r.attrib['Id']:r.attrib['Target'] for r in rels if r.attrib.get('TargetMode')!='External'}
        for i,spec in enumerate(views['sheets'],1):
            rid=sheet_nodes[i-1].attrib['{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id']
            target=targets[rid];member=target.lstrip('/') if target.startswith('/') else posixpath.normpath('xl/'+target)
            safe(member)
            sheet=ET.fromstring(z.read(member));cells={c.attrib['r']:c for c in sheet.findall('.//s:sheetData/s:row/s:c',ns)}
            for c in cells.values():
                if c.attrib.get('t')=='e' or c.find('s:f',ns) is not None:raise ValueError('Unexpected error/formula in static workbook')
            for ridx in sorted(set([0,len(spec['rows'])//2,len(spec['rows'])-1])):
                if ridx<0:continue
                row=spec['rows'][ridx]
                for j,col in enumerate(spec['columns']):
                    n=j+1;letters=''
                    while n:n,k=divmod(n-1,26);letters=chr(65+k)+letters
                    c=cells.get(f'{letters}{8+ridx}');expected=row.get(col['key'])
                    actual=decode_cell(c,shared,ns)
                    if expected is None:ok=actual in (None,'')
                    elif isinstance(expected,bool):ok=isinstance(actual,bool) and actual==expected
                    elif isinstance(expected,(int,float)):ok=isinstance(actual,(int,float)) and not isinstance(actual,bool) and equal_number(actual,expected)
                    else:ok=str(actual)==str(expected)
                    if not ok:raise ValueError(f'Saved cell mismatch {spec["name"]}:{letters}{8+ridx}')
                    cells_checked+=1
    return dict(status='PASS',sheets=len(names),saved_cells_independently_checked=cells_checked,formula_error_cells=0)

def compare(a,b,roota,rootb):
    records=[]
    for name in FILES:
        with (a/name).open(encoding='utf-8-sig',newline='') as f,(b/name).open(encoding='utf-8-sig',newline='') as g:
            x,y=csv.DictReader(f),csv.DictReader(g)
            if x.fieldnames!=y.fieldnames:raise ValueError('Replay column mismatch: '+name)
            count=0
            for ra,rb in __import__('itertools').zip_longest(x,y):
                if ra is None or rb is None:raise ValueError('Replay row-count mismatch: '+name)
                for k in x.fieldnames:
                    if not equal_cell(ra[k],rb[k],roota,rootb):raise ValueError(f'Replay mismatch {name}, row{count+2}, {k}')
                count+=1
        records.append({'file':name,'rows':count,'status':'PASS'})
    for out in (a,b):
        if json.loads((out/'verification.json').read_text(encoding='utf-8'))['status']!='ALL_PASS':raise ValueError('Replay numerical gate failed')
    va=json.loads((a/'verification.json').read_text(encoding='utf-8'));vb=json.loads((b/'verification.json').read_text(encoding='utf-8'))
    if not equal_nested(va,vb,roota,rootb):raise ValueError('Replay independent verification counts differ')
    sa=json.loads((a/'summary.json').read_text(encoding='utf-8'));sb=json.loads((b/'summary.json').read_text(encoding='utf-8'))
    for key in ('assembled','historical_97','kk_candidate_fits'):
        if not equal_nested(sa[key],sb[key],roota,rootb):raise ValueError('Replay statistical summary differs: '+key)
    return dict(status='PASS',tables=records,verification_counts_and_core_summaries_match=True,tolerance='1e-10 max(1,abs(a),abs(b))',source_paths_normalized_only=True)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('action',choices=['test','archive','workbook','compare']);ap.add_argument('--archive',type=Path)
    ap.add_argument('--workbook',type=Path);ap.add_argument('--views',type=Path);ap.add_argument('--original',type=Path);ap.add_argument('--replay',type=Path)
    ap.add_argument('--original-root',type=Path);ap.add_argument('--replay-root',type=Path);ap.add_argument('--receipt',type=Path);a=ap.parse_args()
    r=unittest.TextTestRunner(verbosity=1).run(unittest.defaultTestLoader.loadTestsFromTestCase(DeliveryChecks))
    if not r.wasSuccessful():raise RuntimeError('Delivery check fixtures failed')
    if a.action=='test':return
    result=check_archive(a.archive) if a.action=='archive' else check_workbook(a.workbook,a.views) if a.action=='workbook' else compare(a.original,a.replay,a.original_root,a.replay_root)
    if a.receipt:a.receipt.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(result,ensure_ascii=False))
if __name__=='__main__':main()
