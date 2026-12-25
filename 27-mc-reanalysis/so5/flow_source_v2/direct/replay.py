"""Reproduce deterministic numerical outputs in memory without changing the sealed files."""
import direct as d
import read_pdf, json, io, builtins, hashlib
from pathlib import Path
from unittest.mock import patch
import numpy as np

def main():
    for filename in ['CODE.lock.json','raw.lock.json','LOCK.json']:
        if filename=='LOCK.json' and not Path(filename).exists():
            continue
        refs=json.loads(Path(filename).read_bytes())['files']
        assert d.fingerprint(refs)==refs
    original=builtins.open
    products={}
    class Sink(io.StringIO):
        def __init__(self,name):
            super().__init__(newline='')
            self.name=name
        def close(self):
            if not self.closed:
                products[self.name]=self.getvalue().encode()
            super().close()
    def capture(f,mode='r',*args,**kw):
        if 'w' in mode:
            assert f in ('input.csv','fig2b_check.csv')
            return Sink(f)
        return original(f,mode,*args,**kw)
    def text_capture(path,data,*a,**kw):
        products[str(path)]=data.replace('\n',__import__('os').linesep).encode('utf-8')
        return len(data)
    with patch('builtins.open',capture),patch.object(Path,'write_text',text_capture):
        read_pdf.main()
        data=np.loadtxt(io.BytesIO(products['input.csv']),delimiter=',',skiprows=1)
        d.check(data)
        d.run(data)
    assert sorted(products)==sorted(['input.csv','fig2b_check.csv','extraction.json','fits.json','resamples.json','decision.json'])
    for name,product in products.items():
        assert hashlib.sha256(product).digest()==hashlib.sha256(Path(name).read_bytes()).digest(),name
        print('identical',name)
if __name__=='__main__':
    main()
