"""Offline transport for Gemini's four requested arXiv assets. Run from dedicated directory."""
import sys
from pathlib import Path
import hashlib
sys.path.insert(0,str(Path.cwd()))
import phase1_fetch_and_inspect as paper
def use_local(urls,dest,timeout=45):
    if not dest.is_file():
        return dict(ok=False,attempts=[{'message':'offline, missing file'}],saved_to=None)
    data=dest.read_bytes()
    mime={'.bin':'application/gzip','.pdf':'application/pdf','.html':'text/html','.xml':'application/atom+xml'}
    return dict(ok=True,url=urls[0],final_url=urls[0],status=200,content_type=mime[dest.suffix],content_encoding='',
                bytes=len(data),sha256=hashlib.sha256(data).hexdigest(),saved_to=str(dest.relative_to(Path.cwd())),transport='curl.exe, cached')
paper.fetch_with_fallback=use_local
paper.auto_fetch_author_repos=lambda urls,out_dir: {'offline':True,'auto_fetch':False}
paper.main()
