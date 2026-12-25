"""Private second copy on the original study cluster, hash checked at both ends."""
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
PARENT="/nfs/work/researcher/dqcp_so3_deep_v2_20261214.L50z5h7x"
SSH=["ssh","-o","ConnectTimeout=15","-o","BatchMode=yes","ResearchCluster"]
DEST=HERE/"retained1.json"


def h(b):
    return hashlib.sha256(b).hexdigest()


def call(args):
    return subprocess.run(args,cwd=ROOT,check=True,capture_output=True).stdout.decode().strip()


def paths():
    assert call(["git","branch","--show-current"])=="codex/fuzzy-sphere-so3-mc"
    keep={}
    for name in ("control","filtered","extension","final","brief","core","coordinates"):
        family=name if name in {"control","filtered","extension"} else "study"
        p=HERE.parent/family/(name+"1.json")
        raw=p.read_bytes()
        assert raw==subprocess.run(["git","--no-replace-objects","cat-file","blob",
                                   "HEAD:"+p.relative_to(ROOT).as_posix()],cwd=ROOT,
                                   check=True,capture_output=True).stdout
        a=json.loads(raw)
        group=family if family!="study" else "deep"
        tag="core1" if name=="coordinates" else name+"1"
        filename=a["filename"] if name=="coordinates" else a["pdf" if name=="brief" else "archive"]
        target=ROOT/"scratch"/("so3_"+group)/tag/filename
        assert target.resolve(strict=True)==target and ROOT in target.parents
        digest=h(target.read_bytes())
        assert digest==a["archive" if name=="coordinates" else "sha256"]
        for item,sha in ((p,h(raw)),(target,digest)):
            assert item.name not in keep and re.fullmatch(r"[a-zA-Z0-9_.-]+",item.name)
            keep[item.name]=dict(path=item.relative_to(ROOT).as_posix(),sha256=sha,
                                 bytes=item.stat().st_size)
    assert len(keep)==14
    return keep


def verify(dest,keep):
    assert re.fullmatch(re.escape(PARENT)+r"/retained\.[A-Za-z0-9]{8}",dest)
    out=call(SSH+["set -eu; cd "+dest+"; test \"$(pwd -P)\" = "+dest+
                  "; test \"$(stat -c %a .)\" = 700; "
                  "test \"$(find . -maxdepth 1 -type f | wc -l)\" = 14; "
                  "for f in "+' '.join(sorted(keep))+
                  "; do test -f \"$f\" && test ! -L \"$f\" && test \"$(stat -c %a \"$f\")\" = 600 || exit 1; "
                  "sha256sum -- \"$f\"; done"])
    assert out.splitlines()==[keep[k]["sha256"]+"  "+k for k in sorted(keep)]


def run(action):
    assert __debug__ and sys.flags.isolated and sys.dont_write_bytecode and sys.flags.no_site
    info=paths()
    if action=="copy":
        assert not DEST.exists()
        dest=call(SSH+["set -eu; umask 077; cd "+PARENT+"; test \"$(pwd -P)\" = "+PARENT+
                       "; mktemp -d -p "+PARENT+" retained.XXXXXXXX"])
        assert re.fullmatch(re.escape(PARENT)+r"/retained\.[A-Za-z0-9]{8}",dest)
        print("SEALED private_directory",dest,flush=True)
        call(["scp",*SSH[1:-1],*[v["path"] for v in info.values()],"ResearchCluster:"+dest+"/"])
        call(SSH+["set -eu; cd "+dest+"; chmod 600 -- "+" ".join(sorted(info))])
        verify(dest,info)
        with DEST.open("xb") as f:
            f.write(json.dumps(dict(directory=dest,server="ResearchCluster",files=info),
                               sort_keys=True,indent=2).encode()+b"\n")
    else:
        assert action=="verify"
        doc=json.loads(DEST.read_bytes())
        assert doc["files"]==info and doc["server"]=="ResearchCluster"
        dest=doc["directory"]
        verify(dest,info)
    print("PASS mirrored",len(info),sum(v["bytes"] for v in info.values()),h(DEST.read_bytes()))


if __name__=="__main__":
    try:
        run(*sys.argv[1:])
    except BaseException as exc:
        import traceback
        print("BLOCKED",type(exc).__name__,[(Path(f.filename).name,f.lineno)
                                          for f in traceback.extract_tb(exc.__traceback__)])
        sys.exit(1)
