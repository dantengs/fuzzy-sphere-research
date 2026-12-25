"""Seed independent local target jobs with a completed DMRG vacuum, never ED vectors.

Creates new directories only. Each job preserves the parent's complete chi schedule
and solver settings, and gets a byte-identical vacuum checkpoint with provenance.
"""
from pathlib import Path
import argparse, hashlib, json, re, shutil, tomllib

ROOT = Path(__file__).resolve().parents[1]
GROUPS = {"S": ["vacuum", "S"], "V": ["vacuum", "V"],
          "T14": ["vacuum", "T14"], "anchors": ["vacuum", "current", "stress"]}

def main():
    p=argparse.ArgumentParser()
    p.add_argument("parent_config",type=Path)
    p.add_argument("--groups",nargs="+",choices=list(GROUPS),default=list(GROUPS))
    p.add_argument("--grow-start-dir",type=Path)
    a=p.parse_args(); original=a.parent_config.read_text(encoding="utf-8")
    cfg=tomllib.loads(original); parent=Path(cfg["out"]).resolve()
    result=tomllib.loads((parent/"results.toml").read_text(encoding="utf-8"))
    if result["status"]=="running": raise RuntimeError("parent still running")
    v=result["states"]["vacuum"]
    if v["iterations"][-1]["chi_cap"] != cfg["bond_dimensions"][-1]:
        raise RuntimeError("parent vacuum has not completed the requested chi schedule")
    checkpoint=parent/"vacuum.mps.jls"
    sha=hashlib.sha256(checkpoint.read_bytes()).hexdigest()
    if v.get("checkpoint_sha256") != sha: raise RuntimeError("vacuum checkpoint SHA mismatch")
    for group in a.groups:
        child=(parent.parent/(parent.name+"_"+group)).resolve()
        child.relative_to((ROOT/"results").resolve())
        if child.exists(): raise FileExistsError(child)
        child.mkdir()
        shutil.copy2(parent/"results.toml",child/"results.toml")
        shutil.copy2(checkpoint,child/"vacuum.mps.jls")
        text=re.sub(r"(?m)^out\s*=.*$", "out = "+json.dumps(child.as_posix(),ensure_ascii=False), original)
        text=re.sub(r"(?m)^targets\s*=.*$", "targets = "+json.dumps(GROUPS[group]), text)
        text=re.sub(r"(?m)^warm_start_dir\s*=.*$", 'warm_start_dir = ""',text)
        if a.grow_start_dir:
            growth='grow_start_dir = '+json.dumps(a.grow_start_dir.resolve().as_posix(),ensure_ascii=False)
            text=re.sub(r"(?m)^grow_start_dir\s*=.*$",growth,text) if re.search(r"(?m)^grow_start_dir\s*=",text) else text+"\n"+growth+"\n"
        text=re.sub(r"(?m)^resume\s*=.*$", "resume = true",text)
        conf=ROOT/(a.parent_config.stem+"_"+group+".toml")
        if conf.exists(): raise FileExistsError(conf)
        conf.write_text(text,encoding="utf-8")
        (child/"vacuum_context.json").write_text(json.dumps({"parent":str(parent),
            "parent_results_sha256":hashlib.sha256((parent/"results.toml").read_bytes()).hexdigest(),
            "vacuum_checkpoint_sha256":sha,"target_group":group,
            "purpose":"reuse completed DMRG vacuum as deflation/calibration context; no ED wavefunction"},indent=2),encoding="utf-8")
        print(conf)

if __name__=="__main__": main()
