"""Require every supplementary parent comparison before expansion or publication."""
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]


def need(x):
    if not x:
        raise ArithmeticError("missing nested proof")


def checked(path):
    data=path.read_bytes()
    name=path.relative_to(ROOT).as_posix()
    result=subprocess.run(["git","--no-replace-objects","cat-file","blob","HEAD:"+name],
                          cwd=ROOT,check=True,capture_output=True)
    need(result.stdout==data)
    return data


def digest(data):
    return sha256(data).hexdigest()


def gate(before):
    plan=json.loads(checked(HERE/"plan.json"))["stages"]
    need(before=="publish" or before in plan and "source" not in plan[before])
    checker=HERE/"check_nested.py"
    steps=[]
    for stage,item in plan.items():
        if stage==before:
            break
        if "source" not in item:
            continue
        prior=HERE/"proofs"/(stage+".json")
        q=checked(prior)
        need(json.loads(q)["stage"]==stage and json.loads(q)["verified"] is True)
        sizes=next(iter(item["jobs"].values()))["cases"]["sizes"]
        extra=checked(prior.with_name("nested_"+prior.name))
        need(json.loads(extra)==dict(stage=stage,nested_replay=True,sizes=sizes,sources={
            prior.relative_to(ROOT).as_posix():digest(q),
            checker.relative_to(ROOT).as_posix():digest(checked(checker))}))
        approval=json.loads(checked(HERE/"reviews"/(stage+".json")))
        text=checked(HERE/"reviews"/(stage+".md"))
        need(approval["stage"]==stage and approval["cleared"] is True)
        need(approval["review_sha256"]==digest(text) and approval["proof"]==digest(q))
        need(digest(extra).encode("ascii") in text)
        steps.append(stage)
    expected={"ze1":2,"zf1":3,"publish":4}
    need(len(steps)==expected[before])
    return steps


if __name__=="__main__":
    if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode):
        raise RuntimeError("use python -I -B")
    print("PASS nested gate",*gate(sys.argv[1]))
