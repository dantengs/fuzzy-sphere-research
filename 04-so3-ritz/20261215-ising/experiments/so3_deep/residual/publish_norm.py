"""Publish the full-H diagnostic only after all blinded verifications."""
import io
import json
from pathlib import Path
import re
import sys
import zipfile

if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode):
    raise RuntimeError("use python -I -B")
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from proof import verify
from campaign import ROOT, SCRATCH, git
sys.path.insert(0,str(HERE.parent))
from artifacts import (bundle, canonical, csv_data, digest, f, markdown, need, source_hashes)

GROUPS = (("rs_check3",[3,4,5]),("rm_check1",[6,7,8]),("rl_check1",[9,10,11,12]))
SPACES = ("one","pair","shared1","shared2","all1","all2")


def validated_zip(base,folder,ticket,expected):
    rec = json.loads((base/(ticket+".json")).read_bytes())
    need(rec["ticket"]==ticket and rec["archive"]==expected)
    archive = (ROOT/"scratch"/folder/ticket/expected).read_bytes()
    need(digest(archive)==rec["sha256"])
    saved = {}
    with zipfile.ZipFile(io.BytesIO(archive)) as z:
        need(z.testzip() is None and digest(z.read("sources.json"))==rec["sources"])
        manifest = json.loads(z.read("sources.json"))
        need(z.namelist()==sorted([*manifest["files"],"sources.json"]))
        for name,pin in manifest["files"].items():
            raw = z.read(name)
            need(digest(raw)==pin)
            if name.startswith("raw/"):
                saved[Path(name).stem] = (pin,json.loads(raw))
    return saved


def unpack(rows,block,controls):
    poles = {}
    for pin,payload in block.values():
        if payload["case"]["kind"]=="pole":
            for trial in payload["rows"]:
                n = trial["matrix"]["n"]
                need(n not in poles)
                poles[n] = trial["levels"]
    need(sorted(poles)==list(range(2,13)))
    tests = {}
    for pin,payload in controls.values():
        for a in payload["assessments"]:
            n = a["n"]
            need(n not in tests)
            tests[n] = a["trial_paths"]["S"][1]
    need(sorted(tests)==list(range(3,8)))
    summary = []
    table = [["N","space","index","E","gap","r2","r2_alternate","r2_explicit",
              "absolute_terms","sensitivity","status","r","r_over_gap","explicit_depth2_H",
              "difference_squared_norms","same_rank_and_energy","matched"]]
    for row in rows:
        n = row["n"]
        need(set(row["states"])==set(SPACES))
        for key in SPACES:
            part = row["states"][key]
            energies = poles[n][key]["roots"]
            need(energies==[v["E"] for v in part["roots"]])
            need(list(range(len(energies)))==[v["index"] for v in part["roots"]])
            for i,v in enumerate(part["roots"]):
                x=error=same=match=None
                if key=="shared2" and n in tests and i<2:
                    t = tests[n]
                    need(t["depth"]==2)
                    same = (len(energies)==t["label_rank"] and len(t["roots"])>i
                            and abs(t["roots"][i]-float(v["E"]))<=2.e-9*max(1.,abs(float(v["E"]))))
                    if same:
                        x = t["H"][i]
                        error = abs(x*x-v["r2"])
                        match = error<=1.e-7*max(1.,abs(v["r2"]))
                        need(match)
                table.append([n,key,i,v["E"],part["gap"],v["r2"],v["r2_alternate"],v["r2_explicit"],
                              v["absolute_terms"],v["sensitivity"],v["status"],v["r"],v["relative"],
                              x,error,same,match])
        primary = row["states"]["shared2"]
        a,b = primary["roots"][:2]
        summary.append([n,f(primary["gap"]),f(a["r"]),f(b["r"]),f(a["relative"]),f(b["relative"])])
    return table,summary


def report(summary):
    sections = [
        "# 标量试探态的全空间残差",
        "同一组已封存的 2.0.0 标量态，半填充，g = V₀ = 1。下表为 shared2。"
        "s 是最低两根的间距，r₀ 和 rₛ 分别为对应全空间能量残差 ‖(H−E)ψ‖。"
        "对于归一化的试探态，残差的平方即能量方差。",
        markdown(["N","s","r₀","rₛ","r₀/s","rₛ/s"],summary),
        "r/s 较大表示试探态的能量宽度与目标间距相比不可忽略。"
        "即使 r 很小，也只能保证附近有某条本征值，仍需单独核对能级身份、低态覆盖和参考通道。"
        "J、T 的完整残差另作独立检验。这里的数值不能当作标度维数的误差条。",
        "residuals.csv 保留每个子空间的每一支根、有符号的残差平方、另一轨道分量的复算值、"
        "N ≤ 6 的显式多体复算值，以及 N ≤ 7 与独立深度二控制的可比性和差值。"
        "ROUNDOFF 表示平方不足以从舍入影响中分辨，相关残差及比值留空。"
        "sensitivity 包含两次矩阵的差异、原始 G 和 H 对照、系数归一化与绝对贡献量级，"
        "用于检验数值相消，不能排除共有系统误差。高精度系数来自已冻结的 2.0.0 能级归档。",
        "raw 中包含两种角动量分量的 G、B、K 原始矩阵。独立显式版本在取内积前保留完整的 D 作用。"
        "根、标量间距和标定规则完全沿用初始求解，未利用残差作根筛选。详见 plan.md。"]
    return ("\n\n".join(sections)+"\n").encode()


def publish(ticket,block_ticket="block1",control_ticket="control1"):
    need(re.fullmatch(r"residual[1-9][0-9]*",ticket))
    need(re.fullmatch(r"block[1-9][0-9]*",block_ticket))
    need(re.fullmatch(r"control[1-9][0-9]*",control_ticket))
    path = SCRATCH/ticket
    rec = HERE/(ticket+".json")
    need(not path.exists() and not rec.exists())
    control = HERE.parent/"control"
    files = {}
    paths = [HERE/v for v in ("plan.md","plan.json","campaign.py","proof.py","bundle.py","publish_norm.py",
                              "reconstruct.py","norm_audit.py","norm_worker.py","explicit_k.py","scalar_norm.cpp")]
    paths += [HERE.parent/"artifacts.py",HERE.parent/(block_ticket+".json"),control/(control_ticket+".json")]
    for stage,ns in GROUPS:
        paths.extend(HERE/v/(stage+ext) for v,ext in (("proofs",".json"),("reviews",".json"),("reviews",".md")))
    paths += [HERE.parent/"native1.json",HERE.parent/"build_probes.py"]
    paths += [HERE/"failures/rs2.json",HERE/"archive_failure.py"]
    sources = source_hashes(ROOT,git,paths)
    block = validated_zip(HERE.parent,"so3_deep",block_ticket,"Block-results.zip")
    controls = validated_zip(control,"so3_control",control_ticket,"Control-results.zip")
    rows,groups = [],[]
    plan = json.loads((HERE/"plan.json").read_bytes())
    for stage,ns in GROUPS:
        data = verify(stage,publish=True)
        proof = json.loads((HERE/"proofs"/(stage+".json")).read_bytes())
        (key,text), = data.items()
        raw = text.encode("ascii")
        need(digest(raw)==proof["jobs"][key]["sha256"])
        doc = json.loads(raw)
        group = doc["assessments"]
        need(doc["verified"] is True and doc["sizes"]==ns==[r["n"] for r in group])
        need(digest(canonical(group))==doc["calibration"]==proof["calibration"])
        cases = plan["stages"][stage]["jobs"][key]["cases"]
        for x in cases["extra"]:
            need(block[x][0]==doc["inputs"][x])
        for x in cases["inputs"]:
            need(proof["jobs"][x]["sha256"]==doc["inputs"][x])
        groups.append(dict(stage=stage,sizes=ns,raw=key,calibration=proof["calibration"]))
        files["raw/"+key+".json"] = raw
        rows.extend(group)
    need([r["n"] for r in rows]==list(range(3,13)))
    table,summary = unpack(rows,block,controls)
    files["plan.md"] = (HERE/"plan.md").read_bytes()
    files["residuals.csv"] = csv_data(table)
    files["report.md"] = report(summary)
    need(source_hashes(ROOT,git,paths)==sources)
    h = bundle(path,rec,"Residual-results.zip",sources,files,groups)
    print("RESIDUAL VERIFIED",ticket,len(rows),h)


if __name__=="__main__":
    try:
        publish(*sys.argv[1:])
    except BaseException:
        sys.exit("RESIDUAL REPORT BLOCKED")
