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

GROUPS = (("us_check1",[3,4,5]),("um_check1",[6,7,8]),("ul_check1",[9,10,11,12]))
CHANNELS = ("J","T")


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
    poles,anchors,tests = {},{},{}
    for pin,payload in block.values():
        if payload["case"]["kind"]=="pole":
            for trial in payload["rows"]:
                n = trial["matrix"]["n"]
                need(n not in poles)
                poles[n] = trial["levels"]
        elif payload["case"]["kind"]=="anchor":
            for trial in payload["document"]["points"]:
                n = trial["n"]
                need(n not in anchors)
                anchors[n] = trial["roots"]
    for pin,payload in controls.values():
        for a in payload["assessments"]:
            n = a["n"]
            need(n not in tests)
            tests[n] = {key:a["trial_paths"][key][1] for key in CHANNELS}
    need(sorted(poles)==sorted(anchors)==list(range(2,13)) and sorted(tests)==list(range(3,8)))
    summary = []
    table = [["N","channel","rank","retained","rank_status","index","E","pair_vacuum","gap","r2","r2_alternate",
              "r2_explicit","absolute_terms","sensitivity","status","r","r_over_gap",
              "explicit_depth2_H","difference_squared_norms","same_rank_and_energy","matched"]]
    for row in rows:
        n = row["n"]
        need(set(row["states"])==set(CHANNELS))
        entry = [n]
        for channel in CHANNELS:
            state = row["states"][channel]
            actual = state["roots"]
            js = anchors[n]["J2"] or anchors[n]["J1"]
            old = js if channel=="J" else poles[n]["stress2"]["roots"]
            need(len(old)==state["rank"] and [v["E"] for v in actual]==old)
            need(state["vacuum"]==anchors[n]["vac2"][0])
            for i,v in enumerate(actual):
                if state["rank"]==2:
                    gap = float(v["E"])-float(state["vacuum"])
                    need(abs(v["gap"]-gap)<=2.e-12*max(1.,abs(gap)))
                else:
                    need(v["gap"] is None)
                x=error=same=match=None
                if n in tests:
                    t = tests[n][channel]
                    need(t["depth"]==2)
                    same = (len(old)==t["label_rank"] and len(t["roots"])>i and
                            abs(float(v["E"])-t["roots"][i])<=2.e-9*max(1.,abs(float(v["E"]))))
                    if same:
                        x = t["H"][i]
                        error = abs(x*x-v["r2"])
                        match = error<=1.e-7*max(1.,abs(v["r2"]))
                        need(match)
                table.append([n,channel,state["rank"],state["retained"],state["rank_status"],i,v["E"],state["vacuum"],
                              v["gap"],v["r2"],v["r2_alternate"],v["r2_explicit"],
                              v["absolute_terms"],v["sensitivity"],v["status"],v["r"],
                              v["relative"],x,error,same,match])
            entry.extend(f(actual[0][k]) for k in ("gap","r","relative"))
        summary.append(entry)
    return table,summary


def report(summary):
    sections = [
        "# 定标通道的完整能量残差",
        "同一组封存的 2.0.0 试探态，半填充，g = V₀ = 1。"
        "j₂、t₂ 是守恒流和应力张量候选的二列最低根分别减去二列基准真空能量。"
        "r 是对应通道归一化最低态的全空间残差 ‖(H−E)ψ‖。下表分别比较能量宽度与参考能隙。",
        markdown(["N","j₂","rⱼ","rⱼ/j₂","t₂","rₜ","rₜ/t₂"],summary),
        "每个通道均单独处理。若二列空间退秩，保留有效态残差，二列能隙和比值留空。"
        "retained 是原始二列判定，rank 为实际列出的有效态数。ZERO_IMAGE、DEPENDENT 和 CUTOFF 分别表示零像、精确相关和数值门限退秩。非正能隙的对应比值留空。ROUNDOFF 表示有符号平方无法与数值相消区分。"
        "这些量不能给标度维数赋予统计误差，也不能证明候选是守恒算符。",
        "scales.csv 保留每支根、有符号的残差平方、重建、显式对照和相消敏感性。"
        "raw 中包含各磁分量的高低两段、有效尾数位数、两次重建和直接稀疏壳层计算。"
        "两组轨道迹共享接触项与角积分代码，N > 7 时缺少单独的完整四阶矩构造。"
        "参见 plan.md 和独立的标量残差表。"]
    return ("\n\n".join(sections)+"\n").encode()


def publish(ticket,block_ticket="block1",control_ticket="control1"):
    need(re.fullmatch(r"scales[1-9][0-9]*",ticket))
    need(re.fullmatch(r"block[1-9][0-9]*",block_ticket))
    need(re.fullmatch(r"control[1-9][0-9]*",control_ticket))
    path = SCRATCH/ticket
    rec = HERE/(ticket+".json")
    need(not path.exists() and not rec.exists())
    control = HERE.parent/"control"
    files = {}
    paths = [HERE/v for v in ("plan.md","plan.json","campaign.py","proof.py","bundle.py","publish_scales.py",
                              "reconstruct.py","scale_audit.py","scale_worker.py","scale_norm.cpp")]
    paths += [HERE.parent/"residual"/"scalar_norm.cpp",ROOT/"so3_deep"/"validation"/"neutral.py"]
    paths += [HERE.parent/"artifacts.py",HERE.parent/(block_ticket+".json"),control/(control_ticket+".json")]
    for stage,ns in GROUPS:
        paths.extend(HERE/v/(stage+ext) for v,ext in (("proofs",".json"),("reviews",".json"),("reviews",".md")))
    paths += [HERE.parent/"native1.json",HERE.parent/"build_probes.py"]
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
    files["scales.csv"] = csv_data(table)
    files["report.md"] = report(summary)
    need(source_hashes(ROOT,git,paths)==sources)
    h = bundle(path,rec,"Scales-results.zip",sources,files,groups)
    print("SCALES VERIFIED",ticket,len(rows),h)


if __name__=="__main__":
    try:
        publish(*sys.argv[1:])
    except BaseException:
        sys.exit("SCALES REPORT BLOCKED")
