"""Pure-blind: assemble inputs/ from the local copies that step 1 verified (run only after step1_compare passed).

python -X utf8 -B scripts/build_inputs.py
ope3.toml is reduced to the whitelisted fields read by the pipeline (first match of each, as the pipeline's regexes do):
phi_normalization, Z_T, Z_S_raw, beta, vacuum_expectation_Os; coverage_run.toml to g.  Values are never printed.
Writes inputs/INPUT_MANIFEST.csv (destination, source, sha256 of both, treatment).
"""
import csv, hashlib, os, re, shutil, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from step1_compare import LOCAL, SIZES, sha

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
INP = os.path.join(ROOT, "inputs")
OPE3_KEYS = [r"^phi_normalization = \S+", r"^Z_T = \S+", r"^Z_S_raw = \S+", r"^beta = \[[^\]]+\]", r"^vacuum_expectation_Os = \S+"]
COV_KEYS = [r"^g = \S+"]
MAN = []


def cp(src, dst, treatment="byte copy"):
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    if os.path.exists(dst):
        sys.exit(f"refusing to overwrite {dst}")
    shutil.copyfile(src, dst)
    MAN.append(dict(dest=os.path.relpath(dst, ROOT).replace(os.sep, "/"), source=src, source_sha256=sha(src), dest_sha256=sha(dst), treatment=treatment))


def cp_tree(src, dst, only=lambda k: True):
    for r, _, fs in os.walk(src):
        for f in sorted(fs):
            rel = os.path.relpath(os.path.join(r, f), src).replace(os.sep, "/")
            if only(rel):
                cp(os.path.join(r, f), os.path.join(dst, rel))


def whitelist(src, dst, keys):
    t = open(src, encoding="utf-8").read()
    lines = []
    for k in keys:
        m = re.search(k, t, re.M)
        if m is None:
            sys.exit(f"whitelisted key {k} missing in {src}")
        lines.append(m.group(0))
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    if os.path.exists(dst):
        sys.exit(f"refusing to overwrite {dst}")
    open(dst, "w", encoding="utf-8", newline="\n").write(
        "# pure-blind whitelist (v0.6.0): only the fields read by blind_pd_pipeline; source sha256 in INPUT_MANIFEST.csv\n" + "\n".join(lines) + "\n")
    MAN.append(dict(dest=os.path.relpath(dst, ROOT).replace(os.sep, "/"), source=src, source_sha256=sha(src), dest_sha256=sha(dst),
                    treatment="whitelist: " + ", ".join(k.split(" ")[0].lstrip("^") for k in keys)))


def main():
    if os.path.isdir(INP) and os.listdir(INP):
        sys.exit("inputs/ is not empty")
    for N in SIZES:
        cp_tree(LOCAL["kk"](N), os.path.join(INP, "kk", f"N{N}"))
        cp_tree(LOCAL["ope"](N), os.path.join(INP, "ope", f"N{N}"), only=lambda k: k == "ope_meta.json" or k.startswith("ope_edges/"))
        ph = LOCAL["phys"](N)
        cp(os.path.join(ph, "parity.csv"), os.path.join(INP, "physics", f"N{N}", "parity.csv"))
        whitelist(os.path.join(ph, "ope3.toml"), os.path.join(INP, "physics", f"N{N}", "ope3.toml"), OPE3_KEYS)
        whitelist(os.path.join(ph, "coverage_run.toml"), os.path.join(INP, "physics", f"N{N}", "coverage_run.toml"), COV_KEYS)
        cp(LOCAL["fullq"](N), os.path.join(INP, "fullq_rows", f"N{N}", "xy_blocks_raw.csv"))
        cp_tree(LOCAL["half"](N), os.path.join(INP, "stageB", "half", f"N{N}"), only=lambda k: k == "stageB_meta.json" or k.startswith("bin/"))
        cp(LOCAL["half_rows"](N), os.path.join(INP, "stageB_rows", "half", f"N{N}", "xy_blocks_raw.csv"))
        cp_tree(LOCAL["raw"](N), os.path.join(INP, "rawtarget", "half", f"N{N}", "export"))
    for N in range(5, 8):
        cp_tree(LOCAL["b11"](N), os.path.join(INP, "stageB", "11", f"N{N}"), only=lambda k: k == "stageB_meta.json" or k.startswith("bin/"))
        cp(LOCAL["b11_rows"](N), os.path.join(INP, "stageB_rows", "11", f"N{N}", "xy_blocks_raw.csv"))
    cp(LOCAL["imagenorm"], os.path.join(INP, "imagenorm", "imgnorm_v2.csv"))
    with open(os.path.join(INP, "INPUT_MANIFEST.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(MAN[0])); w.writeheader(); w.writerows(MAN)
    print(f"inputs assembled: {len(MAN)} files")


if __name__ == "__main__":
    main()
