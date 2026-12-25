"""Blind pipeline driver (v0.2.0).  python -m blindpd.run <config.json> <out_dir>

Reads only: KK export and fullQ OPE-edge export (cluster), per-N parity.csv and ope3.toml, and the
production per-N OPE rows (half-integer sector values; group-theory/normalisation constants).
No published table is read.  Refuses to write into a non-empty output directory.
"""
import json, os, sys, platform, datetime
import numpy as np
import pandas as pd
from . import __version__
from .io import SizeData, sha256_file, tree_hashes, READ_LOG
from .kk import block_kk
from .thresholds import valley_threshold
from .spectrum import analyse_size
from .tracking import build_tracks, hungarian
from .fits import fit_series
from .so5 import rep_name, types
from . import ope as opem
from . import ope_exact as ox
from . import sensitivity as sens
from . import stageb as sb
from . import normalization as nm

ROUTE = {"gamma2": "phi", "singlet": "S", "tensorG": "T"}
ANTISYM = {"phi": {"10"}, "S": set(), "T": {"10", "81"}}       # antisymmetric parts of X (x) X for X = 5, 1, 14
CLS_ORDER = {"primary": 0, "descendant": 1, "nonprimary_partial_family_coverage": 2, "nonprimary_no_family_coverage": 3,
             "mixed_primary_descendant": 4, "unclassifiable_unguarded": 5, "unclassifiable_not_KK_source": 6}


def code_manifest(root):
    out = {}
    for d in ("blindpd", "cluster", "tests"):
        for f in sorted(os.listdir(os.path.join(root, d))):
            if f.endswith((".py", ".jl")):
                out[f"{d}/{f}"] = sha256_file(os.path.join(root, d, f))
    return out


def dim_of(c2):
    t = types(c2)
    return t[0][2] if len(t) == 1 else np.nan


def main(cfg_path, out):
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    cfg = json.load(open(cfg_path))
    base = os.path.dirname(os.path.dirname(os.path.abspath(cfg_path)))
    P = lambda p: os.path.normpath(os.path.join(base, p))
    if os.path.isdir(out) and os.listdir(out):
        sys.exit(f"refusing to write into non-empty {out}")
    os.makedirs(out, exist_ok=True)
    sizes = cfg["sizes"]; Dmax = cfg["Delta_max"]
    # Spectrum-only adapter: fullQ is explicitly unavailable, not replaced by empty data.
    input_roots = [os.path.join(P(cfg["kk_export"]), f"N{N}") for N in sizes] + \
                  [os.path.join(P(cfg["physics"]), f"N{N}") for N in sizes]
    input_tree_start = tree_hashes(input_roots)
    sds, pars = {}, {}
    for N in sizes:
        sds[N] = SizeData(os.path.join(P(cfg["kk_export"]), f"N{N}"), os.path.join(P(cfg["physics"]), f"N{N}"), N)
        pars[N] = pd.read_csv(os.path.join(P(cfg["physics"]), f"N{N}", "parity.csv"))
    # ---- step 2a: kappa threshold
    pool = []
    for N in cfg["kappa_rule"]["pool_sizes"]:
        sd = sds[N]
        for key in sd.blocks:
            a, b, L = int(key[1]), int(key[4]), int(key.split("L")[1])
            if L > cfg["L_max"]:
                continue
            for ch in block_kk(sd, a, b, L)["channels"]:
                for s in ch["sectors"]:
                    pool += list(s["kappa"][s["Delta_bar"] <= Dmax])
    thr, thr_info = valley_threshold(pool, tuple(cfg["kappa_rule"]["search_range"]))
    # ---- steps 2-3 per N
    P_rows, R_rows, F_rows, G, MV = [], [], [], {}, {}
    for N in sizes:
        pr, rw, fm, g, mv = analyse_size(sds[N], cfg, thr, pars[N])
        P_rows += pr; R_rows += rw; F_rows += fm; G[N] = g; MV[N] = mv
        print(f"N{N}: {len(pr)} primary modes, {len(rw)} raw levels", flush=True)
    prim = pd.DataFrame(P_rows); raw = pd.DataFrame(R_rows); fam = pd.DataFrame(F_rows)
    # ---- physical de-duplication of primary copies across (sA,sB) blocks
    prim = prim.sort_values(["N", "C2", "L", "P", "Delta"]).reset_index(drop=True)
    copy_tol = cfg.get("copy_match_tol", 0.02); phys = [None] * len(prim)
    for k, g in prim.groupby(["N", "C2", "L", "P"]):
        clusters = []
        for blk, h in sorted(g.groupby("block"), key=lambda x: -len(x[1])):
            idx = list(h.index); Dv = h.Delta.values; used = set()
            if clusters:
                C = np.array([[abs(d - c[0]) for c in clusters] for d in Dv])
                for i, j in hungarian(C):
                    if C[i, j] <= copy_tol:
                        phys[idx[i]] = clusters[j][1]; used.add(i)
            for i in [i for i in range(len(idx)) if i not in used]:
                r = prim.loc[idx[i]]; pidp = f"N{r.N}:C{r.C2}:L{r.L}:P{r.P:+d}:{r.Delta:.6f}"
                clusters.append([r.Delta, pidp]); phys[idx[i]] = pidp
    prim["phys_id"] = phys
    copies = prim.groupby("phys_id").agg(n_copies=("pid", "size"), copy_Delta_spread=("Delta", lambda x: x.max() - x.min()))
    # v0.3.2 (A6): keep one complete source row per key (groupby.first() fills each column independently)
    # v0.3.5: stable sort, so ties in sigma_Delta keep the (N, C2, L, P, Delta) order instead of quicksort order
    rep_prim = prim.sort_values("sigma_Delta", kind="stable").drop_duplicates("phys_id", keep="first")
    rep_prim = rep_prim[["phys_id"] + [c for c in rep_prim.columns if c != "phys_id"]].reset_index(drop=True).merge(copies, on="phys_id")
    pid2phys = {(r.N, r.pid): r.phys_id for r in prim.itertuples()}
    raw["parent_phys_id"] = [pid2phys.get((n, p)) if p is not None and p == p else None for n, p in zip(raw.N, raw.parent_pid)]
    raw.loc[~raw.cls.eq("descendant"), ["parent_phys_id"]] = None
    raw["phys_level_key"] = [f"N{n}:C{c}:L{l}:P{p:+d}:{e:.7f}" for n, c, l, p, e in zip(raw.N, raw.C2, raw.L, raw.P, raw.energy)]
    raw["_r"] = raw.cls.map(CLS_ORDER)
    agg = raw.groupby("phys_level_key").agg(n_copies=("cls", "size"), classes=("cls", lambda x: "|".join(sorted(set(x)))),
                                            w_primary_min=("w_primary", "min"), w_primary_max=("w_primary", "max"))
    raw_phys = raw.sort_values(["_r", "w_primary"], ascending=[True, False]).drop_duplicates("phys_level_key", keep="first")
    raw_phys = raw_phys[["phys_level_key"] + [c for c in raw_phys.columns if c != "phys_level_key"]].reset_index(drop=True)
    raw_phys = raw_phys.merge(agg, on="phys_level_key").drop(columns=["_r"])
    raw_phys["copy_class_consistent"] = ~raw_phys.classes.str.contains(r"\|")
    raw_phys["gate_band"] = ((raw_phys.w_primary > 0.8) & (raw_phys.w_primary < 0.95)) | \
                            ((raw_phys.w_descendant > 0.8) & (raw_phys.w_descendant < 0.95))
    # ---- step 4: tracks
    pts = [dict(N=int(r.N), sector=(int(r.C2), int(r.L), int(r.P)), Delta=float(r.Delta), phys_id=r.phys_id,
                sigma_Delta=float(r.sigma_Delta), kappa=float(r.kappa), stable=bool(r.stable_kappa_x3))
           for r in rep_prim.itertuples() if r.Delta <= Dmax + 0.25]
    tracks = build_tracks(pts, sizes, **cfg["tracking_rule"])
    trows, pmap = [], {}
    for t in tracks:
        c2, L, Pp = t["sector"]; Ns = [p["N"] for p in t["points"]]; Ds = [p["Delta"] for p in t["points"]]
        f = fit_series(Ns, Ds, cfg)
        for p in t["points"]:
            pmap[p["phys_id"]] = t["track_id"]
        trows.append(dict(track_id=t["track_id"], C2=c2, rep=rep_name(c2), L=L, P=Pp, Ns=";".join(map(str, Ns)), nN=len(Ns),
                          any_ambiguous=any(p["ambiguous"] for p in t["points"]),
                          max_match_cost=float(np.nanmax([p["match_cost"] for p in t["points"]] + [0])),
                          max_sigma_Delta=max(p["sigma_Delta"] for p in t["points"]),
                          all_kappa_stable=all(p["stable"] for p in t["points"]),
                          in_window_all_N=all(d <= Dmax for d in Ds),
                          **{f"Delta_N{n}": d for n, d in zip(Ns, Ds)}, **{f"fit_{k}": v for k, v in f.items()}))
    trk = pd.DataFrame(trows)
    trk = trk.sort_values(["C2", "L", "P", "Delta_N10" if "Delta_N10" in trk else "track_id"]).reset_index(drop=True)
    names = {}
    for (c2, L, Pp), g in trk.groupby(["C2", "L", "P"], sort=False):
        for k, tid in enumerate(g.track_id, 1):
            names[tid] = f"{g.rep.iloc[0]}|L{L}|P{Pp:+d}|b{k}"
    trk.insert(1, "blind_name", trk.track_id.map(names))
    rep_prim["track_id"] = rep_prim.phys_id.map(pmap); rep_prim["blind_name"] = rep_prim.track_id.map(names)
    raw_phys["parent_track"] = raw_phys.parent_phys_id.map(pmap); raw_phys["parent_blind_name"] = raw_phys.parent_track.map(names)
    dom = {(r.N, r.block, r.L, r.dominant_index): r.phys_id for r in prim.itertuples()}
    raw_phys["primary_mode_phys_id"] = [dom.get((n, b, l, i)) for n, b, l, i in zip(raw_phys.N, raw_phys.block, raw_phys.L, raw_phys.block_index)]
    raw_phys["primary_track"] = raw_phys.primary_mode_phys_id.map(pmap); raw_phys["primary_blind_name"] = raw_phys.primary_track.map(names)
    # insertion operators identified blindly: phi = lowest C2=2 L0, T = lowest C2=5 L0, S = lowest non-vacuum C2=0 L0 P+
    def lowest(c2, skip_zero=False):
        g = trk[(trk.C2 == c2) & (trk.L == 0) & (trk.P == (1 if c2 != 2 else -1)) & (trk.nN == len(sizes))]
        g = g[g.Delta_N10 > 1e-6] if skip_zero else g
        return g.sort_values("Delta_N10").track_id.iloc[0]
    ins_track = {"phi": lowest(2), "T": lowest(5), "S": lowest(0, True)}
    # No OPE coefficients are computed or imported in this scope.
    gates = dict(kappa_threshold=thr, kappa_rule=thr_info,
        max_sector_leak={N:G[N]["max_sector_leak"] for N in sizes},
        window_gauge_check={N:sds[N].gauge_check for N in sizes},
        windows=[w for N in sizes for w in G[N]["windows"]],
        target_source_windows={N:sorted(k for k,b in sds[N].blocks.items() if b.get("source_window")=="target") for N in sizes},
        max_copy_Delta_spread=float(copies.copy_Delta_spread.max()),
        raw_copy_class_inconsistent=int((~raw_phys.copy_class_consistent).sum()),
        insertion_tracks={k:names[v] for k,v in ins_track.items()},
        analysis_scope="integer_spectrum_only", OPE_status="new_mainchain_fullQ_not_available")
    W = lambda df,f:df.to_csv(os.path.join(out,f),index=False)
    W(prim,"primary_modes_all_copies.csv"); W(rep_prim,"primaries_per_N.csv")
    W(raw.drop(columns=["_r"]),"raw_levels_all_copies.csv"); W(raw_phys,"raw_levels_classified.csv")
    W(fam,"family_spans.csv"); W(trk,"primary_tracks.csv")
    W(nm.per_N_constants(sds,P(cfg["physics"]),thr,sizes),"normalization_constants.csv")
    json.dump(gates,open(os.path.join(out,"gates.json"),"w"),indent=1,default=float)
    end_hashes=tree_hashes(input_roots)
    if end_hashes != input_tree_start:sys.exit("input changed during spectrum run")
    missing=[k for k in READ_LOG if k not in end_hashes]
    if missing:sys.exit("binary read outside frozen input roots: "+str(missing[:3]))
    man=dict(pipeline_version=__version__,adapter="spectrum-only exact steps2-4, 20261028",
        config=cfg,config_sha256=sha256_file(cfg_path),code=code_manifest(root),
        input_files_sha256={k:v for k,v in sorted(end_hashes.items())},verified_binaries=len(READ_LOG),
        python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,
        blind=True,created=datetime.datetime.now().isoformat(timespec="seconds"),
        note="No unblind/published table read; new-mainchain OPE is explicitly pending fullQ.")
    man["outputs"]={f:sha256_file(os.path.join(out,f)) for f in sorted(os.listdir(out)) if f!="MANIFEST.json"}
    json.dump(man,open(os.path.join(out,"MANIFEST.json"),"w"),indent=1,default=str)
    print("SPECTRUM_ONLY_DONE",thr,"tracks",len(trk),flush=True)

if __name__=="__main__":main(sys.argv[1],sys.argv[2])
