1. **概要**：分两步对 fig2.pdf（原路径 `fig2.pdf`） 与 figs1.pdf（原路径 `figs1.pdf`） 做独立矢量提取与模型拟合，待返回结果后下结论。
2. **最关键的细节**：
   - 第一步直接解析两份矢量 PDF 提取 8 个尺寸 $N_{\mathrm{orb}}\in\{7,\dots,193\}$、16 个 $\theta$ 的 $Q_{\gamma,\gamma'}$ 与全部矢量误差棒，并用坐标轴刻度、三条解析水平线及图 (b) 的加权拟合 $\beta_{\bar{g}}^{\mathrm{fit}}$ 交叉核验精度。
   - 第二步将图 2(a) 单比值数据与图 S1 四比值数据各自独立拟合到 2611.20214v1.pdf（原路径 `2611.20214v1.pdf`） 自举多临界候选（$\Delta_\phi=0.613735, y_s=3-\Delta_s=0.741612$ 加 $\ell^{-\omega}$ 修正，区分扫描区间内穿零与区间外擦过两类轨迹）和 2612.27410v1.pdf（原路径 `2612.27410v1.pdf`） 复固定点慢流模型（无实零点二次极值/全局三次 $\beta_{\bar{g}}$ 加 $\ell^{-\omega}$ 修正）。
   - 以 $\chi^2/\mathrm{dof}$、$\Delta\mathrm{AIC}/\Delta\mathrm{BIC}$、参数剖面似然及 $N_{\mathrm{orb}}^{\min}$ 截断稳定性判定两者各自的区分能力。
3. **可能会出问题的细节**：
   - 图 S1 四组 $Q_{\gamma,\gamma'}$ 源于同一批 HMC 构型，跨比值误差具有同源相关性，第二步不可直接按独立样本累加四面板 $\chi^2$。
   - 小尺寸 $N_{\mathrm{orb}}=7,13$ 与较短角距 $\gamma'=3/8$ 含显著紫外短程修正，需检验不同 $N_{\mathrm{orb}}^{\min}$ 窗口下的稳健性。
   - 请在当前目录运行下方第一步只读提取脚本，将终端完整输出贴回后再执行第二步拟合。

```python
#!/usr/bin/env python3
"""Step 1: Read-only vector data extraction and calibration check for fig2.pdf and figs1.pdf."""

import json
import math
import re
import sys
import zlib
from collections import defaultdict
from pathlib import Path

NORBS = [7, 13, 25, 49, 69, 97, 137, 193]
THETAS_EXACT = [k * math.pi / 32.0 for k in range(1, 16)] + [255.0 * math.pi / 512.0]


def to_rgb(col):
    if col is None:
        return None
    vals = [float(v) for v in col]
    if len(vals) == 1:
        g = vals[0]
        return (round(g, 5), round(g, 5), round(g, 5))
    if len(vals) == 3:
        return tuple(round(v, 5) for v in vals)
    if len(vals) == 4:
        c, m, y, k = vals
        return (
            round((1.0 - c) * (1.0 - k), 5),
            round((1.0 - m) * (1.0 - k), 5),
            round((1.0 - y) * (1.0 - k), 5),
        )
    return None


def extract_with_fitz(pdf_path):
    import fitz

    doc = fitz.open(str(pdf_path))
    page = doc[0]
    w, h = float(page.rect.width), float(page.rect.height)
    prims = []
    for d in page.get_drawings():
        stroke = to_rgb(d.get("color"))
        fill = to_rgb(d.get("fill"))
        width = float(d.get("width") or 0.0)
        dashes = str(d.get("dashes") or "")
        dashed = bool(re.search(r"\[[^\]]*[1-9]", dashes))
        cur_pts = []
        cur_curve = False

        def flush(closed=False):
            nonlocal cur_pts, cur_curve
            if len(cur_pts) >= 2:
                if not closed and math.hypot(
                    cur_pts[0][0] - cur_pts[-1][0], cur_pts[0][1] - cur_pts[-1][1]
                ) < 1e-3 and len(cur_pts) >= 4:
                    closed = True
                prims.append(
                    {
                        "pts": cur_pts,
                        "stroke": stroke,
                        "fill": fill,
                        "width": width,
                        "dashed": dashed,
                        "has_curve": cur_curve,
                        "closed": closed,
                    }
                )
            cur_pts = []
            cur_curve = False

        for item in d.get("items", []):
            kind = item[0]
            if kind == "re":
                flush()
                r = item[1]
                x0, y0, x1, y1 = float(r.x0), h - float(r.y1), float(r.x1), h - float(r.y0)
                prims.append(
                    {
                        "pts": [(x0, y0), (x1, y0), (x1, y1), (x0, y1), (x0, y0)],
                        "stroke": stroke,
                        "fill": fill,
                        "width": width,
                        "dashed": dashed,
                        "has_curve": False,
                        "closed": True,
                    }
                )
            elif kind in ("l", "c"):
                p_start = item[1]
                p_end = item[2] if kind == "l" else item[4]
                a = (float(p_start.x), h - float(p_start.y))
                b = (float(p_end.x), h - float(p_end.y))
                if cur_pts and math.hypot(a[0] - cur_pts[-1][0], a[1] - cur_pts[-1][1]) > 1e-3:
                    flush()
                if not cur_pts:
                    cur_pts = [a, b]
                else:
                    cur_pts.append(b)
                if kind == "c":
                    cur_curve = True
        flush(closed=bool(d.get("closePath")))
    doc.close()
    return w, h, prims, "pymupdf(fitz)"


def extract_with_pure_python(pdf_path):
    raw = Path(pdf_path).read_bytes()
    objs = {}
    streams = {}

    def decomp(hdr, sbytes):
        if b"/FlateDecode" in hdr:
            for cand in (sbytes, sbytes.strip(b"\r\n")):
                for wb in (15, -15):
                    try:
                        return zlib.decompress(cand, wb)
                    except Exception:
                        pass
        return sbytes

    for m in re.finditer(rb"(\d+)\s+(\d+)\s+obj\b(.*?)endobj", raw, re.DOTALL):
        oid = int(m.group(1))
        body = m.group(3)
        sm = re.search(rb"<<(.*?)>>\s*stream\r?\n(.*?)\r?\n?endstream", body, re.DOTALL)
        if sm:
            hdr = sm.group(1)
            objs[oid] = hdr
            streams[oid] = decomp(hdr, sm.group(2))
        else:
            objs[oid] = body

    for oid, hdr in list(objs.items()):
        if oid in streams and re.search(rb"/Type\s*/ObjStm\b", hdr):
            nm = re.search(rb"/N\s+(\d+)", hdr)
            fm = re.search(rb"/First\s+(\d+)", hdr)
            if nm and fm:
                n_emb, first = int(nm.group(1)), int(fm.group(1))
                data = streams[oid]
                toks = data[:first].split()
                pairs = [(int(toks[2 * i]), int(toks[2 * i + 1])) for i in range(n_emb)]
                for idx, (eoid, off) in enumerate(pairs):
                    end = first + pairs[idx + 1][1] if idx + 1 < n_emb else len(data)
                    if eoid not in objs:
                        objs[eoid] = data[first + off : end]

    def deref_bytes(val_bytes):
        rm = re.fullmatch(rb"\s*(\d+)\s+\d+\s+R\s*", val_bytes)
        if rm:
            return objs.get(int(rm.group(1)), b"")
        return val_bytes

    page_oid = None
    for oid, hdr in objs.items():
        if re.search(rb"/Type\s*/Page\b", hdr) and not re.search(rb"/Type\s*/Pages\b", hdr):
            page_oid = oid
            break
    if page_oid is None:
        raise RuntimeError(f"Cannot locate /Page in {pdf_path}")

    def find_attr(oid, key_regex):
        cur = oid
        seen = set()
        while cur and cur not in seen:
            seen.add(cur)
            txt = objs.get(cur, b"")
            m = re.search(key_regex, txt, re.DOTALL)
            if m:
                return m.group(1)
            pm = re.search(rb"/Parent\s+(\d+)\s+\d+\s+R", txt)
            cur = int(pm.group(1)) if pm else None
        return None

    mb_raw = find_attr(page_oid, rb"/(?:CropBox|MediaBox)\s*(\[[^\]]+\]|\d+\s+\d+\s+R)")
    mb_txt = deref_bytes(mb_raw) if mb_raw else b"[0 0 612 792]"
    bx0, by0, bx1, by1 = [float(x) for x in re.findall(rb"[+-]?(?:\d+\.?\d*|\.\d+)", mb_txt)[:4]]
    page_w, page_h = bx1 - bx0, by1 - by0

    page_hdr = objs[page_oid]
    cm = re.search(rb"/Contents\s*(\[[^\]]*\]|\d+\s+\d+\s+R)", page_hdr)
    c_oids = []
    if cm:
        cval = cm.group(1).strip()
        if cval.startswith(b"["):
            c_oids = [int(x) for x in re.findall(rb"(\d+)\s+\d+\s+R", cval)]
        else:
            r_oid = int(re.match(rb"(\d+)", cval).group(1))
            if r_oid in streams:
                c_oids = [r_oid]
            else:
                c_oids = [int(x) for x in re.findall(rb"(\d+)\s+\d+\s+R", objs.get(r_oid, b""))]
    full_stream = b"\n".join(streams.get(i, b"") for i in c_oids)

    def get_xobjects(oid_or_bytes):
        txt = objs.get(oid_or_bytes, b"") if isinstance(oid_or_bytes, int) else oid_or_bytes
        rm = re.search(rb"/Resources\s*(\d+\s+\d+\s+R|<<.*>>)", txt, re.DOTALL)
        res_txt = deref_bytes(rm.group(1)) if rm else txt
        xm = re.search(rb"/XObject\s*(\d+\s+\d+\s+R|<<[^>]*>>)", res_txt, re.DOTALL)
        if not xm:
            return {}
        x_txt = deref_bytes(xm.group(1))
        return {
            m.group(1).decode("latin1"): int(m.group(2))
            for m in re.finditer(rb"/([^\s<>\[\]()/{}%]+)\s+(\d+)\s+\d+\s+R", x_txt)
        }

    root_xobjs = get_xobjects(page_oid)
    if not root_xobjs:
        res_inh = find_attr(page_oid, rb"/Resources\s*(\d+\s+\d+\s+R|<<.*?>>)")
        if res_inh:
            root_xobjs = get_xobjects(deref_bytes(res_inh))

    def concat_ctm(c1, c2):
        a1, b1, c1_, d1, e1, f1 = c1
        a2, b2, c2_, d2, e2, f2 = c2
        return (
            a1 * a2 + c1_ * b2,
            b1 * a2 + d1 * b2,
            a1 * c2_ + c1_ * d2,
            b1 * c2_ + d1 * d2,
            a1 * e2 + c1_ * f2 + e1,
            b1 * e2 + d1 * f2 + f1,
        )

    def xform(ctm, x, y):
        a, b, c, d, e, f = ctm
        return (a * x + c * y + e - bx0, b * x + d * y + f - by0)

    tok_re = re.compile(
        rb"(\[[^\]]*\]|<<.*?>>|\((?:\\.|[^\\()])*\)|<[0-9A-Fa-f\s]*>|/[^\s<>\[\]()/{}%]+|[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?|[A-Za-z*'\"]+)",
        re.DOTALL,
    )
    num_re = re.compile(rb"^[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?$")
    prims = []

    def run_stream(sbytes, xobjs, init_gs):
        gs = dict(init_gs)
        gstack = []
        args = []
        pending = []
        cur_pts = []
        cur_curve = False
        in_text = False

        def flush_sub(closed=False):
            nonlocal cur_pts, cur_curve
            if len(cur_pts) >= 2:
                if not closed and math.hypot(
                    cur_pts[0][0] - cur_pts[-1][0], cur_pts[0][1] - cur_pts[-1][1]
                ) < 1e-3 and len(cur_pts) >= 4:
                    closed = True
                pending.append((cur_pts, cur_curve, closed))
            cur_pts = []
            cur_curve = False

        for m in tok_re.finditer(sbytes):
            tk = m.group(1)
            if tk == b"BT":
                in_text = True
                args.clear()
                continue
            if tk == b"ET":
                in_text = False
                args.clear()
                continue
            if in_text:
                continue
            c0 = tk[0:1]
            if c0 in (b"/", b"[", b"(", b"<") or num_re.match(tk):
                args.append(tk)
                continue
            op = tk.decode("latin1")
            if op == "q":
                gstack.append(dict(gs))
            elif op == "Q":
                if gstack:
                    gs = gstack.pop()
            elif op == "cm" and len(args) >= 6:
                vals = [float(x) for x in args[-6:]]
                gs["ctm"] = concat_ctm(gs["ctm"], tuple(vals))
            elif op == "w" and len(args) >= 1:
                gs["width"] = float(args[-1])
            elif op == "d" and len(args) >= 2:
                arr_nums = [float(x) for x in re.findall(rb"[+-]?(?:\d+\.?\d*|\.\d+)", args[-2])]
                gs["dashed"] = any(v > 0 for v in arr_nums)
            elif op in ("RG", "rg") and len(args) >= 3:
                col = to_rgb([float(x) for x in args[-3:]])
                gs["stroke" if op == "RG" else "fill"] = col
            elif op in ("G", "g") and len(args) >= 1:
                col = to_rgb([float(args[-1])])
                gs["stroke" if op == "G" else "fill"] = col
            elif op in ("K", "k") and len(args) >= 4:
                col = to_rgb([float(x) for x in args[-4:]])
                gs["stroke" if op == "K" else "fill"] = col
            elif op in ("SC", "SCN", "sc", "scn"):
                nums = [float(x) for x in args if num_re.match(x)]
                if len(nums) in (1, 3, 4):
                    gs["stroke" if op in ("SC", "SCN") else "fill"] = to_rgb(nums)
            elif op == "m" and len(args) >= 2:
                flush_sub(False)
                cur_pts = [xform(gs["ctm"], float(args[-2]), float(args[-1]))]
                cur_curve = False
            elif op == "l" and len(args) >= 2:
                pt = xform(gs["ctm"], float(args[-2]), float(args[-1]))
                if not cur_pts:
                    cur_pts = [pt]
                else:
                    cur_pts.append(pt)
            elif op in ("c", "v", "y") and len(args) >= 4:
                pt = xform(gs["ctm"], float(args[-2]), float(args[-1]))
                if cur_pts:
                    cur_pts.append(pt)
                    cur_curve = True
            elif op == "h":
                if len(cur_pts) >= 2:
                    cur_pts.append(cur_pts[0])
                flush_sub(True)
            elif op == "re" and len(args) >= 4:
                flush_sub(False)
                rx, ry, rw, rh = [float(x) for x in args[-4:]]
                p0 = xform(gs["ctm"], rx, ry)
                p1 = xform(gs["ctm"], rx + rw, ry)
                p2 = xform(gs["ctm"], rx + rw, ry + rh)
                p3 = xform(gs["ctm"], rx, ry + rh)
                pending.append(([p0, p1, p2, p3, p0], False, True))
            elif op in ("S", "s", "f", "F", "f*", "B", "B*", "b", "b*", "n"):
                if op in ("s", "b", "b*") and len(cur_pts) >= 2:
                    cur_pts.append(cur_pts[0])
                    flush_sub(True)
                else:
                    flush_sub(False)
                if op != "n":
                    do_s = op in ("S", "s", "B", "B*", "b", "b*")
                    do_f = op in ("f", "F", "f*", "B", "B*", "b", "b*")
                    for pts, hcurve, cl in pending:
                        prims.append(
                            {
                                "pts": pts,
                                "stroke": gs["stroke"] if do_s else None,
                                "fill": gs["fill"] if do_f else None,
                                "width": gs["width"],
                                "dashed": gs["dashed"],
                                "has_curve": hcurve,
                                "closed": cl,
                            }
                        )
                pending.clear()
            elif op == "Do" and len(args) >= 1 and args[-1].startswith(b"/"):
                xname = args[-1][1:].decode("latin1")
                xoid = xobjs.get(xname)
                if xoid and xoid in streams and re.search(rb"/Subtype\s*/Form\b", objs.get(xoid, b"")):
                    sub_gs = dict(gs)
                    mm = re.search(rb"/Matrix\s*\[([^\]]+)\]", objs[xoid])
                    if mm:
                        mvals = [float(x) for x in re.findall(rb"[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?", mm.group(1))]
                        if len(mvals) == 6:
                            sub_gs["ctm"] = concat_ctm(sub_gs["ctm"], tuple(mvals))
                    sub_xobjs = dict(xobjs)
                    sub_xobjs.update(get_xobjects(xoid))
                    run_stream(streams[xoid], sub_xobjs, sub_gs)
            if op not in ("W", "W*"):
                args.clear()
            else:
                args.clear()

    init_state = {
        "ctm": (1.0, 0.0, 0.0, 1.0, 0.0, 0.0),
        "stroke": (0.0, 0.0, 0.0),
        "fill": (0.0, 0.0, 0.0),
        "width": 1.0,
        "dashed": False,
    }
    run_stream(full_stream, root_xobjs, init_state)
    return page_w, page_h, prims, "pure_python_zlib"


def extract_primitives(pdf_path):
    try:
        return extract_with_fitz(pdf_path)
    except ImportError:
        return extract_with_pure_python(pdf_path)


def is_dark(col, thr=0.25):
    return col is not None and max(col) <= thr


def find_panel_frames(prims):
    boxes = []
    h_segs = []
    v_segs = []
    for p in prims:
        if p["has_curve"] or p["dashed"] or not is_dark(p["stroke"]):
            continue
        pts = p["pts"]
        if p["closed"] and len(pts) >= 4:
            xs = [pt[0] for pt in pts]
            ys = [pt[1] for pt in pts]
            w, h = max(xs) - min(xs), max(ys) - min(ys)
            if w > 60.0 and h > 35.0:
                boxes.append((min(xs), min(ys), max(xs), max(ys)))
        elif len(pts) == 2:
            (xa, ya), (xb, yb) = pts
            if abs(ya - yb) < 0.15 and abs(xb - xa) > 60.0:
                h_segs.append((min(xa, xb), max(xa, xb), 0.5 * (ya + yb)))
            elif abs(xa - xb) < 0.15 and abs(yb - ya) > 35.0:
                v_segs.append((min(ya, yb), max(ya, yb), 0.5 * (xa + xb)))

    for i in range(len(h_segs)):
        x0a, x1a, ya = h_segs[i]
        for j in range(i + 1, len(h_segs)):
            x0b, x1b, yb = h_segs[j]
            if abs(x0a - x0b) < 1.0 and abs(x1a - x1b) < 1.0 and abs(yb - ya) > 35.0:
                ylo, yhi = min(ya, yb), max(ya, yb)
                xlo, xhi = 0.5 * (x0a + x0b), 0.5 * (x1a + x1b)
                has_l = any(abs(xv - xlo) < 1.0 and abs(y0v - ylo) < 1.0 and abs(y1v - yhi) < 1.0 for y0v, y1v, xv in v_segs)
                has_r = any(abs(xv - xhi) < 1.0 and abs(y0v - ylo) < 1.0 and abs(y1v - yhi) < 1.0 for y0v, y1v, xv in v_segs)
                if has_l and has_r:
                    boxes.append((xlo, ylo, xhi, yhi))

    uniq = []
    for b in boxes:
        if not any(all(abs(b[k] - u[k]) < 1.5 for k in range(4)) for u in uniq):
            uniq.append(b)

    uniq.sort(key=lambda b: -b[1])
    rows = []
    for b in uniq:
        if not rows or abs(b[1] - rows[-1][0][1]) > 15.0:
            rows.append([b])
        else:
            rows[-1].append(b)
    for r in rows:
        r.sort(key=lambda b: b[0])
    return rows


def cluster_1d(vals, tol=0.35):
    if not vals:
        return []
    s = sorted(vals)
    groups = [[s[0]]]
    for v in s[1:]:
        if abs(v - groups[-1][-1]) <= tol:
            groups[-1].append(v)
        else:
            groups.append([v])
    return [sum(g) / len(g) for g in groups]


def dedup_pts(pts, tol=1e-4):
    out = [pts[0]]
    for pt in pts[1:]:
        if math.hypot(pt[0] - out[-1][0], pt[1] - out[-1][1]) > tol:
            out.append(pt)
    return out


def analyze_pair(prims, box_a, box_b, label, gamma, gamma_p, y_tick_vals):
    x0, y0, x1, y1 = box_a
    pw, ph = x1 - x0, y1 - y0
    r0 = math.sin(gamma_p * math.pi / 2.0) / math.sin(gamma * math.pi / 2.0)

    y_ticks_raw = []
    x_ticks_raw = []
    horiz_groups = defaultdict(list)
    polylines = []
    oblique_2pt = []
    vert_segs = []

    for p in prims:
        if p["has_curve"] or p["stroke"] is None:
            continue
        col = p["stroke"]
        pts = dedup_pts(p["pts"])
        if len(pts) < 2:
            continue
        xs = [pt[0] for pt in pts]
        ys = [pt[1] for pt in pts]
        if max(xs) < x0 - 6.0 or min(xs) > x1 + 6.0 or max(ys) < y0 - 6.0 or min(ys) > y1 + 6.0:
            continue

        if len(pts) == 2:
            (xa, ya), (xb, yb) = pts
            dx, dy = abs(xb - xa), abs(yb - ya)
            if dy < 0.08 and 0.8 <= dx <= 9.0 and is_dark(col):
                if min(xa, xb) <= x0 + 0.5 and max(xa, xb) >= x0 - 0.5 and y0 + 1.5 < 0.5 * (ya + yb) < y1 - 1.5:
                    y_ticks_raw.append(0.5 * (ya + yb))
            if dx < 0.08 and 0.8 <= dy <= 9.0 and is_dark(col):
                if min(ya, yb) <= y0 + 0.5 and max(ya, yb) >= y0 - 0.5 and x0 - 0.5 <= 0.5 * (xa + xb) <= x1 + 0.5:
                    x_ticks_raw.append(0.5 * (xa + xb))
            if dy < 0.08 and y0 + 1.0 < 0.5 * (ya + yb) < y1 - 1.0 and min(xa, xb) >= x0 - 1.5 and max(xa, xb) <= x1 + 1.5:
                horiz_groups[(round(0.5 * (ya + yb), 1), col)].append((min(xa, xb), max(xa, xb), 0.5 * (ya + yb)))
            if dx < 0.06 and dy > 1e-5 and x0 + 0.5 < 0.5 * (xa + xb) < x1 + 0.3:
                ylo_s, yhi_s = min(ya, yb), max(ya, yb)
                if ylo_s >= y0 - 1.0 and yhi_s <= y1 + 1.0:
                    is_ax_tick = is_dark(col, 0.15) and (abs(ylo_s - y0) < 0.25 or abs(yhi_s - y1) < 0.25) and dy <= 8.5
                    if not is_ax_tick:
                        vert_segs.append((0.5 * (xa + xb), ylo_s, yhi_s, col))
            if dx > 0.4 and not p["closed"] and min(xs) >= x0 - 1.0 and max(xs) <= x1 + 1.0 and min(ys) >= y0 - 1.0 and max(ys) <= y1 + 1.0:
                oblique_2pt.append((pts[0], pts[1], col))
        elif not p["closed"] and min(xs) >= x0 - 1.5 and max(xs) <= x1 + 1.5 and min(ys) >= y0 - 1.5 and max(ys) <= y1 + 1.5:
            if all(pts[k + 1][0] > pts[k][0] + 0.2 for k in range(len(pts) - 1)) and len(pts) >= 8:
                polylines.append((pts, col))

    if len(polylines) < 8 and oblique_2pt:
        by_col = defaultdict(list)
        for a, b, col in oblique_2pt:
            p_l, p_r = (a, b) if a[0] < b[0] else (b, a)
            by_col[col].append((p_l, p_r))
        for col, segs in by_col.items():
            segs.sort(key=lambda s: s[0][0])
            chains = []
            for p_l, p_r in segs:
                placed = False
                for ch in chains:
                    if math.hypot(ch[-1][0] - p_l[0], ch[-1][1] - p_l[1]) < 0.05:
                        ch.append(p_r)
                        placed = True
                        break
                if not placed:
                    chains.append([p_l, p_r])
            for ch in chains:
                if len(ch) >= 8:
                    polylines.append((ch, col))

    uniq_poly = []
    for pts, col in polylines:
        if not any(
            col == ucol and len(pts) == len(upts) and abs(pts[0][1] - upts[0][1]) < 0.05
            for upts, ucol in uniq_poly
        ):
            uniq_poly.append((pts, col))
    uniq_poly.sort(key=lambda item: sum(pt[1] for pt in item[0][:4]) / 4.0)

    ref_lines = []
    for (_, col), segs in horiz_groups.items():
        span = max(s[1] for s in segs) - min(s[0] for s in segs)
        if span > 0.45 * pw:
            ym = sum(s[2] for s in segs) / len(segs)
            ref_lines.append((ym, col))

    unit_ys = [ym for ym, col in ref_lines if is_dark(col)]
    pink_ys = sorted([ym for ym, col in ref_lines if col[0] > 0.55 and col[0] > col[1] + 0.15])

    y_ticks = cluster_1d(y_ticks_raw)
    if len(y_ticks) == 2:
        q_lo, q_hi = y_tick_vals
        dq_dy = (q_hi - q_lo) / (y_ticks[1] - y_ticks[0])
        q_of_y = lambda y: q_lo + (y - y_ticks[0]) * dq_dy
        y_cal_mode = "y_ticks"
    elif unit_ys and len(pink_ys) >= 2:
        y_u, y_b = unit_ys[0], pink_ys[0]
        dq_dy = (r0 - r0 ** 1.58) / (y_u - y_b)
        q_of_y = lambda y: r0 ** 1.58 + (y - y_b) * dq_dy
        y_cal_mode = "ref_lines_fallback"
    else:
        raise RuntimeError(f"{label}: insufficient y calibration anchors (ticks={y_ticks}, refs={ref_lines})")

    x_ticks = cluster_1d(x_ticks_raw)
    if len(x_ticks) >= 3:
        dth_dx = (0.5 * math.pi) / (x_ticks[-1] - x_ticks[0])
        th_of_x = lambda x: (x - x_ticks[0]) * dth_dx
        x_cal_mode = "3_x_ticks"
    elif len(x_ticks) == 2:
        dth_dx = (0.25 * math.pi) / (x_ticks[1] - x_ticks[0])
        th_of_x = lambda x: (x - x_ticks[0]) * dth_dx
        x_cal_mode = "2_x_ticks"
    elif uniq_poly and len(uniq_poly[0][0]) == 16:
        xs0 = [pt[0] for pt in uniq_poly[0][0]]
        dx_step = (xs0[14] - xs0[0]) / 14.0
        x_zero = xs0[0] - dx_step
        dth_dx = (math.pi / 32.0) / dx_step
        th_of_x = lambda x: (x - x_zero) * dth_dx
        x_cal_mode = "grid_step_fallback"
    else:
        raise RuntimeError(f"{label}: insufficient x calibration anchors")

    # Merge split half-error-bars sharing (x, color, endpoint)
    merged_v = []
    by_vcol = defaultdict(list)
    for xv, ylo_s, yhi_s, col in vert_segs:
        by_vcol[col].append((xv, ylo_s, yhi_s))
    for col, segs in by_vcol.items():
        segs.sort(key=lambda s: (round(s[0], 2), s[1]))
        cur = list(segs[0])
        for xv, ylo_s, yhi_s in segs[1:]:
            if abs(xv - cur[0]) < 0.05 and ylo_s <= cur[2] + 0.05:
                cur[0] = 0.5 * (cur[0] + xv)
                cur[1] = min(cur[1], ylo_s)
                cur[2] = max(cur[2], yhi_s)
            else:
                merged_v.append((cur[0], cur[1], cur[2], col))
                cur = [xv, ylo_s, yhi_s]
        merged_v.append((cur[0], cur[1], cur[2], col))

    curves_data = {}
    matched_err = 0
    max_err_asym_pt = 0.0
    thetas_meas = []

    if len(uniq_poly) != 8:
        raise RuntimeError(f"{label}: expected 8 data curves, found {len(uniq_poly)}")

    for idx, norb in enumerate(NORBS):
        pts, col = uniq_poly[idx]
        q_list = []
        sig_list = []
        if idx == 0:
            thetas_meas = [th_of_x(pt[0]) for pt in pts]
        for xk, yk in pts:
            qk = q_of_y(yk)
            cands = []
            for xv, ylo_s, yhi_s, vcol in merged_v:
                c_dist = max(abs(col[c] - vcol[c]) for c in range(3))
                if abs(xv - xk) < 0.25 and c_dist < 0.05 and (ylo_s - 0.15 <= yk <= yhi_s + 0.15):
                    asym = abs(0.5 * (ylo_s + yhi_s) - yk)
                    cands.append((c_dist, asym, ylo_s, yhi_s))
            if cands:
                cands.sort(key=lambda t: (round(t[0], 4), t[1]))
                _, asym, ylo_s, yhi_s = cands[0]
                max_err_asym_pt = max(max_err_asym_pt, asym)
                half_h = 0.5 * (yhi_s - ylo_s) if asym < 0.2 else max(yhi_s - yk, yk - ylo_s)
                sig_list.append(round(half_h * dq_dy, 6))
                matched_err += 1
            else:
                sig_list.append(None)
            q_list.append(round(qk, 6))
        curves_data[norb] = {"rgb": col, "Q": q_list, "sigma": sig_list}

    # Checksum against panel (b) fit Norb >= 25 curve
    xb0, yb0, xb1, yb1 = box_b
    b_fit_pts = None
    b_zero_y = None
    b_unit_x = None
    b_yticks = []
    for p in prims:
        if p["has_curve"] or p["stroke"] is None:
            continue
        col = p["stroke"]
        pts = dedup_pts(p["pts"])
        xs = [pt[0] for pt in pts]
        ys = [pt[1] for pt in pts]
        if max(xs) < xb0 - 6.0 or min(xs) > xb1 + 6.0 or max(ys) < yb0 - 6.0 or min(ys) > yb1 + 6.0:
            continue
        if len(pts) == 2:
            (xa, ya), (xb, yb) = pts
            dx, dy = abs(xb - xa), abs(yb - ya)
            if dy < 0.08 and dx > 0.7 * (xb1 - xb0) and yb0 + 1.0 < 0.5 * (ya + yb) < yb1 - 1.0:
                if col[0] == col[1] == col[2]:
                    b_zero_y = 0.5 * (ya + yb)
            if dx < 0.08 and dy > 0.7 * (yb1 - yb0) and xb0 + 1.0 < 0.5 * (xa + xb) < xb1 - 1.0 and is_dark(col):
                b_unit_x = 0.5 * (xa + xb)
            if dy < 0.08 and 0.8 <= dx <= 9.0 and is_dark(col):
                if min(xa, xb) <= xb0 + 0.5 and max(xa, xb) >= xb0 - 0.5 and yb0 + 0.5 < 0.5 * (ya + yb) < yb1 - 0.5:
                    b_yticks.append(0.5 * (ya + yb))
        elif not p["closed"] and is_dark(col, 0.1) and p["width"] >= 1.2 and len(pts) == 16:
            if min(xs) >= xb0 - 1.0 and max(xs) <= xb1 + 1.0:
                b_fit_pts = pts

    panel_b_check = {}
    if b_fit_pts is not None and b_unit_x is not None:
        dg_dx = (1.0 - r0) / (b_unit_x - xb0)
        b_yt = cluster_1d(b_yticks)
        # Compute WLS & OLS beta_fit from extracted panel (a) for Norb >= 25
        fit_norbs = [25, 49, 69, 97, 137, 193]
        ln_ells = [0.5 * math.log(n) for n in fit_norbs]
        gav_calc, b_wls, b_ols = [], [], []
        for k in range(16):
            gs = [1.0 - curves_data[n]["Q"][k] for n in fit_norbs]
            sigs = [curves_data[n]["sigma"][k] or 1e-4 for n in fit_norbs]
            ys_ln = [math.log(g) for g in gs]
            ws = [(g / s) ** 2 for g, s in zip(gs, sigs)]
            gav = 0.5 * (gs[0] + gs[-1])
            gav_calc.append(gav)
            # WLS
            sw = sum(ws)
            mx = sum(w * x for w, x in zip(ws, ln_ells)) / sw
            my = sum(w * y for w, y in zip(ws, ys_ln)) / sw
            sxx = sum(w * (x - mx) ** 2 for w, x in zip(ws, ln_ells))
            sxy = sum(w * (x - mx) * (y - my) for w, x, y in zip(ws, ln_ells, ys_ln))
            b_wls.append((sxy / sxx) * gav)
            # OLS
            mx0 = sum(ln_ells) / len(ln_ells)
            my0 = sum(ys_ln) / len(ys_ln)
            sxx0 = sum((x - mx0) ** 2 for x in ln_ells)
            sxy0 = sum((x - mx0) * (y - my0) for x, y in zip(ln_ells, ys_ln))
            b_ols.append((sxy0 / sxx0) * gav)

        b_pts_sorted = sorted(b_fit_pts, key=lambda pt: pt[0])
        g_plot = [(pt[0] - xb0) * dg_dx for pt in b_pts_sorted]
        panel_b_check["max_gav_diff"] = round(max(abs(a - b) for a, b in zip(gav_calc, g_plot)), 6)
        if b_zero_y is not None and len(b_yt) >= 1:
            # Infer y scale in panel (b) via least squares against WLS/OLS to check linearity & zero
            dy_pts = [pt[1] - b_zero_y for pt in b_pts_sorted]
            scale_wls = sum(bw * dy for bw, dy in zip(b_wls, dy_pts)) / sum(dy * dy for dy in dy_pts)
            scale_ols = sum(bo * dy for bo, dy in zip(b_ols, dy_pts)) / sum(dy * dy for dy in dy_pts)
            panel_b_check["max_beta_resid_wls"] = round(
                max(abs(bw - scale_wls * dy) for bw, dy in zip(b_wls, dy_pts)), 6
            )
            panel_b_check["max_beta_resid_ols"] = round(
                max(abs(bo - scale_ols * dy) for bo, dy in zip(b_ols, dy_pts)), 6
            )

    q_unit_meas = q_of_y(unit_ys[0]) if unit_ys else None
    q_bound_meas = q_of_y(pink_ys[0]) if len(pink_ys) >= 2 else None
    q_mc_meas = q_of_y(pink_ys[-1]) if len(pink_ys) >= 1 else None
    delta_mc_inferred = (
        0.5 * math.log(q_mc_meas) / math.log(r0) if (q_mc_meas and q_mc_meas > 0) else None
    )

    return {
        "label": label,
        "gamma_pair": [gamma, gamma_p],
        "cal": {
            "x_mode": x_cal_mode,
            "y_mode": y_cal_mode,
            "max_theta_err": round(
                max(abs(a - b) for a, b in zip(thetas_meas, THETAS_EXACT)), 6
            ),
            "q_unit_err": round(abs(q_unit_meas - r0), 6) if q_unit_meas is not None else None,
            "q_bound079_err": (
                round(abs(q_bound_meas - r0 ** 1.58), 6) if q_bound_meas is not None else None
            ),
            "delta_phi_pink_line": round(delta_mc_inferred, 6) if delta_mc_inferred else None,
            "matched_errorbars": f"{matched_err}/128",
            "max_errbar_asym_pt": round(max_err_asym_pt, 5),
            "panel_b_check": panel_b_check,
        },
        "curves": curves_data,
    }


def check_env():
    pkgs = {}
    for name in ("numpy", "scipy", "fitz", "pypdf"):
        try:
            mod = __import__(name)
            pkgs[name] = getattr(mod, "__version__", "installed")
        except ImportError:
            pkgs[name] = None
    return pkgs


def main():
    print("ENV:", json.dumps({"python": sys.version.split()[0], "pkgs": check_env()}))
    w2, h2, prims2, be2 = extract_primitives("fig2.pdf")
    rows2 = find_panel_frames(prims2)
    print(f"FIG2: backend={be2}, size=({w2:.2f},{h2:.2f}), frames={[len(r) for r in rows2]}")
    res_fig2 = analyze_pair(prims2, rows2[0][0], rows2[0][1], "fig2_a_Q_7/8_3/8", 7 / 8, 3 / 8, (0.5, 0.9))

    ws1, hs1, primss1, bes1 = extract_primitives("figs1.pdf")
    rowss1 = find_panel_frames(primss1)
    print(f"FIGS1: backend={bes1}, size=({ws1:.2f},{hs1:.2f}), frames={[len(r) for r in rowss1]}")
    specs_s1 = [
        ("figs1_r0_Q_1_1/2", 1.0, 1 / 2, (0.5, 0.9)),
        ("figs1_r1_Q_1_7/12", 1.0, 7 / 12, (0.6, 0.9)),
        ("figs1_r2_Q_7/8_1/2", 7 / 8, 1 / 2, (0.5, 0.9)),
        ("figs1_r3_Q_7/8_3/8", 7 / 8, 3 / 8, (0.4, 0.9)),
    ]
    res_s1 = []
    for r_idx, (lbl, g1, g2, ytv) in enumerate(specs_s1):
        res_s1.append(analyze_pair(primss1, rowss1[r_idx][0], rowss1[r_idx][1], lbl, g1, g2, ytv))

    all_res = [res_fig2] + res_s1
    for r in all_res:
        print("CAL:", json.dumps({"label": r["label"], **r["cal"]}))

    # Cross-check fig2(a) vs figs1 row 3 (both Q_{7/8, 3/8})
    max_q_diff = 0.0
    max_s_diff = 0.0
    for n in NORBS:
        for q1, q2 in zip(res_fig2["curves"][n]["Q"], res_s1[3]["curves"][n]["Q"]):
            max_q_diff = max(max_q_diff, abs(q1 - q2))
        for s1, s2 in zip(res_fig2["curves"][n]["sigma"], res_s1[3]["curves"][n]["sigma"]):
            if s1 is not None and s2 is not None:
                max_s_diff = max(max_s_diff, abs(s1 - s2))
    print(f"CROSSCHECK_FIG2_VS_FIGS1R3: max_Q_diff={max_q_diff:.6f}, max_sigma_diff={max_s_diff:.6f}")

    print("THETAS_RAD:", json.dumps([round(t, 6) for t in THETAS_EXACT]))
    for r in all_res:
        print(f"DATA_START {r['label']}")
        for n in NORBS:
            c = r["curves"][n]
            print(f"N={n}: Q={json.dumps(c['Q'])} S={json.dumps(c['sigma'])}")
        print(f"DATA_END {r['label']}")


if __name__ == "__main__":
    main()
```

