1. **概要**：分两步执行独立矢量取数与多模型重整化群拟合，待第 1 步返回提取数据后再作结论。
2. **最关键的细节**：
   - **整体方案**：第 1 步直接解析 fig2.pdf（原路径 `fig2.pdf`） 与 figs1.pdf（原路径 `figs1.pdf`） 矢量路径，利用坐标刻度与解析基准线（main.tex（原路径 `main.tex`） 式 (7) 幺正界 $\Delta_A=1/2$）精确标定并提取全部 $N_{\mathrm{orb}}\in\{7,\dots,193\}$、16 个 $\theta$ 点的 $(Q_{\gamma,\gamma'},\sigma_Q)$，同时与各图 (b) 的 `fit Norb >= 25` 曲线交叉校验。
   - **第 2 步拟合判据**：对图 2(a) 的 $Q_{7/8,3/8}$ 与图 S1 的四组比值 $(Q_{1,1/2},Q_{1,7/12},Q_{7/8,1/2},Q_{7/8,3/8})$ 分别独立执行：① 多窗口加权最小二乘 $\beta_{\bar g}^{\mathrm{fit}}$ 与成对差分 $\beta_{\bar g}^{\mathrm{fd}}$ 零点显著性检验；② 固定 $\theta$ 下 $\bar g(\ell)=a\ell^u$ 与 $\bar g_\infty+c\ell^{-\omega}$ 外推（检验 $\bar g_\infty>0$ 临界不动点与 $\bar g_\infty\to 0$ 自发破缺的 $\chi^2/\mathrm{dof}$ 及 AIC）；③ 慢流区二次型 $\beta_{\bar g}(\bar g)=\beta_{\max}-\kappa(\bar g-\bar g_0)^2$ 拟合（判别 $\beta_{\max}<0$ 复不动点行走与实零点穿越）。
3. **可能会出问题的细节**：
   - 图 S1 含 $\gamma=1$ 或 $\gamma'=1/2$ 的比值受高阶交替 Legendre 多项式短距修正影响更大，小尺寸与大尺寸窗口可能给出不同外推趋势。
   - 极小统计误差点若矢量线段长度趋近零，需由输出中的匹配计数确认并在第 2 步做加权/非加权稳健性对照。

请在当前目录只读运行以下 **第 1 步（矢量数据提取与标定校验）** Python 脚本（仅依赖标准库，若装有 `PyMuPDF` 则自动优先调用，不写任何文件），并将终端输出贴回：

```python
import json
import math
import re
import zlib
from pathlib import Path

PANELS_SPEC = [
    ("fig2.pdf", "fig2_a", (7 / 8, 3 / 8), [0.5, 0.9], [-0.4, -0.2, 0.0]),
    ("figs1.pdf", "figs1_r0_1_1_2", (1.0, 1 / 2), [0.5, 0.9], [-0.1, 0.1]),
    ("figs1.pdf", "figs1_r1_1_7_12", (1.0, 7 / 12), [0.6, 0.9], [-0.1, 0.1]),
    ("figs1.pdf", "figs1_r2_7_8_1_2", (7 / 8, 1 / 2), [0.5, 0.9], [-0.1, 0.1]),
    ("figs1.pdf", "figs1_r3_7_8_3_8", (7 / 8, 3 / 8), [0.4, 0.9], [-0.5, 0.1]),
]
NORBS = [7, 13, 25, 49, 69, 97, 137, 193]
THETAS = [k * math.pi / 32.0 for k in range(1, 16)] + [255.0 * math.pi / 512.0]


def to_rgb(col):
    if col is None:
        return None
    if len(col) == 1:
        return (float(col[0]), float(col[0]), float(col[0]))
    if len(col) == 3:
        return tuple(float(v) for v in col)
    if len(col) == 4:
        c, m, y, k = [float(v) for v in col]
        return ((1 - c) * (1 - k), (1 - m) * (1 - k), (1 - y) * (1 - k))
    return None


def extract_with_fitz(pdf_path: Path):
    import fitz

    doc = fitz.open(str(pdf_path))
    page = doc[0]
    pw, ph = float(page.rect.width), float(page.rect.height)
    prims = []
    for d in page.get_drawings():
        dashes = d.get("dashes")
        is_dashed = bool(dashes) and not str(dashes).strip().startswith("[]")
        stroke = to_rgb(d.get("color"))
        fill = to_rgb(d.get("fill"))
        lw = float(d.get("width") or 0.0)
        subpaths, closed_flags, curved_flags = [], [], []
        cur = []
        cur_curved = False
        for item in d.get("items", []):
            op = item[0]
            if op == "re":
                if cur:
                    subpaths.append(cur)
                    closed_flags.append(bool(d.get("closePath")))
                    curved_flags.append(cur_curved)
                    cur, cur_curved = [], False
                r = item[1]
                x0, y0, x1, y1 = r.x0, ph - r.y1, r.x1, ph - r.y0
                subpaths.append([(x0, y0), (x1, y0), (x1, y1), (x0, y1), (x0, y0)])
                closed_flags.append(True)
                curved_flags.append(False)
            elif op in ("l", "c"):
                p_start = (float(item[1].x), ph - float(item[1].y))
                p_end = (float(item[-1].x), ph - float(item[-1].y))
                if not cur or math.hypot(p_start[0] - cur[-1][0], p_start[1] - cur[-1][1]) > 1e-3:
                    if cur:
                        subpaths.append(cur)
                        closed_flags.append(bool(d.get("closePath")))
                        curved_flags.append(cur_curved)
                    cur = [p_start, p_end]
                    cur_curved = (op == "c")
                else:
                    cur.append(p_end)
                    if op == "c":
                        cur_curved = True
        if cur:
            is_cl = bool(d.get("closePath")) or (
                len(cur) >= 4 and math.hypot(cur[0][0] - cur[-1][0], cur[0][1] - cur[-1][1]) < 1e-3
            )
            subpaths.append(cur)
            closed_flags.append(is_cl)
            curved_flags.append(cur_curved)
        for sp, cl, cv in zip(subpaths, closed_flags, curved_flags):
            prims.append({
                "pts": sp, "closed": cl, "curved": cv,
                "stroke": stroke, "fill": fill, "width": lw, "dashed": is_dashed,
            })
    return pw, ph, prims, "fitz"


def tokenize_pdf(data: bytes):
    tokens = []
    i, n = 0, len(data)
    ws = b" \t\r\n\x0c\x00"
    delims = b" \t\r\n\x0c\x00<>[]()/%"
    while i < n:
        c = data[i : i + 1]
        if c in ws:
            i += 1
        elif c == b"%":
            while i < n and data[i : i + 1] not in (b"\r", b"\n"):
                i += 1
        elif c == b"(":
            depth, start = 1, i
            i += 1
            while i < n and depth > 0:
                ch = data[i : i + 1]
                if ch == b"\\":
                    i += 2
                    continue
                if ch == b"(":
                    depth += 1
                elif ch == b")":
                    depth -= 1
                i += 1
            tokens.append(("STR", data[start:i]))
        elif data[i : i + 2] == b"<<":
            tokens.append(("DICT_START", b"<<"))
            i += 2
        elif data[i : i + 2] == b">>":
            tokens.append(("DICT_END", b">>"))
            i += 2
        elif c == b"<":
            start = i
            i += 1
            while i < n and data[i : i + 1] != b">":
                i += 1
            i += 1
            tokens.append(("HEX", data[start:i]))
        elif c == b"[":
            tokens.append(("ARR_START", b"["))
            i += 1
        elif c == b"]":
            tokens.append(("ARR_END", b"]"))
            i += 1
        elif c == b"/":
            start = i
            i += 1
            while i < n and data[i : i + 1] not in delims:
                i += 1
            tokens.append(("NAME", data[start:i].decode("latin1")))
        else:
            start = i
            while i < n and data[i : i + 1] not in delims:
                i += 1
            tokens.append(("ATOM", data[start:i].decode("latin1")))
    return tokens


def parse_pdf_val(tokens, idx=0):
    kind, val = tokens[idx]
    if kind == "DICT_START":
        idx += 1
        out = {}
        while idx < len(tokens) and tokens[idx][0] != "DICT_END":
            k, idx = parse_pdf_val(tokens, idx)
            v, idx = parse_pdf_val(tokens, idx)
            out[k] = v
        return out, idx + 1
    if kind == "ARR_START":
        idx += 1
        out = []
        while idx < len(tokens) and tokens[idx][0] != "ARR_END":
            v, idx = parse_pdf_val(tokens, idx)
            out.append(v)
        return out, idx + 1
    if kind == "ATOM":
        if (
            idx + 2 < len(tokens)
            and tokens[idx + 2] == ("ATOM", "R")
            and val.isdigit()
            and tokens[idx + 1][0] == "ATOM"
            and tokens[idx + 1][1].isdigit()
        ):
            return ("REF", int(val), int(tokens[idx + 1][1])), idx + 3
        if val and (val[0].isdigit() or val[0] in "+-."):
            try:
                return int(val), idx + 1
            except ValueError:
                try:
                    return float(val), idx + 1
                except ValueError:
                    pass
        return val, idx + 1
    return val, idx + 1


def extract_pure_python(pdf_path: Path):
    raw = pdf_path.read_bytes()
    objs = {}
    obj_re = re.compile(rb"(?:^|[\r\n\t ])(\d+)\s+(\d+)\s+obj\b")
    stream_re = re.compile(rb"(?<![A-Za-z])stream(\r\n|\n|\r)")
    pos = 0
    while True:
        m = obj_re.search(raw, pos)
        if not m:
            break
        onum, gnum = int(m.group(1)), int(m.group(2))
        bstart = m.end()
        pe = raw.find(b"endobj", bstart)
        ms = stream_re.search(raw, bstart, pe if pe != -1 else len(raw))
        if ms:
            d_bytes = raw[bstart : ms.start()]
            s_start = ms.end()
            s_end = raw.find(b"endstream", s_start)
            s_bytes = raw[s_start:s_end]
            pe = raw.find(b"endobj", s_end + 9)
            toks = tokenize_pdf(d_bytes)
            d_val = parse_pdf_val(toks, 0)[0] if toks else {}
            objs[(onum, gnum)] = (d_val, s_bytes)
        else:
            toks = tokenize_pdf(raw[bstart:pe])
            val = parse_pdf_val(toks, 0)[0] if toks else None
            objs[(onum, gnum)] = (val, None)
        pos = (pe + 6) if pe != -1 else len(raw)

    def deref(v):
        while isinstance(v, tuple) and len(v) == 3 and v[0] == "REF":
            v = objs.get((v[1], v[2]), (None, None))[0]
        return v

    def decode_stream(d_val, s_bytes):
        if s_bytes is None:
            return b""
        flt = deref(d_val.get("/Filter")) if isinstance(d_val, dict) else None
        flts = flt if isinstance(flt, list) else ([flt] if flt else [])
        data = s_bytes
        for f in flts:
            if f in ("/FlateDecode", "/Fl"):
                try:
                    data = zlib.decompressobj().decompress(data)
                except Exception:
                    data = zlib.decompress(data.strip(b"\r\n"))
        return data

    for (onum, gnum), (d_val, s_bytes) in list(objs.items()):
        if isinstance(d_val, dict) and deref(d_val.get("/Type")) == "/ObjStm":
            dec = decode_stream(d_val, s_bytes)
            cnt = int(deref(d_val.get("/N")))
            first = int(deref(d_val.get("/First")))
            hdr_toks = dec[:first].split()
            offs = [(int(hdr_toks[2 * k]), int(hdr_toks[2 * k + 1]) + first) for k in range(cnt)]
            for k, (sub_num, off0) in enumerate(offs):
                off1 = offs[k + 1][1] if k + 1 < cnt else len(dec)
                toks = tokenize_pdf(dec[off0:off1])
                if toks and (sub_num, 0) not in objs:
                    objs[(sub_num, 0)] = (parse_pdf_val(toks, 0)[0], None)

    page_dict = None
    for (d_val, _) in objs.values():
        if isinstance(d_val, dict) and deref(d_val.get("/Type")) == "/Page":
            page_dict = d_val
            break

    def get_inherited(pd, key):
        cur = pd
        seen = set()
        while isinstance(cur, dict) and id(cur) not in seen:
            seen.add(id(cur))
            if key in cur:
                return deref(cur[key])
            cur = deref(cur.get("/Parent"))
        return None

    mbox = get_inherited(page_dict, "/CropBox") or get_inherited(page_dict, "/MediaBox")
    x0_m, y0_m, x1_m, y1_m = [float(deref(v)) for v in mbox]
    pw, ph = x1_m - x0_m, y1_m - y0_m
    res = get_inherited(page_dict, "/Resources") or {}
    xobjs = deref(res.get("/XObject", {})) or {}

    contents_ref = page_dict.get("/Contents")
    c_list = deref(contents_ref)
    if not isinstance(c_list, list):
        c_list = [contents_ref]
    stream_parts = []
    for ref in c_list:
        if isinstance(ref, tuple) and ref[0] == "REF":
            dv, sb = objs[(ref[1], ref[2])]
            stream_parts.append(decode_stream(dv, sb))
    main_stream = b"\n".join(stream_parts)

    def mat_mul(m1, m2):
        a1, b1, c1, d1, e1, f1 = m1
        a2, b2, c2, d2, e2, f2 = m2
        return [
            a1 * a2 + b1 * c2, a1 * b2 + b1 * d2,
            c1 * a2 + d1 * c2, c1 * b2 + d1 * d2,
            e1 * a2 + f1 * c2 + e2, e1 * b2 + f1 * d2 + f2,
        ]

    def apply_ctm(m, x, y):
        return (m[0] * x + m[2] * y + m[4] - x0_m, m[1] * x + m[3] * y + m[5] - y0_m)

    prims = []

    def run_stream(s_bytes, state, cur_xobjs, depth=0):
        if depth > 8:
            return
        toks = tokenize_pdf(s_bytes)
        stack, state_stack = [], []
        subpaths = []
        in_text = False
        i = 0
        while i < len(toks):
            kind, val = toks[i]
            i += 1
            if kind == "ATOM" and val == "BT":
                in_text = True
                stack.clear()
                continue
            if kind == "ATOM" and val == "ET":
                in_text = False
                stack.clear()
                continue
            if in_text:
                continue
            if kind == "ARR_START":
                arr = []
                while i < len(toks) and toks[i][0] != "ARR_END":
                    tk, tv = toks[i]
                    if tk == "ATOM" and tv and (tv[0].isdigit() or tv[0] in "+-."):
                        try:
                            arr.append(float(tv))
                        except ValueError:
                            arr.append(tv)
                    else:
                        arr.append(tv)
                    i += 1
                i += 1
                stack.append(arr)
                continue
            if kind in ("NAME", "STR", "HEX"):
                stack.append(val)
                continue
            if kind == "ATOM" and val and (val[0].isdigit() or val[0] in "+-."):
                try:
                    stack.append(float(val))
                    continue
                except ValueError:
                    pass

            op = val
            nums = [x for x in stack if isinstance(x, (int, float))]
            if op == "q":
                state_stack.append(dict(state, ctm=list(state["ctm"])))
            elif op == "Q" and state_stack:
                state = state_stack.pop()
            elif op == "cm" and len(nums) >= 6:
                state["ctm"] = mat_mul(nums[-6:], state["ctm"])
            elif op == "w" and nums:
                state["lw"] = float(nums[-1])
            elif op == "d" and stack:
                arr = next((x for x in stack if isinstance(x, list)), [])
                state["dashed"] = len(arr) > 0 and any(isinstance(v, (int, float)) and v > 0 for v in arr)
            elif op in ("RG", "G", "K", "SC", "SCN"):
                state["stroke"] = to_rgb(nums) if nums else state["stroke"]
            elif op in ("rg", "g", "k", "sc", "scn"):
                state["fill"] = to_rgb(nums) if nums else state["fill"]
            elif op == "m" and len(nums) >= 2:
                subpaths.append({"pts": [apply_ctm(state["ctm"], nums[-2], nums[-1])], "closed": False, "curved": False})
            elif op == "l" and len(nums) >= 2 and subpaths:
                subpaths[-1]["pts"].append(apply_ctm(state["ctm"], nums[-2], nums[-1]))
            elif op in ("c", "v", "y") and len(nums) >= 2 and subpaths:
                subpaths[-1]["pts"].append(apply_ctm(state["ctm"], nums[-2], nums[-1]))
                subpaths[-1]["curved"] = True
            elif op == "h" and subpaths:
                sp = subpaths[-1]
                if len(sp["pts"]) >= 2 and math.hypot(sp["pts"][0][0] - sp["pts"][-1][0], sp["pts"][0][1] - sp["pts"][-1][1]) > 1e-4:
                    sp["pts"].append(sp["pts"][0])
                sp["closed"] = True
            elif op == "re" and len(nums) >= 4:
                rx, ry, rw, rh = nums[-4:]
                c = state["ctm"]
                p0, p1 = apply_ctm(c, rx, ry), apply_ctm(c, rx + rw, ry)
                p2, p3 = apply_ctm(c, rx + rw, ry + rh), apply_ctm(c, rx, ry + rh)
                subpaths.append({"pts": [p0, p1, p2, p3, p0], "closed": True, "curved": False})
            elif op in ("S", "s", "f", "F", "f*", "B", "B*", "b", "b*"):
                do_close = op in ("s", "b", "b*")
                do_stroke = op in ("S", "s", "B", "B*", "b", "b*")
                do_fill = op in ("f", "F", "f*", "B", "B*", "b", "b*")
                scale = math.sqrt(abs(state["ctm"][0] * state["ctm"][3] - state["ctm"][1] * state["ctm"][2])) or 1.0
                for sp in subpaths:
                    cl = sp["closed"] or do_close or (
                        len(sp["pts"]) >= 4 and math.hypot(sp["pts"][0][0] - sp["pts"][-1][0], sp["pts"][0][1] - sp["pts"][-1][1]) < 1e-3
                    )
                    prims.append({
                        "pts": sp["pts"], "closed": cl, "curved": sp["curved"],
                        "stroke": state["stroke"] if do_stroke else None,
                        "fill": state["fill"] if do_fill else None,
                        "width": state["lw"] * scale, "dashed": state["dashed"],
                    })
                subpaths = []
            elif op == "n":
                subpaths = []
            elif op == "Do" and stack:
                xname = next((x for x in reversed(stack) if isinstance(x, str) and x.startswith("/")), None)
                xref = cur_xobjs.get(xname) if xname else None
                if isinstance(xref, tuple) and xref[0] == "REF":
                    xd, xs = objs.get((xref[1], xref[2]), ({}, None))
                    if isinstance(xd, dict) and deref(xd.get("/Subtype")) == "/Form":
                        sub_state = dict(state, ctm=list(state["ctm"]))
                        xmat = deref(xd.get("/Matrix"))
                        if isinstance(xmat, list) and len(xmat) == 6:
                            sub_state["ctm"] = mat_mul([float(deref(v)) for v in xmat], sub_state["ctm"])
                        xres = deref(xd.get("/Resources")) or {}
                        merged_xo = dict(cur_xobjs)
                        merged_xo.update(deref(xres.get("/XObject", {})) or {})
                        run_stream(decode_stream(xd, xs), sub_state, merged_xo, depth + 1)
            stack.clear()

    init_state = {"ctm": [1.0, 0.0, 0.0, 1.0, 0.0, 0.0], "stroke": (0.0, 0.0, 0.0), "fill": (0.0, 0.0, 0.0), "lw": 1.0, "dashed": False}
    run_stream(main_stream, init_state, xobjs, 0)
    return pw, ph, prims, "pure_python"


def load_pdf_prims(pdf_path: Path):
    try:
        return extract_with_fitz(pdf_path)
    except Exception:
        return extract_pure_python(pdf_path)


def dedup_pts(pts, tol=1e-4):
    out = [pts[0]]
    for p in pts[1:]:
        if math.hypot(p[0] - out[-1][0], p[1] - out[-1][1]) > tol:
            out.append(p)
    return out


def find_axes_boxes(pw, ph, prims):
    cand = []
    h_segs, v_segs = [], []
    for pr in prims:
        pts = dedup_pts(pr["pts"])
        if len(pts) < 2:
            continue
        xs, ys = [p[0] for p in pts], [p[1] for p in pts]
        x0, x1, y0, y1 = min(xs), max(xs), min(ys), max(ys)
        w, h = x1 - x0, y1 - y0
        if pr["closed"] and not pr["curved"] and 4 <= len(pts) <= 6:
            if 0.12 * pw < w < 0.85 * pw and 0.08 * ph < h < 0.85 * ph:
                is_black_stroke = pr["stroke"] is not None and max(pr["stroke"]) < 0.15
                cand.append((x0, y0, x1, y1, 2 if is_black_stroke else 1))
        if len(pts) == 2 and not pr["curved"] and pr["stroke"] is not None and max(pr["stroke"]) < 0.15 and not pr["dashed"]:
            if abs(pts[0][1] - pts[1][1]) < 0.05 and 0.12 * pw < w < 0.85 * pw:
                h_segs.append((x0, x1, 0.5 * (pts[0][1] + pts[1][1])))
            elif abs(pts[0][0] - pts[1][0]) < 0.05 and 0.08 * ph < h < 0.85 * ph:
                v_segs.append((y0, y1, 0.5 * (pts[0][0] + pts[1][0])))

    for i in range(len(h_segs)):
        for j in range(i + 1, len(h_segs)):
            xa0, xa1, ya = h_segs[i]
            xb0, xb1, yb = h_segs[j]
            if abs(xa0 - xb0) < 0.5 and abs(xa1 - xb1) < 0.5 and abs(ya - yb) > 0.08 * ph:
                yb0, yb1 = min(ya, yb), max(ya, yb)
                has_l = any(abs(xv - xa0) < 0.5 and abs(yv0 - yb0) < 0.5 and abs(yv1 - yb1) < 0.5 for yv0, yv1, xv in v_segs)
                has_r = any(abs(xv - xa1) < 0.5 and abs(yv0 - yb0) < 0.5 and abs(yv1 - yb1) < 0.5 for yv0, yv1, xv in v_segs)
                if has_l and has_r:
                    cand.append((0.5 * (xa0 + xb0), yb0, 0.5 * (xa1 + xb1), yb1, 3))

    cand.sort(key=lambda b: -b[4])
    boxes = []
    for x0, y0, x1, y1, _ in cand:
        if not any(max(abs(x0 - bx0), abs(y0 - by0), abs(x1 - bx1), abs(y1 - by1)) < 1.5 for bx0, by0, bx1, by1 in boxes):
            boxes.append((x0, y0, x1, y1))

    rows = []
    for b in sorted(boxes, key=lambda t: -t[1]):
        if not rows or abs(b[1] - rows[-1][0][1]) > 10.0:
            rows.append([b])
        else:
            rows[-1].append(b)
    for r in rows:
        r.sort(key=lambda t: t[0])
    return rows


def color_dist(c1, c2):
    if c1 is None or c2 is None:
        return 9.0
    return max(abs(a - b) for a, b in zip(c1, c2))


def wls_beta_fit(q_by_norb, dq_by_norb, k_idx, min_norb=25):
    xs, ys, ws = [], [], []
    norb_sub = [n for n in NORBS if n >= min_norb]
    for n in norb_sub:
        g = 1.0 - q_by_norb[n][k_idx]
        dg = dq_by_norb[n][k_idx]
        if g <= 0 or dg is None or dg <= 0:
            return None
        xs.append(0.5 * math.log(n))
        ys.append(math.log(g))
        ws.append((g / dg) ** 2)
    W = sum(ws)
    xb = sum(w * x for w, x in zip(ws, xs)) / W
    yb = sum(w * y for w, y in zip(ws, ys)) / W
    sxx = sum(w * (x - xb) ** 2 for w, x in zip(ws, xs))
    sxy = sum(w * (x - xb) * (y - yb) for w, x, y in zip(ws, xs, ys))
    u = sxy / sxx
    du = 1.0 / math.sqrt(sxx)
    g_av = 0.5 * ((1.0 - q_by_norb[norb_sub[0]][k_idx]) + (1.0 - q_by_norb[norb_sub[-1]][k_idx]))
    return round(g_av, 5), round(u * g_av, 5), round(du * g_av, 5)


def analyze_panel_pair(box_a, box_b, prims, gamma_pair, yticks_a, yticks_b):
    X0, Y0, X1, Y1 = box_a
    W, H = X1 - X0, Y1 - Y0
    g1, g2 = gamma_pair
    r_ratio = math.sin(g2 * math.pi / 2.0) / math.sin(g1 * math.pi / 2.0)
    q_unit = r_ratio
    q_mc = r_ratio ** (2 * 0.614)
    q_dqcp = r_ratio ** (2 * 0.79)

    h_groups = {}
    y_tick_cands = []
    curves = []
    v_segs = []

    for pr in prims:
        pts = dedup_pts(pr["pts"])
        if len(pts) < 2:
            continue
        xs, ys = [p[0] for p in pts], [p[1] for p in pts]
        px0, px1, py0, py1 = min(xs), max(xs), min(ys), max(ys)
        if px1 < X0 - 3 or px0 > X1 + 3 or py1 < Y0 - 3 or py0 > Y1 + 3:
            continue

        if len(pts) == 2 and not pr["curved"]:
            if abs(pts[0][1] - pts[1][1]) < 0.04 and Y0 + 0.4 < pts[0][1] < Y1 - 0.4:
                yv = 0.5 * (pts[0][1] + pts[1][1])
                cx0, cx1 = max(X0, px0), min(X1, px1)
                if cx1 > cx0:
                    key = round(yv * 4) / 4.0
                    h_groups.setdefault(key, []).append((cx0, cx1, yv, pr["stroke"]))
                seg_len = px1 - px0
                if (
                    not pr["dashed"]
                    and pr["stroke"] is not None
                    and max(pr["stroke"]) < 0.15
                    and 0.8 <= seg_len <= 12.0
                    and px0 <= X0 + 0.4
                    and px1 >= X0 - 0.4
                ):
                    y_tick_cands.append(yv)
            elif abs(pts[0][0] - pts[1][0]) < 0.04:
                xv = 0.5 * (pts[0][0] + pts[1][0])
                vlen = py1 - py0
                if X0 - 0.5 <= xv <= X1 + 0.5 and 0.0 < vlen < 0.92 * H:
                    v_segs.append((xv, py0, py1, pr["stroke"]))

        if (
            not pr["closed"]
            and not pr["curved"]
            and 12 <= len(pts) <= 20
            and (px1 - px0) > 0.65 * W
            and all(pts[i + 1][0] > pts[i][0] + 0.1 for i in range(len(pts) - 1))
        ):
            curves.append((pts, pr["stroke"], pr["width"]))

    ref_lines = []
    for segs in h_groups.values():
        ivs = sorted((a, b) for a, b, _, _ in segs)
        merged = [list(ivs[0])]
        for a, b in ivs[1:]:
            if a <= merged[-1][1] + 8.0:
                merged[-1][1] = max(merged[-1][1], b)
            else:
                merged.append([a, b])
        span = sum(b - a for a, b in merged)
        if span > 0.55 * W:
            y_mean = sum(s[2] for s in segs) / len(segs)
            ref_lines.append((y_mean, segs[0][3]))
    ref_lines.sort(key=lambda t: -t[0])

    yt_dedup = []
    for yv in sorted(y_tick_cands):
        if any(abs(yv - rl[0]) < 0.25 for rl in ref_lines):
            continue
        if not yt_dedup or abs(yv - yt_dedup[-1]) > 0.3:
            yt_dedup.append(yv)

    if len(yt_dedup) == 2:
        ay = (yticks_a[1] - yticks_a[0]) / (yt_dedup[1] - yt_dedup[0])
        by = yticks_a[0] - ay * yt_dedup[0]
        cal_mode = "yticks"
    else:
        ys_r = [ref_lines[0][0], ref_lines[1][0], ref_lines[2][0]]
        qs_r = [q_unit, q_mc, q_dqcp]
        ym, qm = sum(ys_r) / 3.0, sum(qs_r) / 3.0
        ay = sum((y - ym) * (q - qm) for y, q in zip(ys_r, qs_r)) / sum((y - ym) ** 2 for y in ys_r)
        by = qm - ay * ym
        cal_mode = "ref_lines_fallback"

    ref_check = []
    for y_rl, col_rl in ref_lines:
        q_meas = ay * y_rl + by
        da_meas = 0.5 * math.log(q_meas) / math.log(r_ratio) if q_meas > 0 else None
        ref_check.append((round(q_meas, 6), round(da_meas, 5) if da_meas else None))

    curves.sort(key=lambda c: c[0][3][1])
    q_data, dq_data = {}, {}
    eb_matched = 0
    spacing_ratio = None
    if curves and len(curves[0][0]) == 16:
        p0 = curves[0][0]
        spacing_ratio = round((p0[15][0] - p0[14][0]) / (p0[1][0] - p0[0][0]), 6)

    for idx, (pts, col, _) in enumerate(curves):
        norb = NORBS[idx] if idx < len(NORBS) else f"curve_{idx}"
        qs, dqs = [], []
        for xv, yv in pts:
            qv = ay * yv + by
            qs.append(round(qv, 6))
            best = None
            for xs_e, ylo, yhi, col_e in v_segs:
                if abs(xs_e - xv) < 0.15 and color_dist(col_e, col) < 0.08:
                    if abs(0.5 * (ylo + yhi) - yv) < 0.15:
                        dy = 0.5 * (yhi - ylo)
                        best = dy if best is None else max(best, dy)
                    elif abs(ylo - yv) < 0.12 or abs(yhi - yv) < 0.12:
                        dy = yhi - ylo
                        best = dy if best is None else max(best, dy)
            if best is not None:
                eb_matched += 1
                dqs.append(round(abs(ay) * best, 6))
            else:
                dqs.append(None)
        q_data[norb] = qs
        dq_data[norb] = dqs

    # Panel (b) extraction of plotted `fit Norb >= 25` for cross-validation
    Xb0, Yb0, Xb1, Yb1 = box_b
    Wb, Hb = Xb1 - Xb0, Yb1 - Yb0
    y_zero_b, x_unit_b = None, None
    yt_b_cands, xt_b_cands = [], []
    fit_curve_b = None
    for pr in prims:
        pts = dedup_pts(pr["pts"])
        if len(pts) < 2:
            continue
        xs, ys = [p[0] for p in pts], [p[1] for p in pts]
        px0, px1, py0, py1 = min(xs), max(xs), min(ys), max(ys)
        if px1 < Xb0 - 3 or px0 > Xb1 + 3 or py1 < Yb0 - 3 or py0 > Yb1 + 3:
            continue
        if len(pts) == 2 and not pr["curved"]:
            if abs(pts[0][1] - pts[1][1]) < 0.04 and Yb0 + 0.4 < pts[0][1] < Yb1 - 0.4:
                yv = 0.5 * (pts[0][1] + pts[1][1])
                if (min(Xb1, px1) - max(Xb0, px0)) > 0.7 * Wb and not pr["dashed"]:
                    y_zero_b = yv
                elif (
                    not pr["dashed"]
                    and pr["stroke"] is not None
                    and max(pr["stroke"]) < 0.15
                    and 0.8 <= (px1 - px0) <= 12.0
                    and px0 <= Xb0 + 0.4
                    and px1 >= Xb0 - 0.4
                ):
                    yt_b_cands.append(yv)
            elif abs(pts[0][0] - pts[1][0]) < 0.04 and Xb0 + 0.4 < pts[0][0] < Xb1 - 0.4:
                xv = 0.5 * (pts[0][0] + pts[1][0])
                if (min(Yb1, py1) - max(Yb0, py0)) > 0.7 * Hb and pr["dashed"]:
                    x_unit_b = xv
                elif (
                    not pr["dashed"]
                    and pr["stroke"] is not None
                    and max(pr["stroke"]) < 0.15
                    and 0.8 <= (py1 - py0) <= 12.0
                    and py0 <= Yb0 + 0.4
                    and py1 >= Yb0 - 0.4
                ):
                    xt_b_cands.append(xv)
        if (
            not pr["closed"]
            and not pr["curved"]
            and 14 <= len(pts) <= 18
            and pr["stroke"] is not None
            and max(pr["stroke"]) < 0.1
            and pr["width"] >= 1.1
        ):
            if fit_curve_b is None or pr["width"] > fit_curve_b[1]:
                fit_curve_b = (pts, pr["width"])

    beta_b_compare = []
    if y_zero_b is not None and x_unit_b is not None and fit_curve_b is not None:
        yt_b = []
        for yv in sorted(yt_b_cands):
            if not yt_b or abs(yv - yt_b[-1]) > 0.3:
                yt_b.append(yv)
        if y_zero_b and all(abs(y_zero_b - v) > 0.3 for v in yt_b) and 0.0 in yticks_b:
            yt_b = sorted(yt_b + [y_zero_b])
        ay_b = (yticks_b[-1] - yticks_b[0]) / (yt_b[-1] - yt_b[0]) if len(yt_b) >= 2 else None
        x_zero_b = min(xt_b_cands) if (xt_b_cands and min(xt_b_cands) - Xb0 < 0.15 * Wb) else Xb0
        ax_b = (1.0 - q_unit) / (x_unit_b - x_zero_b)
        b_pts = sorted(fit_curve_b[0], key=lambda p: p[0])
        if ay_b is not None and len(b_pts) == 16 and len(curves) == 8:
            for k in range(16):
                g_plotted = round(ax_b * (b_pts[k][0] - x_zero_b), 5)
                beta_plotted = round(ay_b * (b_pts[k][1] - y_zero_b), 5)
                recomp = wls_beta_fit(q_data, dq_data, k, min_norb=25)
                beta_b_compare.append({"k": k, "plotted": [g_plotted, beta_plotted], "recomp": recomp})

    return {
        "cal_mode": cal_mode,
        "q_unit_exact": round(q_unit, 6),
        "ref_lines_Q_and_DeltaA": ref_check,
        "x_last_step_ratio_expect_0.9375": spacing_ratio,
        "n_curves": len(curves),
        "curve_lens": [len(c[0]) for c in curves],
        "errorbars_matched_of_128": eb_matched,
        "Q": q_data,
        "dQ": dq_data,
        "panel_b_fit25_check_sample": beta_b_compare[::3] + (beta_b_compare[-1:] if beta_b_compare else []),
    }


def main():
    base = Path.cwd()
    cache = {}
    for fname in ("fig2.pdf", "figs1.pdf"):
        pw, ph, prims, backend = load_pdf_prims(base / fname)
        rows = find_axes_boxes(pw, ph, prims)
        cache[fname] = (pw, ph, prims, backend, rows)
        print(f"=== {fname} | backend={backend} | size=({pw:.1f},{ph:.1f}) | prims={len(prims)} | panel_grid={[len(r) for r in rows]} ===")

    results = {}
    row_map = {
        "fig2_a": ("fig2.pdf", 0),
        "figs1_r0_1_1_2": ("figs1.pdf", 0),
        "figs1_r1_1_7_12": ("figs1.pdf", 1),
        "figs1_r2_7_8_1_2": ("figs1.pdf", 2),
        "figs1_r3_7_8_3_8": ("figs1.pdf", 3),
    }
    for _, key, gpair, yta, ytb in PANELS_SPEC:
        fname, ridx = row_map[key]
        _, _, prims, _, rows = cache[fname]
        res = analyze_panel_pair(rows[ridx][0], rows[ridx][1], prims, gpair, yta, ytb)
        results[key] = res
        print(
            f"\n[{key}] cal={res['cal_mode']} q_unit_exact={res['q_unit_exact']} "
            f"refs={res['ref_lines_Q_and_DeltaA']} x_ratio={res['x_last_step_ratio_expect_0.9375']} "
            f"curves={res['n_curves']}{res['curve_lens']} eb={res['errorbars_matched_of_128']}/128"
        )
        print("  panel_b_check:", res["panel_b_fit25_check_sample"])
        for n in NORBS:
            if n in res["Q"]:
                pairs = [
                    f"{q:.5f}+-{dq:.5f}" if dq is not None else f"{q:.5f}+-NA"
                    for q, dq in zip(res["Q"][n], res["dQ"][n])
                ]
                print(f"  N={n:>3d}: " + " ".join(pairs))


if __name__ == "__main__":
    main()
```

