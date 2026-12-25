"""Compare plotted Q_{7/8,3/8} values in arXiv:2612.27410v1. Run with python -B."""
import csv
import hashlib
import json
from pathlib import Path

import pdfplumber

OUT = Path(__file__).resolve().parent
RAW = OUT.parent / "A"
PAPER = RAW / "2612.27410v1.pdf"
SOURCES = [RAW / name for name in ("fig2.pdf", "figs1.pdf")]
SIZES = (7, 13, 25, 49, 69, 97, 137, 193)
# Six decimals in path coordinates (pt), and >78 pt per unit Q.
# 5e-8 allows for rounding both the data and the ticks in both panels.
TOL = 5e-8


def center(obj, axis):
    return (obj[axis + "0"] + obj[axis + "1"]) / 2


def read_panel(page, rect_index, q_low):
    # Rectangles identified from the two rendered figures. Use upward PDF y.
    box = page.rects[rect_index]
    x0, x1 = box["x0"], box["x1"]
    lo, hi = sorted(line["y0"] for line in page.lines
                    if line["x0"] == x0 and line["height"] == 0
                    and 3 < line["width"] < 4 and line["stroking_color"] == 0
                    and box["y0"] <= line["y0"] < box["y1"])
    scale = (0.9 - q_low) / (hi - lo)
    legend = [c for c in page.curves if 0.35 < c["linewidth"] < 0.45 and
              x0 < c["x0"] < x1 and len(c["pts"]) == 10]
    assert len(legend) == 8
    colors = {}
    for n, c in zip(SIZES, sorted(legend, key=lambda v: (v["x0"], -v["y0"]))):
        # Read the legend digits to the right of each colored dot.
        digits = sorted((z["x0"], z["text"]) for z in page.chars
                        if z["text"].isdigit() and 4 < z["x0"] - center(c, "x") < 20
                        and z["y0"] < center(c, "y") < z["y1"])
        assert "".join(d for _, d in digits) == str(n), (n, digits)
        colors[c["non_stroking_color"]] = n
    series = [c for c in page.curves if len(c["pts"]) == 16
              and c["stroking_color"] in colors and x0 < c["x0"] < x1
              and box["y0"] < c["y0"] < box["y1"]]
    assert len(series) == 8
    dots = [c for c in page.curves if c["linewidth"] == 0 and len(c["pts"]) == 10
            and x0 < center(c, "x") < x1 and box["y0"] < center(c, "y") < box["y1"]]
    assert len(dots) == 128
    values = {}
    for path in series:
        color = path["stroking_color"]
        for j, (x, top) in enumerate(path["pts"], start=1):
            y = page.height - top
            dot, = [c for c in dots if abs(center(c, "x") - x) < 1e-6
                    and abs(center(c, "y") - y) < 1e-6]
            bar, = [line for line in page.lines if line["x0"] == x == line["x1"]
                    and line["stroking_color"] == color and line["y0"] <= y <= line["y1"]]
            assert abs(center(bar, "y") - center(dot, "y")) < 1e-6
            t = (x - x0) / (2 * (x1 - x0))
            expected = j / 32 if j < 16 else 255 / 512
            assert abs(t - expected) < TOL
            q = q_low + (y - lo) * scale
            halfbar = bar["height"] * scale / 2
            values[colors[color], j] = (t, q, halfbar)
    assert len(values) == 128
    return values, dict(x_zero=x0, x_pi_over_2=x1, y_low=lo, q_low=q_low, y_high=hi, q_high=0.9)


def main():
    panels = []
    summary = {"pdfplumber": pdfplumber.__version__, "tolerance": TOL,
               "sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                          for p in [PAPER, *SOURCES]}}
    with pdfplumber.open(PAPER) as article:
        for path, page, rect, q_low in zip(SOURCES, [3, 13], [1, 56], [0.5, 0.4]):
            with pdfplumber.open(path) as source:
                plotted, ticks = read_panel(source.pages[0], rect, q_low)
            embedded, _ = read_panel(article.pages[page - 1], rect, q_low)
            deviation = max(abs(a-b) for k in plotted for a,b in zip(plotted[k], embedded[k]))
            assert deviation < 1e-12
            summary[path.name] = dict(page=page, ticks=ticks, max_embedded_delta=deviation)
            panels.append(plotted)
    with pdfplumber.open(SOURCES[1]) as source, pdfplumber.open(PAPER) as article:
        checks=[panels[0]]
        for r,l in [(1,0.5),(20,0.6),(38,0.5),(56,0.4)]:
            v,ticks=read_panel(source.pages[0],r,l)
            embedded,_=read_panel(article.pages[12],r,l)
            assert max(abs(a-b) for k in v for a,b in zip(v[k],embedded[k]))<1e-12
            checks.append(v)
    with (OUT/'vector_check.csv').open('w',encoding='utf-8',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['row','N','angle_index_1_to_16','theta_pi','Q_raw','err_raw'])
        for row, vals in enumerate(checks):
            writer.writerows((row,n,k,*vals[n,k]) for n,k in sorted(vals))
    a, b = panels
    rows = []
    for n, j in sorted(a):
        v, w = a[n,j], b[n,j]
        delta = [x-y for x,y in zip(v,w)]
        rows.append(dict(Norb=n, index=j, theta_pi_fig2=v[0], theta_pi_S1=w[0],
                         Q_fig2=v[1], halfbar_fig2=v[2], Q_S1=w[1], halfbar_S1=w[2],
                         dtheta_pi=delta[0], dQ=delta[1], dhalfbar=delta[2],
                         match=max(map(abs,delta)) < TOL))
    summary["n_pairs"] = len(rows)
    summary["mismatches"] = [r for r in rows if not r["match"]]
    summary["max_abs_delta_matching_pairs"] = {
        key: max(abs(r[key]) for r in rows if r["match"])
        for key in ["dtheta_pi", "dQ", "dhalfbar"]}
    with (OUT / "panel_pairs.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    result = json.dumps(summary, indent=2)
    (OUT / "panel_summary.json").write_text(result + "\n", encoding="utf-8")
    print(result)


if __name__ == "__main__":
    main()


