"""verify_render.py — standalone, read-only post-publication audit.
Run with python -I -B. Assumes verify_final.py passed for the committed receipt.
Source-only draft. No execution or physical data inspection during review.
"""
import contextlib, hashlib, io, json, os, subprocess, sys, zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
KEY = "experiments/so3_deep/study/final1.json"
ZIP = "S-scaling-2.1.0.zip"


def read(rel):
    p = ROOT / rel
    assert p.resolve(strict=True) == p and p.is_file()
    return p.read_bytes()


def authenticated():
    env = {k: v for k, v in os.environ.items() if not k.upper().startswith("GIT_")}
    env.update(GIT_OPTIONAL_LOCKS="0", GIT_NO_LAZY_FETCH="1", GIT_ALLOW_PROTOCOL="")
    committed = subprocess.run(
        ["git", "--no-replace-objects", "-c", "protocol.allow=never",
         "cat-file", "blob", "HEAD:" + KEY],
        cwd=ROOT, env=env, stdin=subprocess.DEVNULL,
        capture_output=True, check=True, timeout=30).stdout
    assert committed == read(KEY)
    r = json.loads(committed)
    assert (r["schema"], r["ticket"], r["archive"]) == (
        "so3-publication-receipt/2", "final1", ZIP)
    raw = read("scratch/so3_deep/final1/" + ZIP)
    assert hashlib.sha256(raw).hexdigest() == r["sha256"]
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        names = z.namelist()
        assert len(names) == len(set(names)) == r["count"]
        assert all(i.orig_filename == i.filename for i in z.infolist())
        return tuple(z.read("DeltaS" + ext) for ext in
                     (".png", ".pdf", "-points.json"))


def shape(kind, x, y):
    """Signed ink margin in typographic points, positive inside."""
    a, b = abs(x), abs(y)
    if kind == "o":
        return .7 - abs(np.hypot(x, y) - 3.9)
    if kind == "O":
        return 3.9 - np.hypot(x, y)
    if kind == "D":
        return .7 - abs((a + b) / np.sqrt(2) - 3.9)
    if kind == "x":
        return np.minimum(.7 - abs(a - b) / np.sqrt(2),
                          (6.4 - a - b) / np.sqrt(2))
    if kind == "s":
        return 3.9 - np.maximum(a, b)
    if kind == "v":
        return .7 - abs(np.minimum(3.9 + y, (3.9 - y - 2*a) / np.sqrt(5)))
    assert kind == "^"
    return .7 + np.minimum(3.2 - y, (3.2 + y - 2*a) / np.sqrt(5))


def grow(mask, size=5):
    im = Image.fromarray(mask.astype(np.uint8))
    return np.asarray(im.filter(ImageFilter.MaxFilter(size)), dtype=bool)


def audit(im, panels, k, png=False):
    nominal = np.array([12.7, 9.1]) * 72 * k
    assert np.max(abs(nominal - im.size)) < 1.01
    W, H = nominal if png else im.size
    w, h = W * .892 / 2.24, H * .642 / 2.68
    counts = dict(clear=0, partial=0, hidden=0, unresolved=0, same_pixel=0)
    assert [p["panel"] for p in panels] == list("ABCD")

    for i, p in enumerate(panels):
        marks = "vso^" if i == 3 else "oODx"
        colors = (["435D71", "9A3E69", "005E9F", "B84E13"] if i == 3 else
                  ["8295A2", "B84E13" if i == 1 else "005E9F", "007863", "9A3E69"])
        series = p["series"]
        assert len(series) == 4
        points = [dict(s["coordinates"]) for s in series]
        for s, d in zip(series, points):
            assert len(d) == len(s["coordinates"])
            assert set(d) <= set(range(3, 13))
        ys = [v for d in points for v in d.values() if v is not None]
        if p["baseline"] is not None:
            ys.append(p["baseline"])
        assert ys and np.isfinite(ys).all()
        lo, hi = min(ys), max(ys)
        if hi - lo <= 1e-15 * max(abs(lo), abs(hi)):
            pad = .05 * (abs(lo) or 1.)
            lo, hi = lo - pad, hi + pad

        left = W * .083 + (i % 2) * 1.24 * w
        bottom = im.height - H * .134 - (1 - i // 2) * 1.68 * h
        for n in range(3, 13):
            cx = left + (n - 2.5) * w / 10
            x0, x1 = round(cx - w/20), round(cx + w/20)
            y0, y1 = round(bottom - h + 3*k), round(bottom - 3*k)
            rgb = np.asarray(im.crop((x0, y0, x1, y1)).convert("RGBA"),
                             dtype=np.int16)
            assert (rgb[:, :, 3] == 255).all()
            Y, X = np.ogrid[y0:y1, x0:x1]
            cover, centers = -np.inf, set()

            # Reverse painter's order. Occlusion depends only on geometry.
            for mark, color, d in reversed(list(zip(marks, colors, points))):
                target = np.array(list(bytes.fromhex(color)))
                ink = np.max(abs(rgb[:, :, :3] - target), axis=2) <= 14
                solid = ~grow(~ink, 3)
                v = d.get(n)
                if v is None:
                    assert not solid.any()
                    continue

                cy = bottom - h * (.13 + (v - lo)/(hi - lo)) / 1.26
                counts["same_pixel"] += int(int(cy) in centers)
                centers.add(int(cy))
                f = shape(mark, (X + .5 - cx)/k, (Y + .5 - cy)/k)
                margin = np.minimum(f, -cover)
                visible = margin >= 0
                partial = ((f >= 0) & (cover >= 0)).any()
                cover = np.maximum(cover, f)

                # Reject substantial unexpected ink, allowing raster rounding.
                neighborhood = grow(visible)
                assert not (solid & ~neighborhood).any()
                area = visible.sum()
                if not area:
                    counts["hidden"] += 1
                elif partial and np.count_nonzero(margin*k >= .7) < 6:
                    counts["unresolved"] += 1
                else:
                    assert (visible & grow(ink)).sum() >= area * (.65 if partial else .87)
                    assert (ink & neighborhood).sum() >= area * (.15 if partial else .40)
                    counts["partial" if partial else "clear"] += 1

    assert counts["clear"] + counts["partial"] > 0
    return " ".join(f"{key}={value}" for key, value in counts.items())


def main():
    if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode
            and len(sys.argv) == 1):
        raise RuntimeError
    png, pdf, coords = authenticated()
    panels = json.loads(coords)
    with Image.open(io.BytesIO(png), formats=["PNG"]) as im:
        a = audit(im, panels, 188/72, png=True)
    doc = pdfium.PdfDocument(pdf)
    try:
        assert len(doc) == 1
        page = doc[0]
        assert np.allclose(page.get_size(), [914.4, 655.2], rtol=0, atol=.01)
        bitmap = page.render(scale=5)
        try:
            b = audit(bitmap.to_pil(), panels, 5)
        finally:
            bitmap.close()
    finally:
        doc.close()
    return a, b


if __name__ == "__main__":
    try:
        with contextlib.redirect_stdout(io.StringIO()), \
             contextlib.redirect_stderr(io.StringIO()):
            import numpy as np
            import pypdfium2 as pdfium
            from PIL import Image, ImageFilter
            a, b = main()
        print("PASS panels=4 series=16 PNG", a, "PDF", b)
    except BaseException as exc:
        tb, line = exc.__traceback__, 0
        while tb:
            if tb.tb_frame.f_globals is globals():
                line = tb.tb_lineno
            tb = tb.tb_next
        print("BLOCKED", type(exc).__name__, line)
        raise SystemExit(1) from None
