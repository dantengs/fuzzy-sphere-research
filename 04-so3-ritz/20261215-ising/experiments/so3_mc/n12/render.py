"""Offline display of the locked N=12 pilot. No numerical inputs from older cohorts."""
import hashlib
from html import escape
from importlib.metadata import version
import json
from pathlib import Path
import sys

if not __debug__ or not sys.flags.isolated or not sys.dont_write_bytecode:
    raise RuntimeError("isolated debug interpreter required")
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from display_af import af_html

CSS = """
:root{font-family:"Microsoft YaHei",Arial,sans-serif;color:#132f44;font-variant-numeric:tabular-nums}
*{box-sizing:border-box}body{margin:0;background:#f3f6f6}
#af{display:flow-root;padding-bottom:10px}#amplitudes,#direct{padding:22px 22px 18px;border-top:5px solid #006783;margin-top:32px}#direct h2{margin-top:6px}
main{max-width:1240px;margin:auto;padding:30px 40px 45px;background:#fff}
h1{font-size:30px;margin:8px 0;font-weight:700}h2{font-size:23px;margin:25px 0 10px}
h3{font-size:18px;margin:8px 0}h1,h2,h3{letter-spacing:.02em}
header{border-top:5px solid #006783;padding-top:16px}
.overline{font-size:14px;font-weight:700;letter-spacing:.08em;color:#006783}
p{font-size:15px;line-height:1.65;margin:8px 0;color:#244155}
.note,.card p{font-size:13px;color:#47586a}.card p{overflow-wrap:anywhere}
.panels{display:grid;grid-template-columns:1fr 1fr;gap:18px;margin:16px 0 12px}
.card{padding:8px 16px 9px;min-width:0;border:1px solid #c8d6de;border-radius:9px}
strong{font-size:15px;color:#183847}svg{width:100%;height:auto;display:block;margin-top:12px}
svg text{font-family:"Microsoft YaHei",Arial,sans-serif;fill:#233b49;font-variant-numeric:tabular-nums}
.tab{margin:28px 0 18px}table{border-collapse:collapse;width:100%;font-size:13px;border-bottom:1px solid #a4b5be}
th,td{text-align:right;padding:8px 7px;line-height:1.4}
th{border-bottom:1px solid #8298a5;background:#e5eff1}tr:nth-child(even){background:#f3f7f7}
th:first-child,td:first-child{text-align:left}td:last-child{overflow-wrap:anywhere}
.supp table td{white-space:normal;overflow-wrap:anywhere;max-width:300px}.supp{border-top:2px solid #669ca8;padding-top:8px}
#direct td:last-child{max-width:395px}.scroll{overflow-x:auto}tr{break-inside:avoid}h3,h2{break-after:avoid}
footer{margin-top:30px;border-top:1px solid #b2c2c9;padding-top:12px}
a{color:#005f7e;text-underline-offset:4px}
@media(max-width:880px){main{padding:18px}.panels{grid-template-columns:1fr}.card{padding:6px}
h1{font-size:23px}h2{font-size:20px}.scroll table{min-width:810px}}
@media print{@page{size:A4 landscape;margin:15mm 10mm 12mm}main{padding:0}header{padding-top:8px}
h1{font-size:25px}h2{font-size:19px;margin:12px 0 6px}p{font-size:13px;margin:6px 0}
svg{margin-top:6px}.panels{grid-template-columns:1fr 1fr}.card{break-inside:avoid}
.scroll{overflow:visible}table{font-size:11px}td,th{padding:2.5px 3.5px;line-height:1.32}.tab{margin:13px 0 8px}.tab h3{font-size:15px;margin-bottom:5px}
.supp,#amplitudes,#direct{break-before:page}#gaps{max-height:140px;margin-top:4px}#direct{padding-top:6px}#direct .tab{margin:12px 0 8px}#amplitudes svg{margin-top:2px}#amplitudes .panels{gap:8px;margin-top:4px}#amplitudes .card{padding:0 12px}#amplitudes h3{font-size:14px;margin-bottom:2px}#amplitudes+.note{break-before:page;padding-top:8px}main>.tab{break-before:auto}main>.tab:last-of-type{break-inside:avoid}.supp .tab:nth-of-type(2),.supp .tab:nth-of-type(3){break-inside:avoid}footer{break-inside:avoid}#direct td,#direct th{padding:3px 4px;font-size:11px}#direct p{font-size:12px;margin:5px 0;line-height:1.43}#direct h2{margin:4px 0}#direct td:last-child{max-width:300px}.note,.card p{font-size:12px}a{color:#233b49;text-decoration:none}a::after{content:" (" attr(href) ")"}body{background:#fff}}
"""


def write_html(folder, sections, provenance, synthetic=False):
    marker = "合成排版测试 · 无物理数据" if synthetic else "小统计量试算 · 仅供判断信号"
    title = "模糊球 N=12　试探空间能量与短时传播"
    page = '<!doctype html><html lang="zh-CN"><meta charset="utf-8">'
    page += '<meta name="viewport" content="width=device-width,initial-scale=1">'
    page += '<meta http-equiv="Content-Security-Policy" content="default-src \'none\'; style-src \'unsafe-inline\';">'
    page += '<title>'+title+'</title><style>'+CSS+'</style><main>'
    page += '<header><div class="overline">'+marker+'</div><h1>'+title+'</h1>'
    page += '<p>12 个轨道，半填充 24 个费米子。耦合 g = 1，能量以 V₀ 为单位。'
    page += 'SO(3) 为空间旋转群。字母标明试探通道，ℓ 表示总角动量。</p></header>'
    for element in ("direct","amplitudes"):
        start = '<section id="'+element+'">'
        sections = sections.replace(start, start+'<div class="overline">N=12 · V₀ = 1 · '+marker+'</div>')
    page += sections
    page += '<footer><h3>复核依据</h3><p class="note">'+escape(provenance)+'</p>'
    page += '<p><a href="slopes.csv">下载所有短时斜率和标记</a>　'
    page += '<a href="signals.json">打开机器可读的统计摘要</a></p></footer></main></html>'
    with (folder/"index.html").open("x", encoding="utf8") as f:
        f.write(page)


def render(folder, synthetic):
    from playwright.sync_api import sync_playwright
    with sync_playwright() as playwright:
        browser = playwright.chromium.launch(headless=True)
        if not synthetic:
            runtime = json.loads((HERE/"presentation.json").read_bytes())
            if (runtime["python"] != list(sys.version_info[:3]) or runtime["chromium"] != browser.version
                    or runtime["playwright"] != version("playwright")):
                raise ValueError("browser version")
        page = browser.new_page(viewport={"width": 1240, "height": 1050},
                                device_scale_factor=1.5, offline=True)
        page.goto((folder/"index.html").resolve().as_uri())
        page.evaluate("document.fonts.ready")
        problems = page.evaluate("""() => {
          const errors=[];
          for(const e of document.querySelectorAll("svg text")) {
            const b=e.getBBox(), v=e.ownerSVGElement.viewBox.baseVal;
            if(b.x < -1 || b.x+b.width > v.width+1 || b.y < -1 || b.y+b.height > v.height+1) errors.push(1);
          }
          for(const e of document.querySelectorAll("table")) {
            if(e.offsetWidth > 1160) errors.push(2);
          }
          return errors.length;
        }""")
        if problems:
            raise ValueError("layout bounds")
        end = page.locator("#af").bounding_box()
        height = round(end["y"]+end["height"])
        page.set_viewport_size({"width": 1240, "height": max(height, 1050)})
        page.screenshot(path=str(folder/"overview.png"), clip=dict(x=0, y=0, width=1240, height=height))
        page.locator("#amplitudes").screenshot(path=str(folder/"amplitudes.png"))
        if page.locator("#direct").count():
            page.locator("#direct").screenshot(path=str(folder/"variational.png"))
        stamp = "合成排版测试 · 无物理数据" if synthetic else "N=12  ·  SO(3)  子空间试算"
        # Printed references stay relative and carry no local file annotations.
        page.evaluate("""() => {
          for (const a of document.querySelectorAll("a")) {
            const t = document.createElement("span");
            t.textContent = a.textContent + " (" + a.getAttribute("href") + ")";
            a.replaceWith(t);
          }
        }""")
        page.pdf(path=str(folder/"signals.pdf"), print_background=True,
                 display_header_footer=True,
                 header_template='<div style="font-family:Microsoft YaHei,sans-serif;font-size:10px;color:#31596b;margin:6px 38px">'+stamp+'</div>',
                 footer_template='<div style="font-size:10px;margin:0 38px 5px auto"><span class="pageNumber"></span> / <span class="totalPages"></span></div>',
                 prefer_css_page_size=True, tagged=True)
        browser.close()


def deliver(data, folder, provenance, synthetic=False, proofs=None):
    assert __debug__
    if synthetic:
        assert data.get("synthetic") is True and proofs is None
        origin = "SYNTHETIC_NO_PHYSICS"
    else:
        assert set(data) == set(proofs) == {"af", "direct"}
        pins = json.loads((HERE/"publication.json").read_bytes())
        assert pins["scope"] == "only_final_n12_signals"
        for key in proofs:
            if (proofs[key]["receipt"] != pins[key]["joined_receipt"]
                    or proofs[key]["full_summary_sha256"] != pins[key]["full_summary_sha256"]
                    or proofs[key]["display_sha256"] != pins[key]["display_sha256"]):
                raise ValueError("unauthorized summary")
            assert proofs[key]["terminal_stage"] == key+"_join1"
            assert proofs[key]["display_sha256"] == hashlib.sha256(
                json.dumps(data[key], sort_keys=True, allow_nan=False).encode()).hexdigest()
        origin = "N12_G1_PILOT"
    folder.mkdir(mode=0o700,parents=True, exist_ok=False)
    if proofs is not None:
        with (folder/"provenance.json").open("x", encoding="utf8") as stream:
            json.dump(proofs, stream, sort_keys=True, indent=2, allow_nan=False)
    (folder/"signals.json").write_text(json.dumps(data, allow_nan=False, indent=2), encoding="utf8")
    sections = af_html(data["af"], folder, origin)
    if "direct" in data:
        from display_direct import direct_html
        sections += direct_html(data["direct"], folder, origin)
    write_html(folder, sections, provenance, synthetic)
    render(folder, synthetic)
    files = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in folder.iterdir() if p.is_file()}
    (folder/"checksums.json").write_text(json.dumps(dict(files=files, playwright=version("playwright"),
                                                          fixture=synthetic), indent=2), encoding="utf8")


if __name__ == "__main__":
    sys.exit("Run the authenticated delivery or synthetic layout entry point.")
