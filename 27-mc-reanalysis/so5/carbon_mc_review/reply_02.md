> Gemini 辅助的历史分析记录。保留下列推导、代码与当时的判断。复核结论见[报告](README.md)。

1. **概要**：命令执行权限受阻致上轮中断；现交付单文件取数与图源提取脚本供专用目录代执行。
2. **最关键的细节**：
   - 已核实专用目录 `e:/codexfiles/dqcp_vstmixing/gemini_carbon_fuzzy_mc` 当前为空，只读文件工具正常可用。
   - 阻塞原因：非交互环境下 `run_command` 触发 `user denied permission` 并直接中断回合返回空正文；依安全规范不再绕过权限执行命令或联网。
   - 下附脚本仅使用当前目录（`./raw/` 与根目录清单），纯标准库可运行并自动启用可选库（`fitz`/`pypdf`/`numpy`/`h5py`），一次完成论文 PDF、`e-print` 源码图源、附属文件、正文声明的原作者数据仓库及矢量图坐标流的拉取与解包。
3. **可能会出问题的细节**：
   - 若 `arxiv.org` 限流或无源码包，脚本会自动回退 `export.arxiv.org` 并对单 PDF 解压底层矢量坐标流。
   - 为严守“不引入其他论文数据”约束，脚本仅自动拉取正文/摘要声明的原作者数据链接，参考文献中的外部链接仅列清单不自动下载。


### 可运行获取与图表提取代码（`phase1_fetch_and_inspect.py`）

```python
#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Phase 1A: Independent acquisition & source/figure/data extraction for arXiv:2612.27410v1.
Strictly operates inside the current working directory (./raw/ and ./extracted_*).
Zero mandatory third-party dependencies; opportunistically uses fitz/pypdf/numpy/h5py if present.
"""

from __future__ import annotations

import gzip
import hashlib
import importlib.util
import io
import json
import os
import re
import sys
import tarfile
import urllib.error
import urllib.parse
import urllib.request
import zipfile
import zlib
from pathlib import Path
from typing import Any, Dict, List, Tuple

ARXIV_ID = "2612.27410v1"
USER_AGENT = "Mozilla/5.0 (Windows NT 10.0; Win64; x64) Phase1ScientificAudit/1.0"


def configure_utf8_stdout() -> None:
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    if hasattr(sys.stderr, "reconfigure"):
        sys.stderr.reconfigure(encoding="utf-8", errors="replace")


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def check_environment() -> Dict[str, Any]:
    pkgs = {}
    for name in ("numpy", "scipy", "fitz", "pypdf", "pdfplumber", "h5py", "matplotlib", "pandas"):
        pkgs[name] = importlib.util.find_spec(name) is not None
    return {
        "python_version": sys.version.split()[0],
        "cwd": str(Path.cwd().resolve()),
        "packages": pkgs,
    }


def fetch_with_fallback(urls: List[str], dest: Path, timeout: int = 45) -> Dict[str, Any]:
    dest.parent.mkdir(parents=True, exist_ok=True)
    attempts = []
    for url in urls:
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                data = resp.read()
                status = getattr(resp, "status", 200)
                ctype = resp.headers.get("Content-Type", "")
                cenc = resp.headers.get("Content-Encoding", "")
                final_url = resp.geturl()
                if status == 200 and len(data) > 0:
                    dest.write_bytes(data)
                    return {
                        "ok": True,
                        "url": url,
                        "final_url": final_url,
                        "status": status,
                        "content_type": ctype,
                        "content_encoding": cenc,
                        "bytes": len(data),
                        "sha256": sha256_bytes(data),
                        "saved_to": str(dest.relative_to(Path.cwd())),
                    }
                attempts.append({"url": url, "status": status, "bytes": len(data)})
        except urllib.error.HTTPError as e:
            body_preview = ""
            try:
                body_preview = e.read(300).decode("utf-8", errors="replace")
            except Exception:
                pass
            attempts.append({"url": url, "http_error": e.code, "reason": str(e.reason), "preview": body_preview})
        except Exception as e:
            attempts.append({"url": url, "error": f"{type(e).__name__}: {e}"})
    return {"ok": False, "attempts": attempts, "saved_to": None}


def safe_extract_tar_bytes(raw_bytes: bytes, out_dir: Path) -> List[str]:
    out_dir.mkdir(parents=True, exist_ok=True)
    root = out_dir.resolve()
    extracted = []
    with tarfile.open(fileobj=io.BytesIO(raw_bytes), mode="r:*") as tf:
        for member in tf.getmembers():
            if not member.isfile():
                continue
            clean_parts = [p for p in Path(member.name).parts if p not in ("", ".", "..") and ":" not in p]
            if not clean_parts:
                continue
            target = (root / Path(*clean_parts)).resolve()
            if not str(target).startswith(str(root) + os.sep):
                continue
            target.parent.mkdir(parents=True, exist_ok=True)
            fobj = tf.extractfile(member)
            if fobj is not None:
                target.write_bytes(fobj.read())
                extracted.append(str(target.relative_to(Path.cwd())))
    return extracted


def safe_extract_zip_bytes(raw_bytes: bytes, out_dir: Path) -> List[str]:
    out_dir.mkdir(parents=True, exist_ok=True)
    root = out_dir.resolve()
    extracted = []
    with zipfile.ZipFile(io.BytesIO(raw_bytes)) as zf:
        for info in zf.infolist():
            if info.is_dir():
                continue
            clean_parts = [p for p in Path(info.filename).parts if p not in ("", ".", "..") and ":" not in p]
            if not clean_parts:
                continue
            target = (root / Path(*clean_parts)).resolve()
            if not str(target).startswith(str(root) + os.sep):
                continue
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(zf.read(info.filename))
            extracted.append(str(target.relative_to(Path.cwd())))
    return extracted


def unpack_eprint(eprint_path: Path, out_dir: Path) -> Dict[str, Any]:
    if not eprint_path.exists():
        return {"status": "missing", "files": []}
    raw = eprint_path.read_bytes()
    out_dir.mkdir(parents=True, exist_ok=True)

    try:
        files = safe_extract_tar_bytes(raw, out_dir)
        if files:
            return {"status": "tar_extracted", "files": files}
    except Exception:
        pass

    if zipfile.is_zipfile(io.BytesIO(raw)):
        try:
            files = safe_extract_zip_bytes(raw, out_dir)
            return {"status": "zip_extracted", "files": files}
        except Exception as e:
            return {"status": f"zip_error: {e}", "files": []}

    if raw[:2] == b"\x1f\x8b":
        try:
            decomp = gzip.decompress(raw)
            try:
                files = safe_extract_tar_bytes(decomp, out_dir)
                if files:
                    return {"status": "gzip_tar_extracted", "files": files}
            except Exception:
                pass
            ext = ".pdf" if decomp[:4] == b"%PDF" else ".tex"
            single = out_dir / f"main_unpacked{ext}"
            single.write_bytes(decomp)
            return {"status": f"gzip_single_{ext[1:]}", "files": [str(single.relative_to(Path.cwd()))]}
        except Exception as e:
            return {"status": f"gzip_error: {e}", "files": []}

    if raw[:4] == b"%PDF":
        return {"status": "pdf_only_eprint", "files": []}

    single = out_dir / "main_raw.tex"
    single.write_bytes(raw)
    return {"status": "raw_single_file", "files": [str(single.relative_to(Path.cwd()))]}


def download_ancillary_from_abs(abs_path: Path, anc_dir: Path) -> List[Dict[str, Any]]:
    if not abs_path.exists():
        return []
    html = abs_path.read_text(encoding="utf-8", errors="replace")
    rels = sorted(set(re.findall(r'href="(/src/[^"]+/anc/[^"]+)"', html)))
    results = []
    for rel in rels:
        fname = urllib.parse.unquote(rel.split("/anc/", 1)[1]).replace("/", "_")
        dest = anc_dir / fname
        res = fetch_with_fallback(
            [f"https://arxiv.org{rel}", f"https://export.arxiv.org{rel}"],
            dest,
        )
        results.append(res)
    return results


def parse_tex_tree(eprint_dir: Path) -> Dict[str, Any]:
    if not eprint_dir.exists():
        return {"tex_files": [], "figures": [], "tables": [], "key_excerpts": [], "body_urls": [], "bib_urls": []}

    tex_files = sorted(list(eprint_dir.rglob("*.tex")) + list(eprint_dir.rglob("*.bbl")) + list(eprint_dir.rglob("*.bib")))
    figures = []
    tables = []
    sections = []
    key_excerpts = []
    body_urls = []
    bib_urls = []
    titles = []

    url_re = re.compile(r"https?://[^\s\}\]\)\"<>]+|10\.5281/zenodo\.\d+")
    kw_re = re.compile(
        r"(SO\(5\)|fuzzy|drift|flow|slope|zero|fixed\s+point|complex|pseudocritical|"
        r"\\Delta|Delta_\{\\phi\}|Delta_\\phi|Delta_s|\\omega|omega|Monte\s+Carlo|rg\s|RG\s)",
        re.IGNORECASE,
    )

    for tf in tex_files:
        rel = str(tf.relative_to(Path.cwd()))
        raw_text = tf.read_text(encoding="utf-8", errors="replace")
        # Strip pure comment lines while keeping \%
        lines = []
        for ln in raw_text.splitlines():
            ln_clean = re.sub(r"(?<!\\)%.*$", "", ln)
            lines.append(ln_clean)
        text = "\n".join(lines)

        is_bib_file = tf.suffix.lower() in (".bbl", ".bib")
        bib_split = re.split(r"\\begin\{thebibliography\}|\\bibliography\{", text, maxsplit=1)
        body_part = "" if is_bib_file else bib_split[0]
        bib_part = text if is_bib_file else (bib_split[1] if len(bib_split) > 1 else "")

        for m in re.finditer(r"\\title(?:\[[^\]]*\])?\{([^{}]*(?:\{[^{}]*\}[^{}]*)*)\}", body_part):
            titles.append({"file": rel, "title": " ".join(m.group(1).split())})

        for m in re.finditer(r"\\(sub)*section\*?\{([^{}]*(?:\{[^{}]*\}[^{}]*)*)\}", body_part):
            sections.append({"file": rel, "heading": " ".join(m.group(2).split())})

        for m in re.finditer(r"\\begin\{figure\*?\}(.*?)\\end\{figure\*?\}", body_part, re.DOTALL):
            blk = m.group(1)
            imgs = re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}", blk)
            caps = re.findall(r"\\caption(?:\[[^\]]*\])?\{((?:[^{}]|\{[^{}]*(?:\{[^{}]*\}[^{}]*)*\})*)\}", blk)
            lbls = re.findall(r"\\label\{([^}]+)\}", blk)
            figures.append({
                "file": rel,
                "graphics": imgs,
                "labels": lbls,
                "caption": " ".join(caps[0].split())[:1200] if caps else " ".join(blk.split())[:600],
            })

        for m in re.finditer(r"\\begin\{table\*?\}(.*?)\\end\{table\*?\}", body_part, re.DOTALL):
            tables.append({"file": rel, "content": " ".join(m.group(1).split())[:2000]})

        for para in re.split(r"\n\s*\n", body_part):
            p_flat = " ".join(para.split())
            if len(p_flat) >= 30 and kw_re.search(p_flat):
                key_excerpts.append({"file": rel, "excerpt": p_flat[:1000]})

        for m in url_re.finditer(body_part):
            u = m.group(0).rstrip(".,;:")
            ctx = " ".join(body_part[max(0, m.start() - 100): min(len(body_part), m.end() + 100)].split())
            body_urls.append({"file": rel, "url": u, "context": ctx})

        for m in url_re.finditer(bib_part):
            u = m.group(0).rstrip(".,;:")
            ctx = " ".join(bib_part[max(0, m.start() - 80): min(len(bib_part), m.end() + 80)].split())
            bib_urls.append({"file": rel, "url": u, "context": ctx})

    return {
        "tex_files": [str(p.relative_to(Path.cwd())) for p in tex_files],
        "titles": titles,
        "sections": sections,
        "figures": figures,
        "tables": tables,
        "key_excerpts_count": len(key_excerpts),
        "key_excerpts": key_excerpts[:40],
        "body_urls": body_urls,
        "bib_urls": bib_urls[:30],
    }


def auto_fetch_author_repos(urls_to_check: List[str], out_dir: Path) -> Dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    report: Dict[str, Any] = {"zenodo": [], "github": [], "direct_files": []}

    zenodo_ids = sorted(set(
        m.group(1)
        for u in urls_to_check
        for m in [re.search(r"(?:zenodo\.org/records?/|10\.5281/zenodo\.)(\d+)", u)]
        if m
    ))
    for zid in zenodo_ids:
        zdir = out_dir / f"zenodo_{zid}"
        meta_path = zdir / "record_api.json"
        res = fetch_with_fallback([f"https://zenodo.org/api/records/{zid}"], meta_path)
        entry: Dict[str, Any] = {"zenodo_id": zid, "api": res, "files": []}
        if res.get("ok") and meta_path.exists():
            try:
                meta = json.loads(meta_path.read_text(encoding="utf-8", errors="replace"))
                for f in meta.get("files", []):
                    fname = Path(f.get("key") or f.get("filename") or "file.bin").name
                    fsize = int(f.get("size", 0))
                    dl_url = f.get("links", {}).get("self") or f.get("links", {}).get("download")
                    if dl_url and fsize <= 100 * 1024 * 1024:
                        fdest = zdir / fname
                        fres = fetch_with_fallback([dl_url], fdest, timeout=90)
                        entry["files"].append(fres)
                        if fres.get("ok") and fdest.suffix.lower() == ".zip":
                            safe_extract_zip_bytes(fdest.read_bytes(), zdir / f"{fdest.stem}_unzipped")
                        elif fres.get("ok") and (fname.endswith(".tar.gz") or fname.endswith(".tgz")):
                            safe_extract_tar_bytes(fdest.read_bytes(), zdir / f"{fdest.stem}_untarred")
                    else:
                        entry["files"].append({"skipped": fname, "size": fsize, "url": dl_url})
            except Exception as e:
                entry["parse_error"] = str(e)
        report["zenodo"].append(entry)

    gh_repos = sorted(set(
        (m.group(1), m.group(2).removesuffix(".git"))
        for u in urls_to_check
        for m in [re.search(r"github\.com/([A-Za-z0-9_.-]+)/([A-Za-z0-9_.-]+)", u)]
        if m
    ))
    allowed_exts = {".csv", ".tsv", ".dat", ".txt", ".json", ".yaml", ".yml", ".npz", ".npy", ".h5", ".hdf5", ".py", ".jl", ".m", ".nb", ".md"}
    for owner, repo in gh_repos:
        gdir = out_dir / f"github_{owner}_{repo}"
        info_path = gdir / "repo_api.json"
        res = fetch_with_fallback([f"https://api.github.com/repos/{owner}/{repo}"], info_path)
        gentry: Dict[str, Any] = {"repo": f"{owner}/{repo}", "api": res, "files": []}
        if res.get("ok") and info_path.exists():
            try:
                info = json.loads(info_path.read_text(encoding="utf-8", errors="replace"))
                branch = info.get("default_branch", "main")
                tree_path = gdir / "tree_api.json"
                tres = fetch_with_fallback(
                    [f"https://api.github.com/repos/{owner}/{repo}/git/trees/{branch}?recursive=1"],
                    tree_path,
                )
                if tres.get("ok") and tree_path.exists():
                    tree = json.loads(tree_path.read_text(encoding="utf-8", errors="replace"))
                    blobs = [
                        b for b in tree.get("tree", [])
                        if b.get("type") == "blob"
                        and Path(b.get("path", "")).suffix.lower() in allowed_exts
                        and int(b.get("size", 0)) <= 20 * 1024 * 1024
                    ]
                    for b in blobs[:50]:
                        rel_p = Path(*[p for p in Path(b["path"]).parts if p not in ("", ".", "..")])
                        raw_url = f"https://raw.githubusercontent.com/{owner}/{repo}/{branch}/{b['path']}"
                        fres = fetch_with_fallback([raw_url], gdir / "files" / rel_p, timeout=60)
                        gentry["files"].append(fres)
            except Exception as e:
                gentry["parse_error"] = str(e)
        report["github"].append(gentry)

    return report


def pure_python_pdf_streams(pdf_path: Path, max_streams: int = 80) -> Tuple[List[str], List[str]]:
    data = pdf_path.read_bytes()
    decoded_streams = []
    extracted_strings = []
    for idx, m in enumerate(re.finditer(rb"stream\r?\n(.*?)\r?\nendstream", data, re.DOTALL)):
        if idx >= max_streams:
            break
        chunk = m.group(1)
        decomp = None
        for wbits in (zlib.MAX_WBITS, -zlib.MAX_WBITS):
            try:
                decomp = zlib.decompress(chunk, wbits)
                break
            except Exception:
                continue
        if decomp is None:
            continue
        txt = decomp.decode("latin1", errors="replace")
        if any(op in txt for op in (" Tj", " TJ", " m\n", " l\n", " cm", " Tm")):
            decoded_streams.append(txt[:25000])
            for sm in re.finditer(r"\(([^()]{1,200})\)\s*Tj|\[(.*?)\]\s*TJ", txt, re.DOTALL):
                s = sm.group(1) if sm.group(1) is not None else "".join(re.findall(r"\(([^()]*)\)", sm.group(2) or ""))
                if s.strip():
                    extracted_strings.append(s)
    return decoded_streams, extracted_strings


def extract_pdf_and_figures(pdf_path: Path, raw_dir: Path) -> Dict[str, Any]:
    vec_dir = raw_dir / "vector_dump"
    vec_dir.mkdir(parents=True, exist_ok=True)
    result: Dict[str, Any] = {"paper_pages": 0, "extractor_used": None, "figure_pdfs": []}

    pages_text: List[str] = []
    if pdf_path.exists():
        try:
            import fitz  # PyMuPDF
            doc = fitz.open(str(pdf_path))
            result["paper_pages"] = len(doc)
            result["extractor_used"] = "fitz"
            page_summaries = []
            for i, page in enumerate(doc):
                t = page.get_text("text")
                pages_text.append(t)
                drawings = page.get_drawings()
                page_summaries.append({"page": i + 1, "chars": len(t), "vector_drawings": len(drawings)})
                if len(drawings) > 10:
                    dump = {
                        "page": i + 1,
                        "rect": list(page.rect),
                        "text_blocks": page.get_text("blocks"),
                        "drawings_count": len(drawings),
                        "drawings": [
                            {
                                "rect": list(d.get("rect", [])),
                                "color": d.get("color"),
                                "fill": d.get("fill"),
                                "width": d.get("width"),
                                "items": [
                                    [it[0]] + [list(pt) if hasattr(pt, "__iter__") else str(pt) for pt in it[1:]]
                                    for it in d.get("items", [])[:60]
                                ],
                            }
                            for d in drawings[:2500]
                        ],
                    }
                    (vec_dir / f"paper_page_{i+1:02d}.fitz.json").write_text(
                        json.dumps(dump, ensure_ascii=False), encoding="utf-8"
                    )
            result["page_summaries"] = page_summaries
            doc.close()
        except ImportError:
            try:
                import pypdf
                reader = pypdf.PdfReader(str(pdf_path))
                result["paper_pages"] = len(reader.pages)
                result["extractor_used"] = "pypdf"
                for p in reader.pages:
                    pages_text.append(p.extract_text() or "")
            except ImportError:
                result["extractor_used"] = "pure_python_zlib"
                streams, strs = pure_python_pdf_streams(pdf_path, max_streams=200)
                pages_text.append(" ".join(strs))
                (vec_dir / "paper_raw_streams.txt").write_text(
                    "\n\n=== STREAM ===\n\n".join(streams), encoding="utf-8"
                )

        (raw_dir / "paper_fulltext.txt").write_text(
            "\n\n===== PAGE BREAK =====\n\n".join(pages_text), encoding="utf-8"
        )
        (raw_dir / "paper_text_pages.json").write_text(
            json.dumps(pages_text, ensure_ascii=False, indent=2), encoding="utf-8"
        )

    # Inspect standalone figure PDFs inside eprint_src or author_data
    fig_pdfs = [
        p for p in raw_dir.rglob("*.pdf")
        if p.resolve() != pdf_path.resolve()
    ]
    for fp in sorted(fig_pdfs)[:30]:
        rel = str(fp.relative_to(Path.cwd()))
        finfo: Dict[str, Any] = {"file": rel, "bytes": fp.stat().st_size}
        streams, strs = pure_python_pdf_streams(fp, max_streams=40)
        finfo["decoded_streams"] = len(streams)
        finfo["sample_labels"] = strs[:30]
        if streams:
            safe_name = re.sub(r"[^A-Za-z0-9_.-]+", "_", rel)
            (vec_dir / f"{safe_name}.streams.txt").write_text(
                "\n\n=== STREAM ===\n\n".join(streams), encoding="utf-8"
            )
        try:
            import fitz
            fdoc = fitz.open(str(fp))
            p0 = fdoc[0]
            drw = p0.get_drawings()
            finfo["fitz_drawings"] = len(drw)
            finfo["rect"] = list(p0.rect)
            safe_name = re.sub(r"[^A-Za-z0-9_.-]+", "_", rel)
            dump = {
                "file": rel,
                "rect": list(p0.rect),
                "text_dict": p0.get_text("dict"),
                "drawings_count": len(drw),
                "drawings": [
                    {
                        "rect": list(d.get("rect", [])),
                        "color": d.get("color"),
                        "fill": d.get("fill"),
                        "width": d.get("width"),
                        "items": [
                            [it[0]] + [list(pt) if hasattr(pt, "__iter__") else str(pt) for pt in it[1:]]
                            for it in d.get("items", [])[:80]
                        ],
                    }
                    for d in drw[:4000]
                ],
            }
            (vec_dir / f"{safe_name}.fitz.json").write_text(
                json.dumps(dump, ensure_ascii=False), encoding="utf-8"
            )
            fdoc.close()
        except Exception:
            pass
        result["figure_pdfs"].append(finfo)

    return result


def inventory_data_files(raw_dir: Path) -> List[Dict[str, Any]]:
    data_exts = {".csv", ".tsv", ".dat", ".txt", ".json", ".npz", ".npy", ".h5", ".hdf5", ".pgf", ".tikz"}
    skip_names = {"paper_fulltext.txt", "paper_text_pages.json", "record_api.json", "repo_api.json", "tree_api.json"}
    items = []
    for p in sorted(raw_dir.rglob("*")):
        if not p.is_file() or p.name in skip_names or "vector_dump" in p.parts:
            continue
        if p.suffix.lower() not in data_exts:
            continue
        rel = str(p.relative_to(Path.cwd()))
        entry: Dict[str, Any] = {"file": rel, "bytes": p.stat().st_size}
        if p.suffix.lower() in {".csv", ".tsv", ".dat", ".txt", ".pgf", ".tikz"}:
            lines = p.read_text(encoding="utf-8", errors="replace").splitlines()
            entry["lines"] = len(lines)
            entry["head"] = lines[:12]
        elif p.suffix.lower() in {".npz", ".npy"}:
            try:
                import numpy as np
                arr = np.load(str(p), allow_pickle=False)
                if hasattr(arr, "files"):
                    entry["npz_keys"] = {k: list(arr[k].shape) for k in arr.files}
                else:
                    entry["npy_shape"] = list(arr.shape)
            except Exception as e:
                entry["load_note"] = str(e)
        elif p.suffix.lower() in {".h5", ".hdf5"}:
            try:
                import h5py
                keys = []
                with h5py.File(str(p), "r") as hf:
                    hf.visit(lambda name: keys.append(name))
                entry["h5_keys"] = keys[:40]
            except Exception as e:
                entry["load_note"] = str(e)
        items.append(entry)
    return items


def main() -> None:
    configure_utf8_stdout()
    cwd = Path.cwd()
    raw_dir = cwd / "raw"
    raw_dir.mkdir(parents=True, exist_ok=True)

    manifest: Dict[str, Any] = {"arxiv_id": ARXIV_ID, "env": check_environment()}

    # 1. Fetch primary arXiv artifacts
    downloads = {
        "abs": fetch_with_fallback(
            [f"https://arxiv.org/abs/{ARXIV_ID}", f"https://export.arxiv.org/abs/{ARXIV_ID}"],
            raw_dir / f"abs_{ARXIV_ID}.html",
        ),
        "api": fetch_with_fallback(
            [f"https://export.arxiv.org/api/query?id_list={ARXIV_ID}"],
            raw_dir / f"api_{ARXIV_ID}.xml",
        ),
        "pdf": fetch_with_fallback(
            [f"https://arxiv.org/pdf/{ARXIV_ID}", f"https://export.arxiv.org/pdf/{ARXIV_ID}"],
            raw_dir / f"{ARXIV_ID}.pdf",
        ),
        "eprint": fetch_with_fallback(
            [f"https://arxiv.org/e-print/{ARXIV_ID}", f"https://export.arxiv.org/e-print/{ARXIV_ID}"],
            raw_dir / f"{ARXIV_ID}_eprint.bin",
        ),
    }
    manifest["downloads"] = downloads

    # 2. Ancillary files & e-print unpack
    manifest["ancillary"] = download_ancillary_from_abs(raw_dir / f"abs_{ARXIV_ID}.html", raw_dir / "anc")
    eprint_dir = raw_dir / "eprint_src"
    manifest["eprint_unpack"] = unpack_eprint(raw_dir / f"{ARXIV_ID}_eprint.bin", eprint_dir)

    # 3. Parse TeX sources & arXiv API metadata
    api_xml_text = ""
    api_path = raw_dir / f"api_{ARXIV_ID}.xml"
    if api_path.exists():
        api_xml_text = api_path.read_text(encoding="utf-8", errors="replace")
    abs_html_text = ""
    abs_path = raw_dir / f"abs_{ARXIV_ID}.html"
    if abs_path.exists():
        abs_html_text = abs_path.read_text(encoding="utf-8", errors="replace")

    tex_info = parse_tex_tree(eprint_dir)
    manifest["tex_info"] = tex_info

    # 4. Extract PDF text & figure vector streams
    pdf_info = extract_pdf_and_figures(raw_dir / f"{ARXIV_ID}.pdf", raw_dir)
    manifest["pdf_info"] = pdf_info

    # Also check URLs inside PDF fulltext (only around Data/Code Availability or Zenodo/GitHub)
    pdf_fulltext_path = raw_dir / "paper_fulltext.txt"
    pdf_Author_urls: List[str] = []
    if pdf_fulltext_path.exists():
        ptxt = pdf_fulltext_path.read_text(encoding="utf-8", errors="replace")
        bib_cut = re.split(r"\n\s*(?:References|REFERENCES|Bibliography)\s*\n", ptxt, maxsplit=1)[0]
        pdf_Author_urls = re.findall(r"https?://[^\s\}\]\)\"<>]+|10\.5281/zenodo\.\d+", bib_cut)

    candidate_author_urls = (
        [x["url"] for x in tex_info.get("body_urls", [])]
        + pdf_Author_urls
        + re.findall(r"https?://[^\s\"<>]+|10\.5281/zenodo\.\d+", api_xml_text)
    )
    manifest["author_repos"] = auto_fetch_author_repos(candidate_author_urls, raw_dir / "author_data")

    # Re-inventory data files after potential author repo download
    manifest["data_files"] = inventory_data_files(raw_dir)

    # Save full manifest
    (cwd / "extracted_manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8"
    )

    # Build concise human/agent-readable summary
    lines = [
        f"=== PHASE 1A EXTRACTION SUMMARY ({ARXIV_ID}) ===",
        f"CWD: {manifest['env']['cwd']}",
        f"Python: {manifest['env']['python_version']} | Packages: {manifest['env']['packages']}",
        "",
        "[1] DOWNLOADS:",
    ]
    for k, v in downloads.items():
        if v.get("ok"):
            lines.append(f"  - {k}: OK ({v['bytes']} bytes, type={v['content_type']}, sha256={v['sha256'][:16]}...)")
        else:
            lines.append(f"  - {k}: FAILED -> {v.get('attempts')}")

    lines.append(f"\n[2] E-PRINT UNPACK: {manifest['eprint_unpack']['status']} ({len(manifest['eprint_unpack']['files'])} files)")
    for f in manifest["eprint_unpack"]["files"][:40]:
        lines.append(f"  * {f}")

    if api_xml_text:
        t_m = re.findall(r"<title>(.*?)</title>", api_xml_text, re.DOTALL)
        s_m = re.findall(r"<summary>(.*?)</summary>", api_xml_text, re.DOTALL)
        if len(t_m) > 1:
            lines.append(f"\n[3] ARXIV API TITLE: {' '.join(t_m[1].split())}")
        if s_m:
            lines.append(f"[3b] ARXIV ABSTRACT: {' '.join(s_m[0].split())[:900]}")

    lines.append(f"\n[4] TEX FIGURES ({len(tex_info['figures'])} found):")
    for idx, fg in enumerate(tex_info["figures"], 1):
        lines.append(f"  Fig#{idx} files={fg['graphics']} labels={fg['labels']} | {fg['caption'][:260]}")

    lines.append(f"\n[5] AUTHOR URLS IN BODY ({len(tex_info['body_urls'])} in TeX, {len(pdf_Author_urls)} in PDF body):")
    for u in tex_info["body_urls"][:20]:
        lines.append(f"  - {u['url']}  (ctx: {u['context'][:140]})")
    for u in sorted(set(pdf_Author_urls))[:15]:
        lines.append(f"  - [PDF] {u}")

    lines.append(f"\n[6] PDF & VECTOR EXTRACTION: extractor={pdf_info['extractor_used']}, pages={pdf_info['paper_pages']}, standalone_fig_pdfs={len(pdf_info['figure_pdfs'])}")
    for fp in pdf_info["figure_pdfs"][:20]:
        lines.append(f"  - {fp['file']} ({fp['bytes']} B, streams={fp.get('decoded_streams')}, fitz_drawings={fp.get('fitz_drawings')})")

    lines.append(f"\n[7] DATA FILES DISCOVERED ({len(manifest['data_files'])}):")
    for df in manifest["data_files"][:30]:
        meta = f"lines={df.get('lines')}" if "lines" in df else f"shape={df.get('npz_keys') or df.get('npy_shape') or df.get('h5_keys')}"
        lines.append(f"  - {df['file']} ({df['bytes']} B, {meta})")

    summary_text = "\n".join(lines) + "\n"
    (cwd / "extracted_summary.txt").write_text(summary_text, encoding="utf-8")
    print(summary_text)


if __name__ == "__main__":
    main()
```

### 代执行命令（在 `e:\codexfiles\dqcp_vstmixing\gemini_carbon_fuzzy_mc` 内）
```powershell
python phase1_fetch_and_inspect.py
```

