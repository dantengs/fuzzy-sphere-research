"""Apply the reviewed OPE conversion to the current modular manuscript."""
from collections import defaultdict
from pathlib import Path
import csv
import hashlib
import json
import re
import shutil
import zipfile

workspace = Path(__file__).resolve().parent.parent
audit_dir = Path(__file__).resolve().parent
worker = audit_dir / "worker"
review = audit_dir / "review"
base = workspace / "manuscript_skydive_stress_20261108"
out = workspace / "manuscript_ope_alignment_20261108"
project = out / "project"
data = project / "data" / "fs_bootstrap_alignment"


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def update(file, substitutions):
    path = project / file
    text = path.read_bytes()
    for old, new in substitutions:
        pattern = rb"\r?\n".join(re.escape(line) for line in old.encode("utf-8").split(b"\n"))
        matches = list(re.finditer(pattern, text))
        assert len(matches) == 1, (file, old[:200])
        match = matches[0]
        newline = b"\r\n" if b"\r\n" in match[0] else b"\n"
        replacement = new.encode("utf-8").replace(b"\n", newline)
        text = text[:match.start()] + replacement + text[match.end():]
    path.write_bytes(text)


def edit_publication_cells(rows):
    by_file = defaultdict(list)
    for row in rows:
        name = Path(row["old_display_source"]).name
        by_file[name].append(row)
    expected_cols = {
        "paper_scalar_ope.tex": {12: 2, 11: 3, 10: 4},
        "appendix_ope_comparison.tex": {12: 4, 11: 5},
    }
    assert set(by_file) == set(expected_cols)
    audit = []
    for name, subset in by_file.items():
        path = project / name
        lines = path.read_bytes().decode("utf-8").splitlines(keepends=True)
        for row in subset:
            i = int(row["old_display_line"]) - 1
            col = expected_cols[name][int(row["N"])]
            fields = lines[i].split("&")
            old, new = row["old_display"], row["new_display"]
            text = fields[col]
            pattern = r"^(\s*\$?)" + re.escape(old) + r"(\$?\s*(?:\\\\\s*)?)$"
            match = re.fullmatch(pattern, text)
            assert match, (name, i, col, old, text)
            if old != new:
                fields[col] = match[1] + new + match[2]
                lines[i] = "&".join(fields)
                audit.append({"file": name, "line": i+1, "quantity": row["quantity"],
                              "N": int(row["N"]), "before": old, "after": new})
        path.write_bytes("".join(lines).encode("utf-8"))
    return audit


def edit_conversion_text():
    name = "03_a_comprehensive_spectrum_and_set_of_ope_coefficients.tex"
    current = (project / name).read_text(encoding="utf-8")
    start = current.index("For OPE comparisons,")
    stop = current.index(r"At finite $N$, different microscopic insertions", start)
    update(name, [(current[start:stop], r"""For the OPE comparisons, $\lambda_{AB\mathcal O}$ denotes the amplitude in the normalized bootstrap convention. For external scalars $A,B$ and an exchanged primary $\mathcal O$ in representation $R$, matching the internal tensor normalizations gives
\begin{equation}
\lambda_{AB\mathcal O}=\left(\frac{d_R}{d_A d_B}\right)^{1/4}
\lambda_{\rm iso}(A\otimes B\to\mathcal O),
\label{eq:lambdaconversionmain}
\end{equation}
where $d_A,d_B,d_R$ are internal representation dimensions and $\lambda_{\rm iso}$ uses isometric Clebsch--Gordan tensors. The convolved bootstrap blocks already include the spatial tensor normalization. Appendix~\ref{app:opeunit} specifies the conversion for each insertion route and the phase conventions. """)])

    name = "01_ope_normalization_and_conversion.tex"
    current = (project / name).read_text(encoding="utf-8")
    start = current.index("For scalar external states and exchanged spin")
    stop = current.index("\\begin{equation}",current.index("The four unit spatial-tensor", start))
    update(name, [(current[start:stop], r"""In the normalized extremal spectrum, the amplitude $b_{AB\mathcal O}$ is the coefficient $\lambda_{AB\mathcal O}$ used in Eq.~\eqref{eq:lambdaconversionmain}. The cutoff and gap comparisons denote this convention by $\beta$. The convolved blocks incorporate the three-dimensional spatial normalization $\ell!/(2\ell-1)!!$ for exchange spin $\ell$, with $(-1)!!=1$. The conversion from the isometric tensor coefficient therefore uses the internal factor alone.

A microscopic contraction with input $X$, insertion $Y$ and output $Z$ supplies $\lambda_{\rm iso}(X\otimes Y\to Z)$ through Eq.~\eqref{eq:extractionappendix}, including the angular factor for the insertion rank $r$. The internal amplitude of the unit-norm invariant tensor is $\lambda_{3j}=\sqrt{d_Z}\lambda_{\rm iso}(X\otimes Y\to Z)$. For compatible tensor orientations and phases, this amplitude can be carried to the bootstrap pairing of the same three-point structure. In that pairing,
\begin{equation}
\lambda_{AB\mathcal O}=\frac{\lambda_{3j}}{(d_A d_B d_R)^{1/4}},
\qquad
G_{AB\to R}=\left(\frac{d_R}{d_A d_B}\right)^{1/4}.
\label{eq:appendixOPEconversion}
\end{equation}
Table~\ref{tab:conversion} lists $G$ for the mixed channels. In the unit spatial-tensor convention used here, the internal tensors for $t$ and $J$ are isometric and the singlet in $\phi\phi$ uses $\delta_{ij}$. The four core coefficients satisfy
""")])
    current = (project / name).read_text(encoding="utf-8")
    old = next(line for line in current.splitlines() if line.startswith("In particular,"))
    update(name, [(old, r"""In particular, $\lambda_{\phi\phi J}=(2/5)^{1/4}f_{\phi\phi J}$ and $\lambda_{\phi\phi T}=f_{\phi\phi T}$. The fixed-component current matrix element with $|C_{\rm iso}|=1/\sqrt2$ gives the production coefficient $|f^{\rm comp}_{\phi\phi J}|=|f_{\phi\phi J}|/\sqrt2$.""")])
    current = (project / name).read_text(encoding="utf-8")
    old = next(line for line in current.splitlines() if line.startswith("The alternative rank-two convention"))
    update(name, [(old, r"""The singlet conversion $G_{\phi\phi\to\rep1}=1/\sqrt5$ then gives $|\lambda_{\phi\phi T}|=|\lambda_T^{\rm iso}|/\sqrt5=\sqrt{15/2}\,r_{20}$. At $N=12$ this yields $0.273$ in the bootstrap convention.""")])
    update(name, [("The spin-two factor can be checked without a fit.", "The rank-two extraction factor follows from the angular integral.")])

    update("04_ope_coefficients_from_matrix_elements.tex", [
        (r"The connected singlet contraction subtracts $\langle0|O_s|0\rangle\langle Z|X\rangle$. Appendix~\ref{app:opeunit} fixes unit spatial tensors; for the four core channels,",
         r"The connected singlet contraction subtracts $\langle0|O_s|0\rangle\langle Z|X\rangle$. Appendix~\ref{app:opeunit} fixes the unit spatial tensors and the internal normalization of the four core coefficients,"),
        (r"$\lambda_{\phi\phi T}=\sqrt{2/3}f_{\phi\phi T}$",
         r"$\lambda_{\phi\phi T}=f_{\phi\phi T}$"),
    ])

    name = "appendix_conversion.tex"
    current = (project / name).read_text(encoding="utf-8")
    old_caption = re.search(r"\\caption\{(.*?)\}\\label\{tab:conversion\}", current)[1]
    update(name, [(old_caption, r"""Internal conversion factors $G_{AB\to R}$ in Eq.~\eqref{eq:appendixOPEconversion}. $A,B$ are the external pair and $R$ is the exchanged representation. The spin and parity restrictions are given in Table~\ref{tab:mixedselection}. Names in parentheses identify leading exchanges. The convolved blocks include the spatial normalization, so the listed factors apply directly to the isometric coefficients in the corresponding tensor orientations.""")])
    # The two repeated longtable headings have the same content.
    path = project / name
    raw = path.read_bytes()
    assert raw.count(b"$XY$")==6 and raw.count(br"$G_{XY\to Z}$")==6
    path.write_bytes(raw.replace(b"$XY$", b"$AB$").replace(br"$G_{XY\to Z}$", br"$G_{AB\to R}$"))

    update("appendix_ope_comparison.tex", [
        ("Those complete catalogues and the full higher-root lists are supplied with the accompanying numerical data.",
         "The accompanying data supply the converted coefficients for the accessible routes, the matrix-element convention for the other routes, and the full higher-root lists."),
    ])

    update("data_availability.tex", [
        (r"The accompanying numerical archive collects the bootstrap and fuzzy-sphere spectra, OPE data, and supporting diagnostics. \emph{[Repository URL or DOI to be added before publication.]}",
         "The accompanying numerical archive contains the bootstrap and fuzzy-sphere spectra, finite-size OPE comparisons in the bootstrap convention, conversion factors, and supporting diagnostics."),
    ])


def main():
    assert (workspace / "CURRENT_MANUSCRIPT.txt").read_text(encoding="utf-8").startswith(
        "Current LOCAL manuscript update (2026-11-08) — Skydiving ver4 stress diagnostics.")
    core = json.loads((review / "worker_audit.json").read_text(encoding="utf-8"))
    extended = json.loads((review / "archive_audit.json").read_text(encoding="utf-8"))
    assert core["verdict"].startswith("PASS") and extended["verdict"] == "PASS"
    for name, digest in core["outputs_sha256"].items():
        assert sha(worker / name) == digest, name
    for name, record in extended["layers"].items():
        assert sha(worker / name) == record["sha256"], name
    factors = workspace / "ope_conversion_blind_astra_20261108" / "independent_conversion_15x5.csv"
    assert sha(factors) == extended["formal_table_sha256"]
    assert not list(out.glob("DQCP_*.pdf")), "Do not overwrite a delivered PDF."
    out.mkdir(exist_ok=True)
    with zipfile.ZipFile(base / "DQCP_skydive_stress_source_20261108.zip") as z:
        z.extractall(project)
    rows = read_csv(worker / "publication_cells.csv")
    assert len(rows)==53
    changes = edit_publication_cells(rows)
    assert len(changes)==9
    assert {r["quantity"] for r in changes}=={"phiphi_T", "ss_T", "tt_T"}
    edit_conversion_text()
    index = project / "PROJECT_INDEX.txt"
    with index.open("a", encoding="utf-8") as handle:
        handle.write("\n2026-11-08: Fuzzy-sphere OPE comparisons use the solver convention with G times the unit-STF isometric amplitude. "
                     "Tables III and XVII use the reviewed finite-N conversion. See data/fs_bootstrap_alignment/ for the factor table, "
                     "route catalogue and per-cell trace.\n")
    data.mkdir()
    files = [*core["outputs_sha256"], *extended["layers"], "coverage_by_size.csv",
             "unavailable_publication_cells.csv", "QA.json", "QA_factor_binding.json",
             "QA_v055.json", "QA_N12_review.json"]
    freeze = json.loads((worker / "output_hashes.json").read_text(encoding="utf-8"))
    for name in files:
        assert sha(worker / name) == freeze[name], name
        shutil.copy2(worker / name, data / name)
    shutil.copy2(factors, data / "conversion_factors.csv")
    shutil.copy2(workspace / "ope_conversion_audit_20261108" / "astra_blind_comparison.json",
                 data / "conversion_factor_review.json")
    for name in ["worker_audit.json", "archive_audit.json", "independent_checks.json"]:
        shutil.copy2(review / name, data / name)
    (data / "README.txt").write_text(
        "Fuzzy-sphere OPE data in the Lambda=23 Skydiving ver4 Spectrum convention\n\n"
        "The publication cells and all_routes_alignment.csv use the adopted manuscript data. "
        "The catalogue preserves each microscopic insertion, size, state identity, and phase flag. "
        "The beta column uses the same convention as lambda in the manuscript. "
        "source_lambda_iso preserves the source field, while the replay column is a check from the matrix element, angular factor, overlap and CG.\n\n"
        "The conversion table takes the unit-STF isometric coefficient as input. "
        "The source-leg factor uses the actual output representation of the contraction. "
        "For compatible permutations, the same magnitude follows in the target bootstrap pairing. "
        "Only the existing signed diagonal scalar paths are used as signed comparisons. "
        "Blank beta entries preserve missing or out-of-scope cases.\n\n"
        "The raw v0.3.4, N=12 reviewed, and v0.5.5 layers retain their own record identities, status and coverage. "
        "The v0.5.5 tables are a separate release with overlapping source data. "
        "The converted raw components are diagnostic. They do not imply acceptance into the manuscript or a one-to-one match to a bootstrap root. "
        "Original finite-size fits retain their native isometric convention. "
        "Each input file and the factor table are identified by SHA-256 in the QA records.\n",
        encoding="utf-8")
    (out / "publication_edits.json").write_text(json.dumps(changes, indent=2)+"\n", encoding="utf-8")
    print("Applied 9 reviewed changes to the published finite-size cells and updated their convention.")


if __name__ == "__main__":
    main()
