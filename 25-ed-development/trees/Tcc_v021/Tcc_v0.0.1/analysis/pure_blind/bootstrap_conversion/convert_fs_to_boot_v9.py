"""FS -> autoboot AutoEqu_O5_VST conversion table for blind_v9 (2026-11-12, ledger T08).

The conversion physics is crosscheck_claude_20261021/convert_fs_to_boot.py unchanged (imported, not copied):
    lambda_boot = lambda_iso * G * h_l,  G = (d_Z / (d_X d_ins))^(1/4),  h_l = sqrt(l!/(2l-1)!!)
Input is iso_intercept (canonical-I main coefficient), never a paper comparison column.  l>0 rows assume the block
normalization with diagonal leading term z^Delta (see that script's docstring).
Two changes for current blind outputs only:
  1. the external operators are looked up by blind name (phi = 5|L0|P-1|b1, S = 1|L0|P+1|b2, T = 14|L0|P+1|b1)
     instead of the v0.3-era fixed track ids T0041/T0002/T0085;
  2. the lambda_boot_phase_aligned / phase_note columns of fs_curves_in_boot_v0.3.3.csv are produced here:
     magnitude_phase_not_fixed -> |lambda_boot| ('magnitude only'); signed curves keep their sign.
usage: python convert_fs_to_boot_v9.py <ope_curves.csv> <primary_tracks.csv> <out.csv>"""
import csv, importlib.util, pathlib, sys
SRC = pathlib.Path(__file__).resolve().parent / "convert_fs_to_boot.py"   # repository copy (same directory)
if not SRC.exists():
    SRC = pathlib.Path(__file__).resolve().parent.parent / "crosscheck_claude_20261021" / "convert_fs_to_boot.py"
spec = importlib.util.spec_from_file_location("conv0", SRC); conv = importlib.util.module_from_spec(spec); spec.loader.exec_module(conv)
EXTNAME = {"5|L0|P-1|b1": "v", "1|L0|P+1|b2": "s", "14|L0|P+1|b1": "t"}


def main(curves, tracks, out):
    tr = list(csv.DictReader(open(tracks, encoding="utf-8-sig")))
    ext = {}
    for r in tr:
        if r["blind_name"] in EXTNAME:
            ext[r["track_id"]] = EXTNAME[r["blind_name"]]
    assert sorted(ext.values()) == ["s", "t", "v"], ext
    conv.EXT.clear(); conv.EXT.update(ext)
    print("external tracks:", ext)
    tmp = out + ".partial"
    rows = conv.main(curves, tracks, tmp)
    for r in rows:
        signed = r["phase"].startswith("signed")
        lb = r["lambda_boot"]
        r["lambda_boot_phase_aligned"] = lb if (signed or lb is None) else abs(lb)
        r["phase_note"] = "signed (v0.3.1+ native sign)" if signed else "magnitude only"
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    pathlib.Path(tmp).unlink()
    print(len(rows), "rows ->", out)


if __name__ == "__main__":
    main(*sys.argv[1:4])
