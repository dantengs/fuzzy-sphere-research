"""Create a create-only signed phase receipt from the immutable N10 pilot CSV."""
from __future__ import annotations

import csv
import hashlib
from decimal import Decimal
from pathlib import Path


ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "results" / "n10_pilot" / "n10_tensor_pilot.csv"
OUTPUT = ROOT / "results" / "n10_pilot" / "n10_tensor_phase_conventions.csv"


def main() -> None:
    if OUTPUT.exists():
        raise FileExistsError(OUTPUT)
    with SOURCE.open(newline="", encoding="utf-8") as stream:
        row = next(csv.DictReader(stream))
    assert Decimal(row["phi_S_raw_anchor"]) > 0
    assert abs(Decimal(row["STT_cross_F_Sraw"]) -
               Decimal(row["STT_cross_F_Saligned"])) < Decimal("1e-14")
    assert abs(Decimal(row["STT_cross_G_Sraw"]) -
               Decimal(row["STT_cross_G_Saligned"])) < Decimal("1e-14")
    source_sha = hashlib.sha256(SOURCE.read_bytes()).hexdigest()
    values = (Decimal(row["STT_cross_F_Sraw"]),
              Decimal(row["STT_cross_G_Sraw"]))
    records = (
        ("Gamma2_VVS_positive_Sraw", 1, values[0], values[1], 1,
         "Sraw already has positive <phi_Gamma2|n_Gamma2|S>"),
        ("Brho_response_aligned_Sprime", -1, -values[0], -values[1], -1,
         "Sprime=-Sraw; signed phi_phi_S also flips"),
    )
    with OUTPUT.open("x", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(("phase_convention", "S_multiplier_from_raw",
                         "STT_cross_F_signed", "STT_cross_G_signed",
                         "signed_phi_phi_S_multiplier_from_raw",
                         "phase_note", "source_n10_pilot_sha256"))
        for label, scale, f, g, phi_sign, note in records:
            writer.writerow((label, scale, f, g, phi_sign, note, source_sha))
    print(f"saved {OUTPUT} sha256={hashlib.sha256(OUTPUT.read_bytes()).hexdigest()}")


if __name__ == "__main__":
    main()
