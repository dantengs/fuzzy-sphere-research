"""Independent integer character counts; does not enumerate Fock states."""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "o5_v0.0.1"))
from count_irreps import weights


def main():
    lines = ["# Independent integer character dimensions; fixed L,Q1,Q2,Nv mod 2."]
    parents = []
    for n in (3, 4, 6, 8):
        w = weights(n)
        for q1, q2, p in ((0, 0, 0), (1, 0, 1), (2, 0, 0), (1, 1, 0)):
            for L in (0, 1, 2):
                dim = w.get((2*L, q1, q2, p), 0) - w.get((2*L+2, q1, q2, p), 0)
                lines.append(f"n{n}_L{L}_q{q1}_{q2}_p{p} = {dim}")
        parents.append(f"n{n}_M0_q0_0_p0 = {w.get((0, 0, 0, 0), 0)}")
    (ROOT / "expected_dimensions.toml").write_text("\n".join(lines)+"\n", encoding="utf-8")
    (ROOT / "parent_dimensions.toml").write_text("\n".join(parents)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
