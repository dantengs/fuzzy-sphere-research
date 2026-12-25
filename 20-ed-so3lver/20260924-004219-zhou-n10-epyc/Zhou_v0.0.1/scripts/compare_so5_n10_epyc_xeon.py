"""Compare common low-energy N=10 states; report Krylov boundary surplus."""

import csv
from collections import defaultdict
from pathlib import Path
import sys


TOL = 1e-6
BLOCKS = {(sa, sb, l) for sa in range(3) for sb in range(sa, 3) for l in range(3)}


def read(path: Path):
    blocks = defaultdict(list)
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            energy = float(row["energy"])
            casimir = float(row["C2_expectation"])
            residual_c = float(row["C2_residual"])
            residual_h = float(row["H_residual"])
            norm = float(row["state_norm"])
            assert abs(casimir - round(casimir)) < TOL, (path, row)
            assert residual_c < TOL and residual_h < TOL, (path, row)
            assert abs(norm - 1) < TOL, (path, row)
            block = (int(row["sA"]), int(row["sB"]), int(row["L"]))
            blocks[block].append((energy, casimir, residual_c, residual_h))
    assert set(blocks) == BLOCKS, (path, set(blocks) ^ BLOCKS)
    assert all(len(rows) >= 32 for rows in blocks.values()), (path, {b: len(r) for b, r in blocks.items() if len(r) < 32})
    return {block: sorted(rows) for block, rows in blocks.items()}


def anchors(blocks):
    return {
        (0, 0, 0, 0): min(r[0] for r in blocks[0, 0, 0] if abs(r[1]) < TOL),
        (0, 1, 1, 3): min(r[0] for r in blocks[0, 1, 1] if abs(r[1] - 3) < TOL),
        (0, 0, 2, 0): min(r[0] for r in blocks[0, 0, 2] if abs(r[1]) < TOL),
    }


def grouped(rows):
    groups = defaultdict(list)
    for row in rows:
        groups[round(row[1])].append(row)
    return groups


def main() -> None:
    if len(sys.argv) != 3:
        raise SystemExit("usage: compare_so5_n10_epyc_xeon.py XEON.tsv EPYC.tsv")
    old, new = map(lambda name: read(Path(name)), sys.argv[1:])
    old_anchor, new_anchor = anchors(old), anchors(new)
    for key in old_anchor:
        assert abs(old_anchor[key] - new_anchor[key]) < TOL, (key, old_anchor[key], new_anchor[key])
    max_e = max_c = 0.0
    all_old = all_new = matched = boundary_old = boundary_new = 0
    for block in sorted(BLOCKS):
        left, right = old[block], new[block]
        all_old += len(left)
        all_new += len(right)
        cutoff = min(left[-1][0], right[-1][0]) - TOL
        left_inner = [r for r in left if r[0] < cutoff]
        right_inner = [r for r in right if r[0] < cutoff]
        old_groups, new_groups = grouped(left_inner), grouped(right_inner)
        assert old_groups.keys() == new_groups.keys(), (block, old_groups.keys() ^ new_groups.keys())
        block_matched = 0
        for casimir in old_groups:
            a, b = old_groups[casimir], new_groups[casimir]
            assert len(a) == len(b), (block, casimir, len(a), len(b))
            for old_row, new_row in zip(a, b):
                de = abs(old_row[0] - new_row[0])
                dc = abs(old_row[1] - new_row[1])
                assert de < TOL and dc < TOL, (block, casimir, old_row, new_row)
                max_e = max(max_e, de)
                max_c = max(max_c, dc)
                block_matched += 1
        unmatched_old = len(left) - len(left_inner)
        unmatched_new = len(right) - len(right_inner)
        boundary_old += unmatched_old
        boundary_new += unmatched_new
        matched += block_matched
        print(f"block={block} k_xeon={len(left)} k_epyc={len(right)} "
              f"matched_low={block_matched} boundary_xeon={unmatched_old} "
              f"boundary_epyc={unmatched_new} cutoff={cutoff:.12g}")
    print(f"PASS blocks=18 total_xeon={all_old} total_epyc={all_new} "
          f"matched_low={matched} boundary_xeon={boundary_old} boundary_epyc={boundary_new} "
          f"max_abs_energy_delta={max_e:.6g} max_abs_C2_delta={max_c:.6g}")
    for key in old_anchor:
        print(f"anchor={key} E_xeon={old_anchor[key]:.17g} "
              f"E_epyc={new_anchor[key]:.17g}")
    if all_old == all_new and all(len(old[b]) == len(new[b]) for b in BLOCKS):
        print("full_returned_state_counts_match=true (boundary rows not independently paired)")


if __name__ == "__main__":
    main()
