import csv
import io
import math
from fractions import Fraction


def verify(first, direct, table, text):
    def require(condition):
        if not condition:
            raise ValueError("comparison verification failed")

    def number(x):
        require(type(x) in (int, float) and math.isfinite(x))
        return float(x)

    def raw(x):
        return "" if x is None else str(number(x))

    def show(x):
        return "—" if x is None else ("0" if x == 0 else format(number(x), ".9g"))

    def observable(roots, required):
        if any(not roots[k] for k, i in required):
            return None
        values = [number(roots[k][i]) for k, i in required]
        return values[0] if len(values) == 1 else values[0] - values[1]

    def verdict(record, missing):
        flags = record["flags"]
        require(type(flags) is list and all(type(f) is str for f in flags))
        status = "MISSING" if missing else "UNRESOLVED" if flags else "TRIAL_ONLY"
        require(record["status"] == status)
        return status, "|".join(flags)

    try:
        keys = "vac2 J2 phi2 S2 T1 vac1 J1 phi1".split()
        labels = ("真空 2列", "J 2列", "φ 2列", "S 两根差",
                  "T 1列", "真空 1列", "J 1列", "φ 1列")
        states = {"MISSING": "缺根", "UNRESOLVED": "未分辨",
                  "TRIAL_ONLY": "试探空间内通过"}
        require(first["schema"] == "so3-first/1" and first["label"] == "first12")
        require(type(first["n"]) is int and first["n"] == 12)
        require(type(first["g"]) is int and first["g"] == 1)
        require(direct["schema"] == "so3-direct/1" and direct["pooled"] is False)
        pairs = direct["estimates"]
        original = direct["original_comparison"]["estimates"]
        require(set(pairs) == set(original) == set(keys) and direct["primary"] == keys[:5])
        roots, ranks, offsets = first["roots"], first["ranks"], first["offsets"]
        require(set(roots) == set(ranks) == set(keys) - {"S2"})
        require(set(offsets) == set(keys) - {"vac1", "vac2"})
        mc = {"dmain": {}, "drep": {}}
        cut = Fraction(1e-9)
        for k, values in roots.items():
            depth = int(k[-1])
            m = first["moments"][k[:-1]]
            require(len(m) == (2 if k == "T1" else 5))
            a, b = map(Fraction, map(number, m[:2]))
            rank = int(a > 0)
            if depth == 2:
                c = Fraction(number(m[2]))
                rank = 0 if min(a, c) <= 0 else 1 + int(
                    b*b*(1+cut)**2 < a*c*(1-cut)**2)
            require(type(ranks[k]) is int and ranks[k] == rank)
            require(type(values) is list and len(values) == (depth if rank == depth else 0))
            require(values == sorted(map(number, values)))
            for job in mc:
                diag = direct["diagnostics"][job]
                t, rr = diag["tables"][k], diag["roots"][k]
                require(diag["unit"] == 2 * first["n"] - 1 and t["depth"] == depth)
                require(t["available"] is (t["minimum_rank"] == depth))
                require([r["index"] for r in rr] == list(range(depth if t["available"] else 0)))
                mc[job][k] = [number(r["energy"]["value"]) for r in rr]
                require(mc[job][k] == sorted(mc[job][k]))

        buf = io.StringIO(newline="")
        writer = csv.writer(buf, lineterminator="\r\n")
        writer.writerow("key,deterministic,a,a_se,a_status,a_flags,b,b_se,b_status,b_flags,joint,joint_flags".split(","))
        md = ["| 通道 | 确定性求和 | A | A 检查 | B | B 检查 | 联合检查 |",
              "|---|---:|---:|---|---:|---|---|"]
        for k, label in zip(keys, labels):
            source, index = ("vac2", 1) if k == "S2" else (k, 0)
            base = None if k.startswith("vac") else "vac" + k[-1]
            required = [[source, index]] + ([] if base is None else [[base, 0]])
            pair, sampled = pairs[k], k in keys[:5]
            require(pair["required_roots"] == required and pair["sampled"] is sampled)
            det = observable(roots, required)
            if base is not None:
                require(raw(offsets[k]) == raw(det))
            row, cells, statuses = [k, raw(det)], [label, show(det)], []
            for job in mc:
                p, old = pair[job], original[k][job]
                require((p["source"], p["root"], p["vacuum"]) == (source, index, base))
                require(p["sampled"] is sampled and "delete" not in p)
                x, se = observable(mc[job], required), p.get("se")
                require(raw(x) == raw(p.get("value")) == raw(old.get("value")))
                require(raw(se) == raw(old.get("se")) and p["original_status"] == old["status"])
                require((se is None) if x is None else number(se) >= 0 and (sampled or se == 0))
                status, flags = verdict(p, x is None)
                statuses.append(status)
                row.extend([raw(x), raw(se), status, flags])
                error = " ± " + show(se) if sampled and x is not None else ""
                cells.extend([show(x) + error, states[status]])
            joint, flags = verdict(pair, "MISSING" in statuses)
            require(joint != "TRIAL_ONLY" or statuses == ["TRIAL_ONLY"] * 2)
            writer.writerow(row + [joint, flags])
            md.append("| " + " | ".join(cells + [states[joint]]) + " |")

        require(type(table) is bytes and table == buf.getvalue().encode("utf-8-sig"))
        require(type(text) is bytes and b"\r" not in text and not text.startswith(b"\xef\xbb\xbf"))
        lines = text.decode("utf-8").split("\n")
        start = lines.index(md[0])
        require(lines[start:start + len(md)] == md)
        require([s for s in lines if s.lstrip().startswith("|")] == md)
        return True
    except (ArithmeticError, AttributeError, LookupError, TypeError, ValueError, csv.Error):
        raise ValueError("comparison verification failed") from None
