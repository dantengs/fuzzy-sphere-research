"""Blind reduction of fixed block-pair kernels. No many-body basis or reference inputs."""
import itertools
import json
import math
import resource
import sys
import time

import numpy as np
from scipy.linalg import eigh

H, V0, V1 = 3.16, 9.5, 2.
PATHS, BLOCKS, MATCHINGS = 32768, 64, 4
EDGES = BLOCKS*(BLOCKS-1)//2
UNITS = EDGES*2*4
BETAS = (0.20, 0.40)
KEYS = ("G", "K", "E0", "E1", "gap")


def check(condition):
    if not condition:
        raise ValueError("invalid input, algebra or sample")


def subsets(edges, n):
    """Average over all surviving unordered block pairs after 0, 1 or 2 deletions."""
    i, j = np.triu_indices(n, 1)
    check(n >= 4 and len(edges) == len(i))
    total = edges.sum(axis=0)
    incident = np.zeros((n,)+edges.shape[1:])
    np.add.at(incident, i, edges)
    np.add.at(incident, j, edges)
    full = total / math.comb(n, 2)
    single = (total-incident) / math.comb(n-1, 2)
    double = (total-incident[i]-incident[j]+edges) / math.comb(n-2, 2)
    return np.concatenate((full[None], single, double))


def edge_diagnostics(edges):
    """Hoeffding variance diagnostics only. Never adjust or rescale the gated SE."""
    i, j = np.triu_indices(BLOCKS, 1)
    mean = edges.mean(axis=0)
    incident = np.zeros((BLOCKS,)+edges.shape[1:])
    np.add.at(incident, i, edges-mean)
    np.add.at(incident, j, edges-mean)
    score = incident/(BLOCKS-2)
    residual = edges-mean-score[i]-score[j]
    pair = (residual**2).sum(axis=0)/(len(i)-BLOCKS)
    linear = (score**2).sum(axis=0)/(BLOCKS-1)-pair/(BLOCKS-2)
    return dict(linear_variance=4*linear/BLOCKS, pair_variance=pair/len(i))


def raw_estimates(edges, n):
    g, k = subsets(edges, n).transpose(1, 0, 2, 3)
    energies = np.full((len(g), 2), np.nan)
    residual = np.full(len(g), np.nan)
    gram = np.linalg.eigvalsh(g)
    for i in range(len(g)):
        if gram[i, 0] <= 1e-8 or gram[i, 1]/gram[i, 0] > 1e8:
            continue
        try:
            e, u = eigh(k[i], g[i])
        except np.linalg.LinAlgError:
            continue
        residual[i] = np.linalg.norm(k[i]@u-(g[i]@u)*e)
        if residual[i] <= 1e-8 and np.all(np.isfinite(e)):
            energies[i] = e
    data = dict(zip(KEYS, (g, k, *energies.T, energies[:, 1]-energies[:, 0])))
    valid = bool(np.isfinite(energies).all())
    info = dict(gram_min=gram[0, 0], gevp_residual=residual[0],
                min_gram_including_deletions=gram[:, 0].min(),
                max_gram_condition_including_deletions=np.max(gram[:, 1]/gram[:, 0])
                if np.all(gram[:, 0] > 0) else None,
                max_residual_including_deletions=residual.max(), valid=valid)
    return data, info


def se(x):
    """Outer jackknife SE, x[0] is the point estimate and not a replicate."""
    return x[1:].std(axis=0, ddof=0)*math.sqrt(len(x)-2)


def corrected(x, n):
    """T_n minus its delete-one bias; repeat from scratch on each n-1 subset.

    x has one scalar T per subset. Reuse each unordered double deletion twice,
    once inside each corresponding outer deletion. Never center all replicates
    by one common bias.
    """
    one = x[1:1+n]
    i, j = np.triu_indices(n, k=1)
    two = np.zeros((n, n))
    two[i, j] = two[j, i] = x[1+n:]
    theta = x[0] - (n-1)*(one.mean()-x[0])
    outer = one - (n-2)*(two.sum(axis=1)/(n-1)-one)
    return np.r_[theta, outer]


def estimate(edges, n):
    raw, info = raw_estimates(edges, n)
    # G,K are order-two U-statistics. Averaging their delete-one values
    # exactly recovers each parent estimate by pair counting, at both levels.
    data = {key: raw[key][:1+n] for key in ("G", "K")}
    for key in ("E0", "E1"):
        data[key] = corrected(raw[key], n)
    data["gap"] = data["E1"]-data["E0"]
    info["valid"] = bool(info["valid"] and np.all(data["gap"] > 0)
                         and all(np.isfinite(a).all() for a in data.values()))
    info["raw_gevp"] = {key: raw[key][0] for key in ("E0", "E1", "gap")}
    info["raw_gevp"]["se"] = {key: se(raw[key][:1+n]) for key in ("E0", "E1", "gap")}
    info["jackknife_bias"] = {key: raw[key][0]-data[key][0] for key in KEYS}
    info["bias_se"] = {key: se(raw[key][:1+n]-data[key]) for key in KEYS}
    # gram_min and gevp_residual refer to the raw pair (G,K) and its raw roots.
    return data, info


def selftest():
    # Directly enumerate surviving pairs independently of the incident-sum formula.
    pairs = list(itertools.combinations(range(6), 2))
    values = np.arange(len(pairs)*8.).reshape(-1, 2, 2, 2)/13
    means = subsets(values, 6)
    excluded = [d for r in range(3) for d in itertools.combinations(range(6), r)]
    for slot, deletion in enumerate(excluded):
        keep = [not set(pair).intersection(deletion) for pair in pairs]
        check(np.max(abs(means[slot]-values[keep].mean(axis=0))) < 1e-12)
    # The two-level contraction must include both mixed levels.
    y = np.arange(2*6*2.).reshape(6, 2, 2)/17
    i, j = np.triu_indices(6, 1)
    tensor = np.einsum("eai,ebj->eabij", y[i], y[j]).reshape(len(i), 4, 2, 2)
    target = (4*y[:, 0]-y[:, 1])/3
    exact = target[i, :, None]*target[j, None, :]
    check(np.max(abs(extrapolate(tensor)-exact)) < 1e-12)
    synthetic_test()
    check_layout()


def synthetic_test():
    """Enumerate all 64 outcomes of six independent signs; no physical samples.

    Y_i has columns e1+x_i e2 and e3. Diagonal synthetic operator (1,0,3,0).
    G=diag(1+U(x_i x_j),1), K=diag(1,3). Hence the lower population
    eigenvalue is 1/(1+(E x)^2). A second pure-sign U tests the limiting
    variance inflation of ordinary jackknife for a degenerate pair kernel.
    """
    n = 6
    i, j = np.triu_indices(n, 1)
    raw, revised, degenerate, variances, changed = [], [], [], [], []
    for signs in itertools.product((-1., 1.), repeat=n):
        x = .5+.1*np.asarray(signs)
        y = np.zeros((len(i), 2, 2, 2))
        y[:, 0, 0, 0] = 1.+x[i]*x[j]
        y[:, 0, 1, 1] = y[:, 1, 0, 0] = 1.
        y[:, 1, 1, 1] = 3.
        est, info = estimate(y, n)
        check(info["valid"])

        def ratio(z):
            products = [a*b for a, b in itertools.permutations(z, 2)]
            return 1./(1.+sum(products)/len(products))

        def deleted(z, i):
            return z[:i]+z[i+1:]

        def independent(z):
            m = len(z)
            return m*ratio(z)-(m-1)*sum(ratio(deleted(z, j)) for j in range(m))/m

        z = list(x)
        outer = [independent(deleted(z, i)) for i in range(n)]
        brute_se = math.sqrt((n-1)/n*sum((a-sum(outer)/n)**2 for a in outer))
        check(np.max(abs(est["E0"]-np.r_[independent(z), outer])) < 1e-12)
        check(abs(se(est["E0"])-brute_se) < 1e-12)
        check(np.max(abs(est["gap"]-(3.-est["E0"]))) < 1e-12)
        raw.append(info["raw_gevp"]["E0"])
        revised.append(est["E0"][0])
        changed.append(abs(se(est["E0"])-info["raw_gevp"]["se"]["E0"]))
        u = subsets(np.array(signs)[i]*np.array(signs)[j], n)[:n+1]
        degenerate.append(u[0])
        variances.append(se(u)**2)
    truth = 1./(1.+.5**2)
    check(np.mean(raw)-truth > 1e-5 and max(changed) > 1e-8)
    check(abs(np.mean(revised)-truth) < .1*(np.mean(raw)-truth))
    check(abs(np.mean(variances)/np.var(degenerate)-2*(n-1)/(n-2)) < 1e-12)


def extrapolate(pair):
    # (4 Y_f - Y_c)^dag A (4 Y_f - Y_c) / 9, with both cross terms.
    ff, fc, cf, cc = (pair[:, i] for i in range(4))
    return (16*ff-4*(fc+cf)+cc)/9


def reduce_samples(raw):
    # Each edge is ordered by its two block IDs. Transposing the two trial
    # indices recovers the reversed orientation after level combination.
    raw = .5*(raw+raw.swapaxes(-1, -2))
    rows, joint, valid = [], [], True
    for t, beta in enumerate(BETAS):
        pair = raw[:, t]
        row = dict(beta=beta)
        for label, parts in (("fine", pair[:, 0]), ("coarse", pair[:, 3]),
                             ("extrapolated", extrapolate(pair))):
            edges = parts.sum(axis=1)
            est, status = estimate(edges, BLOCKS)
            valid = valid and status["valid"]
            central = {key: val[0] for key, val in est.items()}
            errors = {key: se(val) for key, val in est.items()}
            if label == "fine":
                baseline = est
            if label != "extrapolated":
                row[label] = dict(**central, **status, se=errors)
                continue
            row.update(**central, **status, se=errors)
            row["shift_se"] = {key: se(est[key]-baseline[key]) for key in KEYS}
            row["variance_diagnostics"] = edge_diagnostics(edges)
            row["mean_control"] = parts[:, 0].mean(axis=0)
            row["mean_residual"] = parts[:, 1].mean(axis=0)
            row["se_residual"] = se(subsets(parts[:, 1], BLOCKS)[:BLOCKS+1])
            for key in KEYS:
                v = est[key][1:]
                joint.append(v[:, [0, 0, 1], [0, 1, 1]] if v.ndim == 3 else v[:, None])
        rows.append(row)
    cov = np.cov(np.hstack(joint), rowvar=False, ddof=0)*(BLOCKS-1)
    return rows, cov, valid


def serialize(x):
    if isinstance(x, dict):
        return {k: serialize(v) for k, v in x.items()}
    if isinstance(x, np.ndarray):
        return serialize(x.tolist())
    if isinstance(x, list):
        return [serialize(v) for v in x]
    if isinstance(x, (float, np.floating)) and not math.isfinite(x):
        return None
    return x


def json_read(filename):
    with open(filename, encoding="utf-8") as f:
        return json.load(f)


def check_layout():
    """No file access. Accept an uneven tiling, reject a swapped history or missing tile."""
    common = dict(N="synthetic", seed=0, histories_fnv64=1)
    meta = dict(common, units=UNITS, threads=7, offsets=[0, 2], merge_maxrss_kib=1)
    fixture = {"test.prepare.json": dict(common, threads=2, maxrss_kib=1)}
    for start, end in ((0, 2), (2, 7)):
        fixture["test.part."+str(start)+".json"] = dict(
            common, threads=end-start, total=7, offset=start, first=UNITS*start//7,
            count=UNITS*end//7-UNITS*start//7, worker_s=0., project_s=0., maxrss_kib=1)
    check(parallel_metadata("test", meta.copy(), fixture.__getitem__) == 7)
    key = "test.part.2.json"
    for field in ("histories_fnv64", "count"):
        bad = {**fixture, key: {**fixture[key], field: -1}}
        try:
            parallel_metadata("test", meta.copy(), bad.__getitem__)
        except ValueError:
            continue
        raise ValueError("missing layout rejection")


def parallel_metadata(source, meta, read=json_read):
    """Validate the node layout and collect per-process timings without summing concurrent walls."""
    total, offsets = meta["threads"], meta["offsets"]
    check(meta["units"] == UNITS and type(total) is int and 1 <= total <= UNITS)
    check(isinstance(offsets, list) and offsets and offsets[0] == 0)
    check(all(type(x) is int and 0 <= x < total for x in offsets))
    check(sorted(set(offsets)) == offsets)
    leader = read(source+".prepare.json")
    workers = []
    complete = 0
    for start, end in zip(offsets, offsets[1:]+[total]):
        worker = read(source+".part."+str(start)+".json")
        expected = dict(offset=start, threads=end-start, total=total,
                        first=complete, count=UNITS*end//total-complete)
        check(all(worker[k] == v for k, v in expected.items()))
        complete += worker["count"]
        workers.append(worker)
    check(complete == UNITS)
    for process in [leader]+workers:
        check(all(process[k] == meta[k] for k in ("N", "seed", "histories_fnv64")))
        check(process["threads"] >= 1 and process["maxrss_kib"] > 0)
    meta["prepare"] = leader
    meta["workers"] = workers
    meta["maxrss_kib"] = max(meta["merge_maxrss_kib"], leader["maxrss_kib"],
                             *(p["maxrss_kib"] for p in workers))
    meta["worker_sum_peak_kib"] = sum(p["maxrss_kib"] for p in workers)
    meta["longest_worker_s"] = max(p["worker_s"] for p in workers)
    meta["longest_projection_s"] = max(p["project_s"] for p in workers)
    return total


def main():
    start = time.perf_counter()
    n = int(sys.argv[-1])
    check(n in (5, 6))
    selftest()
    if sys.argv[1:-1] == ["--check"]:
        return
    source, output = sys.argv[1:-1]
    with open(source+".json", encoding="utf-8") as f:
        meta = json.load(f)
    threads = parallel_metadata(source, meta)
    seed = 0xC149E32B603F7A85+n*0x1000000
    period = n*n//4+1
    spec = dict(N=n, Ne=n, h=H, V0=V0, V1=V1, paths=PATHS, blocks=BLOCKS,
                width=PATHS//BLOCKS, edges=EDGES, seed=seed, dt=1/240, threads=threads,
                rotations=period*period*((period+1)//2), matchings=MATCHINGS)
    check(all(meta[k] == v for k, v in spec.items()))
    check(abs(meta["identity_scalar"]) < 2e-12)
    with open(source+".paths", "rb") as f:
        # A unitary HS path, apart from transverse and scalar factors, obeys
        # a Frobenius bound on the 2N x 2N one-particle matrix.
        bound = np.sqrt(2*n)*np.exp((H-meta["identity_scalar"]/n)*np.array(BETAS)/2.)
        for _ in range(BLOCKS):
            raw = np.fromfile(f, dtype="<c16", count=spec["width"]*16*n*n)
            raw = raw.reshape(spec["width"], 2, 2, 2*n, 2*n)
            check(np.isfinite(raw).all())
            check(np.all(np.linalg.norm(raw, axis=(-2, -1)) <= (1+1e-9)*bound[None, :, None]))
        check(not f.read(1))
    raw = np.fromfile(source, dtype="<f8").reshape(EDGES, 2, 4, 2, 2, 2, 2)
    check(np.isfinite(raw).all())
    rows, cov, valid = reduce_samples(raw)
    result = dict(**spec, schema="afdet-v1", valid=valid, rows=rows, raw_metadata=meta,
                  energy_estimator="delete-one bias correction; nested delete-one outer SE",
                  residual_scope="raw GEVP roots only; corrected energies are statistical estimators",
                  covariance_order="beta increasing; each G00,G01,G11,K00,K01,K11,E0,E1,gap",
                  covariance=cov, reduction_s=time.perf_counter()-start,
                  reduction_maxrss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    with open(output, "x", encoding="utf-8") as f:
        json.dump(serialize(result), f, allow_nan=False, indent=2)


if __name__ == "__main__":
    main()
