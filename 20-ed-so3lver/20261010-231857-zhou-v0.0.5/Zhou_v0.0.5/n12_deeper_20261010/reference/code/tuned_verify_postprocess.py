#!/usr/bin/env python3
"""Independent replay of exported finite-window KK and Gamma2 OPE numerics.

Uses only CSV/TOML exports, numpy, and the documented reduced-element rules.
Does not import the Julia implementation or certify checkpoint eigensolvers,
physical parity, conformal primaries, or a continuum limit.

python verify_postprocess.py POST_OUTPUT [--current CURRENT_OUTPUT]
    [--require-all-sources] [--output REPORT.json]
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import sys
import tomllib

import numpy as np


class VerificationError(RuntimeError):
    pass


class Verifier:
    def __init__(self, root: Path, profile: Path):
        self.root = root
        self.profile_path=profile
        self.files: dict[str, str] = {}
        self.checks = 0
        self.max_scaled_error = 0.0
        self.notes: list[str] = []
        self.projections: dict[tuple[str, int, int], dict] = {}
        self.coverage: list[dict] = []

    def track(self, p: Path):
        self.check(p.is_file(), f"Required export missing: {p}")
        self.files[str(p.resolve())] = hashlib.sha256(p.read_bytes()).hexdigest()

    def rows(self, p: Path):
        self.track(p)
        with p.open(encoding="utf-8-sig", newline="") as f:
            return list(csv.DictReader(f))

    def toml(self, p: Path):
        self.track(p)
        return tomllib.loads(p.read_text(encoding="utf-8-sig"))

    def check(self, condition, message):
        self.checks += 1
        if not bool(condition):
            raise VerificationError(message)

    def close(self, actual, expected, label, atol=2e-8, rtol=2e-7):
        a, b = np.asarray(actual), np.asarray(expected)
        self.check(a.shape == b.shape, f"{label}: shapes {a.shape} != {b.shape}")
        finite=np.isfinite(a)&np.isfinite(b)
        self.check(np.all(finite|((a==b)&np.isinf(a)&np.isinf(b))), f"{label}: NaN or mismatched infinity")
        a,b=a[finite],b[finite]
        if a.size:
            scale = atol + rtol * np.maximum(np.abs(a), np.abs(b))
            error = float(np.max(np.abs(a - b) / scale))
            self.max_scaled_error = max(self.max_scaled_error, error)
            self.check(error <= 1, f"{label}: scaled error {error:.6g} > 1")

    def matrix(self, p: Path, shape=None):
        rows = self.rows(p)
        if shape is None:
            shape = (max((int(r["row"]) for r in rows), default=0),
                     max((int(r["column"]) for r in rows), default=0))
        arr = np.zeros(shape, dtype=complex)
        seen = set()
        for r in rows:
            i, j = int(r["row"]) - 1, int(r["column"]) - 1
            self.check(0 <= i < shape[0] and 0 <= j < shape[1], f"Bad matrix index: {p}")
            self.check((i, j) not in seen, f"Duplicate matrix index: {p}")
            seen.add((i, j))
            arr[i, j] = complex(float(r["real"]), float(r["imag"]))
        self.check(len(seen) == shape[0] * shape[1], f"Incomplete matrix export: {p}")
        self.check(np.all(np.isfinite(arr)), f"Nonfinite matrix: {p}")
        return arr

    def states(self, p: Path):
        rows = self.rows(p)
        self.check([int(r["index"]) for r in rows] == list(range(1, len(rows) + 1)),
                   f"Unordered state indices: {p}")
        energy = np.array([float(r["energy"]) for r in rows])
        c2 = np.array([float(r["C2"]) for r in rows])
        self.check(len(energy) >= 2 and np.all(np.isfinite(energy)) and np.all(np.isfinite(c2)), f"Invalid energy/C2 window: {p}")
        self.check(np.all(np.diff(energy) >= 0), f"Unsorted energy window: {p}")
        self.close(c2, np.rint(c2), f"C2 integer assignment {p}", atol=1e-5, rtol=0)
        return energy, np.rint(c2).astype(int)

    def edge(self, d: Path, li=None, lf=None, kind="kk"):
        meta = self.toml(d / "identity.toml")
        li = meta.get("source_L", li)
        lf = meta.get("target_L", meta.get("lf", lf))
        se, sc = self.states(d / "source_states.csv")
        te, tc = self.states(d / "target_states.csv")
        count = 2 if kind == "kk" else 1
        matrices = [self.matrix(d / f"candidate{i+1}.csv", (len(te), len(se))) for i in range(count)]
        gram = np.zeros((len(se), count, count))
        seen = set()
        for r in self.rows(d / "image_gram.csv"):
            j = int(r["source_index"]) - 1
            p = int(r.get("candidate_p", r.get("p"))) - 1
            q = int(r.get("candidate_q", r.get("q"))) - 1
            self.check((j, p, q) not in seen, f"Duplicate image Gram coordinate: {d}")
            seen.add((j, p, q))
            self.check(0 <= j < len(se) and 0 <= p < count and 0 <= q < count, f"Bad Gram coordinate: {d}")
            gram[j, p, q] = float(r["value"])
        self.check(len(seen) == gram.size, f"Incomplete Gram export: {d}")
        self.close(gram, gram.transpose(0, 2, 1), f"Gram symmetry {d}")
        for j, g in enumerate(gram):
            self.check(np.linalg.eigvalsh(g).min() >= -1e-10 * max(1, np.linalg.norm(g)),
                       f"Image Gram not PSD at source {j+1}: {d}")
            for p, m in enumerate(matrices):
                captured = float(np.vdot(m[:, j], m[:, j]).real)
                self.check(captured <= g[p, p] + 2e-7 * max(1, g[p, p]), f"Capture > image norm: {d}")
        for side, en in (("source", se), ("target", te)):
            gap = float(en[-1] - en[-2])
            if side + "_terminal_gap" in meta:
                self.close(gap, meta[side + "_terminal_gap"], f"Terminal gap {side} {d}")
            full = len(en) == meta.get(side + "_dim", -1)
            fe,fc=self.states(d/(side+"_full_states.csv"))
            selected=meta[side+"_selected_indices"]
            self.check(meta[side+"_full_count"]==len(fe),"Wrong full producer count")
            self.check(min(meta[side+'_producer_nev'],meta[side+'_dim'])<=meta[side+'_actual_requested']<=len(fe),'Producer minimum/request/full-count mismatch')
            if meta['N']==12:self.check(meta[side+'_producer_nev'] in (24,40),'N12 producer minimum was relabelled')
            self.check(selected==list(range(1,len(en)+1)),"Source view must preserve contiguous original indices")
            self.check(np.array_equal(en,fe[np.array(selected)-1]),"Selected energies differ from exact original indexed rows")
            actual_c2=sc if side=="source" else tc
            self.check(np.array_equal(actual_c2,fc[np.array(selected)-1]),"Selected view Casimirs")
            viewsha=hashlib.sha256((meta[side+"_sha"]+'|'+','.join(map(str,selected))).encode()).hexdigest()
            self.check(meta[side+"_view_sha"]==viewsha,"Explicit view hash mismatch")
            self.check(meta[side+"_view_complete"]==full,"False complete-Hilbert view")
            self.check(meta[side+"_full_complete"]==(len(fe)==meta[side+"_dim"]),"False complete producer window")
            tol=float(meta[side+"_view_boundary_tolerance"])
            self.close(tol,max(1e-6,10*meta[side+'_full_max_h']),'Full-window residual-aware cluster tolerance',atol=1e-15,rtol=1e-12)
            self.check(0<=meta[side+'_full_max_h']<=1e-6 and 0<=meta[side+'_full_max_c2']<=1e-6,'Full producer diagnostic gate')
            if meta[side+"_view_kind"]=="source_prefix_closed_cluster":
                self.check(meta[side+"_minimum_count"]==10,"Changed source-prefix definition")
                n=min(10,meta[side+"_dim"])
                self.check(len(fe)>=n,"Missing source prefix")
                while n<len(fe) and fe[n]-fe[n-1]<=tol:n+=1
                self.check(n==len(en),"Boundary-degeneracy completion differs")
                self.check(n<len(fe) or full,"Unclosed source prefix reaches producer frontier")
                boundary=math.inf if full else float(fe[n]-fe[n-1])
            else:
                self.check(meta[side+"_view_kind"]=="full_target" and len(en)==len(fe),"Truncated target view")
                self.check(gap>tol or full,"Unverified full-target terminal gap")
                boundary=math.inf if full else gap
            self.close(meta[side+"_view_boundary_gap"],boundary,"View boundary gap")
            for residual in ("max_h", "max_c2"):
                if side + "_" + residual in meta:
                    value = meta[side + "_" + residual]
                    self.check(math.isfinite(value) and 0 <= value <= 1e-6, f"Residual gate {side} {residual}: {d}")
        if "strict_lowering_energy_atol" in meta:
            energy_atol = max(1e-8, 10 * (meta["source_max_h"] + meta["target_max_h"]))
            self.close(meta["strict_lowering_energy_atol"], energy_atol, f"Residual-aware lowering tolerance {d}",
                       atol=1e-15, rtol=1e-12)
            frontier_padding = energy_atol
        else:
            # Historical smoke exports predate the cross-run residual guard.
            self.check(meta["N"] != 12, f"N12 export lacks residual-aware energy guard: {d}")
            energy_atol, frontier_padding = 1e-10, 0.0
        return dict(meta=meta, li=li, lf=lf, se=se, sc=sc, te=te, tc=tc, M=matrices, G=gram, dir=d,
                    energy_atol=energy_atol, frontier_padding=frontier_padding)

    def calibration(self, cal, edge):
        c = np.array(cal["coefficients"], dtype=float)
        self.check(c.shape == (2,) and np.all(np.isfinite(c)), "Invalid calibrated coefficients")
        v, s, d = (int(cal[x]) - 1 for x in ("vacuum_index", "singlet_index", "descendant_index"))
        self.check(edge["sc"][v] == edge["sc"][s] == edge["tc"][d] == 0, "Calibration C2 mismatch")
        singlets = np.flatnonzero(edge["sc"] == 0)
        self.check(len(singlets) >= 2 and [v, s] == singlets[:2].tolist(), "Calibration vacuum/S energy ordering")
        self.close(edge["se"][v], cal["vacuum_energy"], "Vacuum calibration energy")
        self.close(edge["te"][d], cal["descendant_energy"], "Descendant calibration energy")
        alpha = 2 / (cal["current_energy"] - edge["se"][v])
        delta = alpha * (edge["se"][s] - edge["se"][v])
        self.close(alpha, cal["alpha_current"], "Current energy scale")
        self.close(delta, cal["delta_s"], "Singlet dimension")
        descendants = np.flatnonzero(edge["tc"] == 0)
        nearest = descendants[np.argmin(abs(edge["te"][descendants] - edge["se"][s] - 1 / alpha))]
        self.check(d == nearest, "Calibration descendant is not the recorded nearest-energy choice")
        self.close(alpha * (edge["te"][d] - edge["se"][s]) - 1,
                   cal["descendant_gap_error"], "Independent derivative gap")
        amps = np.array([m[d, s] for m in edge["M"]])
        self.close(amps.imag, np.zeros(2), "Real calibration amplitudes")
        phase = np.sign(amps.real[np.argmax(abs(amps))])
        self.check(phase != 0 and delta > 0, "Singular/nonpositive calibration")
        self.close(float(np.dot(c, amps.real * phase)), math.sqrt(2 * delta), "Generator calibration constraint")
        g = edge["G"][v]
        leakage = float(c @ g @ c)
        self.close(leakage, cal["vacuum_leakage"], "Calibrated vacuum Gram leakage", atol=2e-7)
        self.check(leakage >= -2e-7, "Negative vacuum leakage beyond roundoff")
        # Independently test stationary minimum along the constraint's null direction.
        a = amps.real * phase
        z = np.array([-a[1], a[0]]) / np.linalg.norm(a)
        stationarity = float(z @ g @ c)
        self.check(abs(stationarity) <= 2e-7 * max(1, np.linalg.norm(g) * np.linalg.norm(c)),
                   "Generator is not a stationary constrained vacuum-leakage fit")
        return c

    def mu_diagnostic(self, cal, edge, coeff):
        if "same_L_mu_diagnostic" not in cal:
            return
        b = self.matrix(edge["dir"] / "basis_overlap.csv", edge["M"][0].shape)
        m = sum(c * x for c, x in zip(coeff, edge["M"]))
        rotation = math.sqrt(edge["li"] * (edge["li"] + 1))
        mu = np.vdot(b, m) / max(float(np.vdot(b, b).real), np.finfo(float).eps) / rotation
        self.close(mu.imag, 0., "Real rotation ambiguity coefficient")
        shifted = m - mu * rotation * b
        diag = cal["same_L_mu_diagnostic"]
        self.close(mu.real, diag["fitted_mu_identity_component"], "Basis-aware rotation ambiguity fit")
        saved = self.matrix(self.root / "exports" / f"same_L{edge['li']}_mu_subtracted.csv", m.shape)
        self.close(saved, shifted, "Expanded-target mu subtraction with B=T†S")
        lower = edge["te"][:, None] < edge["se"][None, :] - edge["energy_atol"]
        error = float(np.linalg.norm((m - shifted) * lower))
        self.close(error, diag["lowering_shift_error"], "Rotation subtraction leaves lowering unchanged")
        self.check(error < 1e-5 * max(float(np.linalg.norm(m)), 1), "Rotation overlap contaminates distinct-energy lowering")
        if "nonlowering_residual_norm" in diag:
            self.close(np.linalg.norm(shifted * ~lower), diag["nonlowering_residual_norm"], "Nonlowering mu diagnostic")

    def channels(self, directory, edges, li, cal, coeff, current=False):
        prefix = "current" if current else "main"
        groups = sorted((directory / "exports").glob("C2_*" if current else f"projection_L{li}_C2_*"))
        self.check(bool(groups), f"No channel status exports for {prefix} L{li}")
        base = edges[0]
        for e in edges:
            self.close(e["se"], base["se"], "Component source energies")
            self.check(np.array_equal(e["sc"], base["sc"]), "Component source Casimirs differ")
            self.check(e["meta"]["source_sha"] == base["meta"]["source_sha"] and e["meta"]["source_view_sha"]==base["meta"]["source_view_sha"], "Component source payload/view SHA differs")
        required = [1] if li == 0 else [li - 1, li, li + 1]
        missing_angles = sorted(set(required) - {e["lf"] for e in edges})
        ceiling = min(math.inf if e["meta"]["target_view_complete"] else float(e["te"][-1])-e["frontier_padding"] for e in edges)
        state_file = directory / ("current_sector_KK_states.csv" if current else f"kk_L{li}_states.csv")
        exported = self.rows(state_file)
        valid_ids = set()
        observed_c2 = set()
        for group in groups:
            st = self.toml(group / "status.toml")
            c2 = int(st["C2"]); observed_c2.add(c2)
            allids = np.flatnonzero(base["sc"] == c2)
            # Both adapters subtract the residual-aware padding from the target
            # frontier. The main adapter additionally keeps a 1e-8 source margin;
            # current_kk uses the already padded frontier directly.
            source_margin = 0.0 if current and "strict_lowering_energy_atol" in base["meta"] else 1e-8
            ids = allids[base["se"][allids] < ceiling - source_margin]
            excluded = np.setdiff1d(allids, ids)
            self.check(st["source_indices"] == (ids + 1).tolist(), f"Wrong guarded IDs: {group}")
            self.check(st["excluded_source_indices"] == (excluded + 1).tolist(), f"Wrong excluded IDs: {group}")
            self.close(st.get("global_ceiling", st.get("global_frontier")), ceiling, f"Global frontier {group}")
            self.check(sorted(st["missing_target_L"]) == missing_angles, f"Angular closure status mismatch: {group}")
            result_available = not missing_angles and len(ids) > 0
            self.check((group / "K2.csv").exists() == result_available, f"Missing/spurious K2 result: {group}")
            if not result_available:
                continue
            valid_ids.update(ids.tolist())
            k2 = np.zeros((len(ids), len(ids)), dtype=complex)
            empty_c2 = []
            for e in edges:
                ti = np.flatnonzero(e["tc"] == c2)
                if not len(ti):
                    empty_c2.append(e["lf"])
                m = sum(c * x[np.ix_(ti, ids)] for c, x in zip(coeff, e["M"]))
                lower = e["te"][ti, None] < base["se"][None, ids] - e["energy_atol"]
                k = m * lower
                k2 += (2 * e["lf"] + 1) / (2 * li + 1) * (k.conj().T @ k)
            saved = self.matrix(group / "K2.csv", k2.shape)
            self.close(saved, k2, f"Independent weighted lowering Gram {group}")
            vals, vecs = np.linalg.eigh(k2)
            self.check(vals.min() >= -1e-8, f"K2 not PSD: {group}")
            vr = self.rows(group / "k2_values.csv")
            self.close(np.array([float(r["K2"]) for r in vr]), vals, f"K2 spectrum {group}")
            low = vals <= float(cal["threshold"])
            expected_status = ("finite_N_KK_candidates" if current else "finite_window_KK_candidates") if low.any() else "no_mode_below_threshold"
            self.check(st["status"] == expected_status, f"Low-K2 status mismatch: {group}")
            q = self.matrix(group / "Q.csv", (len(ids), int(low.sum())))
            self.close(q.conj().T @ q, np.eye(low.sum()), f"Q orthonormality {group}")
            self.close(q @ q.conj().T, vecs[:, low] @ vecs[:, low].conj().T, f"Low-K2 subspace {group}")
            if q.shape[1]:
                self.check(all(q[np.argmax(abs(q[:, j])), j].real >= -1e-12 for j in range(q.shape[1])),
                           f"Q phase pivot mismatch: {group}")
            hq = base["se"][ids, None] * q
            energies = np.diag(q.conj().T @ hq).real
            self.close(q.conj().T @ hq, np.diag(energies), f"Projected H diagonalization {group}")
            residual = np.linalg.norm(hq - q * energies[None, :], axis=0)
            rr = sorted((r for r in exported if int(r["C2"]) == c2), key=lambda r: int(r["projected_index"]))
            self.close([float(r["energy"]) for r in rr], energies, f"Projected energies {group}")
            self.close([float(r.get("energy_mixing_residual", r.get("energy_residual"))) for r in rr], residual,
                       f"Projected H mixing residual {group}")
            for r, en in zip(rr, energies):
                self.close(float(r["Delta_current_scaled"]), cal["alpha_current"] * (en - cal["vacuum_energy"]), "Projected Delta")
                self.close(float(r["global_guard_margin"]), ceiling - base["se"][ids].max(), "Closure margin")
                if "globally_guarded_empty_target_L" in r:
                    actual = [int(x) for x in r["globally_guarded_empty_target_L"].split(";") if x]
                    self.check(actual == empty_c2, "Certified empty-C2 target report mismatch")
            if current:
                self.check(st["globally_guarded_empty_C2_L"] == empty_c2, "Current certified empty-C2 report mismatch")
            self.projections[(prefix, li, c2)] = dict(ids=ids, Q=q, energy=energies, residual=residual)
        self.check(observed_c2 == set(base["sc"].tolist()), f"Missing Casimir channel status: {prefix} L{li}")
        self.coverage.append(dict(sector=prefix, L=li, source_count=len(base["se"]),
                                  certified_source_count=len(valid_ids),
                                  excluded_source_indices=[i + 1 for i in range(len(base["se"])) if i not in valid_ids]))
        if current:
            raw = self.rows(directory / "raw_source_states.csv")
            self.check(len(raw) == len(base["se"]), "Current raw-state report incomplete")
            for i, r in enumerate(raw):
                self.check(int(r["index"]) == i + 1, "Current raw-state index mismatch")
                self.close(float(r["energy"]), base["se"][i], "Current raw-state energy")
                c2 = int(round(float(r["C2"])))
                if i in valid_ids:
                    group = directory / "exports" / f"C2_{c2}"
                    p = self.projections[(prefix, li, c2)]
                    pos = np.flatnonzero(p["ids"] == i).item()
                    matrix = self.matrix(group / "K2.csv", (len(p["ids"]), len(p["ids"])))
                    self.close(float(r["lowering_K2_diagonal"]), matrix[pos, pos], "Current raw-state K2 diagonal")
                else:
                    self.check(r["lowering_K2_diagonal"] == "unavailable", "Uncovered current source given numerical K2")

    def ope(self, root, e0, e2, cal):
        source = {0: (e0["se"], e0["sc"]), 2: (e2["te"], e2["tc"])}
        m, a = e0["M"][0], e2["M"][0]
        self.check(e0["meta"]["source_sha"] == e0["meta"]["target_sha"], "OPE rank0 basis differs")
        self.close(m, m.conj().T, "Raw Gamma2 Hermiticity")
        files = sorted(root.glob("ope_*.csv"))
        self.check(bool(files), "No OPE estimates exported")
        exported_labels = {p.stem.removeprefix("ope_") for p in files}
        self.check("raw" in exported_labels, "Raw OPE export missing")
        usable_scalar = all(("main", 0, c) in self.projections and
                            self.projections[("main", 0, c)]["Q"].shape[1] > 0 for c in (0, 2))
        if usable_scalar:
            self.check("projected_scalar_raw_spin2" in exported_labels, "Projected-scalar OPE export missing")
            if any(k[0] == "main" and k[1] == 2 for k in self.projections):
                self.check("projected_all" in exported_labels, "Fully projected OPE export missing")
        for file in files:
            label = file.stem.removeprefix("ope_")
            bases = {}; qs = {}; basis_rows = {}
            for l in (0, 2):
                br = self.rows(root / "exports" / f"ope_{label}_basis_L{l}.csv")
                basis_rows[l] = br
                if not br:
                    qs[l] = np.zeros((len(source[l][0]), 0), dtype=complex); bases[l] = {}; continue
                q = self.matrix(root / "exports" / f"ope_{label}_Q{l}.csv", (len(source[l][0]), len(br)))
                qs[l] = q
                self.close(q.conj().T @ q, np.eye(len(br)), f"OPE basis orthonormality {label} L{l}")
                bases[l] = {r["label"]: j for j, r in enumerate(br)}
                self.check(len(bases[l]) == len(br), "Duplicate OPE basis label")
                for j, r in enumerate(br):
                    c2 = int(r["C2"])
                    self.close(np.sum(abs(q[:, j]) ** 2 * source[l][1]), c2, "OPE basis C2 expectation")
                    self.close(q[source[l][1] != c2, j], np.zeros(np.sum(source[l][1] != c2)), "OPE C2 leakage")
                    en = float(np.vdot(q[:, j], source[l][0] * q[:, j]).real)
                    self.close(en, float(r["energy"]), "OPE basis energy")
                    self.close(np.linalg.norm((source[l][0] - en) * q[:, j]), float(r["energy_mixing_residual"]), "OPE basis H residual")
                    if r["label"].startswith("raw_"):
                        expected = np.eye(len(source[l][0]))[:, int(r["label"].split("_")[1]) - 1]
                        self.close(q[:, j], expected, "Raw OPE source basis")
                    else:
                        pj = int(r["label"].split("_")[-1]) - 1
                        p = self.projections[("main", l, c2)]
                        expected = np.zeros(len(source[l][0]), dtype=complex)
                        expected[p["ids"]] = p["Q"][:, pj]
                        self.close(q[:, j], expected, "OPE basis linked to independently verified KK Q")
            projected_m = qs[0].conj().T @ m @ qs[0]
            self.close(self.matrix(root / "exports" / f"ope_{label}_rank0.csv", projected_m.shape), projected_m,
                       f"Independent Q0† M0 Q0 {label}")
            projected_a = qs[2].conj().T @ a @ qs[0]
            if qs[2].shape[1]:
                self.close(self.matrix(root / "exports" / f"ope_{label}_rank2.csv", projected_a.shape), projected_a,
                           f"Independent Q2† M2 Q0 {label}")
            st = self.toml(root / f"ope_{label}.toml")
            vi, pi = bases[0][st["vacuum"]], bases[0][st["phi"]]
            def role_indices(l, c2):
                return sorted((j for j, r in enumerate(basis_rows[l]) if int(r["C2"]) == c2),
                              key=lambda j: float(basis_rows[l][j]["energy"]))
            singlets, phis = role_indices(0, 0), role_indices(0, 2)
            tensors, stresses = role_indices(0, 5), role_indices(2, 0)
            self.check(bool(singlets) and bool(phis) and vi == singlets[0] and pi == phis[0],
                       "Vacuum/phi role selection mismatch")
            denom = abs(projected_m[pi, vi])
            self.check(denom > 1e-12, "Zero density normalization")
            self.close(denom, st["normalization"], f"Independent vacuum-to-phi normalization {label}")
            factors = {"phi_phi_S": 1., "phi_phi_T14": math.sqrt(5) / 2,
                       "phi_phi_stress": math.sqrt(15 / 8)}
            expected_roles = {}
            if len(singlets) >= 2:
                expected_roles["phi_phi_S"] = (0, singlets[1], 0, pi)
            if tensors:
                expected_roles["phi_phi_T14"] = (0, tensors[0], 0, pi)
            if stresses:
                expected_roles["phi_phi_stress"] = (0, pi, 2, stresses[0])
            estimate_rows = self.rows(file)
            self.check(len(estimate_rows) == len(expected_roles) and {r["channel"] for r in estimate_rows} == set(expected_roles),
                       "Missing/duplicate supported OPE channel")
            for r in estimate_rows:
                channel = r["channel"]
                self.check(channel in factors, f"Unsupported channel: {channel}")
                sl, tl, op = (0, 2, projected_a) if channel == "phi_phi_stress" else (0, 0, projected_m)
                si, ti = bases[sl][r["source_state"]], bases[tl][r["target_state"]]
                self.check((sl, si, tl, ti) == expected_roles[channel], "OPE role selection mismatch")
                for side, l, i in (("source", sl, si), ("target", tl, ti)):
                    self.close(float(r[side + "_energy"]), float(basis_rows[l][i]["energy"]), "OPE role energy")
                    self.check(int(r[side + "_C2"]) == int(basis_rows[l][i]["C2"]), "OPE role C2")
                    self.close(float(r[side + "_energy_mixing_residual"]),
                               float(basis_rows[l][i]["energy_mixing_residual"]), "OPE role mixing residual")
                amp = op[ti, si]
                self.close(amp, complex(float(r["signed_amplitude_arbitrary_state_phase"])), "OPE signed amplitude in exported gauge")
                self.close(float(r["factor"]), factors[channel], "Paper normalization factor")
                self.close(float(r["phi_normalization"]), denom, "OPE common denominator")
                self.close(float(r["finite_N_estimate"]), factors[channel] * abs(amp) / denom, "Independently normalized OPE")
                self.check("finite_N" in r["status"] and "not_certified_CFT" in r["status"], "Overstated OPE status")

    def run(self, current=None, require_all=False):
        profile=self.toml(self.profile_path)
        self.check(profile["schema"]=="tuned-postprocess-v1" and profile["source_minimum_count"]==10,"Wrong explicit postprocess profile")
        self.check(profile["g"]==(1.0092383457693275 if profile["N"]==12 else .95),"Old/unapproved g profile")
        self.check(profile["N"] in (4,6,8,12),"Unsupported N profile")
        self.check(profile["package_sha256"]=="673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1" and profile["comp_operator_sha256"]=="93765825d833e466eddbb067b9a3548eb1f9d1fb8f85cf6891d99ccb5f3ce600","Wrong package/operator profile")
        cal = self.toml(self.root / "calibration.toml")
        cov = self.toml(self.root / "coverage.toml")
        views=self.toml(self.root/'source_views.toml')
        self.check(cal["N"] == cov["N"] and cal["g"] == cov["g"], "Coverage/calibration model mismatch")
        self.check(cal['N']==profile['N']==views['N'] and cal['g']==profile['g']==views['g'],"Profile/source-view N/g mismatch")
        self.check(cal['source_run_sha']==cov['source_run_sha']==views['source_run_sha'],"Mixed new source-run provenance")
        self.check(cov['source_package_sha']==profile['package_sha256'] and cov['comp_operator_sha']==profile['comp_operator_sha256'],"Loaded source/profile mismatch")
        self.check(cov['profile_sha256']==views['profile_sha256']==hashlib.sha256(self.profile_path.read_bytes()).hexdigest(),"Wrong profile digest")
        edges = {}
        for p in sorted((self.root / "exports").glob("kk_L*_L*")):
            e = self.edge(p); edges[(e["li"], e["lf"])] = e
            self.check(e["meta"]["N"] == cal["N"] and e["meta"]["g"] == cal["g"], "Edge model mismatch")
            self.check(e['meta']['producer_runner_sha']==profile['spectrum_runner_sha256'] and e['meta']['source_run_sha']==cal['source_run_sha'],'Edge producer/profile identity mismatch')
        coeff = self.calibration(cal, edges[(0, 1)])
        conjugacy=self.toml(self.root/'reduced_conjugacy.toml')
        for label,pair,factor in (('L0_L1',((0,1),(1,0)),math.sqrt(3)),('L1_L2',((1,2),(2,1)),math.sqrt(5/3))):
            if pair[1] not in edges:continue
            f,r=(edges[k] for k in pair);record=conjugacy[label]
            self.close(record['factor'],factor,'Reduced conjugacy factor')
            eligible=f['meta']['source_sha']==r['meta']['target_sha'] and f['meta']['target_sha']==r['meta']['source_sha']
            if eligible:
                ri=[r['meta']['target_selected_indices'].index(i) for i in f['meta']['source_selected_indices']]
                fi=[f['meta']['target_selected_indices'].index(i) for i in r['meta']['source_selected_indices']]
                errors=[float(np.linalg.norm(mr[ri,:]+factor*mf[fi,:].conj().T)) for mf,mr in zip(f['M'],r['M'])]
                self.check(record['status']=='passed_common_original_indices' and max(errors)<1e-7,'Common-index reduced conjugacy failed')
                self.close(record['errors'],errors,'Independent common-index conjugacy errors')
                self.check(record['forward_target_rows']==[i+1 for i in fi] and record['reverse_target_rows']==[i+1 for i in ri],'Conjugacy index map mismatch')
            else:
                self.check(record['status']=='ineligible_different_target_eigenbasis_payloads','Different gauges claimed index-identical')
                self.notes.append(label+': reverse raw-index check ineligible for independently solved target payloads; no gauge equivalence claimed.')
        self.mu_diagnostic(cal, edges[(1, 1)], coeff)
        for li in (0, 1, 2):
            component = sorted((e for (s, _), e in edges.items() if s == li), key=lambda e: e["lf"])
            if component:
                self.channels(self.root, component, li, cal, coeff)
        e0 = self.edge(self.root / "exports" / "gamma2_L0_L0", kind="gamma2")
        e2 = self.edge(self.root / "exports" / "gamma2_L0_L2", kind="gamma2")
        for e in (e0,e2):
            self.check(e['meta']['N']==cal['N'] and e['meta']['g']==cal['g'] and e['meta']['source_run_sha']==cal['source_run_sha'] and e['meta']['producer_runner_sha']==profile['spectrum_runner_sha256'],'Gamma2 producer/profile mismatch')
        self.check(e0['meta']['source_view_sha']==e0['meta']['target_view_sha']==e2['meta']['source_view_sha']==edges[(0,1)]['meta']['source_view_sha'],'Raw Gamma2/scalar KK views differ')
        self.check(e2['meta']['target_view_sha']==views['views']['s0_s0_L2']['view_sha256'],'Gamma2 spin2 source view differs')
        norm=self.toml(self.root/'normalization.toml')
        self.check(norm['N']==cal['N'] and norm['g']==cal['g'] and norm['R2']==norm['radius_squared']==cal['N'],'Normalization N/g/radius mismatch')
        self.check(norm['source_run_sha']==cal['source_run_sha'] and norm['source_sha']==e0['meta']['source_sha'] and norm['target_sha']==e0['meta']['target_sha'],'Normalization source identity mismatch')
        self.check(norm['source_indices']==e0['meta']['source_selected_indices'] and norm['target_indices']==e0['meta']['target_selected_indices'],'Normalization selected indices mismatch')
        vacuum=np.flatnonzero(e0['sc']==0)[0];phi=np.flatnonzero(e0['sc']==2)[0];tensor=np.flatnonzero(e0['sc']==5)[0]
        self.close(norm['density_normalization'],abs(e0['M'][0][phi,vacuum]),'Raw normalization receipt replay')
        self.close(norm['phi_energy'],e0['se'][phi],'New phi anchor');self.close(norm['tensor_energy'],e0['se'][tensor],'New T14 anchor')
        self.close(norm['current_energy'],cal['current_energy'],'New current anchor')
        self.ope(self.root, e0, e2, cal)
        if not any(x["sector"] == "main" and x["L"] == 2 for x in self.coverage):
            self.coverage.append(dict(sector="main", L=2, source_count=len(e2["te"]), certified_source_count=0,
                                      excluded_source_indices=list(range(1, len(e2["te"]) + 1))))
        if current:
            ccov = self.toml(current / "coverage.toml")
            self.check(ccov["N"] == cal["N"] and ccov["g"] == cal["g"], "Current model mismatch")
            self.check(ccov["calibration_sha"] == hashlib.sha256((self.root / "calibration.toml").read_bytes()).hexdigest(),
                       "Current uses different scalar calibration")
            ces = [self.edge(current / "exports" / f"L1_to_L{lf}", li=1, lf=lf) for lf in (0, 1, 2)]
            self.check(all(e['meta']['producer_runner_sha']==profile['spectrum_runner_sha256'] and e['meta']['source_run_sha']==cal['source_run_sha'] for e in ces),'Current producer identity mismatch')
            self.channels(current, ces, 1, cal, coeff, current=True)
            self.check(ces[0]["meta"]["source_sha"] == cal["current_sha"], "Current source/scale identity mismatch")
            self.check(ces[0]['meta']['source_view_sha']==cal['current_view_sha'],"Current calibration/view identity mismatch")
            ci = np.flatnonzero(ces[0]["sc"] == 3)
            self.check(len(ci) > 0, "Current sector lacks C2=3 anchor")
            self.close(ces[0]["se"][ci].min(), cal["current_energy"], "Independent current anchor energy")
        else:
            self.notes.append("Selected (0,1),L1 current-sector numerical replay not supplied.")
            count=views['views']['s0_s1_L1']['selected_count']
            self.coverage.append(dict(sector='current',L=1,source_count=count,certified_source_count=0,excluded_source_indices=list(range(1,count+1))))
        complete = all(c["source_count"] == c["certified_source_count"] for c in self.coverage)
        if cal["N"] == 12 and not current:
            complete = False
        if require_all:
            self.check(complete, "Not every original source has certified angular/energy-window closure")
        expected_views={'s0_s0_L0':('main',0),'s0_s0_L1':('main',1),'s0_s0_L2':('main',2),'s0_s1_L1':('current',1)}
        self.check(set(views['views'])==set(expected_views),'Missing/extra source descriptors')
        for name,(sector,ell) in expected_views.items():
            v=views['views'][name]
            rows=[x for x in self.coverage if x['sector']==sector and x['L']==ell]
            if rows:self.check(len(rows)==1 and rows[0]['source_count']==v['selected_count'],'Dynamic source coverage mismatch')
            if sector=='main':e=edges.get((ell,1 if ell in (0,2) else 0))
            else:e=ces[0] if current else None
            if e:
                self.check(v['payload_sha256']==e['meta']['source_sha'] and v['view_sha256']==e['meta']['source_view_sha'] and v['selected_indices']==e['meta']['source_selected_indices'],'Descriptor/edge source mapping differs')
        self.check(views['source_count']==sum(v['selected_count'] for v in views['views'].values()),'Total selected source count mismatch')
        return dict(status="numerical_pass_finite_window_not_CFT", N=cal["N"], g=cal["g"],
                    all_original_sources_covered=complete,all_selected_sources_covered=complete,selected_source_count=views['source_count'],coverage=self.coverage,
                    source_run_sha=cal['source_run_sha'],profile_sha256=hashlib.sha256(self.profile_path.read_bytes()).hexdigest(),
                    checks=self.checks, max_scaled_error=self.max_scaled_error,
                    notes=self.notes, input_sha256=self.files,
                    scope="CSV/TOML algebraic replay; checkpoint eigenvectors, contiguous-lowest solver provenance, parity and CFT interpretation require separate evidence")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument('--profile',type=Path,required=True)
    p.add_argument("--current", type=Path)
    p.add_argument("--require-all-sources", action="store_true")
    p.add_argument("--output", type=Path)
    args = p.parse_args()
    verifier = Verifier(args.root.resolve(),args.profile.resolve())
    try:
        report = verifier.run(args.current.resolve() if args.current else None, args.require_all_sources)
        code = 0
    except (VerificationError, KeyError, ValueError, TypeError, IndexError, OSError, np.linalg.LinAlgError) as e:
        report = dict(status="FAIL", error=str(e), checks=verifier.checks, input_sha256=verifier.files)
        code = 1
    report["verifier_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    text = json.dumps(report, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        if args.output.exists() and args.output.read_text(encoding="utf-8") != text:
            print(f"Refusing to replace a different verifier receipt: {args.output}", file=sys.stderr)
            return 2
        args.output.write_text(text, encoding="utf-8")
    print(json.dumps({k: v for k, v in report.items() if k != "input_sha256"}, indent=2, ensure_ascii=False))
    return code


if __name__ == "__main__":
    raise SystemExit(main())
