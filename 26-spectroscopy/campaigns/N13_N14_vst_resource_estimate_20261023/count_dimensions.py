"""Exact character/segment multiplicity counts only; never constructs a basis or H.

Reuses two existing integer-count algorithms, and cross-checks composite counts
by coupling independently counted two-flavour segment SU(2) multiplets.
"""
from pathlib import Path
import hashlib
import json
import math
import runpy
import tomllib

HERE = Path(__file__).resolve().parent
REPO = Path(r"E:\CodeXFiles\fuzzy sphere计算优化")
CHAR = REPO / ".agent-worktrees/Zhou_v0.0.3/Zhou_v0.0.1/review/n11_n12_dimensions/count_dimensions.py"
SEG = REPO / "ope_route/n11_dimensions.py"
character = runpy.run_path(str(CHAR))
segment = runpy.run_path(str(SEG))


def memory(nbytes):
    return {"bytes": int(nbytes), "GB": nbytes / 10**9, "GiB": nbytes / 2**30}


def segment_counts(n):
    single = segment["single_flavor"](n)
    weight = segment["weight_count"]
    out, summaries = {}, {}
    for spin in (0, 1, 2):
        ne_rows, rows = {}, []
        for ne in range(0, 2 * n + 1, 2):
            def reduced(ell):
                return weight(single, ne, 2 * spin, 2 * ell) - weight(single, ne, 2 * spin + 2, 2 * ell)
            multiplicities = {ell: reduced(ell) - reduced(ell + 1) for ell in range(n * n // 4 + 1)}
            assert min(multiplicities.values()) >= 0
            multiplicities = {ell: count for ell, count in multiplicities.items() if count}
            ne_rows[ne] = multiplicities
            copies = sum(multiplicities.values())
            d0 = weight(single, ne, 0, 0)
            d1 = weight(single, ne, 0, 2)
            rows.append({"ne": ne, "M0_parent_dimension": d0, "M1_parent_dimension": d1,
                         "multiplet_copies": copies, "L_multiplicities": multiplicities,
                         "dense_sts_sts1_bytes": 8 * (d0 + d1) * copies})
        out[spin] = ne_rows
        best = max(rows, key=lambda row: row["M0_parent_dimension"])
        summaries[str(spin)] = {
            "multiplet_copies_all_ne": sum(row["multiplet_copies"] for row in rows),
            "magnetic_state_copies_all_ne": sum((2*l+1)*v for r in ne_rows.values() for l,v in r.items()),
            "largest_parent_M0_dimension": best["M0_parent_dimension"], "largest_parent_ne": best["ne"],
            "dense_sts_sts1_coefficient_storage": memory(sum(row["dense_sts_sts1_bytes"] for row in rows)),
            "largest_dense_parent_matrix": memory(8 * best["M0_parent_dimension"] ** 2),
            "rows": rows,
        }
    return out, summaries


def coupling_dimension(n, segs, sa, sb, ell):
    return sum(ma * mb for ne, left in segs[sa].items()
               for la, ma in left.items() for lb, mb in segs[sb][2*n-ne].items()
               if abs(la-lb) <= ell <= la+lb)


def compute(n):
    assert math.comb(4*n, 2*n) < 2**63, "Existing NumPy character counter needs wider integers"
    tables = character["block_dimensions"](n)
    segs, seg_summary = segment_counts(n)
    definitions = [("scalar_L0", 0, 0, 0), ("current_L1", 0, 1, 1),
                   ("stress_L2", 0, 0, 2), ("optional_firstdesc_L1", 0, 0, 1)]
    blocks = {}
    for name, sa, sb, ell in definitions:
        full = tables[f"({sa},{sb})"][ell]
        assert full == coupling_dimension(n, segs, sa, sb, ell)
        trace = ((-1) ** ell) * sum(count for la,count in segs[sa].get(n, {}).items() if 2*la >= ell) if sa == sb else None
        even = (full + trace) // 2 if trace is not None else None
        odd = (full - trace) // 2 if trace is not None else None
        if trace is not None:
            assert (full + trace) % 2 == 0 and even + odd == full
        active = max(even, odd) if trace is not None else full
        blocks[name] = {
            "sA": sa, "sB": sb, "L": ell, "full_dimension": full,
            "exchange_trace": trace, "exchange_plus_dimension": even, "exchange_minus_dimension": odd,
            "largest_active_dimension_after_exchange": active,
            "one_full_real_vector": memory(8 * full),
            "one_active_real_vector": memory(8 * active),
            "Krylov_vectors_only_full": {str(m): memory(8 * full * m) for m in (18,24,32,48,80)},
            "Krylov_vectors_only_after_exchange": {str(m): memory(8 * active * m) for m in (18,24,32,48,80)},
            "full_dimension_exceeds_Int32_max": full > 2**31-1,
            "production_exchange_map_assert_D_lt_2pow31_passes": full < 2**31 if trace is not None else None,
        }
    return {"N": n, "blocks": blocks, "segments": seg_summary,
            "dense_segment_coefficients_s0_s1": memory(sum(seg_summary[str(s)]["dense_sts_sts1_coefficient_storage"]["bytes"] for s in (0,1))),
            "dense_segment_coefficients_s0_s1_s2": memory(sum(seg_summary[str(s)]["dense_sts_sts1_coefficient_storage"]["bytes"] for s in (0,1,2)))}


def main():
    results = {str(n): compute(n) for n in (6,11,12,13,14)}
    expected_full = {6: (123,315,417,225), 11: (1280172,6295212,6235308,3785172),
                     12: (10806640,55612834,53036905,32155445)}
    order = ["scalar_L0","current_L1","stress_L2","optional_firstdesc_L1"]
    for n, dims in expected_full.items():
        assert tuple(results[str(n)]["blocks"][b]["full_dimension"] for b in order) == dims
    for n, folder in [(6, REPO/"analysis/Nle10_corrected_release_20261019/inputs/physics/N6"),
                      (11, REPO/"analysis/xy_ope_final_20261017/inputs/N11")]:
        sectors = tomllib.loads((folder/"coverage.toml").read_text(encoding="utf-8-sig"))["sectors"]
        for key, expected in [("s0_s0_L0_x1", results[str(n)]["blocks"]["scalar_L0"]["exchange_plus_dimension"]),
                              ("s0_s0_L0_x-1",results[str(n)]["blocks"]["scalar_L0"]["exchange_minus_dimension"]),
                              ("s0_s0_L2_x1",results[str(n)]["blocks"]["stress_L2"]["exchange_plus_dimension"]),
                              ("s0_s1_L1_x0",results[str(n)]["blocks"]["current_L1"]["full_dimension"])]:
            assert sectors[key]["sector_dim"] == expected, (n,key,expected,sectors[key])
    n12_receipt = REPO/"zhou_v0.0.5/n12_gstar_20261008/receipts/selected_g.json"
    actual = json.loads(n12_receipt.read_text())["final"]["targets"]
    for name, key in [("ground","scalar_L0"),("current","current_L1"),("stress","stress_L2")]:
        assert actual[name]["dimension"] == results["12"]["blocks"][key]["full_dimension"]
    report = {
        "schema": "vst-target-character-resource-estimate-v1", "status": "exact_integer_counts_validated",
        "method": "four-flavour Gaussian-binomial weights and triple SU(2) finite differences; independent segment-multiplet coupling sum",
        "exchange_trace_formula": "For sA=sB=0: trace X=(-1)^L sum_(2l>=L) mult(ne=N,s=0,l); odd N has no even-ne self pair and trace is zero",
        "N6_N11_N12_validations_passed": True,
        "counting_sources": [{"path":str(p),"sha256":hashlib.sha256(p.read_bytes()).hexdigest()} for p in (CHAR,SEG)],
        "results": results,
        "production_Krylov_rule": "Tcc v0.2.7 runner.jl: m=min(max(2*k,k+10),100) for k<=90: k8->m18,k12->m24,k24->m48,k40->m80",
        "dense_basis_storage_formula": "8*sum_even_ne[(D_Fock(ne,Lz0,Sz0)+D_Fock(ne,Lz1,Sz0))*sum_l multiplicity(ne,s,l)]. Counts stored dense sts and sts1 arrays, including zero L0 columns in sts1; excludes Basis/config/metadata and build/eigen work arrays.",
        "basis_layout_source": str(REPO/"n12_kk_ope_20261002/vendor/FuzzifiED.jl/src/so3lver/core/seg_space.jl"),
        "basis_layout_evidence": "SegSpace stores sts::Vector{Matrix{Float64}} and sts1 likewise. BuildSegSpaces uses sts=st[:,i_rng], sts1=lp_mat*sts; no N13/N14 arrays were instantiated here.",
        "N12_basis_storage_validation": {
            "DP_s0_GB":results["12"]["segments"]["0"]["dense_sts_sts1_coefficient_storage"]["GB"],
            "DP_s0_s1_s2_GB":results["12"]["dense_segment_coefficients_s0_s1_s2"]["GB"],
            "existing_payload_as_reported_by_parent_GB":{"splitspace0":13.66,"all_segments":49.34},
            "interpretation":"Dense coefficient bytes reproduce rounded observed payload sizes; small remaining differences include metadata/configurations. This validates storage scaling, not peak RSS.",
        },
        "three_scopes": {
            "L0_only": "At supplied bare g: raw gaps for v,S,T only. Need X- for v and X+ for vacuum,S,T. New N has no independently calibrated alpha.",
            "L0_plus_current": "At supplied bare g: calibrated dimensions alpha=2/(EJ-E0). Adds s0_s1_L1, no exchange reduction available in this block.",
            "L0_plus_current_plus_stress": "Retune bare g by stress/current ratio. Adds s0_s0_L2 X+; matching does not itself prove criticality.",
        },
        "limitations": [
            "No N13/N14 physical basis, Hamiltonian, eigenvector or job was constructed/submitted.",
            "Krylov bytes are a lower bound for real active vectors only; exclude returned Ritz vectors, full-space exchange expand/action buffers, basis, segment operators, index maps, assembly workspaces and checkpoint copies.",
            "For current Tcc ExchangeSector, reduced_action still allocates full-length buffers; halving active Krylov length does not halve all memory or matvec cost.",
            "N14 stress full dimension exceeds the explicit D<2^31 guard in production exchange_map; original backend needs index-path review/change before that exchange construction. Nonexchange current CompSpace/Operator indices use Int64; no identical exchange_map gate applies there.",
            "Dense stored basis coefficient counts assume full exported spaces. PH half construction saves diagonalization work but ph_expand materializes partner sts/sts1 arrays; do not automatically halve full splitspace coefficient storage.",
            "Frozen build_segment_spaces builds s0,s1,s2 by default. Only s0 or s0+s1 storage figures assume a bounded runner retains/builds only the required segment spins; they are not the default all-three basis peak.",
            "No peak-RAM or wall-time prediction is certified; operator/cache costs and basis construction can dominate pure Krylov storage.",
        ],
    }
    report["basis_plus_Krylov_storage_floor_scenarios"] = {}
    for n in (13,14):
        r=results[str(n)]
        scenario={}
        for label,basisbytes,active in [
            ("L0_raw_gaps_only",r["segments"]["0"]["dense_sts_sts1_coefficient_storage"]["bytes"],r["blocks"]["scalar_L0"]["largest_active_dimension_after_exchange"]),
            ("fixed_g_calibrated_vst_minimal_s0_s1",r["dense_segment_coefficients_s0_s1"]["bytes"],r["blocks"]["current_L1"]["full_dimension"]),
            ("default_s0_s1_s2_basis_plus_current",r["dense_segment_coefficients_s0_s1_s2"]["bytes"],r["blocks"]["current_L1"]["full_dimension"]),
        ]:
            scenario[label]={str(m):memory(basisbytes+8*active*m) for m in (18,24,32,48,80)}
        report["basis_plus_Krylov_storage_floor_scenarios"][str(n)]=scenario
    out = HERE/"dimensions.json"
    out.write_text(json.dumps(report, ensure_ascii=False, indent=2)+"\n",encoding="utf-8")
    for n in (12,13,14):
        r=results[str(n)]
        print("N",n,"s0_basis_GiB",r["segments"]["0"]["dense_sts_sts1_coefficient_storage"]["GiB"],
              "s01_basis_GiB",r["dense_segment_coefficients_s0_s1"]["GiB"],
              "s012_basis_GiB",r["dense_segment_coefficients_s0_s1_s2"]["GiB"])
        for b in order[:3]:
            q=r["blocks"][b]
            print(b,q["full_dimension"],q["exchange_plus_dimension"],q["exchange_minus_dimension"],
                  "m32_GiB",q["Krylov_vectors_only_after_exchange"]["32"]["GiB"],
                  "m48_GiB",q["Krylov_vectors_only_after_exchange"]["48"]["GiB"])
    print("WROTE",out)


if __name__ == "__main__":
    main()
