#!/usr/bin/env python3
"""Emit immutable, target-blind F/G cache tasks for the registered N6--N10 run.

The plan uses only SO(5) labels and pre-registered energy windows.  It never
accepts a CFT/bootstrapped dimension as a state selector.  N10 references the
existing weight-(1,1) F source/target cache; N6--N9 request exactly the two
charged sectors needed to construct F and its K image, while the zero-weight
pair01_02 and pair07_08 full-spectrum caches supply 0,S,stress and G.
"""
from __future__ import annotations
import argparse, csv, json
from pathlib import Path

V = {6: "-0.8617", 7: "-0.8717", 8: "-0.8904", 9: "-0.9150", 10: "-0.9437"}
W11 = {"F_source": (1, 1, 1), "F_K_target": (1, 1, -1)}
V11 = {"V_source": (-1, -1, 1), "V_K_target": (-1, -1, -1)}
ZERO = {"vacuum_S_stress": (1, 1, 1, 1, 1), "K_partner": (1, 1, 1, 1, -1),
        "T_G": (1, -1, -1, 1, 1), "T_G_partner": (1, -1, -1, 1, -1)}
N10_ROOT = "/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/nm10_ope_block"
N10_FILES = {"F_source": ("weight11_sector_1_states.jls", "e23ee7cdb7aef1e51c48471c7f2a12b83e12b9b548d6334c4682760deb66b1c0"),
             "F_K_target": ("weight11_sector_2_states.jls", "f33ec67bc31a4e4955d3c46b2d044bb269f8523a124d7fe878c3ffaa9db49ce9")}
V7_PAIR13_ROOT = "/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/clusterseu_prod_20260905_dqcp_full_spectrum_kk_v7"
N9_PHI00 = (f"{V7_PAIR13_ROOT}/nm9/shards/n9_pair_13_14/cache/Pm1_Z11_Xm1_Ry1_states.jls",
            "52aace71f2d063a79887341f6b64b76d2ff2159457f7c605e13d1cd87d539b5e",
            "30464d181b2e9a2fff6301b577279218fcfff62fe974b4b828aa8a331b81fb64")
PHI00 = {
    6: ("/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/clusterseu_prod_20260905_dqcp_full_spectrum_cache_v5/nm6/shards/n6_pair_13_14/cache/Pm1_Z11_Xm1_Ry1_states.jls",
        "57e93690135061e0b6c632c0d5f4ce7980aa60e1be62fe8cbf3f6eafe20564b7", "d8e544241048adfcb1dc61eb2b529772c1420be2c42207f3e9c32c23fbbb3cb5"),
    7: ("/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/clusterseu_prod_20260905_dqcp_full_spectrum_cache_v4/nm7/shards/n7_pair_13_14/cache/Pm1_Z11_Xm1_Ry1_states.jls",
        "7e1fe5d4dc1ae0d00f8abf46854f82840fb2c47955d4ed0aacd9af67ece3f330", "5ddcd42d1090160588755444dc5b8fb0d9dc82031b6ac8d4e67587c4a5062396"),
    8: ("/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/clusterseu_prod_20260905_dqcp_full_spectrum_cache_v4/nm8/shards/n8_pair_13_14/cache/Pm1_Z11_Xm1_Ry1_states.jls",
        "e79d6186165d2a1fb0e5786bacce8d58e53fff8decbab1df78e388589a2d54cb", "ee0608669a0655b7c649956dce6defeb81d855194befc7c81f6bf31fb1f5f95a"),
    9: N9_PHI00,
}

def records(n: int):
    out=[]
    for role, labels in ZERO.items():
        out.append(dict(nm=n, task_kind="reuse_full_spectrum_kk", role=role,
            labels=";".join(map(str,labels)), source_count=72, target_count=72,
            operator_mapping="K_l1_between_Ry_plus_minus", selected_by="K2_then_energy_ordinal_within_fixed_SO5_spin"))
    for role, labels in W11.items():
        # The frozen N10 charged-sector diagnostics contain 50 vectors per
        # endpoint.  The 72-vector count belongs only to full-spectrum zero
        # caches; never conflate the two cache contracts.
        endpoint_count = 50 if n == 10 else 72
        row=dict(nm=n, task_kind="reuse_cached_weight11" if n==10 else "compute_weight11_cache",
            role=role, labels=";".join(map(str,labels)), source_count=endpoint_count, target_count=endpoint_count,
            operator_mapping="K_l1_between_weight11_Ry_plus_minus", selected_by="K2_then_energy_ordinal_within_C2_5_spin0")
        if n==10:
            f,h=N10_FILES[role]; row.update(cache_path=f"{N10_ROOT}/{f}",cache_sha256=h)
        else:
            row.update(cache_path="PENDING_NEW_CREATE_ONLY_CACHE",cache_sha256="PENDING_AFTER_PRODUCER")
        out.append(row)
    # N9 full-spectrum pair01/07 supplies only zero-weight legs.  The phi
    # charged endpoints (historical sectors 7/8) and phi00 must be separate
    # shards; they are never inferred from a zero cache or an energy match.
    if n <= 9:
        for role, labels in V11.items():
            out.append(dict(nm=n, task_kind="compute_weight11_cache", endpoint_pair="V_07_08",
                role=role, labels=";".join(map(str,labels)), source_count=72,target_count=72,
                operator_mapping="K_l1_between_phi11_Ry_plus_minus", selected_by="K2_then_energy_ordinal_within_C2_2_spin0",
                cache_path="PENDING_NEW_CREATE_ONLY_CACHE",cache_sha256="PENDING_AFTER_PRODUCER"))
        path,digest,metadata = PHI00[n]
        out.append(dict(nm=n, task_kind="reuse_full_spectrum_kk", endpoint_pair="pair_13_14", role="phi00",
            labels="-1;1;1;-1;1",source_count=72,target_count=0,
            operator_mapping="phi00_v7_pair13_cache_reuse",selected_by="fixed_SO5_labels_then_energy_ordinal",
            cache_path=path,cache_sha256=digest,metadata_sha256=metadata))
    out.append(dict(nm=n, task_kind="contract_FG", role="F_G_cross_checks",
        labels="F_source=1;1;1|F_K_target=1;1;-1|G=zero_pair07_08",
        source_count=1,target_count=1,operator_mapping="F:zero_to_weight11; G:zero_preserving; F_dagger:weight11_to_zero",
        selected_by="projected_state_ids_only; no_target_proximity"))
    return out

def main(argv=None):
    p=argparse.ArgumentParser(); p.add_argument("--output",type=Path,required=True); p.add_argument("--receipt",type=Path,required=True)
    a=p.parse_args(argv); a.output.parent.mkdir(parents=True,exist_ok=True)
    if a.output.exists() or a.receipt.exists(): raise SystemExit("create-only output exists")
    rows=[r for n in V for r in records(n)]
    with a.output.open("x",newline="",encoding="utf-8") as h:
        w=csv.DictWriter(h,fieldnames=sorted({k for r in rows for k in r}),lineterminator="\n"); w.writeheader(); w.writerows(rows)
    a.receipt.write_text(json.dumps({"protocol_id":"dqcp-vst-blind-comparison/v1","N_values":list(V),"couplings":V,"state_selection":"SO5/K2/ordinal only","n10_existing_weight11":N10_FILES},sort_keys=True,indent=2)+"\n",encoding="utf-8")
if __name__=="__main__": main()
