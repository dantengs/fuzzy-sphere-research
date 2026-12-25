#!/usr/bin/env python3
"""Create the exact source allowlist consumed by ResearchCluster full-KK jobs."""
from __future__ import annotations
import argparse, hashlib
from pathlib import Path

FILES = (
    "Project.toml",
    "Manifest.toml",
    "dqcp_analysis/dqcp_full_spectrum_kk_contract_20260905_v1.jl",
    "dqcp_analysis/dqcp_full_spectrum_kk_shard_20260905_v1.jl",
    "dqcp_analysis/validate_dqcp_full_spectrum_kk_20260905_v1.py",
    "dqcp_analysis/merge_dqcp_full_spectrum_kk_20260905_v1.py",
    "dqcp_analysis/validate_dqcp_full_spectrum_kk_merge_20260905_v1.py",
    "dqcp_analysis/postprocess_dqcp_full_spectrum_kk_20260905_v1.py",
    "dqcp_analysis/build_dqcp_full_spectrum_kk_plan_20260905_v1.py",
    "dqcp_analysis/build_dqcp_full_kk_cache_index_20260905_v1.py",
    "dqcp_analysis/build_dqcp_full_kk_deployment_manifest_20260905_v1.py",
    "dqcp_analysis/prepare_dqcp_full_kk_plans_20260905_v1.sh",
    "dqcp_analysis/clusterseu_20260905_submit_dqcp_full_kk_v1.sh",
    "dqcp_analysis/clusterseu_20260905_dqcp_full_kk_common_v1.sh",
    "dqcp_analysis/clusterseu_20260905_dqcp_full_kk_n6_v1.slurm.sh",
    "dqcp_analysis/clusterseu_20260905_dqcp_full_kk_n7_v1.slurm.sh",
    "dqcp_analysis/clusterseu_20260905_dqcp_full_kk_n8_v1.slurm.sh",
    "dqcp_analysis/clusterseu_20260905_dqcp_full_kk_n9_v1.slurm.sh",
    "dqcp_analysis/clusterseu_20260905_dqcp_full_kk_n10_light_v1.slurm.sh",
    "dqcp_analysis/clusterseu_20260905_dqcp_full_kk_n10_heavy_pilot_v1.slurm.sh",
    "dqcp_analysis/clusterseu_20260905_dqcp_full_kk_merge_v1.slurm.sh",
    "dqcp_analysis/clusterseu_20260905_dqcp_full_kk_validate_merge_v1.slurm.sh",
    "dqcp_analysis/clusterseu_20260905_dqcp_full_kk_postprocess_v1.slurm.sh",
    "dqcp_analysis/full_spectrum_inputs_20260905_v1/n6_spectrum.csv",
    "dqcp_analysis/full_spectrum_inputs_20260905_v1/n6_spectrum_sector_states.csv",
    "dqcp_analysis/full_spectrum_inputs_20260905_v1/n7_spectrum.csv",
    "dqcp_analysis/full_spectrum_inputs_20260905_v1/n7_spectrum_sector_states.csv",
    "dqcp_analysis/full_spectrum_inputs_20260905_v1/n8_spectrum.csv",
    "dqcp_analysis/full_spectrum_inputs_20260905_v1/n8_spectrum_sector_states.csv",
    "dqcp_analysis/full_spectrum_inputs_20260905_v1/n6_existing_channel_diagnostics.csv",
    "dqcp_analysis/full_spectrum_inputs_20260905_v1/n7_existing_channel_diagnostics.csv",
    "dqcp_analysis/full_spectrum_inputs_20260905_v1/n8_existing_channel_diagnostics.csv",
    "dqcp_analysis/full_spectrum_inputs_20260905_v1/n6_n8_existing_171_classified.csv",
    "dqcp_analysis/full_spectrum_inputs_20260905_v1/existing_queue_n6/raw_level_metrics.csv",
    "dqcp_analysis/full_spectrum_inputs_20260905_v1/existing_queue_n6/k2_modes.csv",
    "dqcp_analysis/full_spectrum_inputs_20260905_v1/existing_queue_n6/channel_diagnostics.csv",
    "dqcp_analysis/full_spectrum_inputs_20260905_v1/existing_queue_n7/raw_level_metrics.csv",
    "dqcp_analysis/full_spectrum_inputs_20260905_v1/existing_queue_n7/k2_modes.csv",
    "dqcp_analysis/full_spectrum_inputs_20260905_v1/existing_queue_n7/channel_diagnostics.csv",
    "dqcp_analysis/full_spectrum_inputs_20260905_v1/existing_queue_n8/raw_level_metrics.csv",
    "dqcp_analysis/full_spectrum_inputs_20260905_v1/existing_queue_n8/k2_modes.csv",
    "dqcp_analysis/full_spectrum_inputs_20260905_v1/existing_queue_n8/channel_diagnostics.csv",
    "dqcp_analysis/full_spectrum_inputs_20260905_v1/generator_n6/summary.csv",
    "dqcp_analysis/full_spectrum_inputs_20260905_v1/generator_n6/generator_coefficients.csv",
    "dqcp_analysis/full_spectrum_inputs_20260905_v1/generator_n7/summary.csv",
    "dqcp_analysis/full_spectrum_inputs_20260905_v1/generator_n7/generator_coefficients.csv",
    "dqcp_analysis/full_spectrum_inputs_20260905_v1/generator_n8/summary.csv",
    "dqcp_analysis/full_spectrum_inputs_20260905_v1/generator_n8/generator_coefficients.csv",
    "dqcp_analysis/full_spectrum_inputs_20260905_v1/so5_nm9_spectrum_normalized.csv",
    "dqcp_analysis/full_spectrum_inputs_20260905_v1/so5_nm9_full_spectrum_sector_states.csv",
    "dqcp_analysis/full_spectrum_inputs_20260905_v1/n9_spectrum_manifest.json",
    "dqcp_analysis/full_spectrum_inputs_20260905_v1/n9_spectrum_validation.json",
    "dqcp_analysis/full_spectrum_inputs_20260905_v1/nm10_spectrum_normalized_lossless.csv",
    "dqcp_analysis/full_spectrum_inputs_20260905_v1/nm10_spectrum_validation.json",
    "dqcp_analysis/full_spectrum_inputs_20260905_v1/bootstrap_lambda19_roots.csv",
    "dqcp_analysis/full_spectrum_inputs_20260905_v1/bootstrap_lambda19_roots_raw57.csv",
    "dqcp_k_projection/dqcp_k_projection.jl",
    "dqcp_k_projection/dqcp_k_queue_projection.jl",
)

def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda:f.read(1024*1024),b""):h.update(b)
    return h.hexdigest()

def main():
    p=argparse.ArgumentParser();p.add_argument("--project-dir",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    if a.out.exists():raise ValueError("refuse overwrite")
    lines=[]
    for relative in FILES:
        path=a.project_dir/relative
        if not path.is_file() or path.is_symlink():raise ValueError(f"invalid source {path}")
        lines.append(f"{sha(path)}  {relative}\n")
    a.out.write_text("".join(lines),encoding="ascii")
    print(f"status=PASS files={len(lines)}")
if __name__=="__main__":main()
