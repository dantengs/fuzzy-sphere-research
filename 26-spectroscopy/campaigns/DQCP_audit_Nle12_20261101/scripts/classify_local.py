# 把本地文件归类到 (代码家族, 版本, N, 物理量)。只读。输出 catalog/local_classified.csv。
import csv, os, re, collections
A = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
cat = A + '/catalog/'
rows = list(csv.DictReader(open(cat + 'local_sha256.tsv', encoding='utf-8'), delimiter='\t'))

EXCL_MODEL = re.compile(r'(?i)[\\/](o5_|o5cc|o5-|O5 vector|ising_|ising/|o5_run|o5_locked|o5_v0|SimBoot|O5cc)')
EXCL_JUNK = re.compile(r'(?i)([\\/]\.julia|[\\/]depot|site-packages|python_packages|node_modules|__pycache__|figure_work|literature_tmp|review_skydive|DQCP_audit_Nle12_20261101|[\\/]\.venv|[\\/]tmp[0-9a-z_]{6,}[\\/]|\.staging\.)')
BLIND = re.compile(r'(?i)(unblind|paper|tableVI|tablevi|table_vi|weight_gate_085|spectrum_tableVI|N12_full_spectrum_tableVI)')
TELEMETRY = re.compile(r'^(samples\.csv|resources\.json|task_r\d+_j\d+\.toml|Project\.toml|Manifest\.toml|stages\.tsv|stages_targets\.tsv|\.DS_Store|phases\.toml|status\.toml|launch\.meta|exit\.meta|.*\.id|.*\.lock|.*\.sbatch)$')

FAMILY = [
 (r'_tcc_bridge[\\/]work', 'test_fixture', 'tcc_bridge_work'),
 (r'_tcc_bridge[\\/]upload', 'test_fixture', 'tcc_bridge_upload'),
 (r'_tcc_bridge[\\/]download', 'tcc', 'bridge_download'),
 (r'blind_pd_pipeline_v0\.5\.0-dev', 'blindpd', 'v0.5.0-dev'),
 (r'blind_pd_pipeline_v0\.5\.0', 'blindpd', 'v0.5.0'),
 (r'blind_pd_pipeline_v0\.4\.1', 'blindpd', 'v0.4.1'),
 (r'blind_pd_pipeline_v0\.4\.0', 'blindpd', 'v0.4.0'),
 (r'blind_pd_pipeline[\\/]inputs', 'tcc', 'blind_inputs'),
 (r'blind_pd_pipeline[\\/]results[\\/]([^\\/]+)', 'blindpd', r'\1'),
 (r'blind_pd_pipeline', 'blindpd', 'workspace'),
 (r'blind_formal_v050_N12main_20261028', 'tcc', 'blind_formal_inputs'),
 (r'N12_blind_dual_gate_20261025', 'blindpd', 'gate090_gate085_v0.3.5'),
 (r'N12_mainchain_blind_20261028', 'blindpd', 'N12_mainchain_spectrum'),
 (r'N12_latest_blind_20261028', 'blindpd', 'N12_latest_v0.5.0'),
 (r'N10_blind_window_reanalysis_20261031', 'blindpd', 'N10_window_reanalysis'),
 (r'N10_followup_20261031', 'tcc', 'N10_followup_5904'),
 (r'N10_windows_20261030', 'tcc', 'N10_windows_v027'),
 (r'N_lt9_20261029', 'tcc', 'Nlt9_windows_v027'),
 (r'new_windows_handoff_20261030', 'tcc', 'windows_handoff'),
 (r'n12a_3888_20261023', 'tcc', 'v0.2.7_N12a_3888_snapshot'),
 (r'Tcc_t4_operator', 'tcc_branch', 't4_operator'),
 (r'Tcc_v021', 'tcc', 'worktree_v021'),
 (r'tcc_v0115_resume|n9_l4_recompute|n10_hiscalar|hiscalar', 'tcc', 'v0.1.x_review'),
 (r'cov_n5_n9_20261012[\\/]evidence[\\/]old[\\/]atlas_v6', 'kproj_atlas', 'atlas_v6'),
 (r'cov_n5_n9_20261012[\\/]evidence[\\/]old[\\/]Zhou_v005', 'zhou', 'v0.0.5'),
 (r'cov_n5_n9_20261012', 'tcc', 'cov_v0114_review'),
 (r'xy_ope_final_20261017|xy_missing_submit_20261017|xy_ope_20261016|xy_half_lean', 'tcc_xy', 'xy'),
 (r'Nle10_corrected_release_20261019', 'tcc_release', 'Nle10_corrected'),
 (r'Nle10_stable_release_20261019', 'tcc_release', 'Nle10_stable'),
 (r'Nle11_stable_spectrum_OPE_20261023|Nle11_systematic', 'tcc_release', 'Nle11_catalog'),
 (r'stfig5|tableV_|st_supp|fig3_m2|fig3_', 'tcc_gscan', 'gscan'),
 (r'kk_latest_audit_20261019|scientific_audit_v1_20261019|Nle11_completeness', 'tcc_audit', 'audit_copy'),
 (r'n12_deeper_20261012|Zhou_v0\.0\.5[\\/]n12_deeper|n12_deeper', 'zhou', 'v0.0.5_N12deeper_3285'),
 (r'n12_extended_20261010', 'zhou', 'v0.0.5_N12extended'),
 (r'n12_gstar_20261008', 'zhou', 'v0.0.5_N12gstar'),
 (r'zhou_v0\.0\.5|Zhou_v0\.0\.5|zhou-v004', 'zhou', 'v0.0.5'),
 (r'zhou_v0\.0\.4|cpu_ab_20261005', 'zhou', 'v0.0.4'),
 (r'n12_kk_ope_20261002|n12_locked_tuning|n12_freeze_pilot|n12_original|locked_so5', 'zhou', 'v0.0.3-4_N12_early'),
 (r'n11_complete_20261010|n11-complete-kk-ope', 'zhou', 'v0.0.5_N11complete'),
 (r'n11_cpu_opt_20261010', 'zhou', 'v0.0.5_N11cpuopt'),
 (r'ZhouN11FullDensityAtlas|n11-phase-memory|phase_memory_n11|n11_kk_followup|tile_segment_n11|ZhouN11', 'zhou', 'v0.0.3_N11'),
 (r'ope_route|ope_singlet_route|ope_tensor_zhou|ope_tensor_n11|ope_n11_singlet_route|n10-ope|n10-singlet-ope|n11-phi-ope|n11-singlet-ope|zhou-tensor-ope|zhou-n11-tensor-ope', 'zhou_ope', 'ope_routes'),
 (r'So5SpectrumExtrapolation|so5_spectrum_extrapolation|so5_spectrum_N12', 'zhou_analysis', 'spectrum_extrap'),
 (r'Zhou_v0\.0\.3|zhou-v003', 'zhou', 'v0.0.3'),
 (r'Zhou_v0\.0\.2', 'zhou', 'v0.0.2'),
 (r'Zhou_v0\.0\.1|ZhouKK|ZhouGScan|ZhouL3|ZhouN10|ZhouSeg|ZhouStage|ZhouTerms|zhou-g-scan|zhou-n10', 'zhou', 'v0.0.1x_expts'),
 (r'zw_freeze_20260922|zw_v0\.0\.[123]', 'zw', 'v0.0.x'),
 (r'n10_physics_comparison_20260922', 'beta_vs_zw', 'N10_compare'),
 (r'exact_l_astra_research', 'exact_l', 'astra_research'),
 (r'rbm_exact_l_j_scheme|rbm-exact|exact-l', 'exact_l', 'rbm'),
 (r'beta_v0\.3\.\d', 'beta', 'v0.3.x'),
 (r'alpha_', 'alpha', 'v0.x'),
 (r'gamma_v0', 'gamma', 'v0.0.1'),
 (r'kimi-ds-gemini|kimi-ds|gemini_clean_repo|legacy_code_backup_pre_gemini|fuzzy-sphere-physics-core-kimi', 'kimi', 'kimi'),
 (r'xnode_v0', 'xnode', 'v0.0.x'),
 (r'SO5Fock', 'so5fock', 'v0.0.1'),
 (r'dqcp_dmrg', 'dmrg', 'dqcp_dmrg'),
 (r'stage_c_v4|atlas_v6|plans_v6|remote_results|n10_publication_bundle|n10_coupling|blind_vst|local_science_first|direct_external_ope|external_ope|blind_full_test|sqrt_n_extrap', 'kproj_atlas', 'SO5DQCP_opt'),
 (r'SO5DQCP_branches|dqcp_reproduction|fuzzy sphere技术学习', 'kproj_atlas', 'legacy_reproduction'),
 (r'analysis[\\/]n12_blind|N12_Lle3_preliminary', 'blindpd', 'N12_prelim'),
 (r'DQCP_vstmixing', 'derived_manuscript', 'vstmixing'),
 (r'bootstrap_bridge', 'derived_bootstrap', 'bridge'),
 (r'deltaS_Nle12|coupling_trend|N6_wide_tuning|N13_N14|research_reports|Nle10_paper|paper', 'derived_analysis', 'misc'),
]
FAMILY = [(re.compile(a, re.I), b, c) for a, b, c in FAMILY]

QTY = [
 ('spectrum', r'^(spectrum\.tsv|summary\.tsv|spectrum\.csv|spectrum_all\.csv|original_states\.csv|raw_states\.csv|raw_state_catalog\.csv|spectra_all\.csv|integer_\d+\.tsv|half_L\d\.csv|.*_raw(_spectrum_h)?\.tsv|raw_spectrum_h\.tsv|spectrum_normalized\.csv|spectrum_sector_states\.csv|so5_nm\d+.*spectrum.*\.csv|spectrum_nm\d+\.csv|sector_\d+\.csv|weight11_sector_\d+\.csv|level_inventory.*\.csv|n\d+_spectrum_levels\.csv|q11_states\.csv|exact_ground_scan\.csv|target_states\.csv|source_states\.csv|.*_summary\.tsv)$'),
 ('parity', r'^(parity.*\.csv|physical_P_.*\.csv|n\d+_integer_parity\.csv|.*_parity_L\d\.csv|.*_raw_.*parity\.csv)$'),
 ('kk', r'^(projected_states\.csv|.*projected_states\.csv|channel_coverage\.csv|kk_channel_coverage\.csv|physics_primaries\.csv|k2_.*\.csv|K2\.csv|Q\.csv|image_gram\.csv|.*k2_modes\.csv|kk_L\d_states\.csv|KK_projected_states\.csv|diagnostics\.toml|projection_coefficients\.csv|generator_.*\.csv|calibration\.(toml|json)|coverage\.toml|.*\.f64|meta\.json|projected_modes\.csv|projections\.json)$'),
 ('ope', r'^(ope3_.*\.(csv|toml)|ope\.toml|ope_.*\.csv|phi_phi_towers\.csv|OPE_towers\.csv|.*OPE_towers.*\.csv|xy_blocks_raw\.csv|projected_ope\.csv|raw_phi_phi_towers\.csv|projected_towers\.csv|three_point.*\.csv|results\.toml|ope_meta\.json|.*ope.*\.csv)$'),
 ('calib', r'^(physics_report\.toml|coverage_run\.toml|manifest\.toml|summary\.toml|normalization\.toml|comparison\.toml|approved_gstar\.toml|selected_g\.json|run\.toml)$'),
 ('blind_output', r'^(raw_levels_.*\.csv|primaries_per_N\.csv|primary_modes_all_copies\.csv|primary_tracks\.csv|family_spans\.csv|S\d_.*\.csv|T\d_.*\.csv|gates\.json|MANIFEST\.json|ope_curves\.csv|ope_rows_.*\.csv|stageB_.*\.csv|cross_sector_classification\.csv|sensitivity_scan\.csv|normalization_constants\.csv|cg_table\.csv)$'),
 ('gscan', r'^(stfig5.*\.csv|results_all_merged\.csv|results\.csv|results_.*\.csv|tableV.*\.csv|idc_N\d+\.csv|snapshots\.csv|ground_scan\.csv|ec_scan\.csv)$'),
]
QTY = [(q, re.compile(p)) for q, p in QTY]
NTOK = re.compile(r'(?:^|[\\/_\-.])(?:N|n|nm|norb|N_)(\d{1,2})(?=$|[\\/_\-.]|[a-z]*[\\/_.])')

def detect_N(p, root_cut):
    tail = p
    toks = [int(m) for m in NTOK.findall(tail) if 3 <= int(m) <= 12]
    return toks[-1] if toks else None

out = []
stat = collections.Counter(); bytes_ = collections.Counter()
for r in rows:
    p = r['path']; name = os.path.basename(p); ext = os.path.splitext(name)[1].lower()
    if r['sha256'].startswith('ERR'): continue
    if EXCL_MODEL.search(p): cls = 'other_model'
    elif EXCL_JUNK.search(p): cls = 'junk'
    elif BLIND.search(p): cls = 'blinded_not_read'
    elif TELEMETRY.match(name): cls = 'telemetry'
    else: cls = 'data'
    fam = ver = '';
    for rx, f, v in FAMILY:
        m = rx.search(p)
        if m:
            fam = f; ver = m.expand(v) if '\\1' in v else v; break
    qty = ''
    if cls == 'data':
        for q, rx in QTY:
            if rx.match(name): qty = q; break
        if not qty: cls = 'other_file'
    N = detect_N(p, None) if cls == 'data' else None
    if cls == 'data' and N is None and name not in ('blank',): N = 'multi'
    if cls == 'data' and fam in ('test_fixture',): cls = 'test_fixture'
    out.append((p, r['size'], r['sha256'], cls, fam, ver, qty, N if N is not None else ''))
    stat[(cls)] += 1; bytes_[cls] += int(r['size'])
with open(cat + 'local_classified.csv', 'w', encoding='utf-8-sig', newline='') as g:
    w = csv.writer(g); w.writerow(['path', 'size', 'sha256', 'cls', 'family', 'version', 'quantity', 'N']); w.writerows(out)
print({k: (stat[k], round(bytes_[k] / 1e9, 2)) for k in stat})
d = [x for x in out if x[3] == 'data']
uniq = {}
for x in d: uniq.setdefault(x[2], x)
print('data rows', len(d), 'unique sha', len(uniq), 'GB', round(sum(int(x[1]) for x in uniq.values()) / 1e9, 2))
c = collections.Counter(); s = collections.Counter()
for x in uniq.values():
    c[(x[4], x[6])] += 1; s[(x[4], x[6])] += int(x[1])
for k in sorted(c): print(k, c[k], round(s[k] / 1e6, 1), 'MB')
c = collections.Counter(str(x[7]) for x in uniq.values()); print('by N', sorted(c.items()))
nof = collections.Counter(x[4] or 'NOFAM' for x in uniq.values()); print(nof)
ex = [x[0] for x in uniq.values() if not x[4]][:25]; print('\n'.join(ex))
