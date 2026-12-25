def allowed: {t0, taus, lambda0, lambda0_se, gap};
.correlators.channels.singlet_S as $s |
{n,g,dt,task_id,labels:$s.labels,shift:$s.diff_shift_steps,
 selected:$s.gap_method,gevp_ps_raw:($s.gevp_ps_raw|allowed),
 gevp_ps_diff:($s.gevp_ps_diff|allowed)}
