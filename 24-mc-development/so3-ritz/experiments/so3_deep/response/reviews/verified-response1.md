# Independent reconstruction of response1

After the signed-off groups and live remote authentication, the dispatcher executed an independently authored checker on the archived outputs under the predeclared rules. Physical data remained out of the transcript.

~~~text
python -I -B experiments/so3_deep/response/verify_release.py response1
PASS archives=2 groups=4 rows=480 adjacent=432 comparisons=112 spectra=1440 jobs=38
~~~

This includes independent full original and transformed generalized eigenproblems for 1440 retained subspaces, projected residual checks of the stored low vectors, a second calculation of the degenerate scalar weight, all cross-geometry comparisons, flags and slope rows. The [full spectrum reader](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/response/replay_spectrum.py) used Decimal contractions and binary64 small matrices. Both hidden and publication readers use binary64 metric eigenspaces. The direct neutral check was only used up to N=6. The large-shell implementations share the projection code. A second-moment filter or a contact weight cannot confirm a continuum primary. The preflight concerns and the synthetic checks are in [export review](export_pre.md) and [independent artificial controls](negative.md). See the [independent checker](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/response/verify_release.py) and archive digest (`response1.json`).
