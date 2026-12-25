# Independent reconstruction of tower1

After the signed-off groups and live remote authentication, the dispatcher executed an independently authored checker on the archived outputs under the predeclared rules. Physical data remained out of the transcript.

~~~text
python -I -B -S experiments/so3_deep/tower/verify_release.py tower1
PASS archives=2 stages=3 audits=3 sizes=5 implementations=10 csv=1 tables=2
~~~

The checker recomputed the normalized moments, extra flags and slope eligibility of both implementations and verified the full table and report. Measurement jobs used only approved trial vectors. The two Hamiltonians have separate action routines with common diagnostic orchestration. This diagnostic neither selects a level nor certifies a primary. See the [independent checker](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/tower/verify_release.py) and archive digest (`tower1.json`).
