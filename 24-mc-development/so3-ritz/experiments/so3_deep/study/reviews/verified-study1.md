# Independent reconstruction of study1

After the signed-off groups and live remote authentication, the dispatcher executed an independently authored checker on the archived outputs under the predeclared rules. Physical data remained out of the transcript.

~~~text
python -I -B -S experiments/so3_deep/study/verify_release.py study1
PASS archives=6 groups=4 sizes=11 tables=3 panels=4
~~~

The independent verifier reconstructs gaps and scale ratios from the approved roots and raw comparisons, checks status fields, missing values, all width ratios, report tables and marker sets. The separate delivered readback script also passed, with SHA-256 0c8f16e2b16494f8900f03fd55e95e98fcd273b21c295768c5949eb8a45ebc28 for DeltaS.csv. See the [independent checker](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/study/verify_release.py) and archive digest (`study1.json`).
