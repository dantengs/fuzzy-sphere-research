# Independent reconstruction of scales1

After the signed-off groups and live remote authentication, the dispatcher executed an independently authored checker on the archived outputs under the predeclared rules. Physical data remained out of the transcript.

~~~text
python -I -B experiments/so3_deep/scales/verify_release.py block1 control1 scales1
PASS archives=3 groups=9
~~~

The independent verifier rebuilt the two trace estimates and the raw J and T variances and sensitivities, including missing ranks. It checked each exported row against the approved controls. Full explicit validation covers sizes 3 through 7. No scalar or MC answer was used to prepare these trial states. See the [independent checker](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/scales/verify_release.py) and archive digest (`scales1.json`).
