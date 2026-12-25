# Independent reconstruction of filtered1

After the signed-off groups and live remote authentication, the dispatcher executed an independently authored checker on the archived outputs under the predeclared rules. Physical data remained out of the transcript.

~~~text
python -I -B -S experiments/so3_deep/filtered/verify_release.py filtered1
PASS archives=3 stages=3 jobs=13 audits=6 sizes=10 comparisons=40 series=28
~~~

The independent numerical reconstruction includes the two sets of five explicit finite shells, 40 depth-two comparisons and the tabulated figure series. The full optional dipole cluster label and replica check in [check_edges.py](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/study/check_edges.py) also passed on both releases. It checks the upper end of every reported cluster in addition to the frozen lower-edge check.

~~~text
python -I -B -S experiments/so3_deep/study/check_edges.py control control1
PASS control1 full dipole edges 5 1
python -I -B -S experiments/so3_deep/study/check_edges.py filtered filtered1
PASS filtered1 full dipole edges 5 1
~~~
 See the [independent checker](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/filtered/verify_release.py) and archive digest (`filtered1.json`).
