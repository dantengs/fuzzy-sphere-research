# Independent reconstruction of control1

After the signed-off groups and live remote authentication, the dispatcher executed an independently authored checker on the archived outputs under the predeclared rules. Physical data remained out of the transcript.

~~~text
python -I -B experiments/so3_deep/control/verify_release.py block1 control1
PASS archives=2 audits=3 depths=50 sectors=15 sizes=5 comparisons=20 tables=6 series=14
~~~

The checker uses only the standard library and no project imports. It reconstructs control ratios and acceptance decisions from the locked raw summaries, cross-checks the raw block roots, and compares all six tables and plotted coordinates. The independent reviewer did not personally decrypt the archives. The cluster comparison covers original state vectors, spectra, and symmetry tests, beyond the local summaries. Matching at depth two alone does not certify low-energy convergence, and no physical values were used to change the selection. See the [independent checker](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/control/verify_release.py) and [archive digest](../control1.json).
