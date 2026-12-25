# Independent reconstruction of residual1

After the signed-off groups and live remote authentication, the dispatcher executed an independently authored checker on the archived outputs under the predeclared rules. Physical data remained out of the transcript.

~~~text
python -I -B experiments/so3_deep/residual/verify_release.py block1 control1 residual1
PASS archives=3 groups=9 sizes=10 rows=229
~~~

Independently recomputed the full energy variance of the vacuum and scalar Ritz vectors, both trace contractions and signed roundoff limits from all matrix rows. Explicit independent construction of K covers sizes 3 through 6. This additional checker enforces complete size and row coverage beyond the sealed acceptance marker. The large-shell trace variants share the native operator. See the [independent checker](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/residual/verify_release.py) and archive digest (`residual1.json`).
