# Artificial post-seal reader controls

The synthetic test at e7d91836d4da9e9bd4691aa490ee56ea0cee2db9 and the independent checker at a808afa973fc67a67ac261c432d580ec58a1e186 ran locally with one BLAS thread each. Both processes returned zero. The [first independent review](synthetic.md) predates the inventory correction. The second reviewer confirmed the design key in the corrected reader and provided the [independent check](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/response/negative_check.py), executed by the dispatcher.

~~~text
python -I -B experiments/so3_deep/response/test_replay.py
PASS synthetic cases 6 rejected 5
python -I -B experiments/so3_deep/response/negative_check.py
PASS synthetic=6 independent_toy=1 rejected=8 high_root=1 aggregate_weight=1 design_pin=1 design_copy=1
~~~

The latter reader checks the outcomes of six constructed inputs and a separately specified degenerate pencil. It rejects a modified high root with the two displayed roots intact, changed single and cluster weights, and altered overlap, cluster size or prefix. It also traces the design-document key into the authenticated source inventory and compares the expected program statements. Actual bytes of the future archives must still pass the release gate. These artificial matrices never enter a measurement job or its numerical audit.
