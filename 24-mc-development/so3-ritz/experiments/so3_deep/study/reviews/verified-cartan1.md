# Diagnostic multiplet and edge checks

The [additional rule](../cartan.md) was proposed after reading the filtered comparison and before the extension was opened. Applied the [independent weight checker](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/study/verify_cartan.py) to both complete tables, followed by binding the checked file hashes in the receipt (`cartan1.json`). The independent full upper edge check applies to the optional dipole transition. It does not enter either normalization.

~~~text
python -I -B -S experiments/so3_deep/study/cartan.py filtered
python -I -B -S experiments/so3_deep/study/verify_cartan.py filtered
PASS 33a1bb9269379725e5aa63809a1358efee8433e1af589d69e519808bed0226f1 5
python -I -B -S experiments/so3_deep/study/check_edges.py filtered filtered1
PASS filtered1 full dipole edges 5
~~~

~~~text
python -I -B -S experiments/so3_deep/study/cartan.py extension
python -I -B -S experiments/so3_deep/study/verify_cartan.py extension
PASS d5c19a08a68c2a78c022de7e30d4416ec65c400fe43b68e880e20714de46a2a9 1
python -I -B -S experiments/so3_deep/study/check_edges.py extension extension1
PASS extension1 full dipole edges 1
~~~

Neither diagnostic changes the original flags, chooses a new state, supplies an energy to an earlier stage, or replaces the scalar dimensions. The technical pass records consistency of the arithmetic and provenance only.
