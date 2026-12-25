# Pilot cross-check source

CLEAN at startup and handoff. Source only. No results accessed or numerical execution.
MC 38209b06258dd66a9fd498a7298ffaf11b2af478
pilot_crosscheck.py SHA256 (ASCII, LF, one final newline)
f1fa83149ea09a359f237c5581ab276185228bf487fb09cdcf5e9c5d516da88c

ROOT only after authorized release on epyc9755, Python 3.9.25 and NumPy 2.0.2

    python -B -E -s pilot_crosscheck.py PATH_TO_MC_FOLDER PATH_TO_COMPARISON_JSON PATH_TO_NEW_JSON

Direct sums and paired deletions. Audit retains nonzero deltas including roundoff.
Influence uses zero-based starts and centered squared deletion shifts.
The ED screen uses supplied comparison fields. One chain per trial cannot
establish convergence. No change to the plan or release decision.

Operator note. The author supplied literal source via the CLI final response. The original digest included an unrelated prefix. The SHA-256 above was computed on saving those source bytes, without any edits.
