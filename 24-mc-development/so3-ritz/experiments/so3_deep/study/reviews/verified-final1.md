# Independent check of the combined publication

The aggregate was built after all component publications passed the dedicated checks. The independent reader reconstructed the joined CSV files, all dynamic Markdown fields and plot coordinates and checked each input receipt, archive, source pin, raw entry and embedded standalone code package. Response slope eligibility and the full numerical eigensystem reconstruction are checked separately in [the response release](../../response/reviews/verified-response1.md).

~~~text
python -I -B experiments/so3_deep/study/final.py final1
FINAL VERIFIED final1 10 901fec9180a68d883e959de2ebbc86317d78e08eafba5e004fd431e2da4eddc0
python -I -B -S experiments/so3_deep/study/verify_final.py final1
PASS files=25 combined=10 explicit=6 depths=240 cli=72 panels=4 series=16 signals=10 retention=1680
~~~

The final receipt (`final1.json`) authenticates all 25 member files. The initial reader verifies PNG and PDF file structure and underlying point coordinates. Verification of the rendered content, including the rerun after committing this receipt, is recorded separately. No test alters the prescribed gap ratios, low-mode flags or retained-space warnings. The registered estimates are finite-shell variational results.
