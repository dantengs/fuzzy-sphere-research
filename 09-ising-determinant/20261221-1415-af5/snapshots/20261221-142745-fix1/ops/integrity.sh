# Retain first machine comparison only. Do not invoke either solver or compare.py.
cd "$base/jobs/a1cmp"
echo '25304c6eefd0e078079185d9e1bd4c434f47721e643261fa2e243733388b7bdb  partial.seal'|sha256sum -c --quiet -
sha256sum -c --quiet partial.seal
grep -Fxq "FileExistsError: [Errno 17] File exists: 'comparison.json'" run/comparison.stderr
[[ ! -s outer.err && ! -s outer.out && ! -s scheduler.log && ! -s run/comparison.stdout ]]
cd "$base";sha256sum -c --quiet jobs/a1cmp/bind
cmp -s jobs/a1cmp/command src/mc1/ops/compare.sh
cd "$a/run"
meter integrity "$P" -I -B -S "$src/ops/integrity.py" "$base/jobs"
