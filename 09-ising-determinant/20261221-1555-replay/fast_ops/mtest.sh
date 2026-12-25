"$P" -I -B -S "$src/ops/pool.py" test
meter testanalysis "$P" -I -B "$src/mc/analysis.py" --check "$N"
meter testcompare "$P" -I -B "$src/mc/compare.py" --check "$N"
meter testverify "$P" -I -B "$src/mc/verify.py" --check "$N"
