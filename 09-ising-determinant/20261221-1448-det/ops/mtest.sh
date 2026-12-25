b=$(head -1 "$a/deps")
meter test "$base/jobs/$b/run/afdet" --check "$N"
meter testanalysis "$P" -I -B "$src/mc/analysis.py" --check "$N"
meter testcompare "$P" -I -B "$src/mc/compare.py" --check "$N"
