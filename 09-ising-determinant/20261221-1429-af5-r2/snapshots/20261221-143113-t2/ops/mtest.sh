b=$(head -1 "$a/deps")
meter test "$base/jobs/$b/run/af5" --check
meter testanalysis "$P" -I -B "$src/mc/analysis.py" --check
