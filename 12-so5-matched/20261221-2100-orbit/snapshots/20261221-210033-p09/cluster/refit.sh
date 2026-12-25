#!/bin/bash
source "$1/cluster/env.sh"
pkg="$1"; action="$2"; dest="$3"; method="$4"
for f in p03.sha256 "$pkg.sha256";do sha256sum --quiet -c "$f";done
run() {
    "$py" -B "$pkg/cluster/timed.py" "$dest/$action.time" "$py" -B "$@"
}
case "$action" in
    predict)
        mkdir "$dest"
        "$py" -B "$pkg/$method/selftest.py" > "$dest/self.log" 2>&1
        (cd ed01/pred && sha256sum -c --quiet seal)
        mkdir "$dest/pred"
        cp ed01/pred/*.npz "$dest/pred/"
        cd "$dest/pred"
        run "$pkg/$method/predict.py" >"$dest/predict.log" 2>&1
        sha256sum *.json *.npz > seal
        chmod a-w *.json *.npz seal
        sha256sum seal ;;
    gate)
        (cd ed01/continuum && sha256sum -c --quiet seal)
        (cd "$dest/pred" && sha256sum -c --quiet seal)
        run "$root/p03/compare/ed_gate.py" "$root/p03/plan.json" "$root/ed01" "$dest/pred" "$dest/gate.json" ;;
    diagnose)
        jq -e .passed "$dest/gate.json" > /dev/null
        (cd mc01 && sha256sum -c --quiet seal)
        mkdir "$dest/diagnose"
        cp "$root/mc01/blind/mc.npz" "$dest/diagnose/"
        cd "$dest/diagnose"
        run "$pkg/$method/predict.py" >"$dest/diagnose.log" 2>&1
        sha256sum *.npz *.json > seal
        chmod a-w *.json *.npz seal
        sha256sum seal ;;
    *) exit 2 ;;
esac
touch "$dest/$action.complete"
