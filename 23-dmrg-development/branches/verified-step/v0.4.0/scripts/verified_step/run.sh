#!/bin/bash
# Sourced after the approved native library and candidate provider are checked in run.sbatch.
test "$(get order)" = verified_step
sha256sum v0.4.0/scripts/calibration_speed/boundary.py > readout.sha256
cat readout.sha256 >> inputs.sha256
sha256sum --quiet -c inputs.sha256
export PYTHONPATH="$PYTHONPATH:$s:$s/cal14:$s/fastg:$s/physics_jt:$s/calibration:$PWD/$tool"
capture() {
    for point in strict graduated;do
        if [[ -d "$point" ]];then
            find "$point" -type f -name '*.json' -exec cp --parents -t logs -- {} +
        fi
    done
}
trap capture EXIT
worker() {
    python -Bu "$s/calibration/timed.py" "$1-$2" "$s/cal14/pin.py" "$s/verified_step/runner.py" "$1" "$2"
    sha256sum --quiet -c inputs.sha256
}
worker both plan
for role in pair current stress;do
    sequence=(strict graduated)
    if [[ "$role" == current ]];then
        sequence=(graduated strict)
    fi
    for point in "${sequence[@]}";do
        worker "$point" "$role"
    done
done
worker both measure
