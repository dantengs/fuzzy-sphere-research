#!/bin/bash
# Run from a new directory holding the feature archive and its revision.
set -euo pipefail
umask 077
old=/work/example/dqcp_dmrg/v0.4.0/calibration-n14-01
test ! -e inputs.sha256
test -s revision
mkdir launch logs scratch
cp -r v0.4.0/scripts/cal1416/. launch/
(
  cd "$old"
  sha256sum -c --quiet <<'EOF'
db6b85f56185d6f10a10021283a10599b6bb08bbd5eade4afbb634bd444ffaad  inputs.sha256
43d6d59a9111d89d7e5bb115fab56511bba3a2d16e8d362e2a36a8c029ac2fcd  readout.sha256
9fe810fe92b3c59d4cd41fee3a5438193b1fee9951fb9bce706311a31643a729  pinned.sha256
3766b3ce2ac9322caa808167a1cdc3d0884cbe09198836fae71920648b0e9d40  probe.sha256
6b03320a449fe713875d778fbcb18b2d25c1a4863527f439994243d3fba02f45  svdretry.sha256
EOF
  sha256sum --quiet -c inputs.sha256 readout.sha256 pinned.sha256 probe.sha256 svdretry.sha256
)
for d in a11 batch scripts pinned probe readout svdretry spin_dmrg speed/extension; do
    mkdir -p "$d"
    cp -r "$old/$d/." "$d/"
done
cp "$old/inputs.sha256" upstream.sha256
cp "$old/readout.sha256" .
sha256sum -c --quiet upstream.sha256 readout.sha256
source launch/env.sh
( cd speed/extension; echo "$DQCP_ENV_MANIFEST_SHA256  bundle.sha256" |sha256sum --quiet -c -; sha256sum --quiet -c bundle.sha256 )
cp v0.4.0/scripts/cal14/plans.py scripts/cal14/
cp v0.4.0/scripts/cal14/solve14.py probe/
cp v0.4.0/scripts/fastg/move.py scripts/fastg/
cp v0.4.0/spin_dmrg/channels.py spin_dmrg/
python -B -c 'from importlib.metadata import version; assert version("block2")=="0.5.4"; import sys; print(sys.version); print({k:version(k) for k in ("numpy","scipy","block2")})' > versions.txt
find a11 batch scripts pinned probe readout svdretry spin_dmrg speed launch -type f -print0 | sort -z | xargs -0 sha256sum > inputs.sha256
sha256sum upstream.sha256 readout.sha256 revision versions.txt >> inputs.sha256
python -B launch/campaign.py
sha256sum inputs.sha256 */plan.json > frozen.sha256
sha256sum frozen.sha256
tar -czf snapshot.tgz a11 batch scripts pinned probe readout svdretry spin_dmrg speed launch revision versions.txt *.sha256 */plan.json
