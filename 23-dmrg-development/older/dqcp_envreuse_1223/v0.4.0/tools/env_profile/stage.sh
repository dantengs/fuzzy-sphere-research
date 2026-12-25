#!/bin/bash
# Invoke by absolute path from a fresh daughter of v0.4.0/envprofile-1223.
# The three untampered git archives must be staged there first. See README.
set -euo pipefail
umask 077
for name in src edge frozen; do test -s "$name.tar"; done
for dest in v0.3.0 v0.4.0 frozen overlay logs; do test ! -e "$dest"; done
git get-tar-commit-id <edge.tar >edge.commit
git get-tar-commit-id <frozen.tar |cmp - edge.commit
grep -qx 5ad1f49d24f00cacc137f6dce883fbbb32772403 edge.commit
for name in src edge frozen; do tar -xf "$name.tar"; done
bash v0.4.0/tools/env_reuse/stage.sh
mkdir overlay
cp v0.4.0/spin_dmrg/{action,env_share,environment,expand,fastenv,seed,sweep,truncate}.py overlay/
find frozen overlay -type f -print0 |LC_ALL=C sort -z|xargs -0 sha256sum >>inputs.sha256
sha256sum src.tar edge.tar frozen.tar inputs.sha256 >source.sha256
sha256sum --quiet -c inputs.sha256
cat source.sha256
