#!/bin/bash
# Execute after extracting a git archive into a fresh, independent directory.
# Inputs: src.tar, v0.4.0/{spin_dmrg,tools/env_profile,tools/env_reuse}.
set -euo pipefail
umask 077
mkdir extension
git get-tar-commit-id <src.tar >extension/source.commit
mkdir extension/overlay extension/env_reuse
cp v0.4.0/spin_dmrg/{action,env_share,environment,expand,fastenv,seed,sweep,truncate}.py extension/overlay/
cp v0.4.0/tools/env_profile/{worker,attach}.py extension/
cp v0.4.0/tools/env_reuse/views.py extension/env_reuse/
cd extension
sha256sum source.commit worker.py attach.py env_reuse/views.py overlay/*.py >bundle.sha256
sha256sum -c --quiet bundle.sha256
sha256sum bundle.sha256
