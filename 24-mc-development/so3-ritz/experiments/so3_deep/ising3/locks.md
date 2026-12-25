# Ising 3 · workflow record with no physical results

Worktree branch codex/fuzzy-sphere-so3-mc. Handoff 4bc62bd476. Local-only source commit db49161ed587533ee6057dcacbb0f4f9d5619a72. See plan.md for physics and infra.md for the sealed failed launch and the fix. Only the Ising case is in scope. No old result files, logs or chats were used.

Attempt i3_261215_local02. ResearchCluster /scratch/researcher/i3_261215_local02. Local scratch/ising3/i3_261215_local02. SHA-256 pins

- freeze.json 1080f061af4eda671d0a05548d5ef28c1246d8f2e1e226cb6eb68d1cb93c743c
- local.so cf01e6752b0ba363f641c2c23d30f075c5cea56b4806ebcca797140ee99ed09e
- pair.staged f3a9a5eb3f1aa629ff7377a4bc701e74257988c8ca00302164db76863442e9d2
- pair.lock 5712ac9e899d489cc69d710fd047c71e384d408d90465fd05bbc6f8dc4dc4feb
- audit.staged d064a3c9e2c9d94a18b712526966af525909da64f9425dd60ea4e59f67469f62
- audit.lock c5b9e91827078052b2f264f8c0e71c66d4ec7ce3e1d72b1467b625146a9b2a80

Compute-node environment-only check 31648. For N=4 through 8 in order, MC 31649,31651,31653,31655,31657 and reference 31650,31652,31654,31656,31658. Audit 31659 to 31663. All 15 jobs COMPLETED and all 15 product seals verified. See local scheduler-pair.txt and scheduler-audit.txt for scontrol records. Requested one CPU per job. Slurm NumCPUs=2 and billing=1, single scientific thread. Python 3.9.25, NumPy 2.0.2, SciPy 1.13.1, cryptography 36.0.1, GCC 11.5.0.

Use python -I -B experiments/so3_deep/ising3/campaign.py from the independent worktree. Arguments in order for a fresh deployment, each line after the script name

    freeze <new-run>
    pair <new-run> <freeze>
    collect <new-run> <freeze> pair
    audit <new-run> <freeze> <pair-lock>
    collect <new-run> <freeze> audit
    release <new-run> <freeze> <pair-lock> <audit-lock> --decisions-locked

Collect only when terminal states are confirmed. Release only after independent audit and all decisions locked. Repeating the same science and random streams is replay, never independent evidence. Each run is single use. Keep local and cluster scratch, keys and failures private. Envelopes and child open-path guards prevent accidental reads, not malicious access by the same account. If a worker fails, the batch release fails closed. Quarantine interrupted jobs and do not inspect stdout, stderr, partial products or exception text.

**Blind readers must stop here.** The released_tables directory, RESULTS.md and scratch released files contain observations. Never use them as inputs for later blind work.
