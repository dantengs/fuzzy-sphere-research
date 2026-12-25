# Parameterized post-lock custody

`launch.py` has no run, job, bundle, runtime or node defaults. Its CLI is `launch.py CONFIG_PATH CONFIG_SHA256 AUTHORIZATION_SHA256`. `configure()` verifies exact configuration bytes before filling infrastructure identities. The authorization additionally binds `config_sha256`, launcher bytes, bundle, scope evidence and each independent lock registration. All earlier archived-scheduler checks remain: revision and mode must be known; archived digest must match both scheduler records and the independent authorization's `locks.ROLE.scheduler_sha256`. Live mode cannot claim an archived source.

The configuration schema is `custodian-config/2`, documented by `config.example.json`. Populate it only from registered deployment/preflight/submission metadata. Resources must exactly match the frozen bundle; no scientific budgets are invented here. `node` is the actual `epyc9755` preflight allocation and must match both production jobs and canonical audit replay. `preflight.scheduler_path` is an independently preserved terminal `scontrol` record; its SHA is distinct from the encrypted preflight diagnostic SHA. `node_selection` binds the public metadata file saved by preflight.

`ROOT/once` remains the exclusive attempt guard, created before audit validation. Failed audit startup and exceptions are preserved privately and never overwrite that guard. Both locks are validated before role keys are read. The frozen scientific `audit.audit_once` is unchanged. This infrastructure patch does not supply or alter numerical protocol.

After independent authorization, `render_audit.py --config ROOT/config.json --config-sha256 HASH --launcher ROOT/launch.py --launcher-sha256 HASH --authorization-sha256 HASH --output NEW_SCRIPT` renders a no-requeue Slurm script. It binds launcher/config/auth digests, actual node, `epyc9755` feature and exact interpreter, with private double streams. It does not submit or invoke audit.

The release CLI is `export_private.py CONFIG_PATH CONFIG_SHA256 RELEASE_SHA256`; the release record must additionally bind `config_sha256`. Export remains write-once and private. No export or decryption occurs during the synthetic infrastructure tests.

Scope remains procedural custody under the same cluster account. Independent authors and snapshots do not establish separate Unix-account isolation. V1 launchers, locks, evidence and released results are not modified or consulted.
