# Nested registration and one-use custody

The v3 campaign starts from the independently reviewed `custodian-registration-compat/1` adapter. It accepts only `ising-af-gk-pre-execution/2` with exact nested `manifests` and `scripts` roles `mc`/`ed`. Flat aliases, unknown formats, extra/missing roles, malformed digests and contradictory registration/lock/preparation/source/review/runtime bindings fail. This schema version is independent of campaign generation.

The current Python-level CLI is `launch.py CONFIG_PATH CONFIG_SHA256 AUTHORIZATION_SHA256`. `custodian-config/2`, authorization and release formats remain unchanged. No actual campaign run, job, bundle or selected node is a default. The example uses the fresh v3 OPS and Python paths; all other identities remain REQUIRED. `registration.example.json` is a prospective shape template and cannot authorize anything.

Python import origins now cover the `.py` subset, while `source_files` must match the complete frozen role inventory, including Julia and contract assets. Final Julia runtime evidence and its preflight/manifest checks are still pending; the mixed-backend extension is a prospective review requirement, not an already certified runtime.

`ROOT/once` remains exclusive before validation. Both terminal role locks are checked before any keys are read. Failed attempts consume the guard and preserve private diagnostics. Authorization explicitly pins launcher/config bytes and independent lock registrations. Release is private and write-once. This does not provide authorization to invoke audit or release.

`test_registration_compat.py` uses inert temporary Python/Julia/text sources and plaintext identity test doubles; it invokes the actual generic launcher with a dummy audit only. It compares its metadata shape with the prospective `/2` template, not previous campaign identities. No production path, real key, ciphertext, scientific implementation or previous result is opened.

All campaigns use the same Unix account with procedural isolation and hash binding. This is not protection from that account owner. No prior run, replay, original registration or frozen tool is changed by this directory.
