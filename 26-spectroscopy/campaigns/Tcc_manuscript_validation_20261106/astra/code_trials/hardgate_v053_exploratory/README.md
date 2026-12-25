# blindpd v0.5.3

Versioned implementation correction of the unchanged v0.5.1 copy in `../hardgate`.
See `protocol.md` for the exact scope. No published comparison code is included.

Run from this directory using the same localized input configuration and a new output:

```text
python -X utf8 -B -m blindpd.formal CONFIG.json NEW_OUTPUT_DIRECTORY
```

Synthetic checks (no computed spectra read): `tests/test_fixes_v052.py`, `test_units.py`,
`test_harden.py`, `test_fixes_v041.py`, `test_descspan.py`.

`freeze.json` and `CODE_MANIFEST_v0.5.3.sha256` record the implementation before any data
replay. A changed phase/identity gate can stop with an explicit missing-evidence error;
such a stop is not an accepted classification or a successful stability check.
