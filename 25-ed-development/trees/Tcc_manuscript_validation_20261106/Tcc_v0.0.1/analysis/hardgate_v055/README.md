# blindpd v0.5.5

Versioned implementation correction of the frozen v0.5.2 copy in `../hardgate_v052`.
See `protocol.md` for the exact scope. No published comparison code is included.

Run from this directory using the same localized input configuration and a new output:

```text
python -X utf8 -B -m blindpd.formal CONFIG.json NEW_OUTPUT_DIRECTORY
```

Synthetic checks (no computed spectra read): `tests/test_fixes_v055.py`, `tests/test_fixes_v053.py` (five same-L/symmetry tests), `tests/test_fixes_v052.py`, `test_units.py`,
`test_harden.py`, `test_fixes_v041.py`, `test_descspan.py`.

`freeze.json` and `CODE_MANIFEST_v0.5.5.sha256` record the implementation before any data
replay. A changed phase/identity gate can stop with an explicit missing-evidence error;
such a stop is not an accepted classification or a successful stability check.
