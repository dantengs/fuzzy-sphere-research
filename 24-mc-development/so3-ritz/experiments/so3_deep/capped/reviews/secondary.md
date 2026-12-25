# Portable readback of the deterministic 2.1.0 runs

The empty-directory CLI test was authorized by the [independent technical review](cli1.md). After the [main independent release check](verified-capped1.md) passed and the receipt was committed, the gated [release tool](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/capped/portable.py) rechecked the archive, authenticated the stored Slurm job and matched both the raw JSON and the complete CSV to the primary runs for N = 3, 4 and 5. The command also checked the source and binary bindings before releasing the CLI archive.

~~~text
python -I -B -S experiments/so3_deep/capped/portable.py release cli1 capped1
PASS cli1 9 SECTORS 72 ESTIMATES 9b0299d0fdc4c89dd563473f909533aca6e98282d1fff6011c43c789440ad440
~~~

A second, stand-alone [standard-library reader](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/capped/readback.py) recomputed the moments at the archived coefficients for the main series and independent entry point.

~~~text
python -I -B -S experiments/so3_deep/capped/readback.py scratch/so3_capped/capped1/Capped-results.zip
PASS 10 shells 480 rows 121ae366fe92c7bff293b5ff78cdc214b9b16c90f323cafdca4f929858a007aa
python -I -B -S experiments/so3_deep/capped/readback.py scratch/so3_capped/cli1/check.zip
PASS 3 shells 72 rows 9b0299d0fdc4c89dd563473f909533aca6e98282d1fff6011c43c789440ad440
~~~

The first count includes both orbital summations, eight depths and three metric thresholds for each shell. CLI output includes the primary summation only. This check does not require ED or MC and does not prove ground-state identification or continuum scaling.
