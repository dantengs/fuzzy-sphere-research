# Ground comparison

After both roles' final outputs are locked and comparison is authorized:

    python -B compare_ground.py /mc/results /ed/results /fresh/report

Inputs are t000..t287 JSON/NPZ files and ED ground.csv. No collector or
physics-module import is needed. Missing and failed slots remain present.
Outputs are comparison.csv, references.csv, changes.csv, spread.csv,
gates.json and report.md. Missing/nonfinite quantities are blank or null,
never replaced by zero.

The script retains 3456 observable rows: 288 tasks × three groups × two
block lengths × E/x. Mechanical comparisons use block 256; block 128
supports the frozen SE-ratio check. There are 36 ED rows, 2160 contrasts
(1872 required; earlier beta contrasts descriptive) and 144 chain spreads.
No chains are pooled. Every applicable local, reference and contrast gate
must pass, including beta 2/4 ground agreement and exact projection bias.

Frozen sources: MC a528f5d6868f24850786f77f04aa8ca3aa39139f,
ED 58f44b35f02e865319e8653f6f7ba7d528c1aece. Thresholds follow
PLAN_GROUND.md; all four reference-uncertainty formulas and support/cluster
checks follow the independently written REFERENCE_DIAGNOSTICS.md exactly.
They are numerical consistency diagnostics, not rigorous error certificates.
The result concerns one boundary and E/x only, with no sector/GK/CFT claim.

Preparation used only AST parsing and source inspection on the local machine.
No numerical check or physical output was executed/read. Independent source
review and any numerical preflight must precede use; numerical checks run
on allocated ResearchCluster epyc9755 nodes, not locally.
