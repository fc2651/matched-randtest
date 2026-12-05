# matched-randtest

`matched-randtest` performs exact one-sided randomization tests for a binary outcome in independent matched blocks. It is a `src/`-layout Python package for Python 3.10 or newer.

## Installation

```bash
pip install git+https://github.com/fc2651/matched-randtest.git
```

For plotting:

```bash
pip install "matched-randtest[plot]@git+https://github.com/fc2651/matched-randtest.git"
```

The exact statistical core has no third-party runtime dependencies.

## Worked example

[`examples/simulated_trial.csv`](./examples/simulated_trial.csv) contains
synthetic 28-day mortality outcomes for 48 hypothetical hospitalized patients
in eight blocks of six. In each block, three participants are assigned to
dexamethasone and three to usual care. The example validates this design with
the CSV loader, runs the exact decrease test, and reports counts, rates, pooled
and block-standardized risk differences, p-value, decision, and interpretation.
Choose alpha on the command line (it defaults to 0.05):

```bash
python examples/simulated_trial.py --alpha 0.05
```

Recreate the CSV with the fixed seed:

```bash
python examples/generate_simulated_trial.py
```

The simulation is informed by the RECOVERY Collaborative Group trial, which
reported 28-day mortality of 29.3% with dexamethasone versus 41.4% with usual
care among patients receiving invasive mechanical ventilation at
randomization (age-adjusted rate ratio 0.64):
[RECOVERY, *Dexamethasone in Hospitalized Patients with Covid-19—Preliminary
Report*, NEJM 2021;384:693–704, doi:10.1056/NEJMoa2021436](https://pmc.ncbi.nlm.nih.gov/articles/PMC7383595/).
The simulation uses a rough risk ratio of 0.71 (the ratio of those reported
event proportions), with control risks varying from 30% to 50% across blocks;
these block-specific probabilities and this small 1:1 block design are
illustrative assumptions, not study data or the RECOVERY randomization
scheme. Treatment is assigned by sampling exactly three participants per
block, then each binary outcome is generated using that arm's block-specific
risk. The fixed seed is `20261203`. The CSV is entirely simulated, and the
seed and scenario were not selected to obtain a significant result.

`randomization_test` accepts `alpha` (default `0.05`), which must be strictly
between 0 and 1. It affects only the summary decision (`p_value <= alpha`),
not the exact p-value. Float alpha values are interpreted using their shortest
decimal string (so `0.3` means exactly `3/10` for the decision); a
`Fraction` alpha is compared and reported exactly. No tolerance is applied. A non-significant
result is described as not rejecting
the global sharp null, not as proof of no effect.

The summary reports exact `Fraction` values for the observed arm rates and
two descriptive differences:

- `risk_difference` is the **pooled** treated event rate minus the pooled
  control event rate. Each arm weights blocks according to its own allocation.
  It is `None` if an arm has no participants overall.
- `standardized_risk_difference` is the sum over blocks of
  `(n_i / sum(n_i)) * (x_i / m_i - (y_i - x_i) / (n_i - m_i))`.
  It compares within-block observed rates and weights each block by its share
  of participants. It is `None` if either arm is absent from any block.

The differences may disagree when allocation ratios vary across blocks.
They summarize observed outcomes; neither is the statistic used by the exact
test. The test uses `T = sum(x_i)` and the specified block randomization
distribution under the global sharp null, not a null distribution of either
risk difference.

The original block-summary worked example remains available:

```bash
python examples/worked_example.py
```

Participant-level CSV data can be loaded with explicit columns and the
fixed block size and treated count declared for every block:

```python
from matched_randtest import load_blocks_from_csv, randomization_test

blocks = load_blocks_from_csv(
    "matched_data.csv",
    id_column="participant_id",
    block_column="block_id",
    arm_column="assignment",
    outcome_column="success",
    treatment_label="treated",
    control_label="control",
    block_sizes={"block-1": 6, "block-2": 4},
    treated_counts={"block-1": 2, "block-2": 1},
)
result = randomization_test(blocks, alternative="increase")
```

The loader rejects duplicate participant IDs, missing or invalid values,
unknown arm labels, malformed rows, and any mismatch between the CSV
block IDs, sizes, or assignments and the declared design. Size errors identify
the affected block and the number of missing or extra participant rows.

For the optional plot, pass the `TestResult` (not only the distribution) so the selected tail can be highlighted:

```python
from matched_randtest import plot_null_distribution

ax = plot_null_distribution(result)
```

Run the lightweight benchmark:

```bash
python benchmarks/benchmark.py
```

## Assumptions and interpretation

Each `Block(n=N, m=m, y=y, x=x)` states that a block has `N` participants, exactly `m` are assigned to treatment, `y` participants have success outcomes, and `x` of the treated participants have successes. Every subset of `m` participants is equally likely to receive treatment within a block, and blocks are independent.

The exact p-value is for Fisher's global sharp null: treatment assignment changes no participant's outcome. It is **not** appropriate for observationally matched data or arbitrary assignment mechanisms. The package does not accept eligibility restrictions, forbidden allocations, non-uniform probabilities, or cross-block balance constraints.

Supported alternatives are:

- `"increase"`: inclusive right tail `T >= T_obs`;
- `"decrease"`: inclusive left tail `T <= T_obs`.

The result preserves integer assignment counts. `p_value` is a `fractions.Fraction`, while `p_value_float` is only a convenience conversion.
