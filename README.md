# matched-randtest

`matched-randtest` performs exact randomization tests for a binary outcome in independent matched blocks, including two-arm one-sided tests and a three-arm global test. It is a `src/`-layout Python package for Python 3.10 or newer.

[View the package on PyPI](https://pypi.org/project/matched-randtest/).

For researchers analyzing binary outcomes from independently randomized,
fixed-allocation blocks, the package checks participant-level CSV data against
the declared design and reports exact tests alongside outcome summaries,
including a three-arm gated workflow. There is overlap with
[`stats3`](https://github.com/rleyvasal/stats3), which also offers exact
stratified two-by-two testing; `stats3` is a broader R-style statistics
toolkit, while this package focuses on the blocked randomization workflows
described here.

## Installation

```bash
pip install matched-randtest
```

For plotting:

```bash
pip install "matched-randtest[plot]"
```

The exact statistical core has no third-party runtime dependencies.

## Worked example

The main example analyzes the **simulated** three-arm diabetes-prevention
trial in [`examples/simulated_three_arm.csv`](./examples/simulated_three_arm.csv).
The scenario is informed by the Diabetes Prevention Program trial; the
[simulation description](#simulated-three-arm-trial) identifies the published
rates and the assumptions used to generate the data.

The loader checks the declared eight blocks of nine participants with three
assigned to each arm before running the global and gated pairwise exact tests:

```bash
python examples/simulated_three_arm.py --alpha 0.05
```

The script reports arm counts and rates, weighted contrasts, exact p-values,
and gate-controlled decisions. `--alpha` defaults to 0.05 and affects decisions,
not the p-values. A/B is not tested unless its gate opens.

```python
from matched_randtest import load_three_arm_blocks_from_csv, three_arm_gatekeeping_test

block_ids = [f"block-{i}" for i in range(1, 9)]
blocks = load_three_arm_blocks_from_csv(
    "examples/simulated_three_arm.csv",
    id_column="participant_id",
    block_column="block_id",
    arm_column="arm",
    outcome_column="no_diabetes_3y",
    a_label="lifestyle",
    b_label="metformin",
    c_label="placebo",
    block_sizes={block_id: 9 for block_id in block_ids},
    arm_counts={block_id: (3, 3, 3) for block_id in block_ids},
)
results = three_arm_gatekeeping_test(blocks, alpha=0.05)
print(results.global_result.p_value, results.global_result.conclusion)
print(results.a_vs_c.p_value, results.a_vs_c.conclusion)
print(results.b_vs_c.p_value, results.b_vs_c.conclusion)
print(results.a_vs_b if results.a_vs_b is not None else "A vs B: not tested")
```

The `arm_counts` tuples are ordered A, B, C. Block IDs, sizes, and all three
positive allocation counts must be declared in advance. Missing or extra rows,
absent or undeclared blocks, and assignment mismatches are rejected rather
than inferred from the CSV. These checks cannot identify a substitution that
preserves all counts without an independent participant roster.

## Two-arm worked example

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

## Three-arm global and pairwise tests

### Simulated three-arm trial

[`examples/simulated_three_arm.csv`](./examples/simulated_three_arm.csv)
contains **simulated**, not actual participant, data for a hypothetical
three-arm diabetes-prevention trial. Recreate it with:

```bash
python examples/generate_simulated_three_arm.py
```

The scenario is guided by the Diabetes Prevention Program Research Group,
[*Reduction in the Incidence of Type 2 Diabetes with Lifestyle Intervention
or Metformin*](https://pmc.ncbi.nlm.nih.gov/articles/PMC1370926/),
NEJM 2002;346:393–403, doi:10.1056/NEJMoa012512. The study estimated
three-year cumulative diabetes incidence of 28.9% for placebo, 21.7% for
metformin and 14.4% for intensive lifestyle intervention.

The generated dataset is **not** from that study. It assumes eight independent
blocks of nine people, with exactly three assigned to each of lifestyle (A),
metformin (B), and placebo (C) by a uniformly sampled within-block allocation.
Block-specific placebo diabetes risks are `0.200, 0.240, 0.270, 0.289, 0.320,
0.350, 0.380, 0.263`; their mean is 0.289. Assumed metformin and lifestyle
risks multiply each block's placebo risk by `217/289` and `144/289`,
respectively. Those block-level risks, common risk ratios, small sample size,
and 1:1:1 matched-block design are illustrative assumptions, not study
estimates for individual blocks or the study's allocation protocol.

Using seed `20261204`, the script randomizes each block and independently
draws each person's binary three-year outcome conditional on its assigned arm
and block. The `no_diabetes_3y` column is 1 for no diabetes and 0 for
diabetes, so a higher rate is favorable. The simulation makes no claims about
real patients and was not tuned to obtain statistical significance.

For A, B and control C, `three_arm_global_test` tests the global sharp null
that changing assignment between any of the three arms changes no participant's
binary outcome. It requires a positive fixed count for **each** arm in **every**
block; arm counts may differ within and across blocks. Every labeled
allocation with those counts must be equally likely within a block, with
independent assignments across blocks. Observed success counts must be feasible
and sum to the block's total successes.

```python
from matched_randtest import ThreeArmBlock, three_arm_global_test

blocks = [
    ThreeArmBlock("one", n=4, m_a=2, m_b=1, m_c=1,
                  y=2, x_a=1, x_b=1, x_c=0),
    ThreeArmBlock("two", n=5, m_a=1, m_b=1, m_c=3,
                  y=2, x_a=0, x_b=1, x_c=1),
]
result = three_arm_global_test(blocks, alpha=0.05)
print(result.observed_a, result.observed_b, result.observed_max)
print(result.assignment_counts)  # (A-C contrast, B-C contrast) -> integer count
print(result.tail_assignment_count, result.total_assignment_count)
print(result.p_value, result.significant, result.conclusion)
```

For each block, the two contrasts are its A-minus-C and B-minus-C success
rates, weighted by `n_i / sum(n_i)`. The test statistic is the maximum of
their sums; its inclusive upper tail tests for an increase in either contrast.
Joint distribution keys and the p-value are exact `Fraction` values; counts
are integers. As with the two-arm test, `alpha` only changes the decision.

`three_arm_global_test` alone is a global-null test; it provides no pairwise
inference. For global-gated pairwise tests, use:

```python
from matched_randtest import three_arm_gatekeeping_test

tests = three_arm_gatekeeping_test(blocks, alpha=0.05)
print("Global:", tests.global_result.p_value, tests.global_result.conclusion)
print("A vs C:", tests.a_vs_c.p_value, tests.a_vs_c.conclusion)
print("B vs C:", tests.b_vs_c.p_value, tests.b_vs_c.conclusion)
if tests.a_vs_b is None:
    print("A vs B: not tested (gate closed)")
else:
    print("A vs B:", tests.a_vs_b.p_value, tests.a_vs_b.conclusion)
```

For A/C and B/C the test holds assignments to the other treatment arm fixed;
within each block it re-randomizes the two remaining arms with their fixed
counts. The statistic is the same block-size-weighted within-block rate
difference used by the global test. Both p-values use inclusive upper tails.
These p-values are **raw conditional p-values**, not multiplicity-adjusted
p-values: `eligible` indicates whether the global gate passed, and
`significant` indicates the gate-controlled decision. The A/B test is only
computed if the global test and both A/C and B/C tests reject. It holds C
fixed and uses `min(1, 2 * min(lower_tail, upper_tail))`, with inclusive
tails, for its exact conservative two-sided p-value. When its gate is closed,
`a_vs_b` is `None`.

The null for each pair is the **sharp equality** of those two potential
outcomes for every participant; rejection of a sharp null is not a claim about
the average effect or about every participant's effect direction. The global
test assumes the global sharp null, while each conditional pairwise
distribution does not assume that the excluded arm has no effect.
Given the excluded arm's assignments, the remaining participants are
uniformly randomized between the tested arms in each block. A pairwise
p-value is therefore valid under its own sharp null. Requiring other tests
to reject before a pairwise rejection can only reduce its probability.
Under the stated randomization design, this fixed gatekeeping procedure
controls strong family-wise error at alpha for these three sharp equality
nulls: if all are true, any rejection requires a global rejection; if just one
control comparison is true, rejecting it requires its valid conditional test
to reject; if A/B alone is true, rejecting it requires its conditional test to
reject. If A/B and either control comparison are true, all three are true by
transitivity. This argument does not automatically apply to average-effect or
directional inequality nulls. A non-rejection is not proof of no effect.

The three-arm procedure uses weighted rate contrasts, conditional pairwise
tests, and the stated A/B gate.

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

Run the lightweight two-arm and three-arm benchmarks:

```bash
python benchmarks/benchmark.py
python benchmarks/benchmark_three_arm.py
```

The [benchmark report](./benchmarks/BENCHMARK_REPORT.md) records the measured
designs, environment, runtimes, support sizes, and memory measurements where
available. These are examples from one environment, not runtime guarantees
or limits on supported problem sizes. DP cost depends on the design and the
number of distinct intermediate states; support size counts states, not
transitions. The three-arm memory figures use `tracemalloc` and do not measure
total process memory.

## Assumptions and interpretation

Each `Block(n=N, m=m, y=y, x=x)` states that a block has `N` participants, exactly `m` are assigned to treatment, `y` participants have success outcomes, and `x` of the treated participants have successes. Every subset of `m` participants is equally likely to receive treatment within a block, and blocks are independent.

The exact p-value is for Fisher's global sharp null: treatment assignment changes no participant's outcome. It is **not** appropriate for observationally matched data or arbitrary assignment mechanisms. The package does not accept eligibility restrictions, forbidden allocations, non-uniform probabilities, or cross-block balance constraints.

Supported two-arm alternatives are:

- `"increase"`: inclusive right tail `T >= T_obs`;
- `"decrease"`: inclusive left tail `T <= T_obs`.

The result preserves integer assignment counts. `p_value` is a `fractions.Fraction`, while `p_value_float` is only a convenience conversion.

Assignment counts are counts of allowed random allocations, not participant
counts. For the two-arm test, each distribution count gives the number of
combinations of allowed within-block assignments across the full design
producing that total treated success count, `T`.
The denominator is the product of `choose(n_i, m_i)` over blocks, and the
one-sided exact p-value is the inclusive tail count divided by this
denominator.

For the three-arm global test, each joint distribution count gives the number
of labeled block allocations producing that weighted pair of contrasts. Its
denominator is the product of
`choose(n_i, m_a_i) * choose(n_i - m_a_i, m_b_i)` over blocks. The global
p-value is the inclusive upper-tail allocation count for the maximum
contrast divided by that denominator. Pairwise tests use conditional
allocation counts and denominators after holding the excluded arm fixed; their
p-values are conditional sharp-null p-values and are not multiplicity
adjusted.

For the two-arm DP, `peak_dp_support_size` is the largest number of distinct
`T` values after processing a block, and `cumulative_dp_states_visited` sums
those support sizes across blocks. Neither diagnostic counts DP transitions.
The benchmark reports final joint support for three-arm designs. These state
counts are useful for describing the tested designs, but do not by themselves
predict runtime or memory use.

## Correctness checks

The tests compare exact two-arm distributions and the supplied worked example
against direct assignment enumeration. Three-arm joint and conditional
distributions are also compared with labeled-allocation enumeration on small
designs. The gatekeeping rule is checked over complete assignments for
all-true and partial sharp-null configurations; these finite checks are
sanity checks, not a proof of strong FWER control.

Run the tests with Matplotlib's non-GUI backend:

```powershell
# Windows PowerShell
$env:MPLBACKEND = "Agg"; python -m pytest
```

```bash
# macOS or Linux
MPLBACKEND=Agg python -m pytest
```
