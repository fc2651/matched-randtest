"""Analyze the simulated three-arm diabetes-prevention trial."""

import argparse
from fractions import Fraction
from pathlib import Path

from matched_randtest import load_three_arm_blocks_from_csv, three_arm_gatekeeping_test


BLOCK_IDS = tuple(f"block-{index}" for index in range(1, 9))
DATA_PATH = Path(__file__).with_name("simulated_three_arm.csv")


def parse_alpha(value: str) -> float:
    try:
        alpha = float(value)
    except ValueError as exc:
        raise argparse.ArgumentTypeError("alpha must be a number") from exc
    if not 0 < alpha < 1:
        raise argparse.ArgumentTypeError("alpha must be strictly between 0 and 1")
    return alpha


def main(alpha: float) -> None:
    blocks = load_three_arm_blocks_from_csv(
        DATA_PATH,
        id_column="participant_id",
        block_column="block_id",
        arm_column="arm",
        outcome_column="no_diabetes_3y",
        a_label="lifestyle",
        b_label="metformin",
        c_label="placebo",
        block_sizes={block_id: 9 for block_id in BLOCK_IDS},
        arm_counts={block_id: (3, 3, 3) for block_id in BLOCK_IDS},
    )
    result = three_arm_gatekeeping_test(blocks, alpha=alpha)
    print("Validated simulated trial: 8 blocks of 9, with 3 per arm.")
    for label, count_name, success_name in (
        ("A (lifestyle)", "m_a", "x_a"),
        ("B (metformin)", "m_b", "x_b"),
        ("C (placebo)", "m_c", "x_c"),
    ):
        total = sum(getattr(block, count_name) for block in blocks)
        successes = sum(getattr(block, success_name) for block in blocks)
        print(f"{label} no-diabetes outcomes: {successes}/{total} (rate {Fraction(successes, total)})")
    global_result = result.global_result
    print(f"Block-size-weighted A-C: {global_result.observed_a}")
    print(f"Block-size-weighted B-C: {global_result.observed_b}")
    print(f"Global maximum: {global_result.observed_max}")
    print(
        f"Global exact p-value: {global_result.p_value} "
        f"({global_result.tail_assignment_count}/{global_result.total_assignment_count} assignments)"
    )
    print(f"Global decision: {global_result.conclusion}")
    for pair in (result.a_vs_c, result.b_vs_c):
        print(f"{pair.comparison} raw conditional p-value: {pair.p_value}; {pair.conclusion}")
    if result.a_vs_b is None:
        print("A vs B: not tested (gate closed)")
    else:
        print(f"A vs B two-sided p-value: {result.a_vs_b.p_value}; {result.a_vs_b.conclusion}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--alpha",
        type=parse_alpha,
        default=0.05,
        help="decision threshold strictly between 0 and 1 (default: 0.05)",
    )
    arguments = parser.parse_args()
    main(arguments.alpha)
