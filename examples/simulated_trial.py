"""Analyze the included synthetic participant-level trial CSV."""

import argparse
from pathlib import Path

from matched_randtest import load_blocks_from_csv, randomization_test


BLOCK_IDS = tuple(f"block-{index}" for index in range(1, 9))
DATA_PATH = Path(__file__).with_name("simulated_trial.csv")


def parse_alpha(value: str) -> float:
    try:
        alpha = float(value)
    except ValueError as exc:
        raise argparse.ArgumentTypeError("alpha must be a number") from exc
    if not 0 < alpha < 1:
        raise argparse.ArgumentTypeError("alpha must be strictly between 0 and 1")
    return alpha


def main(alpha: float) -> None:
    blocks = load_blocks_from_csv(
        DATA_PATH,
        id_column="participant_id",
        block_column="block_id",
        arm_column="arm",
        outcome_column="death_28d",
        treatment_label="dexamethasone",
        control_label="usual_care",
        block_sizes={block_id: 6 for block_id in BLOCK_IDS},
        treated_counts={block_id: 3 for block_id in BLOCK_IDS},
    )
    result = randomization_test(blocks, alternative="decrease", alpha=alpha)
    summary = result.summary

    if summary is None:
        raise RuntimeError("randomization_test did not produce its result summary")

    print(f"Treatment events: {summary.treatment_events}/{summary.treatment_total}")
    print(f"Treatment rate: {summary.treatment_rate}")
    print(f"Control events: {summary.control_events}/{summary.control_total}")
    print(f"Control rate: {summary.control_rate}")
    print(f"Pooled risk difference (treatment - control): {summary.risk_difference}")
    standardized = (
        str(summary.standardized_risk_difference)
        if summary.standardized_risk_difference is not None
        else "unavailable (an arm is absent from at least one block)"
    )
    print(
        "Block-standardized risk difference (weighted by block size): "
        f"{standardized}"
    )
    print(f"Exact p-value: {summary.p_value}")
    print(f"Decision at alpha={summary.alpha}: {summary.conclusion}")
    if summary.significant:
        print(
            "Interpretation: the observed data provide evidence against the "
            "global sharp null for the decrease alternative."
        )
    else:
        print(
            "Interpretation: this non-significant result is not proof of no effect."
        )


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
