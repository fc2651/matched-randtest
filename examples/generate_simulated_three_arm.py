"""Generate a synthetic three-arm diabetes-prevention trial CSV."""

import csv
import random
from pathlib import Path


SEED = 20261204
BLOCKS = (
    ("block-1", 0.200),
    ("block-2", 0.240),
    ("block-3", 0.270),
    ("block-4", 0.289),
    ("block-5", 0.320),
    ("block-6", 0.350),
    ("block-7", 0.380),
    ("block-8", 0.263),
)
ARM_SIZE = 3
OUTPUT_PATH = Path(__file__).with_name("simulated_three_arm.csv")


def generate(path: Path) -> None:
    rng = random.Random(SEED)
    with path.open("w", newline="", encoding="utf-8") as csv_file:
        writer = csv.writer(csv_file, lineterminator="\n")
        writer.writerow(["participant_id", "block_id", "arm", "no_diabetes_3y"])
        for block_id, control_risk in BLOCKS:
            participants = [
                f"{block_id}-p{index:02d}"
                for index in range(1, 3 * ARM_SIZE + 1)
            ]
            randomized = rng.sample(participants, len(participants))
            arm_by_participant = {
                participant: arm
                for arm, assigned in (
                    ("lifestyle", randomized[:ARM_SIZE]),
                    ("metformin", randomized[ARM_SIZE:2 * ARM_SIZE]),
                    ("placebo", randomized[2 * ARM_SIZE:]),
                )
                for participant in assigned
            }
            diabetes_risks = {
                "lifestyle": control_risk * 144 / 289,
                "metformin": control_risk * 217 / 289,
                "placebo": control_risk,
            }
            for participant in participants:
                arm = arm_by_participant[participant]
                no_diabetes = int(rng.random() >= diabetes_risks[arm])
                writer.writerow([participant, block_id, arm, no_diabetes])


if __name__ == "__main__":
    generate(OUTPUT_PATH)
