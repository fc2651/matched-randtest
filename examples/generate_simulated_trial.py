"""Generate a reproducible synthetic two-arm blocked-trial CSV."""

import csv
import random
from pathlib import Path


SEED = 20261203
BLOCKS = (
    ("block-1", 0.30),
    ("block-2", 0.34),
    ("block-3", 0.38),
    ("block-4", 0.42),
    ("block-5", 0.46),
    ("block-6", 0.50),
    ("block-7", 0.36),
    ("block-8", 0.44),
)
PARTICIPANTS_PER_BLOCK = 6
TREATED_PER_BLOCK = 3
TREATMENT_RISK_RATIO = 0.71
OUTPUT_PATH = Path(__file__).with_name("simulated_trial.csv")


def main() -> None:
    rng = random.Random(SEED)
    with OUTPUT_PATH.open("w", newline="", encoding="utf-8") as csv_file:
        writer = csv.writer(csv_file)
        writer.writerow(["participant_id", "block_id", "arm", "death_28d"])

        for block_id, control_risk in BLOCKS:
            participant_ids = [
                f"{block_id}-p{participant_number:02d}"
                for participant_number in range(1, PARTICIPANTS_PER_BLOCK + 1)
            ]
            treated_ids = set(rng.sample(participant_ids, TREATED_PER_BLOCK))
            treatment_risk = control_risk * TREATMENT_RISK_RATIO

            for participant_id in participant_ids:
                treated = participant_id in treated_ids
                arm = "dexamethasone" if treated else "usual_care"
                event_risk = treatment_risk if treated else control_risk
                death_28d = int(rng.random() < event_risk)
                writer.writerow(
                    [participant_id, block_id, arm, death_28d]
                )


if __name__ == "__main__":
    main()
