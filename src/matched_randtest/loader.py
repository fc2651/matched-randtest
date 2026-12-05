"""CSV loading for participant-level two-arm matched-block data."""

from __future__ import annotations

import csv
from collections.abc import Mapping
from os import PathLike

from .core import Block, validate_blocks


def load_blocks_from_csv(
    path: str | PathLike[str],
    *,
    id_column: str,
    block_column: str,
    arm_column: str,
    outcome_column: str,
    treatment_label: str,
    control_label: str,
    block_sizes: Mapping[str, int],
    treated_counts: Mapping[str, int],
) -> tuple[Block, ...]:
    """Load participant rows and validate them against fixed block allocations.

    ``block_sizes`` and ``treated_counts`` explicitly declare each block's
    participant count and number assigned to treatment. Their keys must exactly
    match the block identifiers in the file.
    """

    column_names = (id_column, block_column, arm_column, outcome_column)
    if any(not isinstance(name, str) or not name for name in column_names):
        raise TypeError("column names must be nonempty strings")
    if len(set(column_names)) != len(column_names):
        raise ValueError("ID, block, arm, and outcome columns must be distinct")
    if (
        not isinstance(treatment_label, str)
        or not treatment_label
        or not isinstance(control_label, str)
        or not control_label
    ):
        raise TypeError("treatment_label and control_label must be nonempty strings")
    if treatment_label == control_label:
        raise ValueError("treatment_label and control_label must be different")
    if not isinstance(block_sizes, Mapping) or not block_sizes:
        raise TypeError("block_sizes must be a nonempty mapping of block IDs to sizes")
    if not isinstance(treated_counts, Mapping) or not treated_counts:
        raise TypeError("treated_counts must be a nonempty mapping of block IDs to counts")

    for block_id, size in block_sizes.items():
        if not isinstance(block_id, str) or not block_id:
            raise TypeError("block_sizes keys must be nonempty string block IDs")
        if type(size) is not int:
            raise TypeError(
                f"block_sizes[{block_id!r}] must be a Python int; "
                "booleans and floats are not allowed"
            )
        if size < 1:
            raise ValueError(f"block_sizes[{block_id!r}] must be at least 1")

    for block_id, count in treated_counts.items():
        if not isinstance(block_id, str) or not block_id:
            raise TypeError("treated_counts keys must be nonempty string block IDs")
        if type(count) is not int:
            raise TypeError(
                f"treated_counts[{block_id!r}] must be a Python int; "
                "booleans and floats are not allowed"
            )
        if count < 0:
            raise ValueError(f"treated_counts[{block_id!r}] cannot be negative")

    size_blocks = set(block_sizes)
    count_blocks = set(treated_counts)
    if size_blocks != count_blocks:
        details = []
        if size_blocks - count_blocks:
            details.append(
                "missing treated counts for block IDs "
                + repr(sorted(size_blocks - count_blocks))
            )
        if count_blocks - size_blocks:
            details.append(
                "missing block sizes for block IDs "
                + repr(sorted(count_blocks - size_blocks))
            )
        raise ValueError("block design declarations do not match: " + "; ".join(details))

    for block_id, count in treated_counts.items():
        if count > block_sizes[block_id]:
            raise ValueError(
                f"block {block_id!r}: declared treated count {count} "
                f"exceeds declared block size {block_sizes[block_id]}"
            )

    required_columns = set(column_names)
    block_totals: dict[str, dict[str, int]] = {}
    seen_ids: set[str] = set()

    try:
        with open(path, newline="", encoding="utf-8-sig") as csv_file:
            reader = csv.reader(csv_file, strict=True)
            try:
                header = next(reader)
            except StopIteration as exc:
                raise ValueError("CSV file is empty") from exc

            if not header:
                raise ValueError("CSV header is empty")
            if len(set(header)) != len(header):
                raise ValueError("CSV header contains duplicate column names")

            missing_columns = required_columns.difference(header)
            if missing_columns:
                raise ValueError(
                    "CSV is missing required columns: "
                    + ", ".join(sorted(missing_columns))
                )

            indexes = {name: header.index(name) for name in required_columns}
            id_index = indexes[id_column]
            block_index = indexes[block_column]
            arm_index = indexes[arm_column]
            outcome_index = indexes[outcome_column]

            for row in reader:
                line_number = reader.line_num
                if not row:
                    raise ValueError(f"CSV line {line_number}: blank rows are not allowed")
                if len(row) != len(header):
                    raise ValueError(
                        f"CSV line {line_number}: expected {len(header)} fields, "
                        f"found {len(row)}"
                    )

                participant_id = row[id_index]
                block_id = row[block_index]
                arm = row[arm_index]
                outcome_text = row[outcome_index]
                fields = {
                    id_column: participant_id,
                    block_column: block_id,
                    arm_column: arm,
                    outcome_column: outcome_text,
                }
                for name, value in fields.items():
                    if not value.strip():
                        raise ValueError(
                            f"CSV line {line_number}: column {name!r} is missing"
                        )

                if participant_id in seen_ids:
                    raise ValueError(
                        f"CSV line {line_number}: duplicate participant ID "
                        f"{participant_id!r}"
                    )
                seen_ids.add(participant_id)

                if arm not in (treatment_label, control_label):
                    raise ValueError(
                        f"CSV line {line_number}: arm value {arm!r} is neither "
                        f"treatment label {treatment_label!r} nor control label "
                        f"{control_label!r}"
                    )
                if outcome_text not in ("0", "1"):
                    raise ValueError(
                        f"CSV line {line_number}: outcome must be '0' or '1', "
                        f"found {outcome_text!r}"
                    )

                totals = block_totals.setdefault(
                    block_id,
                    {"n": 0, "observed_m": 0, "y": 0, "x": 0},
                )
                outcome = int(outcome_text)
                totals["n"] += 1
                totals["y"] += outcome
                if arm == treatment_label:
                    totals["observed_m"] += 1
                    totals["x"] += outcome
    except csv.Error as exc:
        raise ValueError(f"invalid CSV near line {reader.line_num}: {exc}") from exc

    if not block_totals:
        raise ValueError("CSV contains no participant rows")

    observed_blocks = set(block_totals)
    declared_blocks = set(block_sizes)
    missing_design = observed_blocks - declared_blocks
    extra_design = declared_blocks - observed_blocks
    if missing_design or extra_design:
        details = []
        if missing_design:
            details.append("CSV contains undeclared block IDs " + repr(sorted(missing_design)))
        if extra_design:
            details.append("declared block IDs absent from CSV " + repr(sorted(extra_design)))
        raise ValueError("block design does not match CSV: " + "; ".join(details))

    blocks = []
    for block_id, totals in block_totals.items():
        expected_n = block_sizes[block_id]
        if totals["n"] != expected_n:
            difference = abs(expected_n - totals["n"])
            row_word = "row" if difference == 1 else "rows"
            if totals["n"] < expected_n:
                row_difference = f"{difference} missing {row_word}"
            else:
                row_difference = f"{difference} extra {row_word}"
            raise ValueError(
                f"block {block_id!r}: expected {expected_n} participant rows, "
                f"found {totals['n']} ({row_difference})"
            )

        expected_m = treated_counts[block_id]
        if totals["observed_m"] != expected_m:
            raise ValueError(
                f"block {block_id!r}: found {totals['observed_m']} treatment "
                f"assignments; declared design requires {expected_m}"
            )
        blocks.append(
            Block(
                block_id=block_id,
                n=totals["n"],
                m=expected_m,
                y=totals["y"],
                x=totals["x"],
            )
        )

    return validate_blocks(blocks)
