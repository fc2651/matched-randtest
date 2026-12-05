"""CSV loading for participant-level matched-block data."""

from __future__ import annotations

import csv
from collections.abc import Iterator, Mapping
from os import PathLike

from .core import Block, validate_blocks
from .three_arm import ThreeArmBlock, validate_three_arm_blocks


def _validate_column_names(column_names: tuple[str, str, str, str]) -> None:
    if any(not isinstance(name, str) or not name for name in column_names):
        raise TypeError("column names must be nonempty strings")
    if len(set(column_names)) != len(column_names):
        raise ValueError("ID, block, arm, and outcome columns must be distinct")


def _validate_block_sizes(block_sizes: Mapping[str, int]) -> None:
    if not isinstance(block_sizes, Mapping) or not block_sizes:
        raise TypeError("block_sizes must be a nonempty mapping of block IDs to sizes")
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


def _read_participant_rows(
    path: str | PathLike[str],
    column_names: tuple[str, str, str, str],
    arm_labels: tuple[str, ...],
) -> Iterator[tuple[str, str, str, int]]:
    required_columns = set(column_names)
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
                    "CSV is missing required columns: " + ", ".join(sorted(missing_columns))
                )
            indexes = [header.index(name) for name in column_names]
            for row in reader:
                line_number = reader.line_num
                if not row:
                    raise ValueError(f"CSV line {line_number}: blank rows are not allowed")
                if len(row) != len(header):
                    raise ValueError(
                        f"CSV line {line_number}: expected {len(header)} fields, "
                        f"found {len(row)}"
                    )
                values = [row[index] for index in indexes]
                for name, value in zip(column_names, values):
                    if not value.strip():
                        raise ValueError(f"CSV line {line_number}: column {name!r} is missing")
                participant_id, block_id, arm, outcome_text = values
                if participant_id in seen_ids:
                    raise ValueError(
                        f"CSV line {line_number}: duplicate participant ID {participant_id!r}"
                    )
                seen_ids.add(participant_id)
                if arm not in arm_labels:
                    if len(arm_labels) == 2:
                        raise ValueError(
                            f"CSV line {line_number}: arm value {arm!r} is neither "
                            f"treatment label {arm_labels[0]!r} nor control label "
                            f"{arm_labels[1]!r}"
                        )
                    raise ValueError(
                        f"CSV line {line_number}: arm value {arm!r} is not "
                        f"one of the declared labels {arm_labels!r}"
                    )
                if outcome_text not in ("0", "1"):
                    raise ValueError(
                        f"CSV line {line_number}: outcome must be '0' or '1', "
                        f"found {outcome_text!r}"
                    )
                yield participant_id, block_id, arm, int(outcome_text)
    except csv.Error as exc:
        raise ValueError(f"invalid CSV near line {reader.line_num}: {exc}") from exc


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
    _validate_column_names(column_names)
    if (
        not isinstance(treatment_label, str)
        or not treatment_label
        or not isinstance(control_label, str)
        or not control_label
    ):
        raise TypeError("treatment_label and control_label must be nonempty strings")
    if treatment_label == control_label:
        raise ValueError("treatment_label and control_label must be different")
    _validate_block_sizes(block_sizes)
    if not isinstance(treated_counts, Mapping) or not treated_counts:
        raise TypeError("treated_counts must be a nonempty mapping of block IDs to counts")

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

    block_totals: dict[str, dict[str, int]] = {}
    for _, block_id, arm, outcome in _read_participant_rows(
        path, column_names, (treatment_label, control_label)
    ):
        totals = block_totals.setdefault(
            block_id, {"n": 0, "observed_m": 0, "y": 0, "x": 0}
        )
        totals["n"] += 1
        totals["y"] += outcome
        if arm == treatment_label:
            totals["observed_m"] += 1
            totals["x"] += outcome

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


def load_three_arm_blocks_from_csv(
    path: str | PathLike[str],
    *,
    id_column: str,
    block_column: str,
    arm_column: str,
    outcome_column: str,
    a_label: str,
    b_label: str,
    c_label: str,
    block_sizes: Mapping[str, int],
    arm_counts: Mapping[str, tuple[int, int, int]],
) -> tuple[ThreeArmBlock, ...]:
    """Load three-arm participant rows using declared block sizes and A/B/C counts.

    Both mappings must declare exactly the observed block IDs; each arm count
    tuple is ordered A, B, C and all three counts must be positive.
    """

    column_names = (id_column, block_column, arm_column, outcome_column)
    _validate_column_names(column_names)
    labels = (a_label, b_label, c_label)
    if any(not isinstance(label, str) or not label for label in labels):
        raise TypeError("arm labels must be nonempty strings")
    if len(set(labels)) != 3:
        raise ValueError("A, B and C arm labels must be distinct")
    _validate_block_sizes(block_sizes)
    if not isinstance(arm_counts, Mapping) or not arm_counts:
        raise TypeError("arm_counts must be a nonempty mapping of block IDs to A/B/C counts")
    for block_id, counts in arm_counts.items():
        if not isinstance(block_id, str) or not block_id:
            raise TypeError("arm_counts keys must be nonempty string block IDs")
        if not isinstance(counts, tuple) or len(counts) != 3:
            raise TypeError(f"arm_counts[{block_id!r}] must be a tuple of three counts")
    if set(block_sizes) != set(arm_counts):
        raise ValueError(
            "block design declarations do not match: "
            f"missing arm counts for {sorted(set(block_sizes) - set(arm_counts))!r}; "
            f"missing block sizes for {sorted(set(arm_counts) - set(block_sizes))!r}"
        )

    declarations = [
        ThreeArmBlock(block_id, block_sizes[block_id], *counts, 0, 0, 0, 0)
        for block_id, counts in arm_counts.items()
    ]
    validate_three_arm_blocks(declarations)

    block_totals: dict[str, dict[str, list[int]]] = {}
    for _, block_id, arm, outcome in _read_participant_rows(path, column_names, labels):
        totals = block_totals.setdefault(block_id, {label: [0, 0] for label in labels})
        totals[arm][0] += 1
        totals[arm][1] += outcome

    if not block_totals:
        raise ValueError("CSV contains no participant rows")
    missing_design = set(block_totals) - set(block_sizes)
    absent_blocks = set(block_sizes) - set(block_totals)
    if missing_design or absent_blocks:
        details = []
        if missing_design:
            details.append("CSV contains undeclared block IDs " + repr(sorted(missing_design)))
        if absent_blocks:
            details.append("declared block IDs absent from CSV " + repr(sorted(absent_blocks)))
        raise ValueError("block design does not match CSV: " + "; ".join(details))

    blocks = []
    for block_id, totals in block_totals.items():
        observed_n = sum(totals[label][0] for label in labels)
        expected_n = block_sizes[block_id]
        if observed_n != expected_n:
            difference = abs(expected_n - observed_n)
            kind = "missing" if observed_n < expected_n else "extra"
            raise ValueError(
                f"block {block_id!r}: expected {expected_n} participant rows, "
                f"found {observed_n} ({difference} {kind} row(s))"
            )
        mismatches = [
            f"arm {label!r}: expected {expected_count} participant rows, "
            f"found {totals[label][0]}"
            for label, expected_count in zip(labels, arm_counts[block_id])
            if totals[label][0] != expected_count
        ]
        if mismatches:
            raise ValueError(f"block {block_id!r}: " + "; ".join(mismatches))
        m_a, m_b, m_c = arm_counts[block_id]
        x_a, x_b, x_c = (totals[label][1] for label in labels)
        blocks.append(
            ThreeArmBlock(
                block_id, expected_n, m_a, m_b, m_c, x_a + x_b + x_c, x_a, x_b, x_c
            )
        )
    return validate_three_arm_blocks(blocks)
