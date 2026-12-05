from pathlib import Path
from fractions import Fraction

import pytest

from matched_randtest import (
    Block,
    ThreeArmBlock,
    load_blocks_from_csv,
    load_three_arm_blocks_from_csv,
    randomization_test,
)


def write_csv(tmp_path, text):
    path = tmp_path / "blocks.csv"
    path.write_text(text, encoding="utf-8")
    return path


def load(path, block_sizes, treated_counts):
    return load_blocks_from_csv(
        path,
        id_column="participant",
        block_column="block",
        arm_column="arm",
        outcome_column="success",
        treatment_label="T",
        control_label="C",
        block_sizes=block_sizes,
        treated_counts=treated_counts,
    )


def load_three_arm(path, block_sizes, arm_counts, **kwargs):
    options = dict(
        id_column="participant",
        block_column="block",
        arm_column="arm",
        outcome_column="success",
        a_label="A",
        b_label="B",
        c_label="C",
        block_sizes=block_sizes,
        arm_counts=arm_counts,
    )
    options.update(kwargs)
    return load_three_arm_blocks_from_csv(path, **options)


def test_three_arm_loader_supports_unequal_block_sizes_and_allocations(tmp_path):
    path = write_csv(
        tmp_path,
        "participant,block,arm,success\n"
        "p1,b1,A,1\np2,b1,B,0\np3,b1,C,1\n"
        "p4,b2,A,1\np5,b2,A,0\np6,b2,B,1\np7,b2,C,0\np8,b2,C,1\n",
    )
    assert load_three_arm(path, {"b1": 3, "b2": 5}, {"b1": (1, 1, 1), "b2": (2, 1, 2)}) == (
        ThreeArmBlock("b1", 3, 1, 1, 1, 2, 1, 0, 1),
        ThreeArmBlock("b2", 5, 2, 1, 2, 3, 1, 1, 1),
    )


@pytest.mark.parametrize(
    ("sizes", "counts", "options", "error"),
    [
        ({"b1": True}, {"b1": (1, 1, 1)}, {}, "Python int"),
        ({"b1": 3}, {"b1": (True, 1, 1)}, {}, "Python int"),
        ({"b1": 3}, {"b1": (1, 0, 2)}, {}, "positive"),
        ({"b1": 4}, {"b1": (1, 1, 1)}, {}, "sum to n"),
        ({"b1": 3}, {"b1": (1, 1)}, {}, "tuple of three"),
        ({"b1": 3}, {"b2": (1, 1, 1)}, {}, "declarations do not match"),
        ({"b1": 3}, {"b1": (1, 1, 1)}, {"c_label": "A"}, "distinct"),
    ],
)
def test_three_arm_loader_rejects_invalid_design(tmp_path, sizes, counts, options, error):
    path = write_csv(tmp_path, "participant,block,arm,success\n")
    with pytest.raises((TypeError, ValueError), match=error):
        load_three_arm(path, sizes, counts, **options)


@pytest.mark.parametrize(
    ("rows", "sizes", "counts", "error"),
    [
        ("p1,b1,A,1\np1,b1,B,0\n", {"b1": 3}, {"b1": (1, 1, 1)}, "duplicate participant ID"),
        ("p1,b1,A,\n", {"b1": 3}, {"b1": (1, 1, 1)}, "success.*missing"),
        ("p1,b1,A,2\n", {"b1": 3}, {"b1": (1, 1, 1)}, "outcome must be"),
        ("p1,b1,D,1\n", {"b1": 3}, {"b1": (1, 1, 1)}, "arm value"),
        ("p1,b1,A,1\np2,b1,B,0\n", {"b1": 3}, {"b1": (1, 1, 1)}, "b1.*1 missing"),
        ("p1,b1,A,1\np2,b1,B,0\np3,b1,C,0\np4,b1,C,0\n", {"b1": 3}, {"b1": (1, 1, 1)}, "b1.*1 extra"),
        ("p1,b1,A,1\np2,b1,B,0\np3,b1,B,0\n", {"b1": 3}, {"b1": (1, 1, 1)}, "b1.*arm 'B'.*arm 'C'.*found 0"),
        ("p1,b2,A,1\n", {"b1": 3}, {"b1": (1, 1, 1)}, "undeclared.*b2.*absent.*b1"),
        ("p1,b1,A\n", {"b1": 3}, {"b1": (1, 1, 1)}, "expected 4 fields"),
    ],
)
def test_three_arm_loader_rejects_invalid_rows(tmp_path, rows, sizes, counts, error):
    path = write_csv(tmp_path, "participant,block,arm,success\n" + rows)
    with pytest.raises(ValueError, match=error):
        load_three_arm(path, sizes, counts)


def test_loads_valid_blocks_with_unequal_declared_allocations(tmp_path):
    path = write_csv(
        tmp_path,
        "participant,block,arm,success\n"
        "p1,b1,T,1\n"
        "p2,b1,C,0\n"
        "p3,b1,C,1\n"
        "p4,b2,T,0\n"
        "p5,b2,T,1\n"
        "p6,b2,C,0\n",
    )

    blocks = load(path, {"b1": 3, "b2": 3}, {"b1": 1, "b2": 2})

    assert blocks == (
        Block("b1", n=3, m=1, y=2, x=1),
        Block("b2", n=3, m=2, y=1, x=1),
    )


def test_loads_different_block_sizes_and_allocation_ratios(tmp_path):
    path = write_csv(
        tmp_path,
        "participant,block,arm,success\n"
        "p1,b1,T,1\n"
        "p2,b1,C,0\n"
        "p3,b2,T,0\n"
        "p4,b2,T,1\n"
        "p5,b2,C,1\n"
        "p6,b2,C,0\n"
        "p7,b2,C,0\n",
    )
    blocks = load(path, {"b1": 2, "b2": 5}, {"b1": 1, "b2": 2})
    assert blocks == (Block("b1", 2, 1, 1, 1), Block("b2", 5, 2, 2, 1))
    result = randomization_test(blocks)
    assert result.summary is not None
    assert result.summary.standardized_risk_difference == Fraction(17, 42)


@pytest.mark.parametrize(
    ("sizes", "counts", "message"),
    [
        ({"b1": True}, {"b1": 1}, "block_sizes"),
        ({"b1": 0}, {"b1": 0}, "at least 1"),
        ({"b1": 2}, {"b1": 3}, "exceeds declared block size"),
        ({"b1": 2}, {"b2": 1}, "declarations do not match"),
    ],
)
def test_rejects_invalid_size_and_allocation_declarations(tmp_path, sizes, counts, message):
    path = write_csv(tmp_path, "participant,block,arm,success\np1,b1,T,1\n")
    with pytest.raises((TypeError, ValueError), match=message):
        load(path, sizes, counts)


@pytest.mark.parametrize(
    ("text", "sizes", "counts", "error"),
    [
        (
            "participant,block,arm,success\np1,b1,T,1\np1,b1,C,0\n",
            {"b1": 2},
            {"b1": 1},
            "duplicate participant ID",
        ),
        (
            "participant,block,arm,success\np1,b1,T,\n",
            {"b1": 1},
            {"b1": 1},
            "success.*missing",
        ),
        (
            "participant,block,arm,success\np1,b1,T,2\n",
            {"b1": 1},
            {"b1": 1},
            "outcome must be",
        ),
        (
            "participant,block,arm,success\np1,b1,A,1\n",
            {"b1": 1},
            {"b1": 1},
            "arm value",
        ),
        (
            "participant,block,arm,success\np1,b1,T,1\np2,b1,C,0\n",
            {"b1": 2},
            {"b1": 2},
            "declared design requires",
        ),
        (
            "participant,block,arm,success\np1,b1,T,1\n",
            {"b1": 1},
            {},
            "nonempty mapping",
        ),
    ],
)
def test_rejects_invalid_data_and_design(tmp_path, text, sizes, counts, error):
    path = write_csv(tmp_path, text)
    with pytest.raises((TypeError, ValueError), match=error):
        load(path, sizes, counts)


def test_rejects_missing_and_extra_design_block_ids(tmp_path):
    path = write_csv(
        tmp_path,
        "participant,block,arm,success\n"
        "p1,b1,T,1\n"
        "p2,b2,C,0\n",
    )

    with pytest.raises(ValueError, match="CSV contains undeclared block IDs"):
        load(path, {"b1": 1}, {"b1": 1})
    with pytest.raises(ValueError, match="absent from CSV"):
        load(path, {"b1": 1, "b2": 1, "b3": 1}, {"b1": 1, "b2": 0, "b3": 0})


def test_rejects_invalid_csv_shape_and_duplicate_header(tmp_path):
    bad_shape = write_csv(
        tmp_path,
        "participant,block,arm,success\np1,b1,T,1,extra\n",
    )
    with pytest.raises(ValueError, match="expected 4 fields"):
        load(bad_shape, {"b1": 1}, {"b1": 1})

    duplicate_header = write_csv(
        tmp_path,
        "participant,block,arm,success,success\np1,b1,T,1,1\n",
    )
    with pytest.raises(ValueError, match="duplicate column"):
        load(duplicate_header, {"b1": 1}, {"b1": 1})


def test_rejects_missing_control_row_when_treated_count_matches(tmp_path):
    path = write_csv(
        tmp_path,
        "participant,block,arm,success\n"
        "p1,b1,T,1\n"
        "p2,b1,C,0\n",
    )

    with pytest.raises(ValueError, match=r"block 'b1'.*3 participant rows.*2.*1 missing"):
        load(path, {"b1": 3}, {"b1": 1})


def test_rejects_extra_rows_with_block_specific_error(tmp_path):
    path = write_csv(
        tmp_path,
        "participant,block,arm,success\n"
        "p1,b1,T,1\n"
        "p2,b1,C,0\n"
        "p3,b1,C,1\n",
    )

    with pytest.raises(ValueError, match=r"block 'b1'.*expected 2.*found 3.*1 extra"):
        load(path, {"b1": 2}, {"b1": 1})


def test_simulated_csv_matches_equivalent_block_inputs():
    csv_path = Path(__file__).parents[1] / "examples" / "simulated_trial.csv"
    block_ids = tuple(f"block-{index}" for index in range(1, 9))
    csv_blocks = load_blocks_from_csv(
        csv_path,
        id_column="participant_id",
        block_column="block_id",
        arm_column="arm",
        outcome_column="death_28d",
        treatment_label="dexamethasone",
        control_label="usual_care",
        block_sizes={block_id: 6 for block_id in block_ids},
        treated_counts={block_id: 3 for block_id in block_ids},
    )
    direct_blocks = (
        Block("block-1", n=6, m=3, y=0, x=0),
        Block("block-2", n=6, m=3, y=0, x=0),
        Block("block-3", n=6, m=3, y=3, x=2),
        Block("block-4", n=6, m=3, y=2, x=1),
        Block("block-5", n=6, m=3, y=3, x=2),
        Block("block-6", n=6, m=3, y=3, x=0),
        Block("block-7", n=6, m=3, y=3, x=1),
        Block("block-8", n=6, m=3, y=2, x=1),
    )

    csv_result = randomization_test(csv_blocks, alternative="decrease", alpha=0.05)
    direct_result = randomization_test(direct_blocks, alternative="decrease", alpha=0.05)

    assert csv_blocks == direct_blocks
    assert csv_result.distribution.assignment_counts == direct_result.distribution.assignment_counts
    assert csv_result.p_value == direct_result.p_value


def test_small_direct_enumeration_matches_distribution_and_p_value():
    from collections import Counter
    from fractions import Fraction
    from itertools import combinations, product

    blocks = (
        Block("small-a", n=3, m=1, y=2, x=1),
        Block("small-b", n=2, m=1, y=1, x=0),
    )
    assignments_by_block = []
    for block in blocks:
        success_positions = set(range(block.y))
        block_assignments = []
        for treated_tuple in combinations(range(block.n), block.m):
            treated = set(treated_tuple)
            block_assignments.append(len(success_positions & treated))
        assignments_by_block.append(block_assignments)

    enumerated = Counter(
        sum(block_totals)
        for block_totals in product(*assignments_by_block)
    )
    result = randomization_test(blocks, alternative="decrease")
    observed_total = sum(block.x for block in blocks)
    tail_count = sum(
        count
        for statistic, count in enumerated.items()
        if statistic <= observed_total
    )

    assert dict(result.distribution.assignment_counts) == dict(sorted(enumerated.items()))
    assert result.p_value == Fraction(tail_count, sum(enumerated.values()))
