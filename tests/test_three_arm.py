from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb

import pytest

from matched_randtest import (
    ThreeArmBlock,
    load_three_arm_blocks_from_csv,
    three_arm_gatekeeping_test,
    three_arm_global_test,
    validate_three_arm_blocks,
)


def enumerate_joint_distribution(blocks):
    total_n = sum(block.n for block in blocks)
    block_allocations = []
    for block in blocks:
        participants = set(range(block.n))
        successes = set(range(block.y))
        contrasts = []
        for arm_a in combinations(range(block.n), block.m_a):
            remaining = participants - set(arm_a)
            for arm_b in combinations(sorted(remaining), block.m_b):
                arm_c = remaining - set(arm_b)
                x_a = len(successes.intersection(arm_a))
                x_b = len(successes.intersection(arm_b))
                x_c = len(successes.intersection(arm_c))
                weight = Fraction(block.n, total_n)
                contrasts.append((
                    weight * (Fraction(x_a, block.m_a) - Fraction(x_c, block.m_c)),
                    weight * (Fraction(x_b, block.m_b) - Fraction(x_c, block.m_c)),
                ))
        block_allocations.append(contrasts)
    return Counter(
        (sum((a for a, _ in allocation), Fraction(0)),
         sum((b for _, b in allocation), Fraction(0)))
        for allocation in product(*block_allocations)
    )


@pytest.mark.parametrize(
    "blocks",
    [
        (ThreeArmBlock("a", 3, 1, 1, 1, 1, 1, 0, 0),),
        (
            ThreeArmBlock("a", 4, 2, 1, 1, 2, 1, 1, 0),
            ThreeArmBlock("b", 5, 1, 1, 3, 2, 0, 1, 1),
        ),
        (
            ThreeArmBlock("none", 3, 1, 1, 1, 0, 0, 0, 0),
            ThreeArmBlock("all", 4, 1, 2, 1, 4, 1, 2, 1),
        ),
    ],
)
def test_joint_distribution_and_tail_match_direct_enumeration(blocks):
    result = three_arm_global_test(blocks)
    enumerated = enumerate_joint_distribution(blocks)
    n_total = sum(block.n for block in blocks)
    observed_a = sum(
        (Fraction(b.n, n_total) * (Fraction(b.x_a, b.m_a) - Fraction(b.x_c, b.m_c))
         for b in blocks),
        Fraction(0),
    )
    observed_b = sum(
        (Fraction(b.n, n_total) * (Fraction(b.x_b, b.m_b) - Fraction(b.x_c, b.m_c))
         for b in blocks),
        Fraction(0),
    )
    observed_max = max(observed_a, observed_b)
    tail = sum(count for (a, b), count in enumerated.items() if max(a, b) >= observed_max)
    denominator = 1
    for block in blocks:
        denominator *= comb(block.n, block.m_a) * comb(block.n - block.m_a, block.m_b)

    assert dict(result.assignment_counts) == dict(enumerated)
    assert result.observed_a == observed_a
    assert result.observed_b == observed_b
    assert result.observed_max == observed_max
    assert result.total_assignment_count == sum(enumerated.values()) == denominator
    assert result.tail_assignment_count == tail
    assert result.p_value == Fraction(tail, denominator)


def test_inclusive_ties_and_exact_alpha_boundary():
    block = ThreeArmBlock("a", 3, 1, 1, 1, 1, 1, 0, 0)
    result = three_arm_global_test([block], alpha=Fraction(2, 3))
    assert result.observed_max == 1
    assert result.tail_assignment_count == 4
    assert result.total_assignment_count == 6
    assert result.p_value == Fraction(2, 3)
    assert result.significant is True
    assert "Reject" in result.conclusion

    below = three_arm_global_test([block], alpha=Fraction(2, 3) - Fraction(1, 10**18))
    assert below.p_value == result.p_value
    assert below.significant is False
    assert "not proof of no effect" in below.conclusion


def test_decimal_alpha_boundary_uses_exact_p_value():
    block = ThreeArmBlock("a", 10, 3, 6, 1, 1, 1, 0, 0)
    result = three_arm_global_test([block], alpha=0.3)
    assert result.p_value == Fraction(3, 10)
    assert result.significant is True
    assert three_arm_global_test([block], alpha=0.29999999999999993).significant is False


def test_observed_contrasts_weight_unequal_blocks_by_block_size():
    result = three_arm_global_test([
        ThreeArmBlock("a", 4, 2, 1, 1, 2, 1, 1, 0),
        ThreeArmBlock("b", 5, 1, 1, 3, 2, 0, 1, 1),
    ])
    assert result.observed_a == Fraction(1, 27)
    assert result.observed_b == Fraction(22, 27)
    assert result.observed_max == Fraction(22, 27)


@pytest.mark.parametrize(
    "block",
    [
        ThreeArmBlock("a", 3, 0, 1, 2, 1, 0, 1, 0),
        ThreeArmBlock("a", 3, 1, 1, 2, 1, 1, 0, 0),
        ThreeArmBlock("a", 3, 1, 1, 1, 4, 1, 1, 1),
        ThreeArmBlock("a", 3, 1, 1, 1, 1, 2, 0, 0),
        ThreeArmBlock("a", 3, 1, 1, 1, 2, 1, 0, 0),
        ThreeArmBlock("a", 3, 1, 1, 1, 1, -1, 1, 1),
    ],
)
def test_rejects_invalid_three_arm_designs(block):
    with pytest.raises(ValueError):
        validate_three_arm_blocks([block])


def test_rejects_malformed_blocks_and_non_integer_counts():
    with pytest.raises(ValueError, match="at least one"):
        validate_three_arm_blocks([])
    with pytest.raises(TypeError, match="ThreeArmBlock"):
        validate_three_arm_blocks([object()])
    with pytest.raises(TypeError, match="Python int"):
        validate_three_arm_blocks([ThreeArmBlock("a", 3, 1, 1, 1, 1, True, 0, 0)])
    with pytest.raises(TypeError, match="hashable"):
        validate_three_arm_blocks([ThreeArmBlock([], 3, 1, 1, 1, 1, 1, 0, 0)])
    block = ThreeArmBlock("a", 3, 1, 1, 1, 1, 1, 0, 0)
    with pytest.raises(ValueError, match="duplicate"):
        validate_three_arm_blocks([block, block])


@pytest.mark.parametrize("alpha", [0, 1, -1, float("nan"), float("inf")])
def test_rejects_invalid_alpha(alpha):
    with pytest.raises(ValueError, match="alpha"):
        three_arm_global_test([ThreeArmBlock("a", 3, 1, 1, 1, 1, 1, 0, 0)], alpha)


def test_rejects_non_numeric_alpha():
    with pytest.raises(TypeError, match="alpha"):
        three_arm_global_test([ThreeArmBlock("a", 3, 1, 1, 1, 1, 1, 0, 0)], True)


def enumerate_pairwise_distribution(blocks, comparison):
    """Directly reassign labeled participants, keeping the excluded arm fixed."""
    total_n = sum(block.n for block in blocks)
    all_block_values = []
    for block in blocks:
        observed_arms = {
            "A": [1] * block.x_a + [0] * (block.m_a - block.x_a),
            "B": [1] * block.x_b + [0] * (block.m_b - block.x_b),
            "C": [1] * block.x_c + [0] * (block.m_c - block.x_c),
        }
        first, second = comparison
        outcomes = observed_arms[first] + observed_arms[second]
        first_m = len(observed_arms[first])
        second_m = len(observed_arms[second])
        values = []
        for selected in combinations(range(len(outcomes)), first_m):
            x_first = sum(outcomes[i] for i in selected)
            x_second = sum(outcomes) - x_first
            values.append(
                Fraction(block.n, total_n)
                * (Fraction(x_first, first_m) - Fraction(x_second, second_m))
            )
        all_block_values.append(values)
    return Counter(
        sum(allocation, Fraction(0))
        for allocation in product(*all_block_values)
    )


def test_conditional_pairwise_distributions_match_labeled_enumeration():
    blocks = [
        ThreeArmBlock("a", 5, 2, 1, 2, 3, 2, 1, 0),
        ThreeArmBlock("b", 6, 2, 3, 1, 4, 2, 2, 0),
    ]
    result = three_arm_gatekeeping_test(blocks, alpha=Fraction(9, 10))
    assert result.global_result.significant
    assert result.a_vs_c.significant and result.b_vs_c.significant
    assert result.a_vs_b is not None
    for comparison, pair in (
        (("A", "C"), result.a_vs_c),
        (("B", "C"), result.b_vs_c),
        (("A", "B"), result.a_vs_b),
    ):
        enumerated = enumerate_pairwise_distribution(blocks, comparison)
        total = sum(enumerated.values())
        lower = sum(n for value, n in enumerated.items() if value <= pair.observed_difference)
        upper = sum(n for value, n in enumerated.items() if value >= pair.observed_difference)
        expected_p = (
            min(Fraction(1), Fraction(2 * min(lower, upper), total))
            if comparison == ("A", "B")
            else Fraction(upper, total)
        )
        assert pair.assignment_counts == enumerated
        assert pair.total_assignment_count == total
        assert pair.lower_tail_count == lower
        assert pair.upper_tail_count == upper
        assert pair.p_value == expected_p


def test_global_gate_blocks_pairwise_rejections_even_when_local_p_passes():
    block = ThreeArmBlock("a", 6, 2, 2, 2, 1, 1, 0, 0)
    result = three_arm_gatekeeping_test([block], alpha=Fraction(1, 2))
    assert result.global_result.p_value == Fraction(2, 3)
    assert not result.global_result.significant
    assert result.a_vs_c.p_value == Fraction(1, 2)
    assert not result.a_vs_c.eligible
    assert not result.a_vs_c.significant
    assert result.a_vs_b is None


@pytest.mark.parametrize(
    ("first", "second", "comparison"),
    [
        (
            ThreeArmBlock("a", 5, 2, 1, 2, 1, 1, 0, 0),
            ThreeArmBlock("a", 5, 2, 1, 2, 2, 1, 1, 0),
            "a_vs_c",
        ),
        (
            ThreeArmBlock("a", 5, 2, 1, 2, 1, 0, 1, 0),
            ThreeArmBlock("a", 5, 2, 1, 2, 2, 1, 1, 0),
            "b_vs_c",
        ),
    ],
)
def test_conditional_pairwise_ignores_outcomes_in_excluded_arm(first, second, comparison):
    pair1 = getattr(three_arm_gatekeeping_test([first]), comparison)
    pair2 = getattr(three_arm_gatekeeping_test([second]), comparison)
    assert pair1.assignment_counts == pair2.assignment_counts
    assert pair1.p_value == pair2.p_value


def test_ab_gate_stays_closed_if_only_one_comparison_passes():
    block = ThreeArmBlock("a", 6, 2, 2, 2, 2, 2, 0, 0)
    result = three_arm_gatekeeping_test([block], alpha=Fraction(1, 2))
    assert result.global_result.significant
    assert result.a_vs_c.significant
    assert not result.b_vs_c.significant
    assert result.a_vs_b is None


def test_ab_two_sided_p_value_and_inclusive_gate_boundary():
    block = ThreeArmBlock("a", 9, 3, 3, 3, 4, 3, 1, 0)
    result = three_arm_gatekeeping_test([block], alpha=Fraction(1, 2))
    assert result.global_result.significant
    assert result.a_vs_c.p_value == Fraction(1, 20)
    assert result.b_vs_c.p_value == Fraction(1, 2)
    assert result.b_vs_c.significant
    assert result.a_vs_b is not None
    assert result.a_vs_b.lower_tail_count == 20
    assert result.a_vs_b.upper_tail_count == 4
    assert result.a_vs_b.total_assignment_count == 20
    assert result.a_vs_b.p_value == Fraction(2, 5)
    assert result.a_vs_b.significant


def test_ab_decision_includes_p_value_equal_to_alpha():
    block = ThreeArmBlock("a", 6, 1, 4, 1, 2, 1, 1, 0)
    result = three_arm_gatekeeping_test([block], alpha=0.8)
    assert result.a_vs_b is not None
    assert result.a_vs_b.p_value == Fraction(4, 5)
    assert result.a_vs_b.significant


def test_a_vs_c_decision_includes_p_value_equal_to_alpha():
    block = ThreeArmBlock("a", 6, 1, 4, 1, 2, 1, 1, 0)
    result = three_arm_gatekeeping_test([block], alpha=Fraction(1, 2))
    assert result.global_result.significant
    assert result.a_vs_c.p_value == Fraction(1, 2)
    assert result.a_vs_c.significant


def test_csv_workflow_matches_blocks_and_direct_enumeration(tmp_path):
    path = tmp_path / "trial.csv"
    path.write_text(
        "id,block,arm,outcome\n"
        "1,a,A,1\n2,a,A,1\n3,a,B,1\n4,a,C,0\n5,a,C,0\n"
        "6,b,A,1\n7,b,A,1\n8,b,B,1\n9,b,B,1\n10,b,B,0\n11,b,C,0\n",
        encoding="utf-8",
    )
    blocks = load_three_arm_blocks_from_csv(
        path, id_column="id", block_column="block", arm_column="arm",
        outcome_column="outcome", a_label="A", b_label="B", c_label="C",
        block_sizes={"a": 5, "b": 6}, arm_counts={"a": (2, 1, 2), "b": (2, 3, 1)},
    )
    expected = (
        ThreeArmBlock("a", 5, 2, 1, 2, 3, 2, 1, 0),
        ThreeArmBlock("b", 6, 2, 3, 1, 4, 2, 2, 0),
    )
    assert blocks == expected
    result = three_arm_gatekeeping_test(blocks, alpha=Fraction(9, 10))
    assert result == three_arm_gatekeeping_test(expected, alpha=Fraction(9, 10))
    joint = enumerate_joint_distribution(expected)
    global_result = result.global_result
    assert global_result.assignment_counts == joint
    assert global_result.p_value == Fraction(
        sum(n for (a, b), n in joint.items() if max(a, b) >= global_result.observed_max),
        sum(joint.values()),
    )
    assert result.a_vs_b is not None
    for comparison, pair in (
        (("A", "C"), result.a_vs_c), (("B", "C"), result.b_vs_c),
        (("A", "B"), result.a_vs_b),
    ):
        distribution = enumerate_pairwise_distribution(expected, comparison)
        lower = sum(n for value, n in distribution.items() if value <= pair.observed_difference)
        upper = sum(n for value, n in distribution.items() if value >= pair.observed_difference)
        p_value = (
            min(Fraction(1), Fraction(2 * min(lower, upper), sum(distribution.values())))
            if comparison == ("A", "B") else Fraction(upper, sum(distribution.values()))
        )
        assert pair.assignment_counts == distribution
        assert pair.p_value == p_value


@pytest.mark.parametrize(
    ("potential_a", "potential_b", "potential_c", "arm_counts", "true_nulls"),
    [
        (
            (0, 1, 0, 1, 0), (0, 1, 0, 1, 0), (0, 1, 0, 1, 0),
            (2, 1, 2), ("A", "B", "AB"),
        ),
        (
            (0, 1, 0, 1, 0), (1, 1, 0, 1, 0), (0, 1, 0, 1, 0),
            (2, 1, 2), ("A",),
        ),
        (
            (1, 1, 0, 1, 0), (0, 1, 0, 1, 0), (0, 1, 0, 1, 0),
            (2, 1, 2), ("B",),
        ),
        (
            (1, 1, 1, 1, 0, 0, 0, 0, 0), (1, 1, 1, 1, 0, 0, 0, 0, 0),
            (0, 0, 0, 0, 0, 0, 0, 0, 0), (3, 3, 3), ("AB",),
        ),
    ],
)
def test_gatekeeping_fwer_by_complete_assignment_enumeration(
    potential_a, potential_b, potential_c, arm_counts, true_nulls
):
    alpha = Fraction(1, 2)
    n = len(potential_a)
    m_a, m_b, m_c = arm_counts
    total = 0
    false_rejections = 0
    for arm_a in combinations(range(n), m_a):
        remaining = set(range(n)) - set(arm_a)
        for arm_b in combinations(sorted(remaining), m_b):
            arm_c = remaining - set(arm_b)
            x_a = sum(potential_a[i] for i in arm_a)
            x_b = sum(potential_b[i] for i in arm_b)
            x_c = sum(potential_c[i] for i in arm_c)
            block = ThreeArmBlock("a", n, m_a, m_b, m_c, x_a + x_b + x_c, x_a, x_b, x_c)
            result = three_arm_gatekeeping_test([block], alpha=alpha)
            decisions = {
                "A": result.a_vs_c.significant,
                "B": result.b_vs_c.significant,
                "AB": result.a_vs_b is not None and result.a_vs_b.significant,
            }
            false_rejections += any(decisions[name] for name in true_nulls)
            total += 1
    assert total == comb(n, m_a) * comb(n - m_a, m_b)
    assert false_rejections > 0
    assert Fraction(false_rejections, total) <= alpha
