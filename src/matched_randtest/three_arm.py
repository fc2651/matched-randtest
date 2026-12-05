"""Exact sharp-null tests for three-arm blocked experiments."""

from __future__ import annotations

from collections.abc import Hashable, Mapping, Sequence
from dataclasses import dataclass
from fractions import Fraction
from math import comb
from typing import Literal

from .core import _require_python_int, _validate_alpha


@dataclass(frozen=True)
class ThreeArmBlock:
    """Block sizes and observed binary success counts in arms A, B and C."""

    block_id: Hashable
    n: int
    m_a: int
    m_b: int
    m_c: int
    y: int
    x_a: int
    x_b: int
    x_c: int


@dataclass(frozen=True)
class ThreeArmGlobalResult:
    """Exact joint contrast distribution and global sharp-null test result."""

    observed_a: Fraction
    observed_b: Fraction
    observed_max: Fraction
    assignment_counts: Mapping[tuple[Fraction, Fraction], int]
    total_assignment_count: int
    tail_assignment_count: int
    p_value: Fraction
    alpha: float | Fraction
    significant: bool
    conclusion: str


@dataclass(frozen=True)
class ThreeArmPairwiseResult:
    """Conditional pairwise test; significance includes the global gate."""

    comparison: str
    alternative: str
    observed_difference: Fraction
    assignment_counts: Mapping[Fraction, int]
    total_assignment_count: int
    lower_tail_count: int
    upper_tail_count: int
    p_value: Fraction
    eligible: bool
    significant: bool
    conclusion: str


@dataclass(frozen=True)
class ThreeArmGatekeepingResult:
    """Global and pairwise results; A versus B is absent if its gate is closed."""

    global_result: ThreeArmGlobalResult
    a_vs_c: ThreeArmPairwiseResult
    b_vs_c: ThreeArmPairwiseResult
    a_vs_b: ThreeArmPairwiseResult | None


def validate_three_arm_blocks(
    blocks: Sequence[ThreeArmBlock],
) -> tuple[ThreeArmBlock, ...]:
    """Validate nonempty three-arm blocks, requiring all arms in every block."""

    if isinstance(blocks, (str, bytes)) or not isinstance(blocks, Sequence):
        raise TypeError("blocks must be a nonempty sequence of ThreeArmBlock records")
    if not blocks:
        raise ValueError("blocks must contain at least one ThreeArmBlock")

    seen: set[Hashable] = set()
    checked: list[ThreeArmBlock] = []
    for index, block in enumerate(blocks):
        if not isinstance(block, ThreeArmBlock):
            raise TypeError(f"blocks[{index}] must be a ThreeArmBlock record")
        for field in ("n", "m_a", "m_b", "m_c", "y", "x_a", "x_b", "x_c"):
            _require_python_int(f"blocks[{index}].{field}", getattr(block, field))
        try:
            hash(block.block_id)
        except TypeError as exc:
            raise TypeError(f"blocks[{index}].block_id must be hashable") from exc
        if block.block_id in seen:
            raise ValueError(f"duplicate block_id: {block.block_id!r}")
        seen.add(block.block_id)

        if any(m <= 0 for m in (block.m_a, block.m_b, block.m_c)):
            raise ValueError(f"blocks[{index}]: all three arm counts must be positive")
        if block.n != block.m_a + block.m_b + block.m_c:
            raise ValueError(f"blocks[{index}]: arm counts must sum to n")
        if not 0 <= block.y <= block.n:
            raise ValueError(f"blocks[{index}].y must satisfy 0 <= y <= n")
        for arm, x, m in (
            ("a", block.x_a, block.m_a),
            ("b", block.x_b, block.m_b),
            ("c", block.x_c, block.m_c),
        ):
            if not 0 <= x <= m:
                raise ValueError(f"blocks[{index}].x_{arm} must satisfy 0 <= x_{arm} <= m_{arm}")
        if block.x_a + block.x_b + block.x_c != block.y:
            raise ValueError(f"blocks[{index}]: arm successes must sum to y")
        checked.append(block)
    return tuple(checked)


def three_arm_global_test(
    blocks: Sequence[ThreeArmBlock],
    alpha: float | Fraction = 0.05,
) -> ThreeArmGlobalResult:
    """Test the global sharp null with the maximum weighted rate difference.

    Each block contributes n_i / sum(n_i) times its A-minus-C and B-minus-C
    success-rate differences. The exact p-value is the inclusive upper tail
    of the maximum of the two resulting contrasts.
    """

    alpha_threshold, alpha_value = _validate_alpha(alpha)
    checked = validate_three_arm_blocks(blocks)
    total_n = sum(block.n for block in checked)
    dp: dict[tuple[Fraction, Fraction], int] = {(Fraction(0), Fraction(0)): 1}
    observed_a = Fraction(0)
    observed_b = Fraction(0)
    total_assignments = 1

    for block in checked:
        weight = Fraction(block.n, total_n)
        observed_a += weight * (Fraction(block.x_a, block.m_a) - Fraction(block.x_c, block.m_c))
        observed_b += weight * (Fraction(block.x_b, block.m_b) - Fraction(block.x_c, block.m_c))
        block_counts: dict[tuple[Fraction, Fraction], int] = {}
        failures = block.n - block.y
        for x_a in range(block.m_a + 1):
            for x_b in range(block.m_b + 1):
                x_c = block.y - x_a - x_b
                if not 0 <= x_c <= block.m_c:
                    continue
                failure_a = block.m_a - x_a
                failure_b = block.m_b - x_b
                failure_c = block.m_c - x_c
                if not (
                    0 <= failure_a <= failures
                    and 0 <= failure_b <= failures - failure_a
                    and 0 <= failure_c <= failures - failure_a - failure_b
                ):
                    continue
                count = (
                    comb(block.y, x_a)
                    * comb(block.y - x_a, x_b)
                    * comb(failures, failure_a)
                    * comb(failures - failure_a, failure_b)
                )
                contrast = (
                    weight * (Fraction(x_a, block.m_a) - Fraction(x_c, block.m_c)),
                    weight * (Fraction(x_b, block.m_b) - Fraction(x_c, block.m_c)),
                )
                block_counts[contrast] = block_counts.get(contrast, 0) + count

        next_dp: dict[tuple[Fraction, Fraction], int] = {}
        for (total_a, total_b), prefix_count in dp.items():
            for (delta_a, delta_b), block_count in block_counts.items():
                key = (total_a + delta_a, total_b + delta_b)
                next_dp[key] = next_dp.get(key, 0) + prefix_count * block_count
        dp = next_dp
        total_assignments *= comb(block.n, block.m_a) * comb(block.n - block.m_a, block.m_b)

    if sum(dp.values()) != total_assignments:
        raise RuntimeError("internal error: joint DP counts do not match denominator")
    observed_max = max(observed_a, observed_b)
    tail_count = sum(count for (a, b), count in dp.items() if max(a, b) >= observed_max)
    p_value = Fraction(tail_count, total_assignments)
    significant = p_value <= alpha_threshold
    if significant:
        conclusion = f"Reject the global sharp null at alpha={alpha_value}."
    else:
        conclusion = (
            f"Do not reject the global sharp null at alpha={alpha_value}; "
            "this is not proof of no effect."
        )
    return ThreeArmGlobalResult(
        observed_a=observed_a,
        observed_b=observed_b,
        observed_max=observed_max,
        assignment_counts=dict(sorted(dp.items())),
        total_assignment_count=total_assignments,
        tail_assignment_count=tail_count,
        p_value=p_value,
        alpha=alpha_value,
        significant=significant,
        conclusion=conclusion,
    )


def _conditional_pairwise_test(
    blocks: tuple[ThreeArmBlock, ...],
    comparison: Literal["A vs C", "B vs C", "A vs B"],
    alpha_threshold: float | Fraction,
    alpha_value: float | Fraction,
    eligible: bool,
) -> ThreeArmPairwiseResult:
    total_n = sum(block.n for block in blocks)
    observed = Fraction(0)
    dp: dict[Fraction, int] = {Fraction(0): 1}
    total_assignments = 1

    for block in blocks:
        if comparison == "A vs C":
            first_m, second_m = block.m_a, block.m_c
            first_x, second_x = block.x_a, block.x_c
        elif comparison == "B vs C":
            first_m, second_m = block.m_b, block.m_c
            first_x, second_x = block.x_b, block.x_c
        else:
            first_m, second_m = block.m_a, block.m_b
            first_x, second_x = block.x_a, block.x_b

        pair_n = first_m + second_m
        pair_y = first_x + second_x
        weight = Fraction(block.n, total_n)
        observed += weight * (Fraction(first_x, first_m) - Fraction(second_x, second_m))
        minimum_x = max(0, first_m - (pair_n - pair_y))
        maximum_x = min(first_m, pair_y)
        next_dp: dict[Fraction, int] = {}
        for first_successes in range(minimum_x, maximum_x + 1):
            second_successes = pair_y - first_successes
            difference = weight * (
                Fraction(first_successes, first_m)
                - Fraction(second_successes, second_m)
            )
            count = (
                comb(pair_y, first_successes)
                * comb(pair_n - pair_y, first_m - first_successes)
            )
            for prefix, prefix_count in dp.items():
                key = prefix + difference
                next_dp[key] = next_dp.get(key, 0) + prefix_count * count
        dp = next_dp
        total_assignments *= comb(pair_n, first_m)

    if sum(dp.values()) != total_assignments:
        raise RuntimeError("internal error: pairwise DP counts do not match denominator")
    lower = sum(count for value, count in dp.items() if value <= observed)
    upper = sum(count for value, count in dp.items() if value >= observed)
    if comparison == "A vs B":
        alternative = "two-sided"
        p_value = min(Fraction(1), 2 * Fraction(min(lower, upper), total_assignments))
    else:
        alternative = "increase"
        p_value = Fraction(upper, total_assignments)
    significant = eligible and p_value <= alpha_threshold
    if not eligible:
        conclusion = "Global gate not passed; no confirmatory rejection."
    elif significant:
        conclusion = f"Reject the {comparison} sharp null at alpha={alpha_value}."
    else:
        conclusion = (
            f"Do not reject the {comparison} sharp null at alpha={alpha_value}; "
            "this is not proof of no effect."
        )
    return ThreeArmPairwiseResult(
        comparison=comparison,
        alternative=alternative,
        observed_difference=observed,
        assignment_counts=dict(sorted(dp.items())),
        total_assignment_count=total_assignments,
        lower_tail_count=lower,
        upper_tail_count=upper,
        p_value=p_value,
        eligible=eligible,
        significant=significant,
        conclusion=conclusion,
    )


def three_arm_gatekeeping_test(
    blocks: Sequence[ThreeArmBlock],
    alpha: float | Fraction = 0.05,
) -> ThreeArmGatekeepingResult:
    """Run global-gated A/C and B/C tests, followed by A/B if both reject.

    Pairwise p-values are conditional on assignments to the excluded arm.
    A/B uses twice the smaller inclusive one-sided tail, capped at one.
    """

    alpha_threshold, alpha_value = _validate_alpha(alpha)
    checked = validate_three_arm_blocks(blocks)
    global_result = three_arm_global_test(checked, alpha)
    a_vs_c = _conditional_pairwise_test(
        checked, "A vs C", alpha_threshold, alpha_value, global_result.significant
    )
    b_vs_c = _conditional_pairwise_test(
        checked, "B vs C", alpha_threshold, alpha_value, global_result.significant
    )
    a_vs_b = None
    if global_result.significant and a_vs_c.significant and b_vs_c.significant:
        a_vs_b = _conditional_pairwise_test(
            checked, "A vs B", alpha_threshold, alpha_value, True
        )
    return ThreeArmGatekeepingResult(global_result, a_vs_c, b_vs_c, a_vs_b)
