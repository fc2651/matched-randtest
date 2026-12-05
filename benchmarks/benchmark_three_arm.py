"""Reproducible runtime and memory benchmark for the three-arm joint DP."""

import platform
import sys
import tracemalloc
from statistics import median
from time import perf_counter

from matched_randtest import ThreeArmBlock, three_arm_global_test


REPEATS = 5


def block_with_distributed_successes(
    block_id: str,
    counts: tuple[int, int, int],
    successes: int,
) -> ThreeArmBlock:
    assigned_successes = [0, 0, 0]
    for offset in range(successes):
        for step in range(3):
            arm = (offset + step) % 3
            if assigned_successes[arm] < counts[arm]:
                assigned_successes[arm] += 1
                break

    n = sum(counts)
    return ThreeArmBlock(
        block_id,
        n,
        *counts,
        successes,
        *assigned_successes,
    )


def balanced_design(block_count: int) -> list[ThreeArmBlock]:
    return [
        block_with_distributed_successes(
            f"block-{index + 1}",
            (3, 3, 3),
            1 + (index * 3) % 8,
        )
        for index in range(block_count)
    ]


def variable_ratio_design(block_count: int) -> list[ThreeArmBlock]:
    allocation_patterns = ((3, 3, 3), (2, 3, 4), (4, 2, 3), (3, 4, 2))
    blocks = []
    for index in range(block_count):
        counts = allocation_patterns[index % len(allocation_patterns)]
        n = sum(counts)
        successes = 1 + (index * 3) % (n - 1)
        blocks.append(
            block_with_distributed_successes(
                f"block-{index + 1}", counts, successes
            )
        )
    return blocks


def run(name: str, blocks: list[ThreeArmBlock]) -> None:
    runtimes = []
    result = None
    for _ in range(REPEATS):
        start = perf_counter()
        result = three_arm_global_test(blocks)
        runtimes.append(perf_counter() - start)

    tracemalloc.start()
    result = three_arm_global_test(blocks)
    _, peak_bytes = tracemalloc.get_traced_memory()
    tracemalloc.stop()

    print(
        f"{name}: blocks={len(blocks)} "
        f"joint_support={len(result.assignment_counts)} "
        f"denominator_digits={len(str(result.total_assignment_count))} "
        f"median_runtime_seconds={median(runtimes):.6f} "
        f"peak_traced_memory_mib={peak_bytes / (1024 * 1024):.2f} "
        f"repeats={REPEATS}"
    )


print(f"python={sys.version.split()[0]}")
print(f"platform={platform.platform()}")

run("worked-example-sized", balanced_design(8))
run("balanced-20", balanced_design(20))
run("balanced-40", balanced_design(40))
run("variable-ratios-8", variable_ratio_design(8))
