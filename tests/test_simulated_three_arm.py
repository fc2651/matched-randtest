import csv
import runpy
from collections import Counter, defaultdict
from pathlib import Path


EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


def test_three_arm_simulation_reproduces_csv_and_design(tmp_path):
    generator = runpy.run_path(str(EXAMPLES / "generate_simulated_three_arm.py"))
    first = tmp_path / "first.csv"
    second = tmp_path / "second.csv"
    generator["generate"](first)
    generator["generate"](second)
    assert first.read_bytes() == second.read_bytes()
    assert first.read_text(encoding="utf-8") == (
        EXAMPLES / "simulated_three_arm.csv"
    ).read_text(encoding="utf-8")

    with first.open(newline="", encoding="utf-8") as csv_file:
        reader = csv.DictReader(csv_file)
        assert reader.fieldnames == ["participant_id", "block_id", "arm", "no_diabetes_3y"]
        rows = list(reader)

    assert len(rows) == 72
    assert len({row["participant_id"] for row in rows}) == len(rows)
    assert {row["no_diabetes_3y"] for row in rows} <= {"0", "1"}
    by_block = defaultdict(Counter)
    for row in rows:
        by_block[row["block_id"]][row["arm"]] += 1
    assert set(by_block) == {f"block-{index}" for index in range(1, 9)}
    for arm_counts in by_block.values():
        assert arm_counts == {"lifestyle": 3, "metformin": 3, "placebo": 3}


def test_simulated_three_arm_workflow_reports_alpha_dependent_decisions(capsys):
    example = runpy.run_path(str(EXAMPLES / "simulated_three_arm.py"))
    example["main"](0.05)
    stricter = capsys.readouterr().out
    example["main"](0.3)
    relaxed = capsys.readouterr().out

    def p_value_lines(output):
        return [line.split(";")[0] for line in output.splitlines() if "p-value:" in line]

    assert p_value_lines(stricter) == p_value_lines(relaxed)
    assert "Global decision: Do not reject" in stricter
    assert "not proof of no effect" in stricter
    assert "Global decision: Reject" in relaxed
    assert "A vs B: not tested (gate closed)" in stricter
    assert "A vs B: not tested (gate closed)" in relaxed
