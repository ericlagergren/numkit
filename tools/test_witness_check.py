"""Witness producer and checker contract tests for issue #1273.

Runs the producer example with emission on and off, checks the printed
decisions are identical, verifies the standalone checker accepts the
emitted records and that it rejects every mutation of them.
"""
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PRODUCER = [
    "cargo",
    "run",
    "--locked",
    "--features",
    "alloc",
    "--example",
    "witness",
]

sys.path.insert(0, str(ROOT / "tools"))
import witness_check  # noqa: E402


def produce(env=None):
    environment = {
        key: value for key, value in os.environ.items() if key != "NUMKIT_WITNESS"
    }
    if env is not None:
        environment.update(env)
    result = subprocess.run(
        PRODUCER, cwd=ROOT, env=environment, check=True, capture_output=True, text=True
    )
    return result.stdout


def records(output):
    begin = output.index("witness-begin\n") + len("witness-begin\n")
    end = output.index("witness-end")
    blocks = output[begin:end].split("\n\n")
    parsed = []
    for block in blocks:
        if not block.strip():
            continue
        parsed.append(dict(line.split(" ", 1) for line in block.splitlines()))
    return parsed


def serialize(parsed):
    return "\n\n".join(
        "\n".join(f"{key} {value}" for key, value in record.items()) for record in parsed
    )


EXPECTED = (
    ("100*exp(1/20)", "2", "half-even", "10513"),
    ("sqrt(2)*sqrt(2)*249/400", "2", "half-even", "124"),
    ("sqrt(2)*sqrt(2)*249/400", "2", "half-up", "125"),
)


def verify(text, *expectations):
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "witness.txt"
        path.write_text(text, encoding="utf-8")
        command = [sys.executable, "-B", str(ROOT / "tools/witness_check.py")]
        for fields in expectations:
            command.extend(("--expect", *fields))
        return subprocess.run([*command, str(path)], capture_output=True, text=True)


class Producer(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.off = produce()
        cls.on = produce({"NUMKIT_WITNESS": "1"})
        cls.emitted = records(cls.on)

    def test_decisions_are_independent_of_emission(self):
        before, marker, rest = self.on.partition("witness-begin\n")
        self.assertTrue(marker)
        _, marker, after = rest.partition("witness-end\n")
        self.assertTrue(marker)
        self.assertEqual(self.off, before + after)

    def test_emits_two_positive_fixtures_and_the_coarse_enclosure(self):
        expressions = [record["expression"] for record in self.emitted]
        self.assertEqual(expressions.count("100*exp(1/20)"), 2)
        self.assertEqual(expressions.count("sqrt(2)*sqrt(2)*249/400"), 2)
        statuses = [record["status"] for record in self.emitted]
        self.assertEqual(statuses.count("decided"), 3)
        self.assertEqual(statuses.count("undecided"), 1)

    def test_checker_accepts_every_emitted_record(self):
        checked = verify(self.on, *EXPECTED)
        self.assertEqual(checked.returncode, 0, checked.stderr)

    def test_undecided_record_cannot_satisfy_an_expected_decision(self):
        undecided = self.emitted[1]
        self.assertIsNone(witness_check.check_record(undecided))
        checked = verify(serialize([undecided]), EXPECTED[0])
        self.assertEqual(checked.returncode, 1)
        self.assertIn("missing", checked.stderr)

    def test_expected_statement_can_reject_another_valid_decision(self):
        record = dict(self.emitted[2], expression="sqrt(1)*sqrt(1)*249/200")
        self.assertEqual(witness_check.check_record(record)[-1], 124)
        checked = verify(serialize([record]), EXPECTED[1])
        self.assertEqual(checked.returncode, 1)
        self.assertIn("expected decisions differ", checked.stderr)

    def test_expected_statement_binds_scale_mode_and_coefficient(self):
        for wrong in (
            ("100*exp(1/20)", "3", "half-even", "10513"),
            ("100*exp(1/20)", "2", "half-up", "10513"),
            ("100*exp(1/20)", "2", "half-even", "10512"),
        ):
            with self.subTest(wrong=wrong):
                checked = verify(self.on, wrong, *EXPECTED[1:])
                self.assertEqual(checked.returncode, 1)
                self.assertIn("expected decisions differ", checked.stderr)


class Mutations(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.emitted = records(produce({"NUMKIT_WITNESS": "1"}))

    def mutate(self, index, changes=None, drop=()):
        record = dict(self.emitted[index])
        for key in drop:
            del record[key]
        if changes is not None:
            record.update(changes)
        return [record]

    def reject(self, parsed, reason=None):
        for number, record in witness_check.parse_records(serialize(parsed)):
            with self.assertRaises(witness_check.Reject) as caught:
                witness_check.check_record(record)
            if reason is not None:
                self.assertIn(reason, str(caught.exception))

    def accept(self, parsed):
        for number, record in witness_check.parse_records(serialize(parsed)):
            witness_check.check_record(record)

    def test_inward_endpoint_excluding_the_proven_interval(self):
        record = self.emitted[0]
        partial = witness_check.parse_fraction(record["partial-sum"])
        tail = witness_check.parse_fraction(record["tail"])
        low = witness_check.sub(partial, tail)
        inward = witness_check.add(low, partial)
        self.reject(self.mutate(0, {"lower": f"{inward[0]}/{inward[1]}"}))

    def test_understated_tail(self):
        self.reject(self.mutate(0, {"tail": "1/100000000000000000000"}), "tail")

    def test_substituted_series_expression(self):
        self.reject(self.mutate(0, {"expression": "200*exp(1/20)"}), "expression")

    def test_substituted_radical_expression(self):
        self.reject(self.mutate(2, {"expression": "sqrt(2)*sqrt(2)*249/401"}), "value")

    def test_invalid_radical_step(self):
        self.reject(
            self.mutate(2, {"expression": "sqrt(2)*sqrt(3)*249/400"}), "radicand"
        )

    def test_wrong_tie_direction(self):
        self.reject(self.mutate(2, {"result": "125"}), "round")

    def test_mismatched_mode(self):
        self.reject(self.mutate(2, {"mode": "half-down"}), "mode")

    def test_mismatched_scale(self):
        self.reject(self.mutate(2, {"scale": "3"}), "round")
        self.reject(self.mutate(0, {"scale": "3"}), "round")

    def test_altered_result(self):
        self.reject(self.mutate(0, {"result": "10512"}), "round")

    def test_coarse_enclosure_claiming_decided(self):
        self.reject(self.mutate(1, {"status": "decided", "result": "10513"}), "keys")
        record = dict(self.emitted[1])
        record.update(status="decided", result="10513")
        record.update(
            {
                "taylor-order": self.emitted[0]["taylor-order"],
                "partial-sum": self.emitted[0]["partial-sum"],
                "tail": self.emitted[0]["tail"],
            }
        )
        self.reject([record])

    def test_decidable_enclosure_claiming_undecided(self):
        record = dict(self.emitted[0])
        del record["result"]
        del record["taylor-order"]
        del record["partial-sum"]
        del record["tail"]
        record["status"] = "undecided"
        self.reject([record], "decides the rounding")

    def test_closed_midpoint_is_decided_in_the_correct_mode(self):
        record = dict(self.emitted[1], lower="105125/1000", upper="10513/100")
        self.assertIsNone(witness_check.check_record(record))
        self.reject([dict(record, mode="half-up")], "decides the rounding")

    def test_empty_input_and_ambiguous_marker_blocks_are_rejected(self):
        for text in (
            "",
            "witness-begin\nwitness-end\n",
            "witness-end\nwitness-begin\n",
            "witness-begin\nwitness-begin\nwitness-end\n",
        ):
            with self.subTest(text=text):
                checked = verify(text)
                self.assertEqual(checked.returncode, 1)
                self.assertIn("rejected", checked.stderr)

    def test_malformed_integer_has_a_clean_rejection(self):
        for value in ("²", "++124"):
            with self.subTest(value=value):
                checked = verify(serialize(self.mutate(2, {"result": value})))
                self.assertEqual(checked.returncode, 1)
                self.assertIn("not a nonnegative integer", checked.stderr)

    def test_unsupported_version(self):
        self.reject(self.mutate(0, {"version": "2"}), "version")

    def test_malformed_fraction(self):
        self.reject(self.mutate(0, {"partial-sum": "5/0"}), "denominator")
        self.reject(self.mutate(0, {"tail": "-1/3"}), "nonnegative")

    def test_missing_evidence(self):
        self.reject(self.mutate(0, drop=["tail"]), "keys")

    def test_half_up_radical_tie_is_accepted(self):
        self.accept(self.emitted)

    def test_half_up_accepts_a_lower_endpoint_on_the_midpoint(self):
        # For half-up every value at or above the midpoint rounds up, so
        # an endpoint exactly on the midpoint is a valid witness.
        self.accept(self.mutate(0, {"mode": "half-up", "lower": "105125/1000"}))
        self.reject(self.mutate(0, {"lower": "105125/1000"}))

    def test_truncated_marker_block_is_rejected(self):
        text = serialize(self.emitted) + "\nwitness-begin\nversion 1\n"
        with self.assertRaises(witness_check.Reject):
            for _, record in witness_check.parse_records(
                witness_check.extract_records(text)
            ):
                witness_check.check_record(record)


if __name__ == "__main__":
    unittest.main()
