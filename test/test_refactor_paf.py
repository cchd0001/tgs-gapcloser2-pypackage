#!/usr/bin/env python3
"""Run with: python -B test/test_refactor_paf.py -v

Use TGSPAF_BIN to point at a built tgspaf in a non-default location.
The PAF cases are synthetic; full example-run commands are in the comparator.
"""

import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


HERE = Path(__file__).resolve().parent


def discover_tgspaf():
    override = os.environ.get("TGSPAF_BIN")
    if override:
        binary = Path(override).resolve()
        if not binary.is_file():
            raise FileNotFoundError(f"TGSPAF_BIN does not name a file: {binary}")
        return binary
    default = HERE.parent / "tgsgapcloserbin" / "tgspaf"
    for binary in (default, default.with_suffix(".exe")):
        if binary.is_file():
            return binary
    raise unittest.SkipTest(f"build {default} (or set TGSPAF_BIN) to test the C++ CLI")


class TestPafPrepare(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.binary = discover_tgspaf()

    def prepare(self, raw):
        return subprocess.run(
            [str(self.binary), "prepare"],
            input=raw,
            capture_output=True,
            timeout=15,
        )

    def assert_prepared(self, raw, expected):
        result = self.prepare(raw)
        self.assertEqual(result.returncode, 0, result.stderr)
        actual = result.stdout.replace(b"\r\n", b"\n") if os.name == "nt" else result.stdout
        self.assertEqual(actual, expected)

    def test_swap_head_and_tail_keep_strand_tags_and_order(self):
        self.assert_prepared(
            b"read-head\t1000000\t450000\t450090\t+\tcontig-head\t300000\t99999\t100089\t88\t90\t60\tNM:i:2\tcs:Z::88*ag*ct\n"
            b"read-tail\t1000000\t500000\t500010\t-\tcontig-tail\t300000\t200001\t200011\t9\t10\t40\tcg:Z:3M1I6M\ttp:A:P\n",
            b"contig-head\t300000\t99999\t100089\t+\tread-head\t1000000\t450000\t450090\t88\t90\t60\tNM:i:2\tcs:Z::88*ag*ct\n"
            b"contig-tail\t300000\t200001\t200011\t-\tread-tail\t1000000\t500000\t500010\t9\t10\t40\tcg:Z:3M1I6M\ttp:A:P\n",
        )

    def test_filter_uses_swapped_start_strictly_and_not_end_or_read_start(self):
        self.assert_prepared(
            # Left equality: start == 100000. The read's own start would pass.
            b"left-edge\t1000\t5\t15\t+\tc1\t300000\t100000\t100010\t10\t10\t60\n"
            # Right equality: target length - target start == 100000; using end would pass.
            b"right-edge\t1000\t5\t15\t-\tc2\t300000\t200000\t200010\t10\t10\t60\n"
            # Interior start with end near tail is still rejected.
            b"end-only\t200000\t0\t100000\t+\tc3\t300000\t150000\t250000\t100000\t100000\t60\n",
            b"",
        )

    def test_accepts_final_record_without_newline(self):
        self.assert_prepared(
            b"last\t1000\t5\t15\t+\tcontig\t200000\t0\t10\t10\t10\t60",
            b"contig\t200000\t0\t10\t+\tlast\t1000\t5\t15\t10\t10\t60\n",
        )

    def test_empty_stream(self):
        self.assert_prepared(b"", b"")

    def test_new_minimap2_no_hit_and_read_comments(self):
        self.assert_prepared(
            b"unaligned\t100\t0\t0\t*\t*\t0\t0\t0\t0\t0\t0\trl:i:0\n"
            b"read\t100\t0\t10\t+\t1\t200\t0\t10\t10\t10\t60\ta free-form comment\n",
            b"1\t200\t0\t10\t+\tread\t100\t0\t10\t10\t10\t60\ta free-form comment\n",
        )

    def test_reports_malformed_input(self):
        for raw in (
            b"read\t100\t0\t10\t+\tcontig\t100\t0\t10\t10\t10\n",
            b"read\t100\t0\t10\t+\tcontig\t100\tbad\t10\t10\t10\t60\n",
            b"read\t100\t0\t10\t?\tcontig\t100\t0\t10\t10\t10\t60\n",
        ):
            with self.subTest(raw=raw):
                result = self.prepare(raw)
                # A crash is not a handled input error.
                self.assertGreater(result.returncode, 0)
                self.assertTrue(result.stderr.strip())
                self.assertEqual(result.stdout, b"")


class TestOutputComparator(unittest.TestCase):
    def setUp(self):
        self.job = tempfile.TemporaryDirectory()
        self.addCleanup(self.job.cleanup)
        self.original = Path(self.job.name) / "original"
        self.refactor = Path(self.job.name) / "refactor"
        self.fasta = ">a\nACNG\n>b\nTT\n"
        self.detail = ">a\n1\t2\tS\t1\t2\t\n3\t3\tN\n4\t4\tF\n>b\n1\t2\tS\t1\t2\t\n"
        self.write_output(self.original, self.fasta, self.detail)

    @staticmethod
    def write_output(prefix, fasta, detail):
        prefix.with_suffix(".scaff_seqs").write_text(fasta, encoding="utf-8")
        prefix.with_suffix(".gap_fill_detail").write_text(detail, encoding="utf-8")

    def compare_outputs(self):
        return subprocess.run(
            [sys.executable, "-B", str(HERE / "compare_refactor_outputs.py"),
             str(self.original), str(self.refactor)],
            text=True,
            capture_output=True,
            timeout=15,
        )

    def test_equivalence_by_id_ignores_record_order_and_fasta_wrapping(self):
        self.write_output(
            self.refactor,
            ">b note\nTT\n>a different note\nAC\nNG\n",
            ">b\n1 2 S 1 2\n>a\n1 2 S 1 2\n3 3 N\n4 4 F\n",
        )
        result = self.compare_outputs()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("2 scaffolds", result.stdout)

    def test_reports_removed_and_added_ids_even_with_same_sequence(self):
        self.write_output(self.refactor, self.fasta.replace(">b", ">c"),
                          self.detail.replace(">b", ">c"))
        result = self.compare_outputs()
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertIn("missing scaffold ID 'b'", result.stderr)
        self.assertIn("extra scaffold ID 'c'", result.stderr)

    def test_rejects_same_length_sequence_substitution(self):
        self.write_output(self.refactor, self.fasta.replace("ACNG", "ATNG"), self.detail)
        result = self.compare_outputs()
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertIn(".scaff_seqs: 'a' differs at base 2", result.stderr)
        self.assertNotIn(".gap_fill_detail:", result.stderr)

    def test_detects_changed_or_reordered_detail_rows(self):
        for detail, row in (
            (self.detail.replace("3\t3\tN", "3\t3\tF"), 2),
            (self.detail.replace("3\t3\tN\n4\t4\tF", "4\t4\tF\n3\t3\tN"), 2),
            (self.detail.replace("4\t4\tF\n", ""), 3),
        ):
            with self.subTest(detail=detail):
                self.write_output(self.refactor, self.fasta, detail)
                result = self.compare_outputs()
                self.assertEqual(result.returncode, 1, result.stderr)
                self.assertIn(f".gap_fill_detail: 'a' differs at row {row}", result.stderr)
                self.assertNotIn(".scaff_seqs:", result.stderr)

    def test_missing_or_invalid_outputs_are_errors(self):
        result = self.compare_outputs()
        self.assertEqual(result.returncode, 2, result.stderr)
        self.assertIn("refactor.scaff_seqs", result.stderr)
        for fasta, detail, message in (
            (self.fasta + ">a\nA\n", self.detail, "duplicate scaffold ID"),
            (self.fasta, self.detail.replace(">b", ">c"), "scaffold IDs do not match"),
            (self.fasta, self.detail.replace("3\t3\tN", "?\t3\tN"), "invalid gap_fill_detail row"),
        ):
            with self.subTest(message=message):
                self.write_output(self.refactor, fasta, detail)
                result = self.compare_outputs()
                self.assertEqual(result.returncode, 2, result.stderr)
                self.assertIn(message, result.stderr)


if __name__ == "__main__":
    unittest.main()
