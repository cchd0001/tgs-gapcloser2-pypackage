"""Release-gate invariants for the native FASTA and gap-detail pair."""

from pathlib import Path
import tempfile
import unittest

from refactor.results import validate_result_pair


class ResultValidationTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        root = Path(temporary.name)
        self.fasta, self.detail = root / "out.scaff_seqs", root / "out.gap_fill_detail"

    def validate(self, fasta, detail):
        self.fasta.write_bytes(fasta)
        self.detail.write_bytes(detail)
        validate_result_pair(self.fasta, self.detail)

    def test_accepts_different_scaffold_order_and_crlf(self):
        self.validate(b">z\r\nAC\r\nNN\r\nGT\r\n>a\r\nT\r\n",
                      b">a\n1\t1\tS\t10\t10\n>z\n1\t2\tS\t1\t2\t\n3\t4\tN\n5\t6\tF\n")

    def test_accepts_paired_empty_legacy_scaffold(self):
        self.validate(b">a\n>b\nT\n", b">b\n1\t1\tS\t1\t1\n>a\n")

    def test_rejects_truncated_different_or_duplicate_scaffolds(self):
        fasta = b">a\nACGT\n>b\nTT\n"
        cases = (b"", b">a\n1 4 S 1 4\n", b">a\n1 2 S 1 2\n>b\n1 2 F\n",
                 b">a\n1 4 S 1 4\n>b\n1 2 F\n>b\n", b">a\n1 4 S 1 4\n>c\n1 2 F\n")
        for detail in cases:
            with self.subTest(detail=detail), self.assertRaises(ValueError):
                self.validate(fasta, detail)

    def test_rejects_invalid_coverage_or_detail_fields(self):
        for row in (b"0 4 F", b"1 3 X", b"2 4 N", b"1 2 S 2 4", b"1 4 S 0 3", b"1 5 F"):
            with self.subTest(row=row), self.assertRaisesRegex(ValueError, r"gap_fill_detail:2"):
                self.validate(b">a\nACGT\n", b">a\n" + row + b"\n")

    def test_rejects_missing_header_or_duplicate_fasta_name(self):
        for fasta in (b"ACT\n", b"> \nACT\n", b">a\nA\n>a\nT\n", b">a\nA T\n"):
            with self.subTest(fasta=fasta), self.assertRaisesRegex(ValueError, r"scaff_seqs"):
                self.validate(fasta, b">a\n1 1 F\n")


if __name__ == "__main__":
    unittest.main()
