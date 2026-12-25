#!/usr/bin/env python3
"""Run with python -B test/test_refactor_fasta.py -v (TGSSEQSPLIT_BIN overrides the built CLI)."""

import gzip
import os
from pathlib import Path
import subprocess
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]


class TestFastaInput(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        override = os.environ.get("TGSSEQSPLIT_BIN")
        if override:
            cls.binary = Path(override).resolve()
            if not cls.binary.is_file():
                raise FileNotFoundError(cls.binary)
        else:
            default = ROOT / "tgsgapcloserbin" / "tgsseqsplit"
            cls.binary = next((p for p in (default, default.with_suffix(".exe")) if p.is_file()), None)
            if cls.binary is None:
                raise unittest.SkipTest("build tgsseqsplit or set TGSSEQSPLIT_BIN")

    def setUp(self):
        work = tempfile.TemporaryDirectory(dir=os.environ.get("TGSTEST_TMPDIR"))
        self.addCleanup(work.cleanup)
        self.root = Path(work.name)

    def split(self, data, compressed=False):
        source = self.root / ("input.fa.gz" if compressed else "input.fa")
        source.write_bytes(gzip.compress(data) if compressed else data)
        prefix = self.root / "out"
        result = subprocess.run([str(self.binary), "--input_scaff", str(source), "--prefix", str(prefix)],
                                capture_output=True, timeout=30)
        self.assertEqual(result.returncode, 0, result.stderr)
        return tuple(prefix.with_suffix(suffix).read_text(encoding="ascii")
                     for suffix in (".contig", ".orignial_scaff_infos", ".name_map"))

    def test_gzip_crlf_without_final_newline_matches_plain_fasta(self):
        # Large enough to span gzip stream buffers; order deliberately not alphabetical.
        first = b"ACGT" * 4096
        clean = b">zeta note\n" + first + b"\n>alpha\nGG\n"
        messy = b"\r\n>zeta note\r\n" + first + b"\r\n\r\n>alpha\r\nGG"
        expected = self.split(clean)
        contig, _, name_map = expected
        self.assertEqual(name_map, "1\tzeta\n2\talpha\n")
        self.assertEqual(contig.splitlines()[-2:], [">2 length 2 cvg_1_tip_0", "GG"])
        for compressed in (False, True):
            with self.subTest(compressed=compressed):
                self.assertEqual(self.split(messy, compressed), expected)

    def test_empty_input_produces_no_records(self):
        for compressed in (False, True):
            with self.subTest(compressed=compressed):
                self.assertEqual(self.split(b"", compressed), ("", "", ""))


if __name__ == "__main__":
    unittest.main()
