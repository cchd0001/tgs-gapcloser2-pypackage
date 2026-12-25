"""Cross-platform integration tests using synthetic FASTA and tool subprocesses.

Run from the repository root: python -m unittest discover -s test -p test_refactor_pipeline.py
"""

import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]
NE_TOOLS = ("tgsseqsplit", "minimap2", "tgspaf", "tgsgapcloser", "tgsseqgen")
RESULTS = {".scaff_seqs": b">scaffold\nACGTACGT\n", ".gap_fill_detail": b">scaffold\n1 8 S 1 8\n"}

# Windows has no executable shebang scripts. Substitute only the final launch
# of each .exe test marker; resolution, argv construction and OS pipes stay real.
WINDOWS_ENTRY = r'''
import os
from pathlib import Path
import runpy
import subprocess
import sys

launch = subprocess.Popen

def fake_tool_popen(argv, *args, **kwargs):
    tool = Path(argv[0])
    stage_dir = Path(os.environ["TGSGAPCLOSER_BIN_DIR"])
    if tool.parent in (stage_dir, stage_dir.parent, stage_dir.parent / "minimap2",
                       Path(os.environ["TGSTEST_EXTERNAL_TOOLS"])):
        argv = [sys.executable, "-u", os.environ["TGSTEST_STUB"], tool.stem, *argv[1:]]
    return launch(argv, *args, **kwargs)

subprocess.Popen = fake_tool_popen
runpy.run_module("refactor", run_name="__main__", alter_sys=True)
'''

STUB = r'''
import os
from pathlib import Path
import sys
import time

RAW_ROW = b"read\t8\t0\t8\t+\t1\t8\t0\t8\t8\t8\t60\ttp:A:P\n"
READY_ROW = b"1\t8\t0\t8\t+\tread\t8\t0\t8\t8\t8\t60\ttp:A:P\n"
ROW_COUNT = 32768  # Far larger than an ordinary subprocess pipe buffer.
CANDIDATES = b"".join(f">candidate-{n}\nACGT\n".encode() for n in range(1, 7))
role, *args = sys.argv[1:]
failure = os.environ.get("TGSTEST_FAILURE")
trace = Path(os.environ["TGSTEST_TRACE"])


def value(flag):
    return args[args.index(flag) + 1]


def prefixed(suffix):
    return Path(value("--prefix") + suffix)


def abort():
    sys.stderr.write(f"injected {role} failure\n")
    sys.exit(23)


if role == "tgsseqsplit":
    assert Path(value("--input_scaff")).read_bytes() == b">scaffold\nACGTNNACGT\n", args
    if failure != "missing-contig":
        prefixed(".contig").write_bytes(b">1\nACGTACGT\n")
    prefixed(".orignial_scaff_infos").write_bytes(b"scaffold info\n")
    prefixed(".name_map").write_bytes(b"scaffold names\n")
elif role == "minimap2" and "-d" in args:
    assert Path(args[-1]).read_bytes().startswith(b">candidate-")
    Path(value("-d")).write_bytes(b"index")
elif role == "minimap2" and "-a" in args:
    assert Path(value("-a")).read_bytes() == b"index"
    sys.stdout.buffer.write(b"@HD\tVN:1.6\n@SQ\tSN:c\tLN:4\n@SQ\tSN:c\tLN:4\nr\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t!!!!\n")
elif role == "samtools":
    action = args[0]
    if action == "view":
        assert Path(args[3]).read_bytes().count(b"@SQ") == 1
        Path(value("-bo")).write_bytes(b"bam")
    elif action == "sort":
        assert Path(args[3]).read_bytes() == b"bam"
        Path(value("-o")).write_bytes(b"sorted")
    elif action == "index":
        assert Path(args[1]).read_bytes() == b"sorted"
        Path(args[1] + ".bai").write_bytes(b"index")
    else:
        sys.exit(f"unexpected samtools action: {action}")
elif role == "java":
    work = Path(value("--outdir"))
    assert Path(value("--bam") + ".bai").is_file()
    source = Path(value("--genome"))
    (work / (value("--output") + ".fasta")).write_bytes(source.read_bytes().rstrip(b"\n"))
    print(f"Pilon chunk {work.name}")
elif role == "minimap2":
    assert Path(args[-2]).read_bytes().startswith((b">1\nACGTACGT\n", b">candidate-")), args
    assert Path(args[-1]).read_bytes().startswith((b">read\n", b">candidate-")), args
    if failure == role:
        sys.stdout.buffer.write(RAW_ROW)
        abort()
    if failure == "tgspaf":
        # A downstream failure must reap an upstream tool that is not writing.
        (trace / "mapper-waiting").touch()
        time.sleep(60)
    sys.stdout.buffer.write(RAW_ROW * ROW_COUNT)
elif role == "tgspaf":
    assert args == ["prepare"], args
    if failure == role:
        deadline = time.monotonic() + 8
        while not (trace / "mapper-waiting").exists():
            if time.monotonic() > deadline:
                sys.exit("mapper never reached the wait state")
            time.sleep(0.01)
        abort()
    raw = sys.stdin.buffer.read()
    if failure == "minimap2":
        # A valid prefix is not proof of upstream success, even if prepare exits 0.
        assert raw == RAW_ROW
        sys.stdout.buffer.write(READY_ROW)
    else:
        assert raw == RAW_ROW * ROW_COUNT
        sys.stdout.buffer.write(READY_ROW * ROW_COUNT)
elif role == "tgsgapcandidate":
    assert sys.stdin.buffer.read() == b"scaffold info\n"
    assert Path(value("--contig2ont_paf")).read_bytes() == READY_ROW * ROW_COUNT
    sys.stdout.buffer.write(CANDIDATES)
elif role == "racon":
    chunk = Path(args[-1]).read_bytes()
    first = int(chunk.splitlines()[0].split(b"-")[1])
    if first == 3:
        # The first chunk itself cannot finish until the driver has reaped a
        # later chunk. This proves overlap and forces out-of-order completion.
        deadline = time.monotonic() + 8
        while " EXIT 03.0.1.racon 0" not in Path("pipeline.log").read_text(encoding="utf-8"):
            if time.monotonic() > deadline:
                sys.exit("correction chunks did not overlap")
            time.sleep(0.01)
    sys.stdout.buffer.write(chunk)
elif role == "tgsgapcloser":
    assert Path(value("--contig2ont_paf")).read_bytes() == READY_ROW * ROW_COUNT
    data = Path(value("--ont_reads_a")).read_bytes()
    if data != b">read\nACGTACGT\n":
        (trace / "merged.fasta").write_bytes(data)
    prefixed(".updated_scaff_infos").write_bytes(b"updated scaffold info\n")
elif role == "tgsseqgen":
    assert prefixed(".updated_scaff_infos").is_file()
    prefixed(".scaff_seqs").write_bytes(b">scaffold\nACGTACGT\n")
    if failure == role:
        abort()  # A stage may fail after it has already written one result.
    if failure != "missing-detail":
        detail = b">scaffold\n1 4 S 1 4\n" if failure == "truncated-detail" else b">scaffold\n1 8 S 1 8\n"
        prefixed(".gap_fill_detail").write_bytes(detail)
else:
    sys.exit(f"unexpected tool {role}")
'''


class PipelineTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(prefix="tgs pipeline ")
        self.addCleanup(temporary.cleanup)
        self.home = Path(temporary.name).resolve()
        self.tools = self.home / "gap closer tools"
        self.external = self.home / "external tools"
        self.trace = self.home / "fake tool trace"
        for directory in (self.tools, self.external, self.trace):
            directory.mkdir()
        self.stub = self.home / "tool implementation.py"
        self.stub.write_text(STUB, encoding="utf-8")
        self.scaff = self.home / "input scaffold.fasta"
        self.scaff.write_bytes(b">scaffold\nACGTNNACGT\n")
        self.reads = self.home / "input long reads.fasta"
        self.reads.write_bytes(b">read\nACGTACGT\n")
        self.output = self.home / "output directory" / "final assembly"
        for role in NE_TOOLS:
            self.install_tool(role)
        self.env = dict(os.environ, TGSGAPCLOSER_BIN_DIR=str(self.tools),
                        TGSTEST_EXTERNAL_TOOLS=str(self.external), TGSTEST_STUB=str(self.stub),
                        TGSTEST_TRACE=str(self.trace), PYTHONDONTWRITEBYTECODE="1")
        self.env.pop("TGSTEST_FAILURE", None)
        # Use the current interpreter for POSIX tool stubs without quoting a
        # possible space-containing executable path in the shebang itself.
        self.env["TGSTEST_PYTHON"] = sys.executable

    def install_tool(self, role, directory=None):
        if directory is None:
            directory = self.external if role in ("minimap2", "racon") else self.tools
        path = directory / (role + (".exe" if os.name == "nt" else ""))
        if os.name == "nt":
            path.touch()
        else:
            path.write_bytes((f'#!/bin/sh\nexec "$TGSTEST_PYTHON" -u "$TGSTEST_STUB" {role} "$@"\n').encode())
            path.chmod(0o755)
        return path

    def result_path(self, suffix):
        return Path(str(self.output) + suffix)

    def run_driver(self, *options, failure=None, explicit_mapper=True):
        entry = ["-c", WINDOWS_ENTRY] if os.name == "nt" else ["-m", "refactor"]
        env = self.env.copy()
        if failure:
            env["TGSTEST_FAILURE"] = failure
        mapper = self.external / ("minimap2.exe" if os.name == "nt" else "minimap2")
        env["PATH"] = str(self.external) + os.pathsep + env.get("PATH", "")
        override = ["--minimap2", str(mapper)] if explicit_mapper else []
        result = subprocess.run(
            [sys.executable, *entry, "--scaff", str(self.scaff), "--reads", str(self.reads),
             "--output", str(self.output), *override, *options],
            cwd=ROOT, env=env, check=False, capture_output=True, text=True, timeout=25,
        )
        match = re.search(r"^Run directory: (.+)$", result.stdout, re.MULTILINE)
        self.assertIsNotNone(match, result.stdout + result.stderr)
        work = Path(match[1])
        journal = (work / "pipeline.log").read_text(encoding="utf-8")
        starts = [(label, json.loads(argv)) for label, argv in
                  re.findall(r"^\S+ START (\S+) (.+)$", journal, re.MULTILINE)]
        return result, work, journal, starts

    def assert_success(self, result, journal):
        self.assertEqual(result.returncode, 0, result.stderr + journal)
        self.assertIn(" COMPLETE ", journal)
        self.assertNotIn(" FAILED ", journal)
        for suffix, contents in RESULTS.items():
            self.assertEqual(self.result_path(suffix).read_bytes(), contents)

    def test_ne_streams_one_mapping_and_preserves_paths_with_spaces(self):
        # Candidate and correction tools are deliberately absent. Explicit
        # nonexistent correction inputs must not affect a --ne invocation.
        result, work, journal, starts = self.run_driver(
            "--ne", "--thread", "3", "--racon", str(self.home / "missing racon"),
            "--ngs", str(self.home / "missing short reads.fasta"),
            "--minmap_arg", '-x "preset with spaces"',
        )
        self.assert_success(result, journal)
        self.assertEqual([Path(argv[0]).stem for _, argv in starts], list(NE_TOOLS))
        commands = [argv[1:] for _, argv in starts]
        self.assertEqual(commands[0], ["--input_scaff", str(self.scaff), "--prefix", str(work / "assembly")])
        self.assertEqual(commands[1], ["-x", "preset with spaces", "-t", "3",
                                       str(work / "assembly.contig"), str(self.reads)])
        self.assertEqual(commands[2], ["prepare"])
        self.assertEqual(commands[3][commands[3].index("--ont_reads_a") + 1], str(self.reads))
        self.assertEqual(list(work.glob("*.r2c.paf")), [])

    def test_minimap2_selection_respects_build_install_path_and_override(self):
        mapper = self.external / ("minimap2.exe" if os.name == "nt" else "minimap2")
        def check(expected, explicit=False):
            with self.subTest(explicit=explicit, expected=expected):
                result, _, journal, starts = self.run_driver("--ne", explicit_mapper=explicit)
                self.assert_success(result, journal)
                self.assertEqual(Path(starts[1][1][0]), expected)

        build_dir = self.home / "minimap2"
        build_dir.mkdir()
        built = self.install_tool("minimap2", build_dir)
        check(mapper, explicit=True)
        check(built)
        built.unlink()
        build_dir.rmdir()
        installed = self.install_tool("minimap2", self.home)
        check(installed)
        installed.unlink()
        check(mapper)

    def test_ne_retains_raw_paf_when_requested(self):
        result, work, journal, _ = self.run_driver("--ne", "--keep-raw-paf", "--keep-filtered-paf")
        self.assertTrue((work / "assembly.fill.filter.paf").is_file())
        self.assert_success(result, journal)
        raw, = work.glob("*.r2c.paf")
        with raw.open("rb") as stream:
            self.assertTrue(stream.readline().startswith(b"read\t8\t0\t8\t+\t1\t"))
        self.assertLess(journal.index(" EXIT 04.fill.minimap2 0"), journal.index(" START 04.fill.tgspaf "))

    def test_failures_do_not_publish_or_announce_success(self):
        cases = {
            "missing-contig": (".contig", 1),
            "minimap2": ("04.fill.minimap2", 3),
            "tgspaf": ("04.fill.tgspaf", 3),
            "tgsseqgen": ("05.seqgen", 5),
            "missing-detail": (".gap_fill_detail", 5),
            "truncated-detail": ("05.result-validation", 5),
        }
        for failure, (diagnostic, count) in cases.items():
            with self.subTest(failure=failure):
                result, _, journal, starts = self.run_driver("--ne", failure=failure)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(diagnostic, result.stderr)
                self.assertEqual(len(starts), count, journal)
                self.assertIn(" FAILED ", journal)
                self.assertNotIn("COMPLETE", result.stdout + journal)
                if failure == "tgspaf":
                    self.assertRegex(journal, r" EXIT 04\.fill\.tgspaf 23\r?\n")
                    self.assertRegex(journal, r" EXIT 04\.fill\.minimap2 -?\d+\r?\n")
                for suffix in RESULTS:
                    self.assertFalse(self.result_path(suffix).exists())

    def test_failed_rerun_preserves_an_existing_result_pair(self):
        self.output.parent.mkdir()
        for suffix in RESULTS:
            self.result_path(suffix).write_bytes(f"previous {suffix}".encode())
        for failure in ("tgsseqgen", "truncated-detail"):
            with self.subTest(failure=failure):
                result, work, journal, _ = self.run_driver("--ne", failure=failure)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(" FAILED ", journal)
                self.assertNotIn(" COMPLETE ", journal)
                if failure == "truncated-detail":
                    self.assertIn("coverage", result.stderr)
                    self.assertTrue((work / "assembly.gap_fill_detail").is_file())
                for suffix in RESULTS:
                    self.assertEqual(self.result_path(suffix).read_bytes(), f"previous {suffix}".encode())

    def test_parallel_racon_merges_by_chunk_index_not_completion_order(self):
        self.install_tool("tgsgapcandidate")
        racon = self.install_tool("racon")
        result, _, journal, starts = self.run_driver("--racon", str(racon), "--chunk", "3",
                                                     "--jobs", "2", "--thread", "4")
        self.assert_success(result, journal)
        corrected = [argv for _, argv in starts if Path(argv[0]).stem == "racon"]
        self.assertEqual(len(corrected), 3)
        for argv in corrected:
            self.assertEqual(argv[argv.index("-t") + 1], "2")
        ends = re.findall(r"^\S+ EXIT (\S*racon\S*) 0$", journal, re.MULTILINE)
        self.assertCountEqual(ends, [f"03.0.{index}.racon" for index in range(3)], journal)
        self.assertLess(ends.index("03.0.1.racon"), ends.index("03.0.0.racon"), journal)
        # Legacy splitting uses record_number % chunk_count. The fake Racon
        # with record 3 cannot complete until the chunk containing 1 completes.
        self.assertEqual((self.trace / "merged.fasta").read_bytes(), b"".join(
            f">candidate-{n}\nACGT\n".encode() for n in (3, 6, 1, 4, 2, 5)
        ))


    def test_parallel_pilon_budgets_and_preserves_block_boundaries(self):
        self.install_tool("tgsgapcandidate")
        java = self.install_tool("java")
        samtools = self.install_tool("samtools")
        jar = self.home / "pilon.jar"
        jar.touch()
        result, work, journal, starts = self.run_driver(
            "--ngs", str(self.reads), "--java", str(java), "--samtools", str(samtools),
            "--pilon", str(jar), "--p_round", "1", "--jobs", "3", "--thread", "16",
            "--pilon_mem", "2M",
        )
        self.assert_success(result, journal)
        self.assertIn("CORRECTION_WORKERS 2 TOOL_THREADS_PER_WORKER 1", journal)
        java_argv = [argv for _, argv in starts if Path(argv[0]).stem == "java"]
        self.assertEqual(len(java_argv), 3)
        self.assertTrue(all("-Xmx1M" in argv for argv in java_argv))
        self.assertEqual((work / "logs/03.pilon.merged.log").read_text().splitlines(),
                         [f"Pilon chunk 0.{i}" for i in range(3)])
        self.assertEqual((self.trace / "merged.fasta").read_bytes().splitlines()[::2],
                         [f">candidate-{i}".encode() for i in (3, 6, 1, 4, 2, 5)])


if __name__ == "__main__":
    unittest.main()
