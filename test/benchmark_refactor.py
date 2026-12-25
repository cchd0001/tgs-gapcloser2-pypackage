r"""Compare baseline Bash and refactor Python --ne on Linux using synthetic inputs.

Build both repositories first. From the refactor repository root, run:
    python test/benchmark_refactor.py --baseline ../TGS-GapCloser2/tgsgapcloser2 \
        --minimap2 /path/to/minimap2 --scaff synthetic.scaff.fa --reads synthetic.reads.fa

Peak memory is a sampled sum of RSS for the command's Linux process group,
including the launcher and its non-detached children. Short-lived peaks can be
missed and shared pages can be counted more than once; this is not peak PSS or
an exact OS high-water mark. Native binaries can intentionally differ between
builds: their hashes are reported separately. This compares the whole pipelines,
not only Python versus Bash. Correction paths are not benchmarked.
"""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import statistics
import subprocess
import sys
import tempfile
import time

from compare_refactor_outputs import read_outputs


ROOT = Path(__file__).resolve().parents[1]
LEGACY_TOOLS = ("tgsgapcandidate", "tgsgapcloser", "tgsseqgen", "tgsseqsplit")
REFACTOR_TOOLS = ("tgsgapcloser", "tgsseqgen", "tgsseqsplit", "tgspaf")


def fingerprint(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def executable(path):
    if not path.is_file() or not os.access(path, os.X_OK):
        raise ValueError(f"not executable: {path}")
    return path


def group_rss(group, page_size):
    pages = 0
    for child in Path("/proc").iterdir():
        if not child.name.isdecimal():
            continue
        try:
            stat = (child / "stat").read_bytes()
        except (FileNotFoundError, ProcessLookupError, PermissionError):
            continue  # Exited between list and read, or another user's task.
        # comm may contain spaces or ')' characters; all fields after it are positional.
        fields = stat[stat.rfind(b")") + 2:].split()
        if len(fields) > 21 and int(fields[2]) == group:
            pages += max(0, int(fields[21]))
    return pages * page_size


def measure(command, cwd, env, interval):
    page_size = os.sysconf("SC_PAGE_SIZE")
    start = time.perf_counter()
    peak = 0
    logfile = cwd / "benchmark.log"
    with logfile.open("wb") as log, subprocess.Popen(
        command, cwd=cwd, env=env, stdin=subprocess.DEVNULL,
        stdout=log, stderr=subprocess.STDOUT, start_new_session=True,
    ) as process:
        while True:
            peak = max(peak, group_rss(process.pid, page_size))
            code = process.poll()
            if code is not None:
                break
            time.sleep(interval)
    wall_seconds = time.perf_counter() - start
    if code:
        with logfile.open("rb") as log:
            log.seek(max(0, logfile.stat().st_size - 4096))
            ending = log.read().decode("utf-8", errors="replace")
        raise ValueError(f"{command[:2]} exited with status {code}:\n{ending}")
    return {"wall_seconds": wall_seconds, "sampled_process_group_peak_rss_bytes": peak or None}


def benchmark(args):
    baseline = args.baseline.absolute()
    # The legacy shell script expands its own location and input filenames without quotes.
    if not baseline.is_file() or not re.fullmatch(r"[/A-Za-z0-9_.+\-]+", str(baseline)):
        raise ValueError("baseline script must exist at a path without shell-sensitive characters")
    minimap = executable(args.minimap2.absolute())
    if minimap.name != "minimap2":
        raise ValueError("baseline requires the shared mapper executable to be named minimap2")
    bash = shutil.which("bash")
    if not bash:
        raise ValueError("bash executable not found")
    env = dict(os.environ, PATH=str(minimap.parent) + os.pathsep + os.environ.get("PATH", ""),
               TGSGAPCLOSER_BIN_DIR=str(args.refactor_bin_dir.absolute()), PYTHONDONTWRITEBYTECODE="1")
    for key in ("BASH_ENV", "ENV", "BASH_FUNC_minimap2%%"):
        env.pop(key, None)
    if Path(shutil.which("minimap2", path=env["PATH"]) or "").resolve() != minimap.resolve():
        raise ValueError("baseline mapper resolution does not match --minimap2")
    mapper_version = subprocess.run([minimap, "--version"], env=env, check=True,
                                    capture_output=True, text=True).stdout.strip()
    if not mapper_version:
        raise ValueError("minimap2 --version returned no version")
    tool_paths = {"minimap2": minimap, "baseline.entrypoint": baseline}
    for role, directory, names in (
        ("baseline", baseline.parent / "tgsgapcloserbin", LEGACY_TOOLS),
        ("refactor", args.refactor_bin_dir.absolute(), REFACTOR_TOOLS),
    ):
        tool_paths.update({f"{role}.{name}": executable(directory / name) for name in names})
    for module in sorted((ROOT / "refactor").glob("*.py")):
        tool_paths[f"refactor.source.{module.name}"] = module
    tool_hashes = {role: fingerprint(path) for role, path in tool_paths.items()}

    measurements = {"baseline": [], "refactor": []}
    # Legacy uses fixed done_step* names in cwd; each timed run gets its own prefix and cwd.
    with tempfile.TemporaryDirectory(prefix="tgs-bench-", dir="/tmp") as tmp:
        scratch = Path(tmp)
        inputs = {"scaff": scratch / "scaffold.fa", "reads": scratch / "reads.fa"}
        for name, path in inputs.items():
            shutil.copyfile(getattr(args, name), path)
        inputs_hash = {name: fingerprint(path) for name, path in inputs.items()}
        expected = None
        for iteration in range(args.repeats):
            order = ("baseline", "refactor") if iteration % 2 == 0 else ("refactor", "baseline")
            for mode in order:
                cwd = scratch / f"{mode}-{iteration}"
                cwd.mkdir()
                prefix = cwd / "assembly"
                common = ["--scaff", str(inputs["scaff"]), "--reads", str(inputs["reads"]),
                          "--output", str(prefix), "--thread", str(args.thread), "--ne"]
                if mode == "baseline":
                    command = [bash, str(baseline), *common]
                    run_env = env
                else:
                    command = [sys.executable, "-m", "refactor", *common, "--minimap2", str(minimap)]
                    run_env = dict(env, PYTHONPATH=str(ROOT))
                record = measure(command, cwd, run_env, args.sample_interval)
                actual = read_outputs(prefix)
                if expected is None:
                    expected = actual
                elif actual != expected:
                    raise ValueError(f"{mode} repeat {iteration + 1} output differs; comparison rejected")
                measurements[mode].append(record)
        if any(fingerprint(path) != inputs_hash[name] for name, path in inputs.items()):
            raise ValueError("shared input snapshots changed while running; comparison rejected")
    if any(fingerprint(path) != tool_hashes[role] for role, path in tool_paths.items()):
        raise ValueError("tool files changed while running; comparison rejected")
    medians = {}
    for mode, runs in measurements.items():
        medians[mode] = {}
        for metric in runs[0]:
            values = [run[metric] for run in runs if run[metric] is not None]
            medians[mode][metric] = statistics.median(values) if len(values) == len(runs) else None
    return {
        "mode": "--ne", "thread": args.thread, "minimap2": str(minimap),
        "minimap2_version": mapper_version, "input_sha256": inputs_hash,
        "tools_sha256": tool_hashes, "sample_interval_seconds": args.sample_interval,
        "memory_method": "Sampled Linux process-group RSS sum; may miss peaks and double-count shared pages.",
        "wall_method": "Monotonic elapsed time, including launch and sample polling; run order alternates.",
        "output_equivalent": True, "runs": measurements, "medians": medians,
    }


def main():
    cli = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    cli.add_argument("--baseline", type=Path, required=True, help="path to the original tgsgapcloser2 Bash driver")
    cli.add_argument("--minimap2", type=Path, required=True, help="exact minimap2 executable shared by both drivers")
    cli.add_argument("--scaff", type=Path, required=True, help="synthetic scaffold FASTA")
    cli.add_argument("--reads", type=Path, required=True, help="synthetic reads FASTA")
    cli.add_argument("--refactor-bin-dir", type=Path, default=ROOT / "tgsgapcloserbin")
    cli.add_argument("--thread", type=int, default=4)
    cli.add_argument("--repeats", type=int, default=3)
    cli.add_argument("--sample-interval", type=float, default=0.02, help="seconds between RSS scans")
    args = cli.parse_args()
    if not sys.platform.startswith("linux") or not Path("/proc/self/stat").is_file():
        cli.error("benchmark memory sampling requires Linux with /proc")
    if args.thread < 1 or args.repeats < 1 or not 0 < args.sample_interval <= 1:
        cli.error("require --thread and --repeats >= 1 and 0 < --sample-interval <= 1")
    try:
        print(json.dumps(benchmark(args), indent=2))
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        cli.exit(1, f"benchmark failed: {error}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
