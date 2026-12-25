"""Run and check subprocess stages without invoking a shell."""

from contextlib import ExitStack, suppress
from datetime import datetime, timezone
import json
import os
import subprocess
import threading
from time import monotonic


class PipelineError(RuntimeError):
    pass


def expect_files(*paths):
    for path in paths:
        if not path.is_file():
            raise PipelineError(f"expected stage output was not created: {path}")


class Runner:
    def __init__(self, directory, *, announce=True):
        self.directory = directory
        self._announce = announce
        self.logs = directory / "logs"
        self.logs.mkdir()
        self.journal = directory / "pipeline.log"
        self._log_lock = threading.Lock()
        self._cancelled = threading.Event()

    def record(self, message, *, announce=False):
        with self._log_lock:
            timestamp = datetime.now(timezone.utc).isoformat(timespec="seconds")
            with self.journal.open("a", encoding="utf-8") as file:
                file.write(f"{timestamp} {message}\n")
            if announce and self._announce:
                print(message, flush=True)

    def cancel(self):
        self._cancelled.set()

    def command(self, label, argv, *, stdin=None, stdout=None):
        self.pipeline([(label, argv)], stdin=stdin, stdout=stdout)

    def consume_stdout(self, label, argv, consume):
        """Pass a child pipe to an in-process streaming stage and always reap it."""
        process = self._launch(label, argv, None, subprocess.PIPE)
        processes = [(label, process)]
        try:
            with process.stdout as stream:
                consume(stream)
            self._wait(processes)
        finally:
            self._reap(processes)

    def pipeline(self, commands, *, stdin=None, stdout=None):
        """Connect child streams directly; every started child is checked and reaped."""
        processes = []
        with ExitStack() as files:
            source = files.enter_context(stdin.open("rb")) if stdin is not None else None
            output = files.enter_context(stdout.open("wb")) if stdout is not None else None
            try:
                for index, (label, values) in enumerate(commands):
                    sink = output if index == len(commands) - 1 else subprocess.PIPE
                    proc = self._launch(label, values, source, sink)
                    processes.append((label, proc))
                    # Only the child needs the inherited input handle now.
                    previous, source = source, proc.stdout
                    if previous is not None:
                        previous.close()
                if output is not None:
                    output.close()
                self._wait(processes)
            finally:
                try:
                    if source is not None:
                        source.close()
                finally:
                    self._reap(processes)

    def _launch(self, label, values, source, sink):
        if self._cancelled.is_set():
            raise PipelineError(f"{label}: cancelled")
        argv = [os.fspath(arg) for arg in values]
        log = self.logs / f"{label}.log"
        # Close the parent's copy of each log as soon as Popen inherits it.
        with log.open("wb") as stream:
            self.record(f"START {label} {json.dumps(argv)}")
            try:
                return subprocess.Popen(argv, cwd=self.directory,
                                        stdin=source if source is not None else subprocess.DEVNULL,
                                        stdout=sink if sink is not None else stream, stderr=stream)
            except OSError as error:
                raise PipelineError(f"{label}: cannot start {argv[0]}: {error}; log: {log}") from error

    def _wait(self, processes):
        while True:
            statuses = [(label, proc.poll()) for label, proc in processes]
            if self._cancelled.is_set():
                raise PipelineError("cancelled")
            failed = [f"{label} (exit {code}, log: {self.logs / (label + '.log')})"
                      for label, code in statuses if code]
            if failed:
                raise PipelineError("command failed: " + "; ".join(failed))
            if all(code is not None for _, code in statuses):
                return
            self._cancelled.wait(0.05)

    def _reap(self, processes):
        exits = []
        deadline = monotonic() + 2
        try:
            for _, proc in processes:
                if proc.poll() is None:
                    with suppress(ProcessLookupError):
                        proc.terminate()
        finally:
            for label, proc in processes:
                try:
                    code = proc.wait(timeout=max(0, deadline - monotonic()))
                except subprocess.TimeoutExpired:
                    with suppress(ProcessLookupError):
                        proc.kill()
                    code = proc.wait()
                exits.append((label, code))
        # Reap all children before touching the journal: logging can fail too.
        for label, code in exits:
            self.record(f"EXIT {label} {code}")
