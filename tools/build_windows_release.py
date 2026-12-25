#!/usr/bin/env python3
"""Build a local Windows x64 release ZIP without running any packaged binary."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import io
import os
from pathlib import Path
import re
import shutil
import struct
import subprocess
import sys
import tempfile
import zipfile


MINIMAP2_VERSION = "v2.31"
MINIMAP2_COMMIT = "3c28777e7e2dcc90f825de1b9f17a89cca7d4452"
TARGET = "x86_64-windows-gnu"
TOP = "TGS-GapCloser2-windows-x64"
MM_SOURCES = """
kthread kalloc misc bseq sketch sdust options index lchain align hit seed jump
map format pe esterr splitidx ksw2_ll_sse ksw2_extz2_sse ksw2_extd2_sse ksw2_exts2_sse
""".split()
PAF_SOURCES = (
    "biocommon/paf/PAF.cpp", "biocommon/align_common/align_result.cpp", "common/string/stringtools.cpp",
)
COMMON_SOURCES = (
    *PAF_SOURCES,
    "common/files/file_reader.cpp", "biocommon/sam_bam/sam_parser.cpp", "biocommon/pair/pair_sam_parser.cpp",
    "biocommon/fasta/fasta.cpp", "biocommon/fastq/fastq.cpp", "biocommon/seq/seq.cpp",
    "common/files/file_writer.cpp", "common/files/gzstream.cpp", "common/log/log.cpp", "common/log/logfilter.cpp",
    "common/time/timetools.cpp", "appcommon/contigPairInfo.cpp", "appcommon/ScaffInfo.cpp",
    "appcommon/ONT2Gap.cpp", "common/args/argsparser.cpp",
)
PROGRAM_SOURCES = {
    "tgsgapcloser": (*COMMON_SOURCES, "appcommon/LoadPAF.cpp"),
    "tgsgapcandidate": (*COMMON_SOURCES, "appcommon/LoadPAF.cpp"),
    "tgsseqsplit": COMMON_SOURCES,
    "tgsseqgen": COMMON_SOURCES,
    "tgspaf": PAF_SOURCES,
}
EXAMPLE_FILES = ("input.scaff.fasta", "ont.reads.fasta", "ngs.reads.fastq")
SYSTEM_DLLS = {"kernel32.dll", "kernelbase.dll", "msvcrt.dll", "ucrtbase.dll", "ntdll.dll",
               "advapi32.dll", "bcrypt.dll", "user32.dll", "ws2_32.dll"}
VC_RUNTIME_DLLS = {"vcruntime140.dll", "vcruntime140_1.dll", "vcruntime140_threads.dll"}
# An MSVC-built zlibstatic.lib can reference compiler runtime symbols unavailable in MinGW.
STATIC_LINK_ERRORS = re.compile(r"__security_(?:check_cookie|cookie)|__GSHandlerCheck|__report_gsfailure"
                               r"|__imp___stdio_common_vsprintf|lib(?:msvcrt|oldnames)\.a", re.I)


class BuildWorkspace:
    """Retain build intermediates; do not recursively delete project files."""
    def __init__(self, root):
        self.root = root

    def __enter__(self):
        self.root.mkdir(parents=True, exist_ok=True)
        return tempfile.mkdtemp(prefix="win-x64-", dir=self.root)

    def __exit__(self, *_):
        return False

CMD_LAUNCHER = r"""@echo off
setlocal DisableDelayedExpansion
if defined TGSGAPCLOSER_PYTHON (
  "%TGSGAPCLOSER_PYTHON%" -E "%~dp0tgsgapcloser2.py" %*
) else (
  where py.exe >nul 2>nul
  if errorlevel 1 (
    python.exe -E "%~dp0tgsgapcloser2.py" %*
  ) else (
    py.exe -3 -E "%~dp0tgsgapcloser2.py" %*
  )
)
exit /b %errorlevel%
"""
PY_LAUNCHER = """import sys

if sys.version_info < (3, 11):
    sys.exit("TGS-GapCloser2 requires Python 3.11 or later.")

from pathlib import Path

# Resolve the adjacent package even if Python safe-path mode is enabled.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from refactor.__main__ import main

sys.exit(main())
"""


class BuildError(RuntimeError):
    pass


def invoke(args, **kwargs):
    return subprocess.run([os.fspath(arg) for arg in args], check=True, **kwargs)


def require_file(path):
    if not path.is_file():
        raise BuildError(f"Required file not found: {path}")
    return path


def copy_snapshot(source, dest):
    """Include the working contents (including new files), but not build products."""
    for name in ("algorithm", "appcommon", "biocommon", "common", "main_src_ont", "refactor"):
        origin = source / name
        if not origin.is_dir():
            raise BuildError(f"Source directory not found: {origin}")
        for path in sorted(origin.rglob("*")):
            relative = path.relative_to(source)
            if (path.is_file() and path.suffix in {".h", ".hpp", ".c", ".cpp", ".py"}
                    and not any(part.startswith(".") for part in relative.parts)):
                target = dest / relative
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(path, target)
    for name in ("LICENSE", *(f"example/{name}" for name in EXAMPLE_FILES)):
        target = dest / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(require_file(source / name), target)
    require_file(dest / "refactor/__main__.py")


def snapshot_minimap2(git, repo, dest):
    try:
        # Resolve the pin in this repository; never fall back to its checkout or move its HEAD.
        archive = invoke([git, "-C", repo, "archive", "--format=zip", MINIMAP2_COMMIT],
                         capture_output=True).stdout
    except subprocess.CalledProcessError as exc:
        detail = exc.stderr.decode(errors="replace").strip()
        raise BuildError(f"Need local minimap2 {MINIMAP2_VERSION} ({MINIMAP2_COMMIT}) in {repo}: {detail}") from exc
    with zipfile.ZipFile(io.BytesIO(archive)) as bundle:
        bundle.extractall(dest)


def build_objects(opt, scratch, source, run):
    mm = source / "minimap2"
    zinclude = "-I" + str(opt.zlib_root / "include")
    mm_library = scratch / "libminimap2.a"
    cc = [opt.zig, "cc", "-target", TARGET]
    cxx = [opt.zig, "c++", "-target", TARGET]
    flags = ["-O2", "-mcpu=baseline", zinclude]
    mm_flags = [*flags, "-msse2", "-DHAVE_KALLOC", "-DKSW_SSE2_ONLY"]
    compiler_flags = {".c": [*cc, *mm_flags], ".cpp": [*cxx, *flags, "-std=c++11", "-I" + str(source)]}
    mm_main = "minimap2/main.c"
    mm_sources = [f"minimap2/{name}.c" for name in MM_SOURCES]
    native_sources = sorted({name for deps in PROGRAM_SOURCES.values() for name in deps}
                            | {f"main_src_ont/{name}.cpp" for name in PROGRAM_SOURCES})

    def compile_one(name):
        src = require_file(source / name)
        target = (scratch / "obj" / name).with_suffix(".o")
        target.parent.mkdir(parents=True, exist_ok=True)
        # Concurrent Windows compiler processes cannot always rename entries
        # into the same local cache (sharing violation). Isolate each job.
        cache = scratch / "zig-cache" / Path(name).with_suffix("")
        run([*compiler_flags[src.suffix], "-c", src, "-o", target], cache=cache)
        return target

    source_names = [mm_main, *mm_sources, *native_sources]
    with ThreadPoolExecutor(max_workers=opt.jobs) as pool:
        objects = dict(zip(source_names, pool.map(compile_one, source_names)))
    run([opt.zig, "ar", "rcs", mm_library, *(objects[name] for name in mm_sources)])
    return cc, cxx, objects, mm_main, mm_library


def link_programs(opt, package, run, build):
    cc, cxx, objects, mm_main, mm_library = build
    exe_dir = package / "tgsgapcloserbin"
    exe_dir.mkdir()
    mapper = package / "minimap2" / "minimap2.exe"
    mapper.parent.mkdir()
    programs = [mapper, *(exe_dir / f"{name}.exe" for name in PROGRAM_SOURCES)]
    static = opt.zlib_root / "lib" / "zlibstatic.lib"
    shared = opt.zlib_root / "lib" / "zlib.lib"

    def link(lib):
        def run_link(args):
            result = run(args, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, check=False)
            diagnostics = result.stdout.decode(errors="replace")
            if diagnostics:
                print(diagnostics, file=sys.stderr, end="" if diagnostics.endswith("\n") else "\n")
            if result.returncode:
                if lib == static and STATIC_LINK_ERRORS.search(diagnostics):
                    raise StaticZlibError(f"Static zlib dependencies could not be resolved for {args[-1]}")
                raise BuildError(f"Zig link failed for {args[-1]} (exit {result.returncode})")

        run_link([*cc, objects[mm_main], mm_library, lib, "-lwinpthread", "-o", mapper])
        for name, dependencies in PROGRAM_SOURCES.items():
            args = [*cxx, objects[f"main_src_ont/{name}.cpp"], *(objects[p] for p in dependencies)]
            if name == "tgsgapcloser":
                args.append(mm_library)
            if name != "tgspaf":
                args.append(lib)
            run_link([*args, "-lwinpthread", "-o", exe_dir / f"{name}.exe"])

    if opt.zlib_link != "shared" and (static.is_file() or opt.zlib_link == "static"):
        try:
            link(require_file(static))
            return "static", programs
        except StaticZlibError:
            if opt.zlib_link == "static":
                raise
            print("Static zlib is incompatible with the MinGW link; using the zlib DLL instead.", flush=True)
    link(require_file(shared))
    return "shared", programs


class StaticZlibError(BuildError):
    pass


def pe_imports(path):
    """Read x64 PE import and delay-import tables without launching the file."""
    data = path.read_bytes()

    def u16(offset):
        return struct.unpack_from("<H", data, offset)[0]

    def u32(offset):
        return struct.unpack_from("<I", data, offset)[0]

    try:
        pe = u32(0x3C)
        optional = pe + 24
        if (data[:2] != b"MZ" or data[pe:pe + 4] != b"PE\0\0" or u16(pe + 4) != 0x8664
                or u16(optional) != 0x20B):
            raise ValueError("expected an x64 PE32+ file")
        size = u16(pe + 20)
        image_base = struct.unpack_from("<Q", data, optional + 24)[0]
        sections = [struct.unpack_from("<4I", data, offset + 8) for offset in
                    range(optional + size, optional + size + 40 * u16(pe + 6), 40)]

        def file_offset(rva):
            for _, va, raw_size, raw in sections:
                if va <= rva < va + raw_size and raw + rva - va < len(data):
                    return raw + rva - va
            raise ValueError(f"RVA 0x{rva:x} does not refer to file data")

        names = set()
        for index, step in ((1, 20), (13, 32)):
            entry = optional + 112 + 8 * index
            if index >= u32(optional + 108) or entry + 8 > optional + size:
                continue
            rva, length = struct.unpack_from("<2I", data, entry)
            if not rva or not length:
                continue
            for delta in range(0, length - step + 1, step):
                offset = file_offset(rva + delta)
                fields = struct.unpack_from(f"<{step // 4}I", data, offset)
                if not any(fields):
                    break
                name_rva = fields[3] if index == 1 else fields[1] - (0 if fields[0] & 1 else image_base)
                start = file_offset(name_rva)
                name = data[start:data.index(b"\0", start)].decode("ascii").lower()
                if not re.fullmatch(r"[a-z0-9_.-]+\.dll", name):
                    raise ValueError(f"invalid DLL name {name!r}")
                names.add(name)
        return names
    except (struct.error, ValueError) as exc:
        raise BuildError(f"Cannot inspect PE imports of {path}: {exc}") from exc


def collect_dependencies(opt, package, programs, mode):
    imports = {}
    runtime = set()
    for exe in programs:
        pending = [exe]
        while pending:
            binary = pending.pop()
            key = binary.relative_to(package).as_posix()
            if key in imports:
                continue
            names = imports[key] = pe_imports(binary)
            for name in sorted(names):
                if name in SYSTEM_DLLS or name.startswith(("api-ms-win-", "ext-ms-win-")):
                    continue
                if name in VC_RUNTIME_DLLS:
                    runtime.add(name)
                elif mode == "shared" and name == "zlib.dll":
                    local = binary.with_name(name)
                    if not local.is_file():
                        shutil.copyfile(require_file(opt.zlib_root / "bin" / name), local)
                    pending.append(local)
                else:
                    raise BuildError(f"{key} has an unhandled DLL dependency: {name}")
    lines = [f"minimap2: {MINIMAP2_VERSION} ({MINIMAP2_COMMIT})", f"zlib link: {mode}", "", "PE imports:"]
    lines.extend(f"{path}: {', '.join(sorted(names)) or '(none)'}" for path, names in sorted(imports.items()))
    lines.extend(["", f"Microsoft Visual C++ x64 Redistributable imports: {', '.join(sorted(runtime)) or '(none)'}"])
    (package / "BUILD-INFO.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    return runtime


def assemble(opt, source, package, runtime):
    licenses = package / "licenses"
    licenses.mkdir()
    shutil.copyfile(source / "LICENSE", package / "LICENSE")
    shutil.copyfile(require_file(source / "minimap2/LICENSE.txt"), licenses / "minimap2.txt")
    zlib_header = require_file(opt.zlib_root / "include/zlib.h").read_text(encoding="latin-1")
    (licenses / "zlib.txt").write_text(zlib_header.split("*/", 1)[0] + "*/\n", encoding="latin-1")
    # The Zig distribution provides these texts or the original winpthreads notices.
    zig_lib = opt.zig_lib_dir or opt.zig.parent / "lib"
    for lib in ("libcxx", "libcxxabi", "libunwind"):
        shutil.copyfile(require_file(zig_lib / lib / "LICENSE.TXT"), licenses / f"{lib}.txt")
    mingw = zig_lib / "libc" / "mingw"
    shutil.copyfile(require_file(mingw / "COPYING"), licenses / "mingw-w64.txt")
    notices = set()
    for file in sorted((mingw / "winpthreads").glob("*")):
        if file.suffix in {".h", ".c"}:
            first = file.read_text(encoding="latin-1").split("*/", 1)[0]
            if first.startswith("/*") and "Copyright" in first:
                notices.add(first + "*/")
    if not notices:
        raise BuildError(f"No winpthreads license notices found under {mingw}")
    (licenses / "winpthreads.txt").write_text("\n\n".join(sorted(notices)) + "\n", encoding="latin-1")
    shutil.copytree(source / "refactor", package / "refactor")
    shutil.copytree(source / "example", package / "example")
    (package / "tgsgapcloser2.cmd").write_text(CMD_LAUNCHER, encoding="ascii", newline="\r\n")
    (package / "tgsgapcloser2.py").write_text(PY_LAUNCHER, encoding="utf-8")
    vc_requirement = (
        "- Install the Microsoft Visual C++ v14 Redistributable (x64) if not already installed.\n"
        "  Required DLLs: " + ", ".join(sorted(runtime)) + ". They are not bundled.\n"
        "  https://learn.microsoft.com/cpp/windows/latest-supported-vc-redist\n" if runtime else ""
    )
    (package / "README-Windows.txt").write_text(fr"""TGS-GapCloser2 - Windows x64 (local build)

Requirements
- Windows 10 or 11 (x64); Python 3.11 or later, installed separately.
{vc_requirement}- The example below needs no external correction tools. Correction modes require
  separately installed Racon, or Pilon + Java + samtools, as applicable.

Extract the entire ZIP. From a terminal in the extracted directory:

  .\tgsgapcloser2.cmd --help
  .\tgsgapcloser2.cmd --scaff example\input.scaff.fasta --reads example\ont.reads.fasta --output example_ne --ne

PowerShell users can use the same commands. Alternatively, run
  python .\tgsgapcloser2.py --help
Set TGSGAPCLOSER_PYTHON to a specific Python executable to override detection.
The example writes example_ne.scaff_seqs and example_ne.gap_fill_detail in the
current directory. Keep the launcher, refactor, minimap2 and tgsgapcloserbin
next to each other. Unneeded correction tools are not installed by this ZIP.

minimap2 {MINIMAP2_VERSION}: {MINIMAP2_COMMIT}.
The CLI and the library linked into tgsgapcloser come from the same commit.
See BUILD-INFO.txt for DLL imports and licenses/ for third-party notices.
""", encoding="utf-8", newline="\r\n")


def main():
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=root, help="TGS-GapCloser2 source tree (default: the working tree)")
    parser.add_argument("--minimap2-repo", type=Path, default=root / "minimap2",
                        help="local minimap2 Git repository with the pinned commit")
    parser.add_argument("--zig", type=Path, required=True, help="path to Zig 0.14.1 zig.exe")
    parser.add_argument("--zig-lib-dir", type=Path, help="Zig lib directory (default: lib beside zig.exe)")
    parser.add_argument("--zlib-root", type=Path, required=True, help="Windows x64 zlib prefix with include/, lib/, bin/")
    parser.add_argument("--zlib-link", choices=("auto", "static", "shared"), default="auto",
                        help="auto prefers static zlib and falls back for known incompatible MSVC runtime symbols")
    parser.add_argument("--output", type=Path, required=True, help="new .zip file (must not already exist)")
    parser.add_argument("--jobs", type=int, default=3, help="compilation workers (default: 3)")
    opt = parser.parse_args()
    if os.name != "nt" or sys.version_info < (3, 11):
        parser.error("use Windows Python 3.11 or later")
    if opt.jobs < 1:
        parser.error("--jobs must be positive")
    for name in ("source", "minimap2_repo", "zig", "zig_lib_dir", "zlib_root", "output"):
        value = getattr(opt, name)
        if value is not None:
            setattr(opt, name, value.resolve())
    if opt.output.suffix.lower() != ".zip" or not opt.output.parent.is_dir():
        parser.error("--output must name a new .zip file in an existing directory")
    if any(opt.output.is_relative_to(tree) for tree in (opt.source, opt.minimap2_repo)):
        parser.error("--output must be outside both source trees")
    if opt.output.exists():
        parser.error(f"output already exists: {opt.output}")
    git = shutil.which("git")
    if not git:
        parser.error("git must be on PATH")
    try:
        require_file(opt.zig)
        for header in ("zlib.h", "zconf.h"):
            require_file(opt.zlib_root / "include" / header)
        with BuildWorkspace(opt.source.parent / ".build-tools" / "release-builds") as temp:
            scratch = Path(temp)
            source = scratch / "source"
            package = scratch / TOP
            package.mkdir()
            copy_snapshot(opt.source, source)
            snapshot_minimap2(git, opt.minimap2_repo, source / "minimap2")
            env = {**os.environ, "ZIG_LOCAL_CACHE_DIR": str(scratch / "zig-cache")}
            if opt.zig_lib_dir is not None:
                env["ZIG_LIB_DIR"] = str(opt.zig_lib_dir)

            def run(args, *, cache=None, **kwargs):
                task_env = env if cache is None else {**env, "ZIG_LOCAL_CACHE_DIR": str(cache)}
                return subprocess.run([os.fspath(arg) for arg in args], cwd=scratch, env=task_env,
                                      **{"check": True, **kwargs})

            build = build_objects(opt, scratch, source, run)
            mode, programs = link_programs(opt, package, run, build)
            runtime = collect_dependencies(opt, package, programs, mode)
            assemble(opt, source, package, runtime)
            with opt.output.open("xb") as target:
                try:
                    with zipfile.ZipFile(target, "w", compression=zipfile.ZIP_DEFLATED) as bundle:
                        for item in sorted(package.rglob("*")):
                            if item.is_file():
                                bundle.write(item, item.relative_to(scratch).as_posix())
                except BaseException:
                    target.close()
                    opt.output.unlink()
                    raise
        print(f"Created {opt.output} (zlib: {mode}; no packaged binaries executed)", flush=True)
    except (OSError, subprocess.CalledProcessError, BuildError, zipfile.BadZipFile) as exc:
        print(f"Build failed: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
