#!/usr/bin/env python3
"""Build a Windows x64 wheel offline using local Zig, zlib, and the pinned minimap2 Git object."""

import argparse
import base64
from concurrent.futures import ThreadPoolExecutor
import csv
from hashlib import sha256
import io
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tomllib
import zipfile

import build_windows_release as win


ROOT = Path(__file__).resolve().parents[1]
TAG = "py3-none-win_amd64"
STAGES = ("tgsseqsplit", "tgsgapcandidate", "tgsgapcloser", "tgsseqgen")
NATIVE_SOURCES = (
    "appcommon/NativeBindings.cpp",
    *(f"main_src_ont/{stage}.cpp" for stage in STAGES),
    *sorted({path for stage in STAGES for path in win.PROGRAM_SOURCES[stage]}),
)
MM_SOURCES = tuple(f"minimap2/{name}.c" for name in win.MM_SOURCES)
MM_MAIN = "minimap2/main.c"


def project_metadata():
    with (ROOT / "pyproject.toml").open("rb") as stream:
        return tomllib.load(stream)["project"]


def wheel_name(project):
    return f'{project["name"]}-{project["version"]}-{TAG}.whl'


def options(settings):
    parser = argparse.ArgumentParser(add_help=False)
    add_build_options(parser)
    args = vars(parser.parse_args([]))
    args = {key.replace("_", "-"): value for key, value in args.items()}
    for key, value in (settings or {}).items():
        if key not in args:
            raise win.BuildError(f"Unknown build setting {key!r}")
        if isinstance(value, list):
            if len(value) != 1:
                raise win.BuildError(f"Specify {key!r} exactly once")
            value = value[0]
        args[key] = value
    return argparse.Namespace(
        jobs=int(args["jobs"]),
        **{key.replace("-", "_"): Path(value).resolve() if value is not None else None
           for key, value in args.items() if key != "jobs"},
    )


def default_zlib_root():
    conda_prefix = os.environ.get("CONDA_PREFIX")
    return Path(conda_prefix or sys.base_prefix) / "Library"


def add_build_options(parser):
    parser.add_argument("--zig", type=Path,
                        default=ROOT.parent / ".build-tools/ziglang/zig.exe",
                        help="local Zig executable (default: ../.build-tools/ziglang/zig.exe)")
    parser.add_argument("--zig-lib-dir", type=Path, help="default: lib beside zig.exe")
    parser.add_argument("--zlib-root", type=Path, default=default_zlib_root(),
                        help="Windows x64 dynamic zlib prefix (default: the Python/Conda Library directory)")
    parser.add_argument("--minimap2-repo", type=Path, default=ROOT / "minimap2",
                        help=f"local Git repo containing minimap2 {win.MINIMAP2_VERSION}")
    parser.add_argument("--package-dir", type=Path, default=ROOT / "python_src/tgsgapcloser2",
                        help="directory containing the Python API (default: python_src/tgsgapcloser2)")
    parser.add_argument("--jobs", type=int, default=3, help="parallel compilation workers (default: 3)")


def copy_tree_files(source, target, suffixes):
    if not source.is_dir():
        raise win.BuildError(f"Source directory not found: {source}")
    for path in sorted(source.rglob("*")):
        relative = path.relative_to(source)
        if (path.is_file() and path.suffix in suffixes
                and not any(part.startswith(".") or part == "__pycache__" for part in relative.parts)):
            dest = target / relative
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(path, dest)


def compile_native(opt, scratch, source, bin_dir):
    env = {**os.environ, "ZIG_LOCAL_CACHE_DIR": str(scratch / "zig-cache")}
    if opt.zig_lib_dir is not None:
        env["ZIG_LIB_DIR"] = str(opt.zig_lib_dir)

    def run(args, *, cache=None):
        task_env = env if cache is None else {**env, "ZIG_LOCAL_CACHE_DIR": str(cache)}
        win.invoke(args, cwd=scratch, env=task_env)

    cc = [opt.zig, "cc", "-target", win.TARGET]
    cxx = [opt.zig, "c++", "-target", win.TARGET]
    flags = ["-O2", "-mcpu=baseline", "-I" + str(opt.zlib_root / "include")]
    c_flags = [*cc, *flags, "-msse2", "-DHAVE_KALLOC", "-DKSW_SSE2_ONLY"]
    # Apply this to dependencies as well: some shared code uses it to throw
    # errors rather than terminating the process hosting the ctypes library.
    cpp_flags = [*cxx, *flags, "-std=c++11", "-DTGS_NO_STAGE_MAIN", "-I" + str(source)]
    sources = (MM_MAIN, *MM_SOURCES, *NATIVE_SOURCES)
    for name in sources:
        win.require_file(source / name)

    def compile_one(name):
        obj = (scratch / "obj" / name).with_suffix(".o")
        obj.parent.mkdir(parents=True, exist_ok=True)
        cache = scratch / "zig-cache" / Path(name).with_suffix("")
        run([*(c_flags if name.endswith(".c") else cpp_flags), "-c", source / name, "-o", obj],
            cache=cache)
        return obj

    with ThreadPoolExecutor(max_workers=opt.jobs) as pool:
        objects = dict(zip(sources, pool.map(compile_one, sources)))
    minimap2_lib = scratch / "libminimap2.a"
    run([opt.zig, "ar", "rcs", minimap2_lib, *(objects[name] for name in MM_SOURCES)])
    zlib = opt.zlib_root / "lib/zlib.lib"
    mapper = bin_dir / "minimap2.exe"
    core = bin_dir / "tgs_core.dll"
    run([*cc, objects[MM_MAIN], minimap2_lib, zlib, "-lwinpthread", "-o", mapper])
    run([*cxx, "-shared", *(objects[name] for name in NATIVE_SOURCES), minimap2_lib, zlib,
         "-lwinpthread", "-o", core])
    return [core, mapper]


def stage_licenses(opt, source, dist_info, project):
    destination = dist_info / "licenses"
    third_party = destination / "third-party"
    third_party.mkdir(parents=True)
    for name in project["license-files"]:
        shutil.copyfile(win.require_file(ROOT / name), destination / name)
    shutil.copyfile(win.require_file(source / "minimap2/LICENSE.txt"), third_party / "minimap2.txt")
    zlib_header = win.require_file(opt.zlib_root / "include/zlib.h").read_text(encoding="latin-1")
    zlib_notice = zlib_header.split("*/", 1)[0]
    if "Copyright" not in zlib_notice:
        raise win.BuildError("Missing zlib copyright notice at the start of zlib.h")
    (third_party / "zlib.txt").write_text(zlib_notice + "*/\n", encoding="latin-1")
    zig_lib = opt.zig_lib_dir or opt.zig.parent / "lib"
    for lib in ("libcxx", "libcxxabi", "libunwind"):
        shutil.copyfile(win.require_file(zig_lib / lib / "LICENSE.TXT"), third_party / f"{lib}.txt")
    mingw = zig_lib / "libc/mingw"
    shutil.copyfile(win.require_file(mingw / "COPYING"), third_party / "mingw-w64.txt")
    notices = set()
    for path in (mingw / "winpthreads").glob("*"):
        if path.suffix in {".c", ".h"}:
            first = path.read_text(encoding="latin-1").split("*/", 1)[0]
            if first.startswith("/*") and "Copyright" in first:
                notices.add(first + "*/")
    if not notices:
        raise win.BuildError(f"Missing winpthreads license notices under {mingw}")
    (third_party / "winpthreads.txt").write_text("\n\n".join(sorted(notices)) + "\n", encoding="latin-1")
    return sorted(path.relative_to(destination).as_posix() for path in destination.rglob("*") if path.is_file())


def write_metadata(dist_info, project, licenses):
    rows = ["Metadata-Version: 2.4", f'Name: {project["name"]}', f'Version: {project["version"]}',
            f'Summary: {project["description"]}', f'Requires-Python: {project["requires-python"]}']
    rows.extend(f"License-File: {name}" for name in licenses)
    (dist_info / "METADATA").write_bytes(("\n".join(rows) + "\n\n").encode("utf-8"))
    (dist_info / "WHEEL").write_bytes(
        f"Wheel-Version: 1.0\nGenerator: build_python_wheel\nRoot-Is-Purelib: false\nTag: {TAG}\n".encode("ascii"))
    scripts = ["[console_scripts]", *(f"{name} = {entry}" for name, entry in project["scripts"].items())]
    (dist_info / "entry_points.txt").write_bytes(("\n".join(scripts) + "\n").encode("utf-8"))


def write_wheel(staged, dist_info, target):
    record = io.StringIO(newline="")
    writer = csv.writer(record, lineterminator="\n")
    with zipfile.ZipFile(target, "x", compression=zipfile.ZIP_DEFLATED) as bundle:
        files = (path for path in staged.rglob("*") if path.is_file())
        for path in sorted(files, key=lambda path: (path.is_relative_to(dist_info), path.as_posix())):
            name = path.relative_to(staged).as_posix()
            data = path.read_bytes()
            digest = base64.urlsafe_b64encode(sha256(data).digest()).rstrip(b"=").decode("ascii")
            writer.writerow((name, f"sha256={digest}", len(data)))
            bundle.writestr(zipfile.ZipInfo(name), data, compress_type=zipfile.ZIP_DEFLATED)
        name = f"{dist_info.name}/RECORD"
        writer.writerow((name, "", ""))
        bundle.writestr(zipfile.ZipInfo(name), record.getvalue(), compress_type=zipfile.ZIP_DEFLATED)


def build(project, opt, output):
    if os.name != "nt":
        raise win.BuildError("This wheel builder supports Windows x64 only; it does not produce Linux wheels")
    if opt.jobs < 1:
        raise win.BuildError("--jobs must be positive")
    if output.name != wheel_name(project) or not output.parent.is_dir():
        raise win.BuildError(f"Output must be named {wheel_name(project)} in an existing directory")
    if output.exists():
        raise win.BuildError(f"Output already exists: {output}")
    git = shutil.which("git")
    if not git:
        raise win.BuildError("git must be on PATH")
    win.require_file(opt.zig)
    for path in ("include/zlib.h", "include/zconf.h", "lib/zlib.lib", "bin/zlib.dll"):
        win.require_file(opt.zlib_root / path)
    with win.BuildWorkspace(ROOT.parent / ".build-tools/wheel-builds") as temp:
        scratch = Path(temp)
        source = scratch / "source"
        staged = scratch / "wheel"
        package = staged / project["name"]
        dist_info = staged / f'{project["name"]}-{project["version"]}.dist-info'
        for name in ("algorithm", "appcommon", "biocommon", "common", "main_src_ont"):
            copy_tree_files(ROOT / name, source / name, {".h", ".hpp", ".c", ".cpp"})
        for origin, destination in ((opt.package_dir, package), (ROOT / "refactor", package / "_workflow")):
            win.require_file(origin / "__init__.py")
            copy_tree_files(origin, destination, {".py"})
        win.require_file(package / "cli.py")
        win.snapshot_minimap2(git, opt.minimap2_repo, source / "minimap2")
        licenses = stage_licenses(opt, source, dist_info, project)
        bin_dir = package / "_bin"
        bin_dir.mkdir()
        binaries = compile_native(opt, scratch, source, bin_dir)
        runtime = win.collect_dependencies(opt, package, binaries, "shared")
        win.require_file(bin_dir / "zlib.dll")
        if runtime:
            with (package / "BUILD-INFO.txt").open("a", encoding="utf-8") as build_info:
                build_info.write("\nInstall the Microsoft Visual C++ v14 Redistributable (x64) if needed.\n")
        write_metadata(dist_info, project, licenses)
        wheel = scratch / output.name
        write_wheel(staged, dist_info, wheel)
        with wheel.open("rb") as src, output.open("xb") as dst:
            try:
                shutil.copyfileobj(src, dst)
                dst.flush()
            except BaseException:
                dst.close()
                output.unlink()
                raise
    return output.name


def build_wheel(wheel_directory, config_settings=None, metadata_directory=None):
    """PEP 517 hook. Supply tools via -Czig=... and -Czlib-root=... if needed."""
    project = project_metadata()
    return build(project, options(config_settings), Path(wheel_directory).resolve() / wheel_name(project))


def main():
    project = project_metadata()
    parser = argparse.ArgumentParser(description=__doc__)
    add_build_options(parser)
    parser.add_argument("--output", type=Path, required=True, metavar="DIR_OR_WHEEL",
                        help=f"existing output directory or the full path to a new {wheel_name(project)}")
    opt = parser.parse_args()
    output = opt.output.resolve()
    if output.is_dir():
        output /= wheel_name(project)
    try:
        settings = {key.replace("_", "-"): value for key, value in vars(opt).items() if key != "output"}
        build(project, options(settings), output)
    except (OSError, ValueError, win.BuildError, subprocess.CalledProcessError, zipfile.BadZipFile) as exc:
        parser.exit(1, f"Build failed: {exc}\n")
    print(f"Created {output} (no packaged binaries executed)", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
