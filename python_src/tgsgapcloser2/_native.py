"""Private ctypes bridge; importing the package does not load native code."""

from contextlib import nullcontext
import ctypes as ct
from functools import lru_cache
import os
from pathlib import Path
import threading

from ._workflow.process import PipelineError

BIN_DIR = Path(__file__).resolve().parent / "_bin"
_NATIVE_LOCK = threading.Lock()  # minimap2 overlap verification uses process-global state.
_P = ct.c_char_p
_I = ct.c_int
_READ = ct.CFUNCTYPE(_I, ct.POINTER(ct.c_char), _I)
_SIGNATURES = {
    "split": (_P, _P),
    "prepare_paf": (_P, _P),
    "prepare_stream": (_READ, _P),
    "select": (_P, _P, _P, _P, _I, _I, _I, _P),
    "fill": (_P, _P, _P, _P, _I, ct.c_float, _I, _P),
    "generate": (_P, _P, _P, _P),
}


@lru_cache(maxsize=1)
def _library():
    if os.name != "nt":
        raise PipelineError("This release bundles a native library only for Windows x64")
    path = BIN_DIR / "tgs_core.dll"
    try:
        # Windows' safe loader search includes the loaded DLL's own directory.
        core = ct.CDLL(str(path), winmode=0x1100)
        core.tgs_abi_version.argtypes = []
        core.tgs_abi_version.restype = _I
        if core.tgs_abi_version() != 1:
            raise PipelineError(f"Incompatible TGS native ABI: {path}")
        for name, types in _SIGNATURES.items():
            function = getattr(core, "tgs_" + name)
            function.argtypes = [*types, ct.POINTER(ct.c_char), ct.c_size_t]
            function.restype = _I
    except (OSError, AttributeError) as exc:
        raise PipelineError(f"Cannot load {path}; verify Windows x64 and the Microsoft Visual C++ x64 runtime: {exc}") from exc
    return core


def _path_bytes(path):
    value = os.fspath(path)
    if "\0" in value:
        raise PipelineError(f"NUL is not valid in a native file path: {value!r}")
    # The existing C++ streams and gzopen use Windows narrow-path APIs.
    try:
        encoded = value.encode("mbcs") if os.name == "nt" else os.fsencode(value)
        if os.name != "nt" or encoded.decode("mbcs") == value:
            return encoded
    except UnicodeError:
        pass
    raise PipelineError(f"Windows ANSI code page cannot represent this native file path: {value!r}")


def call(stage, *args):
    function = getattr(_library(), "tgs_" + stage)
    values = [_path_bytes(value) if kind is _P else value
              for kind, value in zip(_SIGNATURES[stage], args, strict=True)]
    error = ct.create_string_buffer(8192)
    lock = nullcontext() if stage in ("prepare_paf", "prepare_stream") else _NATIVE_LOCK
    with lock:
        failed = function(*values, error, len(error))
    if failed:
        message = error.value.decode("mbcs" if os.name == "nt" else "utf-8", errors="replace")
        raise PipelineError(f"{stage}: {message or 'native stage failed'}")


def prepare_stream(source, output):
    # One fixed-size native buffer; no raw PAF file and no Python work per row.
    interrupted = None

    @_READ
    def read(address, capacity):
        nonlocal interrupted
        try:
            buffer = (ct.c_char * capacity).from_address(ct.addressof(address.contents))
            return source.readinto(buffer)
        except BaseException as exc:
            interrupted = exc
            return -1

    try:
        call("prepare_stream", read, output)
    except PipelineError:
        if interrupted is None:
            raise
        raise interrupted
