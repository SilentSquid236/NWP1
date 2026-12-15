"""
Build and load the Fortran kernels of the Voronoi core (src/voronoi/fortran/).

The library is compiled with the machine's own gfortran the first time it is
needed and cached by the hash of every source, the flags and the compiler
name, as ckernels.load() does for voronoi_kernels.c; nothing is installed.
The NumPy and C paths stay the reference; each Fortran piece is tested
against them (test_fkernels.py, test_v4h.py, ...).

    import fkernels
    lib = fkernels.load()

Environment:
    NWP_GFORTRAN  compiler (default gfortran)
    NWP_VK_SRC    source directory (default: fortran/ beside this file)
    NWP_VK_CACHE  build cache (default <tempdir>/nwp1_vkbuild)

Arrays go to Fortran as NumPy stores them, C-contiguous, so a NumPy (nz, n)
array is a(n, nz) in Fortran. f64() and idx1() make that form; ptr() refuses
anything else rather than let Fortran read the wrong memory.
"""
import ctypes
import hashlib
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

# compile order: modules before the code that uses them
ORDER = ["vk_kinds.f90", "vk_winds.f90", "vk_physics.f90", "vk_ops.f90",
         "vk_tend.f90", "vk_small.f90", "vk_step.f90", "vk_api.f90"]
# -ffp-contract=off as the C kernels: no fused multiply-add, so the Fortran
# can match NumPy and C to the last bit where the order of operations does.
FLAGS = ["-O3", "-march=native", "-fopenmp", "-ffp-contract=off",
         "-fno-range-check", "-std=f2008", "-fimplicit-none"]


class Unavailable(RuntimeError):
    """No working gfortran, or the build failed."""


def _src_dir():
    return Path(os.environ.get("NWP_VK_SRC", Path(__file__).with_name("fortran")))


def _sources():
    d = _src_dir()
    files = [d / n for n in ORDER if (d / n).exists()]
    extra = sorted(set(p.name for p in d.glob("*.f90")) - set(ORDER))
    if extra:
        raise Unavailable(f"fortran sources not in fkernels.ORDER: {extra}")
    return files


def _compiler():
    return os.environ.get("NWP_GFORTRAN", "gfortran")


def _flags():
    return FLAGS + ([] if sys.platform == "win32" else ["-fPIC"])


def library_path():
    """Where the library for the current sources, flags and compiler lives."""
    h = hashlib.sha1()
    for p in _sources():
        h.update(p.name.encode() + b"\0" + p.read_bytes() + b"\0")
    h.update(" ".join(_flags() + [_compiler()]).encode())
    cache = Path(os.environ.get("NWP_VK_CACHE",
                                Path(tempfile.gettempdir()) / "nwp1_vkbuild"))
    suffix = ".dll" if sys.platform == "win32" else ".so"
    return cache / f"libvkf_{h.hexdigest()[:12]}{suffix}"


_loaded = {}


def _build(out):
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as mod:
        tmp = out.with_name(out.name + f".{os.getpid()}.tmp")
        cmd = [_compiler(), *_flags(), "-shared", "-J", mod,
               *map(str, _sources()), "-o", str(tmp)]
        try:
            r = subprocess.run(cmd, capture_output=True, text=True)
        except OSError as e:
            raise Unavailable(f"no usable gfortran ({cmd[0]}): {e}") from None
        if r.returncode:
            raise Unavailable(f"gfortran build failed:\n{' '.join(cmd)}\n"
                              f"{r.stderr[-3000:]}")
        os.replace(tmp, out)


def load(fresh=False):
    """The compiled library, built on first use. fresh=True ignores the
    per-process cache (the on-disk cache still applies)."""
    out = library_path()
    if not fresh and str(out) in _loaded:
        return _loaded[str(out)]
    if not out.exists():
        _build(out)
    lib = ctypes.CDLL(str(out))
    lib.vkf_version.restype = ctypes.c_int
    lib.vkf_set_threads.restype = ctypes.c_int
    lib.vkf_set_threads.argtypes = [ctypes.c_int]
    _loaded[str(out)] = lib
    return lib


def set_threads(lib, threads):
    """OpenMP threads for later calls; returns the number in effect."""
    return lib.vkf_set_threads(int(threads) if threads else 0)


def set_constants(lib):
    from constants import RD, P0, KAPPA, G0, CP
    D = ctypes.c_double
    lib.vkf_constants(D(RD), D(P0), D(KAPPA), D(G0), D(CP))


# ---- arrays -----------------------------------------------------------------
_D = ctypes.POINTER(ctypes.c_double)
_L = ctypes.POINTER(ctypes.c_int64)
_U8 = ctypes.POINTER(ctypes.c_uint8)


def f64(a):
    """a as C-contiguous float64; the same object when it already is."""
    return np.ascontiguousarray(a, dtype=np.float64)


def idx1(a):
    """A 0-based NumPy index table as 1-based int64 for Fortran; negative
    (padding / missing) entries become 0."""
    a = np.asarray(a)
    return np.ascontiguousarray(np.where(a < 0, 0, a + 1), dtype=np.int64)


def u8(a):
    return np.ascontiguousarray(a, dtype=np.uint8)


def ptr(a):
    """ctypes pointer to a C-contiguous float64, int64 or uint8 array;
    ValueError for anything else."""
    if not isinstance(a, np.ndarray) or not a.flags.c_contiguous:
        raise ValueError("ptr() needs a C-contiguous ndarray")
    t = {np.dtype(np.float64): _D, np.dtype(np.int64): _L,
         np.dtype(np.uint8): _U8}.get(a.dtype)
    if t is None:
        raise ValueError(f"ptr() does not take dtype {a.dtype}")
    return a.ctypes.data_as(t)
