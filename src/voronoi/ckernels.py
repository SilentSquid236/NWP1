"""
Build and load voronoi_kernels.c, and a TRiSK operator set that uses it.

The library is compiled with the machine's own gcc the first time it is
needed and cached by the hash of its source and flags (the pattern of
src/dynamics/cnh.py); nothing is installed. The NumPy operators remain the
reference; test_ckernels.py checks the compiled ones against them.

    from ckernels import CTRiSK          # drop-in for operators.TRiSK
    op = CTRiSK(mesh, threads=4)

Cache: $NWP_CBUILD if set, else <tempdir>/nwp1_cbuild.
"""
import ctypes
import hashlib
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

from operators import TRiSK
from regional import RegionalTRiSK

SRC = Path(__file__).with_name("voronoi_kernels.c")
FLAGS = ["-O3", "-march=native", "-fopenmp", "-ffp-contract=off", "-std=gnu99"]


class Unavailable(RuntimeError):
    """No working C compiler; the NumPy operators still work."""


def load():
    suffix = ".dll" if sys.platform == "win32" else ".so"
    flags = FLAGS + ([] if sys.platform == "win32" else ["-fPIC"])
    key = hashlib.sha1(SRC.read_bytes() + " ".join(flags).encode()).hexdigest()[:12]
    cache = Path(os.environ.get("NWP_CBUILD",
                                Path(tempfile.gettempdir()) / "nwp1_cbuild"))
    cache.mkdir(parents=True, exist_ok=True)
    out = cache / f"voronoi_kernels_{key}{suffix}"
    if not out.exists():
        tmp = out.with_name(out.name + f".{os.getpid()}.tmp")
        cmd = [os.environ.get("NWP_CC", "gcc"), *flags, "-shared", str(SRC),
               "-o", str(tmp)]
        try:
            r = subprocess.run(cmd, capture_output=True, text=True)
        except OSError as e:
            raise Unavailable(f"no usable C compiler ({cmd[0]}): {e}") from None
        if r.returncode:
            raise Unavailable(f"build failed:\n{' '.join(cmd)}\n{r.stderr[-2000:]}")
        os.replace(tmp, out)
    lib = ctypes.CDLL(str(out))
    lib.vk_set_threads.restype = ctypes.c_int
    return lib


_D = ctypes.POINTER(ctypes.c_double)
_I = ctypes.POINTER(ctypes.c_int)
_L = ctypes.POINTER(ctypes.c_int64)


def _d(a):
    assert a.dtype == np.float64 and a.flags.c_contiguous
    return a.ctypes.data_as(_D)


class _CMixin:
    def _c_init(self, threads):
        self.lib = load()
        if threads:
            self.lib.vk_set_threads(int(threads))
        self._eoe32 = np.ascontiguousarray(self.edgesOnEdge, dtype=np.int32)
        self._w = np.ascontiguousarray(self.weightsOnEdge)
        self._maxn = self._eoe32.shape[1]
        m = self.m
        self._cov = np.ascontiguousarray(m.cellsOnVertex, dtype=np.int64)
        self._kite = np.ascontiguousarray(m.kiteAreasOnVertex)
        self._atri = np.ascontiguousarray(m.areaTriangle)

    def perp_flux(self, u, q_edge):
        out = np.empty(len(self._w))
        F = np.ascontiguousarray(u, dtype=np.float64)
        q = np.ascontiguousarray(q_edge, dtype=np.float64)
        self.lib.vk_perp_flux(ctypes.c_int64(len(out)), ctypes.c_int(self._maxn),
                              self._eoe32.ctypes.data_as(_I), _d(self._w), _d(F),
                              _d(q), _d(out))
        return out

    def perp(self, u):
        out = np.empty(len(self._w))
        uu = np.ascontiguousarray(u, dtype=np.float64)
        self.lib.vk_perp(ctypes.c_int64(len(out)), ctypes.c_int(self._maxn),
                         self._eoe32.ctypes.data_as(_I), _d(self._w), _d(uu),
                         _d(out))
        return out

    def cell_to_vertex(self, h):
        out = np.empty(len(self._atri))
        hh = np.ascontiguousarray(h, dtype=np.float64)
        self.lib.vk_cell_to_vertex(ctypes.c_int64(len(out)),
                                   self._cov.ctypes.data_as(_L), _d(self._kite),
                                   _d(hh), _d(self._atri), _d(out))
        return out


class CTRiSK(_CMixin, TRiSK):
    def __init__(self, mesh, sign=1.0, threads=None):
        TRiSK.__init__(self, mesh, sign)
        self._c_init(threads)


class CRegionalTRiSK(_CMixin, RegionalTRiSK):
    def __init__(self, mesh, sign=1.0, threads=None):
        RegionalTRiSK.__init__(self, mesh, sign)
        self._c_init(threads)


# --- fused shallow-water tendency (test V3f) ---------------------------------
import swe                                         # noqa: E402
from regional import RegionalShallowWater          # noqa: E402


def _i32(a):
    return np.ascontiguousarray(a, dtype=np.int32)


class _CTendMixin:
    """Replaces ShallowWaterSphere.tendencies with vk_swe_tend. Needs a TRiSK
    operator object (NumPy or C) for its weights; mesh index tables are
    copied to int32 once."""

    def _ct_init(self, threads=None):
        m, op = self.m, self.op
        self.lib = load()
        if threads:
            self.lib.vk_set_threads(int(threads))
        self._t = dict(
            nEdgesOnCell=_i32(m.nEdgesOnCell), edgesOnCell=_i32(m.edgesOnCell),
            edgeSignOnCell=_i32(m.edgeSignOnCell),
            cellsOnEdge=_i32(m.cellsOnEdge), verticesOnEdge=_i32(m.verticesOnEdge),
            cellsOnVertex=_i32(m.cellsOnVertex), edgesOnVertex=_i32(m.edgesOnVertex),
            edgeSignOnVertex=_i32(m.edgeSignOnVertex),
            eoe=_i32(op.edgesOnEdge))
        self._f = dict(
            kite=np.ascontiguousarray(m.kiteAreasOnVertex),
            areaCell=np.ascontiguousarray(m.areaCell),
            areaTri=np.ascontiguousarray(m.areaTriangle),
            dc=np.ascontiguousarray(m.dcEdge), dv=np.ascontiguousarray(m.dvEdge),
            w=np.ascontiguousarray(op.weightsOnEdge),
            b=np.ascontiguousarray(self.b, dtype=np.float64),
            fv=np.ascontiguousarray(self.fv, dtype=np.float64))
        self._maxE = int(m.edgesOnCell.shape[1])
        self._maxn = int(op.edgesOnEdge.shape[1])
        self._work = dict(F=np.empty(m.nEdges), Bc=np.empty(m.nCells),
                          q=np.empty(m.nVertices), qe=np.empty(m.nEdges))

    def tendencies(self, h, u):
        m, t, f, wk = self.m, self._t, self._f, self._work
        h = np.ascontiguousarray(h, dtype=np.float64)
        u = np.ascontiguousarray(u, dtype=np.float64)
        dh = np.empty(m.nCells)
        du = np.empty(m.nEdges)
        I = lambda a: a.ctypes.data_as(_I)        # noqa: E731
        self.lib.vk_swe_tend(
            ctypes.c_int64(m.nCells), ctypes.c_int64(m.nEdges),
            ctypes.c_int64(m.nVertices), ctypes.c_int(self._maxE),
            ctypes.c_int(self._maxn),
            I(t["nEdgesOnCell"]), I(t["edgesOnCell"]), I(t["edgeSignOnCell"]),
            I(t["cellsOnEdge"]), I(t["verticesOnEdge"]), I(t["cellsOnVertex"]),
            I(t["edgesOnVertex"]), I(t["edgeSignOnVertex"]),
            _d(f["kite"]), _d(f["areaCell"]), _d(f["areaTri"]), _d(f["dc"]),
            _d(f["dv"]), I(t["eoe"]), _d(f["w"]), _d(h), _d(u), _d(f["b"]),
            _d(f["fv"]), ctypes.c_double(self.g), _d(wk["F"]), _d(wk["Bc"]),
            _d(wk["q"]), _d(wk["qe"]), _d(dh), _d(du))
        return dh, du


class CShallowWater(_CTendMixin, swe.ShallowWaterSphere):
    def __init__(self, mesh, op, threads=None, **kw):
        swe.ShallowWaterSphere.__init__(self, mesh, op, **kw)
        self._ct_init(threads)


class CRegionalShallowWater(_CTendMixin, RegionalShallowWater):
    def __init__(self, mesh, op, lbc, threads=None, **kw):
        RegionalShallowWater.__init__(self, mesh, op, lbc, **kw)
        self._ct_init(threads)
