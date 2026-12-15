"""
Task 1 of the Fortran core plan (docs/superpowers/plans/
2026-12-15-voronoi-fortran-core.md): fkernels builds and loads the Fortran
library, rebuilds when a source changes, fails loudly without gfortran, and
hands arrays to Fortran only in the form Fortran expects.

    python test_fkernels.py          # exit 0 when every test passes
"""
import os
import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np

import fkernels


def test_build_and_version():
    lib = fkernels.load()
    assert lib.vkf_version() == 1


def test_rebuild_on_edit():
    src = Path(fkernels.__file__).with_name("fortran")
    with tempfile.TemporaryDirectory() as d:
        dst = Path(d) / "fortran"
        shutil.copytree(src, dst)
        old = os.environ.get("NWP_VK_SRC")
        os.environ["NWP_VK_SRC"] = str(dst)
        try:
            a = fkernels.library_path()
            api = dst / "vk_api.f90"
            api.write_text(api.read_text() + "\n! edited by test_rebuild_on_edit\n")
            b = fkernels.library_path()
            assert a != b, (a, b)
            assert fkernels.load().vkf_version() == 1
        finally:
            if old is None:
                os.environ.pop("NWP_VK_SRC")
            else:
                os.environ["NWP_VK_SRC"] = old


def test_missing_compiler():
    old = os.environ.get("NWP_GFORTRAN")
    with tempfile.TemporaryDirectory() as d:
        os.environ["NWP_GFORTRAN"] = "/nonexistent/gfortran"
        os.environ["NWP_VK_CACHE"] = d          # empty cache: must build
        try:
            fkernels.load(fresh=True)
        except RuntimeError as e:
            assert "gfortran" in str(e), str(e)
        else:
            raise AssertionError("load() without a compiler did not raise")
        finally:
            os.environ.pop("NWP_VK_CACHE")
            if old is None:
                os.environ.pop("NWP_GFORTRAN")
            else:
                os.environ["NWP_GFORTRAN"] = old


def test_f64_forms():
    base = np.arange(12.0).reshape(3, 4)
    for a in (base.astype(np.float32), base.T, base[-1:], base[:, ::2]):
        b = fkernels.f64(a)
        assert b.dtype == np.float64 and b.flags.c_contiguous
        assert np.array_equal(b, np.asarray(a, dtype=np.float64))
    same = np.ascontiguousarray(base)
    assert fkernels.f64(same) is same            # no copy when already right
    try:
        fkernels.ptr(base.T)
    except ValueError:
        pass
    else:
        raise AssertionError("ptr() accepted a non-contiguous array")


def test_idx1():
    a = np.array([[0, 3, -1], [2, -1, -1]])
    b = fkernels.idx1(a)
    assert b.dtype == np.int64 and b.flags.c_contiguous
    assert b.tolist() == [[1, 4, 0], [3, 0, 0]]


def main(names=None):
    tests = [(n, f) for n, f in sorted(globals().items())
             if n.startswith("test_") and callable(f) and (not names or n in names)]
    bad = 0
    for n, f in tests:
        try:
            f()
            print("PASS", n, flush=True)
        except Exception as e:                    # noqa: BLE001
            bad += 1
            print("FAIL", n, type(e).__name__, str(e)[:300], flush=True)
    print(f"{len(tests) - bad}/{len(tests)} passed")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
