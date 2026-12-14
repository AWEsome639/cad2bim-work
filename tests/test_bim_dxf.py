"""Synthetic tests for bim_v3/bim_v12/dxf2ifc_layer pure helpers.

Run from repo root: python3 tests/test_bim_dxf.py
ezdxf is stubbed when absent: these tests cover classification, origin,
polyline extraction and clip-limit units only, NOT real DXF rendering.
"""
import os
import sys
import types
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
try:
    import ezdxf  # noqa: F401
except ImportError:
    fake = types.ModuleType("ezdxf")
    fake.readfile = lambda p: (_ for _ in ()).throw(FileNotFoundError(p))
    for sub in ("addons", "addons.drawing", "addons.drawing.matplotlib"):
        m = types.ModuleType("ezdxf." + sub)
        sys.modules["ezdxf." + sub] = m
    sys.modules["ezdxf.addons.drawing"].RenderContext = object
    sys.modules["ezdxf.addons.drawing"].Frontend = object
    sys.modules["ezdxf.addons.drawing.matplotlib"].MatplotlibBackend = object
    sys.modules["ezdxf"] = fake

import numpy as np  # noqa: E402
import bim_v3  # noqa: E402
import bim_v12  # noqa: E402
import dxf2ifc_layer as dxf  # noqa: E402


def test_cls_boundaries():
    assert bim_v12.cls(0, 0, 3001, 0) == "beam"
    assert bim_v12.cls(0, 0, 3000, 0) == "wall"
    assert bim_v12.cls(0, 0, 400, 0) == "wall"
    assert bim_v12.cls(0, 0, 399, 0) == "column"
    assert bim_v12.cls(0, 0, 0, 0) == "column"


def test_origin_uses_both_endpoints():
    b = np.array([[5000.0, 4000.0, 1000.0, 2000.0]])
    assert bim_v3.origin_of(b) == (1000.0, 2000.0)


class _Ent:
    def __init__(self, t, **kw):
        self._t = t
        self.__dict__.update(kw)
    def dxftype(self):
        return self._t


def test_polys_of_closed_lwpolyline():
    ent = _Ent("LWPOLYLINE", closed=True,
               get_points=lambda: [(0, 0), (400, 0), (400, 400), (0, 400)])
    pts = dxf.polys_of(ent)[0]
    assert pts[0] == pts[-1] and len(pts) == 5


def test_polys_of_polyline():
    class V:
        def __init__(self, x, y):
            self.dxf = types.SimpleNamespace(location=types.SimpleNamespace(x=x, y=y))
    ent = _Ent("POLYLINE", is_closed=False, vertices=[V(0, 0), V(1000, 0)])
    assert dxf.polys_of(ent) == [[(0.0, 0.0), (1000.0, 0.0)]]


def test_clip_limit_units():
    os.environ.pop("CLIP_M", None)
    assert dxf.clip_limit(1.0, True) == 30000.0      # mm coords: 30 m
    assert dxf.clip_limit(0.001, True) == 30.0       # metre coords: 30 m
    assert dxf.clip_limit(1.0, False) > 1e9          # no origin: no clip
    os.environ["CLIP_M"] = "10"
    try:
        assert dxf.clip_limit(1.0, True) == 10000.0
    finally:
        del os.environ["CLIP_M"]


if __name__ == "__main__":
    for name, fn in sorted(dict(globals()).items()):
        if name.startswith("test_"):
            fn()
            print("ok", name)
    print("ALL CHECKS PASSED")
