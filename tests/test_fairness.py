"""Synthetic smoke test for the fairness module + apertures fallback.

Run from the repository root:  python3 tests/test_fairness.py
ifcopenshell is stubbed (only what score imports at module level); numpy and
scipy are real. This verifies import wiring and the fairness functions on
small synthetic arrays -- it does NOT verify IFC extraction or real scoring.
"""
import sys, types, tempfile
from pathlib import Path
import numpy as np

target = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(target))

# --- minimal ifcopenshell stub (import-time surface of score*.py only) ---
ifc = types.ModuleType("ifcopenshell")
ifc.Error = type("Error", (Exception,), {})
ifc.open = lambda p: (_ for _ in ()).throw(ifc.Error("stub"))
geom = types.ModuleType("ifcopenshell.geom"); geom.settings = object
util = types.ModuleType("ifcopenshell.util")
element = types.ModuleType("ifcopenshell.util.element")
element.get_predefined_type = lambda e: None
ifc.geom, ifc.util, util.element = geom, util, element
sys.modules.update({"ifcopenshell": ifc, "ifcopenshell.geom": geom,
                    "ifcopenshell.util": util, "ifcopenshell.util.element": element})

import fairness
score_name = "score002" if (target / "score002.py").exists() else "score"
score = __import__(score_name)
print(f"import fairness OK from {fairness.__file__}")
print(f"import {score_name} OK (ifcopenshell stubbed)")

# every name score imports must exist and be the same object fairness exposes
for name in ["Occupancy", "aperture_record", "normalize_aperture",
             "parallel_support", "railing_hits", "supported_hits"]:
    assert getattr(score, name) is getattr(fairness, name), name
print("score's 6 fairness imports resolve to fairness module objects")

# aperture_record: 1m x 2.1m plane at y=0.1, vertices spanning y in [0, 0.2]
plane = np.array([[0., 0.1, 0.], [1., 0.1, 0.], [1., 0.1, 2.1], [0., 0.1, 2.1]])
verts = np.array([[0., 0., 0.], [1., 0.2, 2.1]])
rec = fairness.aperture_record(verts, plane)
assert rec.shape == (9,) and np.allclose(rec[:3], [0.5, 0.1, 1.05]), rec
print("aperture_record ->", np.round(rec, 3))

# parallel_support: wall record parallel to opening, depth y in [0, 0.2]
wall = rec.copy(); wall[7], wall[8] = 0.0, 0.2
depth = fairness.parallel_support(rec, [wall])
assert depth is not None and np.allclose(sorted(depth), [0.0, 0.2]), depth
print("parallel_support ->", depth)

# normalize_aperture: plane already inside admissible depth -> unchanged-ish
moved = fairness.normalize_aperture(plane.copy(), rec.reshape(1, 9), grid=0.05)
assert moved.shape == plane.shape
print("normalize_aperture -> shape", moved.shape, "max shift", float(np.abs(moved-plane).max()))

# Occupancy contains/touches
cells = np.array([[0,0,0],[1,0,0],[2,0,0]])
occ = fairness.Occupancy(cells)
assert occ.contains(cells).all() and not occ.contains(np.array([[9,9,9]]))[0]
assert occ.touches(np.array([[3,0,0]]))[0]
print("Occupancy.contains/touches OK")

# supported_hits: connected patch anchored by one hit becomes all hits
hit = np.array([True, False, False])
out = fairness.supported_hits(cells.copy(), hit.copy(), [(occ, occ)])
assert out.all(), out
print("supported_hits ->", out)

# railing_hits: missing middle cell bridged by two occupied endpoints
hit2 = fairness.railing_hits(np.array([[1.,0,0]]), np.array([[0.,0,0],[2.,0,0]]),
                             np.array([False]), gap_cells=1, tolerance=0.1)
assert hit2[0], hit2
print("railing_hits ->", hit2)

# apertures_path fallback (patched score only)
with tempfile.TemporaryDirectory() as d:
    d = Path(d)
    try:
        score.apertures_path(d); raise AssertionError("should have raised")
    except FileNotFoundError as e:
        print("apertures_path(empty) -> FileNotFoundError:", e)
    (d / "apertures002.npz").touch()
    assert score.apertures_path(d).name == "apertures002.npz"
    print("apertures_path(suffixed only) -> apertures002.npz")
    (d / "apertures.npz").touch()
    assert score.apertures_path(d).name == "apertures.npz"
    print("apertures_path(both) -> apertures.npz (exact preferred)")

# empty / degenerate inputs must not crash or produce NaN records
empty = np.empty((0, 3), np.int32)
assert not fairness.Occupancy(empty).contains(cells).any()
assert not fairness.Occupancy(cells).contains(empty).any()
assert not fairness.CellIndex(empty).contains(cells).any()
try:
    fairness.aperture_record(verts, np.zeros((4, 3)))
    raise AssertionError("zero-width plane should raise")
except ValueError:
    pass
deg = np.zeros((4, 3))
assert np.array_equal(fairness.normalize_aperture(deg, rec.reshape(1, 9), 0.05), deg)
print("empty/degenerate fairness inputs OK")

print("ALL CHECKS PASSED")
