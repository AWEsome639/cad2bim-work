"""Structural smoke tests for ifc_writer.build (stdlib only, no ifcopenshell).

Run from repo root: python3 -m pytest tests/test_ifc_writer.py
or plain:           python3 tests/test_ifc_writer.py

These assert the STEP text structure only (header/schema, spatial
hierarchy, one entity per element, containment relation). They do NOT
validate IFC semantics with a real parser.
"""
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from ifc_writer import build  # noqa: E402

SPEC = {
    "storey_h": 3000,
    "elements": [
        {"type": "slab", "poly": [[0, 0], [6000, 0], [6000, 4000], [0, 4000]],
         "t": 150, "z": 0},
        {"type": "wall", "p1": [0, 0], "p2": [6000, 0], "h": 2800, "t": 200},
        {"type": "column", "xy": [6000, 4000], "w": 400, "d": 400},
        {"type": "beam", "p1": [0, 2000], "p2": [6000, 2000], "z": 2500},
    ],
}


def test_header_and_hierarchy():
    out = build(SPEC)
    assert out.startswith("ISO-10303-21;")
    assert "FILE_SCHEMA(('IFC4'));" in out
    assert out.rstrip().endswith("END-ISO-10303-21;")
    for entity in ("IFCPROJECT", "IFCSITE", "IFCBUILDING", "IFCBUILDINGSTOREY"):
        assert out.count(entity + "(") == 1, entity
    assert out.count("IFCRELAGGREGATES(") == 3


def test_one_entity_per_element():
    out = build(SPEC)
    assert out.count("IFCSLAB(") == 1
    assert out.count("IFCWALL(") == 1
    assert out.count("IFCCOLUMN(") == 1
    assert out.count("IFCBEAM(") == 1
    assert out.count("IFCPRODUCTDEFINITIONSHAPE(") == 4
    assert out.count("IFCRELCONTAINEDINSPATIALSTRUCTURE(") == 1


def test_entity_ids_unique_and_references_resolve():
    out = build(SPEC)
    defined = [int(m) for m in re.findall(r"^#(\d+)=", out, re.M)]
    assert defined == list(range(1, len(defined) + 1))
    referenced = {int(m) for m in re.findall(r"#(\d+)", out)}
    assert referenced <= set(defined)


def test_empty_and_degenerate_elements():
    out = build({"elements": []})
    assert "IFCRELCONTAINEDINSPATIALSTRUCTURE" not in out
    # zero-length wall/beam are skipped, not emitted
    out = build({"elements": [
        {"type": "wall", "p1": [0, 0], "p2": [0, 0]},
        {"type": "beam", "p1": [1, 1], "p2": [1, 1]},
    ]})
    assert "IFCWALL(" not in out and "IFCBEAM(" not in out


def test_degenerate_dimensions_and_slab_polys_skipped():
    out = build({"elements": [
        {"type": "wall", "p1": [0, 0], "p2": [1000, 0], "t": 0},
        {"type": "wall", "p1": [0, 0], "p2": [1000, 0], "h": -2800},
        {"type": "column", "xy": [0, 0], "w": 0, "d": 400},
        {"type": "beam", "p1": [0, 0], "p2": [1000, 0], "w": 300, "h": 0},
        {"type": "slab", "poly": []},
        {"type": "slab", "poly": [[0, 0], [1000, 0]]},
        {"type": "slab", "poly": [[0, 0], [1000, 0], [2000, 0]]},  # collinear
        {"type": "slab", "poly": [[0, 0], [1000, 0], [1000, 1000]], "t": 0},
        {"type": "wall", "p1": [float("nan"), 0], "p2": [1000, 0]},
    ]})
    for entity in ("IFCWALL(", "IFCCOLUMN(", "IFCBEAM(", "IFCSLAB("):
        assert entity not in out, entity
    assert "(nan" not in out.lower() and ",nan" not in out.lower()
    # a closing duplicate point is normalised, not emitted twice
    out = build({"elements": [
        {"type": "slab", "poly": [[0, 0], [1000, 0], [1000, 1000], [0, 0]]}]})
    assert out.count("IFCSLAB(") == 1
    assert out.count("IFCCARTESIANPOINT((0.000,0.000))") == 1


def test_unknown_element_type_raises():
    try:
        build({"elements": [{"type": "door", "xy": [0, 0]}]})
    except ValueError:
        pass
    else:
        raise AssertionError("unknown element type must not be dropped silently")


def test_beam_extrudes_along_its_axis():
    # Beam along +X: placement Axis (local Z) must be the beam direction
    # (1,0,0) with RefDirection up, extruded depth = beam length, and the
    # placement origin at mid-height z + h/2 (z=2500, h=500 -> 2750).
    out = build({"elements": [
        {"type": "beam", "p1": [0, 2000], "p2": [6000, 2000], "z": 2500}]})
    assert "IFCDIRECTION((1.000,0.000,0.000))" in out
    assert "IFCCARTESIANPOINT((0.000,2000.000,2750.000))" in out
    assert ",6000.0)" in out  # IFCEXTRUDEDAREASOLID depth = length


if __name__ == "__main__":
    test_header_and_hierarchy()
    test_one_entity_per_element()
    test_entity_ids_unique_and_references_resolve()
    test_empty_and_degenerate_elements()
    test_degenerate_dimensions_and_slab_polys_skipped()
    test_unknown_element_type_raises()
    test_beam_extrudes_along_its_axis()
    print("ALL CHECKS PASSED")
