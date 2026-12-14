"""Eight broad semantic occupancy clouds, symmetric coverage F1; no instance matching."""

import argparse
import json
import math
from pathlib import Path
import stat
import sys

import ifcopenshell
import ifcopenshell.geom
from ifcopenshell.util.element import get_predefined_type
import numpy as np
from scipy.spatial import cKDTree

from fairness import (
    Occupancy,
    aperture_record,
    normalize_aperture,
    parallel_support,
    railing_hits,
    supported_hits,
)

CATS = ["beam", "slab", "column", "wall", "door", "window", "stair", "railing"]
H = 0.05
MAX_ELEMENT_SPAN_M = 500
MAX_ELEMENT_VOXELS = 32_000_000
RAY_BATCH_SIZE = 262_144
MAX_RAY_EVENTS = 8_000_000


class InvalidSubmission(ValueError):
    """The submitted model is missing or cannot be read as IFC."""


def category(e):
    if e.is_a("IfcBuildingElementPart"):
        # Parts often carry the only physical representation of a typed assembly.
        for rel in e.Decomposes:
            parent = rel.RelatingObject
            if parent.is_a("IfcElement"):
                inherited = category(parent)
                if inherited:
                    return inherited
        return None
    if e.is_a("IfcSlab"):
        if (
            getattr(e, "PredefinedType", None) == "LANDING"
            or get_predefined_type(e) == "LANDING"
            or any(r.RelatingObject.is_a("IfcStair") for r in e.Decomposes)
        ):
            return "stair"
        return "slab"
    for t, c in [
        ("IfcBeam", "beam"),
        ("IfcColumn", "column"),
        ("IfcFooting", "slab"),
        ("IfcRoof", "slab"),
        ("IfcWall", "wall"),
        ("IfcDoor", "door"),
        ("IfcWindow", "window"),
        ("IfcCurtainWall", "window"),
        ("IfcStairFlight", "stair"),
        ("IfcRailing", "railing"),
    ]:
        if e.is_a(t):
            return c
    if e.is_a("IfcStair"):
        return "stair"
    return None


def geometry(e, settings):
    sh = ifcopenshell.geom.create_shape(settings, e)
    return np.array(sh.geometry.verts).reshape(-1, 3), np.array(
        sh.geometry.faces
    ).reshape(-1, 3)


def product_geometry(e, settings):
    if e.is_a("IfcDoor") or e.is_a("IfcWindow"):
        # Prefer the actual opening extent; when absent, use the submitted body.
        fills = getattr(e, "FillsVoids", ())
        if fills:
            try:
                return geometry(fills[0].RelatingOpeningElement, settings)
            except (RuntimeError, ValueError):
                pass
    if not (e.is_a("IfcCurtainWall") or e.is_a("IfcRailing")):
        return geometry(e, settings) if e.Representation else None

    # A parent body may be only the top rail; use the full decomposed assembly.
    vertices, faces = [], []
    offset = 0
    pending, seen = [e], set()
    while pending:
        part = pending.pop()
        if part.id() in seen:
            continue
        seen.add(part.id())
        for rel in (*getattr(part, "IsDecomposedBy", ()), *getattr(part, "IsNestedBy", ())):
            pending.extend(rel.RelatedObjects)
        reps = getattr(getattr(part, "Representation", None), "Representations", ())
        if not any((r.RepresentationIdentifier or "").lower() != "axis" for r in reps):
            continue
        try:
            v, f = geometry(part, settings)
        except (RuntimeError, ValueError):
            continue
        if len(f):
            vertices.append(v)
            faces.append(f + offset)
            offset += len(v)
    return (np.concatenate(vertices), np.concatenate(faces)) if faces else None


def in_assembly(e):
    parents = [r.RelatingObject for r in (*e.Decomposes, *getattr(e, "Nests", ()))]
    seen = set()
    while parents:
        parent = parents.pop()
        if parent.is_a("IfcCurtainWall") or parent.is_a("IfcRailing"):
            # The assembly owns same-class pieces. An independently classified
            # product (e.g. a door in a curtain wall) also retains its own label.
            return category(e) in (None, category(parent))
        if parent.id() not in seen:
            seen.add(parent.id())
            parents.extend(r.RelatingObject for r in (*parent.Decomposes, *getattr(parent, "Nests", ())))
    return False


def check_voxel_extent(vertices):
    if not len(vertices) or not np.isfinite(vertices).all():
        raise ValueError("empty or non-finite geometry")
    # Occupied cells use signed int32 indices after subtracting the grid origin.
    if np.abs(vertices).max() >= (np.iinfo(np.int32).max - 1) * H:
        raise ValueError("coordinates outside the voxel index range")
    span = np.ptp(vertices, axis=0)
    if span.max() > MAX_ELEMENT_SPAN_M:
        raise ValueError("element span exceeds 500 m; check IFC length units")


def _interior_voxels(v, f, remaining):
    # Ray parity per solid, not across separately overlapping objects.
    # Cast along the longest bbox direction to minimize cross-section grid size.
    size = np.ptp(v, axis=0)
    axis = int(np.argmax(size))
    order = [i for i in range(3) if i != axis] + [axis]
    v = v[:, order]
    tri = v[f]
    lo = v.min(0)
    hi = v.max(0)
    xy = []
    for k in range(2):
        ids = np.arange(
            math.ceil(lo[k] / H - 0.5 - 1e-7), math.floor(hi[k] / H - 0.5 + 1e-7) + 1
        )
        coords = (ids + 0.5) * H
        if not len(ids):
            ids = np.array([math.floor((lo[k] + hi[k]) / 2 / H)])
            coords = np.array([(lo[k] + hi[k]) / 2])
        xy.append((ids, coords))
    ids0, xs = xy[0]
    ids1, ys = xy[1]
    events = {}
    event_count = 0
    for t in tri:
        a = t[0, :2]
        u = t[1, :2] - a
        w = t[2, :2] - a
        det = u[0] * w[1] - u[1] * w[0]
        if abs(det) < 1e-12:
            continue
        ii = np.where((xs >= t[:, 0].min() - 1e-8) & (xs <= t[:, 0].max() + 1e-8))[0]
        jj = np.where((ys >= t[:, 1].min() - 1e-8) & (ys <= t[:, 1].max() + 1e-8))[0]
        if not len(ii) or not len(jj):
            continue
        rows = max(1, RAY_BATCH_SIZE // len(jj))
        for start in range(0, len(ii), rows):
            i, j = np.meshgrid(ii[start:start + rows], jj, indexing="ij")
            x = xs[i] - a[0]
            y = ys[j] - a[1]
            aa = (x * w[1] - y * w[0]) / det
            bb = (u[0] * y - u[1] * x) / det
            ok = (aa >= -1e-8) & (bb >= -1e-8) & (aa + bb <= 1 + 1e-8)
            event_count += np.count_nonzero(ok)
            if event_count > MAX_RAY_EVENTS:
                raise ValueError("element exceeds the ray intersection budget")
            z = t[0, 2] + aa * (t[1, 2] - t[0, 2]) + bb * (t[2, 2] - t[0, 2])
            for a0, b0, c0 in zip(ids0[i[ok]], ids1[j[ok]], z[ok]):
                events.setdefault((int(a0), int(b0)), []).append(float(c0))
    chunks = []
    for (i, j), zs in events.items():
        zs = np.unique(np.round(zs, 7))
        for z0, z1 in zip(zs[::2], zs[1::2]):
            first = math.ceil(z0 / H - 0.5 - 1e-7)
            stop = math.floor(z1 / H - 0.5 + 1e-7) + 1
            remaining -= max(1, stop - first)
            if remaining < 0:
                raise ValueError("element exceeds the occupied voxel budget")
            ks = np.arange(first, stop, dtype=np.int32)
            if not len(ks):
                ks = np.array([math.floor((z0 + z1) / 2 / H)], np.int32)
            chunks.append(
                np.column_stack([np.full(len(ks), i), np.full(len(ks), j), ks])
            )
    if not chunks:
        return np.empty((0, 3), np.int32)
    return np.concatenate(chunks)[:, np.argsort(order)].astype(np.int32)


def aperture_mesh(v, along=None):
    # Ignore family/panel depth; use the width-height plane at the body centre.
    from scipy.spatial import ConvexHull, QhullError

    xy = np.unique(v[:, :2], axis=0)
    if len(xy) < 3:
        return v, np.empty((0, 3), int)
    try:
        hull = xy[ConvexHull(xy).vertices]
    except QhullError:
        return v, np.empty((0, 3), int)
    best = None
    for a, b in zip(hull, np.roll(hull, -1, axis=0)):
        u = b - a
        u = u / np.linalg.norm(u)
        w = np.array([-u[1], u[0]])
        q = np.column_stack([xy @ u, xy @ w])
        sz = np.ptp(q, axis=0)
        area = np.prod(sz)
        if best is None or area < best[0]:
            best = (area, u, w, q.min(0), q.max(0))
    _, u, w, lo, hi = best
    # Prefer the wall direction when the rectangle has a matching side.
    swap = hi[0] - lo[0] < hi[1] - lo[1]
    if along is not None:
        alignment = np.abs(np.array([u, w]) @ along)
        if alignment.max() >= 0.9999:
            swap = alignment[1] > alignment[0]
    if swap:
        u, w = w, u
        lo, hi = lo[::-1], hi[::-1]
    c = (lo[1] + hi[1]) / 2
    lo[1] = c - H / 2
    hi[1] = c + H / 2
    z0, z1 = v[:, 2].min(), v[:, 2].max()
    vv = np.array(
        [
            [*(u * x + w * y), z]
            for z in [z0, z1]
            for y in [lo[1], hi[1]]
            for x in [lo[0], hi[0]]
        ]
    )
    ff = np.array(
        [
            [0, 1, 3],
            [0, 3, 2],
            [4, 6, 7],
            [4, 7, 5],
            [0, 4, 5],
            [0, 5, 1],
            [2, 3, 7],
            [2, 7, 6],
            [0, 2, 6],
            [0, 6, 4],
            [1, 5, 7],
            [1, 7, 3],
        ]
    )
    return vv, ff


def opening_frame(e, settings, wall_cache, vertices):
    fills = getattr(e, "FillsVoids", ())
    if not fills:
        return None, vertices
    opening = fills[0].RelatingOpeningElement
    for rel in opening.VoidsElements:
        wall = rel.RelatingBuildingElement
        if not wall.is_a("IfcWall"):
            continue
        if wall.id() not in wall_cache:
            direction = None
            try:
                verts, _ = geometry(wall, settings)
                plane, faces = aperture_mesh(verts)
                if len(faces):
                    u = plane[1, :2] - plane[0, :2]
                    length = np.linalg.norm(u)
                    u /= length
                    if length > 2 * np.ptp(verts[:, :2] @ [-u[1], u[0]]):
                        normal = np.array([-u[1], u[0]])
                        limits = verts[:, :2] @ normal
                        direction = (u, normal, limits.min(), limits.max())
            except (RuntimeError, ValueError):
                pass
            wall_cache[wall.id()] = direction
        if wall_cache[wall.id()] is not None:
            u, normal, wall_lo, wall_hi = wall_cache[wall.id()]
            # Explicit door/window geometry can disagree with the host link.
            # When a thin body and its opening agree on the span, that geometry
            # gives the width even if the assigned wall runs across the door.
            if e.Representation:
                try:
                    body, _ = geometry(e, settings)
                    panel, faces = aperture_mesh(body)
                    if len(faces):
                        axis = panel[1, :2] - panel[0, :2]
                        width = np.linalg.norm(axis)
                        axis = axis / width
                        side = np.array([-axis[1], axis[0]])
                        depth = np.ptp(body[:, :2] @ side)
                        cut_width = np.ptp(vertices[:, :2] @ axis)
                        if (abs(axis @ normal) >= 0.9999 and width > 2 * depth
                                and abs(cut_width - width) <= H):
                            return axis, vertices
                except (RuntimeError, ValueError):
                    pass
            depth = vertices[:, :2] @ normal
            lo, hi = depth.min(), depth.max()
            center = (lo + hi) / 2
            if lo <= wall_lo and hi >= wall_hi and not wall_lo <= center <= wall_hi:
                # An asymmetric through-cutter can be centred in empty space.
                # Only its intersection with the wall defines the opening.
                vertices = vertices.copy()
                vertices[:, :2] += ((wall_lo + wall_hi) / 2 - center) * normal
            return u, vertices
    if e.Representation:
        try:
            verts, _ = geometry(e, settings)
            plane, faces = aperture_mesh(verts)
            if len(faces):
                u = plane[1, :2] - plane[0, :2]
                return u / np.linalg.norm(u), vertices
        except (RuntimeError, ValueError):
            pass
    return None, vertices


def submitted_fill_geometry(element, settings, wall_cache):
    """Use the opening only when the submitted door or window occupies it."""
    body, faces = geometry(element, settings)
    if not len(body) or not len(faces) or not np.isfinite(body).all():
        return None, None
    opening = element.FillsVoids[0].RelatingOpeningElement
    try:
        cut, cut_faces = geometry(opening, settings)
    except (RuntimeError, ValueError):
        return (body, faces), None
    if len(cut) and len(cut_faces) and np.isfinite(cut).all():
        gap = np.maximum(body.min(0) - cut.max(0), cut.min(0) - body.max(0))
        if np.all(gap <= H):
            along, cut = opening_frame(element, settings, wall_cache, cut)
            return (cut, cut_faces), along
    return (body, faces), None


def aperture_pieces(v, faces, along=None):
    # Generate one width-height proxy for each spatially separate assembly.
    # Contacting frame and infill pieces belong to the same aperture.
    from scipy.sparse.csgraph import connected_components
    from scipy.sparse import coo_matrix

    if not len(faces):
        return np.empty((0, 3), np.int32)
    edges = faces[:, [0, 1, 1, 2]].reshape(-1, 2)
    graph = coo_matrix((np.ones(len(edges)), edges.T), shape=(len(v), len(v)))
    _, labels = connected_components(graph, directed=False)
    pieces = [v[labels == i] for i in np.unique(labels[faces])]
    lo = np.array([p.min(0) for p in pieces])
    hi = np.array([p.max(0) for p in pieces])
    contact = np.all(
        (lo[:, None] <= hi[None, :] + 1e-7) & (hi[:, None] >= lo[None, :] - 1e-7),
        axis=2,
    )
    count, groups = connected_components(contact, directed=False)
    for i in range(count):
        points = np.concatenate([pieces[j] for j in np.flatnonzero(groups == i)])
        plane, triangles = aperture_mesh(points, along)
        if len(triangles):
            yield points, plane, triangles


def aperture_occupancy(v, faces, records=(), along=None):
    clouds = []
    for _, plane, triangles in aperture_pieces(v, faces, along):
        cloud = voxelize(normalize_aperture(plane, records, H), triangles)
        if len(cloud):
            clouds.append(cloud)
    return (
        np.unique(np.concatenate(clouds), axis=0)
        if clouds
        else np.empty((0, 3), np.int32)
    )


def close_railing(ids, gap=0.20):
    # Fill bounded short gaps along grid lines, without expanding the outside.
    # Unlike a 3-D ball this also works for thin guard panels.
    if not len(ids):
        return ids
    chunks = [ids]
    max_empty = int(round(gap / H))
    for axis in range(3):
        other = [i for i in range(3) if i != axis]
        groups = {}
        for row in ids:
            groups.setdefault(tuple(row[other]), []).append(int(row[axis]))
        for key, values in groups.items():
            values = sorted(set(values))
            for left, right in zip(values, values[1:]):
                if 0 < right - left - 1 <= max_empty:
                    q = np.empty((right - left - 1, 3), np.int32)
                    q[:, other] = key
                    q[:, axis] = np.arange(left + 1, right)
                    chunks.append(q)
    return np.unique(np.concatenate(chunks), axis=0)


def _boundary_voxels(v, f):
    # Conservative triangle/voxel intersection (separating-axis theorem).
    # Include cells intersecting geometry, even if their centres miss a thin solid.
    # Grid-aligned faces belong to the occupied side; no extra outer cell layer.
    chunks = []
    remaining = MAX_ELEMENT_VOXELS
    half = H / 2 - 1e-9
    for tri in v[f]:
        lo = np.floor((tri.min(0) + 1e-9) / H).astype(np.int64)
        hi = np.floor((tri.max(0) - 1e-9) / H).astype(np.int64)
        # Zero-thickness triangles may lie precisely on grid planes.
        hi = np.maximum(hi, lo)
        edges = np.roll(tri, -1, axis=0) - tri
        normal = np.cross(edges[0], edges[1])
        if np.linalg.norm(normal) < 1e-14:
            continue
        axes = [normal] + [np.cross(e, a) for e in edges for a in np.eye(3)]
        axes = [a / np.linalg.norm(a) for a in axes if np.linalg.norm(a) > 1e-12]
        shape = hi - lo + 1
        total = int(np.prod(shape))
        for start in range(0, total, 32768):
            ids = (
                np.column_stack(
                    np.unravel_index(np.arange(start, min(start + 32768, total)), shape)
                )
                + lo
            )
            centres = (ids + 0.5) * H
            ok = np.ones(len(ids), bool)
            for axis in axes:
                projection = tri @ axis
                mid = centres @ axis
                radius = half * np.abs(axis).sum()
                ok &= (mid + radius >= projection.min() - 1e-12) & (
                    mid - radius <= projection.max() + 1e-12
                )
                if not ok.any():
                    break
            hits = np.count_nonzero(ok)
            if hits:
                remaining -= hits
                if remaining < 0:
                    raise ValueError("element exceeds the boundary voxel budget")
                chunks.append(ids[ok])
    return (
        np.unique(np.concatenate(chunks), axis=0).astype(np.int32)
        if chunks
        else np.empty((0, 3), np.int32)
    )


def voxelize(v, f):
    # One representation for every category: occupied cells of the solid union.
    # Boundary intersection preserves thin geometry; interior rays fill solid bulk.
    # Independent connected meshes are filled separately, then unioned, never XORed.
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components

    if not len(f):
        return np.empty((0, 3), np.int32)
    edges = np.concatenate([f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]])
    graph = coo_matrix(
        (np.ones(len(edges)), (edges[:, 0], edges[:, 1])), shape=(len(v), len(v))
    )
    _, labels = connected_components(graph, directed=False)
    chunks = [_boundary_voxels(v, f)]
    remaining = MAX_ELEMENT_VOXELS - len(chunks[0])
    for label in np.unique(labels[f]):
        faces = f[labels[f[:, 0]] == label]
        indices, inv = np.unique(faces, return_inverse=True)
        p = _interior_voxels(v[indices], inv.reshape(-1, 3), remaining)
        if len(p):
            remaining -= len(p)
            chunks.append(p)
    return np.unique(np.concatenate(chunks), axis=0).astype(np.int32)


def prepare_apertures(path, grid_origin=None):
    model = ifcopenshell.open(str(path))
    settings = ifcopenshell.geom.settings()
    settings.set("use-world-coords", True)
    walls = {}
    for wall in model.by_type("IfcWall"):
        if not wall.Representation:
            continue
        try:
            vertices, _ = geometry(wall, settings)
            if grid_origin is not None:
                vertices = vertices - grid_origin
            mesh, faces = aperture_mesh(vertices)
            if len(faces):
                walls[wall.id()] = aperture_record(vertices, mesh)
        except (RuntimeError, ValueError):
            continue
    records = {"door": [], "window": []}
    products = model.by_type("IfcBuildingElement") + model.by_type("IfcBuildingElementPart")
    wall_cache = {}
    for element in products:
        if in_assembly(element):
            continue
        cat = category(element)
        if cat not in records:
            continue
        shape = product_geometry(element, settings)
        if shape is None:
            continue
        fills = getattr(element, "FillsVoids", ())
        hosts = fills[0].RelatingOpeningElement.VoidsElements if fills else ()
        host = walls.get(hosts[0].RelatingBuildingElement.id()) if hosts else None
        vertices, faces = shape
        along, vertices = opening_frame(element, settings, wall_cache, vertices)
        if grid_origin is not None:
            vertices = vertices - grid_origin
        for points, plane, _ in aperture_pieces(vertices, faces, along):
            rec = aperture_record(points, plane)
            depth = parallel_support(rec, walls.values(), host)
            if depth is not None:
                normal = np.array([-rec[4], rec[3]])
                center = rec[:2] @ normal
                rec[7:] = min(center, depth[0]), max(center, depth[1])
            elif not fills:
                # An isolated family has no measured host wall. Preserve its location.
                rec[7:] = np.mean(rec[7:])
            records[cat].append(rec)
    return {c: np.asarray(rows).reshape(-1, 9) for c, rows in records.items()}


def extract(path, apertures=None, grid_origin=None, *, submission=False):
    try:
        info = Path(path).stat()
        if not stat.S_ISREG(info.st_mode) or info.st_size == 0:
            raise InvalidSubmission(f"Expected a non-empty IFC file: {path}")
        f = ifcopenshell.open(str(path))
    except (FileNotFoundError, ifcopenshell.Error) as exc:
        raise InvalidSubmission(str(exc)) from exc
    if f.schema not in {"IFC2X3", "IFC4"}:
        raise InvalidSubmission(f"Unsupported IFC schema {f.schema}; expected IFC2X3 or IFC4")
    s = ifcopenshell.geom.settings()
    s.set("use-world-coords", True)
    parts = {c: [] for c in CATS}
    counts = {c: 0 for c in CATS}
    fail = []
    axis_only = []
    part_counts = {}
    building = f.by_type("IfcBuildingElement")
    products = {e.id(): e for e in building}
    products.update({e.id(): e for e in f.by_type("IfcBuildingElementPart")})
    wall_cache = {}
    for e in products.values():
        if in_assembly(e):
            continue
        c = category(e)
        if not c:
            continue
        if not e.Representation and not (
            e.is_a("IfcCurtainWall") or e.is_a("IfcRailing")
        ):
            continue
        reps = (
            getattr(e.Representation, "Representations", ()) if e.Representation else ()
        )
        if reps and not (e.is_a("IfcRailing") or e.is_a("IfcCurtainWall")) and all(
            (r.RepresentationIdentifier or "").lower() == "axis" for r in reps
        ):
            axis_only.append({"id": e.id(), "class": c, "tag": getattr(e, "Tag", None)})
            continue
        if e.is_a("IfcBuildingElementPart"):
            part_counts[c] = part_counts.get(c, 0) + 1
        if sum(counts.values()) % 100 == 0:
            print("extract", sum(counts.values()), file=sys.stderr, flush=True)
        counts[c] += 1
        is_aperture = c in ("door", "window")
        profiles = apertures[c] if is_aperture and apertures is not None else ()
        try:
            along = None
            if submission and (e.is_a("IfcDoor") or e.is_a("IfcWindow")) and e.FillsVoids:
                geom, along = submitted_fill_geometry(e, s, wall_cache)
            else:
                geom = product_geometry(e, s)
                if is_aperture and geom is not None:
                    along, vertices = opening_frame(e, s, wall_cache, geom[0])
                    geom = vertices, geom[1]
            if geom is None:
                raise ValueError("no body or child geometry")
            v, fa = geom
            if grid_origin is not None:
                v = v - grid_origin
            check_voxel_extent(v)
            if is_aperture:
                p = aperture_occupancy(v, fa, profiles, along)
            else:
                p = voxelize(v, fa)
        except (RuntimeError, ValueError) as ex:
            fail.append([e.id(), c, str(ex)])
            continue
        if len(p):
            parts[c].append(p)
        else:
            fail.append([e.id(), c, "empty solid occupancy"])
    out = {
        c: np.unique(np.concatenate(ps), axis=0) if ps else np.empty((0, 3), np.int32)
        for c, ps in parts.items()
    }
    out["railing"] = close_railing(out["railing"])
    return out, {
        "counts": counts,
        "geometry_failures": fail,
        "parts_by_category": part_counts,
        "axis_only": axis_only,
        "grid_m": H,
    }


def covered(points, targets, radius):
    """For the public 5 cm tolerance, a single face-neighbour matches; diagonals do not."""
    if not len(points) or not len(targets):
        return np.zeros(len(points), bool)
    # Use a local dense lookup only where the occupied bounding box is modest.
    # Other extents use the same Euclidean coverage with a sparse spatial index.
    low = targets.min(axis=0).astype(np.int64) - 1
    high = targets.max(axis=0).astype(np.int64) + 1
    shape = high - low + 1
    if 1 <= radius < math.sqrt(2) and math.prod(map(int, shape)) <= 250_000_000:
        table = np.zeros(tuple(shape), dtype=bool)
        ijk = (targets - low).T
        table[tuple(ijk)] = True
        del ijk
        answer = np.zeros(len(points), dtype=bool)
        for start in range(0, len(points), 200000):
            batch = points[start : start + 200000] - low
            valid = np.all((batch >= 0) & (batch < shape), axis=1)
            x, y, z = batch[valid].T
            hit = table[x, y, z].copy()
            for d in (-1, 1):
                hit |= table[np.clip(x + d, 0, shape[0] - 1), y, z]
                hit |= table[x, np.clip(y + d, 0, shape[1] - 1), z]
                hit |= table[x, y, np.clip(z + d, 0, shape[2] - 1)]
            answer[start : start + len(batch)][valid] = hit
        return answer
    if 1 <= radius < math.sqrt(2) and math.prod(map(int, shape)) <= 2_000_000_000:
        # Exact face-neighbour coverage with one bit per cell on larger buildings.
        index = Occupancy(targets)
        answer = np.zeros(len(points), bool)
        for start in range(0, len(points), 250000):
            part = points[start : start + 250000]
            answer[start : start + len(part)] = index.touches(part)
        return answer
    return np.isfinite(
        cKDTree(targets).query(points, workers=2, distance_upper_bound=radius + 1e-10)[
            0
        ]
    )


def guard_equivalence(clouds, zones):
    """In annotated solid guard zones evaluate both permitted IFC types as wall."""
    if not zones:
        return clouds
    rails = clouds["railing"]
    inside = np.zeros(len(rails), bool)
    for zone in zones:
        # Integer bounds describe cells touched by an approved reference guard.
        low = np.asarray(zone["cell_min"]) - 1
        high = np.asarray(zone["cell_max"]) + 1
        inside |= np.all((rails >= low) & (rails <= high), axis=1)
    if not inside.any():
        return clouds
    result = clouds.copy()
    result["wall"] = np.unique(np.concatenate([clouds["wall"], rails[inside]]), axis=0)
    result["railing"] = rails[~inside]
    return result


def evaluate(ref, pred, tolerance=0.05, guard_zones=(), optional=None):
    ref = guard_equivalence(ref, guard_zones)
    pred = guard_equivalence(pred, guard_zones)
    results = {}
    structure = ("wall", "beam", "column", "slab")
    indices = {}

    def occupancy(side, cat):
        key = (side, cat)
        if key not in indices:
            indices[key] = Occupancy((ref if side == "ref" else pred)[cat])
        return indices[key]

    for c in CATS:
        r = ref[c]
        p = pred[c]
        if optional is not None and c in optional and len(p):
            # Only exclude submitted cells supported exclusively by an optional volume.
            # Where a measured reference body is present, its normal coverage still applies.
            near_optional = covered(p, optional[c], (tolerance + 1e-8) / H)
            if near_optional.any():
                keep = ~near_optional
                keep[near_optional] = covered(
                    p[near_optional], r, (tolerance + 1e-8) / H
                )
                p = p[keep]
        if not len(r) and not len(p):
            continue
        if len(r) and len(p):
            radius = (tolerance + 1e-8) / H
            phit = covered(p, r, radius)
            rhit = covered(r, p, radius)
            if c in structure and not (phit.all() and rhit.all()):
                for host in structure:
                    if host == c or not len(pred[host]) or not len(ref[host]):
                        continue
                    own, other = occupancy("pred", host), occupancy("ref", host)
                    phit = supported_hits(p, phit, [(own, other)])
                    rhit = supported_hits(r, rhit, [(other, own)])
            if c == "railing":
                phit = railing_hits(p, r, phit, 0.20 / H, radius)
                rhit = railing_hits(r, p, rhit, 0.20 / H, radius)
            precision = float(phit.mean())
            recall = float(rhit.mean())
        else:
            precision = recall = 0.0
        results[c] = {
            "reference_points": len(r),
            "submitted_points": len(p),
            "precision": precision,
            "recall": recall,
            "f1": 2 * precision * recall / (precision + recall)
            if precision + recall
            else 0.0,
        }
    return {
        "score": float(np.mean([x["f1"] for x in results.values()]))
        if results
        else 0.0,
        "by_category": results,
        "method": "semantic-occupancy-cloud-F1",
        "sampling_version": "solid-cells-v8",
        "guard_equivalence_zones": len(guard_zones),
        "grid_m": H,
        "distance_tolerance_m": tolerance,
        "railing_gap_m": 0.20,
        "relationships_scored": False,
    }


def row_keys(points):
    return (
        np.ascontiguousarray(points, dtype=np.int32)
        .view(np.dtype((np.void, 12)))
        .ravel()
    )


def local_f1(reference, prediction, radius):
    if not len(reference) or not len(prediction):
        return float(len(reference) == len(prediction))
    precision = covered(prediction, reference, radius).mean()
    recall = covered(reference, prediction, radius).mean()
    return 2 * precision * recall / (precision + recall) if precision + recall else 0.0


def drawing_alternatives(reference, prediction, variants, radius):
    """A documented alternative changes only the recorded cells at that drawing location."""
    selected = dict(reference)
    choices = {}
    identical = {cat: np.array_equal(reference[cat], prediction[cat]) for cat in CATS}
    locations = {}
    for key in sorted(k[:-8] for k in variants if k.endswith("_primary")):
        cat, location = key.split("_", 1)
        locations.setdefault(location, []).append((cat, key))
        choices[key] = "primary"

    for members in locations.values():
        if all(identical[cat] for cat, _ in members):
            continue
        primary_score = alternate_score = 0.0
        replacements = []
        for cat, key in members:
            remove, add = variants[key + "_primary"], variants[key + "_alternate"]
            delta = np.vstack([remove, add])
            if not len(delta):
                continue
            low, high = delta.min(0) - 2, delta.max(0) + 2

            full = selected[cat]
            mask = np.all((full >= low) & (full <= high), axis=1)
            base = full[mask]
            alt = np.vstack([base[~np.isin(row_keys(base), row_keys(remove))], add])
            pred = prediction[cat]
            observed = pred[np.all((pred >= low) & (pred <= high), axis=1)]

            # The final score weights categories equally. Use the same weight
            # when choosing one drawing interpretation for this location.
            primary_score += local_f1(base, observed, radius)
            alternate_score += local_f1(alt, observed, radius)
            replacements.append((cat, mask, alt))

        if alternate_score > primary_score:
            for cat, mask, alt in replacements:
                selected[cat] = np.vstack([selected[cat][~mask], alt])
            for _, key in members:
                choices[key] = "alternate"
    return selected, choices


def apertures_path(folder):
    """Prefer apertures.npz; fall back to a task-suffixed copy (e.g. apertures002.npz)."""
    exact = folder / "apertures.npz"
    if exact.exists():
        return exact
    suffixed = sorted(folder.glob("apertures*.npz"))
    if suffixed:
        return suffixed[0]
    raise FileNotFoundError(
        f"No apertures file in {folder}: expected apertures.npz "
        "(generate it with --prepare-apertures from the reference IFC)"
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--submission", default="/app/model.ifc")
    ap.add_argument("--reference", default="/tests/reference/clouds.npz")
    ap.add_argument("--out", default="/logs/verifier")
    ap.add_argument("--extract")
    ap.add_argument("--prepare-apertures")
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    if not (args.extract or args.prepare_apertures):
        for receipt in ("reward.json", "score_details.json"):
            (out / receipt).unlink(missing_ok=True)
    origin_file = Path(args.reference).with_name("grid-origin.json")
    grid_origin = (
        np.array(json.loads(origin_file.read_text())) if origin_file.exists() else None
    )
    if args.prepare_apertures:
        np.savez_compressed(
            Path(args.reference).with_name("apertures.npz"),
            **prepare_apertures(args.prepare_apertures, grid_origin),
        )
        return
    if args.extract:
        clouds, meta = extract(args.extract, grid_origin=grid_origin)
        np.savez_compressed(args.reference, **clouds)
        (out / "extraction.json").write_text(json.dumps(meta, indent=2))
        print(json.dumps(meta), flush=True)
        return
    try:
        folder = Path(args.reference).parent
        with np.load(args.reference) as packed:
            ref = dict(packed)
        with np.load(apertures_path(folder)) as profiles:
            pred, meta = extract(args.submission, dict(profiles), grid_origin, submission=True)
        zonefile = folder / "guard-zones.json"
        zones = json.loads(zonefile.read_text()) if zonefile.exists() else []
        opt = {}
        if (folder / "optional-volumes.npz").exists():
            with np.load(folder / "optional-volumes.npz") as packed:
                opt = dict(packed)
        choices = {}
        if (folder / "drawing-alternatives.npz").exists():
            with np.load(folder / "drawing-alternatives.npz") as packed:
                ref, choices = drawing_alternatives(ref, pred, packed, 1.0 + 1e-7)
        result = evaluate(ref, pred, guard_zones=zones, optional=opt)
        result.update(
            {
                "optional_volume_categories": list(opt),
                "drawing_alternatives": choices,
                "submission": meta,
            }
        )
    except InvalidSubmission as e:
        result = {"score": 0.0, "error": str(e)}
    (out / "score_details.json").write_text(json.dumps(result, indent=2))
    (out / "reward.json").write_text(json.dumps({"reward": result["score"]}))
    print(json.dumps(result), flush=True)


if __name__ == "__main__":
    main()
