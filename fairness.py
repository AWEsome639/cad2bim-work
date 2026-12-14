"""Geometric equivalences shared by all eight-category CAD-to-IFC tasks."""

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree


def aperture_record(vertices, plane):
    center = plane.mean(axis=0)
    along = plane[1, :2] - plane[0, :2]
    length = np.linalg.norm(along)
    if not length:
        raise ValueError("aperture plane has zero width")
    along /= length
    normal = np.array([-along[1], along[0]])
    depth = vertices[:, :2] @ normal
    return np.array(
        [*center, *along, length / 2, np.ptp(plane[:, 2]) / 2, depth.min(), depth.max()]
    )


def parallel_support(opening, walls, host=None):
    """Depth of a straight wall through the aperture, measured along its normal."""
    c = opening[:2]
    u = opening[3:5]
    n = np.array([-u[1], u[0]])
    candidates = walls if host is None else [host]
    best = None
    for wall in candidates:
        if wall is None or abs(u @ wall[3:5]) < 0.9999:
            continue
        if abs((c - wall[:2]) @ wall[3:5]) > wall[5] + 1e-6:
            continue
        if abs(opening[2] - wall[2]) > wall[6] + 1e-6:
            continue
        wn = np.array([-wall[4], wall[3]])
        wn_sign = wn @ n
        lo, hi = sorted((wall[7] * wn_sign, wall[8] * wn_sign))
        # Project from the wall's own centre to the opening station.
        mid = c @ n - ((c - wall[:2]) @ wn) / wn_sign
        half = (hi - lo) / 2
        distance = abs(c @ n - mid)
        if host is None and distance > half + 1e-6:
            continue
        if best is None or distance < best[0]:
            best = distance, mid - half, mid + half
    return None if best is None else best[1:]


def normalize_aperture(plane, records, grid):
    """Translate only the admissible depth of a local, parallel opening."""
    if not len(records):
        return plane
    c = plane.mean(axis=0)
    u = plane[1, :2] - plane[0, :2]
    width = np.linalg.norm(u)
    if not width:
        return plane
    u /= width
    along = records[:, 3:5]
    normal = np.column_stack([-along[:, 1], along[:, 0]])
    offset = c[:2] - records[:, :2]
    t = np.einsum("ij,ij->i", offset, along)
    d = np.einsum("ij,ij->i", offset, normal)
    coordinate = normal @ c[:2]
    half_depth = np.abs(normal @ u) * width / 2
    lo = records[:, 7] + half_depth
    hi = records[:, 8] - half_depth
    min_depth_error = np.maximum(np.maximum(lo - coordinate, coordinate - hi), 0)
    eligible = (
        (np.abs(along @ u) > np.sqrt(0.5))
        & (lo <= hi + 1e-8)
        & (np.abs(t) < records[:, 5] + width / 2 + grid)
        & (
            np.abs(records[:, 2] - c[2])
            < records[:, 6] + np.ptp(plane[:, 2]) / 2 + grid
        )
        & (min_depth_error <= grid + 1e-8)
    )
    ids = np.flatnonzero(eligible)
    if not len(ids):
        return plane
    # Nearest physical aperture among the overlapping candidates; no assignment of IDs.
    i = ids[np.argmin(t[ids] ** 2 + d[ids] ** 2 + (records[ids, 2] - c[2]) ** 2)]
    own = np.clip(coordinate[i], lo[i], hi[i])
    moved = plane.copy()
    moved[:, :2] += (coordinate[i] - d[i] - own) * normal[i]
    return moved


class CellIndex:
    """Scalar keys for exact membership, including widely separated solids."""

    def __init__(self, cells):
        if not len(cells):
            self.low = np.zeros(3, np.int64)
            self.shape = np.zeros(3, np.int64)
            self.step = np.ones(3, np.int64)
            self.keys = np.empty(0, np.int64)
            return
        self.low = cells.min(axis=0).astype(np.int64) - 2
        self.shape = cells.max(axis=0).astype(np.int64) - self.low + 3
        self.step = np.array(
            [self.shape[1] * self.shape[2], self.shape[2], 1], dtype=np.int64
        )
        self.keys = np.sort((cells - self.low) @ self.step)

    def contains(self, cells):
        local = cells - self.low
        valid = np.all((local >= 0) & (local < self.shape), axis=1)
        keys = local[valid] @ self.step
        pos = np.searchsorted(self.keys, keys)
        valid[valid] = self.keys[np.minimum(pos, len(self.keys) - 1)] == keys
        return valid


class Occupancy:
    """A bit per cell in ordinary building extents, sparse lookup for larger extents."""

    def __init__(self, cells):
        if not len(cells):
            self.low = np.zeros(3, np.int64)
            self.size = np.zeros(3, np.int64)
            self.bits = np.empty(0, np.uint8)
            return
        self.low = cells.min(0).astype(np.int64) - 1
        self.size = cells.max(0).astype(np.int64) - self.low + 2
        import math

        total = math.prod(int(v) for v in self.size)
        self.bits = None
        if total > 2_000_000_000:
            self.sparse = CellIndex(cells)
        else:
            self.bits = np.zeros((total + 7) // 8, np.uint8)
            for start in range(0, len(cells), 250000):
                ix = self.indices(cells[start : start + 250000])
                np.bitwise_or.at(self.bits, ix // 8, (1 << (ix % 8)).astype(np.uint8))

    def indices(self, cells):
        return (
            ((cells[:, 0] - self.low[0]) * self.size[1] + cells[:, 1] - self.low[1])
            * self.size[2]
            + cells[:, 2]
            - self.low[2]
        )

    def contains(self, cells):
        if self.bits is None:
            return self.sparse.contains(cells)
        ok = np.all((cells >= self.low) & (cells < self.low + self.size), axis=1)
        ix = self.indices(cells[ok])
        ok[ok] = (self.bits[ix // 8] & (1 << (ix % 8))) != 0
        return ok

    def touches(self, cells):
        ans = self.contains(cells)
        for step in np.eye(3, dtype=np.int32):
            for direction in (-1, 1):
                missing = np.flatnonzero(~ans)
                if not len(missing):
                    return ans
                ans[missing] = self.contains(cells[missing] + direction * step)
        return ans


def supported_hits(points, hit, supports):
    """The disputed volume must touch corresponding members of both categories."""
    if hit.all() or not hit.any():
        return hit
    for own, opposite in supports:
        inside = np.zeros(len(points), bool)
        for start in range(0, len(points), 250000):
            part = points[start : start + 250000]
            inside[start : start + len(part)] = own.contains(part) & opposite.contains(
                part
            )
        indices = np.flatnonzero(inside)
        if not len(indices) or not hit[indices].any() or hit[indices].all():
            continue
        patch = points[indices]
        idx = CellIndex(patch)
        keys = (patch - idx.low) @ idx.step
        order = np.argsort(keys)
        left, right = [], []
        for step in idx.step:
            other = keys + step
            pos = np.searchsorted(idx.keys, other)
            ok = idx.keys[np.minimum(pos, len(keys) - 1)] == other
            left.append(np.flatnonzero(ok))
            right.append(order[pos[ok]])
        graph = coo_matrix(
            (
                np.ones(sum(map(len, left)), dtype=bool),
                (np.concatenate(left), np.concatenate(right)),
            ),
            shape=(len(patch), len(patch)),
        )
        count, labels = connected_components(graph, directed=False)
        anchored = np.zeros(count, bool)
        anchored[labels[hit[indices]]] = True
        hit[indices] |= anchored[labels]
    return hit


def railing_hits(points, targets, hit, gap_cells, tolerance):
    """Accept short straight spans between two occupied cells, at any angle."""
    missing = np.flatnonzero(~hit)
    if not len(missing) or not len(targets):
        return hit
    tree = cKDTree(targets)
    # Distance between the two bounding cell centres, including the end half-cells.
    span = gap_cells + 1
    radius = span / 2 + tolerance
    for start in range(0, len(missing), 8192):
        ids = missing[start : start + 8192]
        nearest, idx = tree.query(points[ids], distance_upper_bound=radius + 1e-8)
        for j in np.flatnonzero(np.isfinite(nearest)):
            i = ids[j]
            p = points[i]
            offsets = targets[tree.query_ball_point(p, span + 1e-8)] - p
            if len(offsets) < 2:
                continue
            # A segment supporting this cell must have endpoints on opposite sides.
            for a in offsets[
                np.einsum("ij,ij->i", offsets, offsets) <= radius**2 + 1e-8
            ]:
                b = offsets[offsets @ a < 0]
                ab = b - a
                lengths = np.einsum("ij,ij->i", ab, ab)
                ok = lengths <= span**2 + 1e-8
                if not np.any(ok):
                    continue
                # Projection lies between endpoints because a and b face each other.
                dist2 = a @ a - (ab[ok] @ a) ** 2 / lengths[ok]
                if np.any(dist2 <= tolerance**2 + 1e-8):
                    hit[i] = True
                    break
    return hit
