"""Polygon -> watertight extruded triangle mesh -> binary STL.

Everything works in integer units (UNITS_PER_MM) so that all vertex comparisons
are exact and the resulting mesh is guaranteed to be edge-matched (watertight).

Cap faces are triangulated with a scanline trapezoid decomposition using the
even-odd fill rule, which handles holes (letter counters) with no special
casing. All caps of a model share one global slab structure, so contours are
subdivided identically everywhere and no T-junctions can appear.
"""

import bisect
import struct
import zlib

UNITS_PER_MM = 10000  # integer geometry resolution: 0.1 um


def mm(v):
    return int(round(v * UNITS_PER_MM))


# --------------------------------------------------------------- preparation

def _split_edges_y(contour, Y):
    """Insert a vertex wherever an edge crosses one of the global slab lines."""
    out = []
    n = len(contour)
    for i in range(n):
        x0, y0 = contour[i]
        x1, y1 = contour[(i + 1) % n]
        out.append((x0, y0))
        if y0 == y1:
            continue
        if y0 < y1:
            lo = bisect.bisect_right(Y, y0)
            hi = bisect.bisect_left(Y, y1)
            ys = Y[lo:hi]
        else:
            lo = bisect.bisect_right(Y, y1)
            hi = bisect.bisect_left(Y, y0)
            ys = Y[lo:hi][::-1]
        for y in ys:
            x = x0 + int(round((x1 - x0) * float(y - y0) / float(y1 - y0)))
            out.append((x, y))
    return _dedupe(out)


def _split_edges_x(contour, split_x):
    """Insert vertices along horizontal edges at every global x event."""
    out = []
    n = len(contour)
    for i in range(n):
        x0, y0 = contour[i]
        x1, y1 = contour[(i + 1) % n]
        out.append((x0, y0))
        if y0 != y1 or x0 == x1:
            continue
        xs = split_x.get(y0)
        if not xs:
            continue
        if x0 < x1:
            seq = xs[bisect.bisect_right(xs, x0):bisect.bisect_left(xs, x1)]
        else:
            seq = xs[bisect.bisect_right(xs, x1):bisect.bisect_left(xs, x0)][::-1]
        for x in seq:
            out.append((x, y0))
    return _dedupe(out)


def _strip(bottom, top, out):
    """Triangulate a trapezoid given as two horizontal chains (left to right).

    Emits CCW triangles with no degenerate (zero-area) facets, and uses every
    chain segment as a triangle edge so the cap stays edge-matched.
    """
    m, k = len(bottom) - 1, len(top) - 1
    i = j = 0
    while i < m or j < k:
        take_bottom = j >= k or (i < m and bottom[i + 1][0] <= top[j + 1][0])
        if take_bottom:
            out.append((bottom[i], bottom[i + 1], top[j]))
            i += 1
        else:
            out.append((bottom[i], top[j + 1], top[j]))
            j += 1


def _dedupe(pts):
    out = [pts[0]]
    for p in pts[1:]:
        if p != out[-1]:
            out.append(p)
    while len(out) > 1 and out[0] == out[-1]:
        out.pop()
    return out


class Prepared:
    """Contour groups subdivided onto a shared slab structure."""

    def __init__(self, groups):
        ys = set()
        for g in groups.values():
            for c in g:
                for (_x, y) in c:
                    ys.add(y)
        self.Y = sorted(ys)
        self.yidx = dict((y, i) for i, y in enumerate(self.Y))

        groups = dict((k, [_split_edges_y(c, self.Y) for c in g])
                      for k, g in groups.items())

        xs_at = {}
        for g in groups.values():
            for c in g:
                for (x, y) in c:
                    xs_at.setdefault(y, set()).add(x)
        self.split_x = dict((y, sorted(v)) for y, v in xs_at.items())

        self.groups = dict((k, [_split_edges_x(c, self.split_x) for c in g])
                           for k, g in groups.items())

    # ------------------------------------------------------------ cap faces

    def _slab_edges(self, keys):
        slabs = {}
        for k in keys:
            for c in self.groups[k]:
                n = len(c)
                for i in range(n):
                    x0, y0 = c[i]
                    x1, y1 = c[(i + 1) % n]
                    if y0 == y1:
                        continue
                    if y0 < y1:
                        si, xa, xb = self.yidx[y0], x0, x1
                    else:
                        si, xa, xb = self.yidx[y1], x1, x0
                    slabs.setdefault(si, []).append((xa, xb))
        return slabs

    def _chain(self, y, xl, xr):
        if xl > xr:
            xl, xr = xr, xl
        pts = [(xl, y)]
        xs = self.split_x.get(y)
        if xs:
            for x in xs[bisect.bisect_right(xs, xl):bisect.bisect_left(xs, xr)]:
                pts.append((x, y))
        if xr != xl:
            pts.append((xr, y))
        return pts

    def cap(self, keys):
        """Triangulate the even-odd interior of the given groups. CCW (+z)."""
        slabs = self._slab_edges(keys)
        tris = []
        for si, crossings in slabs.items():
            y0, y1 = self.Y[si], self.Y[si + 1]
            crossings.sort(key=lambda e: (e[0] + e[1], e[0]))
            if len(crossings) % 2:
                raise ValueError("odd crossing count in slab %d" % si)
            for k in range(0, len(crossings), 2):
                xa0, xb0 = crossings[k]
                xa1, xb1 = crossings[k + 1]
                bottom = self._chain(y0, xa0, xa1)
                top = self._chain(y1, xb0, xb1)
                _strip(bottom, top, tris)
        return tris

    def area(self, keys):
        """Exact even-odd area (integer units^2) from the slab decomposition."""
        total = 0
        for si, crossings in self._slab_edges(keys).items():
            y0, y1 = self.Y[si], self.Y[si + 1]
            crossings.sort(key=lambda e: (e[0] + e[1], e[0]))
            for k in range(0, len(crossings), 2):
                xa0, xb0 = crossings[k]
                xa1, xb1 = crossings[k + 1]
                total += (xa1 - xa0 + xb1 - xb0) * (y1 - y0)
        return total / 2.0


def boundary_edges(tris):
    """Directed edges used once: the outline of a cap, material on the left."""
    seen = set()
    for (a, b, c) in tris:
        for e in ((a, b), (b, c), (c, a)):
            if e in seen:
                raise ValueError("duplicate directed edge in cap")
            seen.add(e)
    return [e for e in seen if (e[1], e[0]) not in seen]


# ------------------------------------------------------------------- meshing

class Mesh:
    def __init__(self):
        self.tris = []

    def cap(self, tris2d, z, up=True):
        for (a, b, c) in tris2d:
            if up:
                self.tris.append(((a[0], a[1], z), (b[0], b[1], z), (c[0], c[1], z)))
            else:
                self.tris.append(((c[0], c[1], z), (b[0], b[1], z), (a[0], a[1], z)))

    def walls(self, edges, z_low, z_high):
        for (p, q) in edges:
            p0 = (p[0], p[1], z_low)
            q0 = (q[0], q[1], z_low)
            q1 = (q[0], q[1], z_high)
            p1 = (p[0], p[1], z_high)
            self.tris.append((p0, q0, q1))
            self.tris.append((p0, q1, p1))

    # ------------------------------------------------------------- checking

    def check(self):
        """Verify the mesh is closed and consistently oriented."""
        directed = {}
        for t in self.tris:
            for e in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
                directed[e] = directed.get(e, 0) + 1
        problems = []
        dup = [e for e, n in directed.items() if n != 1]
        if dup:
            problems.append("%d directed edges used more than once" % len(dup))
        unmatched = [e for e in directed if (e[1], e[0]) not in directed]
        if unmatched:
            problems.append("%d unmatched (open) edges" % len(unmatched))
        return problems

    def volume_mm3(self):
        s = 0.0
        for (a, b, c) in self.tris:
            s += (a[0] * (b[1] * c[2] - c[1] * b[2])
                  - a[1] * (b[0] * c[2] - c[0] * b[2])
                  + a[2] * (b[0] * c[1] - c[0] * b[1]))
        return s / 6.0 / (UNITS_PER_MM ** 3)

    def bounds_mm(self):
        xs = [v[0] for t in self.tris for v in t]
        ys = [v[1] for t in self.tris for v in t]
        zs = [v[2] for t in self.tris for v in t]
        return ((min(xs) / float(UNITS_PER_MM), min(ys) / float(UNITS_PER_MM),
                 min(zs) / float(UNITS_PER_MM)),
                (max(xs) / float(UNITS_PER_MM), max(ys) / float(UNITS_PER_MM),
                 max(zs) / float(UNITS_PER_MM)))

    def write_stl(self, path, header="what else"):
        u = float(UNITS_PER_MM)
        out = bytearray()
        head = header.encode("ascii", "replace")[:79]
        out += head + b"\0" * (80 - len(head))
        out += struct.pack("<I", len(self.tris))
        for (a, b, c) in self.tris:
            ax, ay, az = a[0] / u, a[1] / u, a[2] / u
            bx, by, bz = b[0] / u, b[1] / u, b[2] / u
            cx, cy, cz = c[0] / u, c[1] / u, c[2] / u
            ux, uy, uz = bx - ax, by - ay, bz - az
            vx, vy, vz = cx - ax, cy - ay, cz - az
            nx, ny, nz = uy * vz - uz * vy, uz * vx - ux * vz, ux * vy - uy * vx
            ln = (nx * nx + ny * ny + nz * nz) ** 0.5
            if ln:
                nx, ny, nz = nx / ln, ny / ln, nz / ln
            out += struct.pack("<12fH", nx, ny, nz, ax, ay, az,
                               bx, by, bz, cx, cy, cz, 0)
        with open(path, "wb") as fh:
            fh.write(bytes(out))
        return len(self.tris)


# ------------------------------------------------------------- png preview

def write_png(path, width, rows):
    height = len(rows)
    raw = b"".join(b"\x00" + bytes(r) for r in rows)

    def chunk(tag, data):
        c = tag + data
        return struct.pack(">I", len(data)) + c + struct.pack(">I",
                                                              zlib.crc32(c) & 0xFFFFFFFF)

    png = b"\x89PNG\r\n\x1a\n"
    png += chunk(b"IHDR", struct.pack(">IIBBBBB", width, height, 8, 2, 0, 0, 0))
    png += chunk(b"IDAT", zlib.compress(raw, 9))
    png += chunk(b"IEND", b"")
    with open(path, "wb") as fh:
        fh.write(png)


def render_preview(path, layers, bbox, width=1000, bg=(255, 255, 255)):
    """Top-down raster of 2D triangle sets: layers = [(tris, rgb), ...]."""
    x0, y0, x1, y1 = bbox
    pad = 0.02 * (x1 - x0)
    x0 -= pad; x1 += pad; y0 -= pad; y1 += pad
    scale = width / float(x1 - x0)
    height = max(1, int(round((y1 - y0) * scale)))
    rows = [bytearray(bg * width) for _ in range(height)]

    def px(p):
        return ((p[0] - x0) * scale, (y1 - p[1]) * scale)

    for tris, color in layers:
        col = bytes(color)
        for tri in tris:
            a, b, c = px(tri[0]), px(tri[1]), px(tri[2])
            minx = max(0, int(min(a[0], b[0], c[0])))
            maxx = min(width - 1, int(max(a[0], b[0], c[0])) + 1)
            miny = max(0, int(min(a[1], b[1], c[1])))
            maxy = min(height - 1, int(max(a[1], b[1], c[1])) + 1)
            d = ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]))
            if d == 0:
                continue
            for yy in range(miny, maxy + 1):
                py = yy + 0.5
                row = rows[yy]
                for xx in range(minx, maxx + 1):
                    pxx = xx + 0.5
                    w0 = ((b[0] - a[0]) * (py - a[1]) - (b[1] - a[1]) * (pxx - a[0])) / d
                    w1 = ((c[0] - b[0]) * (py - b[1]) - (c[1] - b[1]) * (pxx - b[0])) / d
                    w2 = ((a[0] - c[0]) * (py - c[1]) - (a[1] - c[1]) * (pxx - c[0])) / d
                    if w0 >= -0.001 and w1 >= -0.001 and w2 >= -0.001:
                        row[xx * 3:xx * 3 + 3] = col
    write_png(path, width, rows)
    return width, height
