"""Minimal pure-Python TrueType outline reader.

Extracts glyph outlines (as flattened polygons) and advance widths from a .ttf
file. Only what is needed for simple Latin text: cmap formats 4/12, glyf simple
and composite glyphs, hmtx advances.
"""

import struct

ON_CURVE = 0x01
X_SHORT = 0x02
Y_SHORT = 0x04
REPEAT = 0x08
X_SAME_OR_POS = 0x10
Y_SAME_OR_POS = 0x20

ARG_1_AND_2_ARE_WORDS = 0x0001
ARGS_ARE_XY_VALUES = 0x0002
WE_HAVE_A_SCALE = 0x0008
MORE_COMPONENTS = 0x0020
X_AND_Y_SCALE = 0x0040
TWO_BY_TWO = 0x0080


class TTF:
    def __init__(self, path):
        with open(path, "rb") as fh:
            self.d = fh.read()
        d = self.d
        base = struct.unpack(">I", d[12:16])[0] if d[:4] == b"ttcf" else 0
        num_tables = struct.unpack(">H", d[base + 4:base + 6])[0]
        self.tables = {}
        p = base + 12
        for _ in range(num_tables):
            tag, _cks, off, length = struct.unpack(">4sIII", d[p:p + 16])
            self.tables[tag.decode("latin1")] = (off, length)
            p += 16

        head = self.tables["head"][0]
        self.units_per_em = struct.unpack(">H", d[head + 18:head + 20])[0]
        self.index_to_loc_format = struct.unpack(">h", d[head + 50:head + 52])[0]
        self.num_glyphs = struct.unpack(">H", d[self.tables["maxp"][0] + 4:
                                                self.tables["maxp"][0] + 6])[0]
        self._read_loca()
        self._read_cmap()
        self._read_hmtx()

    # ---------------------------------------------------------------- tables

    def _read_loca(self):
        off, _ = self.tables["loca"]
        n = self.num_glyphs + 1
        if self.index_to_loc_format == 0:
            raw = struct.unpack(">%dH" % n, self.d[off:off + 2 * n])
            self.loca = [v * 2 for v in raw]
        else:
            self.loca = list(struct.unpack(">%dI" % n, self.d[off:off + 4 * n]))

    def _read_hmtx(self):
        num_h = struct.unpack(">H", self.d[self.tables["hhea"][0] + 34:
                                           self.tables["hhea"][0] + 36])[0]
        off = self.tables["hmtx"][0]
        self.advances = []
        for i in range(num_h):
            adv = struct.unpack(">H", self.d[off + 4 * i:off + 4 * i + 2])[0]
            self.advances.append(adv)
        if not self.advances:
            self.advances = [self.units_per_em // 2]

    def _read_cmap(self):
        off, _ = self.tables["cmap"]
        d = self.d
        n = struct.unpack(">H", d[off + 2:off + 4])[0]
        subtables = {}
        for i in range(n):
            plat, enc, sub_off = struct.unpack(
                ">HHI", d[off + 4 + 8 * i:off + 4 + 8 * i + 8])
            subtables[(plat, enc)] = off + sub_off
        self.cmap = {}
        for key in ((3, 10), (0, 4), (0, 6), (3, 1), (0, 3), (0, 2), (0, 1), (0, 0)):
            if key in subtables:
                table = self._parse_cmap_subtable(subtables[key])
                if table:
                    self.cmap = table
                    break
        if not self.cmap:
            for sub_off in subtables.values():
                table = self._parse_cmap_subtable(sub_off)
                if table:
                    self.cmap = table
                    break

    def _parse_cmap_subtable(self, off):
        d = self.d
        fmt = struct.unpack(">H", d[off:off + 2])[0]
        out = {}
        if fmt == 4:
            seg_x2 = struct.unpack(">H", d[off + 6:off + 8])[0]
            seg = seg_x2 // 2
            p = off + 14
            end = struct.unpack(">%dH" % seg, d[p:p + seg_x2]); p += seg_x2 + 2
            start = struct.unpack(">%dH" % seg, d[p:p + seg_x2]); p += seg_x2
            delta = struct.unpack(">%dh" % seg, d[p:p + seg_x2])
            range_off_pos = p + seg_x2
            range_off = struct.unpack(">%dH" % seg,
                                      d[range_off_pos:range_off_pos + seg_x2])
            for i in range(seg):
                if start[i] > end[i] or start[i] == 0xFFFF:
                    continue
                for c in range(start[i], end[i] + 1):
                    if range_off[i] == 0:
                        gid = (c + delta[i]) & 0xFFFF
                    else:
                        gp = range_off_pos + 2 * i + range_off[i] + 2 * (c - start[i])
                        if gp + 2 > len(d):
                            continue
                        gid = struct.unpack(">H", d[gp:gp + 2])[0]
                        if gid:
                            gid = (gid + delta[i]) & 0xFFFF
                    if gid:
                        out[c] = gid
        elif fmt == 12:
            ngroups = struct.unpack(">I", d[off + 12:off + 16])[0]
            p = off + 16
            for _ in range(ngroups):
                s, e, g = struct.unpack(">III", d[p:p + 12]); p += 12
                if e - s > 0x10000:
                    continue
                for c in range(s, e + 1):
                    out[c] = g + (c - s)
        return out

    # ---------------------------------------------------------------- glyphs

    def glyph_id(self, ch):
        return self.cmap.get(ord(ch), 0)

    def advance(self, gid):
        if gid < len(self.advances):
            return self.advances[gid]
        return self.advances[-1]

    def _glyph_bytes(self, gid):
        off, _ = self.tables["glyf"]
        if gid + 1 >= len(self.loca):
            return None
        s, e = self.loca[gid], self.loca[gid + 1]
        if e <= s:
            return None
        return self.d[off + s:off + e]

    def glyph_points(self, gid, depth=0):
        """Return list of contours, each a list of (x, y, on_curve)."""
        data = self._glyph_bytes(gid)
        if data is None:
            return []
        ncont = struct.unpack(">h", data[0:2])[0]
        if ncont >= 0:
            return self._simple_glyph(data, ncont)
        if depth > 4:
            return []
        return self._composite_glyph(data, depth)

    def _simple_glyph(self, data, ncont):
        p = 10
        end_pts = list(struct.unpack(">%dH" % ncont, data[p:p + 2 * ncont]))
        p += 2 * ncont
        npts = end_pts[-1] + 1 if ncont else 0
        instr_len = struct.unpack(">H", data[p:p + 2])[0]
        p += 2 + instr_len

        flags = []
        while len(flags) < npts:
            f = data[p]; p += 1
            flags.append(f)
            if f & REPEAT:
                rep = data[p]; p += 1
                flags.extend([f] * rep)
        flags = flags[:npts]

        xs, x = [], 0
        for f in flags:
            if f & X_SHORT:
                dx = data[p]; p += 1
                x += dx if (f & X_SAME_OR_POS) else -dx
            elif not (f & X_SAME_OR_POS):
                x += struct.unpack(">h", data[p:p + 2])[0]; p += 2
            xs.append(x)
        ys, y = [], 0
        for f in flags:
            if f & Y_SHORT:
                dy = data[p]; p += 1
                y += dy if (f & Y_SAME_OR_POS) else -dy
            elif not (f & Y_SAME_OR_POS):
                y += struct.unpack(">h", data[p:p + 2])[0]; p += 2
            ys.append(y)

        contours, start = [], 0
        for e in end_pts:
            pts = [(xs[i], ys[i], bool(flags[i] & ON_CURVE))
                   for i in range(start, e + 1)]
            if len(pts) >= 2:
                contours.append(pts)
            start = e + 1
        return contours

    def _composite_glyph(self, data, depth):
        p = 10
        out = []
        while True:
            flags, gi = struct.unpack(">HH", data[p:p + 4]); p += 4
            if flags & ARG_1_AND_2_ARE_WORDS:
                a1, a2 = struct.unpack(">hh", data[p:p + 4]); p += 4
            else:
                a1, a2 = struct.unpack(">bb", data[p:p + 2]); p += 2
            sa, sb, sc, sd = 1.0, 0.0, 0.0, 1.0
            if flags & WE_HAVE_A_SCALE:
                sa = sd = _f2dot14(data, p); p += 2
            elif flags & X_AND_Y_SCALE:
                sa = _f2dot14(data, p); sd = _f2dot14(data, p + 2); p += 4
            elif flags & TWO_BY_TWO:
                sa = _f2dot14(data, p); sb = _f2dot14(data, p + 2)
                sc = _f2dot14(data, p + 4); sd = _f2dot14(data, p + 6); p += 8
            dx, dy = (a1, a2) if (flags & ARGS_ARE_XY_VALUES) else (0, 0)
            for cont in self.glyph_points(gi, depth + 1):
                out.append([(sa * px + sc * py + dx, sb * px + sd * py + dy, on)
                            for (px, py, on) in cont])
            if not (flags & MORE_COMPONENTS):
                break
        return out

    # -------------------------------------------------------------- outlines

    def glyph_outline(self, gid, flatness):
        """Flattened contours: list of list of (x, y) in font units."""
        out = []
        for pts in self.glyph_points(gid):
            poly = _flatten_contour(pts, flatness)
            if len(poly) >= 3:
                out.append(poly)
        return out


def _f2dot14(data, p):
    return struct.unpack(">h", data[p:p + 2])[0] / 16384.0


def _flatten_contour(pts, flatness):
    """Convert one TrueType quadratic contour into a polygon."""
    n = len(pts)
    first_on = next((i for i, p in enumerate(pts) if p[2]), None)
    if first_on is None:
        # No on-curve points: synthesise a start point between last and first.
        mx = (pts[-1][0] + pts[0][0]) / 2.0
        my = (pts[-1][1] + pts[0][1]) / 2.0
        pts = [(mx, my, True)] + list(pts)
        first_on = 0
        n += 1
    pts = pts[first_on:] + pts[:first_on]

    start = (pts[0][0], pts[0][1])
    out = [start]
    cur = start
    i = 1
    while i <= n:
        px, py, on = pts[i % n]
        if on:
            out.append((px, py))
            cur = (px, py)
            i += 1
            continue
        nx, ny, non = pts[(i + 1) % n]
        if non:
            end = (nx, ny)
            i += 2
        else:
            end = ((px + nx) / 2.0, (py + ny) / 2.0)
            i += 1
        out.extend(_quad(cur, (px, py), end, flatness))
        cur = end
    if out[-1] == out[0]:
        out.pop()
    # Drop consecutive duplicates.
    cleaned = [out[0]]
    for p in out[1:]:
        if p != cleaned[-1]:
            cleaned.append(p)
    return cleaned


def _quad(p0, c, p1, flatness):
    span = (abs(c[0] - p0[0]) + abs(c[1] - p0[1]) +
            abs(p1[0] - c[0]) + abs(p1[1] - c[1]))
    steps = int(span / max(flatness, 1e-9)) + 1
    steps = max(2, min(steps, 32))
    pts = []
    for k in range(1, steps + 1):
        t = k / float(steps)
        mt = 1.0 - t
        pts.append((mt * mt * p0[0] + 2 * mt * t * c[0] + t * t * p1[0],
                    mt * mt * p0[1] + 2 * mt * t * c[1] + t * t * p1[1]))
    return pts
