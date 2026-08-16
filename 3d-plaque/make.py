"""Build 3D-printable STL models of the text "what else"."""

import math
import os

import solid
import ttfglyphs
from solid import UNITS_PER_MM, Mesh, Prepared, boundary_edges, mm

FONT = "/usr/share/fonts/google-noto/NotoSans-Bold.ttf"
TEXT = "what else"
OUT_DIR = os.path.dirname(os.path.abspath(__file__))

TARGET_TEXT_WIDTH = 90.0   # mm, advance-width of the whole string
MARGIN = 7.0               # mm, plate border around the text
CORNER_R = 4.0             # mm, plate corner radius
PLATE_T = 2.4              # mm, plate thickness
EMBOSS_H = 1.6             # mm, how far the letters stand out of the plate
TEXT_ONLY_T = 4.0          # mm, thickness of the standalone-letters version


def shoelace(contour):
    a = 0
    n = len(contour)
    for i in range(n):
        x0, y0 = contour[i]
        x1, y1 = contour[(i + 1) % n]
        a += x0 * y1 - x1 * y0
    return a / 2.0


def letter_contours():
    font = ttfglyphs.TTF(FONT)
    upem = font.units_per_em
    flatness = upem * 0.035

    total_adv = sum(font.advance(font.glyph_id(c)) for c in TEXT)
    s = TARGET_TEXT_WIDTH / float(total_adv)   # mm per font unit

    raw, pen = [], 0.0
    for ch in TEXT:
        gid = font.glyph_id(ch)
        if gid == 0 and ch != " ":
            raise SystemExit("glyph missing for %r" % ch)
        for cont in font.glyph_outline(gid, flatness):
            raw.append([((pen + x) * s, y * s) for (x, y) in cont])
        pen += font.advance(gid)

    xs = [p[0] for c in raw for p in c]
    ys = [p[1] for c in raw for p in c]
    dx, dy = -min(xs), -min(ys)
    info = {
        "units_per_em": upem,
        "em_mm": upem * s,
        "text_w": max(xs) - min(xs),
        "text_h": max(ys) - min(ys),
        "advance_w": TARGET_TEXT_WIDTH,
    }
    return [[(mm(x + dx), mm(y + dy)) for (x, y) in c] for c in raw], info


def rounded_rect(x0, y0, x1, y1, r, seg=16):
    """CCW rounded rectangle in integer units."""
    pts = []
    corners = [(x1 - r, y0 + r, -90.0), (x1 - r, y1 - r, 0.0),
               (x0 + r, y1 - r, 90.0), (x0 + r, y0 + r, 180.0)]
    for (cx, cy, a0) in corners:
        for k in range(seg + 1):
            a = math.radians(a0 + 90.0 * k / seg)
            pts.append((mm(cx + r * math.cos(a)), mm(cy + r * math.sin(a))))
    return solid._dedupe(pts)


def build():
    letters, info = letter_contours()
    lx0 = min(p[0] for c in letters for p in c) / float(UNITS_PER_MM)
    ly0 = min(p[1] for c in letters for p in c) / float(UNITS_PER_MM)
    lx1 = max(p[0] for c in letters for p in c) / float(UNITS_PER_MM)
    ly1 = max(p[1] for c in letters for p in c) / float(UNITS_PER_MM)

    plate = rounded_rect(lx0 - MARGIN, ly0 - MARGIN,
                         lx1 + MARGIN, ly1 + MARGIN, CORNER_R)

    print("font            : %s" % os.path.basename(FONT))
    print("em size         : %.2f mm (unitsPerEm %d)" % (info["em_mm"],
                                                         info["units_per_em"]))
    print("text ink size   : %.2f x %.2f mm" % (info["text_w"], info["text_h"]))
    print("letter contours : %d" % len(letters))

    # ---------------------------------------------------------- plaque model
    prep = Prepared({"plate": plate_group(plate), "letters": letters})
    print("slab lines      : %d" % len(prep.Y))

    cap_letters = prep.cap(["letters"])
    cap_plate = prep.cap(["plate"])
    cap_top = prep.cap(["plate", "letters"])          # plate face, letters cut out

    # cross-check the even-odd areas against independent shoelace sums
    a_letters = prep.area(["letters"])
    a_letters_ref = abs(sum(shoelace(c) for c in letters))
    a_plate = prep.area(["plate"])
    a_plate_ref = abs(shoelace(plate))
    a_top = prep.area(["plate", "letters"])
    print("area letters    : %.3f mm^2 (shoelace %.3f, diff %.2e)" % (
        a_letters / UNITS_PER_MM ** 2, a_letters_ref / UNITS_PER_MM ** 2,
        abs(a_letters - a_letters_ref) / UNITS_PER_MM ** 2))
    print("area plate      : %.3f mm^2 (shoelace %.3f, diff %.2e)" % (
        a_plate / UNITS_PER_MM ** 2, a_plate_ref / UNITS_PER_MM ** 2,
        abs(a_plate - a_plate_ref) / UNITS_PER_MM ** 2))
    print("area plate-cut  : %.3f mm^2 (plate-letters %.3f)" % (
        a_top / UNITS_PER_MM ** 2, (a_plate - a_letters) / UNITS_PER_MM ** 2))

    for name, tris, ref in (("letters", cap_letters, a_letters),
                            ("plate", cap_plate, a_plate),
                            ("top", cap_top, a_top)):
        tot = sum(shoelace(t) for t in tris)
        assert abs(tot - ref) < 1.0, (name, tot, ref)

    z_bot, z_mid, z_top = 0, mm(PLATE_T), mm(PLATE_T + EMBOSS_H)
    m = Mesh()
    m.cap(cap_plate, z_bot, up=False)                  # underside
    m.cap(cap_top, z_mid, up=True)                     # plate top, letters cut
    m.cap(cap_letters, z_top, up=True)                 # letter tops
    m.walls(boundary_edges(cap_plate), z_bot, z_mid)   # plate sides
    m.walls(boundary_edges(cap_letters), z_mid, z_top)  # letter sides
    finish(m, "what-else-plaque.stl", "what else - plaque",
           expected=(a_plate * PLATE_T + a_letters * EMBOSS_H) / UNITS_PER_MM ** 2)

    # ------------------------------------------------------- letters-only model
    prep2 = Prepared({"letters": letters})
    cap2 = prep2.cap(["letters"])
    a2 = prep2.area(["letters"])
    m2 = Mesh()
    m2.cap(cap2, 0, up=False)
    m2.cap(cap2, mm(TEXT_ONLY_T), up=True)
    m2.walls(boundary_edges(cap2), 0, mm(TEXT_ONLY_T))
    finish(m2, "what-else-letters-only.stl", "what else - letters only",
           expected=a2 * TEXT_ONLY_T / UNITS_PER_MM ** 2)

    preview(cap_top, cap_letters, cap_plate)
    return letters, plate


def plate_group(plate):
    return [plate]


def finish(m, name, header, expected):
    path = os.path.join(OUT_DIR, name)
    problems = m.check()
    vol = m.volume_mm3()
    (bx0, by0, bz0), (bx1, by1, bz1) = m.bounds_mm()
    n = m.write_stl(path, header)
    print("")
    print("=== %s" % name)
    print("  triangles     : %d  (%.2f MB)" % (n, os.path.getsize(path) / 1e6))
    print("  size          : %.2f x %.2f x %.2f mm" % (bx1 - bx0, by1 - by0,
                                                       bz1 - bz0))
    print("  origin        : (%.2f, %.2f, %.2f)" % (bx0, by0, bz0))
    print("  volume        : %.3f cm^3 (expected %.3f, diff %.2e)" % (
        vol / 1000.0, expected / 1000.0, abs(vol - expected)))
    print("  watertight    : %s" % ("YES" if not problems else
                                    "NO -> " + "; ".join(problems)))
    assert not problems, problems
    assert abs(vol - expected) < 1e-6 * expected, (vol, expected)


def preview(cap_top, cap_letters, cap_plate):
    xs = [p[0] for t in cap_plate for p in t]
    ys = [p[1] for t in cap_plate for p in t]
    bbox = (min(xs) / float(UNITS_PER_MM), min(ys) / float(UNITS_PER_MM),
            max(xs) / float(UNITS_PER_MM), max(ys) / float(UNITS_PER_MM))
    scaled = lambda tris: [tuple((p[0] / float(UNITS_PER_MM),
                                 p[1] / float(UNITS_PER_MM)) for p in t)
                           for t in tris]
    path = os.path.join(OUT_DIR, "preview-top.png")
    w, h = solid.render_preview(path, [(scaled(cap_top), (215, 215, 210)),
                                       (scaled(cap_letters), (30, 30, 35))], bbox)
    print("")
    print("preview         : %s (%dx%d)" % (os.path.basename(path), w, h))


if __name__ == "__main__":
    build()
