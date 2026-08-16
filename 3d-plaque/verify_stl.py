"""Independently validate a binary STL: closed, oriented, non-degenerate."""

import struct
import sys

Q = 1e-6  # quantisation for vertex identity (mm)


def check(path):
    with open(path, "rb") as fh:
        data = fh.read()
    count = struct.unpack("<I", data[80:84])[0]
    expect_size = 84 + 50 * count
    print("%s" % path)
    print("  header triangles : %d" % count)
    print("  file size        : %d bytes (expected %d) %s"
          % (len(data), expect_size,
             "OK" if len(data) == expect_size else "MISMATCH"))

    tris = []
    for i in range(count):
        off = 84 + 50 * i
        vals = struct.unpack("<12f", data[off:off + 48])
        tris.append((vals[3:6], vals[6:9], vals[9:12]))

    key = lambda p: (round(p[0] / Q), round(p[1] / Q), round(p[2] / Q))
    directed = {}
    degenerate = 0
    vol = 0.0
    minv = [1e9] * 3
    maxv = [-1e9] * 3
    for (a, b, c) in tris:
        ka, kb, kc = key(a), key(b), key(c)
        if ka == kb or kb == kc or ka == kc:
            degenerate += 1
        ux, uy, uz = b[0] - a[0], b[1] - a[1], b[2] - a[2]
        vx, vy, vz = c[0] - a[0], c[1] - a[1], c[2] - a[2]
        nx, ny, nz = uy * vz - uz * vy, uz * vx - ux * vz, ux * vy - uy * vx
        if (nx * nx + ny * ny + nz * nz) == 0.0:
            degenerate += 1
        vol += (a[0] * (b[1] * c[2] - c[1] * b[2])
                - a[1] * (b[0] * c[2] - c[0] * b[2])
                + a[2] * (b[0] * c[1] - c[0] * b[1])) / 6.0
        for e in ((ka, kb), (kb, kc), (kc, ka)):
            directed[e] = directed.get(e, 0) + 1
        for v in (a, b, c):
            for d in range(3):
                minv[d] = min(minv[d], v[d])
                maxv[d] = max(maxv[d], v[d])

    multi = sum(1 for n in directed.values() if n != 1)
    open_edges = sum(1 for e in directed if (e[1], e[0]) not in directed)
    verts = set()
    for e in directed:
        verts.add(e[0])
    euler = len(verts) - len(directed) // 2 + count

    print("  unique vertices  : %d" % len(verts))
    print("  degenerate facets: %d" % degenerate)
    print("  open edges       : %d" % open_edges)
    print("  overused edges   : %d" % multi)
    print("  euler V-E+F      : %d (2 = single closed shell, 2*shells expected)"
          % euler)
    print("  signed volume    : %.4f cm^3 (%s)"
          % (vol / 1000.0, "outward normals" if vol > 0 else "INVERTED"))
    print("  bounding box     : %.2f x %.2f x %.2f mm  min=(%.2f, %.2f, %.2f)"
          % (maxv[0] - minv[0], maxv[1] - minv[1], maxv[2] - minv[2],
             minv[0], minv[1], minv[2]))
    ok = (len(data) == expect_size and degenerate == 0 and open_edges == 0
          and multi == 0 and vol > 0)
    print("  RESULT           : %s" % ("PASS - watertight & printable"
                                       if ok else "FAIL"))
    print("")
    return ok


if __name__ == "__main__":
    results = [check(p) for p in sys.argv[1:]]
    sys.exit(0 if all(results) else 1)
