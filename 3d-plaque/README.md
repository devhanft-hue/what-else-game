# "what else" — 3D printable models

Two ready-to-print binary STL files of the text **what else**, set in Noto Sans Bold.

| File | Size (mm) | Volume | Triangles |
|---|---|---|---|
| `what-else-plaque.stl` | 103.0 × 28.5 × 4.0 | 7.79 cm³ | 58,412 |
| `what-else-letters-only.stl` | 89.0 × 14.5 × 4.0 | 1.98 cm³ | 36,700 |

- **plaque** — raised text on a rounded-corner plate (2.4 mm plate + 1.6 mm raised letters). One
  single solid, prints flat on the bed with no supports. This is the one to print.
- **letters-only** — the 8 glyphs as separate 4 mm-thick solids, for embedding in another model,
  multi-material/colour swaps, or gluing onto a surface. Note that the letters are unconnected, so
  they print as separate objects.

Both files sit on `Z = 0` and are validated watertight: no open edges, no reversed or overused
edges, no degenerate facets, outward-facing normals.

## Printing

Lay flat, no supports. 0.2 mm layers puts 8 layers in the raised text. For the best-looking
letters on the plaque, print the plate in one colour and add a filament change at Z = 2.4 mm.

## Regenerating / customising

```bash
python3 make.py                                        # rebuild both STLs + preview PNG
python3 verify_stl.py what-else-plaque.stl             # re-validate a file
```

Knobs at the top of `make.py`: `TEXT`, `FONT`, `TARGET_TEXT_WIDTH`, `MARGIN`, `CORNER_R`,
`PLATE_T`, `EMBOSS_H`, `TEXT_ONLY_T`. Any static `.ttf` works; other fonts are in
`/usr/share/fonts/google-noto/`. Changing `TEXT` re-lays out and re-sizes the plate automatically.

## How it works

The sandbox has no CAD tools, no geometry libraries and no network, so this is plain Python 3 with
only the standard library.

- `ttfglyphs.py` — minimal TrueType reader: table directory, `head`/`maxp`/`loca`/`hmtx`, `cmap`
  formats 4 and 12, `glyf` simple and composite glyphs. Quadratic B-splines (including implied
  on-curve midpoints) are flattened to polygons.
- `solid.py` — geometry. All coordinates are integers in units of 0.1 µm, so vertex comparisons are
  exact and the mesh is edge-matched by construction rather than by tolerance.
  - Cap faces use a **scanline trapezoid decomposition** with the even-odd fill rule, which handles
    letter counters as holes with no special-casing. Trapezoids are split into triangles by a strip
    walk between their two horizontal chains, so no zero-area facets are ever emitted.
  - Every cap of a model shares one global slab structure and one global set of x-events, so shared
    contours are subdivided identically in each cap and no T-junctions can arise.
  - Side walls are generated from the *boundary edges of the cap above them*, which makes the
    top/wall/bottom seams match exactly by construction.
  - Also contains a pure-stdlib PNG writer used for `preview-top.png`.
- `make.py` — text layout, plate outline, model assembly, self-checks.
- `verify_stl.py` — reads a finished `.stl` back off disk and checks it independently.

Correctness is cross-checked rather than assumed: even-odd areas from the slab decomposition are
compared against independent shoelace sums of the source contours, triangulated area is compared
against that, and mesh volume is compared against `area × height`. All agree to within floating
point noise. The Euler characteristic of the letters-only mesh is 10, matching 8 shells of which
three (`a`, `e`, `e`) have genus 1 from their counters.
