"""Stage 6: both final dies in one layout file.

Places kahler_die_v3.gds and hyperkahler_die_v3.gds (compact layout with one Purcell filter per resonator)
side by side in one top cell, with a wafer frame and labels, then reads the result back and checks it.
This is a simple side-by-side placement, not a package or board design.
Needs the two files written by stage3c_readout.py. Run: python stage6_chipset.py
"""
import collections
import gdstk

DIE, GAP, MARGIN = 10000., 400., 500.                       # die size, space between the dies, frame margin (um)
SRC = (("KAHLER", "kahler_die_v3.gds", (0., 0.)), ("HYPERKAHLER", "hyperkahler_die_v3.gds", (DIE + GAP, 0.)))
ok = lambda b: "PASS" if b else "FAIL"


def layer_counts(cell):
    return collections.Counter(p.layer for p in cell.get_polygons())


lib = gdstk.Library(unit=1e-6, precision=1e-9)
top = lib.new_cell("CHIPSET")
parts, srcinfo = {}, {}
for name, path, off in SRC:
    src = gdstk.read_gds(path)
    cell = src.top_level()[0]
    srcinfo[name] = (src.unit, src.precision, layer_counts(cell), cell.bounding_box())
    lib.add(cell)
    top.add(gdstk.Reference(cell, off))
    parts[name] = (cell, off)
width = 2 * DIE + GAP
top.add(gdstk.rectangle((-MARGIN, -MARGIN), (width + MARGIN, DIE + MARGIN), layer=7))                  # wafer frame
top.add(*gdstk.text("KAHLER DIE", 150, (200., -350.), layer=11), *gdstk.text("HYPERKAHLER DIE", 150, (DIE + GAP + 200., -350.), layer=11))
top.add(*gdstk.text("KAHLER-HYPERKAHLER CHIPSET v3 (generic rules)", 150, (200., DIE + 200.), layer=11))
lib.write_gds("chipset_v3.gds")

back = gdstk.read_gds("chipset_v3.gds")
tc = back.top_level()[0]
print("Chipset layout: both final dies in one file")
bb = {}
for ref in tc.references:
    c = ref.cell
    x0, y0 = c.bounding_box()[0]; x1, y1 = c.bounding_box()[1]
    bb[c.name] = (x0 + ref.origin[0], y0 + ref.origin[1], x1 + ref.origin[0], y1 + ref.origin[1])
a, b = sorted(bb.values())
gap = b[0] - a[2]
print(f" die 1 spans x {a[0]:.0f} to {a[2]:.0f} um, die 2 spans x {b[0]:.0f} to {b[2]:.0f} um, space between them {gap:.0f} um")
print(f" both dies are 10 x 10 mm and are separated by at least {GAP:.0f} um: "
      f"{ok(abs(a[2] - a[0] - DIE) < 1 and abs(b[2] - b[0] - DIE) < 1 and abs(a[3] - a[1] - DIE) < 1 and gap >= GAP - 1e-6)}")
sums = collections.Counter()
for v in srcinfo.values():
    sums.update(v[2])
flat_counts = collections.Counter(p.layer for p in tc.get_polygons())
layers = sorted(set(sums) | {7, 11})
print(" polygons per layer (sum of the two dies, then combined file): " +
      ", ".join(f"{l}: {sums.get(l, 0)}/{flat_counts.get(l, 0)}" for l in layers))
print(f" no polygon lost or added on the die layers (1 to 6 and 10): {ok(all(sums[l] == flat_counts.get(l, 0) for l in sums))}")
print(f" source files and combined file all use 1 um units and 1 nm precision: "
      f"{ok(all(abs(v[0] - 1e-6) < 1e-12 and abs(v[1] - 1e-9) < 1e-15 for v in srcinfo.values()) and abs(back.unit - 1e-6) < 1e-12 and abs(back.precision - 1e-9) < 1e-15)}")
fb = tc.bounding_box()
print(f" overall size {fb[1][0] - fb[0][0]:.0f} x {fb[1][1] - fb[0][1]:.0f} um including the frame")

# schematic preview
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
fig, ax = plt.subplots(figsize=(12, 6.5), dpi=100)
for p in tc.get_polygons(layer=1, datatype=0):
    pts = p.points
    ax.fill(pts[:, 0], pts[:, 1], color="#7f8c99", lw=0)
for p in tc.get_polygons(layer=6, datatype=0):
    pts = p.points
    ax.plot(list(pts[:, 0]) + [pts[0, 0]], list(pts[:, 1]) + [pts[0, 1]], color="k", lw=0.8)
for p in tc.get_polygons(layer=7, datatype=0):
    pts = p.points
    ax.plot(list(pts[:, 0]) + [pts[0, 0]], list(pts[:, 1]) + [pts[0, 1]], color="#c62828", lw=1.2, ls="--")
ax.set_aspect("equal"); ax.set_title("chipset_v3.gds: Kähler die (left), hyperkähler die (right), dashed red = wafer frame", fontsize=9)
fig.savefig("chipset_v3.png", bbox_inches="tight"); plt.close(fig)
print("wrote chipset_v3.gds, chipset_v3.png")
