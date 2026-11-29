"""Stage 5b: per-resonator Purcell filters for the Kähler die (geometry step).

Each readout resonator gets its own quarter-wave filter. The filter runs next to a straight readout line
(gap-coupled in one shared slot, no ground wall between them, 6 um gap) and ends beside the resonator's
shorted end. This step only draws and design-rule-checks the geometry; the electrical coupling is checked next.
Run: python stage3c_readout.py   (writes kahler_die_v3.gds and kahler_die_v3.png)
"""
import json
import math
import numpy as np
from scipy.optimize import brentq
import stage3_layout as s3
from stage3_layout import H, R, W, plen, rounded
from chipset import B

Y_F, PAIR, COUPLED = 9000., 16., 1300.       # readout line y, centre distance of gap-coupled lines, coupled run (um)
Y_RUN = 8434.                                 # resonator run level; the filter sits PAIR above it


def add_filters(L, P, specs, names, rs):
    L.coupled = set()
    # straight readout line from the left edge to the right edge
    pin = L.launcher("FEED:launcher", 0, Y_F, (1, 0), "readout_in"); pout = L.launcher("FEED:launcher", W, Y_F, (-1, 0), "readout_out")
    L.cpw([tuple(pin), tuple(pout)], "FEED:line")
    zones = []
    v = 2.99792458e8 / math.sqrt(B("eps_eff"))
    for (name, wpf, target, X0), side in zip(specs, ("L", "R")):
        Lg, X, Lc = s3.solve_resonator(wpf, target, X0)
        sp = L.cpw(wpf(Lg, X, Lc), f"{name}:res", start="open", end="short")
        L.lengths[f"{name} resonator"] = (plen(sp), target)
        xend = sp[-1][0] if side == "L" else W - sp[-1][0]                 # work in left-side coordinates
        xa, yc = 2800., Y_F - PAIR
        ftarget = v / (4 * rs[name]["f_res_GHz"] * 1e9) * 1e6                # quarter wave at the resonator frequency
        pts = lambda xL: [(xa - COUPLED, yc), (xa, yc), (xa, 8650.), (xL, 8650.), (xL, Y_RUN + PAIR), (xend, Y_RUN + PAIR)]
        xL = brentq(lambda x: plen(rounded(pts(x), R["bend_r"])) - ftarget, 800., xa - 120.)
        P_ = pts(xL) if side == "L" else [(W - x, y) for x, y in pts(xL)]
        sp = L.cpw(P_, f"{name}:filt", start="open", end="short")
        L.lengths[f"{name} filter"] = (plen(sp), ftarget)
        L.coupled |= {frozenset((f"{name}:filt", "FEED:line")), frozenset((f"{name}:filt", f"{name}:res"))}
        zones.append((xa - COUPLED, xa) if side == "L" else (W - xa, W - xa + COUPLED))
    # ground straps along the readout line: wider ones where the filter lies next to it
    for x in np.arange(900., W - 800., 700.):
        if min(abs(x - 2800.), abs(x - (W - 2800.))) < 120:
            continue                                   # a filter leaves the line here
        if any(z0 - 40 < x < z1 + 40 for z0, z1 in zones):
            L.strap((x, Y_F - PAIR / 2), (0, 1), 27.)
        else:
            L.strap((x, Y_F), (0, 1), 11.)


if __name__ == "__main__":
    import stage3b_layout as lay
    P = s3.fmt_targets()
    L = lay.build_kahler(P, {"readout": "pf"})
    res = s3.run(L, "kahler_die_v3.gds", "kahler_die_v3.png", ((1000, 5200), (8000, 9300)))
    json.dump({"drc": res, "lengths_um": {k: list(x) for k, x in L.lengths.items()}, "n_airbridges": len(L.straps)}, open("stage3c_layout_report.json", "w"), indent=2, default=float)
    print("wrote kahler_die_v3.gds, kahler_die_v3.png, stage3c_layout_report.json")
