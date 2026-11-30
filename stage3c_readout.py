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

Y_F, PAIR = 9000., 16.                        # readout line y, centre distance of the gap-coupled lines (no ground wall)
RUN = {"K0": 1820., "K1": 1940.}             # filter run beside the readout line (um), sized from the Stage 5b measurement
XA, PAIR_R, LC = 3000., 28., 100.             # where the filter leaves the line; centre distance to the resonator (ground wall between); resonator run (um)
Y_RUN = 8434.                                 # resonator run level


def add_filters(L, P, specs, names, rs):
    L.coupled = set()
    # straight readout line from the left edge to the right edge
    pin = L.launcher("FEED:launcher", 0, Y_F, (1, 0), "readout_in"); pout = L.launcher("FEED:launcher", W, Y_F, (-1, 0), "readout_out")
    L.cpw([tuple(pin), tuple(pout)], "FEED:line")
    zones = []
    v = 2.99792458e8 / math.sqrt(B("eps_eff"))
    for (name, wpf, target, X0), side in zip(specs, ("L", "R")):
        Lg, X, Lc = s3.solve_resonator(wpf, target, X0, LC)
        sp = L.cpw(wpf(Lg, X, Lc), f"{name}:res", start="open", end="short")
        L.lengths[f"{name} resonator"] = (plen(sp), target)
        L.res_end = getattr(L, "res_end", {}); L.res_end[name] = (float(sp[-1][0]), float(sp[-2][0]))
        xend = sp[-1][0] if side == "L" else W - sp[-1][0]                 # work in left-side coordinates
        xa, yc = XA, Y_F - PAIR
        ftarget = v / (4 * rs[name]["f_res_GHz"] * 1e9) * 1e6                # quarter wave at the resonator frequency
        pts = lambda xL: [(xa - RUN[name], yc), (xa, yc), (xa, 8650.), (xL, 8650.), (xL, Y_RUN + PAIR_R_K[name]), (xend, Y_RUN + PAIR_R_K[name])]
        xL = brentq(lambda x: plen(rounded(pts(x), R["bend_r"])) - ftarget, 800., xa - 120.)
        P_ = pts(xL) if side == "L" else [(W - x, y) for x, y in pts(xL)]
        sp = L.cpw(P_, f"{name}:filt", start="open", end="short")
        L.lengths[f"{name} filter"] = (plen(sp), ftarget)
        L.coupled |= {frozenset((f"{name}:filt", "FEED:line"))}
        zones.append((xa - RUN[name], xa) if side == "L" else (W - xa, W - xa + RUN[name]))
    # ground straps along the readout line: wider ones where the filter lies next to it
    for x in np.arange(900., W - 800., 700.):
        if min(abs(x - XA), abs(x - (W - XA))) < 120:
            continue                                   # a filter leaves the line here
        if any(z0 - 40 < x < z1 + 40 for z0, z1 in zones):
            L.strap((x, Y_F - PAIR / 2), (0, 1), 27.)
        else:
            L.strap((x, Y_F), (0, 1), 11.)


LC_H = {"H2": 130.}                                   # longer side-by-side stretch where the coupling needs a fine adjustment
PAIR_R_K = {"K0": 30., "K1": 29.}                    # same, Kähler die
PAIR_R_H = {"H0": 28., "H1": 29., "H2": 32.}        # centre distance between resonator and filter (wider = weaker coupling)
RUN_H = {"H0": 2040., "H1": 1860., "H2": 1710.}      # starting sizes from the Kähler measurement, refined by stage5b_check.py


def add_filters_hk(L, P, specs, rs):
    """Hyperkähler die: H0 filter from the left, H1 from the right (mirror images), H2 in the middle."""
    L.coupled = set(); L.res_end = {}
    pin = L.launcher("FEED:launcher", 0, Y_F, (1, 0), "readout_in"); pout = L.launcher("FEED:launcher", W, Y_F, (-1, 0), "readout_out")
    L.cpw([tuple(pin), tuple(pout)], "FEED:line")
    v = 2.99792458e8 / math.sqrt(B("eps_eff"))
    zones, drops = [], []
    for (name, wpf, target, X0) in specs:
        Lg, X, Lc = s3.solve_resonator(wpf, target, X0, LC_H.get(name, LC))
        sp = L.cpw(wpf(Lg, X, Lc), f"{name}:res", start="open", end="short")
        L.lengths[f"{name} resonator"] = (plen(sp), target)
        L.res_end[name] = (float(sp[-1][0]), float(sp[-2][0]))
        ftarget = v / (4 * rs[name]["f_res_GHz"] * 1e9) * 1e6
        yc, xr_end, run = Y_F - PAIR, sp[-1][0], RUN_H[name]
        if name == "H2":
            pts = lambda xL: [(5700. - run, yc), (5700., yc), (5700., 8750.), (xL, 8750.), (xL, 8650.), (5700., 8650.), (5700., Y_RUN + PAIR_R_H[name]), (xr_end, Y_RUN + PAIR_R_H[name])]
            xL = brentq(lambda x: plen(rounded(pts(x), R["bend_r"])) - ftarget, 4200., 5600.)
            P_ = pts(xL); zones.append((5700. - run, 5700.)); drops.append(5700.)
        else:
            side = "L" if name == "H0" else "R"
            xe = xr_end if side == "L" else W - xr_end                      # left-side coordinates
            pts = lambda xL: [(XA - run, yc), (XA, yc), (XA, 8650.), (xL, 8650.), (xL, Y_RUN + PAIR_R_H[name]), (xe, Y_RUN + PAIR_R_H[name])]
            xL = brentq(lambda x: plen(rounded(pts(x), R["bend_r"])) - ftarget, 800., XA - 120.)
            P_ = pts(xL) if side == "L" else [(W - x, y) for x, y in pts(xL)]
            zones.append((XA - run, XA) if side == "L" else (W - XA, W - XA + run)); drops += [XA, W - XA] if side == "L" else []
        sp2 = L.cpw(P_, f"{name}:filt", start="open", end="short")
        L.lengths[f"{name} filter"] = (plen(sp2), ftarget)
        L.coupled |= {frozenset((f"{name}:filt", "FEED:line"))}
    for x in np.arange(900., W - 800., 700.):
        if any(abs(x - d) < 120 for d in drops):
            continue
        if any(z0 - 40 < x < z1 + 40 for z0, z1 in zones):
            L.strap((x, Y_F - PAIR / 2), (0, 1), 27.)
        else:
            L.strap((x, Y_F), (0, 1), 11.)


if __name__ == "__main__":
    import stage3b_layout as lay
    P = s3.fmt_targets()
    import sys
    hk = len(sys.argv) > 1 and sys.argv[1] == "H"
    L = (lay.build_hyper if hk else lay.build_kahler)(P, {"readout": "pf"})
    tag = "hyperkahler" if hk else "kahler"
    res = s3.run(L, f"{tag}_die_v3.gds", f"{tag}_die_v3.png", ((1000, 9000), (7600, 9300)) if hk else ((1000, 5200), (8000, 9300)))
    json.dump({"drc": res, "lengths_um": {k: list(x) for k, x in L.lengths.items()}, "n_airbridges": len(L.straps)}, open(f"stage3c_{tag}_layout_report.json", "w"), indent=2, default=float)
    print(f"wrote {tag}_die_v3.gds, {tag}_die_v3.png")
