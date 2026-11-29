"""Stage 5b, step 2: electrical check of the per-resonator Purcell filters (Kähler die, drawing from stage3c_readout.py).

Measures, on the drawn geometry, the mutual capacitance (a) between each filter and the readout line over the
gap-coupled run and (b) between each filter and its resonator near their shorted ends. From these:
  filter Q and bandwidth  (side-coupled to a line seen as Z0/2 on both sides),
  resonator-filter coupling g and the resulting readout decay rate kappa = 4 g^2 / kappa_filter.
Approximations: lumped coupling, Lm'/L' taken equal to Cm'/C' for the shorted-end (magnetic) coupling.
Run: python stage5b_check.py
"""
import json
import math
import stage3_layout as s3
import stage3b_layout as lay
import stage4_extract as s4
from chipset import B

MARK = s4.MARK
P = s3.fmt_targets(); rs = P["capacitance"]["resonators"]
Z0, v, Cl = s4.cpw_line()
L = lay.build_kahler(P, {"readout": "pf"}); L.build()
QF, KAPPA = B("Q_purcell"), 1.51                  # wanted filter Q and resonator decay rate (MHz)
print(f"Kähler die, per-resonator filters (design Q = {QF}, resonator decay rate {KAPPA} MHz)")
out = {}
for n, side in (("K0", "L"), ("K1", "R")):
    f = rs[n]["f_res_GHz"]
    lenF = L.lengths[f"{n} filter"][0] * 1e-6
    CF = Cl * lenF / 2                                                    # effective capacitance of the quarter-wave filter
    w = 2 * math.pi * f * 1e9
    cx = 2090. if side == "L" else 10000. - 2090.
    r1 = s4.extract(L, s4.make_window(cx, 8960., 1920, 384))
    Ck = s4.cell(r1, "FEED:line", f"{n}:filt")                            # filter-to-line coupling over the run, fF
    Qe = CF / (w * (Ck * 1e-15) ** 2 * (Z0 / 2))                          # line seen as Z0/2 either side
    kF = f * 1e3 / Qe                                                     # filter linewidth, MHz
    bb = L.net_u[f"{n}:res"].bounds
    xr = bb[2] - 100. if side == "L" else bb[0] + 100.
    r2 = s4.extract(L, s4.make_window(xr, 8450., 768, 384))
    Cm = s4.cell(r2, f"{n}:res", f"{n}:filt")                             # resonator-filter mutual capacitance, fF
    g = (f * 1e3 / 2) * Cm / (CF * 1e15)                                  # coupling in MHz (same form as the capacitive case)
    kap = 4 * g ** 2 / (f * 1e3 / QF)
    Cneed = math.sqrt(CF / (w * QF * (Z0 / 2))) * 1e15
    gneed = math.sqrt(KAPPA * f * 1e3 / QF) / 2
    Cmneed = 2 * gneed * (CF * 1e15) / (f * 1e3)
    run = {"K0": 1820., "K1": 1940.}[n]
    print(f" {n}: filter {lenF * 1e3:.2f} mm at {f:.2f} GHz")
    print(f"   filter-to-line coupling {Ck:.0f} fF -> filter Q {Qe:.0f} (bandwidth {kF:.0f} MHz); Q = {QF} needs {Cneed:.0f} fF, i.e. a run of about {run * Cneed / Ck:.0f} um instead of {run:.0f}")
    print(f"   resonator-filter mutual capacitance {Cm:.1f} fF -> g = {g:.0f} MHz, decay rate {kap:.0f} MHz; {KAPPA} MHz needs {Cmneed:.2f} fF ({gneed:.1f} MHz)")
    ok1, ok2 = 0.75 < Qe / QF < 1.33, 0.5 < Cm / Cmneed < 2
    print(f"   filter bandwidth within 25% of the design: {MARK(ok1)};  resonator coupling within a factor of 2 of the design: {MARK(ok2)}")
    out[n] = {"C_filter_line_fF": Ck, "Q_filter": Qe, "C_res_filter_fF": Cm, "g_MHz": g, "kappa_MHz": kap,
              "run_needed_um": run * Cneed / Ck, "C_res_filter_needed_fF": Cmneed}
json.dump(out, open("stage5b_check.json", "w"), indent=2, default=float)
print("wrote stage5b_check.json")
