"""Stage 5: re-run the circuit model with the capacitances extracted in Stage 4, and check the readout filter.

Part A (circuit): Maxwell capacitance matrix of the islands -> charging energies, anharmonicity, couplings g_ij,
  coupler frequencies, residual ZZ, and gate errors, compared with the Stage 1 and Stage 2 design values.
Part B (readout): Purcell-filter centre frequency from its drawn length, filter-to-line coupling capacitance
  extracted from the layout, the resulting filter Q and bandwidth, and whether the readout resonators fit inside it.

Needs stage2_targets.json, stage1_budget.json and stage4_v2_K.json / stage4_v2_H.json from the earlier stages.
Run: python stage5_circuit.py
"""
import contextlib
import io
import json
import math
import numpy as np
from qiskit.circuit.library import XXPlusYYGate
from qiskit.quantum_info import Operator
from scipy.linalg import expm
from scipy.optimize import brentq
from shapely.ops import nearest_points
import chipset as cs
import stage2_quantization as q2
import stage3_layout as s3
import stage3b_layout as lay
import stage4_extract as s4
from chipset import B, ok

MARK = s4.MARK
KEF = 19.3664                                    # e^2 / (2h) in GHz * fF


def cap_matrix(names, csig, mut):
    C = np.diag([csig[n] for n in names]).astype(float)
    for (a, b), v in mut.items():
        i, j = names.index(a), names.index(b)
        C[i, j] = C[j, i] = -v
    return C


def nzpf(EJ, EC):
    return (EJ / (32 * EC)) ** 0.25


def gpair(Cinv, i, j, EJi, ECi, EJj, ECj):
    """Capacitive coupling in GHz: 4 e^2 (C^-1)_ij n_i n_j / h."""
    return 8 * KEF * Cinv[i, j] * nzpf(EJi, ECi) * nzpf(EJj, ECj)


def quiet(fn, *a, **k):
    with contextlib.redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def cz_error(g_MHz, alpha_MHz):
    old = cs.EC
    cs.EC = abs(alpha_MHz)
    try:
        r = quiet(cs.part_cz, d=4, g=g_MHz, verbose=False)
    finally:
        cs.EC = old
    return r


def exchange_scan(g_MHz, alpha_MHz, d=3):
    """Best coherent error of the full-swap XY gate when the gate time is optimised around pi/(2g)."""
    a = np.diag(np.sqrt(np.arange(1, d)), 1); I = np.eye(d); n = a.T @ a; nn = n @ n - n
    g, al = 2 * np.pi * g_MHz * 1e-3, 2 * np.pi * alpha_MHz * 1e-3
    H = (al / 2) * (np.kron(nn, I) + np.kron(I, nn)) + g * (np.kron(a.T, a) + np.kron(a, a.T))
    t0 = np.pi / (2 * g); idx = [i * d + j for i in (0, 1) for j in (0, 1)]
    Uid = Operator(XXPlusYYGate(np.pi)).data
    best = None
    for t in np.linspace(0.9 * t0, 1.1 * t0, 161):
        Us = expm(-1j * H * t)[np.ix_(idx, idx)]
        phi = np.angle(Us[3, 3] / Uid[3, 3])
        F = abs(np.trace(Uid.conj().T @ (Us @ np.diag([1, 1, 1, np.exp(-1j * phi)])))) ** 2 / 16
        if best is None or F > best[0]:
            best = (F, t)
    return 1 - best[0], best[1]


# ---------------------------------------------------------------- Part A
def part_kahler(P, K):
    print("Kähler die: circuit parameters from the extracted capacitances")
    m = K["tuned"]; names = ["K0", "CP", "K1"]
    C = cap_matrix(names, {"K0": m["Csig_K0"], "CP": m["Csig_CP"], "K1": m["Csig_K1"]},
                   {("K0", "CP"): m["C_qc_K0"], ("CP", "K1"): m["C_qc_K1"], ("K0", "K1"): m["C_qq"]})
    Ci = np.linalg.inv(C); EC = KEF * np.diag(Ci)
    print(f" charging energies EC: K0 {1e3 * EC[0]:.1f}, coupler {1e3 * EC[1]:.1f}, K1 {1e3 * EC[2]:.1f} MHz (Stage 2: {P['transmons']['kahler_die']['EC_MHz']:.1f} MHz)")
    tr = P["transmons"]["kahler_die"]; sk = P["capacitance"]
    parks = {"K0": 4.85, "K1": 4.45}
    out = {"EC_MHz": (1e3 * EC).tolist()}
    EJ, al = {}, {}
    for n, i in (("K0", 0), ("K1", 2)):
        EJ[n] = q2.EJ_at(parks[n], EC[i]); al[n] = q2.f01_alpha(EJ[n], EC[i])[1] * 1e3
        fmax = q2.f01_alpha(tr["EJ_sum_GHz"], EC[i])[0]
        print(f" {n}: α at {parks[n]} GHz = {al[n]:.1f} MHz, f_max with the Stage 2 junction = {fmax:.3f} GHz (design 5.000)")
    out["alpha_MHz"] = al
    gqq = 1e3 * gpair(Ci, 0, 2, EJ["K0"], EC[0], EJ["K1"], EC[2])

    def gs(fc):
        ejc = q2.EJ_at(fc, EC[1])
        return (1e3 * gpair(Ci, 0, 1, EJ["K0"], EC[0], ejc, EC[1]), 1e3 * gpair(Ci, 1, 2, ejc, EC[1], EJ["K1"], EC[2]))

    def geff(fc, f0=4.85, f1=4.45):
        g1, g2 = gs(fc)
        return q2.g_eff(f0, f1, fc, gqq, g1, g2)
    g1, g2 = gs(6.11)
    print(f" direct qubit-qubit g = {gqq:.2f} MHz (design {B('g_direct_MHz')}); qubit-coupler g at a 6.11 GHz coupler = {g1:.0f} and {g2:.0f} MHz (design {B('g_qc_MHz')})")
    wc0 = brentq(geff, 5.2, 6.95)
    wcz = brentq(lambda w: q2.g_eff(4.85, 4.85 - 0.22, w, gqq, *gs(w)) + B("g_cz_eff_MHz"), 5.0, 6.9)
    print(f" zero coupling at coupler = {wc0:.2f} GHz (Stage 2: {P['coupler']['f_zero_coupling_GHz']:.2f}); CZ point at {wcz:.2f} GHz (Stage 2: {P['coupler']['f_cz_GHz']:.2f})")
    zz = q2.dressed_zz([4.85, 4.45, wc0], [al["K0"] * 1e-3, al["K1"] * 1e-3, -EC[1]], {(0, 1): gqq * 1e-3, (0, 2): gs(wc0)[0] * 1e-3, (1, 2): gs(wc0)[1] * 1e-3})[(0, 1)]
    print(f" idle ZZ at zero coupling = {zz:+.3f} MHz")
    ez = cz_error(B("g_cz_eff_MHz"), np.mean(list(al.values())))
    print(f" CZ at the extracted α: time {ez['time_ns']:.1f} ns, unitary error {ez['unitary_error']:.2e}, with T1/T2 {ez['lindblad_error']:.2e}")
    out.update({"g_qq_MHz": gqq, "g_qc_MHz": [g1, g2], "f_zero_GHz": wc0, "f_cz_GHz": wcz, "zz_idle_MHz": zz, "cz": ez})
    print(f" the coupler's own capacitive path adds to the direct coupling ({gqq:.1f} MHz against the {B('g_direct_MHz')} MHz Stage 2 assumed); this moves the zero-coupling point down by {P['coupler']['f_zero_coupling_GHz'] - wc0:.2f} GHz")
    fmin_c, fmax_c = P["coupler"]["f_min_GHz"], B("coupler_fmax_GHz")
    feasible = all(max(4.85, 4.45) + 0.3 < w < fmax_c - 0.01 and w > fmin_c for w in (wc0, wcz))
    print(f" zero-coupling and CZ coupler frequencies lie 0.3 GHz above the qubits and inside the coupler range [{fmin_c:.2f}, {fmax_c - 0.01:.2f}] GHz, idle ZZ < {B('zz_tol_MHz')} MHz, CZ error < 5e-3: "
          f"{MARK(feasible and abs(zz) < B('zz_tol_MHz') and ez['lindblad_error'] < 5e-3)}")
    return out


def part_hyper(P, Hh, S1):
    print("Hyperkähler die: circuit parameters from the extracted capacitances")
    m = Hh["tuned"]; names = ["H0", "H1", "H2"]
    C = cap_matrix(names, {n: m[f"Csig_{n}"] for n in names}, {("H0", "H1"): m["C_e01"], ("H0", "H2"): m["C_e02"], ("H1", "H2"): m["C_e12"]})
    Ci = np.linalg.inv(C); EC = KEF * np.diag(Ci)
    print(f" charging energies EC: {', '.join(f'{n} {1e3 * e:.1f}' for n, e in zip(names, EC))} MHz (Stage 2: {P['transmons']['hyperkahler_die']['EC_MHz']:.1f} MHz)")
    pairs = [(0, 1), (0, 2), (1, 2)]
    parks = [4.15, 4.70, 5.25]
    out = {"EC_MHz": (1e3 * EC).tolist()}
    # operating point (all qubits at 5.0 GHz)
    EJo = [q2.EJ_at(5.0, e) for e in EC]
    alo = [q2.f01_alpha(ej, e)[1] * 1e3 for ej, e in zip(EJo, EC)]
    gop = [1e3 * gpair(Ci, i, j, EJo[i], EC[i], EJo[j], EC[j]) for i, j in pairs]
    print(f" at 5.0 GHz: α = {', '.join(f'{a:.1f}' for a in alo)} MHz; g(H0-H1, H0-H2, H1-H2) = {', '.join(f'{g:.1f}' for g in gop)} MHz (design {B('g_tri_MHz')})")
    fm = [q2.f01_alpha(P['transmons']['hyperkahler_die']['EJ_sum_GHz'], e)[0] for e in EC]
    print(f" f_max with the Stage 2 junction: {', '.join(f'{f:.3f}' for f in fm)} GHz (design 5.500)")
    # idle ZZ at the parking frequencies
    EJp = [q2.EJ_at(f, e) for f, e in zip(parks, EC)]
    alp = [q2.f01_alpha(ej, e)[1] for ej, e in zip(EJp, EC)]
    G = {(i, j): gpair(Ci, i, j, EJp[i], EC[i], EJp[j], EC[j]) for i, j in pairs}
    zz = q2.dressed_zz(parks, alp, G, d=4)
    print(f" idle ZZ at parking: {', '.join(f'H{a}-H{b} {v:+.2f}' for (a, b), v in zz.items())} MHz")
    gm, am = float(np.mean(gop)), float(np.mean(alo))
    cz = cz_error(gm, am)
    e_new, t_new = exchange_scan(gm, am); e_old, t_old = exchange_scan(B("g_tri_MHz"), cs.ALPHA)
    ex_err = e_new + cs.coherence_error(t_new * 1e0, 2)
    print(f" XY exchange with the gate time optimised: design values (g {B('g_tri_MHz')} MHz, α {cs.ALPHA:.0f} MHz) {e_old:.2e} at {t_old:.1f} ns; "
          f"extracted values (g {gm:.1f} MHz, α {am:.0f} MHz) {e_new:.2e} at {t_new:.1f} ns")
    print(f" CZ error with T1/T2 {cz['lindblad_error']:.2e} (Stage 1: {S1['budget']['hyperkahler_die']['cz']:.2e})")
    out.update({"alpha_op_MHz": alo, "g_op_MHz": gop, "zz_idle_MHz": {f"H{a}-H{b}": v for (a, b), v in zz.items()},
                "exchange": {"time_ns": t_new, "coherent_error": e_new, "design_coherent_error": e_old}, "cz": cz})
    print(f" g within 15% of design for every pair, |ZZ| < {B('zz_tol_MHz')} MHz, exchange error < 1e-2: "
          f"{MARK(all(abs(g / B('g_tri_MHz') - 1) < 0.15 for g in gop) and max(abs(v) for v in zz.values()) < B('zz_tol_MHz') and ex_err < 1e-2)}")
    return out


# ---------------------------------------------------------------- Part B
def gap_capacitance(L, a, b):
    pa, pb = nearest_points(L.net_u[a], L.net_u[b])
    cx, cy = (pa.x + pb.x) / 2, (pa.y + pb.y) / 2
    r = s4.extract(L, s4.make_window(cx, cy, 384, 192))
    return s4.cell(r, a, b), pa.distance(pb)


def part_readout(P, tag, L, res_names, Qassumed):
    Z0, v, Cl = s4.cpw_line()
    rs = P["capacitance"]["resonators"]
    lenF = L.lengths["Purcell filter"][0] * 1e-6
    fF = v / (2 * lenF) / 1e9
    fr = {n: rs[n]["f_res_GHz"] for n in res_names}
    Cr = Cl * lenF / 2
    print(f"{tag} die: Purcell filter {lenF * 1e3:.2f} mm -> centre {fF:.3f} GHz; resonators {', '.join(f'{n} {f:.2f}' for n, f in fr.items())} GHz")
    cin, gin = gap_capacitance(L, "IN:line", "FIL:line"); cout, gout = gap_capacitance(L, "OUT:line", "FIL:line")
    w = 2 * math.pi * fF * 1e9
    qe = lambda c: Cr / (w * (c * 1e-15) ** 2 * Z0)
    Ql = 1 / (1 / qe(cin) + 1 / qe(cout))
    Cneed = math.sqrt(Cr / (w * 2 * Qassumed * Z0)) * 1e15
    print(f" end-gap coupling capacitors (extracted): input {cin:.2f} fF ({gin:.0f} um gap), output {cout:.2f} fF ({gout:.0f} um gap)")
    print(f" loaded filter Q = {Ql:.0f}, bandwidth {fF * 1e3 / Ql:.2f} MHz; Stage 1 assumed Q = {Qassumed} ({fF * 1e3 / Qassumed:.0f} MHz); a Q of {Qassumed} needs about {Cneed:.0f} fF per end")
    print(f" filter centre within 1% of the mean resonator frequency: {ok(abs(fF / np.mean(list(fr.values())) - 1) < 0.01)}")
    print(f" extracted filter coupling within a factor of 2 of what Q = {Qassumed} needs: {MARK(0.5 < cin / Cneed < 2 and 0.5 < cout / Cneed < 2)}")
    half = fF * 1e3 / (2 * Qassumed)
    off = {n: abs(f - fF) * 1e3 for n, f in fr.items()}
    print(f" distance of each resonator from the filter centre (MHz): {', '.join(f'{n} {o:.0f}' for n, o in off.items())}; half-bandwidth at Q = {Qassumed} is {half:.0f} MHz")
    inside = all(o < half for o in off.values())
    print(f" every resonator inside the Q = {Qassumed} filter band: {MARK(inside)}")
    span = max(off.values())
    Qcover = fF * 1e3 / (2 * span)
    q = P["capacitance"]["resonators"]
    print(f" a single filter covering them all needs Q below {Qcover:.1f}; Purcell limits at that Q (Stage 1 formula, bare limit about 36 us):")
    worst = 1e9
    for n in res_names:
        fq = {"K0": 4.85, "K1": 4.45, "H0": 4.15, "H1": 4.70, "H2": 5.25}[n]
        D = fq - fr[n]; kap = 2 * math.pi * 1.51e6
        gam = kap * (0.1 / abs(D)) ** 2 * (fq / fr[n]) * fr[n] / (2 * Qcover * abs(D))
        t1 = 1e6 / gam; worst = min(worst, t1)
    print(f"  worst qubit: T1 limit {worst:.0f} us (needs more than 5 x T1 = {5 * B('T1_us'):.0f} us): {MARK(worst > 5 * B('T1_us'))}")
    return {"filter_centre_GHz": fF, "Cin_fF": cin, "Cout_fF": cout, "Q_loaded": Ql, "Q_needed_C_fF": Cneed,
            "inside_band": inside, "Q_to_cover": Qcover, "worst_T1_cover_us": worst}


if __name__ == "__main__":
    P = s3.fmt_targets(); S1 = json.load(open("stage1_budget.json"))
    K, Hh = json.load(open("stage4_v2_K.json")), json.load(open("stage4_v2_H.json"))
    report = {"kahler": part_kahler(P, K), "hyperkahler": part_hyper(P, Hh, S1)}
    LK, LH = lay.build_kahler(P), lay.build_hyper(P)
    LK.build(); LH.build()
    report["readout_kahler"] = part_readout(P, "Kähler", LK, ["K0", "K1"], B("Q_purcell"))
    report["readout_hyperkahler"] = part_readout(P, "Hyperkähler", LH, ["H0", "H1", "H2"], B("Q_purcell"))
    json.dump(report, open("stage5_circuit.json", "w"), indent=2, default=float)
    print("wrote stage5_circuit.json")
