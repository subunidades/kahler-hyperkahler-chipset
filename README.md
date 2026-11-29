# Kähler / Hyperkähler Quantum Chipset

A pre-layout design model, in Qiskit, for a two-die superconducting chipset built from the
quantum-mechanics operator classes: unitary, Hermitian, projector, density matrix,
resolvent, Pauli and Hadamard.

| Die | Hardware | Geometry |
|---|---|---|
| **Kähler die** | 2 flux-tunable transmons, 1 coupler | Pure-state space CP³ with the Fubini–Study metric and Kähler form |
| **Hyperkähler die** | 3 flux-tunable transmons in a triangle, SU(2)-symmetric Heisenberg coupling | Quaternion triple I, J, K from -iσ; sphere of complex structures |

## Architecture

```mermaid
flowchart TD
    A["Operators"] --> B["Kähler core"]
    A --> C["Hyperkähler core"]
    B --> D["Kähler die<br/>2 qubits"]
    C --> E["Hyperkähler die<br/>3 qubits"]
    D --> F["Native gates<br/>rz, sx, x, cz"]
    E --> F
    F --> G["Compile and verify"]
    F --> H["Transmon gate model"]
    G --> I["chipset_spec.json"]
    H --> I
```

## Run it on GitHub Codespaces

A Codespace is a computer in the cloud that opens VS Code in your browser. You need a GitHub account and a repository that contains all the files from the Files table below at the top level (not inside a subfolder).

1. **Put the files in your repository.** On the repository page choose **Add file, Upload files**, drag in all the files, and choose **Commit changes**. Do not upload `README_19.md` or any old copies.
2. **Open a Codespace.** On the repository page click the green **Code** button, open the **Codespaces** tab, and choose **Create codespace on main**. Wait one to two minutes for the editor to load.
3. **Open a terminal.** In the editor use the menu **Terminal, New Terminal**. The terminal opens inside your repository folder.
4. **Install the requirements (once per Codespace):**

       pip install -r requirements.txt

5. **Run everything:**

       bash run_all.sh

   It runs twelve Python script runs in order. `stage4_extract.py` takes about 4 to 6 minutes; the rest take a few minutes in total. Run it this way rather than file by file, because `stage3_layout.py` needs the file `stage2_targets.json` that `stage2_quantization.py` writes.
6. **Check it worked.** A healthy run prints 188 lines containing `PASS` and none containing `FAIL`. It also prints 6 lines containing `NOT MET` at the very end. These are the Stage 5 readout-filter findings (see Stage 5 results below), not errors. To count them:

       bash run_all.sh | grep -c FAIL

   This should print `0`.
7. **Get the results.** The run creates these files in the repository folder: `chipset_spec.json`, `stage1_budget.json`, `stage2_targets.json`, `stage3_layout_report.json`, `stage3b_layout_report.json`, `stage4_v2_extracted.json`, `stage4_v2_K.json`, `stage4_v2_H.json`, `stage5_circuit.json`, `stage3c_kahler_layout_report.json`, `stage3c_hyperkahler_layout_report.json`, `kahler_die_v3.gds`, `hyperkahler_die_v3.gds` (per-resonator filters), the layout files `kahler_die.gds` and `hyperkahler_die.gds` (first floorplan) and `kahler_die_v2.gds`, `hyperkahler_die_v2.gds`, `kahler_die_v2_stage4.gds`, `hyperkahler_die_v2_stage4.gds` (compact layout), and `.png` previews. `stage4_ckpt_*.json` are progress files and can be ignored. Click a `.png` in the Explorer panel on the left to view it. To download a file, right-click it and choose **Download**. To open a `.gds` file you need a layout viewer such as KLayout (free), on your own computer.
8. **Save your results (optional).** In the terminal run:

       git add -A
       git commit -m "Add run results"
       git push

9. **Stop the Codespace when finished.** It stops by itself after a period of inactivity. You can also stop or delete it at github.com/codespaces. Free accounts have a monthly allowance of Codespace hours.

### If something goes wrong

| Problem | Fix |
|---|---|
| `ModuleNotFoundError` | Run `pip install -r requirements.txt` again |
| `FileNotFoundError: stage2_targets.json` | Run `bash run_all.sh` instead of `python stage3_layout.py` on its own |
| `Permission denied` on `run_all.sh` | Run it with `bash run_all.sh` |
| Some line contains `FAIL` | Copy that line and the lines above it and send them to whoever maintains the project |

To run one file only: `python chipset.py`, `python stage1_budget.py`, `python stage2_quantization.py`, `python stage3_layout.py`, `python stage3b_layout.py`, `python stage5_circuit.py`, `python stage4_extract.py K` (or `H` for the other die; add `v1` to measure the first floorplan), `python hyperkahler_unit.py` or `python kahler_hyperkahler_qiskit.py`.

## Run on your own computer

    pip install -r requirements.txt
    bash run_all.sh

## Files

| File | Contents |
|---|---|
| `kahler_hyperkahler_qiskit.py` | **Part 1** operator zoo with `Operator`, `SparsePauliOp`, `PauliEvolutionGate`, `NumPyEigensolver`. **Part 2** Kähler: quantum geometric tensor from `qiskit_algorithms` `ReverseQGT`; CP¹ metric, complex structure, Kähler form, 2-qubit CP³. **Part 3** hyperkähler: C² = ℍ realified on 2 qubits, with I, J, K as Pauli-product `Operator`s. |
| `hyperkahler_unit.py` | 3-qubit H = J·Σ(XX+YY+ZZ). Symmetry via `SparsePauliOp` algebra, spectrum, native-gate circuit vs exact `PauliEvolutionGate` (`process_fidelity`), geometry along the symmetry orbit with `ReverseQGT`. |
| `chipset.py` | A `PARAMS` block (baseline and sweep range for every design input) and derived transmon values (E_J, C_Σ, I_c); a Qiskit `Target` per die; `transpile` to native gates verified with `Operator.equiv`; 3- and 5-level transmon exchange gate (Qiskit Dynamics if installed, otherwise a matrix exponential, same results); 4-level flux-pulse CZ via the \|11⟩↔\|20⟩ crossing with Lindblad T1/T2; SU(2) disorder tolerance; junction-spread Monte Carlo for yield; Kähler-die geometry. Writes `chipset_spec.json`. |
| `stage1_budget.py` | **Stage 1.** SQUID flux response and 1/f flux noise at every operating point; DRAG single-qubit gate (pulse-level, 3 and 4 levels); dispersive readout and Purcell limit; per-gate error budget; hyperkähler circuit re-compiled with those errors. Writes `stage1_budget.json`. |
| `stage2_quantization.py` | **Stage 2.** Exact transmon (E_J, E_C) by charge-basis diagonalisation, flux bias and charge dispersion at every operating point, junction currents and sizes, target capacitance matrices, readout resonator lengths, tunable-coupler design, residual ZZ from the full coupled Hamiltonian. Writes `stage2_targets.json`. |
| `stage3_layout.py` | **Stage 3.** Parametric layout of both dies from the Stage 2 targets: Xmon-style islands, SQUID junctions (two junction layers), coupling capacitors, flux and drive lines, side-coupled λ/4 readout resonators, a shared Purcell-filter hairpin, launchers, airbridges, alignment marks. Runs 29 design-rule checks under assumed rules. Writes `kahler_die.gds`, `hyperkahler_die.gds`, PNG previews and `stage3_layout_report.json`. |
| `stage4_extract.py` | **Stage 4.** Built-in quasi-static capacitance solver (validated on a square plate), extraction of island, coupling and qubit-resonator capacitances in windows around each element, tuning of coupling-head widths and resonator couplings, resonator loading correction, design-rule re-check. Writes `stage4_extracted.json`, `stage4_K.json`, `stage4_H.json`, `kahler_die_stage4.gds` and `hyperkahler_die_stage4.gds`. |
| `stage3b_layout.py` | **Stage 3b.** Compact re-layout of both dies from the Stage 2 targets, with the tuned values from Stage 4 built in (`TUNED_K`, `TUNED_H`). Same design-rule checks as Stage 3. Writes `kahler_die_v2.gds`, `hyperkahler_die_v2.gds`, previews and `stage3b_layout_report.json`. |
| `stage3c_readout.py` | **Stage 5b, step 1.** Draws a separate quarter-wave Purcell filter for each readout resonator, gap-coupled to a straight readout line (no ground wall between them), and runs the design-rule checks. `python stage3c_readout.py` draws the Kähler die and `python stage3c_readout.py H` the hyperkähler die. Writes `kahler_die_v3.gds`, `hyperkahler_die_v3.gds` and a report for each. |
| `stage5b_check.py` | **Stage 5b, step 2.** Measures, on the drawn filters of both dies, the coupling to the readout line and to the resonator, and from them the filter Q, bandwidth and resonator decay rate. Writes `stage5b_check.json`. |
| `stage5_circuit.py` | **Stage 5.** Re-runs the circuit model with the extracted capacitances (charging energies, anharmonicity, couplings, coupler frequencies, residual ZZ, gate errors) and checks the readout filter (centre frequency, filter-to-line coupling extracted from the layout, filter Q and bandwidth, whether the resonators fit inside it). Writes `stage5_circuit.json`. |
| `run_all.sh` | Runs all nine in order (installs requirements first if missing). |
| `requirements.txt` | qiskit >=1.3,<3 (tested on 1.3.0 and 2.6.2), qiskit-algorithms 0.4.0, numpy, scipy, plus gdstk, shapely and matplotlib for Stage 3. |
| `requirements-dynamics.txt` | Optional, separate environment: Qiskit 1.3.0 + Qiskit Dynamics 0.6.0 for the transmon gate. |

## Build pipeline (linear, each stage has an exit gate)

| Stage | Content | Status |
|---|---|---|
| 0 | Freeze spec and decisions (`PARAMS`, `DECISIONS` in `chipset.py`) | Done: both dies and the coupler are flux-tunable |
| 1 | Flux noise, DRAG, readout and Purcell, error budget (`stage1_budget.py`) | Done, gates pass |
| 2 | Circuit quantization: capacitance matrices, junctions, coupler (`stage2_quantization.py`) | Done, gates pass |
| 3 | Parametric GDS and design-rule checks (`stage3_layout.py`, gdstk + shapely) | Done, 29/29 checks pass |
| 3b | Compact re-layout of both dies (`stage3b_layout.py`) | Done, 29/29 checks pass |
| 4 | Capacitance extraction and tuning (`stage4_extract.py`, built-in solver) | Done: every capacitance within 3.2% of the Stage 2 targets |
| 5 | Circuit re-simulation with extracted capacitances, readout filter check (`stage5_circuit.py`) | Circuit part passes; the readout filter is NOT MET |
| 5b | Redesign of the readout filter chain: one filter per resonator (`stage3c_readout.py`) | Done for both dies: filters drawn (design-rule checks pass) and electrically checked (all five filters Q 40; resonator decay rates 1.1-2.7 MHz against 1.51 wanted) |
| 6 | Full-chip and package level (box modes, launchers, dicing) | Not started |
| 7 | Foundry swap (J_c, spread, stack, DRC deck) and tapeout package | Needs a foundry |

### Stage 1 results (generic baseline, not measured)

- **Flux noise sets T2 off the sweet spot.** At √A = 2 µΦ0/√Hz and SQUID asymmetry 0.3, echo dephasing is 12-36 µs at the parking points and about 19 µs at the hyperkähler operating point, well below the 80 µs baseline T2. Jitter-induced frequency noise at the operating point is about 49 kHz, far below the 1 MHz SU(2) tolerance. A 16-bit flux DAC is enough.
- **DRAG is not needed at 25 ns** for α = -220 MHz (plain Gaussian error about 1e-6). It matters at 10 ns and below, where it would buy faster gates.
- **Readout.** With resonators 1.6 GHz above the qubits, g = 100 MHz gives χ ≈ 0.76 MHz and about 0.4% readout error (500 ns, η = 0.5, so it assumes a parametric amplifier). The bare Purcell limit is about 36 µs, so a Purcell filter is required (about 650 µs with Q = 40). The SNR formula is approximate, up to a factor of about 2 depending on the detection scheme.
- **Gate budget.** 1Q about 1.5e-4; Kähler CZ (36 ns) about 2.0e-3; triangle XY exchange (17 ns) about 6.2e-3, of which 6.0e-3 is coherent leakage (a shaped pulse or lower g reduces it); a CZ on the fixed-g triangle is about 3.8e-3.
- **Hyperkähler unit circuit.** One Trotter step compiles to 9 CZ with estimated fidelity 0.96, five steps to 0.82. A native XY+CPhase gate set would give about 0.97 and 0.86 by a rough estimate, a modest gain.

### Stage 2 results (generic baseline, not measured)

- **Hyperkähler parking was changed.** The original parking (150 MHz spacing) gave 4-9 MHz of residual ZZ because |11⟩ sits close to |20⟩. Parking at 4.15 / 4.70 / 5.25 GHz gives under 1 MHz for every pair, and needs f_max = 5.5 GHz on that die. The cost is shorter T2 at the lowest parking point (about 12 µs).
- **Exact transmon values.** Reproducing α = -220 MHz exactly needs E_C ≈ 199 MHz (C_Σ ≈ 97 fF), not 220 MHz. E_J(sum) is about 17.0 GHz (Kähler) and 20.3 GHz (hyperkähler); E_J/E_C is 86 and 101.
- **Junctions.** SQUID critical currents are about 12 / 22 nA (Kähler) and 14 / 27 nA (hyperkähler), which is 155-230 nm square junctions at the assumed J_c = 0.5 µA/µm². J_c is foundry-dependent; the script prints sizes over 0.2-1.0.
- **Capacitors.** Triangle coupling capacitor about 0.58 fF per edge; Kähler direct 0.29 fF and qubit-coupler 3.5 fF; readout coupling capacitors 6-8 fF with λ/4 resonators 4.3-5.1 mm long.
- **Coupler.** 100 fF coupler with f_max 7.0 GHz. It is at zero coupling at 6.11 GHz (idle ZZ -0.016 MHz) and reaches the CZ coupling at 5.35 GHz.
- **Marginal point.** Charge dispersion at the lowest hyperkähler parking point is 1.8 kHz, just under the 2 kHz dephasing linewidth.

### Stage 3 results (generic rules, not a foundry's)

- **Two 10 × 10 mm dies, 1 nm GDS grid.** Layers: 1 metal, 2 and 3 junction electrodes, 4 airbridge landing pads, 5 airbridge spans, 6 outline, 10 text. Reading the files back confirms the size and layers.
- **Kähler die:** 3 islands (2 qubits and a coupler), 5 lines from the bottom edge, input and output launchers, 2 readout resonators (4575 and 4878 µm), Purcell filter 9443 µm. **Hyperkähler die:** triangle of 3 islands, 6 bottom lines (H2's flux and drive lines pass through the triangle on 2 signal airbridges over the H0-H1 wire), 3 resonators (5132, 4684, 4308 µm), filter 9369 µm. All resonator and filter lengths match their targets within 0.2%.
- **Ground plane.** Without airbridges each die splits into separate ground regions (before stitching: 2 regions on the Kähler die and 3 on the hyperkähler die, each including the main plane, so 1 and 2 cut-off islands). The script adds ground straps until the plane is one connected region, and keeps them 100 µm from islands and 120 µm from coupling capacitors. There are 35 and 39 airbridges in total, including periodic straps along the long lines.
- **Checks passed:** minimum metal width and gap, net-to-net spacing, no unintended grounding, ground connectivity, landing pads on ground, airbridge span, edge keep-out, CPW bend radius, junction sizes and overlap areas equal to Stage 2, launcher pitch.

**What Stage 3 does not give you:** the capacitances, couplings and resonator frequencies of this geometry are not yet known. Island sizes and coupling lengths use an assumed 0.08 fF per µm of facing edge. The junction layers are an idealised overlap, not a process-specific shadow-evaporation design. The design rules are generic. Resonator-to-filter coupling length (300 µm) and filter coupling gaps are starting guesses. Stage 4 extracts the real values and the layout is adjusted until they match the Stage 2 targets.

### Stage 3b and Stage 4 results (compact layout, built-in solver, about 5% accuracy)

- **Solver.** Quasi-static method of moments for zero-thickness conductors on an infinite silicon half-space. A 100 µm square plate comes out within 1.4% (fine mesh) and 1.2% (production mesh) of the reference value. It ignores metal thickness, substrate thickness and the package, so treat it as a design-loop tool, not sign-off. Palace or Elmer is still needed for that.
- **First finding (first floorplan, `python stage4_extract.py KH v1`).** A bare 8 µm coupling wire adds about 0.105 fF per µm and the island cross alone is 105 fF. Each qubit carried 1.5 to 4.2 mm of arm and wire, so qubit capacitance was 265 fF (Kähler), 175 fF (coupler) and 195-211 fF (hyperkähler), against targets of 97-100 fF.
- **Compact re-layout (Stage 3b).** Islands about 640-960 µm apart, coupling through short arm tips, 12 µm arms, a pad on the coupler and on H2, about 1.0-1.5 mm of conductor per qubit. Stage 4 then tuned the arm lengths, coupling gaps and resonator coupling lengths. The tuned values are built into `stage3b_layout.py`, so a fresh run starts converged and checks them.
- **Result.** Every capacitance is within 3.2% of the Stage 2 target, and both dies pass all their design-rule checks (14 and 15).

| Quantity | Target (fF) | Kähler die | Hyperkähler die |
|---|---|---|---|
| Qubit capacitance | 97.3 / 96.4 | 99.5, 99.8 | 96.0, 94.5, 96.0 |
| Coupler capacitance | 100 | 98.1 | n/a |
| Qubit-coupler capacitor / edge capacitors | 3.46 / 0.578 | 3.50, 3.50 | 0.588, 0.588, 0.593 |
| Direct qubit-qubit capacitor | 0.293 | 0.291 | n/a |
| Qubit-resonator capacitors | 6.75, 7.51 / 8.15, 6.99, 6.08 | 6.85, 7.47 | 8.07, 6.96, 6.27 |

- **Resonator loading.** The qubit lowers each resonator by about 0.8-0.9% (for example 5.70 instead of 5.75 GHz), so the resonators are shortened by that amount in the `*_v2_stage4.gds` files.

### Stage 5 results (extracted capacitances, generic baseline)

**Circuit (passes).**
- Charging energies come out at 195 MHz (Kähler qubits) and 202-205 MHz (hyperkähler), against 199-201 MHz in Stage 2, so the anharmonicity is -216 to -217 MHz (Kähler) and -223 to -227 MHz (hyperkähler) against -220 MHz. The maximum qubit frequency shifts by up to 55 MHz (4.94-4.95 GHz for the Kähler die, 5.51-5.55 GHz for the hyperkähler die), which flux calibration absorbs.
- Hyperkähler couplings are 16.1-16.3 MHz (design 15). Idle ZZ is -0.72, -0.17 and -0.96 MHz.
- The Kähler direct qubit-qubit coupling is 10.1 MHz, not the 7 MHz assumed in Stage 2, because the coupler's own capacitive path adds to it. This moves the zero-coupling point from 6.11 to 5.56 GHz and the CZ point from 5.35 to 5.18 GHz, which is still comfortably inside the coupler's range. Idle ZZ is -0.09 MHz.
- Gates: Kähler CZ 2.95e-3 (Stage 1: 1.98e-3); hyperkähler CZ 2.70e-3. The hyperkähler XY exchange coherent error with an optimised gate time is 9.4e-3 against 2.3e-3 at the design values, so it is close to the 1e-2 limit and sensitive to g and α; plan on a shaped pulse.

**Readout filter (NOT MET).**
- The filter is the right length: its centre is at 6.25 GHz (Kähler) and 6.30 GHz (hyperkähler), matching the mean resonator frequency.
- Its coupling to the input and output lines is far too weak. The 20 µm end gaps give only 0.13-0.14 fF, so the loaded filter Q would be about 1e7, not the 40 assumed in Stage 1, which needs about 71 fF per end. The filter would need long parallel-coupled sections instead of end gaps.
- The resonators do not fit inside one filter band. They sit 200 MHz (Kähler) and 550 MHz (hyperkähler) from the filter centre, against a 78 MHz half-bandwidth at Q = 40. A single filter wide enough to cover them (Q below 15.6 and 5.7) gives Purcell T1 limits of about 280 µs and 94 µs, against the more than 500 µs wanted (Stage 1 formula, approximate).
- Options: one Purcell filter per resonator, or cluster the readout resonators within about ±80 MHz (which changes the dispersive-shift design).

## Design parameters (generic baseline)

Defined in `PARAMS` in `chipset.py`, each with a sweep range. Typical of published Al/AlOx/Al-on-silicon transmons, not foundry data.

| Parameter | Baseline | Sweep |
|---|---|---|
| α (anharmonicity) | -220 MHz (exact E_C ≈ 199 MHz) | -260 to -180 |
| f01 max | 5.0 GHz Kähler, 5.5 GHz hyperkähler (E_J ≈ 17 / 20 GHz, C_Σ ≈ 97 fF) | 4.5-5.5 |
| Junction J_c (foundry-dependent) | 0.5 µA/µm² | 0.2-1.0 |
| Triangle exchange g (per edge) | 15 MHz | 10-20 |
| Kähler CZ effective g | 10 MHz (CZ ≈ 35 ns) | 6-14 |
| T1 / T2 | 100 / 80 µs | 30-200 / 20-150 |
| Junction resistance spread | 1.5% as-fabricated, 0.2% trimmed | 1-2%, 0.1-0.3% |

Main finding: with fixed-frequency qubits the as-fabricated spread gives σ_f ≈ 39 MHz, far larger than g, so the hyperkähler die needs trimming or per-qubit flux tuning to keep its SU(2) symmetry (see the yield table printed by `chipset.py`).

## Background

- Single-qubit pure states form CP¹ (the Bloch sphere), a Kähler manifold. Re(Q) is the
  Fubini–Study metric; Im(Q) gives the Kähler form (Berry curvature).
- The Pauli matrices give quaternion units (-iσ_x)(-iσ_y) = -iσ_z, the structure a
  hyperkähler manifold needs (three complex structures I, J, K with IJ = K).
- The hyperkähler die realises the SU(2) symmetry with native gates: XY exchange plus a ZZ phase.

## Status and caveats

- Simulation and design model plus a first-pass generic-rule layout (GDS). **Not EM-verified, not foundry DRC-clean**, and nothing has been fabricated;
  nothing runs on IBM hardware.
- **Tested on Qiskit 1.3.0 and 2.6.2** with identical results. Qiskit Dynamics needs qiskit <= 1.3, so it is optional: install `requirements-dynamics.txt` in a separate environment to use it.
- All frequencies, couplings, anharmonicities and gate errors are **illustrative
  placeholders**. Replace them with the chosen foundry process data.
- Flux-noise numbers use the standard 1/f model and are order-of-magnitude. Readout SNR is approximate.
- Gate numbers come from 3-5 level transmon models. The CZ uses a square flux pulse (no ramp, no distortion) with Lindblad T1/T2 only; crosstalk and TLS defects are not modelled, and the tunable coupler is represented only by an effective g.
- The Monte Carlo yield criteria (reachable parking frequencies, rms disorder below `su2_tol_MHz`) are design targets chosen here, not published thresholds.
- The capacitances in the Stage 4 results come from a built-in solver with about 5% accuracy and no package model. The resonator-to-filter coupling lengths are still starting guesses, and the filter coupling strengths, crosstalk and flux-line coupling have not been simulated. The compact layouts have not been checked in a full-wave or FEM solver.
- Next steps: redesign the readout filter chain (Stage 5b), a full-wave or FEM check, package level, and finally the foundry swap.
