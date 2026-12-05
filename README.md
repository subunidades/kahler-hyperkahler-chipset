# Kähler / Hyperkähler Quantum Chipset

A pre-layout design model, in Qiskit, for a two-die superconducting chipset built from the
quantum-mechanics operator classes: unitary, Hermitian, projector, density matrix,
resolvent, Pauli and Hadamard.

| Die | Hardware | Geometry |
|---|---|---|
| **Kähler die** | 2 flux-tunable transmons, 1 coupler | Pure-state space CP³ with the Fubini–Study metric and Kähler form |
| **Hyperkähler die** | 3 flux-tunable transmons in a triangle, SU(2)-symmetric Heisenberg coupling | Quaternion triple I, J, K from -iσ; sphere of complex structures |

## Architecture and diagrams

All diagrams use real numbers from the verified run (generic baseline, not foundry data). Boxes in blue are code, yellow are data files, green are results, red is what is not done.

### 1. Pipeline and data flow

```mermaid
flowchart TD
    classDef code fill:#e8f0fe,stroke:#3367d6,color:#111
    classDef data fill:#fff4d6,stroke:#c28f00,color:#111
    classDef res fill:#e3f6e8,stroke:#2e7d32,color:#111
    classDef todo fill:#fde8e8,stroke:#c62828,color:#111

    subgraph S0["Inputs and decisions"]
        PAR["chipset.py<br/>PARAMS: frequencies, couplings, T1 and T2, junction spread<br/>DECISIONS: all qubits and the coupler are flux-tunable"]:::code
        OPS["kahler_hyperkahler_qiskit.py and hyperkahler_unit.py<br/>operator zoo, Kahler metric, quaternion I J K, SU2 symmetry"]:::code
    end

    subgraph S1["Stage 1: circuit level"]
        CHP["chipset.py run<br/>Qiskit Target per die, transpile to rz sx x cz,<br/>XY exchange gate, flux-pulse CZ, disorder, yield"]:::code
        ST1["stage1_budget.py<br/>flux noise, DRAG, readout and Purcell,<br/>per-gate error budget"]:::code
    end

    subgraph S2["Stage 2: circuit quantization"]
        ST2["stage2_quantization.py<br/>exact EJ and EC, junction sizes,<br/>capacitance targets, coupler design, idle ZZ"]:::code
    end

    subgraph S3["Stages 3, 3b, 3c: layout"]
        ST3["stage3_layout.py<br/>first floorplan, shared filter,<br/>design-rule checks"]:::code
        ST3B["stage3b_layout.py<br/>compact layout, TUNED_K and TUNED_H<br/>built in"]:::code
        ST3C["stage3c_readout.py<br/>one Purcell filter per resonator"]:::code
    end

    subgraph S4["Stage 4: extraction and tuning"]
        ST4["stage4_extract.py<br/>built-in capacitance solver, plate check,<br/>tuning loop, resonator loading correction"]:::code
    end

    subgraph S5["Stage 5: re-simulation"]
        ST5B["stage5b_check.py<br/>filter Q and resonator coupling<br/>measured on the drawing"]:::code
        ST5["stage5_circuit.py<br/>circuit with extracted capacitances,<br/>readout and Purcell limit"]:::code
    end

    J0[("chipset_spec.json")]:::data
    J1[("stage1_budget.json")]:::data
    J2[("stage2_targets.json")]:::data
    G1[("kahler_die.gds<br/>hyperkahler_die.gds")]:::data
    G2[("kahler_die_v2.gds<br/>hyperkahler_die_v2.gds")]:::data
    G3[("kahler_die_v3.gds<br/>hyperkahler_die_v3.gds")]:::data
    J4[("stage4_v2_K.json<br/>stage4_v2_H.json<br/>kahler_die_v2_stage4.gds")]:::data
    J5B[("stage5b_check.json")]:::data
    J5[("stage5_circuit.json")]:::data

    PAR --> CHP --> J0
    PAR --> ST1 --> J1
    PAR --> ST2 --> J2
    J2 --> ST3 --> G1
    J2 --> ST3B --> G2
    ST3B --> ST3C --> G3
    J2 --> ST4
    ST3B -->|"layout builders"| ST4
    ST4 --> J4
    ST4 -->|"tuned values copied into the layout defaults"| ST3B
    G3 --> ST5B --> J5B
    G3 --> ST6["stage6_chipset.py<br/>both final dies side by side<br/>wafer frame and labels"]:::code
    ST6 --> CH[("chipset_v3.gds<br/>chipset_v3.png")]:::data
    J1 --> ST5
    J2 --> ST5
    J4 --> ST5
    J5B --> ST5
    ST5 --> J5

    OK["Verified run: 188 PASS, 0 FAIL, 0 NOT MET<br/>every capacitance within 3.2 percent of target"]:::res
    ST5 --> OK
    TODO["Not done: full-wave or FEM check, foundry rules and process data,<br/>package or board design"]:::todo
    OK -.-> TODO
```

### 2. Kähler die (2 qubits and a tunable coupler, 10 by 10 mm)

```mermaid
flowchart TB
    classDef q fill:#e8f0fe,stroke:#3367d6,color:#111
    classDef c fill:#f3e8fd,stroke:#7b1fa2,color:#111
    classDef l fill:#fff4d6,stroke:#c28f00,color:#111
    classDef r fill:#e3f6e8,stroke:#2e7d32,color:#111

    subgraph CELL["Qubit cell near the chip centre"]
        K0["K0 qubit<br/>park 4.85 GHz, fmax 5.0 GHz<br/>capacitance 99.5 fF, alpha about -216 MHz<br/>SQUID junctions 155 and 211 nm"]:::q
        CP["Tunable coupler<br/>capacitance 98.1 fF, pad island<br/>zero coupling at 5.56 GHz, CZ point at 5.18 GHz<br/>coupler fmax 7.0 GHz"]:::c
        K1["K1 qubit<br/>park 4.45 GHz, fmax 5.0 GHz<br/>capacitance 99.8 fF, alpha about -217 MHz<br/>SQUID junctions 155 and 211 nm"]:::q
        K0 ---|"3.50 fF arm-tip capacitor<br/>g about 100 MHz"| CP
        CP ---|"3.50 fF arm-tip capacitor<br/>g about 100 MHz"| K1
        K0 ---|"0.291 fF direct branch<br/>g 10.1 MHz"| K1
    end

    subgraph BOT["Bottom edge: 5 launchers, 500 um apart or more"]
        LK0XY["K0 drive port"]:::l
        LK0Z["K0 flux port"]:::l
        LCPZ["coupler flux port"]:::l
        LK1Z["K1 flux port"]:::l
        LK1XY["K1 drive port"]:::l
    end
    LK0XY -->|"open-ended CPW, airbridge every 700 um"| K0
    LK0Z -->|"shorted CPW beside the SQUID"| K0
    LCPZ -->|"shorted CPW beside the SQUID"| CP
    LK1Z -->|"shorted CPW beside the SQUID"| K1
    LK1XY -->|"open-ended CPW"| K1

    subgraph TOP["Top of chip: readout"]
        R0["K0 resonator<br/>6.45 GHz, 4.54 mm quarter wave<br/>qubit coupling 6.85 fF"]:::r
        R1["K1 resonator<br/>6.05 GHz, 4.84 mm quarter wave<br/>qubit coupling 7.47 fF"]:::r
        F0["K0 Purcell filter<br/>quarter wave, Q 40<br/>1.82 mm run beside the readout line"]:::r
        F1["K1 Purcell filter<br/>quarter wave, Q 40<br/>1.94 mm run beside the readout line"]:::r
        FEED["Readout line, straight, 50 ohm<br/>input launcher left edge, output launcher right edge<br/>ground straps every 700 um"]:::r
        R0 ---|"about 1 fF, decay rate about 1.5 MHz"| F0
        R1 ---|"about 1 fF, decay rate about 1.5 MHz"| F1
        F0 ---|"6 um gap, no ground wall"| FEED
        F1 ---|"6 um gap, no ground wall"| FEED
    end
    K0 ---|"top arm, side-coupled"| R0
    K1 ---|"top arm, side-coupled"| R1
```

### 3. Hyperkähler die (3 qubits in a triangle, SU(2)-symmetric Heisenberg coupling)

```mermaid
flowchart TB
    classDef q fill:#e8f0fe,stroke:#3367d6,color:#111
    classDef l fill:#fff4d6,stroke:#c28f00,color:#111
    classDef r fill:#e3f6e8,stroke:#2e7d32,color:#111
    classDef b fill:#fde8e8,stroke:#c62828,color:#111

    subgraph TRI["Triangle cell"]
        H0["H0 qubit<br/>park 4.15 GHz, fmax 5.5 GHz<br/>capacitance 96.0 fF"]:::q
        H1["H1 qubit<br/>park 4.70 GHz, fmax 5.5 GHz<br/>capacitance 94.5 fF"]:::q
        H2["H2 qubit, apex<br/>park 5.25 GHz, fmax 5.5 GHz<br/>capacitance 96.0 fF, pad island"]:::q
        H0 ---|"0.588 fF, g about 16 MHz at 5.0 GHz<br/>two signal airbridges over the link"| H1
        H0 ---|"0.588 fF, g about 16 MHz"| H2
        H1 ---|"0.593 fF, g about 16 MHz"| H2
    end
    OPN["Operating point: all three qubits tuned to 5.0 GHz<br/>idle ZZ at parking -0.72, -0.17, -0.96 MHz"]:::q
    TRI -.-> OPN

    subgraph BOT["Bottom edge: 6 launchers"]
        LH0XY["H0 drive"]:::l
        LH0Z["H0 flux"]:::l
        LH2Z["H2 flux"]:::l
        LH2XY["H2 drive"]:::l
        LH1Z["H1 flux"]:::l
        LH1XY["H1 drive"]:::l
    end
    LH0XY --> H0
    LH0Z --> H0
    LH1Z --> H1
    LH1XY --> H1
    LH2Z -->|"passes under the H0-H1 link on an airbridge"| H2
    LH2XY -->|"passes under the H0-H1 link on an airbridge"| H2

    subgraph TOP["Top of chip: readout, one filter per resonator"]
        R0["H0 resonator 5.75 GHz<br/>5.13 mm, coupling 8.07 fF"]:::r
        R1["H1 resonator 6.30 GHz<br/>4.68 mm, coupling 6.96 fF"]:::r
        R2["H2 resonator 6.85 GHz<br/>4.31 mm, coupling 6.27 fF"]:::r
        F0["H0 filter, Q 40, run 2.04 mm, from the left"]:::r
        F1["H1 filter, Q 40, run 1.86 mm, from the right"]:::r
        F2["H2 filter, Q 40, run 1.71 mm, centre gap"]:::r
        FEED["Readout line, straight, 50 ohm, 10 mm"]:::r
        R0 --- F0
        R1 --- F1
        R2 --- F2
        F0 --- FEED
        F1 --- FEED
        F2 --- FEED
    end
    H0 --- R0
    H1 --- R1
    H2 --- R2
```

### 4. Readout signal path and where energy can leak

```mermaid
flowchart LR
    classDef r fill:#e3f6e8,stroke:#2e7d32,color:#111
    classDef q fill:#e8f0fe,stroke:#3367d6,color:#111
    classDef x fill:#fde8e8,stroke:#c62828,color:#111

    IN["Input tone<br/>at the resonator frequency"]:::r
    LINE["Readout line<br/>50 ohm"]:::r
    FIL["Purcell filter<br/>quarter wave, Q 40<br/>bandwidth about 150 MHz<br/>centred on its resonator"]:::r
    RES["Readout resonator<br/>decay rate 1.1 to 1.9 MHz<br/>photon number about 10 percent of critical"]:::r
    QB["Qubit<br/>dispersive shift chi 0.76 MHz<br/>qubit-resonator g 100 MHz"]:::q
    OUT["Output to amplifier<br/>readout error 0.3 to 1.0 percent<br/>window 500 ns, efficiency 0.5"]:::r
    LEAK["Direct decay through the readout line<br/>Purcell limit 522 us or more<br/>without a filter it would be about 36 us"]:::x

    IN --> LINE
    LINE -->|"gap-coupled run 1.7 to 2.0 mm"| FIL
    FIL -->|"about 1 fF, shorted-end coupling"| RES
    RES -->|"chi depends on qubit state"| QB
    RES --> FIL
    FIL --> LINE
    LINE --> OUT
    QB -.->|"qubit energy leaking out"| LEAK
    FIL -.->|"filter blocks the qubit frequency"| LEAK
```

### 5. Gate level

```mermaid
flowchart TD
    classDef g fill:#e8f0fe,stroke:#3367d6,color:#111
    classDef n fill:#e3f6e8,stroke:#2e7d32,color:#111
    classDef e fill:#fff4d6,stroke:#c28f00,color:#111

    A["Circuit gates<br/>ry, rz, rxx, ryy, rzz, XXPlusYY"]:::g --> T["Qiskit transpile<br/>optimization level 3, checked with Operator.equiv"]:::g
    T --> N{"Native gate set<br/>rz, sx, x, cz"}:::n

    N --> RZ["rz<br/>virtual Z rotation<br/>0 ns, no error"]:::n
    N --> SX["sx and x<br/>25 ns Gaussian pulse<br/>DRAG not needed at 25 ns<br/>error 1.5e-4 Kahler, 1.8e-4 hyperkahler"]:::n
    N --> CZ["cz<br/>flux pulse on the 11 to 20 crossing"]:::n

    subgraph KD["Kähler die"]
        KCZ["CZ through the tunable coupler<br/>coupler at 5.18 GHz, g effective 10 MHz<br/>about 36 ns, error 2.95e-3"]:::e
    end
    subgraph HD["Hyperkähler die"]
        HCZ["CZ on the fixed coupling<br/>g 16 MHz, about 23 ns<br/>error 2.70e-3"]:::e
        XY["XY exchange gate<br/>about 16 ns with the time optimised<br/>coherent error 9.4e-3, 2.3e-3 at design values<br/>shaped pulse recommended"]:::e
        ZZ["ZZ phase<br/>conditional phase gate"]:::e
        PAIR["Heisenberg pair gate<br/>XY of 4 theta, then ZZ of 2 theta"]:::e
        STEP["One Trotter step over the pairs 01, 02, 12<br/>SU2 symmetric<br/>9 CZ and fidelity about 0.96, five steps about 0.82"]:::e
        XY --> PAIR
        ZZ --> PAIR
        PAIR --> STEP
    end
    CZ --> KCZ
    CZ --> HCZ
    KCZ --> M
    STEP --> M
    SX --> M
    M["Dispersive readout<br/>500 ns, error 0.3 to 1.0 percent<br/>one Purcell filter per resonator"]:::n
```

### 6. Design loop: how the layout was made to match the circuit

```mermaid
flowchart LR
    classDef s fill:#e8f0fe,stroke:#3367d6,color:#111
    classDef d fill:#fff4d6,stroke:#c28f00,color:#111
    classDef g fill:#e3f6e8,stroke:#2e7d32,color:#111
    classDef b fill:#fde8e8,stroke:#c62828,color:#111

    T["Stage 2 targets<br/>qubit 97 fF, coupler 100 fF,<br/>couplers 3.46, 0.293, 0.578 fF,<br/>resonator couplers 6 to 8 fF"]:::d
    L1["First floorplan<br/>1.5 to 4.2 mm of conductor per qubit"]:::s
    X1["Extraction finds<br/>265, 175 and 195 to 211 fF<br/>2.7 times over budget"]:::b
    L2["Compact layout<br/>islands 640 to 960 um apart,<br/>coupling through arm tips"]:::s
    LOOP["Tuning loop<br/>1 couplings: gaps, heads, coupling lengths<br/>2 capacitance: spare arm, pads<br/>3 repeat both once or twice<br/>keeps the best iteration"]:::s
    R1["Result: every capacitance<br/>within 3.2 percent"]:::g
    SH["Shared readout filter<br/>coupling 0.13 fF instead of 71 fF,<br/>resonators outside its band"]:::b
    PF["One filter per resonator<br/>gap-coupled, no ground wall,<br/>sized from measured coupling"]:::s
    R2["Result: Q 40 for all five filters,<br/>Purcell limit 522 us or more"]:::g

    T --> L1 --> X1 --> L2 --> LOOP --> R1
    R1 --> SH --> PF --> R2
    LOOP -->|"final values copied into layout defaults"| L2
    T -.->|"targets"| LOOP
```

### 7. Chip layers and design rules used

```mermaid
flowchart LR
    classDef l fill:#e8f0fe,stroke:#3367d6,color:#111
    classDef r fill:#fff4d6,stroke:#c28f00,color:#111

    subgraph LAY["GDS layers, 1 nm grid, 10 by 10 mm per die"]
        L1["layer 1<br/>metal: ground, islands, lines"]:::l
        L2["layer 2<br/>junction electrodes, first"]:::l
        L3["layer 3<br/>junction electrodes, second"]:::l
        L4["layer 4<br/>airbridge landing pads"]:::l
        L5["layer 5<br/>airbridge spans"]:::l
        L6["layer 6<br/>chip outline"]:::l
        L10["layer 10<br/>text label"]:::l
    end
    subgraph RULES["Generic rules checked on every layout - not a foundry's"]
        R1["metal width 4 um or more<br/>gap width 4 um or more"]:::r
        R2["different nets 8 um apart or more<br/>except deliberate coupling gaps"]:::r
        R3["ground plane one connected region<br/>landing pads on ground, span 150 um or less"]:::r
        R4["CPW 10 um centre, 6 um gap, bend radius 40 um or more<br/>launchers 500 um apart or more"]:::r
        R5["junction stripes 0.1 to 0.4 um<br/>overlap areas equal the Stage 2 targets"]:::r
        R6["resonator and filter lengths within 0.2 percent<br/>islands 150 um inside the chip edge"]:::r
    end
    LAY --> RULES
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

   It runs thirteen Python script runs in order. `stage4_extract.py` takes about 4 to 6 minutes; the rest take a few minutes in total. Run it this way rather than file by file, because `stage3_layout.py` needs the file `stage2_targets.json` that `stage2_quantization.py` writes.
6. **Check it worked.** A healthy run prints 188 lines containing `PASS`, and none containing `FAIL` or `NOT MET`. To count them:

       bash run_all.sh | grep -c FAIL

   This should print `0`.
7. **Get the results.** The run creates these files in the repository folder: `chipset_spec.json`, `stage1_budget.json`, `stage2_targets.json`, `stage3_layout_report.json`, `stage3b_layout_report.json`, `stage4_v2_extracted.json`, `stage4_v2_K.json`, `stage4_v2_H.json`, `stage5_circuit.json`, `stage3c_kahler_layout_report.json`, `stage3c_hyperkahler_layout_report.json`, `kahler_die_v3.gds`, `hyperkahler_die_v3.gds` (per-resonator filters), `chipset_v3.gds` (both dies in one file), the layout files `kahler_die.gds` and `hyperkahler_die.gds` (first floorplan) and `kahler_die_v2.gds`, `hyperkahler_die_v2.gds`, `kahler_die_v2_stage4.gds`, `hyperkahler_die_v2_stage4.gds` (compact layout), and `.png` previews. `stage4_ckpt_*.json` are progress files and can be ignored. Click a `.png` in the Explorer panel on the left to view it. To download a file, right-click it and choose **Download**. To open a `.gds` file you need a layout viewer such as KLayout (free), on your own computer.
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
| `stage5_circuit.py` | **Stage 5.** Re-runs the circuit model with the extracted capacitances (charging energies, anharmonicity, couplings, coupler frequencies, residual ZZ, gate errors) and the readout (dispersive shift, readout error and Purcell limit, using the per-resonator filters measured by `stage5b_check.py`). Writes `stage5_circuit.json`. |
| `stage6_chipset.py` | **Stage 6.** Places the two final dies (`kahler_die_v3.gds`, `hyperkahler_die_v3.gds`) side by side in one file with a wafer frame and labels, then reads it back and checks it. Writes `chipset_v3.gds` and `chipset_v3.png`. |
| `run_all.sh` | Runs all thirteen in order (installs requirements first if missing). |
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
| 5 | Circuit re-simulation with extracted capacitances, readout filter check (`stage5_circuit.py`) | Passes (circuit, and readout with per-resonator filters) |
| 5b | Redesign of the readout filter chain: one filter per resonator (`stage3c_readout.py`) | Done for both dies: filters drawn (design-rule checks pass) and electrically checked (all five filters Q 40; resonator decay rates 1.1-1.9 MHz against 1.51 wanted) |
| 6 | Both final dies in one layout file (`stage6_chipset.py`) | Done, 3 checks pass |
| 7 | Package and board level (box modes, launchers, dicing) | Not started |
| 8 | Foundry swap (J_c, spread, stack, DRC deck) and tapeout package | Needs a foundry |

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

**Readout filter.**
- The first design, one shared filter for all resonators, did not work. Its input and output couplings were far too weak (0.13 fF where about 71 fF was needed) and the resonators sat 200-550 MHz outside its band.
- The final design gives every resonator its own quarter-wave filter, gap-coupled to a straight readout line with no ground wall between them (`stage3c_readout.py`).
- Measured on the drawn layout (`stage5b_check.py`): all five filters have Q = 40, the resonator decay rates are 1.1-1.9 MHz (wanted 1.51), the readout error is 0.3-1.0% (the Kähler K1 qubit is closest to the 1% limit at 0.96%), and the Purcell T1 limits run from 522 µs (hyperkähler H2, the closest to the 500 µs wanted) to over 1 ms.
- These use a lumped model and a 3 µm extraction mesh, so a 1 µm change in a gap can move a coupling in a jump. The coupling gaps and stretches are set per resonator at the top of `stage3c_readout.py`.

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

## Foundry swap checklist

Everything below is a placeholder until you have a foundry's data. Replace the numbers, re-run, and read the `PASS`, `FAIL` and `NOT MET` lines. After any change in this list, run `bash run_all.sh` (about 10 to 12 minutes) and check for 188 `PASS` lines and no `FAIL` or `NOT MET`.

### 1. Numbers to replace (all in `chipset.py`, in the `PARAMS` block at the top)

| Quantity | Placeholder now | Key in `PARAMS` | What it affects |
|---|---|---|---|
| Junction critical-current density | 0.5 µA/µm² | `Jc_uA_per_um2` | Junction sizes (Stage 2), junction drawing and its checks (Stages 3, 3b, 3c) |
| Junction resistance spread | 1.5% as made, 0.2% after trimming | `sigma_R_untrimmed`, `sigma_R_trimmed` | Yield estimate (`chipset.py`) |
| Qubit lifetime and dephasing | T1 100 µs, T2 80 µs | `T1_us`, `T2_us` | Gate and readout errors (Stages 1 and 5), charge-dispersion limit (Stage 2) |
| Flux noise | 2 µΦ0/√Hz at 1 Hz | `A_phi_uPhi0` | Dephasing off the sweet spot (Stage 1) |
| Substrate effective permittivity | 6.45 (silicon) | `eps_eff` | Resonator and filter lengths (Stages 2, 3b, 3c), the capacitance solver (Stage 4) |
| CPW capacitance per length | 0.16 fF/µm | `cpw_C_fF_per_um` | Starting resonator coupling (Stage 2). Stage 4 recomputes it from the geometry. |
| SQUID asymmetry | 0.3 | `squid_d` | Flux response and junction sizes (Stages 1, 2) |
| Flux calibration accuracy | 0.5 MHz | `sigma_cal_MHz` | Hyperkähler yield (`chipset.py`) |
| Amplifier quantum efficiency | 0.5 (needs a parametric amplifier) | `eta` | Readout error (Stages 1 and 5) |

### 2. Layout rules and geometry to replace (in `stage3_layout.py`)

| Item | Placeholder now | Where |
|---|---|---|
| Design rules | Metal width 4 µm, gap 4 µm, different nets 8 µm apart, bend radius 50 µm drawn (40 µm checked), edge keep-out 150 µm, junction stripes 0.1 to 0.4 µm | The `R` dictionary at the top |
| CPW size | 10 µm centre, 6 µm gap | `cpw_w`, `cpw_g` in `R` |
| Airbridge | 24 µm pads, 10 µm span, up to 150 µm long | `strap_pad`, `strap_span_w`, `strap_max_span` in `R` |
| Chip size | 10 by 10 mm | `W` and `H` |
| Launcher shape | 200 µm pad, 100 µm gap, 300 µm taper | `Layout.launcher` |
| Junction drawing | An idealised overlap of two strips (square junctions) | `Layout.squid`. Replace with your foundry's junction design (shadow-evaporation bridge or overlap). |
| Layer numbers | 1 metal, 2 and 3 junctions, 4 and 5 airbridge, 6 outline, 10 text | `to_gds` |
| Starting coupling per length | 0.08 fF/µm | `CPL`. Only a starting guess; Stage 4 tunes it. |

### 3. If the checks stop passing: re-tune

1. Delete any `stage4_ckpt_*.json` files and run `python stage4_extract.py`. It tunes the arm lengths, coupling gaps and resonator coupling lengths again, starting from the values built into `stage3b_layout.py`.
2. Copy the final values from `stage4_v2_K.json` and `stage4_v2_H.json` (the `tune` entry in each) into `TUNED_K` and `TUNED_H` near the top of `stage3b_layout.py`.
3. If the readout filters stop meeting their targets, run `python stage5b_check.py`. The `run_needed_um` entry in `stage5b_check.json` gives the readout-line run each filter needs. Set `RUN`, `RUN_H`, `PAIR_R_K`, `PAIR_R_H` and `LC_H` at the top of `stage3c_readout.py` accordingly.
4. Run `bash run_all.sh` again.

### 4. What to ask the foundry for

- Layer table and design-rule deck, normally a KLayout or Calibre file. This README's checks are generic and are not a substitute for it.
- Junction process data: critical-current density, area-to-current relation, junction-to-junction spread, and the supported junction and SQUID design.
- Airbridge process rules, if they offer it.
- Wafer stack: substrate thickness, resistivity, metal thickness, and any backside metal.
- Measured coherence (T1, T2, flux noise) on their process.
- Dicing, bond-pad and launcher standards, plus alignment marks and test structures they require.

### 5. Known gaps in the layouts

- No foundry-format labels, fill, dicing streets, test structures, or bandage layer.
- Only simple cross-shaped alignment marks.
- `chipset_v3.gds` places the two dies side by side with a wafer frame. It is not a package or board design.
- Capacitances and filter couplings come from this repository's own solver and a lumped model, accurate to about 5%, with no package model. A full-wave or FEM check is still needed.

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
- Next steps: a full-wave or FEM check, package level, and finally the foundry swap.
