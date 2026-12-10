# Validation against QCADesigner and QCADesigner-E

This folder compares the simulation models of QCASim/QCAForge with
[QCADesigner-E](https://github.com/FSillT/QCADesigner-E) (QCADesigner 2.0
with the energy extension) on the 19 example circuits of QCADesigner-E
(`circuits/*.qca`: wires, inverters, AND/OR/NAND/NOR, three majority-gate
layouts, fan-out, XOR, MUX, a D latch, a crossover and two full adders).

* `dump_sim.c` is a headless QCADesigner simulation built from the
  QCADesigner-E sources. It runs QCADesigner's exhaustive verification with
  its default bistable or coherence vector options and writes all input,
  output and clock traces. It is licensed under the GPL v2 like QCADesigner.
* `compare.py` reads the input vector of every clock cycle from QCADesigner's
  run, replays the same sequence in QCASim (one vector per clock cycle, as in
  QCADesigner), decodes every output once per clock cycle in the middle of
  its hold phase in both tools, and compares the logic values cycle by cycle.
  The QCASim designs are converted from the `.qca` files with
  `qca-sim convert`, i.e. with the settings an imported design gets.

```bash
git clone https://github.com/FSillT/QCADesigner-E.git   # next to this file
./build_dump_sim.sh                                     # needs gcc and libglib2.0-dev
cargo build --release -p qca-sim                        # in the repository root
./compare.py --model bistable                           # vs. QCADesigner's bistable engine
./compare.py --model bistable --qcad-args "-r 0"        # QCADesigner without random cell order
./compare.py --model coherence_vector --engine COHERENCE_VECTOR
./compare.py --model icha_model --engine COHERENCE_VECTOR
```

Every input vector is applied twice in QCADesigner's exhaustive verification.
The comparison is reported for all clock cycles and for the second pass, in
which the clocked pipeline holds only values computed from applied inputs
(in the first cycles the outputs still show the unpolarized initial state).

## Results

| QCASim model | QCADesigner engine | Circuits identical (2nd pass) | Output values identical (2nd pass) | All cycles |
|---|---|---|---|---|
| bistable | bistable, sequential cell order | 19 / 19 | 143 / 143 | 285 / 291 |
| bistable | bistable, default random cell order | 18 / 19 | 141 / 143 | 278 / 291 |
| coherence vector | coherence vector | 19 / 19 | 143 / 143 | 279 / 291 |
| ICHA | coherence vector | 16 / 19 | 135 / 143 | 270 / 291 |

* **Bistable.** With the settings of an imported design (QCADesigner's clock
  energies, clock waveform, radius of effect and relative permittivity, cells
  updated in place) the bistable model gives QCADesigner's outputs on every
  circuit. The differences over all cycles are in the first clock cycles of
  the XOR and the two full adders, before the first inputs reach the outputs.
  The 10-inverter chain (`USE_charac_10inChain`) fails in both tools: its
  output does not depend on the input, and whether it is stuck at 0 or 1
  depends on the order in which the cells are updated, in QCADesigner (random
  seed, or sequential order) as in QCASim. QCAForge simulates the whole benchmark
  with the bistable model in 0.5 s, QCADesigner in 1.9 s.
* **Coherence vector.** With the settings of an imported design
  (QCADesigner's defaults: 1 K, relaxation time 1 fs, time step 0.1 fs,
  Euler integration, radius of effect 80 nm, and QCADesigner's clock period)
  the coherence vector model gives QCADesigner's outputs on every circuit,
  including the 10-inverter chain (in the second pass). The differences over
  all cycles are again in the first clock cycles, before the first inputs
  reach the outputs, and come from the initial state. The cells within the
  radius of effect are selected strictly, as in QCADesigner: on the 20 nm
  grid the default radius of 80 nm falls exactly on the fourth cell in line,
  and including that cell changes the output of `USE_charac_Maj`. The model
  integrates the coherence vector (Bloch) equation in its standard form;
  QCADesigner's implementation differs in the signs of some precession terms
  and in the temperature factor of the time derivative, which, with a
  relaxation time much shorter than a clock period, does not change any
  output. QCAForge simulates the largest circuit (`USE_charac_FullAdder`,
  3 inputs, 16 clock periods, 700 000 time steps) in 17 s, including the
  energy bookkeeping, QCADesigner in 52 s on the same machine.
* **ICHA.** QCADesigner has no ICHA model; its coherence vector engine is the
  closest one. ICHA gives the same outputs on 16 circuits. Besides the
  10-inverter chain, it differs on two layouts: in `USE_charac_Maj` the input
  A wire ends in line with the output wire, one empty site away, and ICHA's
  output follows A instead of the majority (with every update order and
  sample count); in `USE_charac_FullAdder`, which crosses its wires through
  via cells on three layers, 6 of 8 values of each output agree.

* **Interaction range.** The ICHA model adds the potentials of all cells,
  QCADesigner only those within the radius of effect. With a radius of 120 nm
  (`--set neighborhood_radius=120`), the coherence vector model agrees with
  the ICHA model on 141 of 143 values (all circuits except the 10-inverter
  chain), including `USE_charac_Maj` and `USE_charac_FullAdder`: these two
  layouts work as intended only with the truncated interaction.

`results.tsv` lists, per circuit, the agreeing values (second pass), the
largest difference of the hold-window polarizations and the median duration
of three runs of each engine on one core of a 2.1 GHz Intel Xeon virtual
machine (QCASim 1.4.0 with `qca-sim sim` and `RAYON_NUM_THREADS=1`,
QCADesigner with `dump_sim`, both including file input and output).

## Energy dissipation

The coherence vector model also computes the energy of every cell
(QCASim's energy report, `ENERGY.json` in the `.qcs` file): in every time
step, the energy the cell dissipates to the thermal bath, the energy it gives
to the clock and the energy it gives to its neighbours, summed per clock cycle
of the cell and over the whole simulation. QCADesigner-E computes the same
three quantities in its coherence vector energy engine
(`coherence_vector_energy.c`).

* `energy_sim.c` (GPL v2) runs QCADesigner-E's energy engine in vector-table
  mode on given input vectors, one per clock period (4 ps, Gaussian clock
  with 1 ps flanks, 1 K, relaxation time 1 fs, Euler integration), and
  prints, for every cell, the energies of the clock cycles that QCADesigner-E
  itself reports (`./build_energy_sim.sh` builds it).
* `compare_energy.py` runs it with every input combination, repeated until
  the sequence has at least 8 vectors, runs QCASim with the same vectors and
  settings and the *QCADesigner-E* clock waveform, takes the same clock
  cycles of every cell from QCASim's report and compares the energies per
  circuit and per cell (`results_energy.tsv`).

```bash
./build_energy_sim.sh
./compare_energy.py                                   # time step 0.1 fs
./compare_energy.py --set energy_evaluation=1 --results results_energy_end.tsv
./compare_energy.py --dt 0.02 --results results_energy_dt0.02.tsv
```

Both tools compute the energy flows of a time step from the cell's state,
QCASim from the state at the start of the step, QCADesigner-E from the state
at its end. With the explicit Euler integration QCASim's flows then add up
exactly to the change of the cell's energy (a cell that returns to its state
dissipates exactly the work done on it by the clock and its neighbours),
whereas QCADesigner-E's bath term is lower by a factor of about
1 − time step / relaxation time (QCADesigner-E reports the imbalance as the
error of its estimate). The two evaluations converge to the same value as
the time step decreases:

| Time step | 0.1 fs | 0.05 fs | 0.02 fs | 0.01 fs |
|---|---|---|---|---|
| Energy dissipated to the bath, QCASim relative to QCADesigner-E (median of the circuits) | +11.1 % | +5.2 % | +2.0 % | +1.0 % |
| Range over the circuits other than the D latch | +10.2 … +11.1 % | +4.4 … +5.2 % | +1.2 … +2.0 % | +1.0 % |

(0.01 fs: six circuits, `USE_charac_wire`, `_inv`, `_and`, `_Maj`, `_fanout`
and `SQUARE_charac_MAJ`.) The difference is proportional to the time step,
and QCASim's own estimate depends much less on it: from 0.1 to 0.02 fs it
changes by 2.5 to 4.1 % (median 3.3 %), QCADesigner-E's by a median of
12.5 %. The results are in `results_energy.tsv` (0.1 fs),
`results_energy_end.tsv` (0.1 fs, *Energy evaluation* = end of time step)
and `results_energy_dt*.tsv`.

With *Energy evaluation* set to the end of the time step (as QCADesigner-E),
QCASim reproduces QCADesigner-E's energies at the time step of 0.1 fs: the
median difference per cell is at most 0.2 % on every circuit, the total
differs by less than 1 % on 18 of the 19 circuits, and the energies given
to the clock and to the neighbours agree to the same precision. The
exception is the D latch (`USE_charac_D-L`, +4 %), whose feedback loop
holds a state that depends on the order in which the cells are updated
(QCADesigner-E updates them one after the other in a random order, QCASim
all at once).

The comparison found and fixed three problems in QCASim:

* The bistable kink energy was twice the usual definition
  E_opposite − E_same, and the clock range of the bistable model (6e-4 to
  624 meV) left the cells of QCADesigner's 18 nm layouts unable to switch in
  step: inverters passed the signal through. The kink energy now follows the
  definition used in QCADesigner, and imported designs get QCADesigner's
  clock energies (3.8e-23 J and 9.8e-22 J).
* The clock generator has a second waveform, QCADesigner's clipped cosine
  (*Clock waveform* = QCADesigner), so that the cells switch at the same time
  relative to the input changes as in QCADesigner; the bistable model can
  update the cells in place (*Cell update order*), as QCADesigner does.
* The ICHA model placed the dots of every neighbouring cell with the layer
  height and dot layout of the cell being updated. Designs with several
  layers (crossings) or with differently oriented cells (e.g. 45° rotated
  cells) were therefore simulated wrongly; single-layer designs with one cell
  architecture, such as the ternary designs, are unaffected.
