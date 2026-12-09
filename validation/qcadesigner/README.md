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
| ICHA | coherence vector | 16 / 19 | 135 / 143 | 273 / 291 |

* **Bistable.** With the settings of an imported design (QCADesigner's clock
  energies, clock waveform, radius of effect and relative permittivity, cells
  updated in place) the bistable model gives QCADesigner's outputs on every
  circuit. The differences over all cycles are in the first clock cycles of
  the XOR and the two full adders, before the first inputs reach the outputs.
  The 10-inverter chain (`USE_charac_10inChain`) fails in both tools: its
  output does not depend on the input, and whether it is stuck at 0 or 1
  depends on the order in which the cells are updated, in QCADesigner (random
  seed, or sequential order) as in QCASim.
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
  3 inputs, 16 clock periods, 700 000 time steps) in 19 s, QCADesigner in
  43 s on the same machine.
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
machine (QCAForge with `qca-sim sim`, QCADesigner with `dump_sim`, both
including file input and output).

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
