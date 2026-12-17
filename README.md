# QCASim
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](./LICENSE)
[![Build and Test](https://github.com/mihajanez/QCASim/actions/workflows/build-test.yml/badge.svg)](https://github.com/mihajanez/QCASim/actions/workflows/build-test.yml)

QCASim is the simulation core and command-line tool of the QCAForge framework for binary, ternary and quaternary quantum-dot cellular automata (QCA). It consists of the library **QCACore** (`qca-core`), which implements the data model, the open file formats, the simulation models and the robustness engine, and the command-line tool **QCASim** (`qca-sim`) for scripted, reproducible and large-scale simulation studies. The desktop application [QCAForge](https://github.com/mihajanez/QCAForge) uses the same library.

## Features

- **Simulation models**: the bistable approximation (binary cells, with a heuristic extension for eight-dot cells), the time-dependent coherence vector model (each cell a two-state quantum system that precesses and relaxes towards thermal equilibrium; cells with several polarization components are simulated with the equivalent density-matrix equation; its defaults are QCADesigner's, for cells of about 20 nm, and larger cells need a minimum clock amplitude and a temperature near zero) and the quantum-mechanical ICHA model (intercellular Hartree approximation) for cells with any number of dots and electrons; the cell update order (sequential, reverse, random or simultaneous) and the clock waveform (QCAForge's, QCADesigner's or, for the coherence vector model, QCADesigner-E's Gaussian clock) are selectable. Further models are added through a common model interface. The bistable and coherence vector models reproduce QCADesigner's bistable and coherence vector engines on the QCADesigner-E example circuits ([validation](validation/qcadesigner/README.md)).
- **Energy dissipation**: the coherence vector model computes, for every cell and clock cycle, the energy dissipated to the thermal bath and the energy exchanged with the clock and with the neighbouring cells, and stores it as an energy report in the simulation file; it reproduces the energy estimates of QCADesigner-E ([validation](validation/qcadesigner/README.md#energy-dissipation)).
- **Performance and reliability**: one simulation uses several cores where the result does not depend on the order of the cell updates (the coherence vector model of large designs, and the simultaneous update order of the ICHA and bistable models), with results that are identical for any number of threads; the ICHA model computes only the ground state of each cell (Lanczos method). Every simulation file records how the iterations converged (iterations per sample, samples that reached the iteration limit, model warnings such as a diverging integration), and robustness sweeps flag variants with unconverged samples.
- **Physically consistent quasi-static switching**: the ICHA, bistable and coherence vector models can latch cells in the hold phase of their clock (a cell that cannot tunnel keeps its charge state), and the ICHA and bistable models can follow the clock in several relaxation sub-steps between the recorded samples (`time_substeps`), so that the result does not depend on the cell update order or on the time resolution. Sub-steps that do not converge are counted in the convergence report, and `qca-sim numerics` checks whether a result changes with the update order or a finer time step.
- **Design check**: `qca-sim check` (and every `qca-sim sim`) reports overlapping cells and overlapping quantum dots (within a cell or between cells, with an optional minimum clearance), cells that nothing can drive (no neighbour, or none in the same or the previous clock zone), clock phases that are not multiples of 90°, and missing, unlabelled or duplicate inputs and outputs.
- **Logic modality**: binary, ternary or quaternary logic per design. Eight-dot cells have four states (A, B, C, D); ternary logic treats the two zero states C and D as one value, quaternary logic keeps them apart, binary logic uses A and B only. The modality decides which input values are enumerated, how truth tables are read and how they are scored.
- **File formats**: `.qcd` (QCA design: layout, cell architectures and all simulation settings) and `.qcs` (self-contained simulation results with metadata)
- **QCADesigner interoperability**: `qca-sim convert` reads and writes QCADesigner and QCADesigner-E design files (`.qca`, binary four-dot cells), so the same layout can be simulated in both tools
- **Truth tables**: logic states of the input and output cells per input combination, with clock, logical and value thresholds and per-cell clock delays; `qca-sim truth --margins` adds the polarization margin of every value and, for the ICHA model, the state energy margin (how far the lowest charge configuration of another logic state lies above that of the cell's state)
- **Sequential verification**: `qca-sim verify` checks the truth table of a simulation against a finite-state machine (JSON specification or a built-in one: ternary T flip-flop, memorizing cell, majority latch, off-axis counter), judging each row from the previous outputs or following the machine from its initial state
- **Robustness sweeps**: `qca-sim robustness` sweeps one or two exported geometry, model or clock parameters, simulates all variants in parallel and scores them against the expected behaviour (including a finite-state machine); every point is scored at once in each logic modality its inputs cover (binary rows of a ternary or quaternary sweep, ternary rows of a quaternary one) and carries its polarization and energy margins; variants with overlapping dots are recorded as physically invalid and not simulated; optional numerical checks resimulate every variant with other update orders and finer time steps and flag numerically sensitive points; Monte Carlo defects and the exhaustive enumeration of single and double cell defects (missing, stuck at A-D) with per-cell criticality; sweeps can be split into slices for HPC job arrays, checkpointed and merged
- **Publication output**: `scripts/publication.py` turns run files into journal-ready figures (operating-region maps with invalid geometry hatched, Monte Carlo yield curves with confidence intervals, criticality maps of the layout) and a LaTeX table
- **HPC workflow**: Slurm scripts and a guide for the FRIDA cluster (UL FRI) in [`hpc/frida`](hpc/frida/README.md)
- **Python scripts**: generation of design variants, batch simulation and analysis of results in [`scripts/`](scripts/)

## Installation

```bash
git clone https://github.com/mihajanez/QCASim.git
cd QCASim
cargo build --release
```

Every [release](https://github.com/mihajanez/QCASim/releases) provides packaged binaries for Linux x86_64 and Windows, statically linked Linux binaries for x86_64 and aarch64 (`qca-sim-linux-x86_64`, `qca-sim-linux-aarch64`), which run on any Linux system including HPC compute nodes, and the container image `ghcr.io/mihajanez/qcasim`.

## Usage

### Run Simulation

```bash
qca-sim sim examples/line.qcd
```

With the coherence vector model, `qca-sim sim` also prints the energy
dissipated to the thermal bath, in total and per clock cycle.

The number of threads of a simulation follows `RAYON_NUM_THREADS` (default: all cores).

### Export traces

```bash
qca-sim export result.qcs -o result.csv   # spreadsheets and scripts
qca-sim export result.qcs -o result.vcd   # waveform viewers (e.g. GTKWave)
```

### Check a design

```bash
qca-sim check examples/flipflop1.qcd
qca-sim check adder.qca
```

### Truth table of a simulation

```bash
qca-sim truth examples/line.qcs
qca-sim truth --margins examples/line.qcs          # with polarization and energy margins
```

### Numerical sensitivity

```bash
# simulate with every update order and twice the sub-steps; compare the outputs
qca-sim numerics design.qcd --orders 0,1,2,3 --substep-factor 2 -d Q:1
```

A result whose outputs change is an artefact of the numerics (the order in
which the cells relax, or too coarse time steps), not a property of the
circuit. The ICHA and bistable models then need more `time_substeps` and,
for circuits that store a state, hold-phase latching (`hold_latch_energy`
of the ICHA model, `hold_latch` of the bistable and coherence vector models).

### Verify a sequential circuit

```bash
qca-sim verify flipflop.qcs --fsm ternary_flipflop -d R:1 -d Q:1
qca-sim verify counter.qcs --fsm counter.json --strict --initial A
```

A specification names the input and output labels, the states, the
transition rules and the outputs of every state; see
`qca-core/src/analysis/fsm.rs` for the format. In the default mode each row
is judged from the state the previous outputs show; `--strict` follows the
machine itself, so that an error propagates.

### Convert QCADesigner designs

```bash
# QCADesigner / QCADesigner-E (.qca) -> QCAForge (.qcd)
qca-sim convert adder.qca -o adder.qcd
# QCAForge (.qcd, four-dot cells only) -> QCADesigner (.qca)
qca-sim convert adder.qcd -o adder.qca
# set the logic modality of a design (binary, ternary or quaternary)
qca-sim convert majority.qcd -o majority-quaternary.qcd --modality quaternary
```

Imported designs keep the exact dot positions and dot order of QCADesigner's
cells (so polarizations read the same in both tools), get one layer per
QCADesigner cell layer, 11.5 nm apart (QCADesigner's default layer
separation), binary logic and QCADesigner's default bistable settings (clock
energies 3.8e-23 J and 9.8e-22 J, QCADesigner's clock waveform, 65 nm radius
of effect, relative permittivity 12.9, cells updated in place), with which the
bistable model gives QCADesigner's outputs on the QCADesigner-E example
circuits; see [validation/qcadesigner](validation/qcadesigner/README.md).
They also get QCADesigner's default coherence vector settings (1 K,
relaxation time 1 fs, time step 0.1 fs, Euler integration, 80 nm radius of
effect, and the clock period of QCADesigner's 70 ps exhaustive simulation,
70 ps / 2^(n+1) for n inputs); select the *Coherence vector* model to compare
with QCADesigner's coherence vector engine.
Crossover and vertical (via) cell modes are kept and written back; as in
QCADesigner, they do not change the simulation.

### Robustness sweeps

```bash
# check a sweep and see how it splits into 8 slices
qca-sim robustness plan examples/line.qcd hpc/frida/examples/line-geometry.json --tasks 8
# run it (all cores), or one slice of it
qca-sim robustness run examples/line.qcd hpc/frida/examples/line-geometry.json -o run.json
qca-sim robustness run examples/line.qcd hpc/frida/examples/line-geometry.json -o parts/run.json --slice 3/8
# merge the slices and print statistics
qca-sim robustness merge parts -o run.json
qca-sim robustness summary --header run.json
```

Monte Carlo studies of random fabrication defects use the parameters
`defects.displacement` (standard deviation of a Gaussian displacement of every
normal and output cell, nm), `defects.rotation` (degrees), `defects.missing`
(probability that a normal cell is missing) and `defects.seed` (the sample).
Sweeping the defect size on the first axis and `defects.seed` over 0..N-1 on
the second simulates N samples of every defect level; every sample keeps its
pattern of defects as their size grows. `summary --per-x` prints the fraction
of fully correct samples (yield) per defect level with its 95 % confidence
interval:

```bash
qca-sim robustness run examples/line.qcd hpc/frida/examples/line-montecarlo.json -o mc.json
qca-sim robustness summary --per-x --header mc.json
```

Exhaustive defect enumeration uses `defects.cell` (the number of a normal
cell, 0..N-1 in layer and cell order; -1 none) with `defects.kind` (0
missing, 1-4 stuck at A, B, C or D) or `defects.cell2` (a second missing
cell); `robustness criticality` prints, for every cell, the defects that
break the circuit:

```bash
qca-sim robustness run design.qcd defects.json -o defects.run.json
qca-sim robustness criticality defects.run.json
```

with `defects.json`

```json
{ "x_axis": { "parameter": "defects.cell", "values": "-1:20:1" },
  "y_axis": { "parameter": "defects.kind", "values": "0:4:1" },
  "expected_behavior": "reference" }
```

Further configuration fields: `"min_dot_clearance"` (smallest gap between
the surfaces of two dots in nm, default 0; variants that violate it are
recorded as physically invalid and not simulated; `null` turns the check
off), `"sensitivity": {"update_orders": [1, 3], "substep_factor": 2}`
(numerical checks of every variant) and, with `"expected_behavior": "fsm"`,
`"fsm"` (a specification, the name of a built-in machine or a JSON file next
to the configuration). `robustness points` prints one line per point
(accuracy in every modality, validity, sensitivity, margins) and
`robustness summary` adds the number of invalid, unconverged and
numerically sensitive points, the fully correct points per modality and the
smallest margins.

Figures and tables for papers:

```bash
pip install numpy matplotlib
python scripts/publication.py runs/*.json -o figures --design design.qcd --table figures/summary.tex
```

The run file opens in QCAForge (Robustness → Open results). Inside a Slurm
job array the slice and the thread count are taken from
`SLURM_ARRAY_TASK_ID`/`SLURM_ARRAY_TASK_COUNT` and `SLURM_CPUS_PER_TASK`;
every finished point is checkpointed, so an interrupted task continues where
it stopped. See [`hpc/frida/README.md`](hpc/frida/README.md) for the complete
cluster workflow (job arrays, campaigns of many sweeps, containers).

### Analysis

Use the Jupyter notebook `scripts/analysis.ipynb` for interactive analysis of simulation results and visualization.

## File Formats

- **`.qcd`**: QCA design files containing circuit layout, cell positions, and simulation parameters
- **`.qcs`**: QCA simulation files containing simulation results and metadata (a tar archive: `DESIGN.json`, `METADATA.json` with the convergence report, `DATA.bin`, for models that compute it the energy report `ENERGY.json`, with energies in meV and times in ps, and for the ICHA model the state energy margins of the stored cells at every sample, `MARGINS.json`, in meV)
- **`.qca`**: QCADesigner / QCADesigner-E design files (import and export, binary cells)

A design's `simulation_settings.logic_modality` (`"binary"`, `"ternary"` or
`"quaternary"`) is optional; designs without it keep their original
behaviour (every state of the cell is an input value, binary or ternary
scoring).

## Project Structure

- `qca-core/`: Core simulation engine and data structures, truth tables and the robustness engine (`analysis::robustness`)
- `qca-sim/`: CLI application for running and analyzing simulations
- `hpc/`: Slurm workflow for HPC clusters (FRIDA)
- `examples/`: example designs (wire with a simulation result, flip-flops); the elementary ternary structures are in the `examples/` folder of QCAForge
- `scripts/`: Python analysis tools and batch processing utilities

## License

This project is licensed under the MIT License. See the [LICENSE](LICENSE) file for details.
