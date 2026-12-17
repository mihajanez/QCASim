# Exact two-cell reference for the ICHA model

The ICHA model of QCACore treats the interaction between cells in the
intercellular Hartree approximation: every cell is computed in the mean field
of the other cells' dot occupancies. This folder compares it with the exact
ground state of the same Hamiltonian for a fixed driver cell and two quantum
cells A and B in a line, for four-dot (`two_state`, 20 nm pitch) and
eight-dot cells (`tri_state_60`, 60 nm pitch).

* `exact.py` builds the Hamiltonian of a cell exactly as QCACore does (one
  spin-up and one spin-down electron per cell, n^2 basis states; tunnelling
  between connected dots equal to the clock value, on-site repulsion
  vq/(d/3), intra-cell Coulomb repulsion vq/r, Coulomb interaction with the
  other cells' dots neutralized by a background charge of 2/n per dot) and
  diagonalizes the coupled A-B system in the product basis (n^4 states:
  256 or 4,096). It is independent of QCACore (Python, NumPy, SciPy).
  `hartree()` solves the same system in the Hartree approximation, to check
  the reimplementation against QCACore.
* `qcasim_icha.py` simulates the same line with `qca-sim` (ICHA model, clock
  from the given maximum down to the hold value) and reads the hold-phase
  polarizations from the `.qcs` file.
* `sweep.py` runs all three for 21 driver polarizations and four tunnelling
  energies per cell type and writes `response.tsv`; `plot_pgf.py` writes the
  figure of the paper (`Figure_exact.tex`, pgfplots).

```bash
cargo build --release -p qca-sim      # in the repository root
pip install numpy scipy
./sweep.py && ./plot_pgf.py           # a few minutes
```

## Results (`response.tsv`, QCASim 1.4.0)

* The Hartree reimplementation reproduces QCACore's polarizations to six
  decimals at 488 of 504 points; the other 16 lie at a driver polarization
  of 0 or +-0.1, where the self-consistent equations have several solutions
  and the two implementations start from different states.
* For drivers with |Pd| >= 0.5 the exact and ICHA polarizations agree to
  within 1e-3 at weak tunnelling (hold phase) and 0.02 at strong tunnelling;
  in between, where the cells switch, ICHA overestimates the polarization by
  up to 0.24 (four-dot, 1 meV) and 0.20 (eight-dot, 0.1 meV).
* The dominant polarization component and its sign agree for every driver
  with |Pd| >= 0.4 wherever the exact polarization exceeds 0.05.
* For weakly polarized drivers (|Pd| <= 0.3) and weak tunnelling, the exact
  ground state of two eight-dot cells is a correlated configuration along the
  second polarization axis (P2 = +1 in A, -1 in B), which ICHA, following the
  driver, does not reach.

## Off-axis and weakly driven couplings (`offaxis.py`, QCASim 1.5.0)

`offaxis.py` extends the comparison to the couplings that the off-axis
circuits use: a fixed eight-dot driver in state A, B, C or D (full
polarization, or scaled to 0.5 and 0.25) and two quantum cells on a straight
line leaving the driver at an angle theta of 0 to 45 degrees (and -14 to -30
degrees), with 60, 75, 90 or 120 nm between neighbouring cells and a
tunnelling energy of 0.02 meV (near the hold phase) or 0.1 meV (switching).
For each of the 864 placements it compares the exact ground state of the
two coupled cells (4,096 states), the Hartree reimplementation and QCASim's
ICHA model (four sub-steps, no latching), and writes `offaxis.tsv`;
`./offaxis.py --summary` writes the agreement per placement
(`offaxis-summary.tsv`): cells whose dominant polarization component and sign
agree, and the largest difference of the polarization vectors.

```bash
QCASIM=../../target/release/qca-sim ./offaxis.py      # about 15 minutes
./offaxis.py --summary > offaxis-summary.tsv
```

Results:

* Inside the coupling classes (|theta| = 0, 10, 17 to 25, 35 and 45
  degrees), with a fully polarized driver, the exact and the ICHA cells have
  the same state in 382 of 384 comparisons near the hold phase (the other
  two, at 90 nm and 10 and 35 degrees, are cells whose two polarization
  components are almost equal) and in all 384 while switching. The
  polarizations differ by at most 0.013 at 60 nm, 0.04 at 75 nm, 0.24 at
  90 nm (the same two cells) and 0.05 at 120 nm near the hold phase, and by
  at most 0.15 while switching, where ICHA overestimates the polarization as on the axis.
  This covers the off-axis links of the 8-cell latch and counters (17 degrees).
* At the boundaries between the classes (5, 14, 30 and 40 degrees), at 60 nm
  and near the hold phase, the exact ground state of 10 of 48 cells is
  another state than ICHA's: there the coupling to two polarization axes is
  almost equal, and the correlated two-cell ground state differs from the
  mean field. At 75 nm 4 of 48 cells differ, at 90 and 120 nm none.
  Circuits should therefore keep their off-axis links away from these
  angles, as the 8-cell designs do.
* With a weakly polarized driver (0.25) near the hold phase, the exact cells
  take another state than ICHA's in 14 of 144 comparisons, also on the
  axes: as for the in-line chain above, the exact ground state of two weakly
  driven eight-dot cells can be a correlated configuration along the other
  polarization axis, which the mean field, following the driver, does not
  reach. With a driver polarization of 0.5, 2 of 144 differ.
* The symmetry of the eight-dot ring shows in the results: every placement
  at theta and theta + 45 degrees, and at theta and -theta, gives the same
  numbers with the states relabelled.
* The Hartree reimplementation agrees with QCASim to 1e-3 except at the
  boundary angles (14 degrees with every driver, 5, 30 and 40 degrees with a
  weak driver), where the self-consistent equations have several solutions
  and the two implementations start from different states (QCASim follows
  the clock from strong tunnelling, the reimplementation starts from
  unpolarized cells).
