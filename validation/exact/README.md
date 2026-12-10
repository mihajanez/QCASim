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
