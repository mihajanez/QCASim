//! Coherence vector model.
//!
//! Every cell is a two-state quantum system (its two polarization states,
//! coupled by tunnelling) that interacts with its neighbours through the kink
//! energy in a Hartree (mean-field) approximation, as in Tougaw and Lent's
//! coherence vector formalism and QCADesigner's coherence vector engine. The
//! state of a cell is its coherence vector `lambda = (<sigma_x>, <sigma_y>,
//! <sigma_z>)`, whose z component is the polarization. With the Hamiltonian
//!
//! ```text
//!     H = -gamma sigma_x - (sum_j Ek_j P_j / 2) sigma_z
//! ```
//!
//! (`gamma` the clock-controlled tunnelling energy, `Ek_j` the kink energy to
//! neighbour j, `P_j` its polarization) the vector obeys the damped Bloch
//! equation
//!
//! ```text
//!     d lambda / dt = Omega x lambda - (lambda - lambda_ss) / tau,
//!     Omega = (-2 gamma, 0, -sum_j Ek_j P_j) / hbar,
//!     lambda_ss = -Omega / |Omega| tanh(hbar |Omega| / (2 kB T)),
//! ```
//!
//! i.e. it precesses about the energy vector and relaxes, with the relaxation
//! time `tau`, towards the thermal equilibrium of the instantaneous
//! Hamiltonian. The equation is integrated in time with a fixed time step
//! (explicit Euler or fourth-order Runge-Kutta), and every time step updates
//! all cells from the polarizations of the previous step, so the result does
//! not depend on any cell order. The physical length of a clock period is a
//! setting; the samples of the simulation are spread evenly over it, the
//! clock energies are interpolated linearly between samples, and the inputs
//! change at the start of a sample.
//!
//! Cells with several polarization components (eight-dot cells, with the
//! states +-1 of each component as basis states) are simulated with the same
//! equation written for the density matrix,
//!
//! ```text
//!     d rho / dt = -i / hbar [H, rho] - (rho - rho_ss) / tau,
//!     H_ss' = E_s delta_ss' - gamma (1 - delta_ss'),
//!     E_s = -1/2 sum_k s_k sum_j sum_l Ek_j,kl P_j,l,
//!     rho_ss = exp(-H / (kB T)) / Z,
//! ```
//!
//! where the clock couples every pair of basis states. For a cell with two
//! states this is exactly the coherence vector equation above (with lambda_z =
//! rho_11 - rho_22); the polarization of component k is the occupation of
//! its state +1 minus that of its state -1.
//!
//! The model follows the energy of every cell, `<H> = -gamma lambda_x -
//! (sum_j Ek_j P_j / 2) lambda_z` (`Tr(H rho)` for several components). In
//! every time step the energy that leaves the cell is split into the energy
//! dissipated to the thermal bath, `(<H> - <H>_ss) h / tau` (`<H>_ss` the
//! energy of the thermal equilibrium, `h` the time step), the energy given to
//! the clock, `lambda_x d gamma` (`-<dH/d gamma> d gamma`), and the energy
//! given to the neighbours, `P / 2 d(sum_j Ek_j P_j)`; computed from the
//! state at the start of the step, the three add up exactly to the decrease
//! of `<H>` with Euler integration. The flows are summed per clock cycle of
//! the cell and over the simulation (see [`crate::simulation::energy`]), as
//! in QCADesigner-E's coherence vector energy engine, which evaluates them
//! from the state at the end of the step (setting *Energy evaluation*).
//!
//! The default settings are QCADesigner's (1 K, relaxation time 1 fs, time
//! step 0.1 fs, clock energies 3.8e-23 J and 9.8e-22 J), made for cells about
//! 20 nm in size. The kink energies of larger cells, such as the 60-110 nm
//! eight-dot cells of the ternary designs, are far smaller: simulate them with
//! a minimum clock amplitude and a temperature near zero.

use super::{CellType, QCACellArchitecture, QCACellIndex, QCALayer, SimulationModelTrait};
use crate::objects::cell::{
    dot_probability_distribution_to_polarization, polarization_to_dot_probability_distribution,
};
use crate::simulation::bistable::BistableModel;
use crate::simulation::energy::{QCACellEnergy, QCAEnergyCycle, QCAEnergyFlows, QCAEnergyReport};
use crate::simulation::model::{
    ClockGeneratorSettingsTrait, ClockWaveform, SimulationModelSettingsTrait,
};
use crate::simulation::settings::{InputDescriptor, OptionsEntry, OptionsList};
use log::warn;
use nalgebra::DMatrix;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use serde_inline_default::serde_inline_default;
use std::collections::{BTreeMap, HashMap};

/// Reduced Planck constant [J s].
const HBAR: f64 = 1.054_571_817e-34;
/// Boltzmann constant [J/K].
const KB: f64 = 1.380_649e-23;
/// One meV in joules.
const MEV: f64 = 1e-3 * 1.602_176_634e-19;

#[serde_inline_default]
#[derive(Serialize, Deserialize, Clone)]
pub struct CoherenceVectorModelSettings {
    /// Iterations of the initial steady-state solution.
    #[serde_inline_default(1000)]
    max_iterations: usize,

    /// Convergence tolerance of the initial steady-state solution.
    #[serde_inline_default(1e-7)]
    convergence_tolerance: f64,

    /// Radius of effect [nm].
    #[serde_inline_default(90.0)]
    neighborhood_radius: f64,

    #[serde_inline_default(12.9)]
    relative_permitivity: f64,

    /// Temperature [K].
    #[serde_inline_default(1.0)]
    temperature: f64,

    /// Relaxation time [fs].
    #[serde_inline_default(1.0)]
    relaxation_time: f64,

    /// Integration time step [fs].
    #[serde_inline_default(0.1)]
    time_step: f64,

    /// 0 = explicit Euler, 1 = fourth-order Runge-Kutta.
    #[serde_inline_default(0)]
    integration_method: usize,

    /// State from which the energy flows of a time step are computed: 0 =
    /// the state at its start (the flows then add up exactly to the change
    /// of the cells' energy with Euler integration), 1 = the state at its end
    /// (as QCADesigner-E does; the energy dissipated to the bath is then
    /// lower by about time_step / relaxation_time).
    #[serde_inline_default(0)]
    energy_evaluation: usize,

    /// Hold-phase latching: while the clock of a cell is at the hold
    /// (minimum) amplitude, the cell cannot tunnel and therefore neither
    /// relaxes nor changes its state. Off by default (relaxation towards the
    /// instantaneous equilibrium also during the hold, as in QCADesigner).
    #[serde_inline_default(false)]
    hold_latch: bool,
}

#[serde_inline_default]
#[derive(Serialize, Deserialize, Clone)]
pub struct CoherenceVectorClockGeneratorSettings {
    #[serde_inline_default(1)]
    num_cycles: usize,

    /// Tunnelling energy in the hold phase [meV] (QCADesigner: 3.8e-23 J).
    #[serde_inline_default(3.8e-23 / MEV)]
    amplitude_min: f64,

    /// Tunnelling energy in the relax phase [meV] (QCADesigner: 9.8e-22 J).
    #[serde_inline_default(9.8e-22 / MEV)]
    amplitude_max: f64,

    #[serde_inline_default(0)]
    extra_periods: usize,

    #[serde_inline_default(100)]
    samples_per_input: usize,

    /// 0 = QCAForge's clock, 1 = QCADesigner's (see ClockWaveform).
    #[serde_inline_default(1)]
    waveform: usize,

    /// Duration of one clock period [ps].
    #[serde_inline_default(10.0)]
    clock_period: f64,
}

impl CoherenceVectorModelSettings {
    pub fn new() -> Self {
        serde_json::from_str::<CoherenceVectorModelSettings>("{}").unwrap()
    }
}

impl SimulationModelSettingsTrait for CoherenceVectorModelSettings {
    fn get_max_iterations(&self) -> usize {
        self.max_iterations
    }
    fn get_convergence_tolerance(&self) -> f64 {
        self.convergence_tolerance
    }
}

impl CoherenceVectorClockGeneratorSettings {
    pub fn new() -> Self {
        serde_json::from_str::<CoherenceVectorClockGeneratorSettings>("{}").unwrap()
    }
}

impl ClockGeneratorSettingsTrait for CoherenceVectorClockGeneratorSettings {
    fn get_num_cycles(&self) -> usize {
        self.num_cycles
    }
    fn get_amplitude_min(&self) -> f64 {
        self.amplitude_min
    }
    fn get_amplitude_max(&self) -> f64 {
        self.amplitude_max
    }
    fn get_extra_periods(&self) -> usize {
        self.extra_periods
    }
    fn get_samples_per_input(&self) -> usize {
        self.samples_per_input
    }
    fn get_waveform(&self) -> ClockWaveform {
        ClockWaveform::from_index(self.waveform)
    }
}

/// Coupling of one cell to one neighbour.
struct Neighbour {
    /// Offset of the neighbour's polarization components in `polarization`.
    offset: usize,
    /// Number of polarization components of the neighbour.
    components: usize,
    /// Kink energies [J] (E_opposite - E_same, positive for neighbours that
    /// align), row-major: [own component][neighbour component].
    kink_energy: Vec<f64>,
}

/// Largest number of basis states of a cell (two polarization components).
const MAX_STATES: usize = 4;
type Matrix = [[f64; MAX_STATES]; MAX_STATES];

/// Density matrix `re + i im` of a cell with `n` basis states; basis state
/// 2k is the state +1 of component k, 2k + 1 its state -1.
#[derive(Clone, Copy)]
struct DensityMatrix {
    n: usize,
    re: Matrix,
    im: Matrix,
}

/// Quantum state of a cell.
#[derive(Clone, Copy)]
enum CellState {
    /// Coherence vector of a two-state cell.
    TwoState([f64; 3]),
    /// Density matrix of a cell with several polarization components.
    MultiState(DensityMatrix),
}

/// Energy flows out of a cell [J]: to the bath, to the clock, to the
/// neighbours.
type Flows = [f64; 3];

/// Energy bookkeeping of a cell.
#[derive(Default)]
struct CellEnergy {
    /// Flows since the start of the current clock cycle.
    current: Flows,
    /// Start [s] of the current clock cycle (None before the first).
    cycle_start: Option<f64>,
    /// Complete clock cycles: start [s], end [s], flows.
    cycles: Vec<(f64, f64, Flows)>,
    /// Flows before the start of the current clock cycle.
    closed: Flows,
}

impl CellEnergy {
    /// Flows over the whole simulation.
    fn total(&self) -> Flows {
        std::array::from_fn(|c| self.closed[c] + self.current[c])
    }
}

/// A cell whose state is simulated (normal and output cells).
struct DynamicCell {
    index: QCACellIndex,
    offset: usize,
    components: usize,
    clock_zone: usize,
    neighbours: Vec<Neighbour>,
    /// For a two-state cell whose neighbours are all two-state cells: the
    /// neighbours' polarization offsets and kink energies [J], stored
    /// contiguously for the inner loop of the time integration.
    two_state_neighbours: Vec<(usize, f64)>,
    state: CellState,
    energy: CellEnergy,
    /// Kink energies acting on the cell in the previous time step.
    previous_fields: [f64; 2],
}

/// Settings of a time step.
#[derive(Clone, Copy)]
struct StepParameters {
    /// Clock energy at or below which a cell is latched (hold-phase
    /// latching), if latching is on.
    latch_gamma: Option<f64>,
    h: f64,
    tau: f64,
    temperature: f64,
    runge_kutta: bool,
    energy_at_end: bool,
}

/// Designs with at least this many simulated cells update them in parallel
/// when more than one thread is available. The cells synchronize after every
/// time step, so smaller designs run faster on one thread.
const PARALLEL_CELLS: usize = 2048;

/// Smallest number of cells that one thread updates in a time step.
const PARALLEL_CHUNK: usize = 256;

/// Input or fixed cell.
struct StaticCell {
    offset: usize,
    components: usize,
    /// Index of the input, for input cells.
    input: Option<usize>,
}

pub struct CoherenceVectorModel {
    model_settings: CoherenceVectorModelSettings,
    clock_settings: CoherenceVectorClockGeneratorSettings,
    /// Position of every cell's polarization components in `polarization`.
    cell_offsets: BTreeMap<QCACellIndex, (usize, usize)>,
    dynamic_cells: Vec<DynamicCell>,
    static_cells: Vec<StaticCell>,
    polarization: Vec<f64>,
    /// Clock energies [J] of the previous sample (None before the first).
    previous_gamma: Option<[f64; 4]>,
    /// Clock energies [J] of the previous time step.
    step_gamma: [f64; 4],
    /// Simulated time [s].
    time: f64,
    diverged: bool,
}

/// Thermal equilibrium of a two-state cell with tunnelling energy `gamma` and
/// summed kink energy `pek` (both in J) at temperature `temperature`.
fn steady_state(pek: f64, gamma: f64, temperature: f64) -> [f64; 3] {
    let magnitude = (4.0 * gamma * gamma + pek * pek).sqrt();
    if magnitude == 0.0 {
        return [0.0; 3];
    }
    let thermal = if temperature > 0.0 {
        (magnitude / (2.0 * KB * temperature)).tanh()
    } else {
        1.0
    };
    [
        2.0 * gamma / magnitude * thermal,
        0.0,
        pek / magnitude * thermal,
    ]
}

/// Right-hand side of the damped Bloch equation.
fn derivative(lambda: &[f64; 3], omega: &[f64; 3], lambda_ss: &[f64; 3], tau: f64) -> [f64; 3] {
    let cross = [
        omega[1] * lambda[2] - omega[2] * lambda[1],
        omega[2] * lambda[0] - omega[0] * lambda[2],
        omega[0] * lambda[1] - omega[1] * lambda[0],
    ];
    [
        cross[0] - (lambda[0] - lambda_ss[0]) / tau,
        cross[1] - (lambda[1] - lambda_ss[1]) / tau,
        cross[2] - (lambda[2] - lambda_ss[2]) / tau,
    ]
}

#[cfg(test)]
/// Advances `lambda` by one time step `h` with constant `pek` and `gamma`.
fn integrate(
    lambda: &[f64; 3],
    pek: f64,
    gamma: f64,
    temperature: f64,
    tau: f64,
    h: f64,
    runge_kutta: bool,
) -> [f64; 3] {
    let lambda_ss = steady_state(pek, gamma, temperature);
    integrate_in(lambda, pek, gamma, &lambda_ss, tau, h, runge_kutta)
}

/// Advances `lambda` by one time step `h` with constant `pek` and `gamma`,
/// whose thermal equilibrium is `lambda_ss`.
fn integrate_in(
    lambda: &[f64; 3],
    pek: f64,
    gamma: f64,
    lambda_ss: &[f64; 3],
    tau: f64,
    h: f64,
    runge_kutta: bool,
) -> [f64; 3] {
    let omega = [-2.0 * gamma / HBAR, 0.0, -pek / HBAR];
    let f = |l: &[f64; 3]| derivative(l, &omega, lambda_ss, tau);
    let add =
        |a: &[f64; 3], b: &[f64; 3], s: f64| [a[0] + s * b[0], a[1] + s * b[1], a[2] + s * b[2]];
    if !runge_kutta {
        return add(lambda, &f(lambda), h);
    }
    let k1 = f(lambda);
    let k2 = f(&add(lambda, &k1, h / 2.0));
    let k3 = f(&add(lambda, &k2, h / 2.0));
    let k4 = f(&add(lambda, &k3, h));
    [
        lambda[0] + h / 6.0 * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0]),
        lambda[1] + h / 6.0 * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1]),
        lambda[2] + h / 6.0 * (k1[2] + 2.0 * k2[2] + 2.0 * k3[2] + k4[2]),
    ]
}

/// Hamiltonian of a cell with `n` basis states: the kink energies `fields`
/// (one per component, positive values favour the state +1) on the diagonal,
/// the tunnelling energy `gamma` between every pair of states.
fn hamiltonian(n: usize, fields: &[f64], gamma: f64) -> Matrix {
    let mut h = [[0.0; MAX_STATES]; MAX_STATES];
    for a in 0..n {
        for b in 0..n {
            h[a][b] = if a == b {
                let sign = if a % 2 == 0 { 1.0 } else { -1.0 };
                -0.5 * sign * fields[a / 2]
            } else {
                -gamma
            };
        }
    }
    h
}

/// Thermal equilibrium exp(-H / (kB T)) / Z of the Hamiltonian `h`.
fn thermal_density(n: usize, h: &Matrix, temperature: f64) -> Matrix {
    let eigen = DMatrix::from_fn(n, n, |a, b| h[a][b]).symmetric_eigen();
    let minimum = eigen.eigenvalues.min();
    let weights: Vec<f64> = eigen
        .eigenvalues
        .iter()
        .map(|e| {
            if temperature > 0.0 {
                (-(e - minimum) / (KB * temperature)).exp()
            } else if (e - minimum).abs() <= 1e-12 * minimum.abs().max(f64::MIN_POSITIVE) {
                1.0
            } else {
                0.0
            }
        })
        .collect();
    let z: f64 = weights.iter().sum();
    let mut rho = [[0.0; MAX_STATES]; MAX_STATES];
    for a in 0..n {
        for b in 0..n {
            rho[a][b] = (0..n)
                .map(|i| weights[i] * eigen.eigenvectors[(a, i)] * eigen.eigenvectors[(b, i)])
                .sum::<f64>()
                / z;
        }
    }
    rho
}

/// Time derivative of the density matrix `rho`.
fn density_derivative(rho: &DensityMatrix, h: &Matrix, rho_ss: &Matrix, tau: f64) -> DensityMatrix {
    let n = rho.n;
    let mut d = DensityMatrix {
        n,
        re: [[0.0; MAX_STATES]; MAX_STATES],
        im: [[0.0; MAX_STATES]; MAX_STATES],
    };
    for a in 0..n {
        for b in 0..n {
            // -i/hbar [H, re + i im] = [H, im] / hbar - i [H, re] / hbar
            let mut commutator_re = 0.0;
            let mut commutator_im = 0.0;
            for c in 0..n {
                commutator_re += h[a][c] * rho.re[c][b] - rho.re[a][c] * h[c][b];
                commutator_im += h[a][c] * rho.im[c][b] - rho.im[a][c] * h[c][b];
            }
            d.re[a][b] = commutator_im / HBAR - (rho.re[a][b] - rho_ss[a][b]) / tau;
            d.im[a][b] = -commutator_re / HBAR - rho.im[a][b] / tau;
        }
    }
    d
}

fn density_add(a: &DensityMatrix, b: &DensityMatrix, s: f64) -> DensityMatrix {
    let mut r = *a;
    for i in 0..a.n {
        for j in 0..a.n {
            r.re[i][j] += s * b.re[i][j];
            r.im[i][j] += s * b.im[i][j];
        }
    }
    r
}

#[cfg(test)]
/// Advances the density matrix `rho` by one time step `h_step` with constant
/// kink energies `fields` and tunnelling energy `gamma`.
fn integrate_density(
    rho: &DensityMatrix,
    fields: &[f64],
    gamma: f64,
    temperature: f64,
    tau: f64,
    h_step: f64,
    runge_kutta: bool,
) -> DensityMatrix {
    let h = hamiltonian(rho.n, fields, gamma);
    let rho_ss = thermal_density(rho.n, &h, temperature);
    integrate_density_in(rho, &h, &rho_ss, tau, h_step, runge_kutta)
}

/// Advances the density matrix `rho` by one time step `h_step` under the
/// Hamiltonian `h` with thermal equilibrium `rho_ss`.
fn integrate_density_in(
    rho: &DensityMatrix,
    h: &Matrix,
    rho_ss: &Matrix,
    tau: f64,
    h_step: f64,
    runge_kutta: bool,
) -> DensityMatrix {
    let f = |r: &DensityMatrix| density_derivative(r, h, rho_ss, tau);
    if !runge_kutta {
        return density_add(rho, &f(rho), h_step);
    }
    let k1 = f(rho);
    let k2 = f(&density_add(rho, &k1, h_step / 2.0));
    let k3 = f(&density_add(rho, &k2, h_step / 2.0));
    let k4 = f(&density_add(rho, &k3, h_step));
    let mut r = density_add(rho, &k1, h_step / 6.0);
    r = density_add(&r, &k2, h_step / 3.0);
    r = density_add(&r, &k3, h_step / 3.0);
    density_add(&r, &k4, h_step / 6.0)
}

impl CellState {
    fn new(components: usize) -> Self {
        if components == 1 {
            CellState::TwoState([0.0; 3])
        } else {
            let n = 2 * components;
            let mut re = [[0.0; MAX_STATES]; MAX_STATES];
            for a in 0..n {
                re[a][a] = 1.0 / n as f64;
            }
            CellState::MultiState(DensityMatrix {
                n,
                re,
                im: [[0.0; MAX_STATES]; MAX_STATES],
            })
        }
    }

    /// Thermal equilibrium for the kink energies `fields` and clock `gamma`.
    fn steady(&self, fields: &[f64], gamma: f64, temperature: f64) -> Self {
        match self {
            CellState::TwoState(_) => {
                CellState::TwoState(steady_state(fields[0], gamma, temperature))
            }
            CellState::MultiState(rho) => {
                let h = hamiltonian(rho.n, fields, gamma);
                CellState::MultiState(DensityMatrix {
                    n: rho.n,
                    re: thermal_density(rho.n, &h, temperature),
                    im: [[0.0; MAX_STATES]; MAX_STATES],
                })
            }
        }
    }

    /// Largest difference between the entries of two states.
    fn difference(&self, other: &Self) -> f64 {
        match (self, other) {
            (CellState::TwoState(a), CellState::TwoState(b)) => {
                (0..3).map(|c| (a[c] - b[c]).abs()).fold(0.0, f64::max)
            }
            (CellState::MultiState(a), CellState::MultiState(b)) => {
                let mut d: f64 = 0.0;
                for i in 0..a.n {
                    for j in 0..a.n {
                        d = d
                            .max((a.re[i][j] - b.re[i][j]).abs())
                            .max((a.im[i][j] - b.im[i][j]).abs());
                    }
                }
                d
            }
            _ => f64::INFINITY,
        }
    }

    fn polarization(&self, out: &mut [f64]) {
        match self {
            CellState::TwoState(lambda) => out[0] = lambda[2].clamp(-1.0, 1.0),
            CellState::MultiState(rho) => {
                for (k, p) in out.iter_mut().enumerate() {
                    *p = (rho.re[2 * k][2 * k] - rho.re[2 * k + 1][2 * k + 1]).clamp(-1.0, 1.0);
                }
                let sum: f64 = out.iter().map(|p| p.abs()).sum();
                if sum > 1.0 {
                    out.iter_mut().for_each(|p| *p /= sum);
                }
            }
        }
    }
}

impl CoherenceVectorModel {
    pub fn new() -> Self {
        CoherenceVectorModel {
            model_settings: CoherenceVectorModelSettings::new(),
            clock_settings: CoherenceVectorClockGeneratorSettings::new(),
            cell_offsets: BTreeMap::new(),
            dynamic_cells: vec![],
            static_cells: vec![],
            polarization: vec![],
            previous_gamma: None,
            step_gamma: [0.0; 4],
            time: 0.0,
            diverged: false,
        }
    }

    /// Summed kink energy, per polarization component, acting on `cell`
    /// (positive values favour polarization +1).
    fn kink_fields(cell: &DynamicCell, polarization: &[f64]) -> Vec<f64> {
        let mut fields = vec![0.0; cell.components];
        Self::kink_fields_into(cell, polarization, &mut fields);
        fields
    }

    fn kink_fields_into(cell: &DynamicCell, polarization: &[f64], fields: &mut [f64]) {
        // Fast path for the common case of two-state cells.
        if !cell.two_state_neighbours.is_empty() {
            fields[0] = cell
                .two_state_neighbours
                .iter()
                .map(|&(offset, kink_energy)| kink_energy * polarization[offset])
                .sum();
            return;
        }
        fields.fill(0.0);
        for neighbour in &cell.neighbours {
            let p = &polarization[neighbour.offset..neighbour.offset + neighbour.components];
            for (k, field) in fields.iter_mut().enumerate() {
                for (l, pl) in p.iter().enumerate() {
                    *field += neighbour.kink_energy[k * neighbour.components + l] * pl;
                }
            }
        }
    }

    /// Writes the polarization of `cell` from its state.
    fn store_polarization(cell: &DynamicCell, polarization: &mut [f64]) {
        cell.state
            .polarization(&mut polarization[cell.offset..cell.offset + cell.components]);
    }

    /// Self-consistent steady state of all cells for the clock
    /// energies `gamma` (as QCADesigner's coherence vector engine computes it
    /// before the first time step).
    fn solve_steady_state(&mut self, gamma: &[f64; 4]) {
        let temperature = self.model_settings.temperature;
        for _ in 0..self.model_settings.max_iterations.max(1) {
            let mut change: f64 = 0.0;
            for i in 0..self.dynamic_cells.len() {
                let fields = Self::kink_fields(&self.dynamic_cells[i], &self.polarization);
                let cell = &mut self.dynamic_cells[i];
                let new = cell
                    .state
                    .steady(&fields, gamma[cell.clock_zone], temperature);
                change = change.max(new.difference(&cell.state));
                cell.state = new;
                Self::store_polarization(cell, &mut self.polarization);
            }
            if change <= self.model_settings.convergence_tolerance {
                break;
            }
        }
    }

    /// Integrates all cells over one sample, from the clock energies
    /// `from` to `to` (linearly interpolated).
    fn advance(&mut self, from: &[f64; 4], to: &[f64; 4]) {
        let settings = &self.model_settings;
        let clock = &self.clock_settings;
        let sample_time = clock.clock_period * 1e-12 * clock.num_cycles.max(1) as f64
            / clock.samples_per_input.max(1) as f64;
        let time_step = settings.time_step * 1e-15;
        let steps = ((sample_time / time_step).round() as usize).max(1);
        let h = sample_time / steps as f64;
        let tau = settings.relaxation_time * 1e-15;
        let temperature = settings.temperature;
        let runge_kutta = settings.integration_method == 1;
        let energy_at_end = settings.energy_evaluation == 1;

        let amplitude_middle = 0.5 * (clock.amplitude_min + clock.amplitude_max) * MEV;

        let latch_gamma = if settings.hold_latch {
            Some(
                clock.amplitude_min * MEV
                    + 1e-9 * (clock.amplitude_max - clock.amplitude_min).abs() * MEV,
            )
        } else {
            None
        };
        let parameters = StepParameters {
            latch_gamma,
            h,
            tau,
            temperature,
            runge_kutta,
            energy_at_end,
        };
        // Large designs update their cells in parallel; every cell depends
        // only on the polarizations of the previous time step, so that the
        // result does not depend on the number of threads.
        let parallel =
            rayon::current_num_threads() > 1 && self.dynamic_cells.len() >= PARALLEL_CELLS;
        for step in 0..steps {
            // Clock energies in the middle of the time step.
            let s = (step as f64 + 0.5) / steps as f64;
            let gamma: [f64; 4] = std::array::from_fn(|z| from[z] + (to[z] - from[z]) * s);
            // A new clock cycle of the cells in zone z starts when the clock
            // of zone z + 1 rises through the middle of the clock range.
            let new_cycle: [bool; 4] = std::array::from_fn(|z| {
                let next = (z + 1) % 4;
                self.step_gamma[next] < amplitude_middle && gamma[next] >= amplitude_middle
            });
            let time = self.time;
            let step_gamma = self.step_gamma;
            let polarization = &self.polarization;
            let update = |cell: &mut DynamicCell| {
                Self::step_cell(
                    cell,
                    polarization,
                    &gamma,
                    &step_gamma,
                    &new_cycle,
                    time,
                    &parameters,
                )
            };
            let diverged = if parallel {
                self.dynamic_cells
                    .par_iter_mut()
                    .with_min_len(PARALLEL_CHUNK)
                    .map(update)
                    .reduce(|| false, |a, b| a || b)
            } else {
                self.dynamic_cells
                    .iter_mut()
                    .map(update)
                    .fold(false, |a, b| a || b)
            };
            if diverged && !self.diverged {
                warn!(
                    "Coherence vector model diverging; decrease the time step or increase the relaxation time"
                );
                self.diverged = true;
            }
            for cell in &self.dynamic_cells {
                Self::store_polarization(cell, &mut self.polarization);
            }
            self.step_gamma = gamma;
            self.time += h;
        }
    }

    /// Advances one cell by one time step and books its energy flows;
    /// returns whether the integration diverged.
    fn step_cell(
        cell: &mut DynamicCell,
        polarization: &[f64],
        gamma: &[f64; 4],
        step_gamma: &[f64; 4],
        new_cycle: &[bool; 4],
        time: f64,
        parameters: &StepParameters,
    ) -> bool {
        let StepParameters {
            latch_gamma,
            h,
            tau,
            temperature,
            runge_kutta,
            energy_at_end,
        } = *parameters;
        let mut fields_buffer = [0.0; 2];
        let cell_fields = &mut fields_buffer[..cell.components];
        Self::kink_fields_into(cell, polarization, cell_fields);
        let cell_fields: &[f64] = cell_fields;
        {
            {
                let previous_gamma = step_gamma[cell.clock_zone];
                let gamma = gamma[cell.clock_zone];
                // Hold-phase latching: no tunnelling, no change of state.
                let latched = latch_gamma.is_some_and(|g| gamma <= g && previous_gamma <= g);

                // Energy that leaves the cell in this time step, from the
                // state at its start: the change of the Hamiltonian (clock
                // and neighbours) and the relaxation towards the thermal
                // equilibrium (bath). With explicit Euler integration the
                // three flows add up exactly to the decrease of the cell's
                // energy <H>, since the coherent part conserves it.
                let mut flows: Flows = [0.0; 3];
                // The state is updated in place (a multi-state cell's
                // density matrix is large); `magnitude` detects divergence.
                let magnitude = match &mut cell.state {
                    CellState::TwoState(lambda) => {
                        let pek = cell_fields[0];
                        // <H> = -gamma lambda_x - pek / 2 lambda_z.
                        let lambda_ss = steady_state(pek, gamma, temperature);
                        let energy = -gamma * lambda[0] - 0.5 * pek * lambda[2];
                        let steady_energy = -gamma * lambda_ss[0] - 0.5 * pek * lambda_ss[2];
                        flows[0] = (energy - steady_energy) / tau * h;
                        flows[1] = lambda[0] * (gamma - previous_gamma);
                        flows[2] = 0.5 * lambda[2] * (pek - cell.previous_fields[0]);

                        let next = if latched {
                            flows[0] = 0.0;
                            *lambda
                        } else {
                            integrate_in(lambda, pek, gamma, &lambda_ss, tau, h, runge_kutta)
                        };
                        let norm =
                            (next[0] * next[0] + next[1] * next[1] + next[2] * next[2]).sqrt();
                        // The explicit integration lengthens the vector
                        // slightly in each step; keep it in the unit ball.
                        let next = if norm > 1.0 && norm.is_finite() {
                            [next[0] / norm, next[1] / norm, next[2] / norm]
                        } else {
                            next
                        };
                        if energy_at_end && !latched {
                            let energy = -gamma * next[0] - 0.5 * pek * next[2];
                            flows[0] = (energy - steady_energy) / tau * h;
                            flows[1] = next[0] * (gamma - previous_gamma);
                        }
                        *lambda = next;
                        norm
                    }
                    CellState::MultiState(rho) => {
                        let n = rho.n;
                        let hamilton = hamiltonian(n, cell_fields, gamma);
                        let rho_ss = thermal_density(n, &hamilton, temperature);
                        // <H> = Tr(H rho) (H is real and symmetric).
                        let mut energy = 0.0;
                        let mut steady_energy = 0.0;
                        let mut coherence = 0.0;
                        for a in 0..n {
                            for b in 0..n {
                                energy += hamilton[a][b] * rho.re[b][a];
                                steady_energy += hamilton[a][b] * rho_ss[b][a];
                                if a != b {
                                    coherence += rho.re[a][b];
                                }
                            }
                        }
                        flows[0] = (energy - steady_energy) / tau * h;
                        flows[1] = coherence * (gamma - previous_gamma);
                        for (k, field) in cell_fields.iter().enumerate() {
                            let p = rho.re[2 * k][2 * k] - rho.re[2 * k + 1][2 * k + 1];
                            flows[2] += 0.5 * p * (field - cell.previous_fields[k]);
                        }

                        let next = if latched {
                            flows[0] = 0.0;
                            rho.clone()
                        } else {
                            integrate_density_in(rho, &hamilton, &rho_ss, tau, h, runge_kutta)
                        };
                        if energy_at_end && !latched {
                            let mut energy = 0.0;
                            let mut coherence = 0.0;
                            for a in 0..n {
                                for b in 0..n {
                                    energy += hamilton[a][b] * next.re[b][a];
                                    if a != b {
                                        coherence += next.re[a][b];
                                    }
                                }
                            }
                            flows[0] = (energy - steady_energy) / tau * h;
                            flows[1] = coherence * (gamma - previous_gamma);
                        }
                        let trace: f64 = (0..next.n).map(|a| next.re[a][a]).sum();
                        let minimum = (0..next.n)
                            .map(|a| next.re[a][a])
                            .fold(f64::INFINITY, f64::min);
                        // A valid density matrix has trace 1 and no
                        // negative occupation.
                        let measure = if minimum < -0.25 {
                            f64::INFINITY
                        } else {
                            trace
                        };
                        *rho = next;
                        measure
                    }
                };

                let energy = &mut cell.energy;
                if new_cycle[cell.clock_zone] {
                    if let Some(start) = energy.cycle_start {
                        energy.cycles.push((start, time, energy.current));
                    }
                    for c in 0..3 {
                        energy.closed[c] += energy.current[c];
                    }
                    energy.cycle_start = Some(time);
                    energy.current = [0.0; 3];
                }
                for c in 0..3 {
                    energy.current[c] += flows[c];
                }

                cell.previous_fields[..cell_fields.len()].copy_from_slice(cell_fields);
                // A time step too large for the relaxation time makes the
                // explicit integration unstable.
                if !magnitude.is_finite() || magnitude > 1.5 {
                    cell.state = cell.state.steady(cell_fields, gamma, temperature);
                    return true;
                }
                false
            }
        }
    }
}

fn number_input(
    unique_id: &str,
    name: &str,
    description: &str,
    min: Option<f32>,
    max: Option<f32>,
    unit: Option<&str>,
    whole_num: bool,
    choices: Option<Vec<&str>>,
) -> OptionsEntry {
    OptionsEntry::Input {
        unique_id: unique_id.into(),
        name: name.into(),
        description: description.into(),
        descriptor: InputDescriptor::NumberInput {
            min,
            max,
            unit: unit.map(|u| u.into()),
            whole_num,
            choices: choices.map(|c| c.into_iter().map(|s| s.to_string()).collect()),
        },
    }
}

impl SimulationModelTrait for CoherenceVectorModel {
    fn get_name(&self) -> String {
        "Coherence vector".into()
    }

    fn get_unique_id(&self) -> String {
        "coherence_vector".into()
    }

    fn get_model_settings(&self) -> Box<dyn SimulationModelSettingsTrait> {
        Box::new(self.model_settings.clone())
    }

    fn get_clock_generator_settings(&self) -> Box<dyn ClockGeneratorSettingsTrait> {
        Box::new(self.clock_settings.clone())
    }

    fn get_model_options_list(&self) -> OptionsList {
        vec![
            number_input(
                "max_iterations",
                "Maximum iterations",
                "Maximum number of iterations of the initial steady-state solution",
                Some(1.0),
                None,
                None,
                true,
                None,
            ),
            number_input(
                "convergence_tolerance",
                "Convergence tolerance",
                "Convergence tolerance of the initial steady-state solution",
                Some(0.0),
                Some(1.0),
                None,
                false,
                None,
            ),
            number_input(
                "neighborhood_radius",
                "Radius of effect",
                "Radius of effect for neighbouring cells",
                Some(0.0),
                None,
                Some("nm"),
                false,
                None,
            ),
            number_input(
                "relative_permitivity",
                "Relative permitivity",
                "Relative permitivity of the medium",
                Some(0.0),
                None,
                None,
                false,
                None,
            ),
            number_input(
                "temperature",
                "Temperature",
                "Temperature of the thermal equilibrium the cells relax to",
                Some(0.0),
                None,
                Some("K"),
                false,
                None,
            ),
            number_input(
                "relaxation_time",
                "Relaxation time",
                "Time constant of the relaxation towards thermal equilibrium",
                Some(0.0),
                None,
                Some("fs"),
                false,
                None,
            ),
            number_input(
                "time_step",
                "Time step",
                "Integration time step; it must be well below the relaxation time",
                Some(0.0),
                None,
                Some("fs"),
                false,
                None,
            ),
            number_input(
                "integration_method",
                "Integration method",
                "Numerical integration of the coherence vector: 0 = explicit Euler (as in QCADesigner), 1 = fourth-order Runge-Kutta",
                Some(0.0),
                Some(1.0),
                None,
                true,
                Some(vec!["Euler", "Runge-Kutta (4th order)"]),
            ),
            number_input(
                "energy_evaluation",
                "Energy evaluation",
                "State from which the energy dissipation of a time step is computed: 0 = its start (the energy flows of every cell add up to the change of its energy), 1 = its end (as QCADesigner-E; underestimates the dissipation by about time step / relaxation time)",
                Some(0.0),
                Some(1.0),
                None,
                true,
                Some(vec!["Start of time step", "End of time step (QCADesigner-E)"]),
            ),
            OptionsEntry::Input {
                unique_id: "hold_latch".into(),
                name: "Hold-phase latching".into(),
                description: "Cells whose clock is at the hold amplitude cannot tunnel, so they neither relax nor change their state".into(),
                descriptor: InputDescriptor::BoolInput {},
            },
        ]
    }

    fn get_clock_generator_options_list(&self) -> OptionsList {
        vec![
            number_input(
                "num_cycles",
                "Number of cycles",
                "The number of repeating clock cycles to run",
                Some(1.0),
                None,
                None,
                true,
                None,
            ),
            number_input(
                "amplitude_min",
                "Minimum amplitude",
                "Tunnelling energy in the hold phase",
                None,
                None,
                Some("meV"),
                false,
                None,
            ),
            number_input(
                "amplitude_max",
                "Maximum amplitude",
                "Tunnelling energy in the relax phase",
                None,
                None,
                Some("meV"),
                false,
                None,
            ),
            number_input(
                "extra_periods",
                "Extra clock periods",
                "Extra full clock cycles to run after the input sweep, so that cells far down a clocked pipeline settle before the simulation ends (multiplied by the cell architecture's polarization count)",
                Some(0.0),
                None,
                None,
                true,
                None,
            ),
            number_input(
                "samples_per_input",
                "Samples per input",
                "Number of samples to be simulated for each input combination",
                Some(1.0),
                None,
                None,
                true,
                None,
            ),
            number_input(
                "waveform",
                "Clock waveform",
                "Shape of the clock signals: 0 = QCAForge (switch, hold, release and relax phases of a quarter period each), 1 = QCADesigner (a clipped cosine with twice the amplitude range), 2 = QCADesigner-E (Gaussian flanks of a quarter period)",
                Some(0.0),
                Some(2.0),
                None,
                true,
                Some(vec!["QCAForge", "QCADesigner", "QCADesigner-E"]),
            ),
            number_input(
                "clock_period",
                "Clock period",
                "Physical duration of one clock period",
                Some(0.0),
                None,
                Some("ps"),
                false,
                None,
            ),
        ]
    }

    fn serialize_model_settings(&self) -> Result<String, String> {
        serde_json::to_string(&self.model_settings).map_err(|e| e.to_string())
    }

    fn deserialize_model_settings(&mut self, settings_str: &String) -> Result<(), String> {
        self.model_settings = serde_json::from_str(settings_str).map_err(|e| e.to_string())?;
        Ok(())
    }

    fn serialize_clock_generator_settings(&self) -> Result<String, String> {
        serde_json::to_string(&self.clock_settings).map_err(|e| e.to_string())
    }

    fn deserialize_clock_generator_settings(
        &mut self,
        settings_str: &String,
    ) -> Result<(), String> {
        self.clock_settings = serde_json::from_str(settings_str).map_err(|e| e.to_string())?;
        Ok(())
    }

    fn initiate(
        &mut self,
        layers: Box<Vec<QCALayer>>,
        qca_architetures_map: HashMap<String, QCACellArchitecture>,
    ) {
        self.cell_offsets.clear();
        self.dynamic_cells.clear();
        self.static_cells.clear();
        self.polarization.clear();
        self.previous_gamma = None;
        self.step_gamma = [0.0; 4];
        self.time = 0.0;
        self.diverged = false;

        let permitivity = self.model_settings.relative_permitivity;
        let radius = self.model_settings.neighborhood_radius;

        // Every cell with its layer height and architecture.
        let mut cells = vec![];
        let mut input_count = 0;
        for (l, layer) in layers.iter().enumerate() {
            let architecture = &qca_architetures_map[&layer.cell_architecture_id];
            let components = architecture.dot_count as usize / 4;
            for (c, cell) in layer.cells.iter().enumerate() {
                let index = QCACellIndex::new(l, c);
                let offset = self.polarization.len();
                let polarization = dot_probability_distribution_to_polarization(
                    &cell.dot_probability_distribution,
                );
                match cell.typ {
                    CellType::Input | CellType::Fixed => {
                        self.polarization.extend(polarization);
                        let input = if cell.typ == CellType::Input {
                            input_count += 1;
                            Some(input_count - 1)
                        } else {
                            None
                        };
                        self.static_cells.push(StaticCell {
                            offset,
                            components,
                            input,
                        });
                    }
                    CellType::Normal | CellType::Output => {
                        self.polarization.extend(vec![0.0; components]);
                        self.dynamic_cells.push(DynamicCell {
                            index: index.clone(),
                            offset,
                            components,
                            clock_zone: (cell.clock_phase_shift.rem_euclid(360.0) / 90.0) as usize
                                % 4,
                            neighbours: vec![],
                            two_state_neighbours: vec![],
                            state: CellState::new(components),
                            energy: CellEnergy::default(),
                            previous_fields: [0.0; 2],
                        });
                    }
                }
                self.cell_offsets.insert(index, (offset, components));
                cells.push((cell, layer.z_position, architecture, offset, components));
            }
        }

        // Kink energies of every simulated cell to its neighbours.
        let mut d = 0;
        for (cell_i, z_i, arch_i, offset_i, components_i) in &cells {
            if !matches!(cell_i.typ, CellType::Normal | CellType::Output) {
                continue;
            }
            let mut neighbours = vec![];
            for (cell_j, z_j, arch_j, offset_j, components_j) in &cells {
                // Cells closer than the radius of effect (strictly, as in
                // QCADesigner: on a 20 nm grid the default radius of 80 nm
                // falls exactly on the fourth cell in line).
                if offset_i == offset_j
                    || BistableModel::cell_distance(cell_i, *z_i, cell_j, *z_j) >= radius - 1e-9
                {
                    continue;
                }
                let mut kink_energy = Vec::with_capacity(components_i * components_j);
                for k in 0..*components_i {
                    for l in 0..*components_j {
                        // The bistable model's kink energy is in meV, with the
                        // sign of QCAForge's (negative) clock energies.
                        let energy = BistableModel::determine_kink_energy(
                            (cell_i, *z_i),
                            arch_i,
                            k,
                            (cell_j, *z_j),
                            arch_j,
                            l,
                            permitivity,
                        );
                        kink_energy.push(-energy * MEV);
                    }
                }
                neighbours.push(Neighbour {
                    offset: *offset_j,
                    components: *components_j,
                    kink_energy,
                });
            }
            let cell = &mut self.dynamic_cells[d];
            cell.two_state_neighbours =
                if cell.components == 1 && neighbours.iter().all(|n| n.components == 1) {
                    neighbours
                        .iter()
                        .map(|n| (n.offset, n.kink_energy[0]))
                        .collect()
                } else {
                    vec![]
                };
            cell.neighbours = neighbours;
            d += 1;
        }
    }

    fn pre_calculate(&mut self, clock_states: &[f64; 4], input_states: &Vec<f64>) {
        for cell in &self.static_cells {
            if let Some(input) = cell.input {
                let start = input * cell.components;
                if let Some(values) = input_states.get(start..start + cell.components) {
                    self.polarization[cell.offset..cell.offset + cell.components]
                        .copy_from_slice(values);
                }
            }
        }
        // QCAForge's clock values are negative energies in meV.
        let gamma: [f64; 4] = std::array::from_fn(|z| -clock_states[z] * MEV);
        match self.previous_gamma {
            None => {
                self.solve_steady_state(&gamma);
                self.step_gamma = gamma;
                let polarization = &self.polarization;
                for cell in self.dynamic_cells.iter_mut() {
                    let mut fields = [0.0; 2];
                    Self::kink_fields_into(cell, polarization, &mut fields[..cell.components]);
                    cell.previous_fields = fields;
                }
            }
            Some(previous) => self.advance(&previous, &gamma),
        }
        self.previous_gamma = Some(gamma);
    }

    fn calculate(&mut self, _cell_index: QCACellIndex) -> bool {
        // All cells advance together in pre_calculate.
        true
    }

    fn get_states(&self, cell_index: &QCACellIndex) -> Vec<f64> {
        let (offset, components) = self.cell_offsets[cell_index];
        let mut polarization = self.polarization[offset..offset + components].to_vec();
        let sum: f64 = polarization.iter().map(|p| p.abs()).sum();
        if sum > 1.0 {
            polarization.iter_mut().for_each(|p| *p /= sum);
        }
        polarization_to_dot_probability_distribution(&polarization)
    }

    fn get_warnings(&self) -> Vec<String> {
        if self.diverged {
            vec!["The time integration diverged (the affected cells were reset to their equilibrium); decrease the time step or increase the relaxation time".to_string()]
        } else {
            vec![]
        }
    }

    fn get_energy_report(&self) -> Option<QCAEnergyReport> {
        if self.previous_gamma.is_none() {
            return None;
        }
        let flows = |f: &Flows| QCAEnergyFlows {
            bath: f[0] / MEV,
            clock: f[1] / MEV,
            neighbours: f[2] / MEV,
        };
        let cells = self
            .dynamic_cells
            .iter()
            .map(|cell| QCACellEnergy {
                index: cell.index.clone(),
                clock_zone: cell.clock_zone,
                total: flows(&cell.energy.total()),
                cycles: cell
                    .energy
                    .cycles
                    .iter()
                    .map(|(start, end, f)| QCAEnergyCycle {
                        start: start * 1e12,
                        end: end * 1e12,
                        flows: flows(f),
                    })
                    .collect(),
            })
            .collect();
        Some(QCAEnergyReport::new(
            self.get_unique_id(),
            self.clock_settings.clock_period,
            self.time * 1e12,
            cells,
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn steady_state_follows_the_kink_energy() {
        // No tunnelling: fully polarized along the field.
        let l = steady_state(1e-21, 0.0, 1.0);
        assert!((l[2] - 1.0).abs() < 1e-12);
        let l = steady_state(-1e-21, 0.0, 1.0);
        assert!((l[2] + 1.0).abs() < 1e-12);
        // Strong tunnelling depolarizes the cell.
        let l = steady_state(1e-23, 1e-20, 1.0);
        assert!(l[2].abs() < 1e-3);
        // Thermal equilibrium is shorter than the unit vector.
        let l = steady_state(1e-23, 0.0, 300.0);
        assert!(l[2] > 0.0 && l[2] < 0.01);
    }

    /// Density matrix of a two-state cell with coherence vector `lambda`.
    fn density_of(lambda: &[f64; 3]) -> DensityMatrix {
        let mut rho = DensityMatrix {
            n: 2,
            re: [[0.0; MAX_STATES]; MAX_STATES],
            im: [[0.0; MAX_STATES]; MAX_STATES],
        };
        rho.re[0][0] = (1.0 + lambda[2]) / 2.0;
        rho.re[1][1] = (1.0 - lambda[2]) / 2.0;
        rho.re[0][1] = lambda[0] / 2.0;
        rho.re[1][0] = lambda[0] / 2.0;
        rho.im[0][1] = -lambda[1] / 2.0;
        rho.im[1][0] = lambda[1] / 2.0;
        rho
    }

    #[test]
    fn density_matrix_equation_equals_coherence_vector_equation() {
        let (pek, gamma, tau, h) = (3e-22, 2e-22, 1e-15, 1e-16);
        for temperature in [0.0, 1.0, 5.0] {
            // Steady states agree.
            let lambda = steady_state(pek, gamma, temperature);
            let hm = hamiltonian(2, &[pek], gamma);
            let rho = thermal_density(2, &hm, temperature);
            let expected = density_of(&lambda);
            for a in 0..2 {
                for b in 0..2 {
                    assert!(
                        (rho[a][b] - expected.re[a][b]).abs() < 1e-9,
                        "T = {temperature}"
                    );
                }
            }
            // So do the trajectories, with precession (start off equilibrium).
            for runge_kutta in [false, true] {
                let mut lambda = [0.3, -0.2, -0.6];
                let mut rho = density_of(&lambda);
                for _ in 0..200 {
                    lambda = integrate(&lambda, pek, gamma, temperature, tau, h, runge_kutta);
                    rho = integrate_density(&rho, &[pek], gamma, temperature, tau, h, runge_kutta);
                }
                let expected = density_of(&lambda);
                for a in 0..2 {
                    for b in 0..2 {
                        assert!((rho.re[a][b] - expected.re[a][b]).abs() < 1e-9);
                        assert!((rho.im[a][b] - expected.im[a][b]).abs() < 1e-9);
                    }
                }
            }
        }
    }

    #[test]
    fn multi_state_cell_takes_the_state_of_the_strongest_field() {
        // Component 1 is driven twice as strongly as component 0.
        let state = CellState::new(2).steady(&[1e-22, -2e-22], 1e-25, 0.01);
        let mut p = [0.0; 2];
        state.polarization(&mut p);
        assert!(p[0].abs() < 1e-4 && (p[1] + 1.0).abs() < 1e-3, "{:?}", p);
        // Strong tunnelling depolarizes the cell.
        let state = CellState::new(2).steady(&[1e-22, -2e-22], 1e-19, 0.01);
        state.polarization(&mut p);
        assert!(p[0].abs() < 1e-2 && p[1].abs() < 1e-2, "{:?}", p);
    }

    #[test]
    fn relaxation_reaches_the_steady_state() {
        let (pek, gamma, tau) = (2e-22, 1e-22, 1e-15);
        for runge_kutta in [false, true] {
            let mut lambda = [0.0; 3];
            for _ in 0..1000 {
                lambda = integrate(&lambda, pek, gamma, 1.0, tau, 1e-16, runge_kutta);
            }
            let ss = steady_state(pek, gamma, 1.0);
            for c in 0..3 {
                assert!((lambda[c] - ss[c]).abs() < 1e-3, "{:?} vs {:?}", lambda, ss);
            }
        }
    }
}
