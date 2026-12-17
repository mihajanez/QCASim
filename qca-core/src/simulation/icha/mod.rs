use super::{CellType, QCACellArchitecture, QCACellIndex, QCALayer, SimulationModelTrait};
use crate::objects::cell::{
    dot_probability_distribution_to_polarization, polarization_to_dot_probability_distribution,
    QCACell,
};
use crate::simulation::model::{
    ClockGeneratorSettingsTrait, ClockWaveform, SimulationModelSettingsTrait, UpdateOrder,
};
use crate::simulation::settings::{InputDescriptor, OptionsEntry, OptionsList};
use nalgebra::{distance, DMatrix, DMatrixView, DVector, DVectorView, Point3};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use serde_inline_default::serde_inline_default;
use std::collections::HashMap;
use std::sync::Arc;

const E_CHARGE: f64 = 1.602_176_634e-19; // Coulombs [C]
const EPS_0: f64 = 8.854_187_8128e-12; // F/m [C^2 / N·m^2]
const EV_PER_J: f64 = 1.0 / 1.602_176_634e-19; // eV per Joule

fn calculate_vq(relative_permittivity: f64) -> f64 {
    let u_joule = E_CHARGE.powi(2) / (4.0 * std::f64::consts::PI * EPS_0 * relative_permittivity);
    let vq_m = u_joule * EV_PER_J; // Joule/m -> eV/m
    (vq_m * 1_000.0) / 1e-9 // eV/m -> meV/nm
}

#[derive(Debug, Clone)]
pub struct QCACellInternal {
    cell: Box<QCACell>,
    _z_position: f64,

    //Static hamilton matrix (1, 3, 4)
    static_hamilton_matrix: DMatrix<f64>,
    //Dynamic hamilton matrix (2)
    dynamic_hamilton_matrix: DMatrix<f64>,

    dot_charge_probability: DVector<f64>,

    basis_matrix: DMatrix<f64>,
}

impl QCACellInternal {
    pub fn new(
        cell: Box<QCACell>,
        layer: &QCALayer,
        cell_architecture: &QCACellArchitecture,
        relative_permittivity: f64,
    ) -> Self {
        let n: usize = cell_architecture.dot_count as usize;
        let tunneling_matrix = Self::generate_tunneling_matrix(&cell_architecture, 1.0);
        let basis_matrix = Self::generate_basis_matrix(n);
        let dot_potential: DVector<f64> = DVector::zeros(n);

        let vq = calculate_vq(relative_permittivity);
        let eq = vq / (cell_architecture.dot_diameter / 3.0);

        let static_hamilton_matrix = DMatrix::<f64>::from_iterator(
            n * n,
            n * n,
            (0..n * n)
                .map(|i| {
                    (0..n * n)
                        .map(|j| {
                            Self::hamilton_term_1(
                                n,
                                1.0,
                                dot_potential.as_view(),
                                basis_matrix.row(i).transpose().as_view(),
                                basis_matrix.row(j).transpose().as_view(),
                            ) + Self::hamilton_term_3(
                                n,
                                eq,
                                basis_matrix.row(i).transpose().as_view(),
                                basis_matrix.row(j).transpose().as_view(),
                            ) + Self::hamilton_term_4(
                                &cell,
                                &layer,
                                &cell_architecture,
                                vq,
                                basis_matrix.row(i).transpose().as_view(),
                                basis_matrix.row(j).transpose().as_view(),
                            )
                        })
                        .collect::<Vec<f64>>()
                })
                .flatten(),
        );

        let dynamic_hamilton_matrix = DMatrix::<f64>::from_iterator(
            n * n,
            n * n,
            (0..n * n)
                .map(|i| {
                    (0..n * n)
                        .map(|j| {
                            Self::hamilton_term_2(
                                n,
                                tunneling_matrix.as_view(),
                                basis_matrix.row(i).transpose().as_view(),
                                basis_matrix.row(j).transpose().as_view(),
                            )
                        })
                        .collect::<Vec<f64>>()
                })
                .flatten(),
        );

        QCACellInternal {
            cell: cell,
            _z_position: layer.z_position,
            static_hamilton_matrix: static_hamilton_matrix,
            dynamic_hamilton_matrix: dynamic_hamilton_matrix,
            dot_charge_probability: DVector::<f64>::from_vec(vec![2.0 / n as f64; n]),
            basis_matrix: basis_matrix,
        }
    }

    fn get_dot_position(
        dot_index: usize,
        cell: &Box<QCACell>,
        layer: &QCALayer,
        cell_architecture: &QCACellArchitecture,
    ) -> Point3<f64> {
        let x = cell_architecture.dot_positions[dot_index][0];
        let y = cell_architecture.dot_positions[dot_index][1];
        // The designer sets the rotation in degrees.
        let angle = cell.rotation.to_radians();

        Point3::new(
            cell.position[0] + x * angle.cos() - y * angle.sin(),
            cell.position[1] + y * angle.cos() + x * angle.sin(),
            layer.z_position,
        )
    }

    fn generate_tunneling_matrix(
        cell_architecture: &QCACellArchitecture,
        energy: f64,
    ) -> DMatrix<f64> {
        let mut tunneling_matrix = DMatrix::<f64>::zeros(
            cell_architecture.dot_count as usize,
            cell_architecture.dot_count as usize,
        );

        cell_architecture.dot_tunnels.iter().for_each(|(a, b)| {
            tunneling_matrix[(*a as usize, *b as usize)] = energy;
            tunneling_matrix[(*b as usize, *a as usize)] = energy;
        });

        tunneling_matrix
    }

    fn generate_basis_matrix(dot_count: usize) -> DMatrix<f64> {
        DMatrix::<f64>::from_iterator(
            dot_count * dot_count,
            dot_count * 2,
            (0..dot_count * 2)
                .map(|i| {
                    let mut column: Vec<f64>;
                    if i < dot_count {
                        column = vec![
                            vec![0.0; dot_count * (dot_count - i - 1)],
                            vec![1.0; dot_count],
                            vec![0.0; dot_count * i],
                        ]
                        .concat();
                    } else {
                        column = vec![0.0; dot_count * dot_count];
                        (0..dot_count).for_each(|j| {
                            column[dot_count * j + (2 * dot_count - i - 1)] = 1.0;
                        });
                    }
                    column
                })
                .flatten(),
        )
    }

    fn count_operator(
        dot_count: usize,
        dot_index: usize,
        spin: i32,
        basis_vector: DVectorView<f64>,
    ) -> f64 {
        let i: usize;
        if spin == 1 {
            i = dot_index;
        } else {
            i = dot_index + dot_count;
        }
        if basis_vector[i] == 1.0 {
            1.0
        } else {
            0.0
        }
    }

    fn capture_operator(dot_count: usize, dot_index: usize, basis_vector: DVectorView<f64>) -> f64 {
        if (basis_vector[dot_index] == 1.0) && (basis_vector[dot_index + dot_count] == 1.0) {
            1.0
        } else {
            0.0
        }
    }

    fn coulumb_operator(
        dot_count: usize,
        dot_i: usize,
        dot_j: usize,
        spin: i32,
        basis_vector: DVectorView<f64>,
    ) -> f64 {
        if dot_i == dot_j {
            panic!("Dot indicies cannot be equal!")
        }

        let n_spin;
        if spin == 1 {
            n_spin = 0
        } else {
            n_spin = 1
        };

        Self::count_operator(dot_count, dot_i, spin, basis_vector)
            * Self::count_operator(dot_count, dot_j, n_spin, basis_vector)
    }

    fn tunneling_operator(
        dot_count: usize,
        dot_i: usize,
        dot_j: usize,
        spin: i32,
        basis_vector: DVectorView<f64>,
    ) -> DVector<f64> {
        let mut tunneling_vector: DVector<f64> = basis_vector.clone_owned();

        if spin == 1 {
            tunneling_vector.swap((dot_i, 0), (dot_j, 0));
        } else {
            tunneling_vector.swap((dot_i + dot_count, 0), (dot_j + dot_count, 0));
        }

        if tunneling_vector == basis_vector {
            tunneling_vector = DVector::<f64>::zeros(dot_count * dot_count);
        }

        tunneling_vector
    }

    fn hamilton_term_1(
        dot_count: usize,
        e0: f64,
        dot_potential: DVectorView<f64>,
        basis_vector_i: DVectorView<f64>,
        basis_vector_j: DVectorView<f64>,
    ) -> f64 {
        (0..dot_count)
            .map(|i| {
                (0..=1)
                    .map(|spin| {
                        if basis_vector_i == basis_vector_j {
                            Self::count_operator(dot_count, i, spin, basis_vector_j)
                                * (e0 + dot_potential[i])
                        } else {
                            0.0
                        }
                    })
                    .sum::<f64>()
            })
            .sum()
    }

    fn hamilton_term_2(
        dot_count: usize,
        tunneling_matrix: DMatrixView<f64>,
        basis_vector_i: DVectorView<f64>,
        basis_vector_j: DVectorView<f64>,
    ) -> f64 {
        (0..dot_count)
            .map(|i| {
                (0..i)
                    .map(|j| {
                        if tunneling_matrix[(i, j)] != 0.0 {
                            (0..=1)
                                .map(|spin| {
                                    if Self::tunneling_operator(
                                        dot_count,
                                        i,
                                        j,
                                        spin,
                                        basis_vector_j,
                                    ) == basis_vector_i
                                    {
                                        tunneling_matrix[(i, j)]
                                    } else {
                                        0.0
                                    }
                                })
                                .sum()
                        } else {
                            0.0
                        }
                    })
                    .sum::<f64>()
            })
            .sum()
    }

    fn hamilton_term_3(
        dot_count: usize,
        eq: f64,
        basis_vector_i: DVectorView<f64>,
        basis_vector_j: DVectorView<f64>,
    ) -> f64 {
        (0..dot_count)
            .map(|i| {
                if basis_vector_i == basis_vector_j {
                    Self::capture_operator(dot_count, i, basis_vector_j) * eq
                } else {
                    0.0
                }
            })
            .sum()
    }

    fn hamilton_term_4(
        cell: &Box<QCACell>,
        layer: &QCALayer,
        cell_architecture: &QCACellArchitecture,
        vq: f64,
        basis_vector_i: DVectorView<f64>,
        basis_vector_j: DVectorView<f64>,
    ) -> f64 {
        (0..cell_architecture.dot_count as usize)
            .map(|i| {
                (0..i)
                    .map(|j| {
                        (0..=1)
                            .map(|spin| {
                                if basis_vector_i == basis_vector_j {
                                    Self::coulumb_operator(
                                        cell_architecture.dot_count as usize,
                                        i,
                                        j,
                                        spin,
                                        basis_vector_j,
                                    ) * (vq
                                        / distance(
                                            &Self::get_dot_position(
                                                i,
                                                cell,
                                                layer,
                                                cell_architecture,
                                            ),
                                            &Self::get_dot_position(
                                                j,
                                                cell,
                                                layer,
                                                cell_architecture,
                                            ),
                                        ))
                                } else {
                                    0.0
                                }
                            })
                            .sum::<f64>()
                    })
                    .sum::<f64>()
            })
            .sum()
    }
}

#[serde_inline_default]
#[derive(Serialize, Deserialize, Clone)]
pub struct ICHAModelSettings {
    #[serde_inline_default(1_000)]
    max_iterations: usize,

    #[serde_inline_default(1e-6)]
    convergence_tolerance: f64,

    #[serde_inline_default(12.9)]
    relative_permitivity: f64,

    /// Settings of the Schur decomposition used before 1.4.0 (kept so that
    /// older designs still read; the ground state is now computed directly).
    #[serde_inline_default(1_000)]
    #[allow(dead_code)]
    schur_max_iterations: usize,

    #[serde_inline_default(1e-6)]
    #[allow(dead_code)]
    schur_convergence_tolerance: f64,

    /// 0 = sequential (in place, storage order), 1 = reverse, 2 = random,
    /// 3 = simultaneous (Jacobi with mixing); see `UpdateOrder`.
    #[serde_inline_default(0)]
    update_order: usize,

    /// Seed of the random update order.
    #[serde_inline_default(0)]
    update_seed: usize,

    /// Weight of the new state in the simultaneous update (0 < w <= 1).
    #[serde_inline_default(0.5)]
    update_mixing: f64,

    /// Hold-phase latching. A cell whose tunnelling energy is at or below
    /// this value [meV] keeps its dot occupancies: without tunnelling the
    /// occupancies commute with the Hamiltonian and cannot change, so the
    /// cell keeps the state it switched into, whatever its neighbours do
    /// while it is held. A negative value (the default) disables latching,
    /// and every cell then takes the ground state of its current
    /// Hamiltonian at every sample, as in QCASim 1.4.1 and earlier.
    #[serde_inline_default(-1.0)]
    hold_latch_energy: f64,

    /// Quasi-static sub-steps per sample (see
    /// `SimulationModelSettingsTrait::get_time_substeps`); 1 = none.
    #[serde_inline_default(1)]
    time_substeps: usize,
}

#[serde_inline_default]
#[derive(Serialize, Deserialize, Clone)]
pub struct ICHAClockGeneratorSettings {
    #[serde_inline_default(1)]
    num_cycles: usize,

    #[serde_inline_default(0.0000237177)]
    amplitude_min: f64,

    #[serde_inline_default(2.0)]
    amplitude_max: f64,

    #[serde_inline_default(0)]
    extra_periods: usize,

    #[serde_inline_default(20)]
    samples_per_input: usize,

    // 0 = QCAForge's clock, 1 = QCADesigner's (see ClockWaveform).
    #[serde_inline_default(0)]
    waveform: usize,
}

/// A cell as the ICHA model simulates it.
struct ICHACell {
    /// Normal and output cells are simulated; input and fixed cells are not.
    simulated: bool,
    /// Index of the input, for input cells.
    input: Option<usize>,
    /// Number of dots.
    dots: usize,
    /// Offset of the cell's dot occupancies in the occupancy arrays.
    offset: usize,
    clock_index: usize,
    /// Positions of the cell's dots.
    dot_positions: Vec<Point3<f64>>,
    /// Diagonal of the Hamiltonian terms 1, 3 and 4 without the dot
    /// potentials (shared by all cells with equal terms).
    static_diagonal: Arc<Vec<f64>>,
    /// Off-diagonal elements (i, j, static value, tunnelling value per unit
    /// tunnelling energy) with i < j (shared likewise).
    off_diagonal: Arc<Vec<(usize, usize, f64, f64)>>,
    /// Dot of the spin-up and of the spin-down electron in every basis state.
    basis_up: Arc<Vec<usize>>,
    basis_down: Arc<Vec<usize>>,
    /// Position of the cell's first dot in `ICHAModel::source_dots`.
    first_source: usize,
    /// Coulomb coupling vq / distance between every source dot k and the
    /// cell's dot i, at `k * dots + i` (simulated cells of designs small
    /// enough to store it; otherwise computed in every update).
    coupling: Vec<f64>,
}

/// A dot whose charge acts on the other cells.
struct SourceDot {
    cell: usize,
    /// Position of the dot's occupancy in the occupancy arrays.
    charge: usize,
    /// Background charge of its cell's dots.
    background: f64,
}

/// Largest number of stored couplings (8 bytes each).
const MAX_STORED_COUPLINGS: usize = 50_000_000;

pub struct ICHAModel {
    clock_states: [f64; 4],
    /// Clock states of the previous sample (hold-phase latching).
    previous_clock_states: [f64; 4],
    model_settings: ICHAModelSettings,
    clock_generator_settings: ICHAClockGeneratorSettings,
    /// Cell of every design cell, by layer and cell index.
    cell_index: Vec<Vec<usize>>,
    cells: Vec<ICHACell>,
    /// Order in which the other cells' potentials are summed: input and
    /// fixed cells first, then the simulated cells, each in layer and cell
    /// order.
    potential_order: Vec<usize>,
    /// The dots of all cells in `potential_order`.
    source_dots: Vec<SourceDot>,
    input_cells: Vec<usize>,
    /// Dot occupancies of all cells.
    charges: Vec<f64>,
    /// Dot occupancies at the start of the current iteration (read by the
    /// simultaneous update order).
    previous_charges: Vec<f64>,
}

/// Lowest eigenvalue of the symmetric tridiagonal matrix with diagonal `d`
/// and off-diagonal `e`, and a normalized eigenvector of it: bisection with
/// Sturm sequences for the eigenvalue, inverse iteration for the vector.
fn tridiagonal_lowest(d: &[f64], e: &[f64]) -> (f64, Vec<f64>) {
    let dim = d.len();
    if dim == 1 {
        return (d[0], vec![1.0]);
    }
    // Gershgorin interval of the eigenvalues.
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for i in 0..dim {
        let r =
            if i > 0 { e[i - 1].abs() } else { 0.0 } + if i + 1 < dim { e[i].abs() } else { 0.0 };
        lo = lo.min(d[i] - r);
        hi = hi.max(d[i] + r);
    }
    let scale = lo.abs().max(hi.abs()).max(f64::MIN_POSITIVE);
    let tiny = f64::EPSILON * scale;

    // Number of eigenvalues below x (Sturm sequence).
    let count_below = |x: f64| {
        let mut count = 0;
        let mut p = d[0] - x;
        if p < 0.0 {
            count += 1;
        }
        for i in 1..dim {
            let previous = if p == 0.0 { tiny } else { p };
            p = d[i] - x - e[i - 1] * e[i - 1] / previous;
            if p < 0.0 {
                count += 1;
            }
        }
        count
    };
    // Bisection to 1e-10 of the spectral range (the eigenvalue is then
    // refined by the Rayleigh quotient of the eigenvector).
    let (mut a, mut b) = (lo - tiny, hi + tiny);
    let tolerance = 1e-10 * scale;
    for _ in 0..200 {
        let m = 0.5 * (a + b);
        if m <= a || m >= b || b - a <= tolerance {
            break;
        }
        if count_below(m) == 0 {
            a = m;
        } else {
            b = m;
        }
    }
    let lambda = 0.5 * (a + b);

    // LU factorization of T - lambda I with partial pivoting (as LAPACK's
    // dgttrf); zero pivots are replaced by a tiny value.
    let mut dl = e.to_vec();
    let mut du = e.to_vec();
    let mut dd: Vec<f64> = d.iter().map(|v| v - lambda).collect();
    let mut du2 = vec![0.0; dim.saturating_sub(2)];
    let mut swapped = vec![false; dim - 1];
    for i in 0..dim - 1 {
        if dd[i].abs() >= dl[i].abs() {
            if dd[i] == 0.0 {
                dd[i] = tiny;
            }
            let fact = dl[i] / dd[i];
            dl[i] = fact;
            dd[i + 1] -= fact * du[i];
        } else {
            let fact = dd[i] / dl[i];
            dd[i] = dl[i];
            dl[i] = fact;
            let temp = du[i];
            du[i] = dd[i + 1];
            dd[i + 1] = temp - fact * dd[i + 1];
            if i + 2 < dim {
                du2[i] = du[i + 1];
                du[i + 1] = -fact * du[i + 1];
            }
            swapped[i] = true;
        }
    }
    if dd[dim - 1] == 0.0 {
        dd[dim - 1] = tiny;
    }
    let solve = |x: &mut Vec<f64>| {
        for i in 0..dim - 1 {
            if swapped[i] {
                let temp = x[i];
                x[i] = x[i + 1];
                x[i + 1] = temp - dl[i] * x[i];
            } else {
                x[i + 1] -= dl[i] * x[i];
            }
        }
        x[dim - 1] /= dd[dim - 1];
        x[dim - 2] = (x[dim - 2] - du[dim - 2] * x[dim - 1]) / dd[dim - 2];
        for i in (0..dim.saturating_sub(2)).rev() {
            x[i] = (x[i] - du[i] * x[i + 1] - du2[i] * x[i + 2]) / dd[i];
        }
    };
    // Inverse iteration from a fixed start vector without special structure.
    let mut y: Vec<f64> = (0..dim).map(start_component).collect();
    for _ in 0..3 {
        solve(&mut y);
        let norm = y.iter().map(|v| v * v).sum::<f64>().sqrt();
        if !(norm > 0.0) || !norm.is_finite() {
            break;
        }
        y.iter_mut().for_each(|v| *v /= norm);
    }
    // Rayleigh quotient y^T T y.
    let mut rayleigh = 0.0;
    for i in 0..dim {
        let mut ty = d[i] * y[i];
        if i > 0 {
            ty += e[i - 1] * y[i - 1];
        }
        if i + 1 < dim {
            ty += e[i] * y[i + 1];
        }
        rayleigh += y[i] * ty;
    }
    (rayleigh, y)
}

/// Component i of a fixed start vector without special structure (so that
/// it overlaps every eigenvector), which keeps the results deterministic.
fn start_component(i: usize) -> f64 {
    1.0 + ((i.wrapping_mul(2_654_435_761) % 1000) as f64 / 2000.0 - 0.25)
}

/// Lowest eigenvalue and a normalized eigenvector of the real symmetric
/// matrix with diagonal `diagonal` and the off-diagonal elements
/// `off_diagonal` (i, j, value) with i < j: the Lanczos method with full
/// reorthogonalization, stopped as soon as the residual of the lowest Ritz
/// pair is at the level of rounding errors. ICHA Hamiltonians are sparse
/// (tunnelling couples few basis states), so that only the ground state
/// costs a fraction of a full eigendecomposition.
fn lowest_eigenpair(diagonal: &[f64], off_diagonal: &[(usize, usize, f64)]) -> (f64, Vec<f64>) {
    let dim = diagonal.len();
    let mut scale: f64 = diagonal.iter().fold(0.0, |m, v| m.max(v.abs()));
    let mut row_sums = vec![0.0; dim];
    for &(i, j, v) in off_diagonal {
        row_sums[i] += v.abs();
        row_sums[j] += v.abs();
    }
    for i in 0..dim {
        scale = scale.max(diagonal[i].abs() + row_sums[i]);
    }
    let scale = scale.max(f64::MIN_POSITIVE);
    let multiply = |x: &[f64], y: &mut [f64]| {
        for i in 0..dim {
            y[i] = diagonal[i] * x[i];
        }
        for &(i, j, v) in off_diagonal {
            y[i] += v * x[j];
            y[j] += v * x[i];
        }
    };

    // Lanczos vectors, one after the other.
    let mut basis: Vec<f64> = Vec::with_capacity(dim * dim);
    basis.extend((0..dim).map(start_component));
    let norm = basis.iter().map(|x| x * x).sum::<f64>().sqrt();
    basis.iter_mut().for_each(|x| *x /= norm);
    let mut alpha: Vec<f64> = Vec::with_capacity(dim);
    let mut beta: Vec<f64> = Vec::with_capacity(dim);
    let mut w = vec![0.0; dim];
    loop {
        let k = alpha.len();
        multiply(&basis[k * dim..(k + 1) * dim], &mut w);
        let a: f64 = basis[k * dim..].iter().zip(&w).map(|(x, y)| x * y).sum();
        alpha.push(a);
        // Full reorthogonalization against all Lanczos vectors (twice).
        for _ in 0..2 {
            for q in basis.chunks_exact(dim) {
                let c: f64 = q.iter().zip(&w).map(|(x, y)| x * y).sum();
                w.iter_mut().zip(q).for_each(|(y, x)| *y -= c * x);
            }
        }
        let b = w.iter().map(|x| x * x).sum::<f64>().sqrt();
        let steps = k + 1;
        // The convergence of the lowest Ritz pair is checked after 16, 24,
        // 32, 48, ... steps (each check solves the tridiagonal problem).
        let check = steps == dim
            || b <= 1e-14 * scale
            || (steps >= 16
                && (steps.is_power_of_two() || steps % 3 == 0 && (steps / 3).is_power_of_two()));
        if check {
            let (theta, s) = tridiagonal_lowest(&alpha, &beta);
            let residual = b * s[k].abs();
            if steps == dim || b <= 1e-14 * scale || residual <= 1e-13 * scale {
                let mut x = vec![0.0; dim];
                for (q, c) in basis.chunks_exact(dim).zip(&s) {
                    x.iter_mut().zip(q).for_each(|(y, v)| *y += c * v);
                }
                let norm = x.iter().map(|v| v * v).sum::<f64>().sqrt();
                x.iter_mut().for_each(|v| *v /= norm);
                return (theta, x);
            }
        }
        beta.push(b);
        basis.extend(w.iter().map(|x| x / b));
    }
}

/// Shares equal matrices between cells (most cells of a design have equal
/// Hamiltonian terms), so that large designs need little memory.
#[derive(Default)]
struct MatrixPool {
    diagonals: HashMap<Vec<u64>, Arc<Vec<f64>>>,
    off_diagonals: HashMap<Vec<u64>, Arc<Vec<(usize, usize, f64, f64)>>>,
}

impl MatrixPool {
    fn share_diagonal(&mut self, matrix: &DMatrix<f64>) -> Arc<Vec<f64>> {
        let diagonal: Vec<f64> = matrix.diagonal().iter().copied().collect();
        let key = diagonal.iter().map(|v| v.to_bits()).collect();
        self.diagonals
            .entry(key)
            .or_insert_with(|| Arc::new(diagonal))
            .clone()
    }

    fn share_off_diagonal(
        &mut self,
        static_matrix: &DMatrix<f64>,
        dynamic_matrix: &DMatrix<f64>,
    ) -> Arc<Vec<(usize, usize, f64, f64)>> {
        let dim = static_matrix.nrows();
        let mut elements = vec![];
        for j in 0..dim {
            for i in 0..j {
                let (s, t) = (static_matrix[(i, j)], dynamic_matrix[(i, j)]);
                if s != 0.0 || t != 0.0 {
                    elements.push((i, j, s, t));
                }
            }
        }
        let key = elements
            .iter()
            .flat_map(|&(i, j, s, t)| [i as u64, j as u64, s.to_bits(), t.to_bits()])
            .collect();
        self.off_diagonals
            .entry(key)
            .or_insert_with(|| Arc::new(elements))
            .clone()
    }
}

impl ICHAModelSettings {
    pub fn new() -> Self {
        serde_json::from_str::<ICHAModelSettings>("{}".into()).unwrap()
    }
}

impl ICHAClockGeneratorSettings {
    pub fn new() -> Self {
        serde_json::from_str::<ICHAClockGeneratorSettings>("{}".into()).unwrap()
    }
}

impl SimulationModelSettingsTrait for ICHAModelSettings {
    fn get_max_iterations(&self) -> usize {
        self.max_iterations
    }
    fn get_convergence_tolerance(&self) -> f64 {
        self.convergence_tolerance
    }
    fn get_update_order(&self) -> UpdateOrder {
        UpdateOrder::from_index(self.update_order)
    }
    fn get_update_seed(&self) -> u64 {
        self.update_seed as u64
    }
    fn get_time_substeps(&self) -> usize {
        self.time_substeps.max(1)
    }
}

impl ClockGeneratorSettingsTrait for ICHAClockGeneratorSettings {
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

impl ICHAModel {
    pub fn new() -> Self {
        ICHAModel {
            clock_states: [0.0, 0.0, 0.0, 0.0],
            previous_clock_states: [f64::NEG_INFINITY; 4],
            model_settings: ICHAModelSettings::new(),
            clock_generator_settings: ICHAClockGeneratorSettings::new(),
            cell_index: vec![],
            cells: vec![],
            potential_order: vec![],
            source_dots: vec![],
            input_cells: vec![],
            charges: vec![],
            previous_charges: vec![],
        }
    }
}

impl SimulationModelTrait for ICHAModel {
    fn get_name(&self) -> String {
        "Intercellular Hartree Approximation".into()
    }

    fn get_unique_id(&self) -> String {
        "icha_model".into()
    }

    fn get_model_settings(&self) -> Box<dyn SimulationModelSettingsTrait> {
        Box::new(self.model_settings.clone()) as Box<dyn SimulationModelSettingsTrait>
    }

    fn get_clock_generator_settings(&self) -> Box<dyn ClockGeneratorSettingsTrait> {
        Box::new(self.clock_generator_settings.clone()) as Box<dyn ClockGeneratorSettingsTrait>
    }

    fn get_model_options_list(&self) -> OptionsList {
        vec![
            OptionsEntry::Input {
                unique_id: "max_iterations".into(),
                name: "Max Iterations".into(),
                description: "Maximum number of iterations for the simulation".into(),
                descriptor: InputDescriptor::NumberInput {
                    min: Some(1.0),
                    max: None,
                    unit: None,
                    whole_num: true,
                    choices: None,
                },
            },
            OptionsEntry::Input {
                unique_id: "convergence_tolerance".into(),
                name: "Convergence Tolerance".into(),
                description: "Tolerance value for convergence check".into(),
                descriptor: InputDescriptor::NumberInput {
                    min: Some(0.0),
                    max: None,
                    unit: None,
                    whole_num: false,
                    choices: None,
                },
            },
            OptionsEntry::Input {
                unique_id: "relative_permitivity".into(),
                name: "Relative Permittivity".into(),
                description: "Relative permittivity value for electric field calculations".into(),
                descriptor: InputDescriptor::NumberInput {
                    min: Some(0.0),
                    max: None,
                    unit: None,
                    whole_num: false,
                    choices: None,
                },
            },
            OptionsEntry::Input {
                unique_id: "update_order".into(),
                name: "Cell update order".into(),
                description: "Order of the cell updates within an iteration: 0 = sequential in place (layout order), 1 = reverse, 2 = random (seeded), 3 = simultaneous (Jacobi with mixing)".into(),
                descriptor: InputDescriptor::NumberInput {
                    min: Some(0.0),
                    max: Some(3.0),
                    unit: None,
                    whole_num: true,
                    choices: Some(vec![
                        "Sequential (layout order)".into(),
                        "Reverse".into(),
                        "Random (seeded)".into(),
                        "Simultaneous (with mixing)".into(),
                    ]),
                },
            },
            OptionsEntry::Input {
                unique_id: "update_seed".into(),
                name: "Random order seed".into(),
                description: "Seed of the random update order (order 2)".into(),
                descriptor: InputDescriptor::NumberInput {
                    min: Some(0.0),
                    max: None,
                    unit: None,
                    whole_num: true,
                    choices: None,
                },
            },
            OptionsEntry::Input {
                unique_id: "hold_latch_energy".into(),
                name: "Hold latch energy".into(),
                description: "Cells whose tunnelling energy is at or below this value (meV) keep their state (hold-phase latching); a negative value disables latching".into(),
                descriptor: InputDescriptor::NumberInput {
                    min: None,
                    max: None,
                    unit: Some("meV".into()),
                    whole_num: false,
                    choices: None,
                },
            },
            OptionsEntry::Input {
                unique_id: "time_substeps".into(),
                name: "Sub-steps per sample".into(),
                description: "Quasi-static sub-steps between samples: the clock moves in this many steps and the cells relax to self-consistency after each, so that the adiabatic switching is followed continuously and the result does not depend on the cell update order (1 = none)".into(),
                descriptor: InputDescriptor::NumberInput {
                    min: Some(1.0),
                    max: None,
                    unit: None,
                    whole_num: true,
                    choices: None,
                },
            },
            OptionsEntry::Input {
                unique_id: "update_mixing".into(),
                name: "Mixing weight".into(),
                description: "Weight of the new state in the simultaneous update (order 3)".into(),
                descriptor: InputDescriptor::NumberInput {
                    min: Some(0.001),
                    max: Some(1.0),
                    unit: None,
                    whole_num: false,
                    choices: None,
                },
            },
        ]
    }

    fn get_clock_generator_options_list(&self) -> OptionsList {
        vec![
            OptionsEntry::Input {
                unique_id: "num_cycles".into(),
                name: "Number of Cycles".into(),
                description: "Number of clock cycles for simulation".into(),
                descriptor: InputDescriptor::NumberInput {
                    min: Some(1.0),
                    max: None,
                    unit: None,
                    whole_num: true,
                    choices: None,
                },
            },
            OptionsEntry::Input {
                unique_id: "amplitude_min".into(),
                name: "Amplitude Minimum".into(),
                description: "Minimum amplitude for clock signals".into(),
                descriptor: InputDescriptor::NumberInput {
                    min: None,
                    max: None,
                    unit: None,
                    whole_num: false,
                    choices: None,
                },
            },
            OptionsEntry::Input {
                unique_id: "amplitude_max".into(),
                name: "Amplitude Maximum".into(),
                description: "Maximum amplitude for clock signals".into(),
                descriptor: InputDescriptor::NumberInput {
                    min: None,
                    max: None,
                    unit: None,
                    whole_num: false,
                    choices: None,
                },
            },
            OptionsEntry::Input {
                unique_id: "extra_periods".into(),
                name: "Extra clock periods".into(),
                description: "Extra full clock cycles (phases 0/90/180/270) to run after the input sweep, giving cells with a large clock-phase delay - e.g. far down a propagating wire - time to settle before the simulation ends. Actual extra cycles simulated = this value x the cell architecture's polarization count (1 for two-state cells, 2 for tri/quad-state cells).".into(),
                descriptor: InputDescriptor::NumberInput {
                    min: Some(0.0),
                    max: None,
                    unit: None,
                    whole_num: true,
                    choices: None,
                },
            },
            OptionsEntry::Input {
                unique_id: "samples_per_input".into(),
                name: "Samples Per Input".into(),
                description: "Number of samples to take per input value".into(),
                descriptor: InputDescriptor::NumberInput {
                    min: Some(1.0),
                    max: None,
                    unit: None,
                    whole_num: true,
                    choices: None,
                },
            },
            OptionsEntry::Input {
                unique_id: "waveform".to_string(),
                name: "Clock waveform".to_string(),
                description: "Shape of the clock signals: 0 = QCAForge (switch, hold, release and relax phases of a quarter period each), 1 = QCADesigner (a clipped cosine with twice the amplitude range, as in QCADesigner and QCADesigner-E)".to_string(),
                descriptor: InputDescriptor::NumberInput {
                    min: Some(0.0),
                    max: Some(1.0),
                    unit: None,
                    whole_num: true,
                    choices: Some(vec!["QCAForge".to_string(), "QCADesigner".to_string()]),
                },
            },
        ]
    }

    fn serialize_model_settings(&self) -> Result<String, String> {
        match serde_json::to_string(&self.model_settings) {
            Ok(res) => Ok(res),
            Err(err) => Err(err.to_string()),
        }
    }

    fn deserialize_model_settings(&mut self, settings_str: &String) -> Result<(), String> {
        match serde_json::from_str::<ICHAModelSettings>(settings_str) {
            Ok(res) => {
                self.model_settings = res;
                Ok(())
            }
            Err(err) => Err(err.to_string()),
        }
    }

    fn serialize_clock_generator_settings(&self) -> Result<String, String> {
        match serde_json::to_string(&self.clock_generator_settings) {
            Ok(res) => Ok(res),
            Err(err) => Err(err.to_string()),
        }
    }

    fn deserialize_clock_generator_settings(
        &mut self,
        settings_str: &String,
    ) -> Result<(), String> {
        match serde_json::from_str::<ICHAClockGeneratorSettings>(settings_str) {
            Ok(res) => {
                self.clock_generator_settings = res;
                Ok(())
            }
            Err(err) => Err(err.to_string()),
        }
    }

    fn initiate(
        &mut self,
        layers: Box<Vec<QCALayer>>,
        qca_architetures_map: HashMap<String, QCACellArchitecture>,
    ) {
        self.cell_index.clear();
        self.cells.clear();
        self.potential_order.clear();
        self.source_dots.clear();
        self.input_cells.clear();
        self.charges.clear();

        let mut pool = MatrixPool::default();
        // Basis of every architecture: the dot of the spin-up and of the
        // spin-down electron in each basis state.
        let mut bases: HashMap<String, (Arc<Vec<usize>>, Arc<Vec<usize>>)> = HashMap::new();
        let mut fixed = vec![];
        let mut simulated = vec![];
        let mut cell_input_cnt = 0;

        for layer in layers.iter() {
            let architecture = &qca_architetures_map[&layer.cell_architecture_id];
            let n = architecture.dot_count as usize;
            let mut layer_cells = Vec::with_capacity(layer.cells.len());
            for c in &layer.cells {
                let internal = QCACellInternal::new(
                    Box::new(c.clone()),
                    layer,
                    architecture,
                    self.model_settings.relative_permitivity,
                );
                let (basis_up, basis_down) = bases
                    .entry(layer.cell_architecture_id.clone())
                    .or_insert_with(|| {
                        let occupied = |row: usize, from: usize| {
                            (0..n)
                                .find(|&d| internal.basis_matrix[(row, from + d)] == 1.0)
                                .unwrap()
                        };
                        (
                            Arc::new((0..n * n).map(|j| occupied(j, 0)).collect()),
                            Arc::new((0..n * n).map(|j| occupied(j, n)).collect()),
                        )
                    })
                    .clone();

                let index = self.cells.len();
                let offset = self.charges.len();
                let input = if c.typ == CellType::Input {
                    cell_input_cnt += 1;
                    Some(cell_input_cnt - 1)
                } else {
                    None
                };
                match c.typ {
                    CellType::Fixed => self.charges.extend(&c.dot_probability_distribution),
                    _ => self
                        .charges
                        .extend(internal.dot_charge_probability.iter().copied()),
                }
                let is_simulated = matches!(c.typ, CellType::Normal | CellType::Output);
                self.cells.push(ICHACell {
                    simulated: is_simulated,
                    input,
                    dots: n,
                    offset,
                    clock_index: (c.clock_phase_shift.rem_euclid(360.0) / 90.0) as usize,
                    dot_positions: (0..n)
                        .map(|d| {
                            QCACellInternal::get_dot_position(
                                d,
                                &internal.cell,
                                layer,
                                architecture,
                            )
                        })
                        .collect(),
                    static_diagonal: pool.share_diagonal(&internal.static_hamilton_matrix),
                    off_diagonal: pool.share_off_diagonal(
                        &internal.static_hamilton_matrix,
                        &internal.dynamic_hamilton_matrix,
                    ),
                    basis_up,
                    basis_down,
                    first_source: 0,
                    coupling: vec![],
                });
                if input.is_some() {
                    self.input_cells.push(index);
                }
                if is_simulated {
                    simulated.push(index);
                } else {
                    fixed.push(index);
                }
                layer_cells.push(index);
            }
            self.cell_index.push(layer_cells);
        }
        self.potential_order = fixed.into_iter().chain(simulated.iter().copied()).collect();
        for &c in &self.potential_order {
            let cell = &mut self.cells[c];
            cell.first_source = self.source_dots.len();
            for d in 0..cell.dots {
                self.source_dots.push(SourceDot {
                    cell: c,
                    charge: cell.offset + d,
                    background: 2.0 / cell.dots as f64,
                });
            }
        }
        // The Coulomb couplings of every simulated cell to all dots, if they
        // fit in memory.
        let stored: usize = simulated
            .iter()
            .map(|&c| self.cells[c].dots * self.source_dots.len())
            .sum();
        if stored <= MAX_STORED_COUPLINGS {
            let vq = calculate_vq(self.model_settings.relative_permitivity);
            for &c in &simulated {
                let cell = &self.cells[c];
                let mut coupling = Vec::with_capacity(cell.dots * self.source_dots.len());
                for source in &self.source_dots {
                    let position = &self.cells[source.cell].dot_positions
                        [source.charge - self.cells[source.cell].offset];
                    for i in 0..cell.dots {
                        coupling.push(if source.cell == c {
                            0.0
                        } else {
                            vq / distance(&cell.dot_positions[i], position)
                        });
                    }
                }
                self.cells[c].coupling = coupling;
            }
        }
        self.previous_charges = self.charges.clone();
    }

    fn pre_calculate(&mut self, clock_states: &[f64; 4], input_states: &Vec<f64>) {
        // The clock of the previous sample (or sub-step); pre_calculate is
        // called in every iteration of a sample with the same clock.
        if *clock_states != self.clock_states {
            self.previous_clock_states = self.clock_states;
            self.clock_states = *clock_states;
        }
        for &c in &self.input_cells {
            let cell = &self.cells[c];
            let input_i = cell.input.unwrap();
            let cell_state_num = cell.dots / 4;
            let input = &input_states
                [(cell_state_num * input_i)..(cell_state_num * input_i + cell_state_num)];
            let input_distribution = polarization_to_dot_probability_distribution(input);
            self.charges[cell.offset..cell.offset + cell.dots].copy_from_slice(&input_distribution);
        }
        // The simultaneous update order reads the occupancies of the
        // previous iteration.
        if self.model_settings.get_update_order() == UpdateOrder::Simultaneous {
            self.previous_charges.copy_from_slice(&self.charges);
        }
    }

    fn calculate(&mut self, cell_ind: QCACellIndex) -> bool {
        let index = self.cell_index[cell_ind.layer][cell_ind.cell];
        if !self.cells[index].simulated {
            return true;
        }
        let simultaneous = self.model_settings.get_update_order() == UpdateOrder::Simultaneous;
        // Sequential orders see the states already updated in this iteration;
        // the simultaneous update sees only those of the previous iteration.
        let neighbour_charges = if simultaneous {
            &self.previous_charges
        } else {
            &self.charges
        };
        let new_charges = Self::ground_state(
            &self.cells,
            &self.source_dots,
            index,
            neighbour_charges,
            &self.charges,
            &self.clock_states,
            &self.previous_clock_states,
            &self.model_settings,
            &self.clock_generator_settings,
        );

        let cell = &self.cells[index];
        let old = &mut self.charges[cell.offset..cell.offset + cell.dots];
        let mut stable: bool = true;
        for i in 0..cell.dots {
            if (new_charges[i] - old[i]).abs() > self.model_settings.convergence_tolerance {
                stable = false;
            }
        }
        old.copy_from_slice(&new_charges);
        stable
    }

    fn calculate_all(&mut self, _cell_indices: &[QCACellIndex]) -> Option<bool> {
        if self.model_settings.get_update_order() != UpdateOrder::Simultaneous {
            return None;
        }
        // In the simultaneous order every cell is computed from the
        // occupancies of the previous iteration, so that the cells are
        // independent and are computed in parallel; the result does not
        // depend on the number of threads.
        let simulated: Vec<usize> = (0..self.cells.len())
            .filter(|&c| self.cells[c].simulated)
            .collect();
        let new_charges: Vec<Vec<f64>> = simulated
            .par_iter()
            .map(|&index| {
                Self::ground_state(
                    &self.cells,
                    &self.source_dots,
                    index,
                    &self.previous_charges,
                    &self.charges,
                    &self.clock_states,
                    &self.previous_clock_states,
                    &self.model_settings,
                    &self.clock_generator_settings,
                )
            })
            .collect();
        let mut stable = true;
        for (&index, new) in simulated.iter().zip(&new_charges) {
            let cell = &self.cells[index];
            let old = &mut self.charges[cell.offset..cell.offset + cell.dots];
            for i in 0..cell.dots {
                if (new[i] - old[i]).abs() > self.model_settings.convergence_tolerance {
                    stable = false;
                }
            }
            old.copy_from_slice(new);
        }
        Some(stable)
    }

    fn get_states(&self, cell_ind: &QCACellIndex) -> Vec<f64> {
        let cell = &self.cells[self.cell_index[cell_ind.layer][cell_ind.cell]];
        self.charges[cell.offset..cell.offset + cell.dots].to_vec()
    }

    fn get_state_energy_margin(&self, cell_ind: &QCACellIndex) -> Option<f64> {
        let index = self.cell_index[cell_ind.layer][cell_ind.cell];
        if !self.cells[index].simulated {
            return None;
        }
        self.state_energy_margin(index)
    }
}

impl ICHAModel {
    /// Potential of all other cells at the dots of cell `index`.
    fn dot_potential(
        cells: &[ICHACell],
        source_dots: &[SourceDot],
        index: usize,
        neighbour_charges: &[f64],
        model_settings: &ICHAModelSettings,
    ) -> Vec<f64> {
        let cell = &cells[index];
        let n = cell.dots;
        // Potential of the other cells at the cell's dots. Each neighbour's
        // dots are placed with its own layer (height) and dot layout, and
        // neutralized with its own background charge: designs may mix
        // layers and cell architectures (e.g. multilayer crossings, or
        // rotated cells imported from QCADesigner).
        let mut dot_potential = vec![0.0; n];
        let own = cell.first_source..cell.first_source + n;
        if !cell.coupling.is_empty() {
            for (k, source) in source_dots.iter().enumerate() {
                if own.contains(&k) {
                    continue;
                }
                let charge_j = neighbour_charges[source.charge] - source.background;
                let coupling = &cell.coupling[k * n..(k + 1) * n];
                for i in 0..n {
                    dot_potential[i] += charge_j * coupling[i];
                }
            }
        } else {
            let vq = calculate_vq(model_settings.relative_permitivity);
            for (k, source) in source_dots.iter().enumerate() {
                if own.contains(&k) {
                    continue;
                }
                let c = &cells[source.cell];
                let charge_j = neighbour_charges[source.charge] - source.background;
                let dot_pos_j = &c.dot_positions[source.charge - c.offset];
                for i in 0..n {
                    let distance = distance(&cell.dot_positions[i], dot_pos_j);
                    dot_potential[i] += (vq * charge_j) / distance;
                }
            }
        }
        dot_potential
    }

    /// Energy margin of the state of cell `index` (see
    /// `SimulationModelTrait::get_state_energy_margin`): the electrostatic
    /// energies of all two-electron configurations of the cell in the field
    /// of the other cells (the diagonal of its Hamiltonian, without
    /// tunnelling), grouped by logic state; the lowest energy of any other
    /// state minus the lowest energy of the cell's own state (the dominant
    /// component of its polarization). Negative when the cell holds a state
    /// that its neighbours do not favour (e.g. a latched cell).
    fn state_energy_margin(&self, index: usize) -> Option<f64> {
        let cell = &self.cells[index];
        let n = cell.dots;
        let potential = Self::dot_potential(
            &self.cells,
            &self.source_dots,
            index,
            &self.charges,
            &self.model_settings,
        );
        // Lowest energy of each logic state A, B, C, D.
        let mut lowest = [f64::INFINITY; 4];
        for j in 0..n * n {
            let (up, down) = (cell.basis_up[j], cell.basis_down[j]);
            let energy = cell.static_diagonal[j] + potential[up] + potential[down];
            let mut occupancy = vec![0.0; n];
            occupancy[up] += 1.0;
            occupancy[down] += 1.0;
            let polarization = dot_probability_distribution_to_polarization(&occupancy);
            let (p1, p2) = (polarization[0], polarization.get(1).copied().unwrap_or(0.0));
            let state = if p1.abs() < 1e-9 && p2.abs() < 1e-9 {
                continue;
            } else if p1.abs() >= p2.abs() {
                if p1 > 0.0 {
                    1
                } else {
                    0
                }
            } else if p2 > 0.0 {
                2
            } else {
                3
            };
            lowest[state] = lowest[state].min(energy);
        }
        // The cell's own state: the dominant component of its polarization.
        let own = dot_probability_distribution_to_polarization(
            &self.charges[cell.offset..cell.offset + n],
        );
        let (p1, p2) = (own[0], own.get(1).copied().unwrap_or(0.0));
        if p1.abs() < 1e-6 && p2.abs() < 1e-6 {
            return None;
        }
        let state = if p1.abs() >= p2.abs() {
            usize::from(p1 > 0.0)
        } else if p2 > 0.0 {
            2
        } else {
            3
        };
        let own_energy = lowest[state];
        let other = lowest
            .iter()
            .enumerate()
            .filter(|(s, e)| *s != state && e.is_finite())
            .map(|(_, e)| *e)
            .fold(f64::INFINITY, f64::min);
        (own_energy.is_finite() && other.is_finite()).then_some(other - own_energy)
    }

    /// New dot occupancies of the simulated cell `index`: the occupancies of
    /// the ground state of its Hamiltonian in the potential of all other
    /// cells (`neighbour_charges`), mixed with its current occupancies
    /// (`charges`) in the simultaneous update order.
    fn ground_state(
        cells: &[ICHACell],
        source_dots: &[SourceDot],
        index: usize,
        neighbour_charges: &[f64],
        charges: &[f64],
        clock_states: &[f64; 4],
        previous_clock_states: &[f64; 4],
        model_settings: &ICHAModelSettings,
        clock_settings: &ICHAClockGeneratorSettings,
    ) -> Vec<f64> {
        let cell = &cells[index];
        let n = cell.dots;
        let old_charge_probability = &charges[cell.offset..cell.offset + n];
        let clock_value = clock_states[cell.clock_index];

        let dot_potential =
            Self::dot_potential(cells, source_dots, index, neighbour_charges, model_settings);

        let mut charge_probability = old_charge_probability.to_vec();
        // Hold-phase latching: the clock value is the negated tunnelling
        // energy; at (or below) the latch energy the cell cannot tunnel and
        // keeps its occupancies. The first sample of the hold phase still
        // completes the switching (the ground state as the tunnelling energy
        // reaches the latch energy); the cell is frozen from the next sample
        // on, until its tunnelling energy rises again.
        let latch = model_settings.hold_latch_energy + 1e-12;
        if model_settings.hold_latch_energy >= 0.0
            && -clock_value <= latch
            && -previous_clock_states[cell.clock_index] <= latch
        {
            return charge_probability;
        }
        if (clock_value - clock_settings.amplitude_max).abs() >= 1e-3 {
            // H = static + clock * tunnelling, with the dot potentials on
            // the diagonal (each basis state holds one spin-up and one
            // spin-down electron).
            let diagonal: Vec<f64> = (0..n * n)
                .map(|i| {
                    let (up, down) = (cell.basis_up[i], cell.basis_down[i]);
                    let potential = if down <= up {
                        dot_potential[down] + dot_potential[up]
                    } else {
                        dot_potential[up] + dot_potential[down]
                    };
                    potential + cell.static_diagonal[i]
                })
                .collect();
            let off_diagonal: Vec<(usize, usize, f64)> = cell
                .off_diagonal
                .iter()
                .map(|&(i, j, s, t)| (i, j, s + t * clock_value))
                .collect();

            // The Hamiltonian is real and symmetric: its ground state is the
            // eigenvector of its lowest eigenvalue.
            let (_, ground) = lowest_eigenpair(&diagonal, &off_diagonal);
            if ground.iter().all(|v| v.is_finite()) {
                let psi: Vec<f64> = ground.iter().map(|v| v * v).collect();
                for (i, charge) in charge_probability.iter_mut().enumerate() {
                    let mut p = 0.0;
                    for j in 0..n * n {
                        if cell.basis_down[j] == i {
                            p += psi[j];
                        }
                        if cell.basis_up[j] == i {
                            p += psi[j];
                        }
                    }
                    *charge = p;
                }
            }
        }

        if model_settings.get_update_order() == UpdateOrder::Simultaneous {
            let w = model_settings.update_mixing.clamp(1e-3, 1.0);
            for (charge, old) in charge_probability.iter_mut().zip(old_charge_probability) {
                *charge = *charge * w + old * (1.0 - w);
            }
        }
        charge_probability
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use nalgebra::SymmetricEigen;

    /// Deterministic pseudo-random numbers in [-1, 1).
    fn random(state: &mut u64) -> f64 {
        *state ^= *state << 13;
        *state ^= *state >> 7;
        *state ^= *state << 17;
        (*state >> 11) as f64 / (1u64 << 52) as f64 - 1.0
    }

    fn check(h: DMatrix<f64>) {
        let reference = SymmetricEigen::new(h.clone());
        let (k, &lowest) = reference
            .eigenvalues
            .iter()
            .enumerate()
            .min_by(|a, b| a.1.partial_cmp(b.1).unwrap())
            .unwrap();
        let dim = h.nrows();
        let diagonal: Vec<f64> = h.diagonal().iter().copied().collect();
        let mut off_diagonal = vec![];
        for j in 0..dim {
            for i in 0..j {
                if h[(i, j)] != 0.0 {
                    off_diagonal.push((i, j, h[(i, j)]));
                }
            }
        }
        let (lambda, v) = lowest_eigenpair(&diagonal, &off_diagonal);
        let v = DVector::from_vec(v);
        let scale = h.amax();
        assert!(
            (lambda - lowest).abs() <= 1e-12 * scale,
            "{lambda} vs {lowest}"
        );
        assert!((v.norm() - 1.0).abs() < 1e-10);
        // The residual of the eigenvector.
        assert!((&h * &v - &v * lambda).amax() < 1e-9 * scale);
        // The same vector as the full decomposition, if the eigenvalue is
        // not degenerate.
        let gap = reference
            .eigenvalues
            .iter()
            .enumerate()
            .filter(|(i, _)| *i != k)
            .map(|(_, e)| e - lowest)
            .fold(f64::INFINITY, f64::min);
        if gap > 1e-6 * scale {
            let overlap = reference.eigenvectors.column(k).dot(&v).abs();
            assert!((overlap - 1.0).abs() < 1e-9, "overlap {overlap}");
        }
    }

    #[test]
    fn lowest_eigenpair_matches_full_decomposition() {
        let mut state = 0x2545_F491_4F6C_DD1D;
        for dim in [1, 2, 3, 16, 64] {
            for _ in 0..20 {
                let mut h = DMatrix::from_fn(dim, dim, |_, _| random(&mut state));
                h = &h + h.transpose();
                check(h);
            }
            // Diagonal plus sparse coupling, as the ICHA Hamiltonians.
            for _ in 0..20 {
                let mut h = DMatrix::from_fn(dim, dim, |i, j| {
                    if i == j {
                        100.0 * random(&mut state)
                    } else {
                        0.0
                    }
                });
                for i in 0..dim {
                    for j in 0..i {
                        if random(&mut state) > 0.8 {
                            let t = random(&mut state);
                            h[(i, j)] = t;
                            h[(j, i)] = t;
                        }
                    }
                }
                check(h);
            }
        }
        // Degenerate and decoupled cases.
        check(DMatrix::identity(16, 16));
        check(DMatrix::from_diagonal(&DVector::from_vec(vec![
            3.0, -1.0, 2.0, -1.0, 5.0,
        ])));
    }
}
