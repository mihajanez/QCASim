use super::{CellType, QCACellArchitecture, SimulationModelTrait};
use crate::objects::cell::{polarization_to_dot_probability_distribution, QCACell, QCACellIndex};
use crate::objects::layer::QCALayer;
use crate::simulation::model::{
    ClockGeneratorSettingsTrait, ClockWaveform, SimulationModelSettingsTrait, UpdateOrder,
};
use crate::simulation::settings::{InputDescriptor, OptionsEntry, OptionsList};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use serde_inline_default::serde_inline_default;
use std::collections::HashMap;

/// Largest number of polarization components of a cell (eight-dot cells).
const MAX_COMPONENTS: usize = 2;

/// Designs with at least this many cells compute the simultaneous update
/// order in parallel.
const PARALLEL_CELLS: usize = 1024;

struct BistableNeighbor {
    /// Offset of the neighbour's polarization components in the
    /// polarization arrays.
    polarization_offset: usize,
    /// Number of polarization components of the neighbour.
    components: usize,
    /// Coupling between this cell's polarization component k and the
    /// neighbour's component l, at `k * components + l`.
    kink_energy: Vec<f64>,
}

/// State and couplings of one cell. Every cell of the design has a slot;
/// the states of all slots are stored in flat arrays (`distribution`,
/// `polarization`), so that an update allocates nothing.
struct BistableSlot {
    /// Normal and output cells are simulated; input and fixed cells are not.
    simulated: bool,
    /// Index of the input, for input cells.
    input: Option<usize>,
    components: usize,
    /// Offset of the cell's polarization components in the polarization
    /// arrays (`components` values).
    polarization_offset: usize,
    /// Offset of the cell's dot occupancies in `distribution` (4 values per
    /// component).
    distribution_offset: usize,
    clock_index: usize,
    neighbours: Vec<BistableNeighbor>,
    /// The cell and all its neighbours have a single polarization component.
    two_state: bool,
    /// For two-state cells: the polarization offset and the kink energy of
    /// every neighbour, in the order of `neighbours`.
    two_state_terms: Vec<(usize, f64)>,
}

pub struct BistableModel {
    clock_states: [f64; 4],
    /// Clock states of the previous sample (hold-phase latching).
    previous_clock_states: [f64; 4],
    /// Slot of every cell, by layer and cell index.
    slot_index: Vec<Vec<usize>>,
    slots: Vec<BistableSlot>,
    /// Slots of the input cells.
    input_slots: Vec<usize>,
    /// Dot occupancies of every cell (the state the model iterates).
    distribution: Vec<f64>,
    /// Polarizations of every cell, derived from `distribution`.
    polarization: Vec<f64>,
    /// Polarizations at the start of the current iteration (read by the
    /// simultaneous update order).
    previous_polarization: Vec<f64>,
    model_settings: BistableModelSettings,
    clock_settings: BistableClockGeneratorSettings,
}

/// Polarization of a cell from its dot occupancies, as
/// `dot_probability_distribution_to_polarization` computes it, without
/// allocating.
fn distribution_to_polarization(arr: &[f64], out: &mut [f64]) {
    let sum = arr.iter().sum::<f64>();
    if (sum - 2.0).abs() > 1e-6 {
        panic!(
            "Dot probability distribution sum should always be 2.0 and not: {:?}",
            sum
        );
    }
    match arr.len() {
        4 => out[0] = ((arr[0] + arr[2]) - (arr[1] + arr[3])) / sum,
        8 => {
            out[0] = ((arr[1] + arr[5]) - (arr[3] + arr[7])) / sum;
            out[1] = ((arr[0] + arr[4]) - (arr[2] + arr[6])) / sum;
        }
        _ => panic!(
            "Unsupported dot probability distribution length: {}",
            arr.len()
        ),
    }
}

/// Dot occupancies of a cell from its polarization, as
/// `polarization_to_dot_probability_distribution` computes them, without
/// allocating.
fn polarization_to_distribution(polarization: &[f64], out: &mut [f64]) {
    let sum = polarization.iter().map(|x| x.abs()).sum::<f64>();
    if sum > 1.0 {
        panic!(
            "Polarization sum abs value cannot be larger than 1.0: {:?}",
            polarization
        );
    }
    match polarization.len() {
        1 => {
            let offset = (1.0 - sum) / 2.0;
            let p1 = 0.0f64.max(polarization[0]) + offset;
            let p_neg1 = 0.0f64.max(-polarization[0]) + offset;
            out.copy_from_slice(&[p1, p_neg1, p1, p_neg1]);
        }
        2 => {
            let offset = (1.0 - sum) / 4.0;
            let p1 = 0.0f64.max(polarization[0]) + offset;
            let p_neg1 = 0.0f64.max(-polarization[0]) + offset;
            let p2 = 0.0f64.max(polarization[1]) + offset;
            let p_neg2 = 0.0f64.max(-polarization[1]) + offset;
            out.copy_from_slice(&[p2, p1, p_neg2, p_neg1, p2, p1, p_neg2, p_neg1]);
        }
        _ => panic!("Unsupported polarization length: {}", polarization.len()),
    }
}

#[serde_inline_default]
#[derive(Serialize, Deserialize, Clone)]
pub struct BistableModelSettings {
    #[serde_inline_default(1000)]
    max_iterations: usize,

    #[serde_inline_default(1e-3)]
    convergence_tolerance: f64,

    // Covers axis-aligned *and* diagonal nearest neighbors on a 60nm grid
    // (diagonal spacing ~84.85nm) without reaching the next ring of cells
    // two hops away (120nm). A radius large enough to pull in those more
    // distant cells adds competing, weaker couplings that fight the direct
    // neighbor's signal and drag cells towards an ambiguous, unsaturated
    // state instead of cleanly latching to an input.
    #[serde_inline_default(90.0)]
    neighborhood_radius: f64,

    #[serde_inline_default(12.9)]
    relative_permitivity: f64,

    // Order of the cell updates within an iteration (see UpdateOrder). The
    // default, 3, is the simultaneous (Jacobi) update the model has always
    // used; 0-2 update the cells in place, as QCADesigner does.
    #[serde_inline_default(3)]
    update_order: usize,

    #[serde_inline_default(0)]
    update_seed: usize,

    /// Hold-phase latching: a cell whose clock is at the hold (minimum)
    /// amplitude in this and the previous sample keeps its polarization,
    /// because without tunnelling it cannot change its state. Off by
    /// default (every cell takes its steady state at every sample, as in
    /// QCASim 1.4.1 and earlier).
    #[serde_inline_default(false)]
    hold_latch: bool,

    /// Quasi-static sub-steps per sample (see
    /// `SimulationModelSettingsTrait::get_time_substeps`); 1 = none.
    #[serde_inline_default(1)]
    time_substeps: usize,
}

#[serde_inline_default]
#[derive(Serialize, Deserialize, Clone)]
pub struct BistableClockGeneratorSettings {
    #[serde_inline_default(1)]
    num_cycles: usize,

    // Clock amplitudes are compared directly against kink energies, which
    // determine_kink_energy() expresses in meV - the same unit ICHA's
    // Hamiltonian (and so its own clock amplitude) uses - rather than the
    // arbitrary small/large numbers used previously, which were many
    // orders of magnitude off and left every cell effectively unable to
    // switch. Real nanometer-scale QCA kink energies land around 1e-4 to a
    // few hundred meV, not the 0-2 range ICHA's own defaults use - the two
    // models' Hamiltonians don't share a zero point, so matching units
    // doesn't mean matching numbers.
    #[serde_inline_default(1e-25 * 1_000.0 / 1.602_176_634e-19)]
    amplitude_min: f64,

    #[serde_inline_default(1e-19 * 1_000.0 / 1.602_176_634e-19)]
    amplitude_max: f64,

    #[serde_inline_default(0)]
    extra_periods: usize,

    #[serde_inline_default(20)]
    samples_per_input: usize,

    // 0 = QCAForge's clock, 1 = QCADesigner's (see ClockWaveform).
    #[serde_inline_default(0)]
    waveform: usize,
}

impl BistableModelSettings {
    pub fn new() -> Self {
        serde_json::from_str::<BistableModelSettings>("{}".into()).unwrap()
    }
}

impl SimulationModelSettingsTrait for BistableModelSettings {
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

impl BistableClockGeneratorSettings {
    pub fn new() -> Self {
        serde_json::from_str::<BistableClockGeneratorSettings>("{}".into()).unwrap()
    }
}

impl ClockGeneratorSettingsTrait for BistableClockGeneratorSettings {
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

impl BistableModel {
    /// New dot occupancies of the simulated cell in `slot`, from the
    /// polarizations `neighbour_states` of its neighbours.
    fn new_distribution(
        slot: &BistableSlot,
        neighbour_states: &[f64],
        clock_states: &[f64; 4],
    ) -> [f64; 4 * MAX_COMPONENTS] {
        let num_components = slot.components;
        let clock_value = 2.0 * clock_states[slot.clock_index];
        if slot.two_state {
            // Two-state cells (the common case): the same arithmetic as the
            // general path below, specialised to one component.
            let mut field = 0.0;
            for &(offset, kink_energy) in &slot.two_state_terms {
                field += kink_energy * neighbour_states[offset];
            }
            let polar_math = field / clock_value;
            let l1 = polar_math.abs();
            let saturated_l1 = if l1 > 1000.0 {
                1.0 - 1e-9
            } else if l1 < 0.001 {
                l1
            } else {
                l1 / f64::sqrt(1.0 + l1 * l1)
            };
            let new_polarization = if l1 > 0.0 {
                polar_math.signum() * saturated_l1
            } else {
                0.0
            };
            let offset = (1.0 - new_polarization.abs()) / 2.0;
            let p1 = 0.0f64.max(new_polarization) + offset;
            let p_neg1 = 0.0f64.max(-new_polarization) + offset;
            let mut new_distribution = [0.0; 4 * MAX_COMPONENTS];
            new_distribution[..4].copy_from_slice(&[p1, p_neg1, p1, p_neg1]);
            return new_distribution;
        }
        let mut effective_field = [0.0; MAX_COMPONENTS];
        {
            for neighbour in &slot.neighbours {
                let offset = neighbour.polarization_offset;
                let neighbour_polarization =
                    &neighbour_states[offset..offset + neighbour.components];
                for k in 0..num_components {
                    for l in 0..neighbour.components {
                        effective_field[k] += neighbour.kink_energy[k * neighbour.components + l]
                            * neighbour_polarization[l];
                    }
                }
            }
        }

        // The components together share a single charge budget (the sum of
        // their magnitudes cannot exceed 1.0, enforced by
        // polarization_to_dot_probability_distribution). A cell with several
        // components (e.g. this architecture's tri-state cells) represents a
        // genuinely multi-valued signal - each component/sign combination is
        // a distinct, mutually exclusive state the cell can settle into, the
        // way a real bistable cell commits to one energy well rather than
        // averaging between them. So when several neighbors pull in favor of
        // different components (e.g. a majority-gate junction fed by input
        // lines that don't all happen to use the same component), the cell
        // must commit to whichever single component has the strongest net
        // pull, not blend proportionally across all of them: proportional
        // blending can't ever produce a definite k-out-of-n majority decision
        // - two weaker votes agreeing on one component and a single stronger
        // vote on another would settle on a fixed in-between ratio rather
        // than committing to the majority side. Saturate the combined L1
        // magnitude with the same tanh-like curve the original scalar model
        // used (representing overall confidence across every component, so a
        // near-tied field still ends up weakly polarized rather than
        // snapping hard to a coin flip), then apply all of that saturated
        // magnitude to the single dominant component and zero the rest.
        let mut polar_math = [0.0; MAX_COMPONENTS];
        for k in 0..num_components {
            polar_math[k] = effective_field[k] / clock_value;
        }
        let polar_math = &polar_math[..num_components];
        let l1: f64 = polar_math.iter().map(|v| v.abs()).sum();

        let saturated_l1 = if l1 > 1000.0 {
            1.0 - 1e-9
        } else if l1 < 0.001 {
            l1
        } else {
            l1 / f64::sqrt(1.0 + l1 * l1)
        };

        let mut new_polarization = [0.0; MAX_COMPONENTS];
        if l1 > 0.0 {
            let (dominant, &dominant_value) = polar_math
                .iter()
                .enumerate()
                .max_by(|(_, a), (_, b)| a.abs().partial_cmp(&b.abs()).unwrap())
                .unwrap();
            new_polarization[dominant] = dominant_value.signum() * saturated_l1;
        }

        let mut new_distribution = [0.0; 4 * MAX_COMPONENTS];
        polarization_to_distribution(
            &new_polarization[..num_components],
            &mut new_distribution[..4 * num_components],
        );
        new_distribution
    }

    /// Stores the new dot occupancies of the cell in `slot` and returns
    /// whether they changed by at most the convergence tolerance.
    fn store(&mut self, slot: usize, new_distribution: &[f64]) -> bool {
        let slot = &self.slots[slot];
        let n = slot.components;
        let distribution =
            &mut self.distribution[slot.distribution_offset..slot.distribution_offset + 4 * n];
        let mut stable = true;
        for i in 0..4 * n {
            if (new_distribution[i] - distribution[i]).abs()
                > self.model_settings.convergence_tolerance
            {
                stable = false;
            }
        }
        distribution.copy_from_slice(&new_distribution[..4 * n]);
        distribution_to_polarization(
            distribution,
            &mut self.polarization[slot.polarization_offset..slot.polarization_offset + n],
        );
        stable
    }

    /// Whether the cells of a clock zone are latched: hold-phase latching is
    /// on and the zone was at the hold amplitude in this and the previous
    /// sample (the clock values are the negated amplitudes).
    fn latched(&self, clock_index: usize) -> bool {
        if !self.model_settings.hold_latch {
            return false;
        }
        let hold = self.clock_settings.amplitude_min
            + 1e-9 * (self.clock_settings.amplitude_max - self.clock_settings.amplitude_min).abs();
        -self.clock_states[clock_index] <= hold && -self.previous_clock_states[clock_index] <= hold
    }

    pub fn new() -> Self {
        BistableModel {
            clock_states: [0.0, 0.0, 0.0, 0.0],
            previous_clock_states: [f64::NEG_INFINITY; 4],
            slot_index: vec![],
            slots: vec![],
            input_slots: vec![],
            distribution: vec![],
            polarization: vec![],
            previous_polarization: vec![],
            model_settings: BistableModelSettings::new(),
            clock_settings: BistableClockGeneratorSettings::new(),
        }
    }

    /// Distance between two cell centres, including the height difference
    /// of their layers (`z_a`, `z_b`), so that stacked layers (multilayer
    /// crossings, vias) interact across the layer separation.
    pub(crate) fn cell_distance(cell_a: &QCACell, z_a: f64, cell_b: &QCACell, z_b: f64) -> f64 {
        ((cell_a.position[0] - cell_b.position[0]).powf(2.0)
            + (cell_a.position[1] - cell_b.position[1]).powf(2.0)
            + (z_a - z_b).powf(2.0))
        .sqrt()
    }

    // Position of a single dot of `cell` on a layer at height `z`, in the
    // same coordinate space as `cell.position`, accounting for the cell's
    // rotation (in degrees, as the designer sets it) and the dot layout of
    // its architecture.
    fn get_dot_position(
        dot_index: usize,
        cell: &QCACell,
        architecture: &QCACellArchitecture,
        z: f64,
    ) -> [f64; 3] {
        let [x, y] = architecture.dot_positions[dot_index];
        let angle = cell.rotation.to_radians();
        [
            cell.position[0] + x * angle.cos() - y * angle.sin(),
            cell.position[1] + y * angle.cos() + x * angle.sin(),
            z,
        ]
    }

    fn dot_distance(a: &[f64; 3], b: &[f64; 3]) -> f64 {
        ((a[0] - b[0]).powf(2.0) + (a[1] - b[1]).powf(2.0) + (a[2] - b[2]).powf(2.0)).sqrt()
    }

    /// Kink energy, in meV, between polarization component `component_a` of
    /// `cell_a` and polarization component `component_b` of `cell_b` (meV
    /// rather than raw joules to match the unit ICHA's Hamiltonian - and so
    /// its clock amplitude - uses). Generalizes the classic 2-state (4-dot)
    /// bistable kink energy to cells with any dot_count by deriving each
    /// dot's charge dipole (the difference between the dot's occupation when
    /// the component is fully +1 versus fully -1) directly from
    /// `polarization_to_dot_probability_distribution`, then summing the
    /// pairwise Coulomb interaction over every dot pair using the actual dot
    /// geometry of each cell's architecture.
    ///
    /// Both cells' contributions MUST be built the same way (here, the
    /// symmetric pos-minus-neg dipole) rather than one being measured against
    /// the pos-minus-neg dipole and the other against the pos-minus-average
    /// baseline: the latter leaves a residual "how does the +1 state differ
    /// from no polarization at all" term on the asymmetric side that isn't
    /// present on the other, which is fine for a single-component cell
    /// (component_a == component_b, where that residual is orthogonal to the
    /// other cell's dipole and cancels) but silently breaks the physical
    /// symmetry of the Coulomb interaction - kink_energy(a, ca, b, cb) must
    /// equal kink_energy(b, cb, a, ca) - for cross-component terms
    /// (component_a != component_b), which multi-component (tri-state+)
    /// architectures rely on. That asymmetry was making cells fed only by
    /// weak cross-component neighbors settle on a spurious, input-independent
    /// polarization instead of tracking their actual neighbors.
    pub(crate) fn determine_kink_energy(
        (cell_a, z_a): (&QCACell, f64),
        arch_a: &QCACellArchitecture,
        component_a: usize,
        (cell_b, z_b): (&QCACell, f64),
        arch_b: &QCACellArchitecture,
        component_b: usize,
        permitivity: f64,
    ) -> f64 {
        const E_CHARGE: f64 = 1.602_176_634e-19; // Coulombs [C]
        const EV_PER_J: f64 = 1.0 / E_CHARGE; // eV per joule - same conversion ICHA's calculate_vq uses
        const FOUR_PI_EPSILON: f64 = 1.11265005597565794635320037482e-10;

        let n_a = arch_a.dot_count as usize;
        let n_b = arch_b.dot_count as usize;
        let num_components_a = n_a / 4;
        let num_components_b = n_b / 4;

        let occupation = |num_components: usize, component: usize, sign: f64| {
            let mut polarization = vec![0.0; num_components];
            polarization[component] = sign;
            polarization_to_dot_probability_distribution(&polarization)
        };

        // Raw pairwise Coulomb sum for one specific (component_a, component_b)
        // pair, before any sign/magnitude correction.
        let raw_energy = |component_a: usize, component_b: usize| -> f64 {
            let occ_a_pos = occupation(num_components_a, component_a, 1.0);
            let occ_a_neg = occupation(num_components_a, component_a, -1.0);
            let occ_b_pos = occupation(num_components_b, component_b, 1.0);
            let occ_b_neg = occupation(num_components_b, component_b, -1.0);

            let mut energy: f64 = 0.0;
            for i in 0..n_a {
                let dipole_a = occ_a_pos[i] - occ_a_neg[i];
                if dipole_a == 0.0 {
                    continue;
                }
                let pos_a = Self::get_dot_position(i, cell_a, arch_a, z_a);

                for j in 0..n_b {
                    let dipole_b = occ_b_pos[j] - occ_b_neg[j];
                    if dipole_b == 0.0 {
                        continue;
                    }
                    let pos_b = Self::get_dot_position(j, cell_b, arch_b, z_b);
                    let dist = 1e-9 * Self::dot_distance(&pos_a, &pos_b);

                    // Coulomb energy in raw joules is dipole_a * dipole_b *
                    // E_CHARGE^2 / dist, but a joule is enormous next to a
                    // single electron's atomic-scale interactions (1 eV is
                    // already 1.602e-19 J) - express it in meV instead, like
                    // ICHA's Hamiltonian does, so the two models' clock
                    // amplitudes live on the same human-scale unit.
                    let energy_joules = dipole_a * dipole_b * E_CHARGE * E_CHARGE / dist;
                    energy += energy_joules * EV_PER_J * 1_000.0;
                }
            }
            energy
        };

        let energy = if component_a == component_b {
            // A cell's own component driving its own component is, by
            // definition, what makes a chain of same-architecture cells behave
            // as a *wire*, and what lets a multi-way cell (like this tri-state
            // architecture's two polarization components) act as a fair,
            // symmetric multi-valued signal rather than favoring whichever
            // value happens to sit on the geometrically "luckier" pair of dots:
            //
            // Whether matching polarization is energetically favorable
            // (same-sign, "pass-through") or unfavorable (opposite-sign,
            // "alternating") is a genuine physical property of each
            // component's dot geometry, not something that can be assumed
            // uniform across components: this architecture's axis-aligned
            // component (dots 0/2/4/6) has each cell's "hot" dot sitting
            // directly on the line to an axis-neighbor, which does behave
            // like the classic 4-dot cell (alternating). The diagonal
            // component (dots 1/3/5/7) spreads its charge across two
            // off-axis dots on each side instead, which is not the same
            // interaction and does not have to (and empirically does not,
            // matching the ICHA reference model) share the classic cell's
            // sign - it passes a signal through unchanged instead of
            // alternating it. So each component's *sign* here must come
            // from its own raw pairwise sum, not be coerced to match the
            // others.
            //
            // The *magnitude* of that raw sum does still differ between
            // components (axis-aligned dots sit closer to an axis-aligned
            // neighbor than diagonal dots do), which would let a single vote
            // cast on one component outweigh two votes cast on the other in
            // any circuit - like a majority gate - where different input
            // lines happen to use different components. Normalize only the
            // magnitude to the strongest among every component this
            // architecture has (falling back to this pair's own magnitude
            // when it only has one, i.e. the classic cell), while keeping
            // each component's own sign, so every signal level latches
            // equally strongly without altering which configuration that
            // component treats as favorable.
            let num_components = num_components_a.min(num_components_b);
            let max_magnitude = (0..num_components)
                .map(|c| raw_energy(c, c).abs())
                .fold(0.0_f64, f64::max);
            let own_energy = raw_energy(component_a, component_a);
            if own_energy == 0.0 {
                0.0
            } else {
                -own_energy.signum() * max_magnitude
            }
        } else {
            // The equal-component branch above returns the negated raw sum
            // (-signum * magnitude); the cross terms must carry the same sign
            // convention, or a neighbour coupled across components (an
            // off-axis neighbour, e.g. at 22.5 degrees) drives the cell into
            // the mirrored state. Checked against the ICHA model in
            // `cross_component_coupling_matches_icha` below.
            -raw_energy(component_a, component_b)
        };

        // The sums above take the dipole of each cell as the difference
        // between its two fully polarized charge configurations, so they
        // amount to E(+,+) - E(+,-) - E(-,+) + E(-,-) = 2 (E_same - E_opposite).
        // Halve them, so that the result is the kink energy E_opposite -
        // E_same, as defined in the literature and in QCADesigner: the same
        // clock energies then give the same polarization as there.
        -0.5 * (1.0 / (FOUR_PI_EPSILON * permitivity)) * energy
    }
}

impl SimulationModelTrait for BistableModel {
    fn get_name(&self) -> String {
        "Bistable".into()
    }

    fn get_unique_id(&self) -> String {
        "bistable".into()
    }

    fn get_model_settings(&self) -> Box<dyn SimulationModelSettingsTrait> {
        Box::new(self.model_settings.clone()) as Box<dyn SimulationModelSettingsTrait>
    }

    fn get_clock_generator_settings(&self) -> Box<dyn ClockGeneratorSettingsTrait> {
        Box::new(self.clock_settings.clone()) as Box<dyn ClockGeneratorSettingsTrait>
    }

    fn get_model_options_list(&self) -> OptionsList {
        vec![
            OptionsEntry::Input {
                unique_id: "max_iterations".to_string(),
                name: "Maximum iterations".to_string(),
                description:
                    "The maximum number of iterations used for simulation convergence check"
                        .to_string(),
                descriptor: InputDescriptor::NumberInput {
                    min: Some(1.0),
                    max: None,
                    unit: None,
                    whole_num: true,
                    choices: None,
                },
            },
            OptionsEntry::Input {
                unique_id: "convergence_tolerance".to_string(),
                name: "Convergence tolerance".to_string(),
                description: "Tolerance for simulation convergence check".to_string(),
                descriptor: InputDescriptor::NumberInput {
                    min: Some(0.0),
                    max: Some(1.0),
                    unit: None,
                    whole_num: false,
                    choices: None,
                },
            },
            OptionsEntry::Input {
                unique_id: "neighborhood_radius".to_string(),
                name: "Radius of effect".to_string(),
                description: "Radius of effect for neighbouring cells".to_string(),
                descriptor: InputDescriptor::NumberInput {
                    min: Some(0.0),
                    max: None,
                    unit: Some("nm".into()),
                    whole_num: false,
                    choices: None,
                },
            },
            OptionsEntry::Input {
                unique_id: "relative_permitivity".to_string(),
                name: "Relative permitivity".to_string(),
                description: "Relative permitivity of the relative medium".to_string(),
                descriptor: InputDescriptor::NumberInput {
                    min: Some(0.0),
                    max: None,
                    unit: None,
                    whole_num: false,
                    choices: None,
                },
            },
            OptionsEntry::Input {
                unique_id: "update_order".to_string(),
                name: "Cell update order".to_string(),
                description: "Order of the cell updates within an iteration: 0 = sequential in place (layout order), 1 = reverse, 2 = random (seeded), 3 = simultaneous (from the previous iteration)".to_string(),
                descriptor: InputDescriptor::NumberInput {
                    min: Some(0.0),
                    max: Some(3.0),
                    unit: None,
                    whole_num: true,
                    choices: Some(vec![
                        "Sequential (layout order)".to_string(),
                        "Reverse".to_string(),
                        "Random (seeded)".to_string(),
                        "Simultaneous".to_string(),
                    ]),
                },
            },
            OptionsEntry::Input {
                unique_id: "update_seed".to_string(),
                name: "Random order seed".to_string(),
                description: "Seed of the random update order (order 2)".to_string(),
                descriptor: InputDescriptor::NumberInput {
                    min: Some(0.0),
                    max: None,
                    unit: None,
                    whole_num: true,
                    choices: None,
                },
            },
            OptionsEntry::Input {
                unique_id: "hold_latch".to_string(),
                name: "Hold-phase latching".to_string(),
                description: "Cells whose clock is at the hold amplitude keep their polarization (no tunnelling, no change of state)".to_string(),
                descriptor: InputDescriptor::BoolInput {},
            },
            OptionsEntry::Input {
                unique_id: "time_substeps".to_string(),
                name: "Sub-steps per sample".to_string(),
                description: "Quasi-static sub-steps between samples: the clock moves in this many steps and the cells relax after each, so that switching is followed continuously (1 = none)".to_string(),
                descriptor: InputDescriptor::NumberInput {
                    min: Some(1.0),
                    max: None,
                    unit: None,
                    whole_num: true,
                    choices: None,
                },
            },
        ]
    }

    fn get_clock_generator_options_list(&self) -> OptionsList {
        vec![
            OptionsEntry::Input {
                unique_id: "num_cycles".to_string(),
                name: "Number of cycles".to_string(),
                description: "The number of repeating clock cycles to run".to_string(),
                descriptor: InputDescriptor::NumberInput {
                    min: Some(1.0),
                    max: None,
                    unit: None,
                    whole_num: true,
                    choices: None,
                },
            },
            OptionsEntry::Input {
                unique_id: "amplitude_min".to_string(),
                name: "Minimum amplitude".to_string(),
                description: "The minimum value of the clock signal".to_string(),
                descriptor: InputDescriptor::NumberInput {
                    min: None,
                    max: None,
                    unit: None,
                    whole_num: false,
                    choices: None,
                },
            },
            OptionsEntry::Input {
                unique_id: "amplitude_max".to_string(),
                name: "Maximum amplitude".to_string(),
                description: "The maximum value of the clock signal".to_string(),
                descriptor: InputDescriptor::NumberInput {
                    min: None,
                    max: None,
                    unit: None,
                    whole_num: false,
                    choices: None,
                },
            },
            OptionsEntry::Input {
                unique_id: "extra_periods".to_string(),
                name: "Extra clock periods".to_string(),
                description: "Extra full clock cycles (phases 0/90/180/270) to run after the input sweep, giving cells with a large clock-phase delay - e.g. far down a propagating wire - time to settle before the simulation ends. Actual extra cycles simulated = this value x the cell architecture's polarization count (1 for two-state cells, 2 for tri/quad-state cells).".to_string(),
                descriptor: InputDescriptor::NumberInput {
                    min: Some(0.0),
                    max: None,
                    unit: None,
                    whole_num: true,
                    choices: None,
                },
            },
            OptionsEntry::Input {
                unique_id: "samples_per_input".to_string(),
                name: "Samples per input".to_string(),
                description: "Number of samples to be simulated for each input combination"
                    .to_string(),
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
        match serde_json::from_str::<BistableModelSettings>(settings_str) {
            Ok(res) => {
                self.model_settings = res;
                Ok(())
            }
            Err(err) => Err(err.to_string()),
        }
    }

    fn serialize_clock_generator_settings(&self) -> Result<String, String> {
        match serde_json::to_string(&self.clock_settings) {
            Ok(res) => Ok(res),
            Err(err) => Err(err.to_string()),
        }
    }

    fn deserialize_clock_generator_settings(
        &mut self,
        settings_str: &String,
    ) -> Result<(), String> {
        match serde_json::from_str::<BistableClockGeneratorSettings>(settings_str) {
            Ok(res) => {
                self.clock_settings = res;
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
        self.slot_index.clear();
        self.slots.clear();
        self.input_slots.clear();
        self.distribution.clear();
        self.polarization.clear();

        let permitivity = self.model_settings.relative_permitivity;
        let radius = self.model_settings.neighborhood_radius;

        // One slot per cell, in layer and cell order. The neighbours of a
        // cell are listed with the input and fixed cells first, then the
        // simulated cells, each group in layer and cell order; the effective
        // field sums them in this order.
        struct Entry<'a> {
            cell: &'a QCACell,
            z: f64,
            architecture: &'a QCACellArchitecture,
            slot: usize,
        }
        let mut fixed = vec![];
        let mut simulated = vec![];
        let mut input_count = 0;
        for layer in layers.iter() {
            let architecture = &qca_architetures_map[&layer.cell_architecture_id];
            let components = architecture.dot_count as usize / 4;
            let mut layer_slots = Vec::with_capacity(layer.cells.len());
            for cell in &layer.cells {
                let slot = self.slots.len();
                let is_simulated = matches!(cell.typ, CellType::Normal | CellType::Output);
                let input = if cell.typ == CellType::Input {
                    input_count += 1;
                    Some(input_count - 1)
                } else {
                    None
                };
                let polarization_offset = self.polarization.len();
                let distribution_offset = self.distribution.len();
                self.distribution
                    .extend_from_slice(&cell.dot_probability_distribution);
                self.polarization.extend(vec![0.0; components]);
                distribution_to_polarization(
                    &self.distribution[distribution_offset..],
                    &mut self.polarization[polarization_offset..],
                );
                self.slots.push(BistableSlot {
                    simulated: is_simulated,
                    input,
                    components,
                    polarization_offset,
                    distribution_offset,
                    clock_index: (cell.clock_phase_shift.rem_euclid(360.0) / 90.0) as usize,
                    neighbours: vec![],
                    two_state: false,
                    two_state_terms: vec![],
                });
                if input.is_some() {
                    self.input_slots.push(slot);
                }
                let entry = Entry {
                    cell,
                    z: layer.z_position,
                    architecture,
                    slot,
                };
                if is_simulated {
                    simulated.push(entry);
                } else {
                    fixed.push(entry);
                }
                layer_slots.push(slot);
            }
            self.slot_index.push(layer_slots);
        }
        self.previous_polarization = self.polarization.clone();

        let all: Vec<&Entry> = fixed.iter().chain(simulated.iter()).collect();
        for entry_i in &simulated {
            let components_i = entry_i.architecture.dot_count as usize / 4;
            let mut neighbours = vec![];
            for entry_j in &all {
                if entry_i.slot == entry_j.slot
                    || BistableModel::cell_distance(
                        entry_i.cell,
                        entry_i.z,
                        entry_j.cell,
                        entry_j.z,
                    ) > radius
                {
                    continue;
                }
                let components_j = entry_j.architecture.dot_count as usize / 4;
                let mut kink_energy = Vec::with_capacity(components_i * components_j);
                for k in 0..components_i {
                    for l in 0..components_j {
                        kink_energy.push(BistableModel::determine_kink_energy(
                            (entry_i.cell, entry_i.z),
                            entry_i.architecture,
                            k,
                            (entry_j.cell, entry_j.z),
                            entry_j.architecture,
                            l,
                            permitivity,
                        ));
                    }
                }
                neighbours.push(BistableNeighbor {
                    polarization_offset: self.slots[entry_j.slot].polarization_offset,
                    components: components_j,
                    kink_energy,
                });
            }
            let slot = &mut self.slots[entry_i.slot];
            slot.two_state = components_i == 1 && neighbours.iter().all(|n| n.components == 1);
            if slot.two_state {
                slot.two_state_terms = neighbours
                    .iter()
                    .map(|n| (n.polarization_offset, n.kink_energy[0]))
                    .collect();
            }
            slot.neighbours = neighbours;
        }
    }

    fn pre_calculate(&mut self, clock_states: &[f64; 4], input_states: &Vec<f64>) {
        // The clock of the previous sample (or sub-step); pre_calculate is
        // called in every iteration of a sample with the same clock.
        if *clock_states != self.clock_states {
            self.previous_clock_states = self.clock_states;
            self.clock_states = *clock_states;
        }
        for &s in &self.input_slots {
            let slot = &self.slots[s];
            if let Some(input) = slot.input {
                let n = slot.components;
                let distribution = &mut self.distribution
                    [slot.distribution_offset..slot.distribution_offset + 4 * n];
                polarization_to_distribution(&input_states[n * input..n * input + n], distribution);
                distribution_to_polarization(
                    distribution,
                    &mut self.polarization[slot.polarization_offset..slot.polarization_offset + n],
                );
            }
        }
        // The simultaneous update order reads the states of the previous
        // iteration.
        if self.model_settings.get_update_order() == UpdateOrder::Simultaneous {
            self.previous_polarization
                .copy_from_slice(&self.polarization);
        }
    }

    fn calculate(&mut self, cell_ind: QCACellIndex) -> bool {
        let index = self.slot_index[cell_ind.layer][cell_ind.cell];
        let slot = &self.slots[index];
        if !slot.simulated || self.latched(slot.clock_index) {
            return true;
        }
        // In-place orders see the states already updated in this iteration;
        // the simultaneous update sees only those of the previous iteration.
        let neighbour_states =
            if self.model_settings.get_update_order() == UpdateOrder::Simultaneous {
                &self.previous_polarization
            } else {
                &self.polarization
            };
        let new_distribution = Self::new_distribution(slot, neighbour_states, &self.clock_states);
        self.store(index, &new_distribution)
    }

    fn calculate_all(&mut self, _cell_indices: &[QCACellIndex]) -> Option<bool> {
        // Large designs in the simultaneous order compute their cells in
        // parallel (every cell from the previous iteration's states, so that
        // the result does not depend on the number of threads).
        if self.model_settings.get_update_order() != UpdateOrder::Simultaneous
            || self.slots.len() < PARALLEL_CELLS
        {
            return None;
        }
        let simulated: Vec<usize> = (0..self.slots.len())
            .filter(|&s| self.slots[s].simulated && !self.latched(self.slots[s].clock_index))
            .collect();
        let new_distributions: Vec<[f64; 4 * MAX_COMPONENTS]> = simulated
            .par_iter()
            .map(|&s| {
                Self::new_distribution(
                    &self.slots[s],
                    &self.previous_polarization,
                    &self.clock_states,
                )
            })
            .collect();
        let mut stable = true;
        for (&s, new_distribution) in simulated.iter().zip(&new_distributions) {
            stable &= self.store(s, new_distribution);
        }
        Some(stable)
    }

    fn get_states(&self, cell_ind: &QCACellIndex) -> Vec<f64> {
        let slot = &self.slots[self.slot_index[cell_ind.layer][cell_ind.cell]];
        self.distribution[slot.distribution_offset..slot.distribution_offset + 4 * slot.components]
            .to_vec()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::objects::cell::CellType;

    fn qcadesigner_cell_architecture() -> QCACellArchitecture {
        QCACellArchitecture {
            side_length: 20.0,
            dot_diameter: 5.0,
            dot_count: 4,
            dot_positions: vec![[4.5, 4.5], [4.5, -4.5], [-4.5, -4.5], [-4.5, 4.5]],
            dot_tunnels: vec![(0, 1), (1, 2), (2, 3), (3, 0)],
        }
    }

    fn cell(x: f64, y: f64) -> QCACell {
        QCACell {
            position: [x, y],
            rotation: 0.0,
            typ: CellType::Normal,
            clock_phase_shift: 0.0,
            dot_probability_distribution: vec![0.5; 4],
            label: None,
            mode: None,
        }
    }

    /// QCADesigner's bistable_determine_Ek: dot charges of +-q/2 in the
    /// pattern (+, -, +, -) for P = +1, Ek = E_opposite - E_same, in meV.
    fn qcadesigner_kink_energy(a: &QCACell, b: &QCACell, arch: &QCACellArchitecture) -> f64 {
        const Q: f64 = 1.602_176_634e-19;
        const FOUR_PI_EPSILON: f64 = 1.11265005597565794635320037482e-10;
        let sign = [1.0, -1.0, 1.0, -1.0];
        let mut same = 0.0;
        for k in 0..4 {
            for j in 0..4 {
                let pa = BistableModel::get_dot_position(k, a, arch, 0.0);
                let pb = BistableModel::get_dot_position(j, b, arch, 0.0);
                let d = 1e-9 * BistableModel::dot_distance(&pa, &pb);
                same += sign[k] * sign[j] * Q * Q / 4.0 / d;
            }
        }
        let c = 1.0 / (FOUR_PI_EPSILON * 12.9);
        c * (-same - same) / Q * 1_000.0
    }

    fn eight_dot_architecture() -> QCACellArchitecture {
        let r = 14.0_f64;
        QCACellArchitecture {
            side_length: 60.0,
            dot_diameter: 10.0,
            dot_count: 8,
            dot_positions: (0..8)
                .map(|k| {
                    let a = (45.0 * k as f64).to_radians();
                    [r * a.cos(), r * a.sin()]
                })
                .collect(),
            dot_tunnels: (0..8).map(|k| (k, (k + 1) % 8)).collect(),
        }
    }

    #[test]
    fn cross_component_coupling_matches_icha() {
        // The ICHA model maps the states of a driver at the origin onto a
        // neighbour at 60 nm in direction 0 degrees as A->A, C->D and in
        // direction 22.5 degrees as A->C, C->A (component P2 of the driver
        // sets component P1 of the neighbour with the opposite sign). The
        // cross term at 22.5 degrees must therefore have the opposite sign
        // of the equal-component term of the in-line neighbour, which
        // makes A->A.
        let arch = eight_dot_architecture();
        let driver = cell(0.0, 0.0);
        let in_line = cell(60.0, 0.0);
        let a = 22.5_f64.to_radians();
        let off_axis = cell(60.0 * a.cos(), 60.0 * a.sin());
        let e = |target: &QCACell, ct: usize, cd: usize| {
            BistableModel::determine_kink_energy(
                (target, 0.0),
                &arch,
                ct,
                (&driver, 0.0),
                &arch,
                cd,
                12.9,
            )
        };
        let straight = e(&in_line, 0, 0);
        let cross = e(&off_axis, 0, 1);
        assert!(straight != 0.0 && cross != 0.0);
        assert!(
            straight.signum() == -cross.signum(),
            "{straight} vs {cross}"
        );
        // The cross term dominates the equal-component terms off axis.
        assert!(cross.abs() > e(&off_axis, 0, 0).abs());
        // Symmetry of the Coulomb interaction.
        let back = BistableModel::determine_kink_energy(
            (&driver, 0.0),
            &arch,
            1,
            (&off_axis, 0.0),
            &arch,
            0,
            12.9,
        );
        assert!((back - cross).abs() < 1e-12 * cross.abs());
    }

    #[test]
    fn kink_energy_matches_qcadesigner() {
        let arch = qcadesigner_cell_architecture();
        let a = cell(0.0, 0.0);
        // Neighbours in line, diagonal and two cells away.
        for (x, y) in [
            (20.0, 0.0),
            (0.0, 20.0),
            (20.0, 20.0),
            (40.0, 0.0),
            (40.0, 20.0),
        ] {
            let b = cell(x, y);
            let ours = BistableModel::determine_kink_energy(
                (&a, 0.0),
                &arch,
                0,
                (&b, 0.0),
                &arch,
                0,
                12.9,
            );
            let theirs = qcadesigner_kink_energy(&a, &b, &arch);
            // QCAForge's clock values are negative energies (see the clock
            // generator), hence the opposite sign.
            assert!(
                (ours + theirs).abs() < 1e-9 * theirs.abs(),
                "({x}, {y}): {ours} vs {theirs}"
            );
        }
        // Neighbours in line align, diagonal neighbours invert.
        assert!(qcadesigner_kink_energy(&a, &cell(20.0, 0.0), &arch) > 0.0);
        assert!(qcadesigner_kink_energy(&a, &cell(20.0, 20.0), &arch) < 0.0);
    }
}
