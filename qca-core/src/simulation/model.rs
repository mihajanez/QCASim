use crate::objects::architecture::QCACellArchitecture;
use crate::objects::cell::QCACellIndex;
use crate::objects::layer::QCALayer;
use crate::simulation::energy::QCAEnergyReport;
use crate::simulation::settings::OptionsList;
use std::collections::HashMap;

/// Order in which the cells are updated within one self-consistency iteration.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum UpdateOrder {
    /// In place, in the order in which the cells are stored in the design
    /// (Gauss-Seidel); the historical behaviour.
    Sequential,
    /// In place, in the reverse storage order.
    Reverse,
    /// In place, in a pseudo-random order that changes in every iteration but
    /// is reproducible for a given seed.
    Random,
    /// All cells from the states of the previous iteration (Jacobi), with
    /// linear mixing of the old and new state; independent of any order.
    Simultaneous,
}

impl UpdateOrder {
    pub fn from_index(index: usize) -> Self {
        match index {
            1 => UpdateOrder::Reverse,
            2 => UpdateOrder::Random,
            3 => UpdateOrder::Simultaneous,
            _ => UpdateOrder::Sequential,
        }
    }
}

pub trait SimulationModelSettingsTrait {
    fn get_max_iterations(&self) -> usize;
    fn get_convergence_tolerance(&self) -> f64;
    /// How the generic simulation loop orders the cell updates of an iteration.
    fn get_update_order(&self) -> UpdateOrder {
        UpdateOrder::Sequential
    }
    /// Seed of the pseudo-random update order.
    fn get_update_seed(&self) -> u64 {
        0
    }
    /// Number of quasi-static sub-steps per sample: the clock moves from the
    /// previous sample's value to the current one in this many equal steps,
    /// and the cells are relaxed to self-consistency after each of them, so
    /// that the solution follows the adiabatic switching continuously.
    /// Only the last sub-step is recorded. 1 = no sub-steps.
    fn get_time_substeps(&self) -> usize {
        1
    }
}

/// Shape of the four clock signals.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ClockWaveform {
    /// QCAForge's clock: in every period a raised-cosine switch phase, a hold
    /// phase, a raised-cosine release phase and a relax phase of a quarter
    /// period each.
    QCAForge,
    /// QCADesigner's clock: a cosine with twice the amplitude range, clipped to
    /// [minimum, maximum] amplitude, so that each zone holds for about 40 % of
    /// the period and switches within about 8 % of it.
    QCADesigner,
    /// QCADesigner-E's Gaussian clock (coherence_vector_energy.c): in the
    /// first half of the period the amplitude rises from the minimum to the
    /// maximum along a Gaussian flank, in the second half it falls back; each
    /// flank lasts a quarter period (three standard deviations).
    QCADesignerE,
}

impl ClockWaveform {
    pub fn from_index(index: usize) -> Self {
        match index {
            1 => ClockWaveform::QCADesigner,
            2 => ClockWaveform::QCADesignerE,
            _ => ClockWaveform::QCAForge,
        }
    }
}

pub trait ClockGeneratorSettingsTrait {
    fn get_num_cycles(&self) -> usize;
    fn get_amplitude_min(&self) -> f64;
    fn get_amplitude_max(&self) -> f64;
    fn get_extra_periods(&self) -> usize;
    fn get_samples_per_input(&self) -> usize;
    fn get_waveform(&self) -> ClockWaveform {
        ClockWaveform::QCAForge
    }
}

pub trait SimulationModelTrait: Sync + Send {
    fn get_name(&self) -> String;
    fn get_unique_id(&self) -> String;
    fn get_model_settings(&self) -> Box<dyn SimulationModelSettingsTrait>;
    fn get_clock_generator_settings(&self) -> Box<dyn ClockGeneratorSettingsTrait>;
    fn get_model_options_list(&self) -> OptionsList;
    fn get_clock_generator_options_list(&self) -> OptionsList;
    fn serialize_model_settings(&self) -> Result<String, String>;
    fn deserialize_model_settings(&mut self, settings_str: &String) -> Result<(), String>;
    fn serialize_clock_generator_settings(&self) -> Result<String, String>;
    fn deserialize_clock_generator_settings(&mut self, settings_str: &String)
        -> Result<(), String>;

    fn initiate(
        &mut self,
        layers: Box<Vec<QCALayer>>,
        qca_architetures_map: HashMap<String, QCACellArchitecture>,
    );
    fn pre_calculate(&mut self, clock_states: &[f64; 4], input_states: &Vec<f64>);
    fn calculate(&mut self, cell_index: QCACellIndex) -> bool;

    fn get_states(&self, cell_index: &QCACellIndex) -> Vec<f64>;

    /// Updates all cells of one iteration of the simultaneous update order
    /// at once (models that can do so in parallel) and returns whether all
    /// of them converged, or None to have the cells updated one by one with
    /// `calculate`. The result must not depend on the number of threads.
    fn calculate_all(&mut self, _cell_indices: &[QCACellIndex]) -> Option<bool> {
        None
    }

    /// Warnings about the simulation so far (e.g. a diverging integration),
    /// stored with the results.
    /// Energy margin (meV) of the current state of a cell: how far the lowest
    /// charge configuration of any other logic state lies above the lowest
    /// configuration of the cell's own state, in the field of the other
    /// cells; negative when the neighbours favour another state (a cell held
    /// against them). `None` for models that do not compute it and for
    /// cells that are not simulated.
    fn get_state_energy_margin(&self, _cell_index: &QCACellIndex) -> Option<f64> {
        None
    }

    fn get_warnings(&self) -> Vec<String> {
        vec![]
    }

    /// Energy dissipation of the simulation so far, for models that follow
    /// the cells' energy.
    fn get_energy_report(&self) -> Option<QCAEnergyReport> {
        None
    }
}
