use crate::objects::architecture::QCACellArchitecture;
use crate::objects::cell::{dot_probability_distribution_to_polarization, CellType, QCACellIndex};
use crate::objects::generator::Generator;
use crate::objects::layer::QCALayer;
use crate::simulation::clock_generator::{ClockConfig, ClockGenerator};
use crate::simulation::file::{
    QCACellData, QCACellStateMargins, QCAConvergenceReport, QCASimulationData,
};
use crate::simulation::input_generator::{CellInputConfig, CellInputGenerator};
use crate::simulation::model::{SimulationModelTrait, UpdateOrder};
use chrono::Local;
use log::{debug, info, trace, warn};
use std::collections::HashMap;
use std::sync::mpsc;
use std::sync::mpsc::{Receiver, Sender};
use std::thread::JoinHandle;
use tokio::sync::oneshot;

pub mod model;
pub mod models;
pub mod settings;

pub mod bistable;
pub mod clock_generator;
pub mod coherence;
pub mod energy;
pub mod export;
pub mod file;
pub mod icha;
pub mod input_generator;

#[derive(Debug)]
pub enum SimulationProgress {
    Initializing,
    Running {
        current_sample: usize,
        total_samples: usize,
    },
    Deinitializng,
}
#[derive(Debug)]
pub struct SimulationCancelRequest {}

fn send_progress(progress: SimulationProgress, tx: &Option<Sender<SimulationProgress>>) {
    if let Some(tx) = &tx {
        let _ = tx.send(progress);
    }
}

fn check_cancelled(rx: &mut Option<oneshot::Receiver<SimulationCancelRequest>>) -> bool {
    match rx {
        Some(ref mut rrx) => rrx.try_recv().is_ok(),
        None => false,
    }
}

fn run_simulation_internal(
    mut sim_model: Box<dyn SimulationModelTrait>,
    layers: Vec<QCALayer>,
    architectures: HashMap<String, QCACellArchitecture>,
    custom_input_sequence: Option<Vec<Vec<usize>>>,
    progress_tx: Option<Sender<SimulationProgress>>,
    cancel_rx: &mut Option<oneshot::Receiver<SimulationCancelRequest>>,
) -> QCASimulationData {
    info!("Starting simulation");
    send_progress(SimulationProgress::Initializing, &progress_tx);
    let mut simulation_data = QCASimulationData::new();
    let architecture = architectures.get(&layers[0].cell_architecture_id).unwrap();
    let polarization_n = architecture.dot_count / 4;
    //TODO: ugly workaround
    let num_inputs = get_num_inputs(&layers);

    let model_settings = sim_model.get_model_settings();
    let clock_generator_settings = sim_model.get_clock_generator_settings();

    // The number of *distinct* input combinations being swept - either
    // every possible combination, or however many vectors are in the
    // caller's explicit sequence (which may repeat a vector, so this is not
    // necessarily how many *unique* combinations there are).
    let num_combinations = match &custom_input_sequence {
        Some(sequence) => sequence.len(),
        None => (polarization_n as usize * 2).pow(num_inputs as u32),
    };

    let input_generator = CellInputGenerator::new(CellInputConfig {
        num_inputs,
        num_samples_per_combination: clock_generator_settings.get_samples_per_input(),
        num_polarization: polarization_n as usize,
        extra_clock_periods: clock_generator_settings.get_extra_periods() * polarization_n as usize,
        custom_sequence: custom_input_sequence,
    });
    let mut input_iter = input_generator.iter();
    let num_samples = input_generator.num_samples();
    let clock_generator = ClockGenerator::new(ClockConfig {
        num_samples,
        num_cycles: num_combinations * clock_generator_settings.get_num_cycles()
            + (polarization_n as usize * clock_generator_settings.get_extra_periods()),
        amplitude_max: clock_generator_settings.get_amplitude_max(),
        amplitude_min: clock_generator_settings.get_amplitude_min(),
        waveform: clock_generator_settings.get_waveform(),
    });
    let mut clock_iter = clock_generator.iter();

    for i in 0..layers.len() {
        for j in 0..layers[i].cells.len() {
            let cell = &layers[i].cells[j];
            if matches!(cell.typ, CellType::Input | CellType::Output) {
                let cell_index = QCACellIndex::new(i, j);
                simulation_data
                    .cells_data
                    .push(QCACellData::new(cell_index.clone(), num_samples));
                simulation_data
                    .metadata
                    .stored_cells
                    .push(cell_index.clone());
            }
        }
    }

    debug!("Simulation model: {:?}", sim_model.get_name());
    debug!("Total iterations: {:?}", num_samples);

    sim_model.initiate(Box::new(layers.clone()), architectures.clone());

    let update_order = model_settings.get_update_order();
    let update_seed = model_settings.get_update_seed();
    let mut update_indices: Vec<QCACellIndex> = (0..layers.len())
        .flat_map(|l| (0..layers[l].cells.len()).map(move |c| QCACellIndex::new(l, c)))
        .collect();

    let mut simulated_samples: usize = 0;
    let mut convergence = QCAConvergenceReport {
        max_iterations: model_settings.get_max_iterations(),
        ..Default::default()
    };
    let mut previous_clock: Option<[f64; 4]> = None;
    // State energy margins of the stored cells (models that report them).
    let mut state_margins: Vec<Vec<f64>> = simulation_data
        .cells_data
        .iter()
        .map(|_| Vec::with_capacity(num_samples))
        .collect();
    let mut has_state_margins = false;
    for i in 0..num_samples {
        if check_cancelled(cancel_rx) {
            debug!("Simulation canceled");
            break;
        }
        debug!("Simulation iteration {:?}", simulated_samples);
        send_progress(
            SimulationProgress::Running {
                current_sample: i,
                total_samples: num_samples,
            },
            &progress_tx,
        );

        let clock_states = clock_iter.next().unwrap();
        let input_states = input_iter.next().unwrap();

        trace!("Clock states: {:?}", clock_states);
        trace!("Input states: {:?}", input_states);

        // Quasi-static sub-steps between the previous and this sample (not
        // recorded): the clock moves in small steps, and the cells relax
        // after each, so that the self-consistent solution is continued
        // adiabatically instead of jumping to a distant one.
        let substeps = model_settings.get_time_substeps().max(1);
        let substep_clocks: Vec<[f64; 4]> = match previous_clock {
            Some(previous) if substeps > 1 => (1..substeps)
                .map(|k| {
                    let t = k as f64 / substeps as f64;
                    std::array::from_fn(|z| previous[z] + (clock_states[z] - previous[z]) * t)
                })
                .collect(),
            _ => vec![],
        };
        previous_clock = Some(clock_states);
        let num_steps = substep_clocks.len() + 1;
        for (step, substep_clock) in substep_clocks
            .iter()
            .chain(std::iter::once(&clock_states))
            .enumerate()
        {
            let is_final_step = step + 1 == num_steps;
            let mut stable = false;
            let mut j = 0;
            while !stable && j < model_settings.get_max_iterations() {
                stable = true;

                sim_model.pre_calculate(substep_clock, &input_states);

                match update_order {
                    UpdateOrder::Reverse => update_indices.reverse(),
                    UpdateOrder::Random => shuffle(
                        &mut update_indices,
                        update_seed ^ ((i as u64) << 24) ^ (j as u64),
                    ),
                    _ => {}
                }
                let all = if update_order == UpdateOrder::Simultaneous {
                    sim_model.calculate_all(&update_indices)
                } else {
                    None
                };
                match all {
                    Some(all_stable) => stable &= all_stable,
                    None => {
                        for index in &update_indices {
                            stable &= sim_model.calculate(index.clone());
                        }
                    }
                }
                if matches!(update_order, UpdateOrder::Reverse | UpdateOrder::Random) {
                    update_indices.sort();
                }

                j += 1;
            }

            convergence.total_iterations += j;
            convergence.most_iterations = convergence.most_iterations.max(j);
            if !is_final_step {
                // An intermediate sub-step: not recorded, but a sub-step that
                // did not converge makes the continuation (and so the
                // recorded sample) unreliable.
                if !stable {
                    if convergence.unconverged_substeps == 0 {
                        warn!(
                            "A sub-step of sample {} did not converge within {} iterations",
                            i,
                            model_settings.get_max_iterations()
                        );
                        convergence.first_unconverged_substep_sample = Some(i);
                    }
                    convergence.unconverged_substeps += 1;
                }
                continue;
            }
            if !stable {
                if convergence.unconverged_samples == 0 {
                    warn!(
                        "Sample {} did not converge within {} iterations",
                        i,
                        model_settings.get_max_iterations()
                    );
                    convergence.first_unconverged_sample = Some(i);
                }
                convergence.unconverged_samples += 1;
            }
        }

        simulation_data
            .clock_data
            .iter_mut()
            .enumerate()
            .for_each(|(i, clock_data)| {
                clock_data.push(clock_states[i]);
            });

        for (cell_data, margins) in simulation_data.cells_data.iter().zip(&mut state_margins) {
            let margin = sim_model.get_state_energy_margin(&cell_data.index);
            has_state_margins |= margin.is_some();
            margins.push(margin.unwrap_or(f64::NAN));
        }
        simulation_data.cells_data.iter_mut().for_each(|cell_data| {
            let distribution = sim_model.get_states(&cell_data.index);
            let polarization = dot_probability_distribution_to_polarization(&distribution);
            for p in polarization {
                cell_data.data.push(p);
            }
        });
        simulated_samples += 1;
    }
    send_progress(SimulationProgress::Deinitializng, &progress_tx);
    simulation_data.energy = sim_model.get_energy_report();
    if has_state_margins {
        simulation_data.state_energy_margins = Some(
            simulation_data
                .cells_data
                .iter()
                .zip(state_margins)
                .map(|(cell_data, margins)| QCACellStateMargins {
                    index: cell_data.index.clone(),
                    margins,
                })
                .collect(),
        );
    }
    convergence.warnings = sim_model.get_warnings();
    simulation_data.metadata.convergence = Some(convergence);
    simulation_data.metadata.duration = Local::now() - simulation_data.metadata.start_time;
    simulation_data.metadata.num_samples = simulated_samples;

    info!("Simulation complete");
    debug!("Duration: {:?}", simulation_data.metadata.duration);
    debug!(
        "Number of samples: {}",
        simulation_data.metadata.num_samples
    );

    simulation_data
}

pub fn run_simulation(
    sim_model: Box<dyn SimulationModelTrait>,
    layers: Vec<QCALayer>,
    architectures: HashMap<String, QCACellArchitecture>,
    custom_input_sequence: Option<Vec<Vec<usize>>>,
) -> QCASimulationData {
    run_simulation_internal(
        sim_model,
        layers,
        architectures,
        custom_input_sequence,
        None,
        &mut None,
    )
}

pub fn run_simulation_async(
    sim_model: Box<dyn SimulationModelTrait>,
    layers: Vec<QCALayer>,
    architectures: HashMap<String, QCACellArchitecture>,
    custom_input_sequence: Option<Vec<Vec<usize>>>,
) -> (
    JoinHandle<QCASimulationData>,
    Receiver<SimulationProgress>,
    oneshot::Sender<SimulationCancelRequest>,
) {
    let (progress_tx, progress_rx) = mpsc::channel::<SimulationProgress>();
    let (cancel_tx, cancel_rx) = oneshot::channel::<SimulationCancelRequest>();
    let thread_handler = std::thread::spawn(move || {
        return run_simulation_internal(
            sim_model,
            layers,
            architectures,
            custom_input_sequence,
            Some(progress_tx),
            &mut Some(cancel_rx),
        );
    });

    (thread_handler, progress_rx, cancel_tx)
}

pub fn get_num_inputs(layers: &Vec<QCALayer>) -> usize {
    layers
        .iter()
        .map(|layer| {
            layer
                .cells
                .iter()
                .filter(|c| c.typ == CellType::Input)
                .count()
        })
        .sum()
}

pub fn get_num_samples(
    sim_model: &Box<dyn SimulationModelTrait>,
    layers: &Vec<QCALayer>,
    architectures: &HashMap<String, QCACellArchitecture>,
    custom_input_sequence: Option<Vec<Vec<usize>>>,
) -> usize {
    let architecture = architectures.get(&layers[0].cell_architecture_id).unwrap();
    let polarization_n = architecture.dot_count / 4;
    let clock_generator_settings = sim_model.get_clock_generator_settings();

    let num_inputs = get_num_inputs(layers);

    let input_generator = CellInputGenerator::new(CellInputConfig {
        num_inputs,
        num_samples_per_combination: clock_generator_settings.get_samples_per_input(),
        num_polarization: polarization_n as usize,
        extra_clock_periods: clock_generator_settings.get_extra_periods(),
        custom_sequence: custom_input_sequence,
    });

    input_generator.num_samples()
}

/// Reproducible Fisher-Yates shuffle with a xorshift64* generator.
fn shuffle<T>(items: &mut [T], seed: u64) {
    let mut state = seed ^ 0x9E37_79B9_7F4A_7C15;
    if state == 0 {
        state = 1;
    }
    for k in (1..items.len()).rev() {
        state ^= state >> 12;
        state ^= state << 25;
        state ^= state >> 27;
        let r = state.wrapping_mul(0x2545_F491_4F6C_DD1D);
        items.swap(k, (r % (k as u64 + 1)) as usize);
    }
}
