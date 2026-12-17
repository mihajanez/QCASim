use crate::design::file::QCADesign;
use crate::objects::cell::QCACellIndex;
use crate::simulation::file::QCASimulationData;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::fmt;

#[derive(Serialize, Deserialize)]
pub struct TruthTable {
    pub entries: Vec<(String, Vec<Option<char>>)>,
}

impl fmt::Display for TruthTable {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let max_len = self.entries.iter().map(|(_, x)| x.len()).max().unwrap();
        for entry in &self.entries {
            f.write_str(entry.0.as_str())?;
            f.write_str("\t")?;
        }
        for i in 0..max_len {
            f.write_str("\n")?;
            for entry in &self.entries {
                let mut value = None;
                if let Some(v) = entry.1.get(i) {
                    value = *v;
                }
                match value {
                    None => {
                        f.write_str("NaN")?;
                    }
                    Some(value) => {
                        f.write_str(value.to_string().as_str())?;
                    }
                }
                f.write_str("\t")?;
            }
        }
        Ok(())
    }
}

#[derive(Debug)]
struct ClockRegion {
    start: usize,
    end: usize,
}

fn generate_clock_regions(
    clock_data: &[Vec<f64>; 4],
    clock_threshold: f64,
) -> [Vec<ClockRegion>; 4] {
    std::array::from_fn(|i| {
        let clock_data = &clock_data[i];

        let clock_high = clock_data
            .iter()
            .max_by(|a, b| a.partial_cmp(b).unwrap())
            .unwrap();
        let clock_low = clock_data
            .iter()
            .min_by(|a, b| a.partial_cmp(b).unwrap())
            .unwrap();
        let clock_high_threshold = clock_high - (clock_high - clock_low) * clock_threshold;

        let mut clock_regions = Vec::<ClockRegion>::new();
        let mut current_clock_region: Option<ClockRegion> = None;
        for (i, value) in clock_data.iter().enumerate() {
            if *value > clock_high_threshold {
                match current_clock_region {
                    None => current_clock_region = Some(ClockRegion { start: i, end: i }),
                    Some(ref mut region) => region.end = i,
                }
            } else if let Some(region) = current_clock_region {
                clock_regions.push(region);
                current_clock_region = None;
            }
        }
        if let Some(region) = current_clock_region {
            clock_regions.push(region);
        }

        clock_regions
    })
}

/// `run_simulation_internal` (qca-core::simulation) holds each real input
/// combination steady for `num_cycles` full clock rotations before advancing
/// to the next one - giving models with only local/neighborhood cell
/// interactions (e.g. Bistable) enough clock cycles for a change to
/// physically ripple down a multi-cell-zone wire before the input moves on.
/// So `clock_regions[i]` contains `num_combinations * num_cycles` real
/// regions (`num_combinations` distinct input combinations, `num_cycles`
/// repeats of each), followed by `polarization_n * extra_periods` trailing
/// settling regions where the input is held at zero (see
/// CellInputGenerator) - neither the cycle repeats nor the settling tail
/// are a distinct input combination, so a generated truth table should
/// collapse each combination's `num_cycles` repeats into a single row (its
/// *last*, most-settled repeat) rather than a row apiece, and never grow
/// rows for the settling tail at all.
///
/// Returns `(num_combinations, num_cycles)`, or None if this can't be
/// determined (e.g. an old file with no recorded model selection), in which
/// case the caller should show every detected cycle as its own row rather
/// than silently guessing.
fn combination_grouping(design: &QCADesign) -> Option<(usize, usize)> {
    let model_id = design
        .simulation_settings
        .selected_simulation_model_id
        .as_ref()?;
    let clock_generator_settings = &design
        .simulation_settings
        .simulation_model_settings
        .get(model_id)?
        .clock_generator_settings;
    let num_cycles = clock_generator_settings.get("num_cycles")?.as_u64()? as usize;

    design.polarization_count()?;

    // Each input takes the values of the design's logic modality (every
    // state of the cell for designs without one), see prepare_simulation.
    let num_combinations = if design.simulation_settings.use_custom_input_sequence {
        design.simulation_settings.custom_input_sequence.len()
    } else {
        let num_inputs = crate::simulation::get_num_inputs(&design.layers);
        design.num_input_states().pow(num_inputs as u32)
    };

    Some((num_combinations, num_cycles.max(1)))
}

fn clean_clock_regions(clock_regions: &mut [Vec<ClockRegion>; 4]) {
    for i in (0..4).rev() {
        for j in (0..i).rev() {
            let (left, right) = clock_regions.split_at_mut(i);
            let current_clock = &mut right[0];
            let other_clock = &left[j];

            if !current_clock.is_empty()
                && !other_clock.is_empty()
                && current_clock[0].start < other_clock[0].start
            {
                current_clock.remove(0);
            }
        }
    }
}

fn generate_logical_value(
    cell_data: &[f64],
    clock_region: &ClockRegion,
    polarization_count: u8,
    logical_threshold: f64,
    value_threshold: f64,
) -> Option<char> {
    let polarization_high = 1f64 - (2f64 * logical_threshold);
    let polarization_low = -1f64 + (2f64 * logical_threshold);
    let clock_region_len = clock_region.end - clock_region.start;

    let data_slice = &cell_data[clock_region.start * polarization_count as usize
        ..clock_region.end * polarization_count as usize];

    (0..data_slice.len())
        .step_by(polarization_count as usize)
        .into_iter()
        .map(|i| match polarization_count {
            1 => {
                let value = data_slice[i];
                if value > polarization_high {
                    Some('B')
                } else if value < polarization_low {
                    Some('A')
                } else {
                    None
                }
            }
            2 => {
                let value_a = data_slice[i];
                let value_b = data_slice[i + 1];
                if value_a > polarization_high {
                    Some('B')
                } else if value_a < polarization_low {
                    Some('A')
                } else if value_b > polarization_high {
                    Some('C')
                } else if value_b < polarization_low {
                    Some('D')
                } else {
                    None
                }
            }
            _ => panic!("Invalid polarization count"),
        })
        .fold(HashMap::new(), |mut acc, item| {
            *acc.entry(item).or_insert(0) += 1;
            acc
        })
        .into_iter()
        .max_by_key(|(_, count)| *count)
        .map(|(val, count)| {
            let partial = count as f64 / clock_region_len as f64;
            if partial >= value_threshold {
                val
            } else {
                None
            }
        })?
}

/// Visits every row of every cell: `row` gets the cell's simulated
/// polarizations, the clock region the row is read from (`None` for rows
/// without one, e.g. a delayed output after the last region) and the
/// cell's number of polarization components. Rows are formed as in
/// [`generate_truth_table`].
fn map_cell_rows<T>(
    design: &QCADesign,
    simulation: &QCASimulationData,
    cells: &[QCACellIndex],
    cell_clock_delay: &HashMap<QCACellIndex, usize>,
    clock_threshold: f64,
    row: impl Fn(&[f64], Option<&ClockRegion>, u8) -> T,
) -> Vec<(String, Vec<T>)> {
    let mut clock_regions = generate_clock_regions(&simulation.clock_data, clock_threshold);
    clean_clock_regions(&mut clock_regions);

    let grouping = combination_grouping(design);

    cells
        .iter()
        .filter_map(|cell| {
            // `cells` is supplied by the caller (e.g. a UI selection made
            // against a possibly different design/simulation than the one
            // passed in here) and is not guaranteed to reference cells that
            // actually exist in `design`/`simulation`. Skip anything that
            // doesn't resolve instead of panicking - across the Tauri IPC
            // boundary a panic here aborts the whole app rather than just
            // failing the one request.
            let cell_data = simulation
                .cells_data
                .iter()
                .find(|cell_data| cell_data.index.eq(cell))?;

            let layer = design.layers.get(cell.layer)?;
            let design_cell = layer.cells.get(cell.cell)?;

            let clock_phase_shift = design_cell.clock_phase_shift;
            let clock_index = (clock_phase_shift / 90f64).round() as usize % 4;

            let clock_skip_cycles = *cell_clock_delay.get(cell).unwrap_or(&0);

            let polarization_count = design
                .cell_architectures
                .get(&layer.cell_architecture_id)?
                .dot_count
                / 4;
            let regions: Vec<&ClockRegion> = clock_regions[clock_index]
                .iter()
                .skip(clock_skip_cycles)
                .collect();

            // Collapse each combination's `num_cycles` repeated clock
            // regions into a single row - its last (most-settled) repeat -
            // and drop the trailing settling-cycle regions entirely (see
            // combination_grouping). Skip first, chunk after: a cell with a
            // large clock_skip_cycles delay still needs its full share of
            // clock_regions to skip through before grouping, or it would be
            // starved of real data instead of just losing the settling tail.
            let row_regions: Vec<Option<&ClockRegion>> = match grouping {
                Some((num_combinations, num_cycles)) => {
                    let mut rows: Vec<Option<&ClockRegion>> = regions
                        .chunks(num_cycles)
                        .map(|chunk| chunk.last().copied())
                        .collect();
                    rows.truncate(num_combinations);
                    while rows.len() < num_combinations {
                        rows.push(None);
                    }
                    rows
                }
                None => regions.into_iter().map(Some).collect(),
            };
            let values = row_regions
                .into_iter()
                .map(|region| row(cell_data.data.as_slice(), region, polarization_count))
                .collect();

            let cell_label = if let Some(label) = &design_cell.label {
                label.clone()
            } else {
                cell.to_string()
            };

            Some((cell_label, values))
        })
        .collect()
}

pub fn generate_truth_table(
    design: &QCADesign,
    simulation: &QCASimulationData,
    cells: &Vec<QCACellIndex>,
    cell_clock_delay: HashMap<QCACellIndex, usize>,
    clock_threshold: f64,
    logical_threshold: f64,
    value_threshold: f64,
) -> TruthTable {
    // Designs that select a logic modality get their cell states read in it
    // (ternary: D is shown as C, binary: C and D are not a value); older
    // designs keep the raw states.
    let modality = design.simulation_settings.logic_modality;
    let entries = map_cell_rows(
        design,
        simulation,
        cells,
        &cell_clock_delay,
        clock_threshold,
        |data, region, polarization_count| {
            let value = region.and_then(|region| {
                generate_logical_value(
                    data,
                    region,
                    polarization_count,
                    logical_threshold,
                    value_threshold,
                )
            });
            match modality {
                Some(modality) => modality.normalize(value),
                None => value,
            }
        },
    );
    TruthTable { entries }
}

/// How firmly a row of a cell holds its logic value.
#[derive(Serialize, Deserialize, Clone, Copy, Debug, PartialEq)]
pub struct RowMargin {
    /// Polarization margin: the polarization component of the cell's best
    /// logic state that is exceeded in the fraction `value_threshold` of the
    /// samples of the clock region, minus the polarization a sample needs
    /// to count for that state (1 - 2 * logical threshold). Negative when the
    /// cell does not hold a logic value firmly enough to be read.
    pub polarization: f64,
    /// Smallest energy margin of the region's samples (meV): the energy of the
    /// lowest charge configuration of another logic state above that of the
    /// cell's state, in the field of the neighbouring cells; negative when
    /// the neighbours favour another state (models that report it).
    pub energy: Option<f64>,
}

/// Signed polarization component towards each logic state: A = -P1,
/// B = +P1, C = +P2, D = -P2.
fn state_components(sample: &[f64]) -> Vec<f64> {
    match sample {
        [p1] => vec![-p1, *p1],
        [p1, p2, ..] => vec![-p1, *p1, *p2, -p2],
        _ => vec![],
    }
}

fn polarization_margin(
    data: &[f64],
    region: &ClockRegion,
    polarization_count: u8,
    logical_threshold: f64,
    value_threshold: f64,
) -> f64 {
    let pc = polarization_count as usize;
    let slice = &data[region.start * pc..(region.end * pc).min(data.len())];
    let samples: Vec<&[f64]> = slice.chunks(pc).filter(|c| c.len() == pc).collect();
    if samples.is_empty() {
        return f64::NEG_INFINITY;
    }
    let required = 1.0 - 2.0 * logical_threshold;
    let num_states = state_components(samples[0]).len();
    (0..num_states)
        .map(|state| {
            let mut values: Vec<f64> = samples.iter().map(|s| state_components(s)[state]).collect();
            values.sort_by(|a, b| b.total_cmp(a));
            // The value reached by at least `value_threshold` of the samples.
            let k =
                ((value_threshold * values.len() as f64).ceil() as usize).clamp(1, values.len());
            values[k - 1] - required
        })
        .fold(f64::NEG_INFINITY, f64::max)
}

/// Polarization and energy margins of every row of the given cells, in the
/// rows of [`generate_truth_table`].
pub fn generate_row_margins(
    design: &QCADesign,
    simulation: &QCASimulationData,
    cells: &[QCACellIndex],
    cell_clock_delay: &HashMap<QCACellIndex, usize>,
    clock_threshold: f64,
    logical_threshold: f64,
    value_threshold: f64,
) -> Vec<(String, Vec<Option<RowMargin>>)> {
    let energy_by_cell: HashMap<&QCACellIndex, &Vec<f64>> = simulation
        .state_energy_margins
        .iter()
        .flatten()
        .map(|m| (&m.index, &m.margins))
        .collect();
    cells
        .iter()
        .flat_map(|cell| {
            let energy = energy_by_cell.get(cell).copied();
            map_cell_rows(
                design,
                simulation,
                std::slice::from_ref(cell),
                cell_clock_delay,
                clock_threshold,
                |data, region, polarization_count| {
                    let region = region?;
                    Some(RowMargin {
                        polarization: polarization_margin(
                            data,
                            region,
                            polarization_count,
                            logical_threshold,
                            value_threshold,
                        ),
                        energy: energy.and_then(|margins| {
                            margins
                                .get(region.start..region.end.min(margins.len()))
                                .and_then(|values| {
                                    values
                                        .iter()
                                        .copied()
                                        .filter(|v| v.is_finite())
                                        .reduce(f64::min)
                                })
                        }),
                    })
                },
            )
        })
        .collect()
}
