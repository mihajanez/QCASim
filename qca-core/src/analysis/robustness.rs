//! Robustness analysis: sweeps one or two design/model parameters, simulates
//! every resulting design variant and scores each variant's truth table
//! against the expected logic behaviour.
//!
//! This is a native port of the QCASim `scripts/` pipeline
//! (`gen_designs.py` -> `run_sim.py` -> `analyze_truth.py`). It is the single
//! implementation behind the QCAForge **Robustness** view and the
//! `qca-sim robustness` command. Generated `.qcd`/`.qcs` files use the same
//! `<name>_<x>_<y>` naming as the scripts, so they stay usable there.
//!
//! Because the variants of a sweep are independent, a sweep can be split into
//! slices ([`SweepSlice`]) that run as separate processes, e.g. the tasks of a
//! Slurm job array, and whose partial run files are combined afterwards with
//! [`merge_runs`].

use crate::analysis::fsm::{CompiledFsm, FsmSpec};
use crate::analysis::truth_table::{generate_row_margins, generate_truth_table};
use crate::design::file::QCADesign;
use crate::design::geometry::{check_dot_geometry, DEFAULT_MIN_DOT_CLEARANCE};
use crate::objects::cell::{polarization_to_dot_probability_distribution, CellType, QCACellIndex};
use crate::objects::modality::LogicModality;
use crate::simulation::file::{write_to_file, QCASimulationData};
use crate::simulation::models::{create_sim_model, prepare_simulation};
use crate::simulation::settings::{InputDescriptor, OptionsEntry};
use crate::simulation::{run_simulation_async, SimulationCancelRequest, SimulationProgress};
use serde::{Deserialize, Serialize};
use serde_json::Value;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::File;
use std::path::PathBuf;
use std::str::FromStr;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::mpsc::{self, RecvTimeoutError};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

/// Default upper bound on the number of points of one sweep (the limit the
/// desktop application applies; headless runs may raise it).
pub const DEFAULT_MAX_SWEEP_POINTS: usize = 10_000;
const PROGRESS_INTERVAL: Duration = Duration::from_millis(200);

/// Identifier of the robustness run file format.
pub const ROBUSTNESS_RUN_FORMAT: &str = "qcaforge-robustness-analysis";
/// Version of the robustness run file format.
pub const ROBUSTNESS_RUN_VERSION: u32 = 1;

// ---------------------------------------------------------------------------
// Sweep parameters
// ---------------------------------------------------------------------------

/// A sweepable parameter, addressed by the same ids the model parameter
/// export and the Python scripts (`model_params.py`) use:
/// `geometry.cell_size`, `geometry.dot_radius`, `geometry.dot_diameter`,
/// `geometry.layer_z:<layer>`, `geometry.cell_offset_x:<label>`,
/// `geometry.cell_offset_y:<label>`, `model.<key>` and `clock.<key>`.
#[derive(Clone, Debug, PartialEq)]
enum SweepTarget {
    CellSize,
    DotRadius,
    DotDiameter,
    LayerZ(usize),
    CellOffset {
        label: String,
        axis: usize,
    },
    Model(String),
    Clock(String),
    /// Random fabrication defects of the simulated cells (Monte Carlo).
    Defect(DefectKind),
    /// One defective normal cell, by its position in the list of normal
    /// cells (`defects.cell`; -1: none), or a second, missing one
    /// (`defects.cell2`), for the exhaustive enumeration of single and
    /// double defects.
    DefectCell(u8),
    /// What happens to the `defects.cell` cell: 0 missing, 1 to 4 stuck at
    /// A, B, C or D (`defects.kind`).
    DefectType,
}

/// Names of the values of `defects.kind`.
pub const DEFECT_TYPE_NAMES: [&str; 5] = [
    "missing",
    "stuck at A",
    "stuck at B",
    "stuck at C",
    "stuck at D",
];

/// A normal cell that `defects.cell` can make defective.
#[derive(Serialize, Deserialize, Clone, Debug, PartialEq)]
pub struct DefectCellInfo {
    /// Value of `defects.cell` that selects the cell.
    pub ordinal: usize,
    pub index: QCACellIndex,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub label: Option<String>,
    pub position: [f64; 2],
}

/// The normal cells of a design, in layer and cell order: the cells that
/// `defects.cell` and `defects.cell2` select (inputs, outputs and fixed
/// cells model the environment and the observation of the circuit).
pub fn defect_cells(design: &QCADesign) -> Vec<DefectCellInfo> {
    let mut cells = Vec::new();
    for (l, layer) in design.layers.iter().enumerate() {
        for (c, cell) in layer.cells.iter().enumerate() {
            if cell.typ == CellType::Normal {
                cells.push(DefectCellInfo {
                    ordinal: cells.len(),
                    index: QCACellIndex::new(l, c),
                    label: cell.label.clone(),
                    position: cell.position,
                });
            }
        }
    }
    cells
}

/// Random defects applied to the normal and output cells of a variant; the
/// input and fixed cells, which model the circuit's environment, stay in
/// place. Every cell draws its own random numbers from the sample seed, so
/// that a sample keeps its pattern of defects when their size is swept
/// (common random numbers: smooth failure curves).
#[derive(Clone, Copy, Debug, PartialEq)]
enum DefectKind {
    /// Standard deviation [nm] of a Gaussian displacement in each of x and y.
    Displacement,
    /// Standard deviation [degrees] of a Gaussian rotation.
    Rotation,
    /// Probability that a normal cell is missing.
    Missing,
    /// Index of the Monte Carlo sample (the seed of its random numbers).
    Seed,
}

impl FromStr for SweepTarget {
    type Err = String;

    fn from_str(id: &str) -> Result<Self, Self::Err> {
        let invalid = || format!("Unknown parameter '{}'", id);
        let (group, name) = id.split_once('.').ok_or_else(invalid)?;
        match group {
            "model" if !name.is_empty() => Ok(SweepTarget::Model(name.to_string())),
            "clock" if !name.is_empty() => Ok(SweepTarget::Clock(name.to_string())),
            "defects" => match name {
                "displacement" => Ok(SweepTarget::Defect(DefectKind::Displacement)),
                "rotation" => Ok(SweepTarget::Defect(DefectKind::Rotation)),
                "missing" => Ok(SweepTarget::Defect(DefectKind::Missing)),
                "seed" => Ok(SweepTarget::Defect(DefectKind::Seed)),
                "cell" => Ok(SweepTarget::DefectCell(0)),
                "cell2" => Ok(SweepTarget::DefectCell(1)),
                "kind" => Ok(SweepTarget::DefectType),
                _ => Err(invalid()),
            },
            "geometry" => {
                let (name, arg) = match name.split_once(':') {
                    Some((name, arg)) => (name, Some(arg)),
                    None => (name, None),
                };
                match (name, arg) {
                    ("cell_size", None) => Ok(SweepTarget::CellSize),
                    ("dot_radius", None) => Ok(SweepTarget::DotRadius),
                    ("dot_diameter", None) => Ok(SweepTarget::DotDiameter),
                    ("layer_z", Some(layer)) => layer
                        .parse()
                        .map(SweepTarget::LayerZ)
                        .map_err(|_| invalid()),
                    ("cell_offset_x", Some(label)) if !label.is_empty() => {
                        Ok(SweepTarget::CellOffset {
                            label: label.to_string(),
                            axis: 0,
                        })
                    }
                    ("cell_offset_y", Some(label)) if !label.is_empty() => {
                        Ok(SweepTarget::CellOffset {
                            label: label.to_string(),
                            axis: 1,
                        })
                    }
                    _ => Err(invalid()),
                }
            }
            _ => Err(invalid()),
        }
    }
}

fn used_architecture_ids(design: &QCADesign) -> Vec<String> {
    let mut ids: Vec<String> = Vec::new();
    for layer in &design.layers {
        if !ids.contains(&layer.cell_architecture_id) {
            ids.push(layer.cell_architecture_id.clone());
        }
    }
    ids
}

fn selected_model_id(design: &QCADesign) -> Result<String, String> {
    design
        .simulation_settings
        .selected_simulation_model_id
        .clone()
        .ok_or_else(|| "No simulation model is selected".to_string())
}

fn settings_object<'a>(
    design: &'a mut QCADesign,
    clock: bool,
) -> Result<&'a mut serde_json::Map<String, Value>, String> {
    let model_id = selected_model_id(design)?;
    let settings = design
        .simulation_settings
        .simulation_model_settings
        .get_mut(&model_id)
        .ok_or_else(|| format!("Design has no settings for model '{}'", model_id))?;
    let value = if clock {
        &mut settings.clock_generator_settings
    } else {
        &mut settings.model_settings
    };
    value
        .as_object_mut()
        .ok_or_else(|| "Model settings are not an object".to_string())
}

/// Whether a model/clock option only accepts whole numbers (serde would
/// reject e.g. `1.0` for a `usize` field).
fn is_whole_number_option(model_id: &str, key: &str, clock: bool) -> bool {
    let Some(model) = create_sim_model(model_id) else {
        return false;
    };
    let options = if clock {
        model.get_clock_generator_options_list()
    } else {
        model.get_model_options_list()
    };
    options.iter().any(|option| match option {
        OptionsEntry::Input {
            unique_id,
            descriptor: InputDescriptor::NumberInput { whole_num, .. },
            ..
        } => unique_id == key && *whole_num,
        _ => false,
    })
}

/// Default value of a numeric model or clock-generator setting.
fn model_default(model_id: &str, key: &str, clock: bool) -> Option<f64> {
    let model = create_sim_model(model_id)?;
    let json = if clock {
        model.serialize_clock_generator_settings().ok()?
    } else {
        model.serialize_model_settings().ok()?
    };
    serde_json::from_str::<Value>(&json)
        .ok()?
        .get(key)?
        .as_f64()
}

fn get_parameter(design: &QCADesign, target: &SweepTarget) -> Result<f64, String> {
    let first_architecture = || {
        design
            .layers
            .first()
            .and_then(|layer| design.cell_architectures.get(&layer.cell_architecture_id))
            .ok_or_else(|| "Design has no layers or cell architectures".to_string())
    };
    match target {
        SweepTarget::CellSize => Ok(first_architecture()?.side_length),
        SweepTarget::DotRadius => {
            let [x, y] = *first_architecture()?
                .dot_positions
                .first()
                .ok_or("Cell architecture has no dots")?;
            Ok(x.hypot(y))
        }
        SweepTarget::DotDiameter => Ok(first_architecture()?.dot_diameter),
        SweepTarget::LayerZ(layer) => design
            .layers
            .get(*layer)
            .map(|layer| layer.z_position)
            .ok_or_else(|| format!("Layer {} does not exist", layer)),
        SweepTarget::CellOffset { .. } | SweepTarget::Defect(_) | SweepTarget::DefectType => {
            Ok(0.0)
        }
        SweepTarget::DefectCell(_) => Ok(-1.0),
        SweepTarget::Model(key) | SweepTarget::Clock(key) => {
            let model_id = selected_model_id(design)?;
            let settings = design
                .simulation_settings
                .simulation_model_settings
                .get(&model_id)
                .ok_or_else(|| format!("Design has no settings for model '{}'", model_id))?;
            let values = if matches!(target, SweepTarget::Clock(_)) {
                &settings.clock_generator_settings
            } else {
                &settings.model_settings
            };
            values
                .get(key)
                .and_then(Value::as_f64)
                .or_else(|| model_default(&model_id, key, matches!(target, SweepTarget::Clock(_))))
                .ok_or_else(|| format!("Model has no numeric parameter '{}'", key))
        }
    }
}

fn set_parameter(design: &mut QCADesign, target: &SweepTarget, value: f64) -> Result<(), String> {
    match target {
        SweepTarget::CellSize => {
            let nominal = get_parameter(design, target)?;
            if nominal <= 0.0 {
                return Err("Cell size of the design must be positive".into());
            }
            let factor = value / nominal;
            for layer in &mut design.layers {
                for cell in &mut layer.cells {
                    cell.position = cell.position.map(|p| p * factor);
                }
            }
            for id in used_architecture_ids(design) {
                if let Some(architecture) = design.cell_architectures.get_mut(&id) {
                    architecture.side_length *= factor;
                }
            }
        }
        SweepTarget::DotRadius => {
            for id in used_architecture_ids(design) {
                if let Some(architecture) = design.cell_architectures.get_mut(&id) {
                    for position in &mut architecture.dot_positions {
                        let radius = position[0].hypot(position[1]);
                        if radius > 0.0 {
                            *position = position.map(|p| p * value / radius);
                        }
                    }
                }
            }
        }
        SweepTarget::DotDiameter => {
            for id in used_architecture_ids(design) {
                if let Some(architecture) = design.cell_architectures.get_mut(&id) {
                    architecture.dot_diameter = value;
                }
            }
        }
        SweepTarget::LayerZ(layer) => {
            design
                .layers
                .get_mut(*layer)
                .ok_or_else(|| format!("Layer {} does not exist", layer))?
                .z_position = value;
        }
        SweepTarget::CellOffset { label, axis } => {
            let mut found = false;
            for layer in &mut design.layers {
                for cell in &mut layer.cells {
                    if cell.label.as_deref() == Some(label.as_str()) {
                        cell.position[*axis] += value;
                        found = true;
                    }
                }
            }
            if !found {
                return Err(format!("No cell is labelled '{}'", label));
            }
        }
        // Applied together, after all other parameters (create_variant).
        SweepTarget::Defect(_) | SweepTarget::DefectCell(_) | SweepTarget::DefectType => {}
        SweepTarget::Model(key) | SweepTarget::Clock(key) => {
            let clock = matches!(target, SweepTarget::Clock(_));
            let model_id = selected_model_id(design)?;
            let whole_num = is_whole_number_option(&model_id, key, clock);
            let settings = settings_object(design, clock)?;
            // Settings saved before a parameter existed fall back to its default.
            if !settings.contains_key(key) && model_default(&model_id, key, clock).is_none() {
                return Err(format!("Model has no parameter '{}'", key));
            }
            let json_value = if whole_num {
                Value::from(value.round().max(0.0) as u64)
            } else {
                Value::from(value)
            };
            settings.insert(key.clone(), json_value);
        }
    }
    Ok(())
}

fn clone_design(design: &QCADesign) -> Result<QCADesign, String> {
    serde_json::to_value(design)
        .and_then(serde_json::from_value)
        .map_err(|e| format!("Could not copy design: {}", e))
}

/// Builds one design variant from the nominal design. Cell size is applied
/// first so that cell offsets are relative to the rescaled layout (the same
/// order `gen_designs.py` uses for its displacement sweep).
fn create_variant(
    nominal: &QCADesign,
    assignments: &[(&SweepTarget, f64)],
) -> Result<QCADesign, String> {
    let mut design = clone_design(nominal)?;
    let mut ordered: Vec<&(&SweepTarget, f64)> = assignments.iter().collect();
    ordered.sort_by_key(|(target, _)| **target != SweepTarget::CellSize);
    for (target, value) in &ordered {
        set_parameter(&mut design, target, *value)?;
    }
    let defect = |kind: DefectKind| {
        ordered
            .iter()
            .find(|(target, _)| **target == SweepTarget::Defect(kind))
            .map_or(0.0, |(_, value)| *value)
    };
    let value_of = |wanted: &SweepTarget, default: f64| {
        ordered
            .iter()
            .find(|(target, _)| *target == wanted)
            .map_or(default, |(_, value)| *value)
    };
    // Targeted defects: the cells are chosen on the variant before random
    // defects (which keep the cell indices until they remove cells).
    let candidates = defect_cells(&design);
    let mut remove: HashSet<(usize, usize)> = HashSet::new();
    let kind = value_of(&SweepTarget::DefectType, 0.0);
    for (slot, kind) in [(0u8, kind), (1u8, 0.0)] {
        let ordinal = value_of(&SweepTarget::DefectCell(slot), -1.0);
        if ordinal < -0.5 {
            continue;
        }
        let name = if slot == 0 {
            "defects.cell"
        } else {
            "defects.cell2"
        };
        if (ordinal - ordinal.round()).abs() > 1e-9 {
            return Err(format!("{} must be a whole number, not {}", name, ordinal));
        }
        let cell = candidates.get(ordinal.round() as usize).ok_or_else(|| {
            format!(
                "{} = {} does not exist: the design has {} normal cells (0 to {})",
                name,
                ordinal,
                candidates.len(),
                candidates.len() as i64 - 1
            )
        })?;
        let (l, c) = (cell.index.layer, cell.index.cell);
        match kind.round() as i64 {
            _ if (kind - kind.round()).abs() > 1e-9 || kind < -0.5 => {
                return Err(format!("defects.kind must be 0 to 4, not {}", kind));
            }
            0 => {
                remove.insert((l, c));
            }
            k @ 1..=4 => {
                let polarization_count = design
                    .cell_architectures
                    .get(&design.layers[l].cell_architecture_id)
                    .map_or(1, |a| (a.dot_count / 4) as usize);
                let polarization: Vec<f64> = match (k, polarization_count) {
                    (1, 1) => vec![-1.0],
                    (2, 1) => vec![1.0],
                    (1, _) => vec![-1.0, 0.0],
                    (2, _) => vec![1.0, 0.0],
                    (3, 2..) => vec![0.0, 1.0],
                    (4, 2..) => vec![0.0, -1.0],
                    _ => {
                        return Err(format!(
                            "A four-dot cell cannot be {}",
                            DEFECT_TYPE_NAMES[k as usize]
                        ))
                    }
                };
                let cell = &mut design.layers[l].cells[c];
                cell.typ = CellType::Fixed;
                cell.dot_probability_distribution =
                    polarization_to_dot_probability_distribution(&polarization);
            }
            _ => return Err(format!("defects.kind must be 0 to 4, not {}", kind)),
        }
    }
    apply_defects(
        &mut design,
        defect(DefectKind::Displacement),
        defect(DefectKind::Rotation),
        defect(DefectKind::Missing),
        defect(DefectKind::Seed),
        &remove,
    )?;
    Ok(design)
}

/// Uniform random number in (0, 1) for one cell and stream of a sample
/// (SplitMix64 of the combined indices).
fn defect_uniform(seed: u64, layer: usize, cell: usize, stream: u64) -> f64 {
    let mut z = seed
        .wrapping_mul(0x9E37_79B9_7F4A_7C15)
        .wrapping_add((layer as u64) << 40)
        .wrapping_add((cell as u64) << 8)
        .wrapping_add(stream);
    for _ in 0..2 {
        z = z.wrapping_add(0x9E37_79B9_7F4A_7C15);
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^= z >> 31;
    }
    ((z >> 11) as f64 + 0.5) / (1u64 << 53) as f64
}

/// Standard normal random number (Box-Muller) for one cell and stream.
fn defect_normal(seed: u64, layer: usize, cell: usize, stream: u64) -> f64 {
    let u1 = defect_uniform(seed, layer, cell, 2 * stream);
    let u2 = defect_uniform(seed, layer, cell, 2 * stream + 1);
    (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
}

/// Applies random defects (see `DefectKind`) to the normal and output cells.
fn apply_defects(
    design: &mut QCADesign,
    displacement: f64,
    rotation: f64,
    missing: f64,
    seed: f64,
    remove: &HashSet<(usize, usize)>,
) -> Result<(), String> {
    if displacement < 0.0 || rotation < 0.0 {
        return Err("Defect standard deviations must not be negative".into());
    }
    if !(0.0..=1.0).contains(&missing) {
        return Err("The probability of a missing cell must lie between 0 and 1".into());
    }
    if displacement == 0.0 && rotation == 0.0 && missing == 0.0 && remove.is_empty() {
        return Ok(());
    }
    let seed = seed.round().max(0.0) as u64;
    for (l, layer) in design.layers.iter_mut().enumerate() {
        let mut kept = Vec::with_capacity(layer.cells.len());
        for (c, mut cell) in std::mem::take(&mut layer.cells).into_iter().enumerate() {
            if remove.contains(&(l, c)) {
                continue;
            }
            if !matches!(cell.typ, CellType::Normal | CellType::Output) {
                kept.push(cell);
                continue;
            }
            if cell.typ == CellType::Normal
                && missing > 0.0
                && defect_uniform(seed, l, c, 100) < missing
            {
                continue;
            }
            cell.position[0] += displacement * defect_normal(seed, l, c, 0);
            cell.position[1] += displacement * defect_normal(seed, l, c, 1);
            cell.rotation += rotation * defect_normal(seed, l, c, 2);
            kept.push(cell);
        }
        layer.cells = kept;
    }
    Ok(())
}

// ---------------------------------------------------------------------------
// Truth tables and expected behaviour
// ---------------------------------------------------------------------------

#[derive(Serialize, Deserialize, Clone, Debug, PartialEq)]
pub struct TruthTableData {
    /// Row-major logic values, one column per stored (input/output) cell.
    pub rows: Vec<Vec<Option<char>>>,
}

#[derive(Deserialize, Serialize, Clone, Copy, Debug, PartialEq)]
#[serde(rename_all = "snake_case")]
pub enum ExpectedBehavior {
    /// Compare output cells against the nominal (unmodified) design.
    Reference,
    Wire,
    Inverter,
    Majority,
    MemoryCell,
    Flipflop1,
    /// Ternary toggle flip-flop with synchronous reset (columns T, R, Q); scored sequentially:
    /// R = -1 (A) resets Q to -1, otherwise (R = +1) T = -1 holds, T = +1 toggles and T = 0 clears Q to 0.
    TernaryFlipflop,
    /// A finite-state machine given in the configuration (`fsm`), see
    /// [`crate::analysis::fsm`].
    Fsm,
}

/// `analyze_truth.py`'s `_equivariance`: in ternary logic the states C and D
/// are the same value.
fn equivalent(value: char) -> char {
    if value == 'D' {
        'C'
    } else {
        value
    }
}

fn same_state(a: Option<char>, b: Option<char>) -> bool {
    LogicModality::Ternary.same_state(a, b)
}

/// Polarization vector (P1, P2) of a logic value: A = (-1, 0), B = (+1, 0),
/// C = (0, +1), D = (0, -1).
fn state_vector(value: char) -> (i32, i32) {
    match value {
        'A' => (-1, 0),
        'B' => (1, 0),
        'C' => (0, 1),
        'D' => (0, -1),
        _ => (0, 0),
    }
}

/// Majority of three logic values: two equal inputs win. Three different
/// inputs give C (logic 0) in ternary logic, as in analyze_truth.py; in
/// quaternary logic the dominant component of the summed polarization
/// vectors decides (e.g. A, B, C gives C and A, C, D gives A).
fn expected_majority_in(modality: LogicModality, x: char, y: char, z: char) -> Option<char> {
    if x == y || x == z {
        return Some(x);
    }
    if y == z {
        return Some(y);
    }
    match modality {
        LogicModality::Quaternary => {
            let (p1, p2) = [x, y, z]
                .iter()
                .map(|v| state_vector(*v))
                .fold((0, 0), |(a, b), (c, d)| (a + c, b + d));
            if p1.abs() > p2.abs() {
                Some(if p1 > 0 { 'B' } else { 'A' })
            } else if p2.abs() > p1.abs() {
                Some(if p2 > 0 { 'C' } else { 'D' })
            } else {
                None
            }
        }
        _ => Some('C'),
    }
}

fn expected_flipflop1(g1: char, flip: char) -> char {
    match (g1, flip) {
        ('B', 'A') => 'B',
        ('C', 'B') | ('C', 'C') => 'C',
        _ => 'A',
    }
}

impl ExpectedBehavior {
    /// Checks that the stored cell count matches what the comparison expects.
    fn validate_columns(&self, columns: usize) -> Result<(), String> {
        let ok = match self {
            ExpectedBehavior::Reference | ExpectedBehavior::Fsm => columns >= 1,
            ExpectedBehavior::Wire | ExpectedBehavior::Inverter => columns >= 2,
            ExpectedBehavior::Majority => columns == 4,
            ExpectedBehavior::MemoryCell
            | ExpectedBehavior::Flipflop1
            | ExpectedBehavior::TernaryFlipflop => columns == 3,
        };
        if ok {
            return Ok(());
        }
        let expected = match self {
            ExpectedBehavior::Reference | ExpectedBehavior::Fsm => "at least 1 input/output cell",
            ExpectedBehavior::Wire | ExpectedBehavior::Inverter => {
                "at least 2 input/output cells (input first)"
            }
            ExpectedBehavior::Majority => "exactly 4 input/output cells (3 inputs, 1 output)",
            ExpectedBehavior::MemoryCell => "exactly 3 input/output cells (X, W, Q)",
            ExpectedBehavior::Flipflop1 => "exactly 3 input/output cells (Flip, G1, Q)",
            ExpectedBehavior::TernaryFlipflop => "exactly 3 input/output cells (T, R, Q)",
        };
        Err(format!(
            "The selected expected behaviour needs {}, but the design has {}",
            expected, columns
        ))
    }

    /// Whether the rows are scored as a sequence (each row depends on the
    /// previous ones), so that rows cannot be scored on their own.
    pub fn is_sequential(&self) -> bool {
        matches!(
            self,
            ExpectedBehavior::Flipflop1 | ExpectedBehavior::TernaryFlipflop | ExpectedBehavior::Fsm
        )
    }

    /// Logic modalities the comparison is defined for.
    pub fn supported_modalities(&self) -> &'static [LogicModality] {
        match self {
            ExpectedBehavior::Flipflop1 | ExpectedBehavior::TernaryFlipflop => {
                &[LogicModality::Ternary]
            }
            _ => &LogicModality::ALL,
        }
    }

    /// Checks that the comparison is defined for the design's logic modality.
    fn validate_modality(&self, modality: LogicModality) -> Result<(), String> {
        if self.supported_modalities().contains(&modality) {
            Ok(())
        } else {
            Err(format!(
                "The selected expected behaviour is defined for ternary logic, but the design uses {} logic; compare against the nominal design instead",
                modality
            ))
        }
    }

    /// Accuracy of a single truth table row in ternary logic, as in
    /// `analyze_truth.py`.
    #[cfg(test)]
    fn row_accuracy(&self, row: &[Option<char>]) -> f64 {
        self.row_accuracy_in(LogicModality::Ternary, row)
    }

    /// Accuracy of a single truth table row in the given logic modality.
    fn row_accuracy_in(&self, modality: LogicModality, row: &[Option<char>]) -> f64 {
        let score = |ok: bool| if ok { 1.0 } else { 0.0 };
        let value = |v: Option<char>| modality.normalize(v);
        let same = |a: Option<char>, b: Option<char>| modality.same_state(a, b);
        match self {
            ExpectedBehavior::Reference => unreachable!("reference rows are scored separately"),
            ExpectedBehavior::Wire => {
                if row[0].is_none() {
                    return 1.0;
                }
                let outputs = &row[1..];
                outputs.iter().filter(|v| same(row[0], **v)).count() as f64 / outputs.len() as f64
            }
            ExpectedBehavior::Inverter => {
                // A and B swap; ternary logic keeps 0, quaternary logic swaps
                // the two zero orientations C and D (as an inverter does).
                let expected = match value(row[0]) {
                    Some('A') => 'B',
                    Some('B') => 'A',
                    Some('C') if modality == LogicModality::Quaternary => 'D',
                    Some('D') => 'C',
                    Some('C') => 'C',
                    _ => return 0.0,
                };
                score(same(Some(expected), row[row.len() - 1]))
            }
            ExpectedBehavior::Majority => match row {
                [x, y, z, r] => match (value(*x), value(*y), value(*z)) {
                    (Some(x), Some(y), Some(z)) => {
                        score(same(expected_majority_in(modality, x, y, z), *r))
                    }
                    _ => 0.0,
                },
                _ => 0.0,
            },
            ExpectedBehavior::MemoryCell => match row {
                // The memory cell's output follows W; undefined inputs are ignored.
                [Some(_), Some(w), q] => score(same(Some(*w), *q)),
                _ => 1.0,
            },
            ExpectedBehavior::Flipflop1 => match row {
                [Some(flip), Some(g1), q] => score(same_state(
                    Some(expected_flipflop1(equivalent(*g1), equivalent(*flip))),
                    *q,
                )),
                _ => 1.0,
            },
            ExpectedBehavior::TernaryFlipflop => unreachable!("scored sequentially in score_table"),
            ExpectedBehavior::Fsm => unreachable!("scored by the finite-state machine"),
        }
    }
}

/// Next state of the ternary toggle flip-flop with reset for inputs (T, R) and previous state `q`
/// (`None` when the previous state is undefined).
fn expected_ternary_flipflop(t: char, r: char, q: Option<char>) -> Option<char> {
    if r == 'A' {
        return Some('A');
    }
    match t {
        'A' => q.map(equivalent),
        'B' => q.map(|q| match equivalent(q) {
            'A' => 'B',
            'B' => 'A',
            other => other,
        }),
        _ => Some('C'),
    }
}

/// A row is correct when its Q equals the next state computed from the row's inputs and the
/// previous row's (simulated) Q. A row whose expected state depends on an undefined previous
/// state is counted as incorrect; rows with undefined inputs are ignored.
fn ternary_flipflop_accuracy(row: &[Option<char>], previous: Option<char>) -> f64 {
    match row {
        [Some(t), Some(r), q] => {
            match expected_ternary_flipflop(equivalent(*t), equivalent(*r), previous) {
                Some(expected) => {
                    if same_state(Some(expected), *q) {
                        1.0
                    } else {
                        0.0
                    }
                }
                None => 0.0,
            }
        }
        _ => 1.0,
    }
}

/// Returns the table accuracy (mean row accuracy) and every row's accuracy,
/// scored in ternary logic.
#[cfg(test)]
fn score_table(
    behavior: ExpectedBehavior,
    table: &TruthTableData,
    reference: Option<&TruthTableData>,
    output_columns: &[bool],
) -> (f64, Vec<f64>) {
    score_table_in(
        LogicModality::Ternary,
        behavior,
        table,
        reference,
        output_columns,
    )
}

/// Returns the table accuracy (mean row accuracy) and every row's accuracy,
/// scored in the given logic modality.
fn score_table_in(
    modality: LogicModality,
    behavior: ExpectedBehavior,
    table: &TruthTableData,
    reference: Option<&TruthTableData>,
    output_columns: &[bool],
) -> (f64, Vec<f64>) {
    let row_scores: Vec<f64> = match (behavior, reference) {
        (ExpectedBehavior::TernaryFlipflop, _) => table
            .rows
            .iter()
            .enumerate()
            .map(|(i, row)| {
                let previous = if i == 0 {
                    None
                } else {
                    table.rows[i - 1].get(2).copied().flatten()
                };
                ternary_flipflop_accuracy(row, previous)
            })
            .collect(),
        (ExpectedBehavior::Reference, Some(reference)) => reference
            .rows
            .iter()
            .enumerate()
            .map(|(i, reference_row)| {
                let row = table.rows.get(i);
                let (matched, counted) = reference_row
                    .iter()
                    .enumerate()
                    .filter(|(j, value)| {
                        output_columns.get(*j) == Some(&true)
                            && modality.normalize(**value).is_some()
                    })
                    .fold((0usize, 0usize), |(matched, counted), (j, value)| {
                        let actual = row.and_then(|row| row.get(j).copied().flatten());
                        (
                            matched + modality.same_state(*value, actual) as usize,
                            counted + 1,
                        )
                    });
                if counted == 0 {
                    1.0
                } else {
                    matched as f64 / counted as f64
                }
            })
            .collect(),
        _ => table
            .rows
            .iter()
            .map(|row| behavior.row_accuracy_in(modality, row))
            .collect(),
    };
    let accuracy = if row_scores.is_empty() {
        1.0
    } else {
        row_scores.iter().sum::<f64>() / row_scores.len() as f64
    };
    (accuracy, row_scores)
}

#[cfg(test)]
fn table_accuracy(
    behavior: ExpectedBehavior,
    table: &TruthTableData,
    reference: Option<&TruthTableData>,
    output_columns: &[bool],
) -> f64 {
    score_table(behavior, table, reference, output_columns).0
}

/// Everything needed to score the truth table of a variant.
#[derive(Clone, Debug)]
pub struct Scorer {
    pub behavior: ExpectedBehavior,
    pub reference: Option<TruthTableData>,
    /// Whether each column is an output.
    pub output_columns: Vec<bool>,
    pub fsm: Option<CompiledFsm>,
}

impl Scorer {
    /// Table accuracy and row accuracies in the given logic modality.
    pub fn score(&self, modality: LogicModality, table: &TruthTableData) -> (f64, Vec<f64>) {
        match (&self.fsm, self.behavior) {
            (Some(fsm), ExpectedBehavior::Fsm) => {
                let verdict = fsm.verify(modality, &table.rows);
                (verdict.accuracy(), verdict.row_accuracy)
            }
            _ => score_table_in(
                modality,
                self.behavior,
                table,
                self.reference.as_ref(),
                &self.output_columns,
            ),
        }
    }

    /// Accuracy in every logic modality up to the design's own: the rows
    /// whose inputs are all values of the modality, scored in it (binary
    /// rows of a ternary or quaternary sweep, ternary rows of a quaternary
    /// one). Sequential behaviours are scored only when the whole input
    /// sequence lies in the modality.
    pub fn score_modalities(
        &self,
        design_modality: LogicModality,
        table: &TruthTableData,
    ) -> BTreeMap<LogicModality, f64> {
        let mut scores = BTreeMap::new();
        let inputs: Vec<usize> = (0..self.output_columns.len())
            .filter(|&c| !self.output_columns[c])
            .collect();
        // Rows whose inputs are read from the nominal design in reference mode.
        let input_rows = match (&self.reference, self.behavior) {
            (Some(reference), ExpectedBehavior::Reference) => &reference.rows,
            _ => &table.rows,
        };
        for modality in LogicModality::ALL {
            if modality.num_states() > design_modality.num_states()
                || !self.behavior.supported_modalities().contains(&modality)
            {
                continue;
            }
            let letters = modality.letters();
            let selected: Vec<usize> = (0..input_rows.len())
                .filter(|&i| {
                    inputs.iter().all(|&c| {
                        input_rows[i]
                            .get(c)
                            .copied()
                            .flatten()
                            .is_none_or(|v| letters.contains(&v))
                    })
                })
                .collect();
            if selected.is_empty() {
                continue;
            }
            if selected.len() == input_rows.len() {
                scores.insert(modality, self.score(modality, table).0);
                continue;
            }
            if self.behavior.is_sequential() {
                continue;
            }
            let pick = |t: &TruthTableData| TruthTableData {
                rows: selected
                    .iter()
                    .map(|&i| t.rows.get(i).cloned().unwrap_or_default())
                    .collect(),
            };
            let sub = Scorer {
                behavior: self.behavior,
                reference: self.reference.as_ref().map(pick),
                output_columns: self.output_columns.clone(),
                fsm: None,
            };
            scores.insert(modality, sub.score(modality, &pick(table)).0);
        }
        scores
    }
}

#[derive(Deserialize, Serialize, Clone, Copy, Debug, PartialEq)]
pub struct TruthTableThresholds {
    pub clock: f64,
    pub logical: f64,
    pub value: f64,
}

pub(crate) fn compute_truth_table(
    design: &QCADesign,
    simulation: &QCASimulationData,
    delays: &HashMap<QCACellIndex, usize>,
    thresholds: TruthTableThresholds,
) -> TruthTableData {
    let table = generate_truth_table(
        design,
        simulation,
        &simulation.metadata.stored_cells,
        delays.clone(),
        thresholds.clock,
        thresholds.logical,
        thresholds.value,
    );
    let num_rows = table
        .entries
        .iter()
        .map(|(_, v)| v.len())
        .max()
        .unwrap_or(0);
    let rows = (0..num_rows)
        .map(|i| {
            table
                .entries
                .iter()
                .map(|(_, values)| values.get(i).copied().flatten())
                .collect()
        })
        .collect();
    TruthTableData { rows }
}

/// Input/output cells in the order the simulation stores them (and so the
/// order of the truth table columns).
fn stored_cells(design: &QCADesign) -> Vec<(QCACellIndex, String, bool)> {
    let mut cells = Vec::new();
    for (l, layer) in design.layers.iter().enumerate() {
        for (c, cell) in layer.cells.iter().enumerate() {
            if matches!(cell.typ, CellType::Input | CellType::Output) {
                let index = QCACellIndex::new(l, c);
                let label = cell.label.clone().unwrap_or_else(|| index.to_string());
                cells.push((index, label, cell.typ == CellType::Output));
            }
        }
    }
    cells
}

/// Resolves `<CellIndex|CellLabel>` keys, like `qca-sim truth -d`.
pub(crate) fn resolve_cell_delays(
    design: &QCADesign,
    delays: &HashMap<String, usize>,
) -> Result<HashMap<QCACellIndex, usize>, String> {
    delays
        .iter()
        .filter(|(_, delay)| **delay > 0)
        .map(|(key, delay)| {
            let index = QCACellIndex::from_str(key).or_else(|_| {
                stored_cells(design)
                    .into_iter()
                    .find(|(_, label, _)| label == key)
                    .map(|(index, _, _)| index)
                    .ok_or_else(|| format!("Could not find cell with label '{}'", key))
            })?;
            Ok((index, *delay))
        })
        .collect()
}

// ---------------------------------------------------------------------------
// Running the sweep
// ---------------------------------------------------------------------------

#[derive(Deserialize, Serialize, Clone, Debug, PartialEq)]
pub struct SweepAxis {
    pub parameter: String,
    pub values: Vec<f64>,
}

/// Selects every `count`-th point of a sweep, starting at point `index`
/// (0-based), in the row-major order of the sweep grid. Interleaving the
/// points spreads slowly converging variants, which cluster near operating
/// boundaries, evenly over the slices.
#[derive(Deserialize, Serialize, Clone, Copy, Debug, PartialEq, Eq)]
pub struct SweepSlice {
    pub index: usize,
    pub count: usize,
}

impl SweepSlice {
    pub fn validate(&self) -> Result<(), String> {
        if self.count == 0 || self.index >= self.count {
            return Err(format!(
                "Invalid slice {}/{}: the index must be in 0..{}",
                self.index, self.count, self.count
            ));
        }
        Ok(())
    }

    /// Whether the point with the given row-major grid index belongs to this slice.
    pub fn contains(&self, point_index: usize) -> bool {
        point_index % self.count == self.index
    }
}

impl FromStr for SweepSlice {
    type Err = String;

    /// Parses `<index>/<count>`, e.g. `3/16`.
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        let (index, count) = s
            .split_once('/')
            .ok_or_else(|| format!("Slice '{}' must have the form <index>/<count>", s))?;
        let slice = SweepSlice {
            index: index
                .trim()
                .parse()
                .map_err(|_| format!("Invalid slice index '{}'", index))?,
            count: count
                .trim()
                .parse()
                .map_err(|_| format!("Invalid slice count '{}'", count))?,
        };
        slice.validate()?;
        Ok(slice)
    }
}

#[derive(Deserialize, Serialize, Clone, Debug)]
pub struct RobustnessConfig {
    pub x_axis: SweepAxis,
    pub y_axis: Option<SweepAxis>,
    pub expected_behavior: ExpectedBehavior,
    #[serde(default)]
    pub cell_clock_delays: HashMap<String, usize>,
    pub thresholds: TruthTableThresholds,
    /// When set, every variant's `.qcd` and `.qcs` file is kept here.
    #[serde(default)]
    pub output_dir: Option<String>,
    #[serde(default = "default_base_name")]
    pub base_name: String,
    #[serde(default)]
    pub designer_properties: Value,
    #[serde(default)]
    pub max_threads: Option<usize>,
    /// Only simulate this slice of the sweep (see [`SweepSlice`]).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub slice: Option<SweepSlice>,
    /// Smallest gap between the surfaces of two dots (nm) a variant must
    /// keep; variants whose dots overlap or are closer are recorded as
    /// physically invalid and not simulated. `null` turns the check off.
    #[serde(default = "default_min_dot_clearance")]
    pub min_dot_clearance: Option<f64>,
    /// Numerical checks of every variant (other cell update orders, finer
    /// time steps).
    #[serde(default, skip_serializing_if = "SensitivityConfig::is_empty")]
    pub sensitivity: SensitivityConfig,
    /// The finite-state machine of `expected_behavior: fsm`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fsm: Option<FsmSpec>,
}

fn default_min_dot_clearance() -> Option<f64> {
    Some(DEFAULT_MIN_DOT_CLEARANCE)
}

/// Numerical sensitivity checks: each variant is simulated again with
/// every listed cell update order and with `substep_factor` times as many
/// time sub-steps, and its outputs are compared with those of its own
/// simulation. A result that changes is an artefact of the numerics, not a
/// property of the circuit.
#[derive(Deserialize, Serialize, Clone, Debug, PartialEq, Default)]
pub struct SensitivityConfig {
    /// Update orders to compare with (0 sequential, 1 reverse, 2 random,
    /// 3 simultaneous); the variant's own order is skipped.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub update_orders: Vec<usize>,
    /// Compare with `time_substeps` multiplied by this factor (> 1).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub substep_factor: Option<usize>,
}

impl SensitivityConfig {
    pub fn is_empty(&self) -> bool {
        self.update_orders.is_empty() && self.substep_factor.is_none_or(|f| f <= 1)
    }
}

/// One numerical check of a variant.
#[derive(Serialize, Deserialize, Clone, Debug, PartialEq)]
pub struct SensitivityCheck {
    /// The changed setting, e.g. `update_order=3` or `time_substeps=8`.
    pub setting: String,
    /// Rows whose output values differ from the variant's own simulation.
    pub differing_rows: usize,
    /// Samples (and sub-steps) of the check's simulation that did not converge.
    #[serde(default)]
    pub unconverged: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub error: Option<String>,
}

/// Results of the numerical checks of a variant.
#[derive(Serialize, Deserialize, Clone, Debug, PartialEq)]
pub struct SensitivityResult {
    pub checks: Vec<SensitivityCheck>,
    /// Whether any check changed an output.
    pub sensitive: bool,
}

/// Margins of the output values of a variant, over all output cells and
/// rows with a clock region.
#[derive(Serialize, Deserialize, Clone, Debug, PartialEq)]
pub struct PointMargins {
    /// Smallest polarization margin (see `RowMargin::polarization`);
    /// negative when an output value cannot be read.
    pub polarization_min: f64,
    pub polarization_mean: f64,
    /// Smallest state energy margin of the outputs (meV), for models that
    /// report it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub energy_min: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub energy_mean: Option<f64>,
}

impl RobustnessConfig {
    /// Number of points of the whole sweep grid.
    pub fn num_points(&self) -> usize {
        self.x_axis.values.len() * self.y_axis.as_ref().map_or(1, |axis| axis.values.len())
    }

    /// Whether two configurations describe the same sweep (they may differ
    /// in the slice, the thread count and where variant files are kept).
    pub fn same_sweep(&self, other: &RobustnessConfig) -> bool {
        self.x_axis == other.x_axis
            && self.y_axis == other.y_axis
            && self.expected_behavior == other.expected_behavior
            && self.cell_clock_delays == other.cell_clock_delays
            && self.thresholds == other.thresholds
            && self.min_dot_clearance == other.min_dot_clearance
            && self.sensitivity == other.sensitivity
            && self.fsm == other.fsm
    }
}

fn default_base_name() -> String {
    "design".into()
}

#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct SweepPoint {
    pub ix: usize,
    pub iy: usize,
    pub x: f64,
    pub y: Option<f64>,
    pub accuracy: Option<f64>,
    pub error: Option<String>,
    pub truth_table: Option<TruthTableData>,
    /// Accuracy of each truth table row (reference rows in reference mode).
    #[serde(default)]
    pub row_accuracy: Vec<f64>,
    #[serde(default)]
    pub design_file: Option<String>,
    #[serde(default)]
    pub simulation_file: Option<String>,
    #[serde(default)]
    pub duration_ms: u64,
    /// Samples of the variant's simulation that did not converge within the
    /// iteration limit (their states, and so the score, are unreliable).
    #[serde(default)]
    pub unconverged_samples: usize,
    /// Intermediate time sub-steps that did not converge.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub unconverged_substeps: usize,
    /// Why the variant is physically invalid (e.g. overlapping dots); such
    /// points are not simulated and have no accuracy.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub invalid: Option<String>,
    /// Accuracy in each logic modality the inputs cover (see
    /// [`Scorer::score_modalities`]).
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub modality_accuracy: BTreeMap<LogicModality, f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub margins: Option<PointMargins>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sensitivity: Option<SensitivityResult>,
}

fn is_zero(value: &usize) -> bool {
    *value == 0
}

impl SweepPoint {
    /// Whether the point was simulated and every row is correct.
    pub fn is_correct(&self) -> bool {
        self.accuracy.is_some_and(|a| a >= 1.0 - 1e-9)
    }
}

#[derive(Serialize, Deserialize, Clone, Debug, PartialEq)]
pub struct RobustnessColumn {
    pub label: String,
    pub is_output: bool,
}

#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct RobustnessResult {
    pub config: RobustnessConfig,
    pub model_id: String,
    /// Logic modality the truth tables were read and scored in.
    #[serde(default)]
    pub logic_modality: Option<LogicModality>,
    pub nominal_x: f64,
    pub nominal_y: Option<f64>,
    pub columns: Vec<RobustnessColumn>,
    pub reference_truth_table: Option<TruthTableData>,
    pub points: Vec<SweepPoint>,
    pub cancelled: bool,
    pub duration_ms: u64,
    /// The cells `defects.cell` selects (sweeps over it).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub defect_cells: Vec<DefectCellInfo>,
}

#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct RobustnessProgress {
    pub completed: usize,
    pub total: usize,
    /// Overall progress in [0, 1], including partially simulated points.
    pub fraction: f64,
}

/// Receives progress reports and finished points while a sweep runs. The
/// desktop application forwards them to the GUI as events; the CLI prints
/// progress and appends points to a checkpoint file.
pub trait SweepObserver: Sync {
    fn progress(&self, _progress: &RobustnessProgress) {}
    fn point(&self, _point: &SweepPoint) {}
}

/// An observer that ignores every report.
pub struct NoObserver;
impl SweepObserver for NoObserver {}

/// Options of a sweep that are not part of its (recorded) configuration.
#[derive(Clone, Debug)]
pub struct SweepOptions {
    /// Written as `qca_forge_version` into the `.qcd` files of the variants.
    pub app_version: String,
    /// Refuse sweeps with more points than this.
    pub max_points: usize,
    /// Points finished by an earlier, interrupted run of the same sweep
    /// (e.g. read from a checkpoint file); they are kept and not simulated
    /// again.
    pub completed_points: Vec<SweepPoint>,
}

impl Default for SweepOptions {
    fn default() -> Self {
        Self {
            app_version: crate::get_qca_core_version(),
            max_points: DEFAULT_MAX_SWEEP_POINTS,
            completed_points: Vec::new(),
        }
    }
}

/// Runs one simulation; returns `Ok(None)` if it was cancelled.
fn simulate(
    design: &QCADesign,
    cancel: &AtomicBool,
    mut on_progress: impl FnMut(f64),
) -> Result<Option<QCASimulationData>, String> {
    let (model, custom_input_sequence) = prepare_simulation(design)?;
    let (handle, progress_rx, cancel_tx) = run_simulation_async(
        model,
        design.layers.clone(),
        design.cell_architectures.clone(),
        custom_input_sequence,
    );
    let mut cancel_tx = Some(cancel_tx);
    loop {
        match progress_rx.recv_timeout(Duration::from_millis(100)) {
            Ok(SimulationProgress::Running {
                current_sample,
                total_samples,
            }) => on_progress(current_sample as f64 / total_samples.max(1) as f64),
            Ok(_) | Err(RecvTimeoutError::Timeout) => {}
            Err(RecvTimeoutError::Disconnected) => break,
        }
        if cancel.load(Ordering::Relaxed) {
            if let Some(tx) = cancel_tx.take() {
                let _ = tx.send(SimulationCancelRequest {});
            }
        }
    }
    let data = handle
        .join()
        .map_err(|_| "Simulation thread panicked".to_string())?;
    Ok(if cancel.load(Ordering::Relaxed) {
        None
    } else {
        Some(data)
    })
}

fn format_value(value: f64) -> String {
    // Rust's Display never uses exponent notation, and trims trailing zeros.
    let rounded = (value * 1e9).round() / 1e9;
    format!("{}", rounded)
}

/// Adds keys that exist in `source` but not in `target` (recursively, and
/// element-wise for arrays of equal length).
fn merge_missing(target: &mut Value, source: &Value) {
    match (target, source) {
        (Value::Object(target), Value::Object(source)) => {
            for (key, source_value) in source {
                match target.get_mut(key) {
                    Some(target_value) => merge_missing(target_value, source_value),
                    None => {
                        target.insert(key.clone(), source_value.clone());
                    }
                }
            }
        }
        (Value::Array(target), Value::Array(source)) if target.len() == source.len() => {
            for (target_value, source_value) in target.iter_mut().zip(source) {
                merge_missing(target_value, source_value);
            }
        }
        _ => {}
    }
}

fn write_variant_files(
    config: &RobustnessConfig,
    app_version: &str,
    nominal_raw: &Value,
    design: &QCADesign,
    simulation: &QCASimulationData,
    x: f64,
    y: Option<f64>,
) -> Result<(String, String), String> {
    let dir = PathBuf::from(config.output_dir.as_ref().unwrap());
    // Always two numeric suffixes, which is what the Python scripts parse.
    let stem = format!(
        "{}_{}_{}",
        config.base_name,
        format_value(x),
        format_value(y.unwrap_or(0.0))
    );
    let design_path = dir.join(format!("{}.qcd", stem));
    let simulation_path = dir.join(format!("{}.qcs", stem));

    let mut design_value = serde_json::to_value(design).map_err(|e| e.to_string())?;
    // Restore GUI-only fields the qca-core structs drop (layer visibility,
    // architecture names, ...); without `visible` the designer would open
    // the variant with every layer hidden.
    merge_missing(&mut design_value, nominal_raw);
    let design_file = serde_json::json!({
        "qca_forge_version": app_version,
        "design": design_value,
        "designer_properties": config.designer_properties,
    });
    std::fs::write(
        &design_path,
        serde_json::to_string_pretty(&design_file).map_err(|e| e.to_string())?,
    )
    .map_err(|e| format!("Could not write {}: {}", design_path.display(), e))?;

    let file = File::create(&simulation_path)
        .map_err(|e| format!("Could not create {}: {}", simulation_path.display(), e))?;
    write_to_file(file, design, simulation)
        .map_err(|e| format!("Could not write {}: {}", simulation_path.display(), e))?;

    Ok((
        design_path.to_string_lossy().to_string(),
        simulation_path.to_string_lossy().to_string(),
    ))
}

struct SweepJob {
    ix: usize,
    iy: usize,
    x: f64,
    y: Option<f64>,
}

struct SweepContext {
    config: RobustnessConfig,
    /// The design exactly as the GUI sent it, including GUI-only fields.
    nominal_raw: Value,
    nominal: QCADesign,
    x_target: SweepTarget,
    y_target: Option<SweepTarget>,
    scorer: Scorer,
    app_version: String,
}

/// Output columns of the variant's stored cells (by label, so that removed
/// cells do not shift them) and the clock delays resolved on the variant.
fn variant_cells(
    design: &QCADesign,
    delays: &HashMap<String, usize>,
) -> Result<(Vec<QCACellIndex>, HashMap<QCACellIndex, usize>), String> {
    let outputs = stored_cells(design)
        .into_iter()
        .filter(|(_, _, out)| *out)
        .map(|(index, _, _)| index)
        .collect();
    Ok((outputs, resolve_cell_delays(design, delays)?))
}

/// Margins of the output values of a simulated variant.
fn point_margins(
    design: &QCADesign,
    simulation: &QCASimulationData,
    outputs: &[QCACellIndex],
    delays: &HashMap<QCACellIndex, usize>,
    thresholds: TruthTableThresholds,
) -> Option<PointMargins> {
    let rows: Vec<_> = generate_row_margins(
        design,
        simulation,
        outputs,
        delays,
        thresholds.clock,
        thresholds.logical,
        thresholds.value,
    )
    .into_iter()
    .flat_map(|(_, rows)| rows.into_iter().flatten())
    .collect();
    let polarization: Vec<f64> = rows
        .iter()
        .map(|m| m.polarization)
        .filter(|v| v.is_finite())
        .collect();
    if polarization.is_empty() {
        return None;
    }
    let energy: Vec<f64> = rows.iter().filter_map(|m| m.energy).collect();
    let mean = |v: &[f64]| v.iter().sum::<f64>() / v.len() as f64;
    Some(PointMargins {
        polarization_min: polarization.iter().copied().fold(f64::INFINITY, f64::min),
        polarization_mean: mean(&polarization),
        energy_min: (!energy.is_empty())
            .then(|| energy.iter().copied().fold(f64::INFINITY, f64::min)),
        energy_mean: (!energy.is_empty()).then(|| mean(&energy)),
    })
}

/// Rows whose output values differ between two truth tables.
fn differing_rows(
    modality: LogicModality,
    a: &TruthTableData,
    b: &TruthTableData,
    output_columns: &[bool],
) -> usize {
    let rows = a.rows.len().max(b.rows.len());
    (0..rows)
        .filter(|&i| {
            output_columns.iter().enumerate().any(|(c, out)| {
                let value = |t: &TruthTableData| {
                    modality.normalize(t.rows.get(i).and_then(|r| r.get(c).copied().flatten()))
                };
                *out && value(a) != value(b)
            })
        })
        .count()
}

/// Simulates a design and reads its truth table (columns: the stored
/// input/output cells); `Ok(None)` when cancelled.
pub fn simulate_truth_table(
    design: &QCADesign,
    cell_clock_delays: &HashMap<String, usize>,
    thresholds: TruthTableThresholds,
    cancel: &AtomicBool,
) -> Result<Option<(QCASimulationData, TruthTableData)>, String> {
    let delays = resolve_cell_delays(design, cell_clock_delays)?;
    let Some(simulation) = simulate(design, cancel, |_| {})? else {
        return Ok(None);
    };
    let table = compute_truth_table(design, &simulation, &delays, thresholds);
    Ok(Some((simulation, table)))
}

/// Labels of the stored input/output cells (the truth table columns) and
/// whether each is an output.
pub fn table_columns(design: &QCADesign) -> Vec<RobustnessColumn> {
    stored_cells(design)
        .into_iter()
        .map(|(_, label, is_output)| RobustnessColumn { label, is_output })
        .collect()
}

/// Simulates `design` again with other numerical settings and compares
/// the outputs with `base` (the truth table of `design` itself). Returns
/// `Ok(None)` when cancelled.
pub fn check_numerical_sensitivity(
    design: &QCADesign,
    base: &TruthTableData,
    sensitivity: &SensitivityConfig,
    cell_clock_delays: &HashMap<String, usize>,
    thresholds: TruthTableThresholds,
    cancel: &AtomicBool,
) -> Result<Option<SensitivityResult>, String> {
    let output_columns: Vec<bool> = stored_cells(design)
        .iter()
        .map(|(_, _, out)| *out)
        .collect();
    let modality = design.logic_modality();
    let delays = resolve_cell_delays(design, cell_clock_delays)?;
    let order_target = SweepTarget::Model("update_order".into());
    let substeps_target = SweepTarget::Model("time_substeps".into());
    let mut variants: Vec<(String, Result<QCADesign, String>)> = Vec::new();
    let own_order = get_parameter(design, &order_target).ok();
    for &order in &sensitivity.update_orders {
        if own_order.is_some_and(|o| o.round() as usize == order) {
            continue;
        }
        let variant = if own_order.is_none() {
            Err("the model has no cell update order".to_string())
        } else {
            create_variant(design, &[(&order_target, order as f64)])
        };
        variants.push((format!("update_order={}", order), variant));
    }
    if let Some(factor) = sensitivity.substep_factor.filter(|f| *f > 1) {
        let (setting, variant) = match get_parameter(design, &substeps_target) {
            Ok(substeps) => {
                let refined = (substeps.round().max(1.0) as usize) * factor;
                (
                    format!("time_substeps={}", refined),
                    create_variant(design, &[(&substeps_target, refined as f64)]),
                )
            }
            Err(_) => (
                format!("time_substeps x{}", factor),
                Err("the model has no time sub-steps".to_string()),
            ),
        };
        variants.push((setting, variant));
    }
    let mut checks = Vec::new();
    for (setting, variant) in variants {
        let check = match variant {
            Err(error) => SensitivityCheck {
                setting,
                differing_rows: 0,
                unconverged: 0,
                error: Some(error),
            },
            Ok(variant) => {
                let Some(simulation) = simulate(&variant, cancel, |_| {})? else {
                    return Ok(None);
                };
                let unconverged = simulation
                    .metadata
                    .convergence
                    .as_ref()
                    .map_or(0, |c| c.unconverged_samples + c.unconverged_substeps);
                let table = compute_truth_table(&variant, &simulation, &delays, thresholds);
                SensitivityCheck {
                    setting,
                    differing_rows: differing_rows(modality, base, &table, &output_columns),
                    unconverged,
                    error: None,
                }
            }
        };
        checks.push(check);
    }
    let sensitive = checks.iter().any(|c| c.differing_rows > 0);
    Ok(Some(SensitivityResult { checks, sensitive }))
}

fn run_job(
    context: &SweepContext,
    job: &SweepJob,
    cancel: &AtomicBool,
    on_progress: impl FnMut(f64),
) -> Option<SweepPoint> {
    let start = Instant::now();
    let mut point = SweepPoint {
        ix: job.ix,
        iy: job.iy,
        x: job.x,
        y: job.y,
        accuracy: None,
        error: None,
        truth_table: None,
        row_accuracy: Vec::new(),
        design_file: None,
        simulation_file: None,
        duration_ms: 0,
        unconverged_samples: 0,
        unconverged_substeps: 0,
        invalid: None,
        modality_accuracy: BTreeMap::new(),
        margins: None,
        sensitivity: None,
    };

    let mut assignments = vec![(&context.x_target, job.x)];
    if let (Some(target), Some(y)) = (&context.y_target, job.y) {
        assignments.push((target, y));
    }

    let result = (|| -> Result<Option<()>, String> {
        let design = create_variant(&context.nominal, &assignments)?;
        if let Some(clearance) = context.config.min_dot_clearance {
            let geometry = check_dot_geometry(&design, clearance);
            if let Some(reason) = geometry.summary() {
                point.invalid = Some(reason);
                return Ok(Some(()));
            }
        }
        let (outputs, delays) = variant_cells(&design, &context.config.cell_clock_delays)?;
        let Some(simulation) = simulate(&design, cancel, on_progress)? else {
            return Ok(None);
        };
        if let Some(convergence) = simulation.metadata.convergence.as_ref() {
            point.unconverged_samples = convergence.unconverged_samples;
            point.unconverged_substeps = convergence.unconverged_substeps;
        }
        let table = compute_truth_table(&design, &simulation, &delays, context.config.thresholds);
        let modality = context.nominal.logic_modality();
        let (accuracy, row_accuracy) = context.scorer.score(modality, &table);
        point.accuracy = Some(accuracy);
        point.row_accuracy = row_accuracy;
        point.modality_accuracy = context.scorer.score_modalities(modality, &table);
        point.margins = point_margins(
            &design,
            &simulation,
            &outputs,
            &delays,
            context.config.thresholds,
        );
        if !context.config.sensitivity.is_empty() {
            let Some(result) = check_numerical_sensitivity(
                &design,
                &table,
                &context.config.sensitivity,
                &context.config.cell_clock_delays,
                context.config.thresholds,
                cancel,
            )?
            else {
                return Ok(None);
            };
            point.sensitivity = Some(result);
        }
        point.truth_table = Some(table);
        if context.config.output_dir.is_some() {
            let (design_file, simulation_file) = write_variant_files(
                &context.config,
                &context.app_version,
                &context.nominal_raw,
                &design,
                &simulation,
                job.x,
                job.y,
            )?;
            point.design_file = Some(design_file);
            point.simulation_file = Some(simulation_file);
        }
        Ok(Some(()))
    })();

    match result {
        Ok(None) => return None,
        Ok(Some(())) => {}
        Err(error) => point.error = Some(error),
    }
    point.duration_ms = start.elapsed().as_millis() as u64;
    Some(point)
}

fn validate_axis(nominal: &QCADesign, axis: &SweepAxis) -> Result<(SweepTarget, f64), String> {
    let target = SweepTarget::from_str(&axis.parameter)?;
    if axis.values.is_empty() {
        return Err(format!(
            "No values given for parameter '{}'",
            axis.parameter
        ));
    }
    if axis.values.iter().any(|v| !v.is_finite()) {
        return Err(format!("Parameter '{}' has invalid values", axis.parameter));
    }
    let nominal_value = get_parameter(nominal, &target)?;
    // Applying the nominal value surfaces e.g. unknown labels before any
    // simulation is started.
    create_variant(nominal, &[(&target, nominal_value)])?;
    if matches!(target, SweepTarget::DefectCell(_) | SweepTarget::DefectType) {
        // Every value selects a cell or a kind of defect; check them all.
        for value in &axis.values {
            create_variant(nominal, &[(&target, *value)])
                .map_err(|e| format!("{}: {}", axis.parameter, e))?;
        }
    }
    Ok((target, nominal_value))
}

struct CheckedSweep {
    model_id: String,
    x_target: SweepTarget,
    nominal_x: f64,
    y_target: Option<SweepTarget>,
    nominal_y: Option<f64>,
    columns: Vec<RobustnessColumn>,
    output_columns: Vec<bool>,
    delays: HashMap<QCACellIndex, usize>,
    fsm: Option<CompiledFsm>,
}

/// Everything a sweep checks before it simulates anything.
fn check_sweep(nominal: &QCADesign, config: &RobustnessConfig) -> Result<CheckedSweep, String> {
    let model_id = selected_model_id(nominal)?;
    prepare_simulation(nominal)?;

    let (x_target, nominal_x) = validate_axis(nominal, &config.x_axis)?;
    let (y_target, nominal_y) = match &config.y_axis {
        Some(axis) => {
            let (target, value) = validate_axis(nominal, axis)?;
            if target == x_target {
                return Err("The two sweep axes must use different parameters".into());
            }
            (Some(target), Some(value))
        }
        None => (None, None),
    };
    if let Some(slice) = &config.slice {
        slice.validate()?;
    }

    let cells = stored_cells(nominal);
    config.expected_behavior.validate_columns(cells.len())?;
    config
        .expected_behavior
        .validate_modality(nominal.logic_modality())?;
    let columns: Vec<RobustnessColumn> = cells
        .iter()
        .map(|(_, label, is_output)| RobustnessColumn {
            label: label.clone(),
            is_output: *is_output,
        })
        .collect();
    let output_columns: Vec<bool> = cells.iter().map(|(_, _, out)| *out).collect();
    if config.expected_behavior == ExpectedBehavior::Reference && !output_columns.contains(&true) {
        return Err("Comparing against the nominal design needs at least one output cell".into());
    }
    let delays = resolve_cell_delays(nominal, &config.cell_clock_delays)?;
    let fsm = match (config.expected_behavior, &config.fsm) {
        (ExpectedBehavior::Fsm, Some(spec)) => {
            let labels: Vec<String> = columns.iter().map(|c| c.label.clone()).collect();
            Some(spec.compile(&labels, nominal.logic_modality())?)
        }
        (ExpectedBehavior::Fsm, None) => return Err(
            "The expected behaviour 'fsm' needs a finite-state machine (fsm) in the configuration"
                .into(),
        ),
        _ => None,
    };
    if let Some(clearance) = config.min_dot_clearance {
        if !clearance.is_finite() {
            return Err("The minimum dot clearance must be a number".into());
        }
    }
    if let Some(factor) = config.sensitivity.substep_factor {
        if factor == 0 {
            return Err("The sub-step factor of the sensitivity check must be at least 1".into());
        }
    }
    if let Some(order) = config.sensitivity.update_orders.iter().find(|o| **o > 3) {
        return Err(format!("Unknown cell update order {} (0 to 3)", order));
    }
    Ok(CheckedSweep {
        model_id,
        x_target,
        nominal_x,
        y_target,
        nominal_y,
        columns,
        output_columns,
        delays,
        fsm,
    })
}

/// Checks a design and sweep configuration (model, parameters, expected
/// behaviour, cell delays) without simulating anything.
pub fn validate_config(nominal: &QCADesign, config: &RobustnessConfig) -> Result<(), String> {
    check_sweep(nominal, config).map(|_| ())
}

/// Runs a robustness sweep: builds every variant of `nominal` on the sweep
/// grid (or on the configured slice of it), simulates the variants on a pool
/// of worker threads and scores their truth tables.
///
/// `nominal_raw` is the design as stored in its `.qcd` file, including fields
/// only the GUI uses; it is needed to write complete variant files.
pub fn run_sweep(
    observer: &dyn SweepObserver,
    nominal_raw: Value,
    nominal: QCADesign,
    config: RobustnessConfig,
    cancel: Arc<AtomicBool>,
    options: SweepOptions,
) -> Result<RobustnessResult, String> {
    let started = Instant::now();
    let CheckedSweep {
        model_id,
        x_target,
        nominal_x,
        y_target,
        nominal_y,
        columns,
        output_columns,
        delays,
        fsm,
    } = check_sweep(&nominal, &config)?;
    let defect_cells_info = if [Some(&x_target), y_target.as_ref()]
        .iter()
        .flatten()
        .any(|t| matches!(t, SweepTarget::DefectCell(_)))
    {
        defect_cells(&nominal)
    } else {
        Vec::new()
    };

    let num_points = config.num_points();
    if num_points > options.max_points {
        return Err(format!(
            "The sweep has {} points; the maximum is {}",
            num_points, options.max_points
        ));
    }
    let y_values: Vec<Option<f64>> = match &config.y_axis {
        Some(axis) => axis.values.iter().copied().map(Some).collect(),
        None => vec![None],
    };
    let nx = config.x_axis.values.len();
    let all_jobs = y_values.iter().enumerate().flat_map(|(iy, y)| {
        config
            .x_axis
            .values
            .iter()
            .enumerate()
            .map(move |(ix, x)| SweepJob {
                ix,
                iy,
                x: *x,
                y: *y,
            })
    });
    let in_slice = |job: &SweepJob| {
        config
            .slice
            .map_or(true, |slice| slice.contains(job.iy * nx + job.ix))
    };
    // Points of an earlier run of this slice are kept as they are.
    let mut points: Vec<SweepPoint> = Vec::new();
    let mut done: HashSet<(usize, usize)> = HashSet::new();
    for point in options.completed_points {
        let valid = point.ix < nx
            && point.iy < y_values.len()
            && in_slice(&SweepJob {
                ix: point.ix,
                iy: point.iy,
                x: point.x,
                y: point.y,
            });
        if valid && done.insert((point.ix, point.iy)) {
            points.push(point);
        }
    }
    let resumed = points.len();
    let jobs: Vec<SweepJob> = all_jobs
        .filter(|job| in_slice(job) && !done.contains(&(job.ix, job.iy)))
        .collect();
    if let Some(dir) = &config.output_dir {
        std::fs::create_dir_all(dir)
            .map_err(|e| format!("Could not create output folder: {}", e))?;
    }

    let reference_needed = config.expected_behavior == ExpectedBehavior::Reference;
    let total = resumed + jobs.len() + reference_needed as usize;
    let emit_progress = |completed: usize, fraction: f64| {
        observer.progress(&RobustnessProgress {
            completed,
            total,
            fraction,
        });
    };
    emit_progress(resumed, resumed as f64 / total.max(1) as f64);

    let mut cancelled = false;
    let reference = if reference_needed {
        let mut last_emit = Instant::now();
        let simulation = simulate(&nominal, &cancel, |fraction| {
            if last_emit.elapsed() >= PROGRESS_INTERVAL {
                last_emit = Instant::now();
                emit_progress(resumed, (resumed as f64 + fraction) / total as f64);
            }
        })?;
        match simulation {
            Some(simulation) => Some(compute_truth_table(
                &nominal,
                &simulation,
                &delays,
                config.thresholds,
            )),
            None => {
                cancelled = true;
                None
            }
        }
    } else {
        None
    };

    if !cancelled && !jobs.is_empty() {
        let num_threads = config
            .max_threads
            .filter(|n| *n > 0)
            .unwrap_or_else(|| {
                std::thread::available_parallelism()
                    .map(|n| n.get())
                    .unwrap_or(1)
            })
            .min(jobs.len())
            .max(1);

        let context = Arc::new(SweepContext {
            config: config.clone(),
            nominal_raw,
            nominal: clone_design(&nominal)?,
            x_target: x_target.clone(),
            y_target: y_target.clone(),
            scorer: Scorer {
                behavior: config.expected_behavior,
                reference: reference.clone(),
                output_columns,
                fsm,
            },
            app_version: options.app_version.clone(),
        });
        let jobs = Arc::new(jobs);
        let next_job = Arc::new(AtomicUsize::new(0));
        let worker_progress = Arc::new(Mutex::new(vec![0.0f64; num_threads]));
        let (tx, rx) = mpsc::channel::<SweepPoint>();

        let workers: Vec<_> = (0..num_threads)
            .map(|worker| {
                let (context, jobs, next_job, worker_progress, cancel, tx) = (
                    context.clone(),
                    jobs.clone(),
                    next_job.clone(),
                    worker_progress.clone(),
                    cancel.clone(),
                    tx.clone(),
                );
                std::thread::spawn(move || loop {
                    if cancel.load(Ordering::Relaxed) {
                        break;
                    }
                    let index = next_job.fetch_add(1, Ordering::Relaxed);
                    let Some(job) = jobs.get(index) else { break };
                    let point = run_job(&context, job, &cancel, |fraction| {
                        worker_progress.lock().unwrap()[worker] = fraction;
                    });
                    worker_progress.lock().unwrap()[worker] = 0.0;
                    match point {
                        Some(point) => {
                            if tx.send(point).is_err() {
                                break;
                            }
                        }
                        None => break,
                    }
                })
            })
            .collect();
        drop(tx);

        let done_before = resumed + reference_needed as usize;
        let mut finished = 0usize;
        let mut last_emit = Instant::now() - PROGRESS_INTERVAL;
        loop {
            match rx.recv_timeout(PROGRESS_INTERVAL) {
                Ok(point) => {
                    observer.point(&point);
                    points.push(point);
                    finished += 1;
                }
                Err(RecvTimeoutError::Timeout) => {}
                Err(RecvTimeoutError::Disconnected) => break,
            }
            if last_emit.elapsed() >= PROGRESS_INTERVAL {
                last_emit = Instant::now();
                let partial: f64 = worker_progress.lock().unwrap().iter().sum();
                let completed = done_before + finished;
                emit_progress(completed, (completed as f64 + partial) / total as f64);
            }
        }
        for worker in workers {
            let _ = worker.join();
        }
        cancelled = cancel.load(Ordering::Relaxed);
    }
    let completed = reference.is_some() as usize + points.len();
    emit_progress(completed, completed as f64 / total.max(1) as f64);

    points.sort_by_key(|p| (p.iy, p.ix));
    Ok(RobustnessResult {
        config,
        model_id,
        logic_modality: Some(nominal.logic_modality()),
        nominal_x,
        nominal_y,
        columns,
        reference_truth_table: reference,
        points,
        cancelled,
        duration_ms: started.elapsed().as_millis() as u64,
        defect_cells: defect_cells_info,
    })
}

/// Number of sweep points per slice when the sweep is split into `count`
/// slices; useful for choosing the size of a job array.
pub fn slice_sizes(config: &RobustnessConfig, count: usize) -> Vec<usize> {
    let n = config.num_points();
    (0..count.max(1))
        .map(|index| (0..n).filter(|i| i % count.max(1) == index).count())
        .collect()
}

// ---------------------------------------------------------------------------
// Run files
// ---------------------------------------------------------------------------

/// Description of a sweep axis in a run file, as the GUI shows it.
#[derive(Serialize, Deserialize, Clone, Debug, PartialEq)]
pub struct AxisInfo {
    pub parameter: String,
    pub name: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub unit: Option<String>,
    pub values: Vec<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub nominal: Option<f64>,
}

impl AxisInfo {
    pub fn new(axis: &SweepAxis, nominal: Option<f64>) -> Self {
        let p = axis.parameter.as_str();
        let (name, unit): (String, Option<&str>) = match p.split_once(':') {
            _ if p == "geometry.cell_size" => ("Cell size (intercell distance)".into(), Some("nm")),
            _ if p == "geometry.dot_radius" => ("Quantum dot placement radius".into(), Some("nm")),
            _ if p == "geometry.dot_diameter" => ("Quantum dot diameter".into(), Some("nm")),
            Some(("geometry.layer_z", layer)) => {
                (format!("Z position of layer {}", layer), Some("nm"))
            }
            Some(("geometry.cell_offset_x", label)) => {
                (format!("X offset of cell {}", label), Some("nm"))
            }
            Some(("geometry.cell_offset_y", label)) => {
                (format!("Y offset of cell {}", label), Some("nm"))
            }
            _ if p == "defects.cell" => ("Defective cell".into(), None),
            _ if p == "defects.cell2" => ("Second missing cell".into(), None),
            _ if p == "defects.kind" => ("Defect (0 missing, 1-4 stuck at A-D)".into(), None),
            _ if p == "defects.displacement" => ("Random displacement".into(), Some("nm")),
            _ if p == "defects.missing" => ("Probability of a missing cell".into(), None),
            _ if p == "defects.seed" => ("Random sample".into(), None),
            _ => (
                p.split_once('.')
                    .map_or(p, |(_, name)| name)
                    .replace('_', " "),
                None,
            ),
        };
        AxisInfo {
            parameter: axis.parameter.clone(),
            name,
            unit: unit.map(str::to_string),
            values: axis.values.clone(),
            nominal,
        }
    }
}

/// Provenance of one slice that went into a (merged) run file.
#[derive(Serialize, Deserialize, Clone, Debug, PartialEq)]
pub struct RunSliceInfo {
    pub index: usize,
    pub count: usize,
    pub points: usize,
    pub duration_ms: u64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub host: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub job_id: Option<String>,
}

/// The `qcaforge-robustness-analysis` run file that the QCAForge
/// Robustness view saves and opens.
#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct RobustnessRun {
    pub format: String,
    pub version: u32,
    pub name: String,
    pub created_at: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub model_id: Option<String>,
    pub x: AxisInfo,
    pub y: Option<AxisInfo>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub expected_behavior: Option<ExpectedBehavior>,
    /// Logic modality the truth tables were read and scored in (missing in
    /// runs made before modalities existed: binary or ternary logic).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub logic_modality: Option<LogicModality>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub config: Option<RobustnessConfig>,
    pub columns: Vec<RobustnessColumn>,
    pub reference_truth_table: Option<TruthTableData>,
    pub points: Vec<SweepPoint>,
    pub cancelled: bool,
    /// Wall-clock time of the run (of the longest slice for a merged run).
    pub duration_ms: u64,
    /// Sum of the simulation times of all points.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cpu_ms: Option<u64>,
    /// The slices a merged run was combined from.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub slices: Vec<RunSliceInfo>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub source_files: Option<Vec<String>>,
    /// The cells `defects.cell` selects (sweeps over it).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub defect_cells: Vec<DefectCellInfo>,
}

impl RobustnessRun {
    pub fn from_result(name: &str, result: RobustnessResult) -> Self {
        let cpu_ms = result.points.iter().map(|p| p.duration_ms).sum();
        RobustnessRun {
            format: ROBUSTNESS_RUN_FORMAT.into(),
            version: ROBUSTNESS_RUN_VERSION,
            name: name.into(),
            created_at: chrono::Utc::now().to_rfc3339(),
            model_id: Some(result.model_id),
            x: AxisInfo::new(&result.config.x_axis, Some(result.nominal_x)),
            y: result
                .config
                .y_axis
                .as_ref()
                .map(|axis| AxisInfo::new(axis, result.nominal_y)),
            expected_behavior: Some(result.config.expected_behavior),
            logic_modality: result.logic_modality,
            columns: result.columns,
            reference_truth_table: result.reference_truth_table,
            points: result.points,
            cancelled: result.cancelled,
            duration_ms: result.duration_ms,
            cpu_ms: Some(cpu_ms),
            slices: Vec::new(),
            source_files: None,
            config: Some(result.config),
            defect_cells: result.defect_cells,
        }
    }

    /// Reads and checks a run file.
    pub fn from_json(contents: &str) -> Result<Self, String> {
        let run: RobustnessRun =
            serde_json::from_str(contents).map_err(|e| format!("Invalid run file: {}", e))?;
        if run.format != ROBUSTNESS_RUN_FORMAT {
            return Err("Not a QCAForge robustness analysis file".into());
        }
        Ok(run)
    }

    /// Number of points of the complete sweep grid.
    pub fn grid_size(&self) -> usize {
        self.x.values.len() * self.y.as_ref().map_or(1, |y| y.values.len())
    }

    /// Grid coordinates `(ix, iy)` without a point.
    pub fn missing_points(&self) -> Vec<(usize, usize)> {
        let present: HashSet<(usize, usize)> = self.points.iter().map(|p| (p.ix, p.iy)).collect();
        let ny = self.y.as_ref().map_or(1, |y| y.values.len());
        (0..ny)
            .flat_map(|iy| (0..self.x.values.len()).map(move |ix| (ix, iy)))
            .filter(|key| !present.contains(key))
            .collect()
    }
}

/// How critical one cell is: the result of a defect enumeration (a sweep
/// over `defects.cell`, optionally with `defects.kind` or `defects.cell2`).
#[derive(Serialize, Deserialize, Clone, Debug, PartialEq)]
pub struct CellCriticality {
    pub cell: DefectCellInfo,
    /// Defects of the cell that were simulated.
    pub defects: usize,
    /// Of them, the defects after which the circuit is not fully correct.
    pub failing: usize,
    /// `failing / defects`.
    pub criticality: f64,
    /// Mean accuracy over the cell's defects.
    pub mean_accuracy: f64,
    /// The failing defects, e.g. `stuck at A` or `missing with cell 4`.
    pub failing_defects: Vec<String>,
}

/// Per-cell criticality of a defect enumeration run.
pub fn cell_criticality(run: &RobustnessRun) -> Result<Vec<CellCriticality>, String> {
    let on_x = run.x.parameter == "defects.cell";
    let on_y = run
        .y
        .as_ref()
        .is_some_and(|y| y.parameter == "defects.cell");
    if !on_x && !on_y {
        return Err("The run is not a sweep over defects.cell".into());
    }
    if run.defect_cells.is_empty() {
        return Err("The run file does not list the defect cells (made before QCASim 1.5?)".into());
    }
    let other = if on_x { run.y.as_ref() } else { Some(&run.x) };
    let mut result: Vec<CellCriticality> = run
        .defect_cells
        .iter()
        .map(|cell| CellCriticality {
            cell: cell.clone(),
            defects: 0,
            failing: 0,
            criticality: 0.0,
            mean_accuracy: 0.0,
            failing_defects: Vec::new(),
        })
        .collect();
    for point in &run.points {
        let (cell_value, other_value) = if on_x {
            (point.x, point.y)
        } else {
            (point.y.unwrap_or(-1.0), Some(point.x))
        };
        if cell_value < -0.5 {
            continue;
        }
        let Some(entry) = result.get_mut(cell_value.round() as usize) else {
            continue;
        };
        let Some(accuracy) = point.accuracy else {
            continue;
        };
        let defect = match (other.map(|a| a.parameter.as_str()), other_value) {
            (Some("defects.kind"), Some(kind)) => DEFECT_TYPE_NAMES
                .get(kind.round() as usize)
                .unwrap_or(&"?")
                .to_string(),
            (Some("defects.cell2"), Some(second)) if second >= -0.5 => {
                format!("missing with cell {}", second.round() as i64)
            }
            (Some(parameter), Some(value)) => format!("missing, {}={}", parameter, value),
            _ => "missing".to_string(),
        };
        entry.defects += 1;
        entry.mean_accuracy += accuracy;
        if !point.is_correct() {
            entry.failing += 1;
            entry.failing_defects.push(defect);
        }
    }
    for entry in &mut result {
        if entry.defects > 0 {
            entry.mean_accuracy /= entry.defects as f64;
            entry.criticality = entry.failing as f64 / entry.defects as f64;
        } else {
            entry.mean_accuracy = f64::NAN;
            entry.criticality = f64::NAN;
        }
    }
    Ok(result)
}

/// Summary of a merge.
#[derive(Debug, Clone, PartialEq)]
pub struct MergeReport {
    pub runs: usize,
    pub points: usize,
    pub duplicates: usize,
    pub missing: usize,
}

/// Combines the run files of the slices of one sweep (or any runs of the
/// same sweep that cover different points) into one run file. All runs must
/// describe the same sweep, model, columns and reference truth table. Points
/// present in several runs are kept once (the first occurrence).
pub fn merge_runs(
    name: &str,
    runs: Vec<RobustnessRun>,
) -> Result<(RobustnessRun, MergeReport), String> {
    let mut runs = runs.into_iter();
    let mut merged = runs.next().ok_or("No run files to merge")?;
    let mut count = 1;
    let slice_info = |run: &RobustnessRun| -> Vec<RunSliceInfo> {
        if !run.slices.is_empty() {
            return run.slices.clone();
        }
        let slice = run.config.as_ref().and_then(|c| c.slice);
        vec![RunSliceInfo {
            index: slice.map_or(0, |s| s.index),
            count: slice.map_or(1, |s| s.count),
            points: run.points.len(),
            duration_ms: run.duration_ms,
            host: None,
            job_id: None,
        }]
    };
    let mut slices = slice_info(&merged);
    let mut seen: HashSet<(usize, usize)> = merged.points.iter().map(|p| (p.ix, p.iy)).collect();
    let mut duplicates = 0;
    for run in runs {
        count += 1;
        let same_sweep = match (&merged.config, &run.config) {
            (Some(a), Some(b)) => a.same_sweep(b),
            (None, None) => {
                merged.x.values == run.x.values
                    && merged.y.as_ref().map(|y| &y.values) == run.y.as_ref().map(|y| &y.values)
            }
            _ => false,
        };
        if !same_sweep {
            return Err(format!(
                "Run '{}' is not a slice of the same sweep",
                run.name
            ));
        }
        if merged.model_id != run.model_id {
            return Err(format!(
                "Run '{}' uses a different simulation model",
                run.name
            ));
        }
        if merged.columns != run.columns {
            return Err(format!(
                "Run '{}' has different input/output cells",
                run.name
            ));
        }
        if merged.reference_truth_table.is_none() {
            merged.reference_truth_table = run.reference_truth_table.clone();
        } else if run.reference_truth_table.is_some()
            && run.reference_truth_table != merged.reference_truth_table
        {
            return Err(format!(
                "Run '{}' has a different reference truth table (was the nominal design changed?)",
                run.name
            ));
        }
        slices.extend(slice_info(&run));
        merged.cancelled |= run.cancelled;
        merged.duration_ms = merged.duration_ms.max(run.duration_ms);
        for point in run.points {
            if seen.insert((point.ix, point.iy)) {
                merged.points.push(point);
            } else {
                duplicates += 1;
            }
        }
    }
    merged.points.sort_by_key(|p| (p.iy, p.ix));
    merged.cpu_ms = Some(merged.points.iter().map(|p| p.duration_ms).sum());
    merged.name = name.into();
    merged.created_at = chrono::Utc::now().to_rfc3339();
    slices.sort_by_key(|s| (s.count, s.index));
    merged.slices = slices;
    if let Some(config) = merged.config.as_mut() {
        config.slice = None;
    }
    let report = MergeReport {
        runs: count,
        points: merged.points.len(),
        duplicates,
        missing: merged.missing_points().len(),
    };
    Ok((merged, report))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::objects::cell::QCACell;

    fn row(values: &str) -> Vec<Option<char>> {
        values
            .chars()
            .map(|c| if c == '-' { None } else { Some(c) })
            .collect()
    }

    #[test]
    fn parses_parameter_ids() {
        assert_eq!("geometry.cell_size".parse(), Ok(SweepTarget::CellSize));
        assert_eq!("geometry.layer_z:1".parse(), Ok(SweepTarget::LayerZ(1)));
        assert_eq!(
            "geometry.cell_offset_y:O2".parse(),
            Ok(SweepTarget::CellOffset {
                label: "O2".into(),
                axis: 1
            })
        );
        assert_eq!(
            "model.relative_permitivity".parse(),
            Ok(SweepTarget::Model("relative_permitivity".into()))
        );
        assert_eq!(
            "clock.amplitude_max".parse(),
            Ok(SweepTarget::Clock("amplitude_max".into()))
        );
        assert!("geometry.layer_z".parse::<SweepTarget>().is_err());
        assert!("foo.bar".parse::<SweepTarget>().is_err());
        assert!("model.".parse::<SweepTarget>().is_err());
    }

    #[test]
    fn wire_accuracy_matches_script() {
        let wire = ExpectedBehavior::Wire;
        assert_eq!(wire.row_accuracy(&row("AAA")), 1.0);
        assert_eq!(wire.row_accuracy(&row("AAB")), 0.5);
        assert_eq!(wire.row_accuracy(&row("CD")), 1.0);
        assert_eq!(wire.row_accuracy(&row("A-")), 0.0);
        assert_eq!(wire.row_accuracy(&row("-B")), 1.0);
    }

    #[test]
    fn inverter_accuracy_matches_script() {
        let inverter = ExpectedBehavior::Inverter;
        assert_eq!(inverter.row_accuracy(&row("AxB")), 1.0);
        assert_eq!(inverter.row_accuracy(&row("BA")), 1.0);
        assert_eq!(inverter.row_accuracy(&row("DC")), 1.0);
        assert_eq!(inverter.row_accuracy(&row("AA")), 0.0);
    }

    #[test]
    fn majority_matches_script_table() {
        // Every entry of analyze_truth.py's _cmp_majority table.
        let table = [
            "AAAA", "AABA", "AACA", "ABAA", "ABBB", "ABCC", "ACAA", "ACBC", "ACCC", "BAAA", "BABB",
            "BACC", "BBAB", "BBBB", "BBCB", "BCAC", "BCBB", "BCCC", "CAAA", "CABC", "CACC", "CBAC",
            "CBBB", "CBCC", "CCAC", "CCBC", "CCCC",
        ];
        for entry in table {
            assert_eq!(
                ExpectedBehavior::Majority.row_accuracy(&row(entry)),
                1.0,
                "{}",
                entry
            );
        }
        assert_eq!(ExpectedBehavior::Majority.row_accuracy(&row("AABB")), 0.0);
        assert_eq!(ExpectedBehavior::Majority.row_accuracy(&row("AA-A")), 0.0);
    }

    #[test]
    fn sequential_circuits_match_script() {
        let memory = ExpectedBehavior::MemoryCell;
        assert_eq!(memory.row_accuracy(&row("BAA")), 1.0);
        assert_eq!(memory.row_accuracy(&row("BAB")), 0.0);
        assert_eq!(memory.row_accuracy(&row("-AB")), 1.0);

        let flipflop = ExpectedBehavior::Flipflop1;
        // (g1, flip) -> q, row order is [flip, g1, q]
        for (flip, g1, q) in [
            ('A', 'A', 'A'),
            ('B', 'A', 'A'),
            ('C', 'A', 'A'),
            ('A', 'B', 'B'),
            ('B', 'B', 'A'),
            ('C', 'B', 'A'),
            ('A', 'C', 'A'),
            ('B', 'C', 'C'),
            ('C', 'C', 'C'),
        ] {
            let r = vec![Some(flip), Some(g1), Some(q)];
            assert_eq!(flipflop.row_accuracy(&r), 1.0, "{:?}", r);
        }
    }

    #[test]
    fn scoring_depends_on_the_logic_modality() {
        let q = LogicModality::Quaternary;
        let b = LogicModality::Binary;
        // Quaternary logic keeps C and D apart; an inverter swaps them.
        assert_eq!(ExpectedBehavior::Wire.row_accuracy_in(q, &row("CD")), 0.0);
        assert_eq!(ExpectedBehavior::Wire.row_accuracy_in(q, &row("CC")), 1.0);
        assert_eq!(
            ExpectedBehavior::Inverter.row_accuracy_in(q, &row("CD")),
            1.0
        );
        assert_eq!(
            ExpectedBehavior::Inverter.row_accuracy_in(q, &row("CC")),
            0.0
        );
        // Vector majority of three different values.
        assert_eq!(
            ExpectedBehavior::Majority.row_accuracy_in(q, &row("ABCC")),
            1.0
        );
        assert_eq!(
            ExpectedBehavior::Majority.row_accuracy_in(q, &row("ACDA")),
            1.0
        );
        assert_eq!(
            ExpectedBehavior::Majority.row_accuracy_in(q, &row("ACDC")),
            0.0
        );
        // Binary logic: C and D are not a value.
        assert_eq!(ExpectedBehavior::Wire.row_accuracy_in(b, &row("AC")), 0.0);
        assert_eq!(
            ExpectedBehavior::Majority.row_accuracy_in(b, &row("ABBB")),
            1.0
        );
        // Ternary-only comparisons refuse other modalities.
        assert!(ExpectedBehavior::TernaryFlipflop
            .validate_modality(q)
            .is_err());
        assert!(ExpectedBehavior::TernaryFlipflop
            .validate_modality(LogicModality::Ternary)
            .is_ok());
        assert!(ExpectedBehavior::Wire.validate_modality(b).is_ok());
        // Reference rows compare C and D exactly in quaternary logic.
        let reference = TruthTableData {
            rows: vec![row("AC"), row("BD")],
        };
        let table = TruthTableData {
            rows: vec![row("AD"), row("BD")],
        };
        let (quaternary, _) = score_table_in(
            q,
            ExpectedBehavior::Reference,
            &table,
            Some(&reference),
            &[false, true],
        );
        let (ternary, _) = score_table_in(
            LogicModality::Ternary,
            ExpectedBehavior::Reference,
            &table,
            Some(&reference),
            &[false, true],
        );
        assert_eq!(quaternary, 0.5);
        assert_eq!(ternary, 1.0);
    }

    #[test]
    fn ternary_flipflop_is_scored_sequentially() {
        // Columns T, R, Q: reset, toggle, toggle, hold, clear, toggle (0 stays 0), wrong hold.
        let table = TruthTableData {
            rows: vec![
                row("AAA"),
                row("BBB"),
                row("BBA"),
                row("ABA"),
                row("CBC"),
                row("BBD"),
                row("ABB"),
            ],
        };
        let (accuracy, rows) = score_table(ExpectedBehavior::TernaryFlipflop, &table, None, &[]);
        assert_eq!(rows, vec![1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0]);
        assert!((accuracy - 6.0 / 7.0).abs() < 1e-12);
        assert_eq!(expected_ternary_flipflop('B', 'A', Some('C')), Some('A'));
        assert_eq!(expected_ternary_flipflop('B', 'B', None), None);
    }

    #[test]
    fn reference_accuracy_ignores_inputs_and_undefined_reference() {
        let reference = TruthTableData {
            rows: vec![row("AB"), row("BA"), row("A-")],
        };
        let table = TruthTableData {
            rows: vec![row("BB"), row("BB"), row("AA")],
        };
        let accuracy = table_accuracy(
            ExpectedBehavior::Reference,
            &table,
            Some(&reference),
            &[false, true],
        );
        assert!((accuracy - 2.0 / 3.0).abs() < 1e-12);
    }

    #[test]
    fn empty_table_is_fully_accurate() {
        let table = TruthTableData { rows: vec![] };
        assert_eq!(
            table_accuracy(ExpectedBehavior::Wire, &table, None, &[]),
            1.0
        );
    }

    #[test]
    fn column_validation() {
        assert!(ExpectedBehavior::Majority.validate_columns(4).is_ok());
        assert!(ExpectedBehavior::Majority.validate_columns(3).is_err());
        assert!(ExpectedBehavior::Wire.validate_columns(1).is_err());
    }

    fn load_example_raw(name: &str) -> Value {
        let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("../examples")
            .join(name);
        let contents = std::fs::read_to_string(path).unwrap();
        let mut file: Value = serde_json::from_str(&contents).unwrap();
        // Older examples predate these fields; the GUI always sends them.
        let settings = file["design"]["simulation_settings"]
            .as_object_mut()
            .unwrap();
        settings
            .entry("use_custom_input_sequence")
            .or_insert(Value::Bool(false));
        settings
            .entry("custom_input_sequence")
            .or_insert(Value::Array(vec![]));
        file["design"].take()
    }

    fn load_example(name: &str) -> QCADesign {
        serde_json::from_value(load_example_raw(name)).unwrap()
    }

    #[test]
    fn merge_missing_keeps_gui_fields() {
        let mut target = serde_json::json!({"layers": [{"z": 1}], "a": {"b": 2}});
        let source =
            serde_json::json!({"layers": [{"z": 0, "visible": true}], "a": {"b": 3, "c": 4}});
        merge_missing(&mut target, &source);
        assert_eq!(
            target,
            serde_json::json!({"layers": [{"z": 1, "visible": true}], "a": {"b": 2, "c": 4}})
        );
    }

    fn sweep_point_accuracy(design: &QCADesign, assignments: &[(&SweepTarget, f64)]) -> f64 {
        let variant = create_variant(design, assignments).unwrap();
        let simulation = simulate(&variant, &AtomicBool::new(false), |_| {})
            .unwrap()
            .unwrap();
        let thresholds = TruthTableThresholds {
            clock: 0.05,
            logical: 0.05,
            value: 0.8,
        };
        let table = compute_truth_table(&variant, &simulation, &HashMap::new(), thresholds);
        table_accuracy(ExpectedBehavior::Wire, &table, None, &[])
    }

    #[test]
    fn variants_change_the_right_fields() {
        let design = load_example("line.qcd");
        let cell_size = SweepTarget::CellSize;
        let offset = SweepTarget::CellOffset {
            label: "O2".into(),
            axis: 1,
        };
        let permittivity = SweepTarget::Model("relative_permitivity".into());
        let cycles = SweepTarget::Clock("num_cycles".into());

        assert_eq!(get_parameter(&design, &cell_size).unwrap(), 60.0);
        assert!((get_parameter(&design, &SweepTarget::DotRadius).unwrap() - 14.0).abs() < 1e-9);

        let variant = create_variant(
            &design,
            &[
                (&offset, 5.0),
                (&cell_size, 120.0),
                (&permittivity, 10.5),
                (&cycles, 2.4),
            ],
        )
        .unwrap();
        let o2 = |d: &QCADesign| {
            d.layers[0]
                .cells
                .iter()
                .find(|c| c.label.as_deref() == Some("O2"))
                .unwrap()
                .position
        };
        // Scaled first, then offset.
        let nominal_o2 = o2(&design);
        assert_eq!(
            o2(&variant),
            [nominal_o2[0] * 2.0, nominal_o2[1] * 2.0 + 5.0]
        );
        assert_eq!(get_parameter(&variant, &cell_size).unwrap(), 120.0);
        assert_eq!(get_parameter(&variant, &permittivity).unwrap(), 10.5);
        // Whole-number options stay integers so the model can parse them.
        let settings = &variant.simulation_settings.simulation_model_settings["icha_model"];
        assert_eq!(
            settings.clock_generator_settings["num_cycles"],
            Value::from(2u64)
        );
        prepare_simulation(&variant).unwrap();

        let radius = create_variant(&design, &[(&SweepTarget::DotRadius, 20.0)]).unwrap();
        assert!((get_parameter(&radius, &SweepTarget::DotRadius).unwrap() - 20.0).abs() < 1e-9);

        assert!(create_variant(
            &design,
            &[(
                &SweepTarget::CellOffset {
                    label: "missing".into(),
                    axis: 0
                },
                1.0
            )]
        )
        .is_err());
        assert!(create_variant(&design, &[(&SweepTarget::Model("nope".into()), 1.0)]).is_err());
    }

    #[test]
    fn wire_example_is_accurate_at_nominal_geometry() {
        let design = load_example("line.qcd");
        let accuracy = sweep_point_accuracy(&design, &[(&SweepTarget::CellSize, 60.0)]);
        assert_eq!(accuracy, 1.0);
    }

    /// Parity check against `analyze_truth.py`: scores the `.qcs` files
    /// listed in `ROBUSTNESS_PARITY_QCS` (separated by `;`) as a wire.
    #[test]
    #[ignore]
    fn parity_with_script() {
        let files = std::env::var("ROBUSTNESS_PARITY_QCS").unwrap();
        let thresholds = TruthTableThresholds {
            clock: 0.05,
            logical: 0.05,
            value: 0.8,
        };
        for path in files.split(';') {
            let (design, simulation) =
                crate::simulation::file::read_from_file(File::open(path).unwrap()).unwrap();
            let table = compute_truth_table(&design, &simulation, &HashMap::new(), thresholds);
            let accuracy = table_accuracy(ExpectedBehavior::Wire, &table, None, &[]);
            println!(
                "PARITY {} {:.6}",
                std::path::Path::new(path)
                    .file_name()
                    .unwrap()
                    .to_string_lossy(),
                accuracy
            );
        }
    }

    /// Writes a displacement sweep of the line example to
    /// `ROBUSTNESS_PARITY_DIR` and prints the Rust accuracy of every point.
    #[test]
    #[ignore]
    fn generate_parity_files() {
        let dir = std::env::var("ROBUSTNESS_PARITY_DIR").unwrap();
        let design = load_example("line.qcd");
        let config: RobustnessConfig = serde_json::from_value(serde_json::json!({
            "x_axis": { "parameter": "geometry.cell_size", "values": [60.0, 90.0] },
            "y_axis": { "parameter": "geometry.cell_offset_y:O2", "values": [0.0, 8.0, 12.0, 16.0, 20.0, 30.0] },
            "expected_behavior": "wire",
            "thresholds": { "clock": 0.05, "logical": 0.05, "value": 0.8 },
            "output_dir": dir,
            "base_name": "line",
        }))
        .unwrap();
        let context = SweepContext {
            nominal_raw: load_example_raw("line.qcd"),
            x_target: config.x_axis.parameter.parse().unwrap(),
            y_target: Some(config.y_axis.as_ref().unwrap().parameter.parse().unwrap()),
            nominal: design,
            scorer: Scorer {
                behavior: ExpectedBehavior::Wire,
                reference: None,
                output_columns: vec![false, true],
                fsm: None,
            },
            app_version: "test".into(),
            config,
        };
        for (ix, x) in [60.0, 90.0].into_iter().enumerate() {
            for (iy, y) in [0.0, 8.0, 12.0, 16.0, 20.0, 30.0].into_iter().enumerate() {
                let job = SweepJob {
                    ix,
                    iy,
                    x,
                    y: Some(y),
                };
                let point = run_job(&context, &job, &AtomicBool::new(false), |_| {}).unwrap();
                assert!(point.error.is_none(), "{:?}", point.error);
                let file = point.simulation_file.unwrap();
                println!(
                    "PARITY {} {:.6}",
                    std::path::Path::new(&file)
                        .file_name()
                        .unwrap()
                        .to_string_lossy(),
                    point.accuracy.unwrap()
                );
            }
        }
    }

    #[test]
    fn slices_partition_the_grid() {
        let slice: SweepSlice = "2/3".parse().unwrap();
        assert_eq!(slice, SweepSlice { index: 2, count: 3 });
        assert!("3/3".parse::<SweepSlice>().is_err());
        assert!("1/0".parse::<SweepSlice>().is_err());
        assert!("x".parse::<SweepSlice>().is_err());
        let config: RobustnessConfig = serde_json::from_value(serde_json::json!({
            "x_axis": { "parameter": "geometry.cell_size", "values": [1, 2, 3, 4, 5] },
            "y_axis": { "parameter": "geometry.dot_radius", "values": [1, 2] },
            "expected_behavior": "wire",
            "thresholds": { "clock": 0.05, "logical": 0.05, "value": 0.8 },
        }))
        .unwrap();
        assert_eq!(config.num_points(), 10);
        assert_eq!(slice_sizes(&config, 3), vec![4, 3, 3]);
        assert_eq!(slice_sizes(&config, 16).iter().sum::<usize>(), 10);
    }

    #[test]
    fn defects_are_reproducible_and_scale_with_their_size() {
        let design = load_example("line.qcd");
        let target = |id: &str| id.parse::<SweepTarget>().unwrap();
        let (displacement, seed) = (target("defects.displacement"), target("defects.seed"));
        let variant = |sigma: f64, sample: f64| {
            create_variant(&design, &[(&displacement, sigma), (&seed, sample)]).unwrap()
        };
        let a = variant(1.0, 3.0);
        let b = variant(1.0, 3.0);
        let c = variant(2.0, 3.0);
        let d = variant(1.0, 4.0);
        let cells = |v: &QCADesign| v.layers[0].cells.clone();
        let (nominal, a, b, c, d) = (cells(&design), cells(&a), cells(&b), cells(&c), cells(&d));
        let mut moved = 0;
        for i in 0..nominal.len() {
            assert_eq!(a[i].position, b[i].position);
            let shift = |v: &Vec<QCACell>| {
                [
                    v[i].position[0] - nominal[i].position[0],
                    v[i].position[1] - nominal[i].position[1],
                ]
            };
            if matches!(nominal[i].typ, CellType::Input | CellType::Fixed) {
                assert_eq!(shift(&a), [0.0, 0.0]);
                continue;
            }
            moved += 1;
            // Common random numbers: twice the size, twice the shift.
            assert!((shift(&c)[0] - 2.0 * shift(&a)[0]).abs() < 1e-9);
            assert!(shift(&a) != shift(&d));
        }
        assert!(moved > 0);
        assert!(create_variant(&design, &[(&target("defects.missing"), 1.5)]).is_err());
        let all_missing = create_variant(&design, &[(&target("defects.missing"), 1.0)]).unwrap();
        assert!(all_missing.layers[0]
            .cells
            .iter()
            .all(|c| c.typ != CellType::Normal));
    }

    fn line_sweep_config(slice: Option<SweepSlice>) -> RobustnessConfig {
        serde_json::from_value(serde_json::json!({
            "x_axis": { "parameter": "geometry.cell_size", "values": [40.0, 60.0, 80.0] },
            "y_axis": { "parameter": "geometry.dot_radius", "values": [10.0, 14.0] },
            "expected_behavior": "wire",
            "thresholds": { "clock": 0.05, "logical": 0.05, "value": 0.8 },
            "max_threads": 2,
            "slice": slice,
        }))
        .unwrap()
    }

    fn run_line(config: RobustnessConfig, completed: Vec<SweepPoint>) -> RobustnessResult {
        run_sweep(
            &NoObserver,
            load_example_raw("line.qcd"),
            load_example("line.qcd"),
            config,
            Arc::new(AtomicBool::new(false)),
            SweepOptions {
                completed_points: completed,
                ..Default::default()
            },
        )
        .unwrap()
    }

    #[test]
    fn sliced_and_merged_sweep_equals_full_sweep() {
        let full = RobustnessRun::from_result("full", run_line(line_sweep_config(None), vec![]));
        assert_eq!(full.points.len(), 6);
        assert!(full.missing_points().is_empty());

        let parts: Vec<RobustnessRun> = (0..3)
            .map(|index| {
                let slice = SweepSlice { index, count: 3 };
                let result = run_line(line_sweep_config(Some(slice)), vec![]);
                assert_eq!(result.points.len(), 2);
                let run = RobustnessRun::from_result("part", result);
                // Round trip through the file format.
                RobustnessRun::from_json(&serde_json::to_string(&run).unwrap()).unwrap()
            })
            .collect();
        let incomplete = merge_runs("incomplete", parts[..2].to_vec()).unwrap().1;
        assert_eq!(incomplete.missing, 2);

        let (merged, report) = merge_runs("merged", parts).unwrap();
        assert_eq!(
            report,
            MergeReport {
                runs: 3,
                points: 6,
                duplicates: 0,
                missing: 0
            }
        );
        assert_eq!(merged.slices.len(), 3);
        assert!(merged.config.as_ref().unwrap().slice.is_none());
        for (a, b) in full.points.iter().zip(&merged.points) {
            assert_eq!((a.ix, a.iy), (b.ix, b.iy));
            assert_eq!(a.accuracy, b.accuracy);
            assert_eq!(a.truth_table, b.truth_table);
        }

        let mut other = full.clone();
        other.config.as_mut().unwrap().expected_behavior = ExpectedBehavior::Inverter;
        assert!(merge_runs("bad", vec![full.clone(), other]).is_err());
    }

    #[test]
    fn completed_points_are_not_simulated_again() {
        let slice = Some(SweepSlice { index: 0, count: 2 });
        let first = run_line(line_sweep_config(slice), vec![]);
        let mut kept = first.points[..1].to_vec();
        kept[0].duration_ms = 123_456;
        // A point outside the slice is ignored.
        kept.push(SweepPoint {
            ix: 1,
            iy: 0,
            ..first.points[0].clone()
        });
        let resumed = run_line(line_sweep_config(slice), kept);
        assert_eq!(resumed.points.len(), first.points.len());
        assert_eq!(resumed.points[0].duration_ms, 123_456);
        for (a, b) in first.points.iter().zip(&resumed.points) {
            assert_eq!(a.accuracy, b.accuracy);
        }
    }

    #[test]
    fn update_order_is_a_sweepable_model_parameter() {
        // Older designs do not store the setting; its default (0) is used.
        let design = load_example("line.qcd");
        let target: SweepTarget = "model.update_order".parse().unwrap();
        assert_eq!(get_parameter(&design, &target).unwrap(), 0.0);
        for order in [0.0, 1.0, 2.0, 3.0] {
            let accuracy = sweep_point_accuracy(&design, &[(&target, order)]);
            assert_eq!(accuracy, 1.0, "update order {}", order);
        }
    }

    #[test]
    fn overlapping_dots_make_a_point_invalid() {
        // Radius 10 nm: the eight dots of a cell overlap.
        let result = run_line(line_sweep_config(None), vec![]);
        for point in &result.points {
            if point.y == Some(10.0) {
                assert!(
                    point.invalid.as_deref().unwrap().contains("overlap"),
                    "{:?}",
                    point
                );
                assert!(point.accuracy.is_none() && point.truth_table.is_none());
            } else {
                assert!(point.invalid.is_none() && point.accuracy.is_some());
            }
        }
        let mut config = line_sweep_config(None);
        config.min_dot_clearance = None;
        let unchecked = run_line(config, vec![]);
        assert!(unchecked
            .points
            .iter()
            .all(|p| p.invalid.is_none() && p.accuracy.is_some()));
    }

    #[test]
    fn modalities_are_scored_from_one_table() {
        let scorer = Scorer {
            behavior: ExpectedBehavior::Wire,
            reference: None,
            output_columns: vec![false, true],
            fsm: None,
        };
        let table = TruthTableData {
            rows: vec![row("AA"), row("BB"), row("CC"), row("DC")],
        };
        let scores = scorer.score_modalities(LogicModality::Quaternary, &table);
        assert_eq!(scores[&LogicModality::Quaternary], 0.75);
        assert_eq!(scores[&LogicModality::Ternary], 1.0);
        assert_eq!(scores[&LogicModality::Binary], 1.0);
        // A binary design is scored in binary logic only.
        let binary = TruthTableData {
            rows: vec![row("AA"), row("BA")],
        };
        let scores = scorer.score_modalities(LogicModality::Binary, &binary);
        assert_eq!(scores.len(), 1);
        assert_eq!(scores[&LogicModality::Binary], 0.5);
        // Sequential behaviours need the whole sequence in the modality.
        let flipflop = Scorer {
            behavior: ExpectedBehavior::TernaryFlipflop,
            ..scorer
        };
        let table = TruthTableData {
            rows: vec![row("AAA"), row("BBB"), row("CBC")],
        };
        let scores = flipflop.score_modalities(LogicModality::Ternary, &table);
        assert_eq!(
            scores.keys().copied().collect::<Vec<_>>(),
            vec![LogicModality::Ternary]
        );
    }

    fn line_with_normal_cell() -> (Value, QCADesign) {
        let mut raw = load_example_raw("line.qcd");
        // O2 becomes a normal cell, the only candidate of defects.cell.
        raw["layers"][0]["cells"][2]["typ"] = serde_json::json!(0);
        let design = serde_json::from_value(raw.clone()).unwrap();
        (raw, design)
    }

    #[test]
    fn single_cell_defects_are_enumerated() {
        let (raw, design) = line_with_normal_cell();
        assert_eq!(defect_cells(&design).len(), 1);
        let config: RobustnessConfig = serde_json::from_value(serde_json::json!({
            "x_axis": { "parameter": "defects.cell", "values": [-1.0, 0.0] },
            "y_axis": { "parameter": "defects.kind", "values": [0.0, 1.0, 2.0, 3.0] },
            "expected_behavior": "wire",
            "thresholds": { "clock": 0.05, "logical": 0.05, "value": 0.8 },
            "max_threads": 2,
        }))
        .unwrap();
        let result = run_sweep(
            &NoObserver,
            raw,
            design,
            config,
            Arc::new(AtomicBool::new(false)),
            SweepOptions::default(),
        )
        .unwrap();
        assert_eq!(result.defect_cells.len(), 1);
        for point in &result.points {
            assert!(point.error.is_none(), "{:?}", point.error);
            if point.ix == 0 {
                // No defect: every kind gives the nominal wire.
                assert_eq!(point.accuracy, Some(1.0));
            } else if point.iy > 0 {
                // A stuck cell forces its value on O3 and O4. (Without O2
                // the signal still crosses the 120 nm gap.)
                assert!(point.accuracy.unwrap() < 1.0, "{:?}", point);
            }
        }
        let run = RobustnessRun::from_result("defects", result);
        assert_eq!(run.x.name, "Defective cell");
        let criticality = cell_criticality(&run).unwrap();
        assert_eq!(criticality.len(), 1);
        assert_eq!(criticality[0].defects, 4);
        assert!(criticality[0].failing >= 3);
        assert!(criticality[0]
            .failing_defects
            .contains(&"stuck at A".to_string()));
        assert_eq!(run.defect_cells[0].label.as_deref(), Some("O2"));
        // Out-of-range cells are refused before anything is simulated.
        let (_, design) = line_with_normal_cell();
        let bad: RobustnessConfig = serde_json::from_value(serde_json::json!({
            "x_axis": { "parameter": "defects.cell", "values": [0.0, 1.0] },
            "expected_behavior": "wire",
            "thresholds": { "clock": 0.05, "logical": 0.05, "value": 0.8 },
        }))
        .unwrap();
        assert!(validate_config(&design, &bad)
            .unwrap_err()
            .contains("1 normal cells"));
    }

    #[test]
    fn numerical_sensitivity_of_a_wire_is_none() {
        let mut config = line_sweep_config(None);
        config.x_axis.values = vec![60.0];
        config.y_axis.as_mut().unwrap().values = vec![14.0];
        config.sensitivity = SensitivityConfig {
            update_orders: vec![0, 1, 3],
            substep_factor: Some(2),
        };
        let result = run_line(config, vec![]);
        let sensitivity = result.points[0].sensitivity.as_ref().unwrap();
        // The own order (0) is skipped.
        let settings: Vec<&str> = sensitivity
            .checks
            .iter()
            .map(|c| c.setting.as_str())
            .collect();
        assert_eq!(
            settings,
            vec!["update_order=1", "update_order=3", "time_substeps=2"]
        );
        assert!(!sensitivity.sensitive, "{:?}", sensitivity);
        let margins = result.points[0].margins.as_ref().unwrap();
        assert!(margins.polarization_min > 0.0);
        assert!(margins.energy_min.unwrap() > 0.0);
        assert_eq!(
            result.points[0].modality_accuracy[&LogicModality::Ternary],
            1.0
        );
    }

    #[test]
    fn value_formatting() {
        assert_eq!(format_value(60.0), "60");
        assert_eq!(format_value(14.5), "14.5");
        assert_eq!(format_value(0.1 + 0.2), "0.3");
        assert_eq!(format_value(1e-6), "0.000001");
    }
}
