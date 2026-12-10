//! Reading and writing QCADesigner design files (`.qca`).
//!
//! QCADesigner 2.0 and QCADesigner-E store a design as nested
//! `[TYPE:Name]` ... `[#TYPE:Name]` blocks of `key=value` lines. Their cells
//! are binary (four-dot) cells, so only binary designs can be exchanged:
//!
//! * **Import** turns every cell layer into a QCAForge layer (cells whose dot
//!   layout differs, e.g. 45° rotated cells, go into a layer of their own at
//!   the same height), stacks the cell layers 11.5 nm apart (QCADesigner's
//!   default layer separation), maps clocks 0-3 to phase shifts 0-270°,
//!   flips the y axis (QCADesigner's points down) and keeps the exact dot
//!   positions and dot order, so a cell's polarization
//!   P = ((q0 + q2) - (q1 + q3)) / Σq reads the same in both tools. The
//!   design gets binary logic and QCADesigner's default bistable settings
//!   (selected): clock energies of 3.8e-23 J and 9.8e-22 J, QCADesigner's
//!   clipped-cosine clock, a 65 nm radius of effect, a relative permittivity
//!   of 12.9 and in-place cell updates. It also gets QCADesigner's default
//!   coherence vector settings: 1 K, a relaxation time of 1 fs, a time step
//!   of 0.1 fs, Euler integration, an 80 nm radius of effect and the clock
//!   period of QCADesigner's exhaustive simulation (70 ps / 2^(n+1) for n
//!   inputs). With these, QCAForge's bistable and coherence vector models
//!   give the same logic outputs as QCADesigner's engines on the
//!   QCADesigner-E benchmark circuits. The ICHA model is set up with the
//!   same clock waveform.
//! * **Export** writes every four-dot layer as a QCADesigner cell layer (layers
//!   at the same height share one), with the dots placed where the layer's
//!   cell architecture puts them.
//!
//! Crossover and vertical (via) cell modes are kept on import and written
//! back on export. As in QCADesigner, where they only change how a cell is
//! drawn, they do not change the simulation: every cell interacts at the
//! height of its layer.

use crate::design::file::{QCADesign, SimulationModelSettings, SimulationSettings};
use crate::objects::architecture::QCACellArchitecture;
use crate::objects::cell::{
    dot_probability_distribution_to_polarization, polarization_to_dot_probability_distribution,
    CellMode, CellType, QCACell,
};
use crate::objects::layer::QCALayer;
use crate::objects::modality::LogicModality;
use crate::simulation::models::create_sim_model;
use serde::{Deserialize, Serialize};
use serde_json::Value;
use std::collections::HashMap;
use std::fmt::Write;

pub const QCADESIGNER_FILE_EXTENSION: &str = "qca";
/// QCADesigner's default distance between cell layers, in nm.
pub const QCADESIGNER_LAYER_SEPARATION: f64 = 11.5;
/// QCADesigner's default radius of effect of the bistable engine, in nm.
pub const QCADESIGNER_RADIUS_OF_EFFECT: f64 = 65.0;
/// QCADesigner's default clock low (hold) energy, 3.8e-23 J, in meV.
pub const QCADESIGNER_CLOCK_LOW_MEV: f64 = 3.8e-23 / 1.602_176_634e-19 * 1_000.0;
/// QCADesigner's default clock high (relax) energy, 9.8e-22 J, in meV.
pub const QCADESIGNER_CLOCK_HIGH_MEV: f64 = 9.8e-22 / 1.602_176_634e-19 * 1_000.0;
/// QCADesigner's default radius of effect of the coherence vector engine, in nm.
pub const QCADESIGNER_COHERENCE_RADIUS_OF_EFFECT: f64 = 80.0;
/// Duration of QCADesigner's default coherence vector simulation, in ps; an
/// exhaustive simulation spreads 2^(n+1) clock periods over it (n inputs).
pub const QCADESIGNER_COHERENCE_DURATION_PS: f64 = 70.0;
/// QCADesigner's default grid spacing (cell pitch), in nm.
const QCADESIGNER_GRID_SPACING: f64 = 20.0;
/// QCADesigner draws cells 18 nm wide on a 20 nm grid.
const CELL_SIZE_TO_PITCH: f64 = 0.9;
const ELEMENTARY_CHARGE: f64 = 1.602_176_634e-19;

/// A design read from a QCADesigner file, with notes on what could not be
/// carried over exactly.
#[derive(Serialize, Deserialize, Debug)]
pub struct QCADesignerImport {
    pub design: QCADesign,
    pub warnings: Vec<String>,
}

/// A QCADesigner file written from a design, with notes on what could not be
/// carried over exactly.
#[derive(Serialize, Deserialize, Debug)]
pub struct QCADesignerExport {
    pub contents: String,
    pub warnings: Vec<String>,
}

// ---------------------------------------------------------------------------
// Generic block structure
// ---------------------------------------------------------------------------

#[derive(Debug, Default)]
struct Block {
    name: String,
    props: Vec<(String, String)>,
    children: Vec<Block>,
}

impl Block {
    fn prop(&self, key: &str) -> Option<&str> {
        self.props
            .iter()
            .find(|(k, _)| k == key)
            .map(|(_, v)| v.as_str())
    }

    fn num(&self, key: &str) -> Option<f64> {
        self.prop(key).and_then(|v| v.trim().parse::<f64>().ok())
    }

    fn child(&self, name: &str) -> Option<&Block> {
        self.children.iter().find(|c| c.name == name)
    }

    fn children_named<'a>(&'a self, name: &'a str) -> impl Iterator<Item = &'a Block> + 'a {
        self.children.iter().filter(move |c| c.name == name)
    }
}

/// Parses the `[NAME]`/`[#NAME]` block structure (`TYPE:` prefixes are
/// dropped). Lines that are not `key=value` pairs (bus data) are ignored.
fn parse_blocks(text: &str) -> Result<Block, String> {
    let mut stack: Vec<Block> = vec![Block {
        name: "ROOT".into(),
        ..Default::default()
    }];
    for (number, raw) in text.lines().enumerate() {
        let line = raw.trim();
        if line.is_empty() {
            continue;
        }
        if let Some(inner) = line.strip_prefix("[#").and_then(|l| l.strip_suffix(']')) {
            let name = inner.strip_prefix("TYPE:").unwrap_or(inner);
            if stack.len() < 2 || stack.last().unwrap().name != name {
                return Err(format!(
                    "Line {}: unexpected end of block '{}'",
                    number + 1,
                    name
                ));
            }
            let block = stack.pop().unwrap();
            stack.last_mut().unwrap().children.push(block);
        } else if let Some(inner) = line.strip_prefix('[').and_then(|l| l.strip_suffix(']')) {
            let name = inner.strip_prefix("TYPE:").unwrap_or(inner);
            stack.push(Block {
                name: name.to_string(),
                ..Default::default()
            });
        } else if let Some((key, value)) = line.split_once('=') {
            stack
                .last_mut()
                .unwrap()
                .props
                .push((key.trim().to_string(), value.trim().to_string()));
        }
    }
    if stack.len() != 1 {
        return Err(format!(
            "The file ends inside block '{}'",
            stack.last().unwrap().name
        ));
    }
    Ok(stack.pop().unwrap())
}

// ---------------------------------------------------------------------------
// Import
// ---------------------------------------------------------------------------

struct ImportedCell {
    position: [f64; 2],
    clock: f64,
    typ: CellType,
    polarization: f64,
    label: Option<String>,
    /// Dot positions relative to the cell centre (y up), in dot order.
    dots: Vec<[f64; 2]>,
    cell_size: f64,
    dot_diameter: f64,
}

fn round(value: f64) -> f64 {
    (value * 1e6).round() / 1e6
}

fn parse_cell(block: &Block, warnings: &mut Vec<String>) -> Result<Option<ImportedCell>, String> {
    let object = block
        .child("QCADDesignObject")
        .ok_or("A cell has no position (QCADDesignObject block)")?;
    let x = object.num("x").ok_or("A cell has no x coordinate")?;
    let y = object.num("y").ok_or("A cell has no y coordinate")?;
    let dots: Vec<&Block> = block.children_named("CELL_DOT").collect();
    if dots.len() != 4 {
        warnings.push(format!(
            "Skipped the cell at ({}, {}): it has {} dots, only four-dot cells are supported",
            x,
            y,
            dots.len()
        ));
        return Ok(None);
    }
    let typ = match block.prop("cell_function").unwrap_or("QCAD_CELL_NORMAL") {
        "QCAD_CELL_INPUT" => CellType::Input,
        "QCAD_CELL_OUTPUT" => CellType::Output,
        "QCAD_CELL_FIXED" => CellType::Fixed,
        _ => CellType::Normal,
    };
    let charges: Vec<f64> = dots
        .iter()
        .map(|d| d.num("charge").unwrap_or(0.0).max(0.0))
        .collect();
    let total: f64 = charges.iter().sum();
    let polarization = if total > 0.0 {
        ((charges[0] + charges[2]) - (charges[1] + charges[3])) / total
    } else {
        0.0
    };
    let dot_positions: Vec<[f64; 2]> = dots
        .iter()
        .map(|d| {
            [
                round(d.num("x").unwrap_or(x) - x),
                round(-(d.num("y").unwrap_or(y) - y)),
            ]
        })
        .collect();
    let label = block
        .child("QCADLabel")
        .and_then(|l| l.prop("psz"))
        .map(|s| s.to_string())
        .filter(|s| !s.is_empty())
        // QCADesigner labels fixed cells with their polarization ("-1.00").
        .filter(|s| !(typ == CellType::Fixed && s.parse::<f64>().is_ok()));
    let cell_size = block.num("cell_options.cxCell").unwrap_or(18.0);
    let dot_diameter = block
        .num("cell_options.dot_diameter")
        .or_else(|| dots[0].num("diameter"))
        .unwrap_or(5.0);
    let clock = block.num("cell_options.clock").unwrap_or(0.0).round();
    Ok(Some(ImportedCell {
        position: [round(x), round(-y)],
        clock: (clock.rem_euclid(4.0)) * 90.0,
        typ,
        polarization: polarization.clamp(-1.0, 1.0),
        label,
        dots: dot_positions,
        cell_size,
        dot_diameter,
    }))
}

fn model_defaults(model_id: &str) -> Option<(Value, Value)> {
    let model = create_sim_model(model_id)?;
    let parse = |s: Result<String, String>| {
        s.ok()
            .and_then(|s| serde_json::from_str::<Value>(&s).ok())
            .unwrap_or(Value::Object(Default::default()))
    };
    Some((
        parse(model.serialize_model_settings()),
        parse(model.serialize_clock_generator_settings()),
    ))
}

/// Simulation settings of imported designs: binary logic, the bistable model
/// with QCADesigner's default bistable settings (selected), the coherence
/// vector model with QCADesigner's default coherence vector settings (the
/// clock period of its exhaustive simulation of a design with `num_inputs`
/// inputs), and the ICHA model with QCADesigner's clock waveform.
fn imported_simulation_settings(num_inputs: usize) -> SimulationSettings {
    let mut settings = SimulationSettings::new();
    let set = |value: &mut Value, entries: &[(&str, Value)]| {
        if let Some(obj) = value.as_object_mut() {
            for (key, v) in entries {
                obj.insert((*key).into(), v.clone());
            }
        }
    };
    if let Some((model_settings, clock_generator_settings)) = model_defaults("icha_model") {
        let mut clock_generator_settings = clock_generator_settings;
        set(
            &mut clock_generator_settings,
            &[
                ("waveform", Value::from(1)),
                ("samples_per_input", Value::from(40)),
            ],
        );
        settings.simulation_model_settings.insert(
            "icha_model".into(),
            SimulationModelSettings {
                model_settings,
                clock_generator_settings,
            },
        );
    }
    if let Some((mut model_settings, mut clock_generator_settings)) =
        model_defaults("coherence_vector")
    {
        // QCADesigner's coherence vector defaults (coherence_vector.c): 1 K,
        // relaxation time 1 fs, time step 0.1 fs, Euler integration, radius
        // of effect 80 nm, relative permittivity 12.9; the duration of 70 ps
        // holds 2^(n+1) clock periods.
        set(
            &mut model_settings,
            &[
                ("temperature", Value::from(1.0)),
                ("relaxation_time", Value::from(1.0)),
                ("time_step", Value::from(0.1)),
                ("integration_method", Value::from(0)),
                (
                    "neighborhood_radius",
                    Value::from(QCADESIGNER_COHERENCE_RADIUS_OF_EFFECT),
                ),
                ("relative_permitivity", Value::from(12.9)),
            ],
        );
        let clock_period =
            QCADESIGNER_COHERENCE_DURATION_PS / 2f64.powi(num_inputs.min(30) as i32 + 1);
        set(
            &mut clock_generator_settings,
            &[
                ("waveform", Value::from(1)),
                ("amplitude_min", Value::from(QCADESIGNER_CLOCK_LOW_MEV)),
                ("amplitude_max", Value::from(QCADESIGNER_CLOCK_HIGH_MEV)),
                ("samples_per_input", Value::from(100)),
                ("clock_period", Value::from(clock_period)),
            ],
        );
        settings.simulation_model_settings.insert(
            "coherence_vector".into(),
            SimulationModelSettings {
                model_settings,
                clock_generator_settings,
            },
        );
    }
    if let Some((mut model_settings, mut clock_generator_settings)) = model_defaults("bistable") {
        // QCADesigner's bistable defaults (bistable_simulation.c): radius of
        // effect, relative permittivity, convergence tolerance, iterations
        // per sample; QCADesigner updates the cells in place.
        set(
            &mut model_settings,
            &[
                (
                    "neighborhood_radius",
                    Value::from(QCADESIGNER_RADIUS_OF_EFFECT),
                ),
                ("relative_permitivity", Value::from(12.9)),
                ("convergence_tolerance", Value::from(1e-3)),
                ("max_iterations", Value::from(100)),
                ("update_order", Value::from(0)),
            ],
        );
        set(
            &mut clock_generator_settings,
            &[
                ("waveform", Value::from(1)),
                ("amplitude_min", Value::from(QCADESIGNER_CLOCK_LOW_MEV)),
                ("amplitude_max", Value::from(QCADESIGNER_CLOCK_HIGH_MEV)),
                ("samples_per_input", Value::from(100)),
            ],
        );
        settings.simulation_model_settings.insert(
            "bistable".into(),
            SimulationModelSettings {
                model_settings,
                clock_generator_settings,
            },
        );
        settings.selected_simulation_model_id = Some("bistable".into());
    }
    settings.logic_modality = Some(LogicModality::Binary);
    settings
}

/// Reads a QCADesigner (or QCADesigner-E) design file.
pub fn import_qcadesigner(text: &str) -> Result<QCADesignerImport, String> {
    let root = parse_blocks(text)?;
    let design_block = root
        .child("DESIGN")
        .ok_or("Not a QCADesigner design file (no [TYPE:DESIGN] block)")?;
    let mut warnings = Vec::new();

    let grid_spacing = design_block
        .children_named("QCADLayer")
        .filter_map(|layer| layer.child("QCADSubstrate"))
        .find_map(|substrate| substrate.num("grid_spacing"))
        .filter(|g| *g > 0.0)
        .unwrap_or(QCADESIGNER_GRID_SPACING);

    let mut layers: Vec<QCALayer> = Vec::new();
    let mut architectures: HashMap<String, QCACellArchitecture> = HashMap::new();
    // Geometry key -> architecture id.
    let mut architecture_ids: Vec<(String, String)> = Vec::new();
    let mut cell_layer_index = 0usize;

    for layer_block in design_block.children_named("QCADLayer") {
        if layer_block.prop("type").map(|t| t.trim()) != Some("1") {
            continue;
        }
        let description = layer_block
            .prop("pszDescription")
            .filter(|d| !d.is_empty())
            .map(|d| d.to_string())
            .unwrap_or_else(|| format!("Cell layer {}", cell_layer_index + 1));
        let z_position = cell_layer_index as f64 * QCADESIGNER_LAYER_SEPARATION;
        cell_layer_index += 1;

        // QCAForge layers of this QCADesigner layer, by architecture id.
        let mut layer_of_architecture: Vec<(String, usize)> = Vec::new();
        for cell_block in layer_block.children_named("QCADCell") {
            // QCADesigner 1.x wrote the mode as TRUE (normal) / FALSE
            // (crossover).
            let mode = match cell_block.prop("cell_options.mode") {
                Some("QCAD_CELL_MODE_CROSSOVER") | Some("FALSE") => Some(CellMode::Crossover),
                Some("QCAD_CELL_MODE_VERTICAL") => Some(CellMode::Vertical),
                _ => None,
            };
            let Some(cell) = parse_cell(cell_block, &mut warnings)? else {
                continue;
            };
            let geometry_key = format!(
                "{:.3}|{:.3}|{}",
                cell.cell_size,
                cell.dot_diameter,
                cell.dots
                    .iter()
                    .map(|[x, y]| format!("{:.3},{:.3}", x, y))
                    .collect::<Vec<_>>()
                    .join(";")
            );
            let architecture_id = match architecture_ids.iter().find(|(k, _)| *k == geometry_key) {
                Some((_, id)) => id.clone(),
                None => {
                    // Standard QCADesigner cells have their dots in the
                    // corners; others (45° rotated cells) on the axes.
                    let corners = cell
                        .dots
                        .iter()
                        .all(|[x, y]| (x.abs() - y.abs()).abs() < 1e-3);
                    let base = format!(
                        "qcadesigner_{}{}",
                        format!("{}", round(cell.cell_size)).replace('.', "_"),
                        if corners { "" } else { "_rotated" }
                    );
                    let mut id = base.clone();
                    let mut n = 2;
                    while architectures.contains_key(&id) {
                        id = format!("{}_{}", base, n);
                        n += 1;
                    }
                    architectures.insert(
                        id.clone(),
                        QCACellArchitecture {
                            side_length: grid_spacing,
                            dot_diameter: cell.dot_diameter,
                            dot_count: 4,
                            dot_positions: cell.dots.clone(),
                            dot_tunnels: (0..4u8).map(|i| (i, (i + 1) % 4)).collect(),
                        },
                    );
                    architecture_ids.push((geometry_key, id.clone()));
                    id
                }
            };
            let layer_index = match layer_of_architecture
                .iter()
                .find(|(id, _)| *id == architecture_id)
            {
                Some((_, index)) => *index,
                None => {
                    let name = if layer_of_architecture.is_empty() {
                        description.clone()
                    } else {
                        format!("{} ({})", description, architecture_id)
                    };
                    layers.push(QCALayer::new(name, architecture_id.clone(), z_position));
                    layer_of_architecture.push((architecture_id.clone(), layers.len() - 1));
                    layers.len() - 1
                }
            };
            let polarization = if cell.typ == CellType::Fixed {
                cell.polarization
            } else {
                0.0
            };
            layers[layer_index].cells.push(QCACell {
                position: cell.position,
                rotation: 0.0,
                typ: cell.typ,
                clock_phase_shift: cell.clock,
                dot_probability_distribution: polarization_to_dot_probability_distribution(&[
                    polarization,
                ]),
                label: cell.label,
                mode,
            });
        }
    }

    if layers.iter().all(|l| l.cells.is_empty()) {
        return Err("The file contains no cells".into());
    }
    layers.retain(|l| !l.cells.is_empty());
    if architecture_ids.len() > 1 {
        warnings.push(format!(
            "The cells use {} different dot layouts; each got its own cell architecture and layer",
            architecture_ids.len()
        ));
    }

    let num_inputs = layers
        .iter()
        .flat_map(|l| &l.cells)
        .filter(|c| c.typ == CellType::Input)
        .count();
    Ok(QCADesignerImport {
        design: QCADesign {
            qca_core_version: crate::get_qca_core_version(),
            layers,
            cell_architectures: architectures,
            simulation_settings: imported_simulation_settings(num_inputs),
        },
        warnings,
    })
}

/// The design as QCAForge stores it in a `.qcd` file: every cell
/// architecture carries its id and a display name, every layer is visible.
pub fn design_to_qcaforge_value(design: &QCADesign) -> Result<Value, String> {
    let mut value = serde_json::to_value(design).map_err(|e| e.to_string())?;
    if let Some(architectures) = value
        .get_mut("cell_architectures")
        .and_then(|a| a.as_object_mut())
    {
        for (id, architecture) in architectures.iter_mut() {
            if let Some(obj) = architecture.as_object_mut() {
                obj.entry("id").or_insert_with(|| Value::from(id.clone()));
                obj.entry("name")
                    .or_insert_with(|| Value::from(architecture_display_name(id)));
            }
        }
    }
    if let Some(layers) = value.get_mut("layers").and_then(|l| l.as_array_mut()) {
        for layer in layers {
            if let Some(obj) = layer.as_object_mut() {
                obj.entry("visible").or_insert(Value::Bool(true));
            }
        }
    }
    Ok(value)
}

/// "qcadesigner_18_rotated" -> "QCADesigner 18 nm (rotated)".
fn architecture_display_name(id: &str) -> String {
    match id.strip_prefix("qcadesigner_") {
        Some(rest) => {
            let rotated = rest.contains("_rotated");
            let size = rest
                .split("_rotated")
                .next()
                .unwrap_or(rest)
                .replace('_', ".");
            format!(
                "QCADesigner {} nm{}",
                size,
                if rotated { " (rotated)" } else { "" }
            )
        }
        None => id.to_string(),
    }
}

// ---------------------------------------------------------------------------
// Export
// ---------------------------------------------------------------------------

fn clock_color(clock: usize) -> (u32, u32, u32) {
    match clock {
        0 => (0, 65535, 0),
        1 => (65535, 0, 65535),
        2 => (0, 65535, 65535),
        _ => (65535, 65535, 65535),
    }
}

fn write_design_object(out: &mut String, x: f64, y: f64, w: f64, h: f64, color: (u32, u32, u32)) {
    let _ = write!(
        out,
        "[TYPE:QCADDesignObject]\nx={:.6}\ny={:.6}\nbSelected=FALSE\nclr.red={}\nclr.green={}\nclr.blue={}\nbounding_box.xWorld={:.6}\nbounding_box.yWorld={:.6}\nbounding_box.cxWorld={:.6}\nbounding_box.cyWorld={:.6}\n[#TYPE:QCADDesignObject]\n",
        x,
        y,
        color.0,
        color.1,
        color.2,
        x - w / 2.0,
        y - h / 2.0,
        w,
        h
    );
}

fn function_name(typ: CellType) -> &'static str {
    match typ {
        CellType::Normal => "QCAD_CELL_NORMAL",
        CellType::Input => "QCAD_CELL_INPUT",
        CellType::Output => "QCAD_CELL_OUTPUT",
        CellType::Fixed => "QCAD_CELL_FIXED",
    }
}

/// Writes a design as a QCADesigner design file. Only designs whose layers
/// all use four-dot cells can be written.
pub fn export_qcadesigner(design: &QCADesign) -> Result<QCADesignerExport, String> {
    let mut warnings = Vec::new();
    for layer in &design.layers {
        let architecture = design
            .cell_architectures
            .get(&layer.cell_architecture_id)
            .ok_or_else(|| format!("Layer '{}' has no cell architecture", layer.name))?;
        if architecture.dot_count != 4 {
            return Err(format!(
                "QCADesigner supports only binary (four-dot) cells, but layer '{}' uses {}-dot cells",
                layer.name, architecture.dot_count
            ));
        }
    }
    if design.layers.iter().all(|l| l.cells.is_empty()) {
        return Err("The design has no cells".into());
    }
    if matches!(
        design.simulation_settings.logic_modality,
        Some(LogicModality::Ternary | LogicModality::Quaternary)
    ) {
        warnings
            .push("QCADesigner uses binary logic; the design's logic modality is not kept".into());
    }

    // Layers at the same height become one QCADesigner cell layer.
    let mut heights: Vec<f64> = design.layers.iter().map(|l| round(l.z_position)).collect();
    heights.sort_by(|a, b| a.partial_cmp(b).unwrap());
    heights.dedup();
    if heights.len() > 1 {
        let spacing_ok = heights
            .windows(2)
            .all(|w| ((w[1] - w[0]) - QCADESIGNER_LAYER_SEPARATION).abs() < 1e-6);
        if !spacing_ok {
            warnings.push(format!(
                "QCADesigner stacks cell layers {} nm apart (set in its simulation options); the layer heights are not kept",
                QCADESIGNER_LAYER_SEPARATION
            ));
        }
    }

    // Bounding box (QCADesigner coordinates, y down) for the substrate.
    let mut min = [f64::INFINITY; 2];
    let mut max = [f64::NEG_INFINITY; 2];
    let mut pitch = 0.0f64;
    for layer in &design.layers {
        let architecture = &design.cell_architectures[&layer.cell_architecture_id];
        pitch = pitch.max(architecture.side_length);
        for cell in &layer.cells {
            min[0] = min[0].min(cell.position[0]);
            max[0] = max[0].max(cell.position[0]);
            min[1] = min[1].min(-cell.position[1]);
            max[1] = max[1].max(-cell.position[1]);
        }
    }
    let margin = 10.0 * pitch.max(QCADESIGNER_GRID_SPACING);

    let mut out = String::new();
    out.push_str("[VERSION]\nqcadesigner_version=2.000000\n[#VERSION]\n[TYPE:DESIGN]\n");
    out.push_str(
        "[TYPE:QCADLayer]\ntype=3\nstatus=1\npszDescription=Drawing Layer\n[#TYPE:QCADLayer]\n",
    );
    out.push_str("[TYPE:QCADLayer]\ntype=0\nstatus=1\npszDescription=Substrate\n[TYPE:QCADSubstrate]\n[TYPE:QCADStretchyObject]\n");
    let (sx, sy) = ((min[0] + max[0]) / 2.0, (min[1] + max[1]) / 2.0);
    write_design_object(
        &mut out,
        sx,
        sy,
        max[0] - min[0] + 2.0 * margin,
        max[1] - min[1] + 2.0 * margin,
        (65535, 65535, 65535),
    );
    let _ = write!(
        out,
        "[#TYPE:QCADStretchyObject]\ngrid_spacing={:.6}\n[#TYPE:QCADSubstrate]\n[#TYPE:QCADLayer]\n",
        if pitch > 0.0 { pitch } else { QCADESIGNER_GRID_SPACING }
    );

    let mut num_inputs = 0usize;
    let mut num_outputs = 0usize;
    let mut rotated = 0usize;
    for (k, height) in heights.iter().enumerate() {
        let group: Vec<&QCALayer> = design
            .layers
            .iter()
            .filter(|l| round(l.z_position) == *height)
            .collect();
        let name = if k == 0 {
            "Main Cell Layer".to_string()
        } else {
            group
                .first()
                .map(|l| l.name.clone())
                .filter(|n| !n.is_empty())
                .unwrap_or_else(|| format!("Cell Layer {}", k + 1))
        };
        let _ = write!(
            out,
            "[TYPE:QCADLayer]\ntype=1\nstatus=0\npszDescription={}\n",
            name.replace(['\n', '\r'], " ")
        );
        for layer in group {
            let architecture = &design.cell_architectures[&layer.cell_architecture_id];
            let cell_size = architecture.side_length * CELL_SIZE_TO_PITCH;
            for cell in &layer.cells {
                let clock =
                    ((cell.clock_phase_shift.rem_euclid(360.0) / 90.0).round() as usize) % 4;
                let (x, y) = (cell.position[0], -cell.position[1]);
                let color = match cell.typ {
                    CellType::Input => (0, 0, 65535),
                    CellType::Output => (65535, 65535, 0),
                    CellType::Fixed => (65535, 32768, 0),
                    CellType::Normal => clock_color(clock),
                };
                out.push_str("[TYPE:QCADCell]\n");
                write_design_object(&mut out, x, y, cell_size, cell_size, color);
                let _ = write!(
                    out,
                    "cell_options.cxCell={:.6}\ncell_options.cyCell={:.6}\ncell_options.dot_diameter={:.6}\ncell_options.clock={}\ncell_options.mode={}\ncell_function={}\nnumber_of_dots=4\n",
                    cell_size,
                    cell_size,
                    architecture.dot_diameter,
                    clock,
                    match cell.mode {
                        Some(CellMode::Crossover) => "QCAD_CELL_MODE_CROSSOVER",
                        Some(CellMode::Vertical) => "QCAD_CELL_MODE_VERTICAL",
                        None => "QCAD_CELL_MODE_NORMAL",
                    },
                    function_name(cell.typ)
                );
                // Same rotation (degrees) the designer shows.
                let angle = cell.rotation.to_radians();
                if cell.rotation.rem_euclid(360.0) != 0.0 {
                    rotated += 1;
                }
                let distribution = if cell.dot_probability_distribution.len() == 4
                    && (cell.dot_probability_distribution.iter().sum::<f64>() - 2.0).abs() < 1e-6
                {
                    cell.dot_probability_distribution.clone()
                } else {
                    vec![0.5; 4]
                };
                for (i, [dx, dy]) in architecture.dot_positions.iter().enumerate() {
                    let rx = dx * angle.cos() - dy * angle.sin();
                    let ry = dy * angle.cos() + dx * angle.sin();
                    let _ = write!(
                        out,
                        "[TYPE:CELL_DOT]\nx={:.6}\ny={:.6}\ndiameter={:.6}\ncharge={:e}\nspin=0.000000\npotential=0.000000\n[#TYPE:CELL_DOT]\n",
                        x + rx,
                        y - ry,
                        architecture.dot_diameter,
                        distribution[i] * ELEMENTARY_CHARGE
                    );
                }
                let label = match cell.typ {
                    CellType::Input => Some(cell.label.clone().unwrap_or_else(|| {
                        num_inputs += 1;
                        format!("Input {}", num_inputs)
                    })),
                    CellType::Output => Some(cell.label.clone().unwrap_or_else(|| {
                        num_outputs += 1;
                        format!("Output {}", num_outputs)
                    })),
                    CellType::Fixed => Some(format!(
                        "{:.2}",
                        dot_probability_distribution_to_polarization(&distribution)[0]
                    )),
                    CellType::Normal => cell.label.clone(),
                };
                if let Some(label) = label.filter(|l| !l.is_empty()) {
                    let label = label.replace(['\n', '\r'], " ");
                    let width = 7.0 * label.chars().count() as f64 + 8.0;
                    out.push_str("[TYPE:QCADLabel]\n[TYPE:QCADStretchyObject]\n");
                    write_design_object(&mut out, x, y - cell_size, width, 23.0, color);
                    let _ = write!(
                        out,
                        "[#TYPE:QCADStretchyObject]\npsz={}\n[#TYPE:QCADLabel]\n",
                        label
                    );
                }
                out.push_str("[#TYPE:QCADCell]\n");
            }
        }
        out.push_str("[#TYPE:QCADLayer]\n");
    }
    out.push_str("[#TYPE:DESIGN]\n");
    if rotated > 0 {
        warnings.push(format!(
            "{} rotated cell(s) were written with their dots rotated",
            rotated
        ));
    }
    Ok(QCADesignerExport {
        contents: out,
        warnings,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    const WIRE: &str = "[VERSION]
qcadesigner_version=2.000000
[#VERSION]
[TYPE:DESIGN]
[TYPE:QCADLayer]
type=0
status=1
pszDescription=Substrate
[TYPE:QCADSubstrate]
[TYPE:QCADStretchyObject]
[TYPE:QCADDesignObject]
x=100.000000
y=100.000000
[#TYPE:QCADDesignObject]
[#TYPE:QCADStretchyObject]
grid_spacing=20.000000
[#TYPE:QCADSubstrate]
[#TYPE:QCADLayer]
[TYPE:QCADLayer]
type=1
status=0
pszDescription=Main Cell Layer
[TYPE:QCADCell]
[TYPE:QCADDesignObject]
x=100.000000
y=100.000000
[#TYPE:QCADDesignObject]
cell_options.cxCell=18.000000
cell_options.cyCell=18.000000
cell_options.dot_diameter=5.000000
cell_options.clock=0
cell_options.mode=QCAD_CELL_MODE_NORMAL
cell_function=QCAD_CELL_FIXED
number_of_dots=4
[TYPE:CELL_DOT]
x=104.500000
y=95.500000
diameter=5.000000
charge=1.602176e-19
[#TYPE:CELL_DOT]
[TYPE:CELL_DOT]
x=104.500000
y=104.500000
diameter=5.000000
charge=0.000000e+00
[#TYPE:CELL_DOT]
[TYPE:CELL_DOT]
x=95.500000
y=104.500000
diameter=5.000000
charge=1.602176e-19
[#TYPE:CELL_DOT]
[TYPE:CELL_DOT]
x=95.500000
y=95.500000
diameter=5.000000
charge=0.000000e+00
[#TYPE:CELL_DOT]
[TYPE:QCADLabel]
[TYPE:QCADStretchyObject]
[TYPE:QCADDesignObject]
x=100.000000
y=80.000000
[#TYPE:QCADDesignObject]
[#TYPE:QCADStretchyObject]
psz=1.00
[#TYPE:QCADLabel]
[#TYPE:QCADCell]
[TYPE:QCADCell]
[TYPE:QCADDesignObject]
x=120.000000
y=100.000000
[#TYPE:QCADDesignObject]
cell_options.cxCell=18.000000
cell_options.cyCell=18.000000
cell_options.dot_diameter=5.000000
cell_options.clock=1
cell_options.mode=QCAD_CELL_MODE_NORMAL
cell_function=QCAD_CELL_OUTPUT
number_of_dots=4
[TYPE:CELL_DOT]
x=124.500000
y=95.500000
diameter=5.000000
charge=8.0e-20
[#TYPE:CELL_DOT]
[TYPE:CELL_DOT]
x=124.500000
y=104.500000
diameter=5.000000
charge=8.0e-20
[#TYPE:CELL_DOT]
[TYPE:CELL_DOT]
x=115.500000
y=104.500000
diameter=5.000000
charge=8.0e-20
[#TYPE:CELL_DOT]
[TYPE:CELL_DOT]
x=115.500000
y=95.500000
diameter=5.000000
charge=8.0e-20
[#TYPE:CELL_DOT]
[TYPE:QCADLabel]
[TYPE:QCADStretchyObject]
[TYPE:QCADDesignObject]
x=120.000000
y=80.000000
[#TYPE:QCADDesignObject]
[#TYPE:QCADStretchyObject]
psz=out
[#TYPE:QCADLabel]
[#TYPE:QCADCell]
[#TYPE:QCADLayer]
[#TYPE:DESIGN]
";

    #[test]
    fn imports_cells() {
        let import = import_qcadesigner(WIRE).unwrap();
        let design = &import.design;
        assert_eq!(design.layers.len(), 1);
        let layer = &design.layers[0];
        assert_eq!(layer.cells.len(), 2);
        let architecture = &design.cell_architectures[&layer.cell_architecture_id];
        assert_eq!(architecture.dot_count, 4);
        assert_eq!(architecture.side_length, 20.0);
        // Dot 0 is the top right dot (y up after the flip).
        assert_eq!(architecture.dot_positions[0], [4.5, 4.5]);
        let fixed = &layer.cells[0];
        assert_eq!(fixed.typ, CellType::Fixed);
        assert_eq!(fixed.position, [100.0, -100.0]);
        assert_eq!(fixed.label, None);
        assert_eq!(
            dot_probability_distribution_to_polarization(&fixed.dot_probability_distribution),
            vec![1.0]
        );
        let output = &layer.cells[1];
        assert_eq!(output.typ, CellType::Output);
        assert_eq!(output.clock_phase_shift, 90.0);
        assert_eq!(output.label.as_deref(), Some("out"));
        assert_eq!(
            design.simulation_settings.logic_modality,
            Some(LogicModality::Binary)
        );
        assert_eq!(
            design
                .simulation_settings
                .selected_simulation_model_id
                .as_deref(),
            Some("bistable")
        );
        let bistable = &design.simulation_settings.simulation_model_settings["bistable"];
        assert_eq!(bistable.clock_generator_settings["waveform"], 1);
        assert!(
            (bistable.clock_generator_settings["amplitude_min"]
                .as_f64()
                .unwrap()
                - 0.2372)
                .abs()
                < 1e-4
        );
        assert!(
            (bistable.clock_generator_settings["amplitude_max"]
                .as_f64()
                .unwrap()
                - 6.1167)
                .abs()
                < 1e-4
        );
        assert_eq!(bistable.model_settings["update_order"], 0);
        // No inputs: 2 clock periods in QCADesigner's 70 ps.
        let coherence = &design.simulation_settings.simulation_model_settings["coherence_vector"];
        assert_eq!(coherence.clock_generator_settings["clock_period"], 35.0);
        assert_eq!(coherence.clock_generator_settings["waveform"], 1);
        assert_eq!(coherence.model_settings["neighborhood_radius"], 80.0);
    }

    #[test]
    fn round_trip() {
        let import = import_qcadesigner(WIRE).unwrap();
        let export = export_qcadesigner(&import.design).unwrap();
        let again = import_qcadesigner(&export.contents).unwrap();
        let a = &import.design.layers[0];
        let b = &again.design.layers[0];
        assert_eq!(a.cells.len(), b.cells.len());
        for (x, y) in a.cells.iter().zip(&b.cells) {
            assert_eq!(x.position, y.position);
            assert_eq!(x.typ, y.typ);
            assert_eq!(x.clock_phase_shift, y.clock_phase_shift);
            assert_eq!(x.label, y.label);
        }
        assert_eq!(
            import.design.cell_architectures[&a.cell_architecture_id].dot_positions,
            again.design.cell_architectures[&b.cell_architecture_id].dot_positions
        );
        assert!(export.contents.contains("psz=1.00"));
    }

    #[test]
    fn qcaforge_value_has_ids_and_names() {
        let import = import_qcadesigner(WIRE).unwrap();
        let value = design_to_qcaforge_value(&import.design).unwrap();
        let architecture = &value["cell_architectures"]["qcadesigner_18"];
        assert_eq!(architecture["id"], "qcadesigner_18");
        assert_eq!(architecture["name"], "QCADesigner 18 nm");
        assert_eq!(value["layers"][0]["visible"], true);
        assert_eq!(value["simulation_settings"]["logic_modality"], "binary");
    }

    #[test]
    fn rejects_eight_dot_cells() {
        let mut design = import_qcadesigner(WIRE).unwrap().design;
        let id = design.layers[0].cell_architecture_id.clone();
        design.cell_architectures.get_mut(&id).unwrap().dot_count = 8;
        assert!(export_qcadesigner(&design)
            .unwrap_err()
            .contains("four-dot"));
    }

    #[test]
    fn coherence_vector_energy_balances() {
        use crate::simulation::models::prepare_simulation;
        use crate::simulation::run_simulation;

        let mut design = import_qcadesigner(WIRE).unwrap().design;
        let settings = &mut design.simulation_settings;
        settings.selected_simulation_model_id = Some("coherence_vector".to_string());
        let coherence = settings
            .simulation_model_settings
            .get_mut("coherence_vector")
            .unwrap();
        let clock = &mut coherence.clock_generator_settings;
        clock["waveform"] = Value::from(2);
        clock["clock_period"] = Value::from(4.0);
        clock["samples_per_input"] = Value::from(800);
        clock["num_cycles"] = Value::from(4);
        let (model, sequence) = prepare_simulation(&design).unwrap();
        let data = run_simulation(
            model,
            design.layers.clone(),
            design.cell_architectures.clone(),
            sequence,
        );
        let energy = data
            .energy
            .expect("the coherence vector model reports energy");
        assert_eq!(energy.model, "coherence_vector");
        assert!(energy.cycles.len() >= 2);
        assert!((energy.duration - 16.0).abs() < 0.1);
        for cycle in &energy.cycles {
            assert!(cycle.bath > 0.0);
            // A cell ends each cycle in the state it started it in, so the
            // energy that leaves it sums to zero.
            assert!(cycle.net().abs() < 1e-3 * cycle.clock.abs().max(cycle.bath));
        }
        let cell_sum: f64 = energy.cells.iter().map(|c| c.total.bath).sum();
        assert!((cell_sum - energy.total.bath).abs() < 1e-9 * energy.total.bath);
    }

    #[test]
    fn rejects_unbalanced_blocks() {
        assert!(import_qcadesigner("[TYPE:DESIGN]\n[TYPE:QCADLayer]\n").is_err());
        assert!(import_qcadesigner("[VERSION]\n[#VERSION]\n").is_err());
    }
}
