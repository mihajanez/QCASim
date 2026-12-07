use std::collections::HashMap;

use crate::objects::architecture::QCACellArchitecture;
use crate::objects::layer::QCALayer;
use crate::objects::modality::LogicModality;
use serde::{Deserialize, Serialize};
use serde_inline_default::serde_inline_default;
use serde_json::Value;

pub const DESIGN_FILE_EXTENSION: &str = "qcd";

#[derive(Serialize, Deserialize, Debug)]
pub struct SimulationModelSettings {
    pub model_settings: Value,
    pub clock_generator_settings: Value,
}

#[serde_inline_default]
#[derive(Serialize, Deserialize, Debug)]
pub struct SimulationSettings {
    #[serde_inline_default(None)]
    pub selected_simulation_model_id: Option<String>,

    #[serde_inline_default(HashMap::new())]
    pub simulation_model_settings: HashMap<String, SimulationModelSettings>,

    /// When true, the simulation steps through `custom_input_sequence` in
    /// order (repeats allowed) instead of exhaustively enumerating every
    /// input combination. Kept separate from `custom_input_sequence` itself
    /// so toggling back to exhaustive doesn't discard a sequence the user
    /// built.
    #[serde_inline_default(false)]
    pub use_custom_input_sequence: bool,

    /// An ordered list of input vectors to simulate when
    /// `use_custom_input_sequence` is set. Each entry is one vector - a
    /// per-input state index (0..2*polarization_n, the same encoding
    /// CellInputGenerator's exhaustive sweep uses) in input order. The same
    /// vector may appear more than once: since the simulation is inherently
    /// sequential, a cell holding state between samples (e.g. a flip-flop)
    /// can still produce a different output the second time.
    #[serde_inline_default(Vec::new())]
    pub custom_input_sequence: Vec<Vec<usize>>,

    /// The logic modality the design works with (see
    /// [`LogicModality`]). `None` in designs saved before the setting
    /// existed: they keep their original behaviour - every state of the
    /// cell is an input value (2 for four-dot, 4 for eight-dot cells) and
    /// truth tables show C and D separately - and are scored as binary
    /// (four-dot) or ternary (eight-dot) logic.
    #[serde_inline_default(None)]
    #[serde(skip_serializing_if = "Option::is_none")]
    pub logic_modality: Option<LogicModality>,
}

#[serde_inline_default]
#[derive(Serialize, Deserialize, Debug)]
pub struct QCADesign {
    #[serde_inline_default("unknown".to_string())]
    pub qca_core_version: String,

    #[serde_inline_default(Vec::new())]
    pub layers: Vec<QCALayer>,

    #[serde_inline_default(HashMap::<String, QCACellArchitecture>::new())]
    pub cell_architectures: HashMap<String, QCACellArchitecture>,

    #[serde_inline_default(SimulationSettings::new())]
    pub simulation_settings: SimulationSettings,
}

#[derive(Serialize, Deserialize, Debug)]
pub struct QCADesignFile {
    pub design: QCADesign,
}

impl SimulationSettings {
    pub fn new() -> Self {
        Self {
            selected_simulation_model_id: None,
            simulation_model_settings: HashMap::new(),
            use_custom_input_sequence: false,
            custom_input_sequence: Vec::new(),
            logic_modality: None,
        }
    }
}

impl QCADesign {
    /// Polarization components of the cells (1 for four-dot, 2 for
    /// eight-dot cells), taken from the architecture of the first layer.
    pub fn polarization_count(&self) -> Option<usize> {
        let layer = self.layers.first()?;
        let architecture = self.cell_architectures.get(&layer.cell_architecture_id)?;
        Some((architecture.dot_count as usize / 4).max(1))
    }

    /// The modality the design works with: the one it selects, or the
    /// default of its cells (binary for four-dot, ternary for eight-dot).
    pub fn logic_modality(&self) -> LogicModality {
        self.simulation_settings
            .logic_modality
            .unwrap_or_else(|| LogicModality::default_for(self.polarization_count().unwrap_or(1)))
    }

    /// Number of values each input takes when every input combination is
    /// simulated: the modality's values, or - for designs without a
    /// modality - every state of the cell.
    pub fn num_input_states(&self) -> usize {
        match self.simulation_settings.logic_modality {
            Some(modality) => modality.num_states(),
            None => 2 * self.polarization_count().unwrap_or(1),
        }
    }

    /// Checks that the selected modality fits the cells of every layer.
    pub fn validate_logic_modality(&self) -> Result<(), String> {
        let Some(modality) = self.simulation_settings.logic_modality else {
            return Ok(());
        };
        for layer in &self.layers {
            let Some(architecture) = self.cell_architectures.get(&layer.cell_architecture_id)
            else {
                continue;
            };
            let polarization_count = architecture.dot_count as usize / 4;
            if polarization_count < modality.min_polarization_count() {
                return Err(format!(
                    "{} logic needs eight-dot cells, but layer '{}' uses {}-dot cells",
                    capitalize(modality.as_str()),
                    layer.name,
                    architecture.dot_count
                ));
            }
        }
        Ok(())
    }
}

fn capitalize(s: &str) -> String {
    let mut chars = s.chars();
    match chars.next() {
        Some(first) => first.to_uppercase().collect::<String>() + chars.as_str(),
        None => String::new(),
    }
}
