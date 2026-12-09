//! Registry of the built-in simulation models and construction of the model
//! a design selects. Shared by the `qca-sim` CLI, the robustness engine and
//! the QCAForge desktop application.

use crate::design::file::QCADesign;
use crate::simulation::bistable::BistableModel;
use crate::simulation::coherence::CoherenceVectorModel;
use crate::simulation::get_num_inputs;
use crate::simulation::icha::ICHAModel;
use crate::simulation::model::SimulationModelTrait;

/// A fresh instance of every built-in simulation model.
pub fn available_models() -> Vec<Box<dyn SimulationModelTrait>> {
    vec![
        Box::new(BistableModel::new()),
        Box::new(CoherenceVectorModel::new()),
        Box::new(ICHAModel::new()),
    ]
}

/// Creates the built-in model with the given unique id.
pub fn create_sim_model(model_id: &str) -> Option<Box<dyn SimulationModelTrait>> {
    available_models()
        .into_iter()
        .find(|model| model.get_unique_id() == model_id)
}

/// Builds the simulation model selected in `design` (with its model and clock
/// generator settings applied) and validates the custom input sequence, if
/// one is enabled.
pub fn prepare_simulation(
    design: &QCADesign,
) -> Result<(Box<dyn SimulationModelTrait>, Option<Vec<Vec<usize>>>), String> {
    let model_id = design
        .simulation_settings
        .selected_simulation_model_id
        .clone()
        .ok_or("No simulation model is selected")?;
    let settings = design
        .simulation_settings
        .simulation_model_settings
        .get(&model_id)
        .ok_or(format!("Design has no settings for model '{}'", model_id))?;

    let mut model = create_sim_model(&model_id).ok_or("No model with such id exists")?;
    model
        .deserialize_model_settings(&settings.model_settings.to_string())
        .map_err(|e| format!("Error parsing model settings: {}", e))?;
    model
        .deserialize_clock_generator_settings(&settings.clock_generator_settings.to_string())
        .map_err(|e| format!("Error parsing clock generator settings: {}", e))?;

    design.validate_logic_modality()?;
    let num_inputs = get_num_inputs(&design.layers);
    let num_states = design.num_input_states();
    let polarization_count = design.polarization_count().unwrap_or(1);

    let custom_input_sequence = if design.simulation_settings.use_custom_input_sequence {
        let sequence = design.simulation_settings.custom_input_sequence.clone();
        if sequence.is_empty() {
            return Err("Custom input sequence is enabled but has no vectors".into());
        }
        if sequence.iter().any(|vector| vector.len() != num_inputs) {
            return Err(format!(
                "Every vector in the custom input sequence must have exactly {} value(s), one per input",
                num_inputs
            ));
        }
        if let Some(state) = sequence
            .iter()
            .flatten()
            .find(|state| **state >= num_states)
        {
            return Err(format!(
                "The custom input sequence uses state {} ({}), but {} logic has only {} ({})",
                state,
                crate::objects::modality::STATE_LETTERS
                    .get(*state)
                    .map(|c| c.to_string())
                    .unwrap_or_else(|| "?".into()),
                design.logic_modality(),
                num_states,
                crate::objects::modality::STATE_LETTERS[..num_states.min(4)]
                    .iter()
                    .collect::<String>()
            ));
        }
        Some(sequence)
    } else if num_states != 2 * polarization_count {
        // The modality uses fewer values than the cell has states (ternary or
        // binary logic with eight-dot cells): enumerate only those values,
        // in the order the input generator enumerates all of them.
        Some(exhaustive_input_sequence(num_inputs, num_states))
    } else {
        None
    };

    Ok((model, custom_input_sequence))
}

/// Every combination of `num_states` values for `num_inputs` inputs, in the
/// order `CellInputGenerator` enumerates combinations (the first input
/// changes fastest).
pub fn exhaustive_input_sequence(num_inputs: usize, num_states: usize) -> Vec<Vec<usize>> {
    let count = num_states.pow(num_inputs as u32);
    (0..count)
        .map(|mut index| {
            (0..num_inputs)
                .map(|_| {
                    let state = index % num_states;
                    index /= num_states;
                    state
                })
                .collect()
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exhaustive_sequence_order() {
        assert_eq!(
            exhaustive_input_sequence(2, 3),
            vec![
                vec![0, 0],
                vec![1, 0],
                vec![2, 0],
                vec![0, 1],
                vec![1, 1],
                vec![2, 1],
                vec![0, 2],
                vec![1, 2],
                vec![2, 2]
            ]
        );
        assert_eq!(exhaustive_input_sequence(0, 3), vec![Vec::<usize>::new()]);
    }
}
