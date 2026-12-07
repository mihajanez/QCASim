use clap::builder::{PathBufValueParser, PossibleValuesParser};
use clap::{Arg, ArgMatches, Command};
use qca_core::design::file::{QCADesign, QCADesignFile, DESIGN_FILE_EXTENSION};
use qca_core::design::qcadesigner::{
    design_to_qcaforge_value, export_qcadesigner, import_qcadesigner, QCADESIGNER_FILE_EXTENSION,
};
use qca_core::objects::modality::LogicModality;
use serde_json::{json, Value};
use std::error::Error;
use std::fs;
use std::path::{Path, PathBuf};

pub fn get_convert_subcommand() -> Command {
    Command::new("convert")
        .about(format!(
            "Convert between QCAForge (.{DESIGN_FILE_EXTENSION}) and QCADesigner (.{QCADESIGNER_FILE_EXTENSION}) design files"
        ))
        .long_about(format!(
            "Convert between QCAForge (.{DESIGN_FILE_EXTENSION}) and QCADesigner / QCADesigner-E \
             (.{QCADESIGNER_FILE_EXTENSION}) design files. The formats are chosen by the file \
             extensions. QCADesigner supports only binary (four-dot) cells. A .{DESIGN_FILE_EXTENSION} \
             output can also be given a logic modality."
        ))
        .arg(
            Arg::new("input")
                .help(format!(
                    "Input design (.{DESIGN_FILE_EXTENSION} or .{QCADESIGNER_FILE_EXTENSION})"
                ))
                .value_parser(PathBufValueParser::default())
                .required(true),
        )
        .arg(
            Arg::new("output")
                .short('o')
                .long("output")
                .help(format!(
                    "Output design (.{DESIGN_FILE_EXTENSION} or .{QCADESIGNER_FILE_EXTENSION}); defaults to the input with the other extension"
                ))
                .value_parser(PathBufValueParser::default())
                .required(false),
        )
        .arg(
            Arg::new("modality")
                .long("modality")
                .help(format!(
                    "Logic modality of the .{DESIGN_FILE_EXTENSION} output"
                ))
                .value_parser(PossibleValuesParser::new(["binary", "ternary", "quaternary"]))
                .required(false),
        )
}

fn extension(path: &Path) -> String {
    path.extension()
        .and_then(|e| e.to_str())
        .unwrap_or("")
        .to_ascii_lowercase()
}

fn default_designer_properties() -> Value {
    json!({
        "camera_rotate_enabled": false,
        "camera_zoom_enabled": true,
        "camera_zoom_range": [1, 200],
        "cell_edit_enabled": true,
        "cell_snapping_enabled": true
    })
}

pub fn run_convert(matches: &ArgMatches) -> Result<(), Box<dyn Error>> {
    let input = matches.get_one::<PathBuf>("input").unwrap();
    let input_ext = extension(input);
    let output = match matches.get_one::<PathBuf>("output") {
        Some(output) => output.clone(),
        None if input_ext == QCADESIGNER_FILE_EXTENSION => {
            input.with_extension(DESIGN_FILE_EXTENSION)
        }
        None => input.with_extension(QCADESIGNER_FILE_EXTENSION),
    };
    let output_ext = extension(&output);
    let modality = matches
        .get_one::<String>("modality")
        .map(|m| m.parse::<LogicModality>())
        .transpose()?;

    let contents = fs::read_to_string(input)
        .map_err(|e| format!("Could not read {}: {}", input.display(), e))?;

    // Read the design (and, for a .qcd file, keep its other fields).
    let (mut design, mut file_value, warnings): (QCADesign, Option<Value>, Vec<String>) =
        match input_ext.as_str() {
            QCADESIGNER_FILE_EXTENSION => {
                let import = import_qcadesigner(&contents)
                    .map_err(|e| format!("Invalid QCADesigner file {}: {}", input.display(), e))?;
                (import.design, None, import.warnings)
            }
            DESIGN_FILE_EXTENSION => {
                let value: Value = serde_json::from_str(&contents)
                    .map_err(|e| format!("Invalid design file {}: {}", input.display(), e))?;
                let file: QCADesignFile = serde_json::from_value(value.clone())
                    .map_err(|e| format!("Invalid design file {}: {}", input.display(), e))?;
                (file.design, Some(value), Vec::new())
            }
            _ => {
                return Err(format!(
                    "Unknown input format '.{}' (use .{} or .{})",
                    input_ext, DESIGN_FILE_EXTENSION, QCADESIGNER_FILE_EXTENSION
                )
                .into())
            }
        };
    for warning in &warnings {
        eprintln!("warning: {}", warning);
    }

    match output_ext.as_str() {
        QCADESIGNER_FILE_EXTENSION => {
            if modality.is_some() {
                eprintln!(
                    "warning: --modality applies to .{} output only",
                    DESIGN_FILE_EXTENSION
                );
            }
            let export = export_qcadesigner(&design)?;
            for warning in &export.warnings {
                eprintln!("warning: {}", warning);
            }
            fs::write(&output, export.contents)?;
        }
        DESIGN_FILE_EXTENSION => {
            let mut value = match file_value.take() {
                // A QCAForge file keeps every field it has; only the modality
                // changes.
                Some(value) => value,
                None => json!({
                    "qca_forge_version": format!("qca-sim {}", env!("CARGO_PKG_VERSION")),
                    "design": design_to_qcaforge_value(&design)?,
                    "designer_properties": default_designer_properties(),
                }),
            };
            if let Some(modality) = modality {
                design.simulation_settings.logic_modality = Some(modality);
                design.validate_logic_modality()?;
                value["design"]["simulation_settings"]["logic_modality"] =
                    serde_json::to_value(modality)?;
            }
            fs::write(&output, serde_json::to_string_pretty(&value)?)?;
        }
        _ => {
            return Err(format!(
                "Unknown output format '.{}' (use .{} or .{})",
                output_ext, DESIGN_FILE_EXTENSION, QCADESIGNER_FILE_EXTENSION
            )
            .into())
        }
    }
    println!("Converted {} to {}", input.display(), output.display());
    Ok(())
}
