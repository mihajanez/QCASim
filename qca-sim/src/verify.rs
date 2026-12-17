//! `qca-sim verify`: checks the truth table of a simulation against a
//! finite-state machine.

use crate::numerics::parse_delays;
use clap::builder::PathBufValueParser;
use clap::{Arg, ArgAction, ArgMatches, Command};
use qca_core::analysis::fsm::{builtin_spec, FsmMode, FsmSpec, BUILTIN_SPECS};
use qca_core::analysis::robustness::table_columns;
use qca_core::analysis::truth_table::generate_truth_table;
use qca_core::objects::cell::QCACellIndex;
use qca_core::simulation::file::read_from_file;
use std::collections::HashMap;
use std::error::Error;
use std::fs::{self, File};
use std::path::{Path, PathBuf};
use std::str::FromStr;

pub fn get_verify_subcommand() -> Command {
    Command::new("verify")
        .about("Verify the truth table of a simulation (.qcs) against a finite-state machine")
        .arg(
            Arg::new("filename")
                .help("Simulation (.qcs)")
                .value_parser(PathBufValueParser::default())
                .required(true),
        )
        .arg(
            Arg::new("fsm")
                .long("fsm")
                .help(format!(
                    "FSM specification (.json) or a built-in one: {}",
                    BUILTIN_SPECS.join(", ")
                ))
                .required(true),
        )
        .arg(
            Arg::new("strict")
                .long("strict")
                .help("Follow the machine from its initial state instead of reading each row's state from the previous outputs")
                .action(ArgAction::SetTrue),
        )
        .arg(
            Arg::new("initial")
                .long("initial")
                .help("Initial state (strict mode)"),
        )
        .arg(
            Arg::new("clock-delay")
                .short('d')
                .long("clock-delay")
                .help("Clock delay of an output, <CellIndex|CellLabel>:<ClockDelay>")
                .action(ArgAction::Append),
        )
}

/// A built-in name or a JSON file.
pub fn load_fsm(name_or_path: &str) -> Result<FsmSpec, Box<dyn Error>> {
    if let Some(spec) = builtin_spec(name_or_path) {
        return Ok(spec);
    }
    let path = Path::new(name_or_path);
    let text = fs::read_to_string(path).map_err(|e| {
        format!(
            "'{}' is neither a built-in FSM ({}) nor a readable file: {}",
            name_or_path,
            BUILTIN_SPECS.join(", "),
            e
        )
    })?;
    Ok(
        serde_json::from_str(&text)
            .map_err(|e| format!("Invalid FSM {}: {}", path.display(), e))?,
    )
}

pub fn run_verify(m: &ArgMatches) -> Result<(), Box<dyn Error>> {
    let path = m.get_one::<PathBuf>("filename").unwrap();
    let (design, simulation) = read_from_file(File::open(path)?)?;
    let mut spec = load_fsm(m.get_one::<String>("fsm").unwrap())?;
    if m.get_flag("strict") {
        spec.mode = FsmMode::Strict;
    }
    if let Some(initial) = m.get_one::<String>("initial") {
        spec.initial = Some(initial.clone());
    }
    let mut delays: HashMap<QCACellIndex, usize> = HashMap::new();
    for (cell, delay) in parse_delays(m)? {
        let index = QCACellIndex::from_str(&cell).or_else(|_| {
            design
                .layers
                .iter()
                .enumerate()
                .flat_map(|(l, layer)| {
                    layer
                        .cells
                        .iter()
                        .enumerate()
                        .map(move |(c, cell)| (l, c, cell))
                })
                .find(|(_, _, c)| c.label.as_deref() == Some(cell.as_str()))
                .map(|(l, c, _)| QCACellIndex::new(l, c))
                .ok_or_else(|| format!("No cell is labelled '{}'", cell))
        })?;
        delays.insert(index, delay);
    }
    let table = generate_truth_table(
        &design,
        &simulation,
        &simulation.metadata.stored_cells,
        delays,
        0.05,
        0.05,
        0.8,
    );
    let labels: Vec<String> = table_columns(&design)
        .into_iter()
        .map(|c| c.label)
        .collect();
    let rows: Vec<Vec<Option<char>>> = {
        let n = table
            .entries
            .iter()
            .map(|(_, v)| v.len())
            .max()
            .unwrap_or(0);
        (0..n)
            .map(|i| {
                table
                    .entries
                    .iter()
                    .map(|(_, v)| v.get(i).copied().flatten())
                    .collect()
            })
            .collect()
    };
    let modality = design.logic_modality();
    let fsm = spec.compile(&labels, modality)?;
    let verdict = fsm.verify(modality, &rows);
    println!(
        "FSM {} ({} mode, {} logic)",
        if spec.name.is_empty() {
            "?"
        } else {
            &spec.name
        },
        match spec.mode {
            FsmMode::Observed => "observed",
            FsmMode::Strict => "strict",
        },
        modality
    );
    println!("{}\texpected\tverdict", labels.join("\t"));
    for (i, row) in rows.iter().enumerate() {
        let cells: Vec<String> = row
            .iter()
            .map(|v| v.map_or("NaN".to_string(), |c| c.to_string()))
            .collect();
        let expected = verdict.expected[i]
            .as_ref()
            .map_or("-".to_string(), |e| e.iter().collect());
        let mark = if !verdict.judged[i] {
            "not judged"
        } else if verdict.row_accuracy[i] >= 1.0 {
            "ok"
        } else {
            "WRONG"
        };
        println!("{}\t{}\t{}", cells.join("\t"), expected, mark);
    }
    let judged = verdict.judged.iter().filter(|j| **j).count();
    println!(
        "\naccuracy {:.4} ({} of {} judged rows correct)",
        verdict.accuracy(),
        verdict
            .row_accuracy
            .iter()
            .zip(&verdict.judged)
            .filter(|(a, j)| **j && **a >= 1.0)
            .count(),
        judged
    );
    Ok(())
}
