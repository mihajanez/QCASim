//! `qca-sim numerics`: is a simulation result a property of the circuit or
//! of the numerics? Simulates the design with other cell update orders and
//! more time sub-steps and compares the outputs.

use crate::check::load_design;
use clap::builder::PathBufValueParser;
use clap::{value_parser, Arg, ArgAction, ArgMatches, Command};
use qca_core::analysis::robustness::{
    check_numerical_sensitivity, simulate_truth_table, table_columns, SensitivityConfig,
    TruthTableThresholds,
};
use std::collections::HashMap;
use std::error::Error;
use std::path::PathBuf;
use std::sync::atomic::AtomicBool;

pub fn get_numerics_subcommand() -> Command {
    Command::new("numerics")
        .about("Check whether the outputs of a design depend on the numerics: simulate it with other cell update orders and more time sub-steps and compare the truth tables")
        .arg(
            Arg::new("filename")
                .help("Design (.qcd)")
                .value_parser(PathBufValueParser::default())
                .required(true),
        )
        .arg(
            Arg::new("orders")
                .long("orders")
                .help("Cell update orders to compare with (0 sequential, 1 reverse, 2 random, 3 simultaneous)")
                .value_delimiter(',')
                .value_parser(value_parser!(usize))
                .default_value("0,1,2,3"),
        )
        .arg(
            Arg::new("substep_factor")
                .long("substep-factor")
                .help("Also compare with this many times as many time sub-steps (1: no)")
                .value_parser(value_parser!(usize))
                .default_value("2"),
        )
        .arg(
            Arg::new("clock-delay")
                .short('d')
                .long("clock-delay")
                .help("Clock delay of an output, <CellIndex|CellLabel>:<ClockDelay> (as for truth)")
                .action(ArgAction::Append),
        )
}

pub fn parse_delays(m: &ArgMatches) -> Result<HashMap<String, usize>, Box<dyn Error>> {
    let mut delays = HashMap::new();
    for entry in m.get_many::<String>("clock-delay").into_iter().flatten() {
        let (cell, delay) = entry
            .rsplit_once(':')
            .ok_or_else(|| format!("Clock delay '{}' must have the form <cell>:<delay>", entry))?;
        delays.insert(cell.to_string(), delay.parse()?);
    }
    Ok(delays)
}

pub fn run_numerics(m: &ArgMatches) -> Result<(), Box<dyn Error>> {
    let path = m.get_one::<PathBuf>("filename").unwrap();
    let design = load_design(path)?;
    let delays = parse_delays(m)?;
    let thresholds = TruthTableThresholds {
        clock: 0.05,
        logical: 0.05,
        value: 0.8,
    };
    let config = SensitivityConfig {
        update_orders: m.get_many::<usize>("orders").unwrap().copied().collect(),
        substep_factor: Some(*m.get_one::<usize>("substep_factor").unwrap()),
    };
    let cancel = AtomicBool::new(false);
    let (simulation, table) =
        simulate_truth_table(&design, &delays, thresholds, &cancel)?.ok_or("cancelled")?;
    if let Some(c) = &simulation.metadata.convergence {
        if c.unconverged_samples + c.unconverged_substeps > 0 {
            println!(
                "Warning: the design's own simulation has {} unconverged samples and {} unconverged sub-steps",
                c.unconverged_samples, c.unconverged_substeps
            );
        }
    }
    let result =
        check_numerical_sensitivity(&design, &table, &config, &delays, thresholds, &cancel)?
            .ok_or("cancelled")?;
    let columns = table_columns(&design);
    println!("Truth table of the design ({} rows):", table.rows.len());
    println!(
        "{}",
        columns
            .iter()
            .map(|c| c.label.as_str())
            .collect::<Vec<_>>()
            .join("\t")
    );
    for row in &table.rows {
        println!(
            "{}",
            row.iter()
                .map(|v| v.map_or("NaN".to_string(), |c| c.to_string()))
                .collect::<Vec<_>>()
                .join("\t")
        );
    }
    println!();
    println!("setting\tdiffering_rows\tunconverged\terror");
    for check in &result.checks {
        println!(
            "{}\t{}\t{}\t{}",
            check.setting,
            check.differing_rows,
            check.unconverged,
            check.error.as_deref().unwrap_or("")
        );
    }
    if result.sensitive {
        println!("\nThe outputs depend on the numerics: the result is not a property of the circuit alone.");
    } else {
        println!("\nThe outputs do not depend on the checked numerical settings.");
    }
    Ok(())
}
