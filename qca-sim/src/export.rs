use clap::builder::{PathBufValueParser, PossibleValuesParser};
use clap::{Arg, ArgMatches, Command};
use qca_core::simulation::export::{to_csv, to_vcd};
use qca_core::simulation::file::{read_from_file, SIMULATION_FILE_EXTENSION};
use std::error::Error;
use std::fs::{self, File};
use std::path::PathBuf;

pub fn get_export_subcommand() -> Command {
    Command::new("export")
        .about("Export the clock and cell polarization traces of a simulation as CSV or as a Value Change Dump (VCD) for waveform viewers")
        .arg(
            Arg::new("filename")
                .help(format!("Input .{SIMULATION_FILE_EXTENSION} filename"))
                .value_parser(PathBufValueParser::default())
                .required(true),
        )
        .arg(
            Arg::new("output")
                .short('o')
                .long("output")
                .help("Output filename (default: the input with the format's extension)")
                .value_parser(PathBufValueParser::default()),
        )
        .arg(
            Arg::new("format")
                .short('f')
                .long("format")
                .help("Output format (default: from the output extension, else csv)")
                .value_parser(PossibleValuesParser::new(["csv", "vcd"])),
        )
}

pub fn run_export(matches: &ArgMatches) -> Result<(), Box<dyn Error>> {
    let input = matches.get_one::<PathBuf>("filename").unwrap();
    let output = matches.get_one::<PathBuf>("output");
    let format = matches
        .get_one::<String>("format")
        .cloned()
        .or_else(|| {
            output
                .and_then(|o| o.extension())
                .map(|e| e.to_string_lossy().to_lowercase())
                .filter(|e| e == "vcd" || e == "csv")
        })
        .unwrap_or_else(|| "csv".to_string());
    let output = output
        .cloned()
        .unwrap_or_else(|| input.with_extension(&format));
    let (design, data) = read_from_file(File::open(input)?)?;
    let text = if format == "vcd" {
        to_vcd(&design, &data)
    } else {
        to_csv(&design, &data)
    };
    fs::write(&output, text)?;
    println!("Traces written to: {}", output.display());
    Ok(())
}
