use clap::builder::PathBufValueParser;
use clap::{Arg, ArgMatches, Command};
use indicatif::{ProgressBar, ProgressStyle};
use qca_core::design::check::{check_design, IssueSeverity};
use qca_core::design::file::{QCADesignFile, DESIGN_FILE_EXTENSION};
use qca_core::simulation::file::{write_to_file, SIMULATION_FILE_EXTENSION};
use qca_core::simulation::models::prepare_simulation;
use qca_core::simulation::{get_num_samples, run_simulation_async, SimulationProgress};
use std::error::Error;
use std::fs;
use std::fs::File;

pub fn get_sim_subcommand() -> Command {
    Command::new("sim")
        .about("Run the QCA simulation")
        .arg(
            Arg::new("filename")
                .help(format!(
                    "Input .{DESIGN_FILE_EXTENSION} filename for simulating"
                ))
                .value_parser(PathBufValueParser::default())
                .required(true),
        )
        .arg(
            Arg::new("output")
                .short('o')
                .long("output")
                .help(format!(
                    "Output .{SIMULATION_FILE_EXTENSION} filename for simulation results"
                ))
                .value_parser(PathBufValueParser::default())
                .required(false),
        )
}

pub fn run_sim(matches: &ArgMatches) -> Result<(), Box<dyn Error>> {
    let input = matches.get_one::<std::path::PathBuf>("filename").unwrap();
    let output = if let Some(output) = matches.get_one::<std::path::PathBuf>("output") {
        output
    } else {
        &input.with_extension(SIMULATION_FILE_EXTENSION)
    };

    if !input.exists() {
        return Err(format!("File does not exist: {}", input.display()).into());
    }

    let contents = fs::read_to_string(input)?;

    let qca_design_file: QCADesignFile = serde_json::from_str(&contents)
        .map_err(|e| format!("Invalid design file {}: {}", input.display(), e))?;
    let qca_design = qca_design_file.design;

    // Layout problems are reported, but do not stop the simulation.
    for issue in check_design(&qca_design)
        .iter()
        .filter(|i| i.severity != IssueSeverity::Info)
    {
        eprintln!("design check: {}", issue.message);
    }

    let (sim_model, custom_input_sequence) = prepare_simulation(&qca_design)?;

    let max_samples = get_num_samples(
        &sim_model,
        &qca_design.layers,
        &qca_design.cell_architectures,
        custom_input_sequence.clone(),
    ) as u64;

    let (handle, progress_rx, _cancel_tx) = run_simulation_async(
        sim_model,
        qca_design.layers.clone(),
        qca_design.cell_architectures.clone(),
        custom_input_sequence,
    );

    let progress_bar = ProgressBar::new(max_samples);
    progress_bar.set_style(
        ProgressStyle::with_template(
            "{spinner:.bold.green} {msg} [{elapsed_precise}] [{wide_bar:.cyan/blue}] {pos}/{len} iterations (ETA: {eta})"
        ).unwrap()
    );
    progress_bar.set_message("Running simulation");

    for progress in progress_rx {
        match progress {
            SimulationProgress::Initializing => progress_bar.set_position(0),
            SimulationProgress::Running { .. } => progress_bar.inc(1),
            SimulationProgress::Deinitializng => progress_bar.set_position(max_samples),
        }
    }
    let simulation_data = handle.join().unwrap();

    progress_bar.set_message("Writing to file");

    let file = File::create(output).unwrap();
    write_to_file(file, &qca_design, &simulation_data)?;

    progress_bar.finish_and_clear();
    println!("Simulation written to: {}", output.to_str().unwrap());

    if let Some(convergence) = &simulation_data.metadata.convergence {
        let samples = simulation_data.metadata.num_samples.max(1);
        let substeps = qca_core::simulation::models::prepare_simulation(&qca_design)
            .map(|(model, _)| model.get_model_settings().get_time_substeps().max(1))
            .unwrap_or(1);
        println!(
            "Iterations per relaxation step: {:.2} on average, at most {} (limit {}; {} step{} per sample)",
            convergence.total_iterations as f64 / (samples * substeps) as f64,
            convergence.most_iterations,
            convergence.max_iterations,
            substeps,
            if substeps == 1 { "" } else { "s" }
        );
        if convergence.unconverged_samples > 0 {
            println!(
                "Warning: {} of {} samples did not converge (first: sample {}); increase the iteration limit or the number of samples",
                convergence.unconverged_samples,
                samples,
                convergence.first_unconverged_sample.unwrap_or(0)
            );
        }
        if convergence.unconverged_substeps > 0 {
            println!(
                "Warning: {} intermediate sub-steps did not converge (first in sample {}); the continuation between samples, and so the recorded states, may be unreliable",
                convergence.unconverged_substeps,
                convergence.first_unconverged_substep_sample.unwrap_or(0)
            );
        }
        for warning in &convergence.warnings {
            println!("Warning: {warning}");
        }
    }

    if let Some(energy) = &simulation_data.energy {
        // 1 eV = 1000 meV; QCADesigner-E reports energies in eV.
        println!(
            "Energy dissipated to the bath: {:.4e} eV in total ({} cells, {:.1} ps), {:.4e} eV per clock cycle on average ({} complete cycles)",
            energy.total.bath / 1000.0,
            energy.cells.len(),
            energy.duration,
            energy.average_per_cycle.bath / 1000.0,
            energy.cycles.len()
        );
        println!(
            "Per clock cycle, energy given to the clock: {:.4e} eV, to neighbouring cells: {:.4e} eV, balance (bath + clock + neighbours): {:.4e} eV",
            energy.average_per_cycle.clock / 1000.0,
            energy.average_per_cycle.neighbours / 1000.0,
            energy.average_per_cycle.net() / 1000.0
        );
    }

    Ok(())
}
