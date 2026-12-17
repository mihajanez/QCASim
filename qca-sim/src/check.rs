use clap::builder::PathBufValueParser;
use clap::{Arg, ArgMatches, Command};
use qca_core::design::check::{check_design, DesignIssue, IssueSeverity};
use qca_core::design::file::{QCADesign, QCADesignFile, DESIGN_FILE_EXTENSION};
use qca_core::design::geometry::check_dot_geometry;
use std::error::Error;
use std::fs;
use std::path::Path;

pub fn get_check_subcommand() -> Command {
    Command::new("check")
        .about("Check a design for layout problems (overlapping cells or quantum dots, isolated or wrongly clocked cells, unlabelled inputs and outputs)")
        .arg(
            Arg::new("filename")
                .help(format!("Input .{DESIGN_FILE_EXTENSION} or .qca filename"))
                .value_parser(PathBufValueParser::default())
                .required(true),
        )
        .arg(
            Arg::new("clearance")
                .long("clearance")
                .help("Smallest allowed gap between the surfaces of two quantum dots (nm); prints the dot geometry report")
                .value_parser(clap::value_parser!(f64)),
        )
}

pub fn load_design(path: &Path) -> Result<QCADesign, Box<dyn Error>> {
    let contents = fs::read_to_string(path)?;
    if path.extension().is_some_and(|e| e == "qca") {
        return Ok(qca_core::design::qcadesigner::import_qcadesigner(&contents)?.design);
    }
    let file: QCADesignFile = serde_json::from_str(&contents)
        .map_err(|e| format!("Invalid design file {}: {}", path.display(), e))?;
    Ok(file.design)
}

pub fn print_issues(issues: &[DesignIssue]) {
    for issue in issues {
        let severity = match issue.severity {
            IssueSeverity::Error => "error",
            IssueSeverity::Warning => "warning",
            IssueSeverity::Info => "info",
        };
        println!("{severity} [{}]: {}", issue.code, issue.message);
    }
}

fn m_clearance(matches: &ArgMatches) -> Option<f64> {
    matches.get_one::<f64>("clearance").copied()
}

pub fn run_check(matches: &ArgMatches) -> Result<(), Box<dyn Error>> {
    let input = matches.get_one::<std::path::PathBuf>("filename").unwrap();
    let design = load_design(input)?;
    let issues = check_design(&design);
    print_issues(&issues);
    if let Some(clearance) = m_clearance(matches) {
        let report = check_dot_geometry(&design, clearance);
        let gap = |g: Option<f64>| g.map_or("-".to_string(), |g| format!("{:.3} nm", g));
        println!(
            "dot geometry: smallest gap within a cell {}, between cells {}; {} pair(s) closer than {} nm",
            gap(report.min_intra_cell_gap),
            gap(report.min_inter_cell_gap),
            report.conflicts.len(),
            clearance
        );
        for conflict in &report.conflicts {
            println!("  {}", conflict);
        }
        if !report.is_valid() {
            return Err("the dot geometry violates the clearance".into());
        }
    }
    let count = |s: IssueSeverity| issues.iter().filter(|i| i.severity == s).count();
    println!(
        "{}: {} errors, {} warnings, {} notes",
        input.display(),
        count(IssueSeverity::Error),
        count(IssueSeverity::Warning),
        count(IssueSeverity::Info)
    );
    if count(IssueSeverity::Error) > 0 {
        return Err("the design has errors".into());
    }
    Ok(())
}
