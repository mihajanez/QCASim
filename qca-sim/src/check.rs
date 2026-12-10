use clap::builder::PathBufValueParser;
use clap::{Arg, ArgMatches, Command};
use qca_core::design::check::{check_design, DesignIssue, IssueSeverity};
use qca_core::design::file::{QCADesign, QCADesignFile, DESIGN_FILE_EXTENSION};
use std::error::Error;
use std::fs;
use std::path::Path;

pub fn get_check_subcommand() -> Command {
    Command::new("check")
        .about("Check a design for layout problems (overlapping, isolated or wrongly clocked cells, unlabelled inputs and outputs)")
        .arg(
            Arg::new("filename")
                .help(format!("Input .{DESIGN_FILE_EXTENSION} or .qca filename"))
                .value_parser(PathBufValueParser::default())
                .required(true),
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

pub fn run_check(matches: &ArgMatches) -> Result<(), Box<dyn Error>> {
    let input = matches.get_one::<std::path::PathBuf>("filename").unwrap();
    let design = load_design(input)?;
    let issues = check_design(&design);
    print_issues(&issues);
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
