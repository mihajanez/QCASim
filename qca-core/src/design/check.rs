//! Design rule check: layout problems that make a simulation meaningless or
//! that are easy to overlook, found before simulating.
//!
//! The checks use the cell pitch of each layer, taken as the median distance
//! of the cells to their nearest neighbour on the same layer, so that they
//! work for any cell size (QCADesigner's 20 nm grid as well as 60 nm
//! eight-dot cells):
//!
//! * cells of one layer closer than half the pitch (overlapping cells);
//! * simulated cells without any other cell within 1.5 pitches, on any layer
//!   (they cannot be driven);
//! * simulated cells none of whose neighbours (within 1.5 pitches, on any
//!   layer) is an input or fixed cell or in the same or the previous clock
//!   zone, so that nothing can drive them;
//! * clock phase shifts that are not a multiple of 90 degrees;
//! * designs without inputs or outputs, inputs and outputs without labels
//!   or with duplicate labels;
//! * an inconsistent logic modality;
//! * overlapping quantum dots (see [`crate::design::geometry`]).

use crate::design::file::QCADesign;
use crate::design::geometry::{check_dot_geometry, DotConflictKind, DEFAULT_MIN_DOT_CLEARANCE};
use crate::objects::cell::{CellType, QCACellIndex};
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

#[derive(Serialize, Deserialize, Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum IssueSeverity {
    /// The design cannot be simulated meaningfully.
    Error,
    /// The design can be simulated, but probably not as intended.
    Warning,
    /// Worth knowing.
    Info,
}

#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct DesignIssue {
    pub severity: IssueSeverity,
    /// Stable identifier of the check.
    pub code: String,
    pub message: String,
    /// The cells concerned.
    pub cells: Vec<QCACellIndex>,
}

fn issue(
    severity: IssueSeverity,
    code: &str,
    message: String,
    cells: Vec<QCACellIndex>,
) -> DesignIssue {
    DesignIssue {
        severity,
        code: code.to_string(),
        message,
        cells,
    }
}

fn zone(phase: f64) -> usize {
    (phase.rem_euclid(360.0) / 90.0) as usize % 4
}

/// Checks the design; the issues are sorted by severity.
pub fn check_design(design: &QCADesign) -> Vec<DesignIssue> {
    let mut issues = vec![];
    if let Err(error) = design.validate_logic_modality() {
        issues.push(issue(IssueSeverity::Error, "logic_modality", error, vec![]));
    }

    struct Entry {
        index: QCACellIndex,
        x: f64,
        y: f64,
        z: f64,
        layer: usize,
        typ: CellType,
        zone: usize,
    }
    let mut cells = vec![];
    for (l, layer) in design.layers.iter().enumerate() {
        for (c, cell) in layer.cells.iter().enumerate() {
            cells.push(Entry {
                index: QCACellIndex::new(l, c),
                x: cell.position[0],
                y: cell.position[1],
                z: layer.z_position,
                layer: l,
                typ: cell.typ,
                zone: zone(cell.clock_phase_shift),
            });
            let remainder = cell.clock_phase_shift.rem_euclid(90.0);
            if remainder > 1e-6 && 90.0 - remainder > 1e-6 {
                issues.push(issue(
                    IssueSeverity::Warning,
                    "clock_phase",
                    format!(
                        "Cell {} has a clock phase shift of {}°, not a multiple of 90°; it is simulated in clock zone {}",
                        QCACellIndex::new(l, c),
                        cell.clock_phase_shift,
                        zone(cell.clock_phase_shift)
                    ),
                    vec![QCACellIndex::new(l, c)],
                ));
            }
        }
    }
    let distance = |a: &Entry, b: &Entry| {
        ((a.x - b.x).powi(2) + (a.y - b.y).powi(2) + (a.z - b.z).powi(2)).sqrt()
    };

    // Pitch of every layer: median nearest-neighbour distance.
    let mut pitch: HashMap<usize, f64> = HashMap::new();
    for l in 0..design.layers.len() {
        let layer_cells: Vec<&Entry> = cells.iter().filter(|e| e.layer == l).collect();
        let mut nearest: Vec<f64> = layer_cells
            .iter()
            .map(|a| {
                layer_cells
                    .iter()
                    .filter(|b| a.index != b.index)
                    .map(|b| distance(a, b))
                    .fold(f64::INFINITY, f64::min)
            })
            .filter(|d| d.is_finite() && *d > 1e-9)
            .collect();
        if !nearest.is_empty() {
            nearest.sort_by(|a, b| a.partial_cmp(b).unwrap());
            pitch.insert(l, nearest[nearest.len() / 2]);
        }
    }
    let design_pitch = {
        let mut all: Vec<f64> = pitch.values().copied().collect();
        all.sort_by(|a, b| a.partial_cmp(b).unwrap());
        all.get(all.len() / 2).copied()
    };

    // Layers with few cells (e.g. vias) use the pitch of the design.
    let layer_size = |l: usize| cells.iter().filter(|e| e.layer == l).count();
    for (i, a) in cells.iter().enumerate() {
        let layer_pitch = if layer_size(a.layer) >= 8 {
            pitch.get(&a.layer).copied().or(design_pitch)
        } else {
            design_pitch
        };
        let Some(p) = layer_pitch else { continue };
        for b in &cells[i + 1..] {
            if a.layer != b.layer {
                continue;
            }
            let d = distance(a, b);
            if d < 0.5 * p {
                issues.push(issue(
                    IssueSeverity::Error,
                    "overlap",
                    format!(
                        "Cells {} and {} overlap ({:.1} nm apart, the cell pitch is {:.1} nm)",
                        a.index, b.index, d, p
                    ),
                    vec![a.index.clone(), b.index.clone()],
                ));
            }
        }
        if matches!(a.typ, CellType::Normal | CellType::Output) {
            let neighbours: Vec<&Entry> = cells
                .iter()
                .filter(|b| b.index != a.index && distance(a, b) <= 1.5 * p)
                .collect();
            // A cell is driven by input and fixed cells and by neighbours in
            // its own or the previous clock zone.
            if !neighbours.is_empty()
                && !neighbours.iter().any(|b| {
                    matches!(b.typ, CellType::Input | CellType::Fixed)
                        || b.zone == a.zone
                        || (b.zone + 1) % 4 == a.zone
                })
            {
                issues.push(issue(
                    IssueSeverity::Warning,
                    "clock_zones",
                    format!(
                        "Cell {} (zone {}) has no neighbour in the same or the previous clock zone; nothing can drive it",
                        a.index, a.zone
                    ),
                    vec![a.index.clone()],
                ));
            }
            if neighbours.is_empty() {
                issues.push(issue(
                    IssueSeverity::Warning,
                    "isolated",
                    format!(
                        "Cell {} has no other cell within 1.5 cell pitches ({:.1} nm); nothing drives it",
                        a.index,
                        1.5 * p
                    ),
                    vec![a.index.clone()],
                ));
            }
        }
    }

    // Inputs and outputs.
    for (typ, name) in [(CellType::Input, "input"), (CellType::Output, "output")] {
        let io: Vec<(&Entry, Option<&String>)> = cells
            .iter()
            .filter(|e| e.typ == typ)
            .map(|e| {
                (
                    e,
                    design.layers[e.index.layer].cells[e.index.cell]
                        .label
                        .as_ref()
                        .filter(|l| !l.trim().is_empty()),
                )
            })
            .collect();
        if io.is_empty() {
            issues.push(issue(
                IssueSeverity::Warning,
                &format!("no_{name}s"),
                format!("The design has no {name} cells"),
                vec![],
            ));
        }
        for (e, label) in &io {
            if label.is_none() {
                issues.push(issue(
                    IssueSeverity::Info,
                    "unlabelled",
                    format!("The {name} cell {} has no label", e.index),
                    vec![e.index.clone()],
                ));
            }
        }
        let mut by_label: HashMap<&String, Vec<QCACellIndex>> = HashMap::new();
        for (e, label) in &io {
            if let Some(label) = label {
                by_label.entry(label).or_default().push(e.index.clone());
            }
        }
        let mut duplicates: Vec<_> = by_label.into_iter().filter(|(_, v)| v.len() > 1).collect();
        duplicates.sort_by(|a, b| a.0.cmp(b.0));
        for (label, indices) in duplicates {
            issues.push(issue(
                IssueSeverity::Warning,
                "duplicate_label",
                format!("{} {name} cells have the label \"{label}\"", indices.len()),
                indices,
            ));
        }
    }

    // Dots that overlap (within a cell, or between cells that do not overlap
    // as a whole, which is reported above).
    let geometry = check_dot_geometry(design, DEFAULT_MIN_DOT_CLEARANCE);
    for conflict in &geometry.conflicts {
        if conflict.kind == DotConflictKind::InterCell
            && issues.iter().any(|i| {
                i.code == "overlap"
                    && i.cells.contains(&conflict.cell_a)
                    && i.cells.contains(&conflict.cell_b)
            })
        {
            continue;
        }
        let mut cells = vec![conflict.cell_a.clone()];
        if conflict.kind == DotConflictKind::InterCell {
            cells.push(conflict.cell_b.clone());
        }
        let mut message = conflict.to_string();
        if let Some(first) = message.get_mut(0..1) {
            first.make_ascii_uppercase();
        }
        issues.push(issue(IssueSeverity::Error, "dot_overlap", message, cells));
    }

    issues.sort_by_key(|i| i.severity);
    issues
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::objects::cell::QCACell;

    fn wire() -> QCADesign {
        let mut design: QCADesign = serde_json::from_str("{}").unwrap();
        let mut layer = crate::objects::layer::QCALayer::new("Main".into(), "a".into(), 0.0);
        for k in 0..6 {
            layer.cells.push(QCACell {
                position: [20.0 * k as f64, 0.0],
                rotation: 0.0,
                typ: match k {
                    0 => CellType::Input,
                    5 => CellType::Output,
                    _ => CellType::Normal,
                },
                clock_phase_shift: 0.0,
                dot_probability_distribution: vec![0.5; 4],
                label: match k {
                    0 => Some("a".into()),
                    5 => Some("y".into()),
                    _ => None,
                },
                mode: None,
            });
        }
        design.layers.push(layer);
        design.cell_architectures.insert(
            "a".into(),
            crate::objects::architecture::QCACellArchitecture::new(18.0, 5.0, 4, 6.0),
        );
        design
    }

    #[test]
    fn a_clean_wire_has_no_issues() {
        assert!(check_design(&wire()).is_empty());
    }

    #[test]
    fn finds_overlaps_isolated_cells_and_clock_jumps() {
        let mut design = wire();
        let cells = &mut design.layers[0].cells;
        cells[2].position = [25.0, 0.0]; // 5 nm from cell 1
        cells[4].clock_phase_shift = 270.0; // neighbours in zones 0 and 1
        cells[5].clock_phase_shift = 90.0;
        let mut far = cells[3].clone();
        far.position = [500.0, 500.0];
        cells.push(far);
        let codes: Vec<String> = check_design(&design).into_iter().map(|i| i.code).collect();
        assert!(codes.contains(&"overlap".to_string()));
        assert!(codes.contains(&"isolated".to_string()));
        assert!(codes.contains(&"clock_zones".to_string()));
    }
}
