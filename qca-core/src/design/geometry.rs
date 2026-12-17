//! Physical validity of the dot geometry: quantum dots are spheres of the
//! architecture's dot diameter, so two dots whose centres are closer than one
//! diameter overlap, which no fabricated device can have and which the
//! point-charge models of the simulator do not notice.
//!
//! [`check_dot_geometry`] finds
//!
//! * dots of the same cell that overlap or are closer than the clearance
//!   (e.g. a dot placement radius too small for the dot count), and
//! * dots of different cells that overlap or are closer than the clearance
//!   (e.g. a dot placement radius too large for the cell pitch),
//!
//! where the clearance is the smallest allowed gap between the surfaces of
//! two dots.

use crate::design::file::QCADesign;
use crate::objects::cell::QCACellIndex;
use serde::{Deserialize, Serialize};
use std::fmt;

/// Default smallest gap between the surfaces of two dots (nm): touching dots
/// are allowed, overlapping dots are not.
pub const DEFAULT_MIN_DOT_CLEARANCE: f64 = 0.0;

/// Tolerance for rounding of the dot positions (nm).
const EPSILON: f64 = 1e-6;

#[derive(Serialize, Deserialize, Clone, Copy, Debug, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum DotConflictKind {
    /// Two dots of the same cell.
    IntraCell,
    /// Dots of two different cells.
    InterCell,
}

/// The closest pair of dots of one cell, or of two cells, that is closer
/// than allowed.
#[derive(Serialize, Deserialize, Clone, Debug, PartialEq)]
pub struct DotConflict {
    pub kind: DotConflictKind,
    pub cell_a: QCACellIndex,
    pub cell_b: QCACellIndex,
    pub dot_a: usize,
    pub dot_b: usize,
    /// Distance of the dot centres (nm).
    pub distance: f64,
    /// Gap between the dot surfaces (nm); negative when the dots overlap.
    pub gap: f64,
}

impl DotConflict {
    pub fn overlaps(&self) -> bool {
        self.gap < -EPSILON
    }
}

impl fmt::Display for DotConflict {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let what = if self.overlaps() {
            "overlap"
        } else {
            "are too close"
        };
        match self.kind {
            DotConflictKind::IntraCell => write!(
                f,
                "dots {} and {} of cell {} {} (centres {:.2} nm apart, gap {:.2} nm)",
                self.dot_a, self.dot_b, self.cell_a, what, self.distance, self.gap
            ),
            DotConflictKind::InterCell => write!(
                f,
                "dot {} of cell {} and dot {} of cell {} {} (centres {:.2} nm apart, gap {:.2} nm)",
                self.dot_a, self.cell_a, self.dot_b, self.cell_b, what, self.distance, self.gap
            ),
        }
    }
}

/// Summary of the dot geometry of a design.
#[derive(Serialize, Deserialize, Clone, Debug, PartialEq)]
pub struct DotGeometryReport {
    /// Smallest allowed gap between dot surfaces that was checked (nm).
    pub min_clearance: f64,
    /// Smallest gap between two dots of the same cell (nm), if any cell has
    /// two dots.
    pub min_intra_cell_gap: Option<f64>,
    /// Smallest gap between dots of different cells (nm).
    pub min_inter_cell_gap: Option<f64>,
    /// Every cell (pair) closer than allowed, closest first; one entry per
    /// cell or pair of cells.
    pub conflicts: Vec<DotConflict>,
}

impl DotGeometryReport {
    pub fn is_valid(&self) -> bool {
        self.conflicts.is_empty()
    }

    /// One-line description of the worst conflict, e.g. for a sweep point.
    pub fn summary(&self) -> Option<String> {
        let worst = self.conflicts.first()?;
        let more = self.conflicts.len() - 1;
        Some(if more > 0 {
            format!("Invalid geometry: {} (and {} more)", worst, more)
        } else {
            format!("Invalid geometry: {}", worst)
        })
    }
}

struct Dots {
    index: QCACellIndex,
    centre: [f64; 3],
    /// Distance of the farthest dot from the cell centre.
    extent: f64,
    diameter: f64,
    positions: Vec<[f64; 3]>,
}

fn distance(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

/// Absolute dot positions of every cell (in the same way the simulation
/// models place them: rotated by the cell rotation, at the layer height).
fn cell_dots(design: &QCADesign) -> Vec<Dots> {
    let mut cells = Vec::new();
    for (l, layer) in design.layers.iter().enumerate() {
        let Some(architecture) = design.cell_architectures.get(&layer.cell_architecture_id) else {
            continue;
        };
        for (c, cell) in layer.cells.iter().enumerate() {
            let angle = cell.rotation.to_radians();
            let positions: Vec<[f64; 3]> = architecture
                .dot_positions
                .iter()
                .map(|[x, y]| {
                    [
                        cell.position[0] + x * angle.cos() - y * angle.sin(),
                        cell.position[1] + y * angle.cos() + x * angle.sin(),
                        layer.z_position,
                    ]
                })
                .collect();
            let centre = [cell.position[0], cell.position[1], layer.z_position];
            let extent = positions
                .iter()
                .map(|p| distance(p, &centre))
                .fold(0.0, f64::max);
            cells.push(Dots {
                index: QCACellIndex::new(l, c),
                centre,
                extent,
                diameter: architecture.dot_diameter,
                positions,
            });
        }
    }
    cells
}

/// Checks that no two dots overlap or are closer than `min_clearance` (the
/// gap between their surfaces, nm).
pub fn check_dot_geometry(design: &QCADesign, min_clearance: f64) -> DotGeometryReport {
    let cells = cell_dots(design);
    let mut conflicts = Vec::new();
    let mut min_intra: Option<f64> = None;
    let mut min_inter: Option<f64> = None;
    let keep_min = |slot: &mut Option<f64>, gap: f64| {
        *slot = Some(slot.map_or(gap, |g| g.min(gap)));
    };

    for cell in &cells {
        let mut worst: Option<DotConflict> = None;
        for i in 0..cell.positions.len() {
            for j in i + 1..cell.positions.len() {
                let d = distance(&cell.positions[i], &cell.positions[j]);
                let gap = d - cell.diameter;
                keep_min(&mut min_intra, gap);
                if gap < min_clearance - EPSILON && worst.as_ref().is_none_or(|w| gap < w.gap) {
                    worst = Some(DotConflict {
                        kind: DotConflictKind::IntraCell,
                        cell_a: cell.index.clone(),
                        cell_b: cell.index.clone(),
                        dot_a: i,
                        dot_b: j,
                        distance: d,
                        gap,
                    });
                }
            }
        }
        conflicts.extend(worst);
    }

    // Cells whose dots could come within reach: bounding spheres.
    let mut order: Vec<usize> = (0..cells.len()).collect();
    order.sort_by(|&a, &b| cells[a].centre[0].total_cmp(&cells[b].centre[0]));
    let reach = cells
        .iter()
        .map(|c| 2.0 * c.extent + c.diameter)
        .fold(0.0, f64::max);
    for (k, &a) in order.iter().enumerate() {
        for &b in &order[k + 1..] {
            let (ca, cb) = (&cells[a], &cells[b]);
            // Lower bounds of the gap between any dots of the two cells; a
            // pair is skipped when it can neither conflict nor lower the
            // smallest gap found so far.
            let beyond =
                |bound: f64| bound > min_clearance && min_inter.is_some_and(|m| bound >= m);
            if beyond(cb.centre[0] - ca.centre[0] - reach) {
                break;
            }
            let diameter = 0.5 * (ca.diameter + cb.diameter);
            if beyond(distance(&ca.centre, &cb.centre) - ca.extent - cb.extent - diameter) {
                continue;
            }
            let mut worst: Option<DotConflict> = None;
            for (i, pa) in ca.positions.iter().enumerate() {
                for (j, pb) in cb.positions.iter().enumerate() {
                    let d = distance(pa, pb);
                    let gap = d - diameter;
                    keep_min(&mut min_inter, gap);
                    if gap < min_clearance - EPSILON && worst.as_ref().is_none_or(|w| gap < w.gap) {
                        let (first, second) = if ca.index.to_string() <= cb.index.to_string() {
                            ((ca, i), (cb, j))
                        } else {
                            ((cb, j), (ca, i))
                        };
                        worst = Some(DotConflict {
                            kind: DotConflictKind::InterCell,
                            cell_a: first.0.index.clone(),
                            cell_b: second.0.index.clone(),
                            dot_a: first.1,
                            dot_b: second.1,
                            distance: d,
                            gap,
                        });
                    }
                }
            }
            conflicts.extend(worst);
        }
    }
    conflicts.sort_by(|a, b| a.gap.total_cmp(&b.gap));
    DotGeometryReport {
        min_clearance,
        min_intra_cell_gap: min_intra,
        min_inter_cell_gap: min_inter,
        conflicts,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::objects::architecture::QCACellArchitecture;
    use crate::objects::cell::{CellType, QCACell};
    use crate::objects::layer::QCALayer;

    fn design(pitch: f64, radius: f64) -> QCADesign {
        let mut design: QCADesign = serde_json::from_str("{}").unwrap();
        design.cell_architectures.insert(
            "eight".into(),
            QCACellArchitecture::new(60.0, 10.0, 8, radius),
        );
        let mut layer = QCALayer::new("Main".into(), "eight".into(), 0.0);
        for i in 0..3 {
            layer.cells.push(QCACell {
                position: [i as f64 * pitch, 0.0],
                rotation: 0.0,
                typ: CellType::Normal,
                clock_phase_shift: 0.0,
                dot_probability_distribution: vec![0.25; 8],
                label: None,
                mode: None,
            });
        }
        design.layers.push(layer);
        design
    }

    #[test]
    fn nominal_eight_dot_cell_is_valid() {
        let report = check_dot_geometry(&design(60.0, 14.0), 0.0);
        assert!(report.is_valid(), "{:?}", report.conflicts);
        // Adjacent dots: 2 r sin(22.5°) - d = 0.71 nm.
        assert!(
            (report.min_intra_cell_gap.unwrap() - (28.0 * (22.5f64).to_radians().sin() - 10.0))
                .abs()
                < 1e-9
        );
        // Facing dots of neighbouring cells: 60 - 2 * 14 - 10 = 22 nm.
        assert!((report.min_inter_cell_gap.unwrap() - 22.0).abs() < 1e-9);
    }

    #[test]
    fn small_radius_makes_the_dots_of_a_cell_overlap() {
        let report = check_dot_geometry(&design(60.0, 12.0), 0.0);
        assert_eq!(report.conflicts.len(), 3);
        assert!(report
            .conflicts
            .iter()
            .all(|c| c.kind == DotConflictKind::IntraCell && c.overlaps()));
        assert!(report.summary().unwrap().contains("overlap"));
    }

    #[test]
    fn large_radius_makes_neighbouring_cells_overlap() {
        // 50 - 2 * 22 = 6 nm < 10 nm between the facing dot centres.
        let report = check_dot_geometry(&design(50.0, 22.0), 0.0);
        let inter: Vec<_> = report
            .conflicts
            .iter()
            .filter(|c| c.kind == DotConflictKind::InterCell)
            .collect();
        assert_eq!(inter.len(), 2);
        assert!((inter[0].distance - 6.0).abs() < 1e-9);
    }

    #[test]
    fn clearance_is_a_gap_between_surfaces() {
        // Gap between facing dots of neighbouring cells: 22 nm.
        assert!(check_dot_geometry(&design(60.0, 14.0), 21.9)
            .conflicts
            .iter()
            .all(|c| c.kind == DotConflictKind::IntraCell));
        let report = check_dot_geometry(&design(60.0, 14.0), 22.1);
        assert!(report
            .conflicts
            .iter()
            .any(|c| c.kind == DotConflictKind::InterCell && !c.overlaps()));
    }
}
