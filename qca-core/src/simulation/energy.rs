//! Energy dissipation report of a simulation.
//!
//! Models that follow the cells' energy (the coherence vector model) report,
//! for every simulated cell, the energy that leaves it through each of three
//! channels:
//!
//! * `bath`: dissipated to the thermal bath (the heat the circuit produces),
//! * `clock`: given to the clock (negative: taken from the clock),
//! * `neighbours`: given to the neighbouring cells (negative: taken from them).
//!
//! The energies are reported per clock cycle of the cell and over the whole
//! simulation. A cell's clock cycle starts when the clock of the next zone
//! rises through the middle of the clock range (towards the relax phase), as
//! in QCADesigner-E: a quarter period after the cell's own clock did, while
//! the cell is relaxed, so that the cycle spans one switch, hold and release
//! of the cell. Over a cycle that starts and ends in the
//! same state of the cell the three flows sum to zero; their sum is the
//! cell's energy at the start of the cycle minus its energy at the end
//! (QCADesigner-E reports it as the error of the energy estimate).
//!
//! All energies are in meV, all times in ps.

use crate::objects::cell::QCACellIndex;
use serde::{Deserialize, Serialize};

/// Energy that leaves a cell through each channel (meV).
#[derive(Serialize, Deserialize, Clone, Copy, Debug, Default, PartialEq)]
pub struct QCAEnergyFlows {
    /// Dissipated to the thermal bath.
    pub bath: f64,
    /// Given to the clock.
    pub clock: f64,
    /// Given to the neighbouring cells.
    pub neighbours: f64,
}

impl QCAEnergyFlows {
    pub fn add(&mut self, other: &QCAEnergyFlows) {
        self.bath += other.bath;
        self.clock += other.clock;
        self.neighbours += other.neighbours;
    }

    pub fn scaled(&self, factor: f64) -> QCAEnergyFlows {
        QCAEnergyFlows {
            bath: self.bath * factor,
            clock: self.clock * factor,
            neighbours: self.neighbours * factor,
        }
    }

    /// Sum of the three flows: the decrease of the cell's own energy.
    pub fn net(&self) -> f64 {
        self.bath + self.clock + self.neighbours
    }
}

/// Energy flows of one cell during one of its clock cycles.
#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct QCAEnergyCycle {
    /// Start of the cycle (ps).
    pub start: f64,
    /// End of the cycle (ps).
    pub end: f64,
    #[serde(flatten)]
    pub flows: QCAEnergyFlows,
}

/// Energy flows of one simulated cell.
#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct QCACellEnergy {
    pub index: QCACellIndex,
    pub clock_zone: usize,
    /// Over the whole simulation.
    pub total: QCAEnergyFlows,
    /// Over each complete clock cycle of the cell, in time order.
    pub cycles: Vec<QCAEnergyCycle>,
}

/// Energy report of a simulation.
#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct QCAEnergyReport {
    /// Simulation model that produced the report.
    pub model: String,
    /// Length of a clock period (ps).
    pub clock_period: f64,
    /// Simulated time (ps).
    pub duration: f64,
    /// Sum over all simulated cells, over the whole simulation.
    pub total: QCAEnergyFlows,
    /// Sum over all simulated cells of their k-th complete clock cycle, for
    /// every k that all cells completed.
    pub cycles: Vec<QCAEnergyFlows>,
    /// Mean of `cycles`.
    pub average_per_cycle: QCAEnergyFlows,
    pub cells: Vec<QCACellEnergy>,
}

impl QCAEnergyReport {
    /// Builds the report from the cells' energies, computing the sums.
    pub fn new(
        model: String,
        clock_period: f64,
        duration: f64,
        cells: Vec<QCACellEnergy>,
    ) -> QCAEnergyReport {
        let mut total = QCAEnergyFlows::default();
        cells.iter().for_each(|c| total.add(&c.total));
        let complete = cells.iter().map(|c| c.cycles.len()).min().unwrap_or(0);
        let cycles: Vec<QCAEnergyFlows> = (0..complete)
            .map(|k| {
                let mut sum = QCAEnergyFlows::default();
                cells.iter().for_each(|c| sum.add(&c.cycles[k].flows));
                sum
            })
            .collect();
        let mut average_per_cycle = QCAEnergyFlows::default();
        cycles.iter().for_each(|c| average_per_cycle.add(c));
        if !cycles.is_empty() {
            average_per_cycle = average_per_cycle.scaled(1.0 / cycles.len() as f64);
        }
        QCAEnergyReport {
            model,
            clock_period,
            duration,
            total,
            cycles,
            average_per_cycle,
            cells,
        }
    }
}
