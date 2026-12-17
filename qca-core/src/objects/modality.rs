//! Logic modality: how many logic values the cells of a design carry.
//!
//! A four-dot cell has one polarization component and two states, A (P = -1)
//! and B (P = +1). An eight-dot cell has two components and four states:
//! A and B on the first component, and C (P2 = +1) and D (P2 = -1) on the
//! second. How those four states are read is a modelling choice:
//!
//! * **binary** uses only A and B; an output in C or D is not a valid value,
//! * **ternary** treats C and D as the same third value (logic 0), so the
//!   two orientations of the zero state are interchangeable,
//! * **quaternary** keeps C and D apart as two distinct values.
//!
//! Ternary logic is therefore quaternary logic with C and D merged. The
//! modality decides which input values are enumerated, how simulated cell
//! states are labelled in truth tables and how truth tables are scored.

use serde::{Deserialize, Serialize};
use std::fmt::{Display, Formatter};
use std::str::FromStr;

/// State letters in the order of the input state indices (0, 1, 2, 3).
pub const STATE_LETTERS: [char; 4] = ['A', 'B', 'C', 'D'];

#[derive(Serialize, Deserialize, Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
#[serde(rename_all = "snake_case")]
pub enum LogicModality {
    Binary,
    Ternary,
    Quaternary,
}

impl LogicModality {
    pub const ALL: [LogicModality; 3] = [
        LogicModality::Binary,
        LogicModality::Ternary,
        LogicModality::Quaternary,
    ];

    /// Number of logic values (and of input states).
    pub fn num_states(self) -> usize {
        match self {
            LogicModality::Binary => 2,
            LogicModality::Ternary => 3,
            LogicModality::Quaternary => 4,
        }
    }

    /// Polarization components a cell needs to carry this modality.
    pub fn min_polarization_count(self) -> usize {
        match self {
            LogicModality::Binary => 1,
            LogicModality::Ternary | LogicModality::Quaternary => 2,
        }
    }

    /// Modality of designs that do not choose one: binary for four-dot
    /// cells, ternary for eight-dot cells.
    pub fn default_for(polarization_count: usize) -> Self {
        if polarization_count >= 2 {
            LogicModality::Ternary
        } else {
            LogicModality::Binary
        }
    }

    /// Modalities a cell with `polarization_count` components can carry.
    pub fn allowed_for(polarization_count: usize) -> Vec<LogicModality> {
        Self::ALL
            .into_iter()
            .filter(|m| m.min_polarization_count() <= polarization_count)
            .collect()
    }

    /// Letters of the logic values, in input state index order.
    pub fn letters(self) -> &'static [char] {
        &STATE_LETTERS[..self.num_states()]
    }

    /// Maps a simulated cell state to a logic value of this modality:
    /// binary drops C and D (not a binary value), ternary reads D as C,
    /// quaternary keeps every state.
    pub fn normalize(self, state: Option<char>) -> Option<char> {
        match (self, state) {
            (LogicModality::Binary, Some('C' | 'D')) => None,
            (LogicModality::Ternary, Some('D')) => Some('C'),
            (_, state) => state,
        }
    }

    /// Whether two (possibly undefined) states are the same logic value.
    pub fn same_state(self, a: Option<char>, b: Option<char>) -> bool {
        match (self.normalize(a), self.normalize(b)) {
            (Some(a), Some(b)) => a == b,
            _ => false,
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            LogicModality::Binary => "binary",
            LogicModality::Ternary => "ternary",
            LogicModality::Quaternary => "quaternary",
        }
    }
}

impl Display for LogicModality {
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.as_str())
    }
}

impl FromStr for LogicModality {
    type Err = String;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s.trim().to_ascii_lowercase().as_str() {
            "binary" | "2" => Ok(LogicModality::Binary),
            "ternary" | "3" => Ok(LogicModality::Ternary),
            "quaternary" | "4" => Ok(LogicModality::Quaternary),
            _ => Err(format!(
                "Unknown logic modality '{}' (use binary, ternary or quaternary)",
                s
            )),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn states_and_letters() {
        assert_eq!(LogicModality::Binary.letters(), &['A', 'B']);
        assert_eq!(LogicModality::Ternary.letters(), &['A', 'B', 'C']);
        assert_eq!(LogicModality::Quaternary.num_states(), 4);
    }

    #[test]
    fn normalization() {
        assert_eq!(LogicModality::Ternary.normalize(Some('D')), Some('C'));
        assert_eq!(LogicModality::Quaternary.normalize(Some('D')), Some('D'));
        assert_eq!(LogicModality::Binary.normalize(Some('C')), None);
        assert!(LogicModality::Ternary.same_state(Some('C'), Some('D')));
        assert!(!LogicModality::Quaternary.same_state(Some('C'), Some('D')));
        assert!(!LogicModality::Binary.same_state(Some('C'), Some('C')));
    }

    #[test]
    fn allowed_modalities() {
        assert_eq!(LogicModality::allowed_for(1), vec![LogicModality::Binary]);
        assert_eq!(LogicModality::allowed_for(2).len(), 3);
        assert_eq!(LogicModality::default_for(2), LogicModality::Ternary);
        assert_eq!(
            "Quaternary".parse::<LogicModality>(),
            Ok(LogicModality::Quaternary)
        );
    }

    #[test]
    fn serde_names() {
        assert_eq!(
            serde_json::to_string(&LogicModality::Ternary).unwrap(),
            "\"ternary\""
        );
    }
}
