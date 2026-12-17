//! Verification of sequential circuits against a finite-state machine.
//!
//! A specification ([`FsmSpec`]) names the input and output columns of the
//! truth table (cell labels), the states, how the inputs of a row move the
//! machine from its current state to the next one, and which outputs every
//! state shows. Each truth table row is one clock step: its outputs (read
//! with the cells' clock delays, as in every truth table) must be the outputs
//! of the state the machine reaches with the row's inputs (a Moore machine
//! whose outputs follow the new state).
//!
//! Two modes decide where the current state of a row comes from:
//!
//! * `observed` (default): from the outputs of the previous row, so that a
//!   single wrong row costs one row and the rest of the sequence is still
//!   judged on its own;
//! * `strict`: from the machine itself, started in `initial`, so that an
//!   error propagates like in the real circuit.
//!
//! Transition rules are tried in order; the first that matches the current
//! state and the inputs decides the next state:
//!
//! ```json
//! {
//!   "name": "Ternary T flip-flop with reset",
//!   "inputs": ["T", "R"],
//!   "outputs": ["Q"],
//!   "states": ["A", "B", "C"],
//!   "transitions": [
//!     { "inputs": { "R": "A" }, "next": "A" },
//!     { "inputs": { "T": "A" }, "next": "=" },
//!     { "from": "A", "inputs": { "T": "B" }, "next": "B" },
//!     { "from": "B", "inputs": { "T": "B" }, "next": "A" },
//!     { "from": "C", "inputs": { "T": "B" }, "next": "C" },
//!     { "inputs": { "T": "C" }, "next": "C" }
//!   ]
//! }
//! ```
//!
//! Input patterns are logic values (`"A"`), sets of values (`"AB"`) or `"*"`
//! (any defined value); `"equal": ["X", "Z"]` requires two inputs to hold the
//! same value and `"differ"` different values. `"next"` is a state name,
//! `"="` (keep the state) or `"$X"` (the state named like the value of input
//! X). Without an `output` map, a machine with one output shows its state
//! name, which must then be a logic value. Rows matched by no rule, and rows
//! with undefined inputs, are not judged.

use crate::objects::modality::LogicModality;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

#[derive(Serialize, Deserialize, Clone, Copy, Debug, PartialEq, Eq, Default)]
#[serde(rename_all = "snake_case")]
pub enum FsmMode {
    /// The current state of a row is read from the previous row's outputs.
    #[default]
    Observed,
    /// The current state follows the machine from its initial state.
    Strict,
}

#[derive(Serialize, Deserialize, Clone, Debug, PartialEq)]
#[serde(untagged)]
pub enum StatePattern {
    One(String),
    Many(Vec<String>),
}

#[derive(Serialize, Deserialize, Clone, Debug, PartialEq)]
pub struct FsmTransition {
    /// Current state(s) the rule applies to; any state when missing.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub from: Option<StatePattern>,
    /// Patterns the inputs must match, by input label.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub inputs: BTreeMap<String, String>,
    /// Two inputs that must hold the same logic value.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub equal: Option<[String; 2]>,
    /// Two inputs that must hold different logic values.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub differ: Option<[String; 2]>,
    /// Next state: a state name, `=` or `$<input label>`.
    pub next: String,
}

#[derive(Serialize, Deserialize, Clone, Debug, PartialEq)]
pub struct FsmSpec {
    #[serde(default)]
    pub name: String,
    /// Input column labels.
    pub inputs: Vec<String>,
    /// Output column labels.
    pub outputs: Vec<String>,
    /// State names; the letters of the design's logic modality when missing.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub states: Vec<String>,
    /// State before the first row (strict mode); unknown when missing.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub initial: Option<String>,
    #[serde(default)]
    pub mode: FsmMode,
    pub transitions: Vec<FsmTransition>,
    /// Outputs of every state, by output label.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub output: BTreeMap<String, BTreeMap<String, String>>,
}

#[derive(Clone, Debug)]
enum ValuePattern {
    Any,
    Set(Vec<char>),
}

#[derive(Clone, Debug)]
enum Next {
    State(usize),
    Keep,
    Input(usize),
}

#[derive(Clone, Debug)]
struct Rule {
    from: Option<Vec<usize>>,
    inputs: Vec<(usize, ValuePattern)>,
    equal: Option<(usize, usize)>,
    differ: Option<(usize, usize)>,
    next: Next,
}

/// A specification bound to the columns of a truth table.
#[derive(Clone, Debug)]
pub struct CompiledFsm {
    states: Vec<String>,
    /// Truth table column of every input and output.
    input_columns: Vec<usize>,
    output_columns: Vec<usize>,
    /// Output values of every state, in the order of `output_columns`.
    state_outputs: Vec<Vec<char>>,
    initial: Option<usize>,
    mode: FsmMode,
    rules: Vec<Rule>,
}

/// Result of verifying one truth table.
#[derive(Clone, Debug, PartialEq)]
pub struct FsmVerdict {
    /// Score of every row: 1 correct, 0 wrong; rows that are not judged
    /// count as correct.
    pub row_accuracy: Vec<f64>,
    /// Whether each row was judged.
    pub judged: Vec<bool>,
    /// Expected outputs of every judged row.
    pub expected: Vec<Option<Vec<char>>>,
}

impl FsmVerdict {
    /// Mean score of the judged rows (1 when no row is judged).
    pub fn accuracy(&self) -> f64 {
        let judged: Vec<f64> = self
            .row_accuracy
            .iter()
            .zip(&self.judged)
            .filter(|(_, j)| **j)
            .map(|(a, _)| *a)
            .collect();
        if judged.is_empty() {
            1.0
        } else {
            judged.iter().sum::<f64>() / judged.len() as f64
        }
    }
}

fn parse_values(pattern: &str, what: &str) -> Result<ValuePattern, String> {
    let pattern = pattern.trim();
    if pattern == "*" {
        return Ok(ValuePattern::Any);
    }
    let values: Vec<char> = pattern
        .chars()
        .filter(|c| !c.is_whitespace() && *c != ',')
        .collect();
    if values.is_empty() || values.iter().any(|c| !"ABCD".contains(*c)) {
        return Err(format!(
            "{}: '{}' is not a logic value pattern (A, B, C, D, a set such as AB, or *)",
            what, pattern
        ));
    }
    Ok(ValuePattern::Set(values))
}

impl FsmSpec {
    /// Binds the specification to truth table columns (labels in table
    /// order); `modality` gives the default states.
    pub fn compile(
        &self,
        columns: &[String],
        modality: LogicModality,
    ) -> Result<CompiledFsm, String> {
        let column = |label: &str, what: &str| {
            columns.iter().position(|c| c == label).ok_or_else(|| {
                format!(
                    "The FSM {} '{}' is not an input/output cell label of the design (labels: {})",
                    what,
                    label,
                    columns.join(", ")
                )
            })
        };
        let input_columns = self
            .inputs
            .iter()
            .map(|l| column(l, "input"))
            .collect::<Result<Vec<_>, _>>()?;
        let output_columns = self
            .outputs
            .iter()
            .map(|l| column(l, "output"))
            .collect::<Result<Vec<_>, _>>()?;
        if output_columns.is_empty() {
            return Err("The FSM needs at least one output".into());
        }
        let states: Vec<String> = if self.states.is_empty() {
            modality.letters().iter().map(|c| c.to_string()).collect()
        } else {
            self.states.clone()
        };
        let state_index = |name: &str| {
            states.iter().position(|s| s == name).ok_or_else(|| {
                format!(
                    "Unknown FSM state '{}' (states: {})",
                    name,
                    states.join(", ")
                )
            })
        };
        let input_index = |label: &str| {
            self.inputs
                .iter()
                .position(|l| l == label)
                .ok_or_else(|| format!("'{}' is not an FSM input", label))
        };

        let state_outputs = states
            .iter()
            .map(|state| {
                if self.output.is_empty() {
                    let value = state.chars().next().filter(|c| state.len() == 1 && "ABCD".contains(*c));
                    match (value, self.outputs.len()) {
                        (Some(v), 1) => Ok(vec![v]),
                        _ => Err(format!(
                            "State '{}' needs an entry in the FSM output map (only a machine with one output and logic-value state names shows its state)",
                            state
                        )),
                    }
                } else {
                    let map = self
                        .output
                        .get(state)
                        .ok_or_else(|| format!("State '{}' has no entry in the FSM output map", state))?;
                    self.outputs
                        .iter()
                        .map(|label| {
                            let value = map.get(label).ok_or_else(|| {
                                format!("The output map of state '{}' has no value for '{}'", state, label)
                            })?;
                            match value.as_str() {
                                "A" | "B" | "C" | "D" => Ok(value.chars().next().unwrap()),
                                _ => Err(format!("Output value '{}' of state '{}' is not A, B, C or D", value, state)),
                            }
                        })
                        .collect()
                }
            })
            .collect::<Result<Vec<_>, String>>()?;

        let rules = self
            .transitions
            .iter()
            .enumerate()
            .map(|(k, t)| {
                let from = match &t.from {
                    None => None,
                    Some(StatePattern::One(s)) if s == "*" => None,
                    Some(StatePattern::One(s)) => Some(vec![state_index(s)?]),
                    Some(StatePattern::Many(list)) => Some(
                        list.iter()
                            .map(|s| state_index(s))
                            .collect::<Result<Vec<_>, _>>()?,
                    ),
                };
                let inputs = t
                    .inputs
                    .iter()
                    .map(|(label, pattern)| {
                        Ok((
                            input_index(label)?,
                            parse_values(pattern, &format!("transition {}", k + 1))?,
                        ))
                    })
                    .collect::<Result<Vec<_>, String>>()?;
                let pair = |p: &Option<[String; 2]>| -> Result<Option<(usize, usize)>, String> {
                    p.as_ref()
                        .map(|[a, b]| Ok((input_index(a)?, input_index(b)?)))
                        .transpose()
                };
                let next = match t.next.as_str() {
                    "=" => Next::Keep,
                    s if s.starts_with('$') => Next::Input(input_index(&s[1..])?),
                    s => Next::State(state_index(s)?),
                };
                Ok(Rule {
                    from,
                    inputs,
                    equal: pair(&t.equal)?,
                    differ: pair(&t.differ)?,
                    next,
                })
            })
            .collect::<Result<Vec<_>, String>>()?;
        let initial = self.initial.as_deref().map(state_index).transpose()?;
        Ok(CompiledFsm {
            states,
            input_columns,
            output_columns,
            state_outputs,
            initial,
            mode: self.mode,
            rules,
        })
    }
}

impl CompiledFsm {
    /// The state whose outputs the observed outputs show (unique), if any.
    fn state_of_outputs(&self, modality: LogicModality, outputs: &[Option<char>]) -> Option<usize> {
        let matching: Vec<usize> = (0..self.states.len())
            .filter(|&s| {
                self.state_outputs[s]
                    .iter()
                    .zip(outputs)
                    .all(|(e, o)| modality.same_state(Some(*e), *o))
            })
            .collect();
        // Several states with the same outputs (e.g. C and D in ternary
        // logic) cannot be told apart.
        (matching.len() == 1).then(|| matching[0])
    }

    /// Next state for the inputs and the current state (`None`: unknown).
    /// `Err(())` when no rule applies (the row is not judged); `Ok(None)` when
    /// the next state depends on an unknown current state.
    fn step(
        &self,
        modality: LogicModality,
        inputs: &[char],
        state: Option<usize>,
    ) -> Result<Option<usize>, ()> {
        let matches = |pattern: &ValuePattern, value: char| match pattern {
            ValuePattern::Any => true,
            ValuePattern::Set(values) => values
                .iter()
                .any(|v| modality.same_state(Some(*v), Some(value))),
        };
        for rule in &self.rules {
            if !rule.inputs.iter().all(|(i, p)| matches(p, inputs[*i])) {
                continue;
            }
            if let Some((a, b)) = rule.equal {
                if !modality.same_state(Some(inputs[a]), Some(inputs[b])) {
                    continue;
                }
            }
            if let Some((a, b)) = rule.differ {
                if modality.same_state(Some(inputs[a]), Some(inputs[b])) {
                    continue;
                }
            }
            if let Some(from) = &rule.from {
                match state {
                    Some(s) if from.contains(&s) => {}
                    Some(_) => continue,
                    // The rule may apply; the outcome is unknown.
                    None => return Ok(None),
                }
            }
            return Ok(match rule.next {
                Next::State(s) => Some(s),
                Next::Keep => state,
                Next::Input(i) => {
                    let value = modality.normalize(Some(inputs[i]));
                    self.states
                        .iter()
                        .position(|s| value.is_some_and(|v| s.len() == 1 && s.starts_with(v)))
                }
            });
        }
        Err(())
    }

    /// Verifies a truth table (rows of cell values in the column order the
    /// specification was compiled for).
    pub fn verify(&self, modality: LogicModality, rows: &[Vec<Option<char>>]) -> FsmVerdict {
        let n = rows.len();
        let mut verdict = FsmVerdict {
            row_accuracy: vec![1.0; n],
            judged: vec![false; n],
            expected: vec![None; n],
        };
        let mut state = match self.mode {
            FsmMode::Strict => self.initial,
            FsmMode::Observed => None,
        };
        for (i, row) in rows.iter().enumerate() {
            let get = |c: usize| row.get(c).copied().flatten();
            if self.mode == FsmMode::Observed {
                state = if i == 0 {
                    self.initial
                } else {
                    let previous: Vec<Option<char>> = self
                        .output_columns
                        .iter()
                        .map(|&c| rows[i - 1].get(c).copied().flatten())
                        .collect();
                    self.state_of_outputs(modality, &previous)
                };
            }
            let inputs: Option<Vec<char>> = self
                .input_columns
                .iter()
                .map(|&c| modality.normalize(get(c)))
                .collect();
            let Some(inputs) = inputs else {
                // Undefined inputs: not judged; the machine state is lost.
                if self.mode == FsmMode::Strict {
                    state = None;
                }
                continue;
            };
            let next = match self.step(modality, &inputs, state) {
                Err(()) => {
                    if self.mode == FsmMode::Strict {
                        state = None;
                    }
                    continue;
                }
                Ok(next) => next,
            };
            match next {
                Some(next) => {
                    let expected = &self.state_outputs[next];
                    let ok = expected
                        .iter()
                        .zip(&self.output_columns)
                        .all(|(e, &c)| modality.same_state(Some(*e), get(c)));
                    verdict.judged[i] = true;
                    verdict.row_accuracy[i] = if ok { 1.0 } else { 0.0 };
                    verdict.expected[i] = Some(expected.clone());
                }
                None => {
                    // The next state depends on an unknown state: in observed
                    // mode the previous row was wrong or undefined, which
                    // costs this row too (as the ternary flip-flop scoring);
                    // a strict machine without a known state is not judged.
                    if self.mode == FsmMode::Observed && i > 0 {
                        verdict.judged[i] = true;
                        verdict.row_accuracy[i] = 0.0;
                    }
                }
            }
            if self.mode == FsmMode::Strict {
                state = next;
            }
        }
        verdict
    }

    pub fn states(&self) -> &[String] {
        &self.states
    }
}

/// Built-in specifications, by name: `ternary_flipflop`, `memory_cell`,
/// `majority_latch` (Q takes X when X = Z, else holds) and
/// `offaxis_counter` (the 8-cell counter: load X when X = Z, else count
/// A -> D -> B -> C -> A; Q shows A, B, C, D as D, C, A, B) and
/// `offaxis_counter_mirrored` (its mirror image: A -> C -> B -> D -> A,
/// shown as C, D, B, A).
pub fn builtin_spec(name: &str) -> Option<FsmSpec> {
    let json = match name {
        "ternary_flipflop" => {
            r#"{"name":"Ternary T flip-flop with reset","inputs":["T","R"],"outputs":["Q"],"states":["A","B","C"],
            "transitions":[{"inputs":{"R":"A"},"next":"A"},{"inputs":{"T":"A"},"next":"="},
            {"from":"A","inputs":{"T":"B"},"next":"B"},{"from":"B","inputs":{"T":"B"},"next":"A"},
            {"from":"C","inputs":{"T":"B"},"next":"C"},{"inputs":{"T":"C"},"next":"C"}]}"#
        }
        "memory_cell" => {
            r#"{"name":"Memorizing cell","inputs":["W"],"outputs":["Q"],
            "transitions":[{"inputs":{"W":"*"},"next":"$W"}]}"#
        }
        "majority_latch" => {
            r#"{"name":"Majority latch","inputs":["X","Z"],"outputs":["Q"],"states":["A","B","C","D"],
            "transitions":[{"equal":["X","Z"],"next":"$X"},{"next":"="}]}"#
        }
        "offaxis_counter" => {
            r#"{"name":"Off-axis counter","inputs":["X","Z"],"outputs":["Q"],"states":["A","B","C","D"],
            "transitions":[{"equal":["X","Z"],"next":"$X"},{"from":"A","next":"D"},{"from":"D","next":"B"},
            {"from":"B","next":"C"},{"from":"C","next":"A"}],
            "output":{"A":{"Q":"D"},"B":{"Q":"C"},"C":{"Q":"A"},"D":{"Q":"B"}}}"#
        }
        "offaxis_counter_mirrored" => {
            r#"{"name":"Off-axis counter (mirrored)","inputs":["X","Z"],"outputs":["Q"],"states":["A","B","C","D"],
            "transitions":[{"equal":["X","Z"],"next":"$X"},{"from":"A","next":"C"},{"from":"C","next":"B"},
            {"from":"B","next":"D"},{"from":"D","next":"A"}],
            "output":{"A":{"Q":"C"},"B":{"Q":"D"},"C":{"Q":"B"},"D":{"Q":"A"}}}"#
        }
        _ => return None,
    };
    Some(serde_json::from_str(json).expect("built-in FSM specification"))
}

pub const BUILTIN_SPECS: [&str; 5] = [
    "ternary_flipflop",
    "memory_cell",
    "majority_latch",
    "offaxis_counter",
    "offaxis_counter_mirrored",
];

#[cfg(test)]
mod tests {
    use super::*;

    fn rows(table: &[&str]) -> Vec<Vec<Option<char>>> {
        table
            .iter()
            .map(|r| {
                r.chars()
                    .map(|c| if c == '-' { None } else { Some(c) })
                    .collect()
            })
            .collect()
    }

    fn columns(labels: &[&str]) -> Vec<String> {
        labels.iter().map(|s| s.to_string()).collect()
    }

    #[test]
    fn builtin_specs_compile() {
        for name in BUILTIN_SPECS {
            let spec = builtin_spec(name).unwrap();
            let mut labels: Vec<String> = spec.inputs.clone();
            labels.extend(spec.outputs.clone());
            spec.compile(&labels, LogicModality::Quaternary).unwrap();
        }
    }

    #[test]
    fn flipflop_sequence_of_the_paper() {
        // T, R, Q of the 66-cell flip-flop at one sub-step (correct).
        let spec = builtin_spec("ternary_flipflop")
            .unwrap()
            .compile(&columns(&["T", "R", "Q"]), LogicModality::Ternary)
            .unwrap();
        let table = rows(&[
            "AAA", "BBB", "BBA", "ABA", "BBB", "ABB", "CBC", "ABC", "BBC", "AAA", "BBB", "CBC",
            "BAA", "CAA", "BBB", "AAA",
        ]);
        let verdict = spec.verify(LogicModality::Ternary, &table);
        assert_eq!(verdict.accuracy(), 1.0, "{:?}", verdict);
        // Q stuck at C: only the reset fails when each row is judged from
        // the previous output; the strict machine finds every row wrong.
        let stuck = rows(&["AAC", "BBC", "BBC", "ABC"]);
        assert_eq!(spec.verify(LogicModality::Ternary, &stuck).accuracy(), 0.75);
        let mut strict = builtin_spec("ternary_flipflop").unwrap();
        strict.mode = FsmMode::Strict;
        let strict = strict
            .compile(&columns(&["T", "R", "Q"]), LogicModality::Ternary)
            .unwrap();
        assert_eq!(
            strict.verify(LogicModality::Ternary, &stuck).accuracy(),
            0.0
        );
        assert_eq!(
            strict.verify(LogicModality::Ternary, &table).accuracy(),
            1.0
        );
    }

    #[test]
    fn majority_latch_holds_unless_both_inputs_agree() {
        let spec = builtin_spec("majority_latch")
            .unwrap()
            .compile(&columns(&["X", "Z", "Q"]), LogicModality::Quaternary)
            .unwrap();
        let table = rows(&["AAA", "ABA", "CDA", "BBB", "CCC", "ABC", "DDD", "CDD"]);
        assert_eq!(
            spec.verify(LogicModality::Quaternary, &table).accuracy(),
            1.0
        );
        // In ternary logic C and D are equal, so C/D loads 0.
        let wrong = rows(&["AAA", "CDA"]);
        assert_eq!(
            spec.verify(LogicModality::Ternary, &wrong).row_accuracy,
            vec![1.0, 0.0]
        );
    }

    #[test]
    fn strict_mode_propagates_and_observed_mode_recovers() {
        let mut spec = builtin_spec("offaxis_counter").unwrap();
        spec.mode = FsmMode::Strict;
        spec.initial = Some("A".into());
        let strict = spec
            .compile(&columns(&["X", "Z", "Q"]), LogicModality::Quaternary)
            .unwrap();
        // Counting from A: states D, B, C, A shown as B, C, A, D.
        let good = rows(&["ABB", "ABC", "ABA", "ABD"]);
        assert_eq!(
            strict.verify(LogicModality::Quaternary, &good).accuracy(),
            1.0
        );
        let bad = rows(&["ABB", "ABA", "ABD", "ABB"]);
        let verdict = strict.verify(LogicModality::Quaternary, &bad);
        assert_eq!(verdict.row_accuracy, vec![1.0, 0.0, 0.0, 0.0]);
        spec.mode = FsmMode::Observed;
        let observed = spec
            .compile(&columns(&["X", "Z", "Q"]), LogicModality::Quaternary)
            .unwrap();
        // Observed: each row is judged from the previous output only.
        let verdict = observed.verify(LogicModality::Quaternary, &bad);
        assert_eq!(&verdict.row_accuracy[1..], &[0.0, 1.0, 1.0]);
    }

    #[test]
    fn unknown_labels_and_states_are_reported() {
        let spec = builtin_spec("ternary_flipflop").unwrap();
        assert!(spec
            .compile(&columns(&["T", "Q"]), LogicModality::Ternary)
            .unwrap_err()
            .contains("'R'"));
        let mut bad = spec.clone();
        bad.transitions[0].next = "E".into();
        assert!(bad
            .compile(&columns(&["T", "R", "Q"]), LogicModality::Ternary)
            .is_err());
    }
}
