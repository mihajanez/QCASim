//! Export of the traces of a simulation (clock signals and the
//! polarizations of the stored input and output cells) as CSV, for
//! spreadsheets and scripts, or as a Value Change Dump (VCD, IEEE 1364), for
//! waveform viewers such as GTKWave. Time is the sample index.

use crate::design::file::QCADesign;
use crate::simulation::file::QCASimulationData;
use std::fmt::Write;

/// Name of every trace column: the four clocks, then every polarization
/// component of every stored cell (its label, or layer-cell index).
pub fn trace_names(design: &QCADesign, data: &QCASimulationData) -> Vec<String> {
    let mut names: Vec<String> = (0..4).map(|i| format!("clock{i}")).collect();
    for cell_data in &data.cells_data {
        let index = &cell_data.index;
        let cell = &design.layers[index.layer].cells[index.cell];
        let base = cell
            .label
            .clone()
            .filter(|l| !l.trim().is_empty())
            .unwrap_or_else(|| format!("cell_{}_{}", index.layer, index.cell));
        let components = components(data, cell_data.data.len());
        if components == 1 {
            names.push(base);
        } else {
            for k in 0..components {
                names.push(format!("{base}_P{}", k + 1));
            }
        }
    }
    names
}

fn components(data: &QCASimulationData, values: usize) -> usize {
    (values / data.metadata.num_samples.max(1)).max(1)
}

/// The value of every trace at `sample`, in the order of `trace_names`.
fn sample_values(data: &QCASimulationData, sample: usize) -> Vec<f64> {
    let mut values: Vec<f64> = data.clock_data.iter().map(|c| c[sample]).collect();
    for cell_data in &data.cells_data {
        let k = components(data, cell_data.data.len());
        values.extend_from_slice(&cell_data.data[sample * k..(sample + 1) * k]);
    }
    values
}

/// CSV with a header line and one line per sample.
pub fn to_csv(design: &QCADesign, data: &QCASimulationData) -> String {
    let mut out = String::from("sample");
    for name in trace_names(design, data) {
        out.push(',');
        // Quote names that contain separators.
        if name.contains([',', '"']) {
            let _ = write!(out, "\"{}\"", name.replace('"', "\"\""));
        } else {
            out.push_str(&name);
        }
    }
    out.push('\n');
    for sample in 0..data.metadata.num_samples {
        let _ = write!(out, "{sample}");
        for value in sample_values(data, sample) {
            let _ = write!(out, ",{value}");
        }
        out.push('\n');
    }
    out
}

/// Identifier of the n-th VCD variable (printable ASCII, base 94).
fn vcd_id(mut n: usize) -> String {
    let mut id = String::new();
    loop {
        id.push((b'!' + (n % 94) as u8) as char);
        n /= 94;
        if n == 0 {
            return id;
        }
        n -= 1;
    }
}

/// VCD with one real-valued variable per trace; only changed values are
/// written.
pub fn to_vcd(design: &QCADesign, data: &QCASimulationData) -> String {
    let names = trace_names(design, data);
    let mut out = String::new();
    let _ = writeln!(out, "$date {} $end", data.metadata.start_time.to_rfc3339());
    let _ = writeln!(
        out,
        "$version QCASim {} $end",
        data.metadata.qca_core_version
    );
    let _ = writeln!(out, "$comment time unit = one simulation sample $end");
    let _ = writeln!(out, "$timescale 1 s $end");
    let _ = writeln!(out, "$scope module qca $end");
    for (n, name) in names.iter().enumerate() {
        let name: String = name
            .chars()
            .map(|c| if c.is_whitespace() { '_' } else { c })
            .collect();
        let _ = writeln!(out, "$var real 64 {} {} $end", vcd_id(n), name);
    }
    let _ = writeln!(out, "$upscope $end\n$enddefinitions $end");
    let mut last: Vec<Option<f64>> = vec![None; names.len()];
    for sample in 0..data.metadata.num_samples {
        let values = sample_values(data, sample);
        let mut header = false;
        for (n, value) in values.iter().enumerate() {
            if last[n] != Some(*value) {
                if !header {
                    let _ = writeln!(out, "#{sample}");
                    header = true;
                }
                let _ = writeln!(out, "r{} {}", value, vcd_id(n));
                last[n] = Some(*value);
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn vcd_identifiers_are_unique() {
        let ids: std::collections::HashSet<String> = (0..20_000).map(vcd_id).collect();
        assert_eq!(ids.len(), 20_000);
        assert_eq!(vcd_id(0), "!");
    }
}
