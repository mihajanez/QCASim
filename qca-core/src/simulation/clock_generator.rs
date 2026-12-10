use crate::objects::generator::{Generator, GeneratorConfig};
use crate::simulation::model::ClockWaveform;
use std::convert::TryInto;
use std::f64::consts::PI;

/// Configuration for clock generator
#[derive(Clone)]
pub struct ClockConfig {
    /// Number of samples
    pub num_samples: usize,
    /// Number of clock cycles
    pub num_cycles: usize,
    /// Minimum amplitude value
    pub amplitude_min: f64,
    /// Maximum amplitude value
    pub amplitude_max: f64,
    /// Shape of the clock signals
    pub waveform: ClockWaveform,
}

impl GeneratorConfig for ClockConfig {}

/// Generator for clock values that produces arrays of 4 clock values
pub struct ClockGenerator {
    config: ClockConfig,
}

impl Generator for ClockGenerator {
    type Config = ClockConfig;
    type Output = [f64; 4];

    fn new(config: Self::Config) -> Self {
        Self { config }
    }

    fn generate(&self, sample: usize) -> Option<Self::Output> {
        if sample >= self.config.num_samples {
            return None;
        }

        let clock_cycles = self.config.num_cycles;
        let samples_per_cycle = self.config.num_samples / clock_cycles;
        let ampl_min = self.config.amplitude_min;
        let ampl_max = self.config.amplitude_max;

        // let clock_extension = if self.config.extend_last_cycle {
        //     1.0 / 4.0
        // } else {
        //     0.0
        // };

        let sample_fac = sample.rem_euclid(samples_per_cycle) as f64 / samples_per_cycle as f64;
        let states: Vec<f64> = match self.config.waveform {
            ClockWaveform::QCAForge => (0..4)
                .map(|i| {
                    let mut clock = sample_fac - (i as f64 * 0.25);
                    clock = clock.rem_euclid(1.0);
                    if clock < 0.25 {
                        (1.0 + ((1.0 - clock / 0.25) * PI).cos()) / 2.0
                    } else if clock < 0.5 {
                        1.0
                    } else if clock < 0.75 {
                        (1.0 + (PI * (clock - 0.5) / 0.25).cos()) / 2.0
                    } else {
                        0.0
                    }
                })
                .map(|v| -((ampl_max - ampl_min) * (1.0 - v) + ampl_min))
                .collect(),
            // QCADesigner (bistable_simulation.c, coherence_vector.c): the
            // amplitude is (max - min) * 2 * cos(2 pi t / T - i pi / 2) +
            // (max + min) / 2, clipped to [min, max]; zone i lags zone 0 by
            // i quarter periods. It is the energy that the minimum amplitude
            // (hold) and maximum amplitude (relax) of QCAForge's own
            // waveform correspond to, so the same sign convention applies.
            ClockWaveform::QCADesigner => (0..4)
                .map(|i| {
                    let angle = 2.0 * PI * sample_fac - PI * i as f64 / 2.0;
                    let value =
                        (ampl_max - ampl_min) * 2.0 * angle.cos() + (ampl_max + ampl_min) / 2.0;
                    -value.clamp(ampl_min, ampl_max)
                })
                .collect(),
            // QCADesigner-E (coherence_vector_energy.c, GAUSS clock with the
            // flank time t_slope_ramp a quarter of the period): zone i lags
            // zone 0 by i quarter periods; at the start of its period a zone
            // is at the minimum amplitude.
            ClockWaveform::QCADesignerE => (0..4)
                .map(|i| {
                    let sigma = 0.25 / 3.0;
                    let phase = (sample_fac - i as f64 * 0.25).rem_euclid(1.0);
                    let value = if phase < 0.5 {
                        ampl_max - (ampl_max - ampl_min) * (-0.5 * (phase / sigma).powi(2)).exp()
                    } else {
                        ampl_min
                            + (ampl_max - ampl_min) * (-0.5 * ((phase - 0.5) / sigma).powi(2)).exp()
                    };
                    -value.clamp(ampl_min, ampl_max)
                })
                .collect(),
        };
        Some(states.try_into().unwrap())
    }

    fn num_samples(&self) -> usize {
        self.config.num_samples
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn clocks(waveform: ClockWaveform, sample: usize) -> [f64; 4] {
        ClockGenerator::new(ClockConfig {
            num_samples: 400,
            num_cycles: 1,
            amplitude_min: 0.2,
            amplitude_max: 6.0,
            waveform,
        })
        .generate(sample)
        .unwrap()
    }

    #[test]
    fn qcadesigner_waveform() {
        // Zone 0 relaxes at the start of the period and holds in its middle;
        // zone i lags zone 0 by i quarter periods.
        assert_eq!(clocks(ClockWaveform::QCADesigner, 0)[0], -6.0);
        assert_eq!(clocks(ClockWaveform::QCADesigner, 200)[0], -0.2);
        assert_eq!(clocks(ClockWaveform::QCADesigner, 300)[1], -0.2);
        assert_eq!(clocks(ClockWaveform::QCADesigner, 0)[2], -0.2);
        // Halfway through the switch (a quarter period) the amplitude is
        // halfway between minimum and maximum.
        assert!((clocks(ClockWaveform::QCADesigner, 100)[0] + 3.1).abs() < 1e-9);
        // The hold lasts from 0.29 to 0.71 of the period (|cos| >= 1/4).
        assert_eq!(clocks(ClockWaveform::QCADesigner, 117)[0], -0.2);
        assert!(clocks(ClockWaveform::QCADesigner, 112)[0] < -0.2);
    }

    #[test]
    fn qcaforge_waveform() {
        // Switch, hold, release and relax phases of a quarter period each.
        assert_eq!(clocks(ClockWaveform::QCAForge, 0)[0], -6.0);
        // QCADesigner-E: minimum at the start of the period, maximum after
        // the rising flank, minimum again after the falling flank.
        assert!((clocks(ClockWaveform::QCADesignerE, 0)[0] + 0.2).abs() < 1e-12);
        assert!((clocks(ClockWaveform::QCADesignerE, 150)[0] + 6.0).abs() < 1e-3);
        assert!((clocks(ClockWaveform::QCADesignerE, 200)[0] + 6.0).abs() < 1e-12);
        assert!((clocks(ClockWaveform::QCADesignerE, 350)[0] + 0.2).abs() < 1e-3);
        assert!((clocks(ClockWaveform::QCADesignerE, 100)[1] + 0.2).abs() < 1e-12);
        assert_eq!(clocks(ClockWaveform::QCAForge, 150)[0], -0.2);
        assert_eq!(clocks(ClockWaveform::QCAForge, 350)[0], -6.0);
    }
}
