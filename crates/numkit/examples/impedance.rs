//! Propagate correlated measurement uncertainty into a circuit's resistance and reactance.
mod common;

use common::Result;
use numkit::{Dual, Population, Rounding, d128};

const SAMPLE: &str = include_str!("data/impedance.txt");
const NAMES: [&str; 3] = ["resistance", "reactance", "impedance"];

fn main() -> Result<()> {
    common::run(SAMPLE, report)
}

/// Transpose the rows into one series each for voltage, current and phase.
fn readings(input: &str) -> Result<[Vec<d128>; 3]> {
    let mut columns = [const { Vec::new() }; 3];
    for (line, row) in common::rows(input) {
        let fields: Vec<_> = row.split_whitespace().collect();
        if fields.len() != columns.len() {
            return Err(format!("line {line}: expected voltage, current and phase").into());
        }
        for (column, field) in columns.iter_mut().zip(fields) {
            let x: d128 = field.parse().map_err(|e| format!("line {line}: {e}"))?;
            if !x.is_finite() {
                return Err(format!("line {line}: expected finite readings").into());
            }
            column.push(x);
        }
    }
    Ok(columns)
}

/// R = V cos φ / I, X = V sin φ / I and |Z| = V / I.
fn circuit([v, i, phase]: [Dual<d128>; 3]) -> Result<[Dual<d128>; 3]> {
    let z = v / i;
    Ok([z * phase.try_cos()?, z * phase.try_sin()?, z])
}

fn report(input: &str) -> Result<String> {
    let columns = readings(input)?;
    let count = columns[0].len();
    let n: d128 = count.to_string().parse()?;
    let mut means = [d128::ZERO; 3];
    let mut variances = [d128::ZERO; 3];
    for (i, x) in columns.iter().enumerate() {
        means[i] = d128::mean(x)?;
        variances[i] = d128::variance(x, Population::Sample)? / n;
    }

    // Seed one input at a time to read off its partial derivatives.
    let values = circuit(means.map(Dual::constant))?.map(|q| q.value);
    if values.iter().any(|x| !x.is_finite()) {
        return Err("the mean current must be nonzero".into());
    }
    let mut slopes = [[d128::ZERO; 3]; 3];
    for input in 0..3 {
        let mut seeds = means.map(Dual::constant);
        seeds[input] = Dual::variable(means[input]);
        for (row, q) in slopes.iter_mut().zip(circuit(seeds)?) {
            row[input] = q.derivative;
        }
    }

    let ohms = |x: d128| x.try_quantize(3, Rounding::HalfEven);
    let mut output = String::from("quantity\tohms\tuncertainty\tif_independent\n");
    let mut changes = vec![d128::ZERO; count];
    for (k, name) in NAMES.iter().enumerate() {
        // Project each centered reading onto the gradient before taking
        // its variance. This keeps the covariance terms without rounding
        // them separately, which can give a negative variance at cancellation.
        changes.fill(d128::ZERO);
        let mut diagonal = d128::ZERO;
        for (i, &slope) in slopes[k].iter().enumerate() {
            for (change, &x) in changes.iter_mut().zip(&columns[i]) {
                *change += slope * (x - means[i]);
            }
            diagonal += slope * slope * variances[i];
        }
        let variance = d128::variance(&changes, Population::Sample)? / n;
        let value = ohms(values[k])?;
        let correlated = ohms(variance.try_sqrt()?)?;
        let independent = ohms(diagonal.try_sqrt()?)?;
        output += &format!("{name}\t{value}\t{correlated}\t{independent}\n");
    }
    Ok(output)
}

#[cfg(test)]
mod tests {
    use super::{Result, SAMPLE, report};

    #[test]
    fn published_measurement() -> Result<()> {
        assert_eq!(report(SAMPLE)?, include_str!("data/impedance.tsv"));
        Ok(())
    }

    #[test]
    fn steady_readings_have_no_uncertainty() -> Result<()> {
        // A zero phase angle leaves a pure resistance.
        let output = report("10 2 0\n10 2 0")?;
        assert!(output.contains("resistance\t5.000\t0.000\t0.000\n"));
        assert!(output.contains("reactance\t0.000\t0.000\t0.000\n"));
        Ok(())
    }

    #[test]
    fn proportional_errors_cancel_in_a_ratio() -> Result<()> {
        // Voltage and current drift together, so V / I stays at 5 ohms.
        let output = report("10 2 0\n20 4 0\n30 6 0")?;
        assert!(output.contains("impedance\t5.000\t0.000\t"));
        assert!(!output.contains("impedance\t5.000\t0.000\t0.000"));
        Ok(())
    }

    #[test]
    fn repeating_covariances_cancel_without_a_negative_variance() -> Result<()> {
        // Rounding 4/3, 2/3 and 1/3 separately gave a variance of -3e-34.
        let output = report("2 1 0\n4 2 0\n6 3 0")?;
        assert!(output.contains("impedance\t2.000\t0.000\t0.816\n"));
        assert!(output.contains("resistance\t2.000\t0.000\t0.816\n"));
        Ok(())
    }

    #[test]
    fn rejects_unusable_readings() {
        for input in [
            "",
            "5 0.02 1",
            "5 0.02\n5 0.02",
            "5 NaN 1\n5 0.02 1",
            "5 0 1\n5 0 1",
        ] {
            assert!(report(input).is_err(), "{input}");
        }
    }
}
