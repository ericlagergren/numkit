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
    let n: d128 = columns[0].len().to_string().parse()?;
    let mut means = [d128::ZERO; 3];
    let mut covariance = [[d128::ZERO; 3]; 3];
    for (i, x) in columns.iter().enumerate() {
        means[i] = d128::mean(x)?;
        for (j, y) in columns.iter().enumerate() {
            // Dividing by n turns the scatter of single readings into the
            // covariance of their means.
            covariance[i][j] = d128::covariance(x, y, Population::Sample)? / n;
        }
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

    // First-order propagation: cov(p, q) = Σᵢⱼ (∂p/∂xᵢ) (∂q/∂xⱼ) cov(xᵢ, xⱼ).
    let propagate = |p: usize, q: usize, independent: bool| {
        let mut sum = d128::ZERO;
        for i in 0..3 {
            for j in 0..3 {
                if i == j || !independent {
                    sum += slopes[p][i] * slopes[q][j] * covariance[i][j];
                }
            }
        }
        sum
    };

    let ohms = |x: d128| x.try_quantize(3, Rounding::HalfEven);
    let mut output = String::from("quantity\tohms\tuncertainty\tif_independent\n");
    for (k, name) in NAMES.iter().enumerate() {
        let value = ohms(values[k])?;
        let correlated = ohms(propagate(k, k, false).try_sqrt()?)?;
        let independent = ohms(propagate(k, k, true).try_sqrt()?)?;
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
