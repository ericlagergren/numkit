//! Summarize request latencies from several workers without order effects.
mod common;

use std::thread;

use common::Result;
use numkit::{
    Context, ConversionError, ExactHigherMoments, ExactRegression, Fixed64, Population,
    QuantileMethod, Rounding, rank,
};

const SAMPLE: &str = include_str!("data/requests.txt");
const WORKERS: usize = 4;
const METHODS: [QuantileMethod; 9] = [
    QuantileMethod::Type1,
    QuantileMethod::Type2,
    QuantileMethod::Type3,
    QuantileMethod::Type4,
    QuantileMethod::Type5,
    QuantileMethod::Type6,
    QuantileMethod::Type7,
    QuantileMethod::Type8,
    QuantileMethod::Type9,
];
type Reading = Fixed64<3>;

fn main() -> Result<()> {
    common::run(SAMPLE, |input| report(input, WORKERS))
}

/// Exact running totals. Merging gives the same state in any order.
#[derive(Default)]
struct Totals {
    latency: ExactHigherMoments<Reading, 64>,
    against_size: ExactRegression<Reading, 16>,
}

impl Totals {
    fn collect(rows: &[(Reading, Reading)]) -> std::result::Result<Self, ConversionError> {
        let mut totals = Self::default();
        for &(size, latency) in rows {
            totals.latency.push(latency)?;
            totals.against_size.push(size, latency)?;
        }
        Ok(totals)
    }

    fn merge(&mut self, other: &Self) -> std::result::Result<(), ConversionError> {
        self.latency.merge(&other.latency)?;
        self.against_size.merge(&other.against_size)
    }
}

fn requests(input: &str) -> Result<Vec<(Reading, Reading)>> {
    let mut requests = Vec::new();
    for (line, row) in common::rows(input) {
        let fields: Vec<_> = row.split_whitespace().collect();
        let &[size, latency] = fields.as_slice() else {
            return Err(format!("line {line}: expected a size and a latency").into());
        };
        let parse = |field: &str| {
            field
                .parse::<Reading>()
                .map_err(|e| format!("line {line}: {e}"))
        };
        requests.push((parse(size)?, parse(latency)?));
    }
    if requests.is_empty() {
        return Err("no requests".into());
    }
    Ok(requests)
}

fn report(input: &str, workers: usize) -> Result<String> {
    let requests = requests(input)?;
    let shard = requests.len().div_ceil(workers);
    let parts: Vec<_> = thread::scope(|scope| {
        let workers: Vec<_> = requests
            .chunks(shard)
            .map(|rows| scope.spawn(|| Totals::collect(rows)))
            .collect();
        workers.into_iter().map(|w| w.join()).collect()
    });
    let mut totals = Totals::default();
    for part in parts {
        totals.merge(&part.map_err(|_| "a worker panicked")??)?;
    }

    let (sizes, mut latencies): (Vec<_>, Vec<_>) = requests.into_iter().unzip();
    let mut output = String::from("statistic\tvalue\n");
    let mut line = |name: &str, value: Reading| output += &format!("{name}\t{value}\n");

    // The totals hold exact sums. Each statistic rounds once from them.
    let sample = Population::Sample;
    line("skewness", totals.latency.skewness(sample)?);
    line("excess_kurtosis", totals.latency.excess_kurtosis(sample)?);
    line("pearson", totals.against_size.correlation()?);

    // Rank correlations are exact square roots of fractions until rounded.
    let mut cx = Context::new(20)?;
    let spearman = rank::spearman(&sizes, &latencies)?;
    let kendall = rank::kendall_tau_b(&sizes, &latencies)?;
    for (name, exact) in [("spearman", spearman), ("kendall_tau_b", kendall)] {
        let rounded = exact.enclose(&mut cx)?.try_round_to(Rounding::HalfEven)?;
        line(
            name,
            rounded.ok_or("the bounds straddle a rounding boundary")?,
        );
    }

    // Every method answers "what is p95?" for the same requests.
    for (k, method) in METHODS.into_iter().enumerate() {
        let p95 = Reading::quantile_with(&mut latencies, 95, 100, method)?;
        line(&format!("p95_type_{}", k + 1), p95);
    }
    Ok(output)
}

#[cfg(test)]
mod tests {
    use super::{Result, SAMPLE, report};

    #[test]
    fn sample_report() -> Result<()> {
        assert_eq!(report(SAMPLE, 4)?, include_str!("data/latency.tsv"));
        Ok(())
    }

    #[test]
    fn sharding_and_order_do_not_matter() -> Result<()> {
        let expected = report(SAMPLE, 1)?;
        let reversed: Vec<_> = SAMPLE.lines().rev().collect();
        for workers in [2, 3, 7, 20, 64] {
            assert_eq!(report(SAMPLE, workers)?, expected);
            assert_eq!(report(&reversed.join("\n"), workers)?, expected);
        }
        Ok(())
    }

    #[test]
    fn rejects_incomplete_input() {
        // One request has no spread, and a constant column no correlation.
        for input in [
            "",
            "1",
            "1 2 3",
            "1 x",
            "1 2.0001",
            "1 2",
            "1 2\n1 3\n1 4\n1 5",
        ] {
            assert!(report(input, 2).is_err(), "{input}");
        }
    }
}
