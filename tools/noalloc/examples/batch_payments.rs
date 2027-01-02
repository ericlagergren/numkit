//! Parse a column of payments, convert at a four-place rate and pack the cents.
//! All input construction and storage allocation happen before measurement.
#[path = "../src/counter.rs"]
mod counter;

use std::{fmt::Write, hint::black_box, sync::atomic::Ordering::Relaxed, time::Instant};

use numkit::{
    ConversionError, Fixed64, Rounding,
    batch::{self, BatchError, FormatError},
};

type Cents = Fixed64<2>;
type Rate = Fixed64<4>;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Failure {
    Parse(BatchError),
    Multiply(BatchError),
    Pack(FormatError),
}
type Outcome = Result<usize, Failure>;

#[derive(Debug, PartialEq, Eq)]
struct Buffers {
    parsed: Vec<Cents>,
    converted: Vec<Cents>,
    bytes: Vec<u8>,
    ends: Vec<usize>,
}

impl Buffers {
    fn new(n: usize, capacity: usize) -> Self {
        Self {
            parsed: vec![Cents::MIN; n],
            converted: vec![Cents::MIN; n],
            bytes: vec![0xff; capacity],
            ends: vec![usize::MAX; n + 1],
        }
    }
}

type Run = fn(&[&str], &[Rate], &mut Buffers, &mut String) -> Outcome;

fn columns(fields: &[&str], rates: &[Rate], out: &mut Buffers, _: &mut String) -> Outcome {
    Cents::batch_parse_exact(fields, &mut out.parsed).map_err(Failure::Parse)?;
    Cents::batch_mul_to(&out.parsed, rates, &mut out.converted, Rounding::HalfEven)
        .map_err(Failure::Multiply)?;
    batch::format(&out.converted, &mut out.bytes, &mut out.ends).map_err(Failure::Pack)
}

// Match all three passes, the stopping point of each pass and the output
// storage. Staging one Display field preserves the entire unwritten suffix.
fn scalar(fields: &[&str], rates: &[Rate], out: &mut Buffers, row: &mut String) -> Outcome {
    for (index, (field, dst)) in fields.iter().zip(&mut out.parsed).enumerate() {
        *dst = Cents::parse_exact(field)
            .map_err(|error| Failure::Parse(BatchError::Row { index, error }))?;
    }
    for (index, ((x, rate), dst)) in out
        .parsed
        .iter()
        .zip(rates)
        .zip(&mut out.converted)
        .enumerate()
    {
        *dst = x
            .checked_mul_to(*rate, Rounding::HalfEven)
            .map_err(|error| Failure::Multiply(BatchError::Row { index, error }))?;
    }
    out.ends[0] = 0;
    let mut written = 0;
    for (index, x) in out.converted.iter().enumerate() {
        row.clear();
        write!(row, "{x}").unwrap();
        let next = written + row.len();
        let slot = out
            .bytes
            .get_mut(written..next)
            .ok_or(Failure::Pack(FormatError::Capacity { index, written }))?;
        slot.copy_from_slice(row.as_bytes());
        written = next;
        out.ends[index + 1] = next;
    }
    Ok(written)
}

fn text(cents: i64, width: usize) -> String {
    let sign = if cents < 0 { "-" } else { "" };
    let m = cents.unsigned_abs();
    format!("{sign}{:0width$}.{:02}", m / 100, m % 100)
}

// Independent integer oracle. The floor quotient and nonnegative remainder
// implement ties to even for both credits and charges.
fn converted(cents: i64, rate: i64) -> Option<i64> {
    let product = i128::from(cents) * i128::from(rate);
    let q = product.div_euclid(10_000);
    let r = product.rem_euclid(10_000);
    let up = r > 5000 || (r == 5000 && q % 2 != 0);
    i64::try_from(q + i128::from(up)).ok()
}

#[derive(Debug, Copy, Clone)]
enum Case {
    Success,
    Invalid,
    Inexact,
    Overflow,
    Capacity,
}

struct Input {
    fields: Vec<String>,
    rates: Vec<Rate>,
    expected: Buffers,
    result: Outcome,
}

// Construct a successful column and then inject at most one fault. Success
// uses exact capacity. On failure only the completed stages and their valid
// prefixes should replace the sentinels.
fn generate(n: usize, case: Case, index: usize) -> Input {
    let mut fields = Vec::with_capacity(n);
    let mut rates = Vec::with_capacity(n);
    let mut expected = Buffers::new(n, 0);
    let mut state = 917203u64;
    expected.ends[0] = 0;
    for i in 0..n {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        let mut raw = (state as i64) % 10_000_000_000;
        let mut rate = 5000 + (state >> 32) as i64 % 15001;
        if i % 31 < 4 {
            raw = [1, -1, 3, -3][i % 31];
            rate = 5000;
        } else if i % 17 == 0 {
            raw = 0;
        }
        fields.push(match i % 5 {
            0 => format!("{raw}e-2"),
            1 => text(raw, 18),
            2 => text(raw, 1) + "000",
            _ => text(raw, 1),
        });
        rates.push(Rate::from_raw(rate));
        let amount = converted(raw, rate).unwrap();
        expected.parsed[i] = Cents::from_raw(raw);
        expected.converted[i] = Cents::from_raw(amount);
        expected.bytes.extend_from_slice(text(amount, 1).as_bytes());
        expected.ends[i + 1] = expected.bytes.len();
    }
    let result = match case {
        Case::Success => Ok(expected.bytes.len()),
        Case::Invalid | Case::Inexact => {
            let (field, error) = match case {
                Case::Invalid => ("1.2.3", ConversionError::Invalid),
                _ => ("0.001", ConversionError::Inexact),
            };
            fields[index] = field.into();
            expected.parsed[index..].fill(Cents::MIN);
            expected.converted.fill(Cents::MIN);
            expected.bytes.fill(0xff);
            expected.ends.fill(usize::MAX);
            Err(Failure::Parse(BatchError::Row { index, error }))
        }
        Case::Overflow => {
            assert!(converted(i64::MAX, 20_000).is_none());
            fields[index] = text(i64::MAX, 1);
            rates[index] = Rate::from_raw(20_000);
            expected.parsed[index] = Cents::MAX;
            expected.converted[index..].fill(Cents::MIN);
            expected.bytes.fill(0xff);
            expected.ends.fill(usize::MAX);
            Err(Failure::Multiply(BatchError::Row {
                index,
                error: ConversionError::Range,
            }))
        }
        Case::Capacity => {
            let written = expected.ends[index];
            expected.bytes.truncate(expected.ends[index + 1] - 1);
            expected.bytes[written..].fill(0xff);
            expected.ends[index + 1..].fill(usize::MAX);
            Err(Failure::Pack(FormatError::Capacity { index, written }))
        }
    };
    Input {
        fields,
        rates,
        expected,
        result,
    }
}

fn measure(n: usize, case: Case, index: usize) {
    let input = generate(n, case, index);
    let fields: Vec<_> = input.fields.iter().map(String::as_str).collect();
    let before = counter::LIVE.load(Relaxed);
    let mut out = Buffers::new(n, input.expected.bytes.len());
    let mut row = String::with_capacity(21);
    let live = counter::LIVE.load(Relaxed);
    let storage = live - before;
    counter::PEAK.store(live, Relaxed);
    let mut allocations = 0;
    let mut run = |f: Run, count: usize| {
        let f = black_box(f);
        let before = counter::calls();
        let start = Instant::now();
        for _ in 0..count {
            let _ = black_box(f(
                black_box(&fields),
                black_box(&input.rates),
                &mut out,
                &mut row,
            ));
            black_box(&out);
        }
        let elapsed = start.elapsed().as_nanos();
        allocations += counter::calls() - before;
        elapsed as f64 / count as f64
    };
    let visited = if matches!(case, Case::Invalid | Case::Inexact) {
        index + 1
    } else {
        n
    };
    let count = 131072usize.div_ceil(visited).min(4096);
    run(scalar, 1);
    run(columns, 1);
    let mut ss = [0.0; 21];
    let mut bs = [0.0; 21];
    let mut ratios = [0.0; 21];
    for i in 0..ss.len() {
        if i % 2 == 0 {
            ss[i] = run(scalar, count);
            bs[i] = run(columns, count);
        } else {
            bs[i] = run(columns, count);
            ss[i] = run(scalar, count);
        }
        ratios[i] = ss[i] / bs[i];
    }
    let peak = counter::PEAK.load(Relaxed) - live;
    assert_eq!((allocations, peak), (0, 0));
    assert_eq!(counter::LIVE.load(Relaxed), live);
    ss.sort_unstable_by(f64::total_cmp);
    bs.sort_unstable_by(f64::total_cmp);
    ratios.sort_unstable_by(f64::total_cmp);
    let ratio = ratios[10];
    let mut mad = ratios.map(|x| (x - ratio).abs());
    mad.sort_unstable_by(f64::total_cmp);
    let at = if matches!(case, Case::Success) {
        String::new()
    } else {
        index.to_string()
    };
    println!(
        "{case:?},{n},{at},{count},{:.1},{:.1},{ratio:.3},{:.3},{allocations},{storage},{peak}",
        ss[10], bs[10], mad[10]
    );
}

fn verify(n: usize, case: Case, index: usize) {
    let input = generate(n, case, index);
    let fields: Vec<_> = input.fields.iter().map(String::as_str).collect();
    for f in [scalar as Run, columns] {
        let mut out = Buffers::new(n, input.expected.bytes.len());
        let mut row = String::with_capacity(21);
        let before = counter::calls();
        let result = f(&fields, &input.rates, &mut out, &mut row);
        assert_eq!(counter::calls(), before);
        assert_eq!(result, input.result);
        assert_eq!(out, input.expected);
    }
}

fn main() {
    let cases = [Case::Invalid, Case::Inexact, Case::Overflow, Case::Capacity];
    for n in [0, 1, 7, 8, 63, 64, 65, 71, 72, 1024, 65537] {
        verify(n, Case::Success, n);
        if n <= 72 {
            for case in cases {
                for i in 0..n {
                    verify(n, case, i);
                }
            }
        } else {
            for case in cases {
                for i in [0, n / 2, n - 1] {
                    verify(n, case, i);
                }
            }
        }
    }
    println!(
        "case,rows,failure_index,repetitions,scalar_ns,batch_ns,ratio,ratio_mad,allocations,buffer_bytes,peak_extra_bytes"
    );
    for n in [7, 65, 1024, 65537] {
        measure(n, Case::Success, n);
    }
    for case in cases {
        for i in [0, 512, 1023] {
            measure(1024, case, i);
        }
    }
}
