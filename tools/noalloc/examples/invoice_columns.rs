//! Parse, convert, total and pack nullable invoice lines in reusable buffers.
#[path = "../src/counter.rs"]
mod counter;
#[path = "invoice_columns/input.rs"]
mod input;

use std::{
    fmt::Display, hint::black_box, io::Write, sync::atomic::Ordering::Relaxed, time::Instant,
};

use input::{Input, Mask, Reference, generate};
use numkit::{Classify, Fixed32, Fixed64, Fixed128, Rounding, batch};

// Both columns are text at entry. All paths round once per line.
trait Cents: Classify + Copy + Default + Display {
    type Amount: Copy + Default;
    type Rate: Copy + Default;
    fn line(amount: &str, rate: &str) -> Self;
    fn parse_div(
        amount: &[&str],
        rate: &[&str],
        a: &mut [Self::Amount],
        b: &mut [Self::Rate],
        dst: &mut [Self],
    );
    fn units(self) -> i128;
}

macro_rules! currency {
    ($fixed:ident) => {
        impl Cents for $fixed<2> {
            type Amount = $fixed<4>;
            type Rate = $fixed<6>;
            fn line(amount: &str, rate: &str) -> Self {
                let x = Self::Amount::parse_exact(amount).unwrap();
                let y = Self::Rate::parse_exact(rate).unwrap();
                x.checked_div_to(y, Rounding::HalfEven).unwrap()
            }
            fn parse_div(
                amount: &[&str],
                rate: &[&str],
                a: &mut [Self::Amount],
                b: &mut [Self::Rate],
                dst: &mut [Self],
            ) {
                Self::Amount::batch_parse_exact(amount, a).unwrap();
                Self::Rate::batch_parse_exact(rate, b).unwrap();
                Self::Amount::batch_div_to(a, b, dst, Rounding::HalfEven).unwrap();
            }
            fn units(self) -> i128 {
                self.raw() as i128
            }
        }
    };
}
currency!(Fixed32);
currency!(Fixed64);
currency!(Fixed128);

#[derive(Debug, Copy, Clone)]
enum Path {
    Scalar,
    Runs,
    Compact,
}

#[derive(Default, Debug, PartialEq)]
struct Totals {
    count: usize,
    cents: i128,
}

struct Output {
    bytes: Vec<u8>,
    offsets: Vec<usize>,
    totals: Totals,
}

impl Output {
    fn check(&self, want: &Reference) {
        assert_eq!(self.totals, want.totals);
        assert_eq!(self.offsets, want.offsets);
        assert_eq!(&self.bytes[..want.text.len()], want.text.as_bytes());
    }

    fn scalar<T: Cents>(&mut self, input: &Input) {
        let mut totals = Totals::default();
        self.offsets[0] = 0;
        let capacity = self.bytes.len();
        let mut buf = self.bytes.as_mut_slice();
        for (i, &valid) in input.valid.iter().enumerate() {
            if valid {
                let value = T::line(input.amounts[i], input.rates[i]);
                totals.count += 1;
                totals.cents += value.units();
                write!(buf, "{value}").unwrap();
            }
            self.offsets[i + 1] = capacity - buf.len();
        }
        self.totals = totals;
    }
}

// Work arrays are reused from the beginning for each valid run.
struct Batch<T: Cents> {
    amounts: Vec<T::Amount>,
    rates: Vec<T::Rate>,
    cents: Vec<T>,
}

impl<T: Cents> Batch<T> {
    fn convert(
        &mut self,
        amounts: &[&str],
        rates: &[&str],
        bytes: &mut [u8],
        offsets: &mut [usize],
    ) -> (usize, i128) {
        let n = amounts.len();
        let values = &mut self.cents[..n];
        T::parse_div(
            amounts,
            rates,
            &mut self.amounts[..n],
            &mut self.rates[..n],
            values,
        );
        let total = values.iter().map(|x| x.units()).sum();
        let written = batch::format(values, bytes, offsets).unwrap();
        (written, total)
    }

    fn runs(&mut self, input: &Input, out: &mut Output) {
        let mut totals = Totals::default();
        let mut used = 0;
        out.offsets[0] = 0;
        let mut i = 0;
        while i < input.valid.len() {
            if !input.valid[i] {
                out.offsets[i + 1] = used;
                i += 1;
                continue;
            }
            let start = i;
            while i < input.valid.len() && input.valid[i] {
                i += 1;
            }
            let offsets = &mut out.offsets[start..=i];
            let (written, sum) = self.convert(
                &input.amounts[start..i],
                &input.rates[start..i],
                &mut out.bytes[used..],
                offsets,
            );
            if used != 0 {
                for offset in offsets {
                    *offset += used;
                }
            }
            used += written;
            totals.cents += sum;
            totals.count += i - start;
        }
        out.totals = totals;
    }
}

struct Worker<T: Cents> {
    path: Path,
    batch: Batch<T>,
    amounts: Vec<&'static str>,
    rates: Vec<&'static str>,
    out: Output,
    bytes: usize,
}

impl<T: Cents> Worker<T> {
    fn new(path: Path, n: usize) -> Self {
        let before = counter::LIVE.load(Relaxed);
        let typed = if matches!(path, Path::Scalar) { 0 } else { n };
        let fields = if matches!(path, Path::Compact) { n } else { 0 };
        let mut worker = Self {
            path,
            batch: Batch {
                amounts: vec![T::Amount::default(); typed],
                rates: vec![T::Rate::default(); typed],
                cents: vec![T::default(); typed],
            },
            amounts: vec![""; fields],
            rates: vec![""; fields],
            out: Output {
                bytes: vec![0xff; n * 24],
                offsets: vec![usize::MAX; n + 1],
                totals: Totals::default(),
            },
            bytes: 0,
        };
        worker.bytes = counter::LIVE.load(Relaxed) - before;
        worker
    }

    fn run(&mut self, input: &Input) {
        match self.path {
            Path::Scalar => self.out.scalar::<T>(input),
            Path::Runs => self.batch.runs(input, &mut self.out),
            Path::Compact => {
                let mut count = 0;
                for (i, &valid) in input.valid.iter().enumerate() {
                    if valid {
                        self.amounts[count] = input.amounts[i];
                        self.rates[count] = input.rates[i];
                        count += 1;
                    }
                }
                let (_, cents) = self.batch.convert(
                    &self.amounts[..count],
                    &self.rates[..count],
                    &mut self.out.bytes,
                    &mut self.out.offsets[..=count],
                );
                self.out.totals = Totals { count, cents };
                // Scatter end offsets in reverse so no unread offset is lost.
                // A null row repeats its predecessor's end.
                let mut src = count;
                for (i, &valid) in input.valid.iter().enumerate().rev() {
                    self.out.offsets[i + 1] = self.out.offsets[src];
                    src -= usize::from(valid);
                }
            }
        }
    }

    fn trial(&mut self, input: &Input, want: &Reference, repeat: usize) -> f64 {
        let live = counter::LIVE.load(Relaxed);
        counter::PEAK.store(live, Relaxed);
        let before = counter::calls();
        let start = Instant::now();
        for _ in 0..repeat {
            self.run(black_box(input));
            black_box(&self.out);
        }
        let elapsed = start.elapsed();
        assert_eq!(counter::calls() - before, 0);
        assert_eq!(counter::PEAK.load(Relaxed), live);
        assert_eq!(counter::LIVE.load(Relaxed), live);
        self.out.check(want);
        elapsed.as_secs_f64() * 1e9 / (repeat * input.valid.len()).max(1) as f64
    }
}

fn compare<T: Cents>(n: usize, mask: Mask, original: bool, timing: bool) {
    let (input, want) = generate(n, mask, original);
    let mut workers =
        [Path::Scalar, Path::Runs, Path::Compact].map(|path| Worker::<T>::new(path, n));
    for w in &mut workers {
        w.trial(&input, &want, 1);
    }
    if !timing {
        return;
    }
    let repeat = 32768usize.div_ceil(n);
    for trial in 0..3 {
        for i in 0..3 {
            let w = &mut workers[(i + trial) % 3];
            let time = w.trial(&input, &want, repeat);
            println!(
                "{},{n},{mask:?},{},{trial},{:?},{repeat},{},{time:.3}",
                size_of::<T>() * 8,
                want.totals.count,
                w.path,
                w.bytes
            );
        }
    }
}

fn width<T: Cents>(timing: bool) {
    for n in [0, 1, 7, 8, 9, 127, 128, 129] {
        for mask in [Mask::Dense, Mask::Scattered, Mask::Clustered, Mask::Empty] {
            compare::<T>(n, mask, false, false);
        }
    }
    for n in [257, 65549] {
        for mask in [Mask::Dense, Mask::Scattered, Mask::Clustered] {
            compare::<T>(n, mask, false, timing);
        }
    }
}

fn main() {
    let timing = !std::env::args().any(|arg| arg == "--check");
    compare::<Fixed64<2>>(256, Mask::Dense, true, false);
    compare::<Fixed128<2>>(256, Mask::Dense, true, false);
    if timing {
        println!("bits,rows,mask,valid,trial,path,repeats,bytes,ns_per_row");
    }
    width::<Fixed32<2>>(timing);
    width::<Fixed64<2>>(timing);
    width::<Fixed128<2>>(timing);
}
