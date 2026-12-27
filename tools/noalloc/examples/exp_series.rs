//! Compare exact sequential and balanced partial sums of exp(1) with
//! the same final divisions and rigorous tail bound. Single-threaded only.
#[path = "../src/counter.rs"]
mod counter;

use std::{hint::black_box, sync::atomic::Ordering::Relaxed, time::Instant};

use numkit::{Context, Decimal, Factors, Rounding, Status};

/// Find n such that 1/n! ≤ 10^(-places). For n ≥ 1, the discarded
/// tail is strictly below (1/n!) Σ_{i≥1}(n+1)^(-i) = 1/(n n!).
fn cutoff(places: usize) -> u64 {
    let mut exact = Context::UNLIMITED;
    let mut factorial = Decimal::ONE;
    let mut n = 1;
    while factorial.precision() <= places {
        n += 1;
        factorial = exact.mul(&factorial, &Decimal::from(n));
    }
    assert_eq!(exact.status(), Status::EMPTY);
    n
}

/// For S_k = 1 + 1/1! + ... + 1/k!, k! S_k = k ((k-1)! S_{k-1}) + 1.
fn sequential(n: u64, cx: &mut Context) -> Decimal {
    let mut exact = Context::UNLIMITED;
    let mut sum = Decimal::ONE;
    let mut factorial = Decimal::ONE;
    for k in 1..=n {
        let k = Decimal::from(k);
        sum = exact.fma(&sum, &k, &Decimal::ONE);
        factorial = exact.mul(&factorial, &k);
    }
    assert_eq!(exact.status(), Status::EMPTY);
    cx.div(&sum, &factorial)
}

/// q₀ = q₁ = 1 gives both constant terms.
fn balanced(n: u64, cx: &mut Context) -> Decimal {
    cx.binary_split(0..n + 1, |k| Factors {
        a: Decimal::ONE,
        b: Decimal::ONE,
        p: Decimal::ONE,
        q: Decimal::from(k.max(1)),
    })
}

type Sum = fn(u64, &mut Context) -> Decimal;

/// Include two evaluations for directed division and add the tail upward.
fn bounds(sum: Sum, n: u64, work: Context, tail: &Decimal) -> [Decimal; 2] {
    let mut down = work.with_rounding(Rounding::Floor);
    let mut up = work.with_rounding(Rounding::Ceiling);
    let lower = sum(n, &mut down);
    let partial = sum(n, &mut up);
    [lower, up.add(&partial, tail)]
}

fn main() {
    println!("precision,n,path,width,calls,peak_bytes,min_ns,median_ns,max_ns");
    for p in [16, 64, 256, 1024, 4096, 16384] {
        let places = p + 10;
        let n = cutoff(places);
        let work = Context::new(places).unwrap();
        let tail = Decimal::new(1, i32::try_from(places).unwrap());
        let mut target = Context::new(p).unwrap();
        let reference = bounds(sequential, n, work, &tail);
        assert_eq!(reference, bounds(balanced, n, work, &tail));
        let [lo, hi] = &reference;
        assert!(lo.is_finite() && hi.is_finite() && lo < hi);
        let rounded = target.round(lo);
        assert_eq!(rounded, target.round(hi));
        let width = hi - lo;
        if std::env::args().any(|s| s == "--values") {
            eprintln!("{p} {lo} {hi} {rounded}");
        }
        for (path, sum) in [
            ("sequential", sequential as Sum),
            ("balanced", balanced as Sum),
        ] {
            let count = if p <= 256 { 20 } else { 1 };
            let mut samples = [(0u128, 0usize, 0usize); 9];
            for sample in &mut samples {
                let calls = counter::calls();
                let live = counter::LIVE.load(Relaxed);
                counter::PEAK.store(live, Relaxed);
                let start = Instant::now();
                for _ in 0..count {
                    let _ = black_box(bounds(sum, black_box(n), work, &tail));
                }
                *sample = (
                    start.elapsed().as_nanos() / count as u128,
                    (counter::calls() - calls) / count,
                    counter::PEAK.load(Relaxed) - live,
                );
            }
            samples.sort_unstable();
            let (median, calls, peak) = samples[4];
            println!(
                "{p},{n},{path},{width},{calls},{peak},{},{median},{}",
                samples[0].0, samples[8].0
            );
        }
    }
}

#[test]
fn finite_prefix_and_tail() {
    // 1 + 1 + 1/2 + 1/6 + 1/24 = 65/24.
    let work = Context::new(8).unwrap();
    assert_eq!(cutoff(1), 4);
    for sum in [sequential as Sum, balanced as Sum] {
        assert_eq!(sum(4, &mut { work }), Decimal::new(27083333, 7));
        let [lo, hi] = bounds(sum, 4, work, &Decimal::new(1, 1));
        assert_eq!(lo, Decimal::new(27083333, 7));
        assert_eq!(hi, Decimal::new(28083334, 7));
    }
}
