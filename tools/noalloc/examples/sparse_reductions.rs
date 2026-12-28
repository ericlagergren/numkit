//! Measure a complete sparse reduction from empty state to final rounding.
//! Build the inputs first. Check prices with integer arithmetic. The other
//! profiles cancel groups of terms, leaving a single known value of 1.005.
#[path = "../src/counter.rs"]
mod counter;

use std::{fmt::Debug, hint::black_box, sync::atomic::Ordering::Relaxed, time::Instant};

use numkit::{Bid256, Rounding, Scaled128, Scaled256, SparseDot, SparseSum, Status};

type Rows<T> = [(T, T)];
type Run<T> = fn(&Rows<T>, bool) -> (T, Status);
const NEAREST: Rounding = Rounding::HalfEven;
const SHARD: usize = 64;

fn measure<T: Copy + Debug + PartialEq>(
    name: &str,
    rows: &Rows<T>,
    operation: &str,
    run: Run<T>,
    expected: (T, Status),
    same: fn(T, T) -> bool,
) {
    for merge in [false, true] {
        if merge && rows.len() <= SHARD {
            continue;
        }
        let storage = size_of_val(rows);
        let state = size_of::<SparseSum<T>>();
        assert_eq!(state, size_of::<SparseDot<T>>());
        let op = black_box(run);
        let heap = counter::LIVE.load(Relaxed);
        let start = counter::calls();
        counter::PEAK.store(heap, Relaxed);
        let (x, flags) = op(black_box(rows), merge);
        let calls = counter::calls() - start;
        let peak = counter::PEAK.load(Relaxed) - heap;
        assert_eq!((calls, peak), (0, 0));
        assert_eq!((x, flags), expected);
        assert!(same(x, expected.0));
        let iters = 8192usize.div_ceil(rows.len());
        let mut times = [0u128; 9];
        for t in &mut times {
            let start = Instant::now();
            for _ in 0..iters {
                black_box(op(black_box(rows), merge));
            }
            *t = start.elapsed().as_nanos();
        }
        times.sort_unstable();
        let ns = |i: usize| times[i] as f64 / (iters * rows.len()) as f64;
        println!(
            "{name},{operation},{merge},{},{storage},{state},{calls},{peak},{:.3},{:.3},{:.3}",
            rows.len(),
            ns(2),
            ns(4),
            ns(6)
        );
    }
}

// Each update and merge is checked. The two operation bodies have the
// same state lifetime and merge schedule, including the last short shard.
macro_rules! run {
    ($name:expr, $rows:expr, $t:ty, $expected:expr, $same:expr, $finish:ident) => {{
        let rows = &$rows;
        let sum: Run<$t> = |input, merge| {
            let mut total = SparseSum::<$t>::new();
            if merge {
                for chunk in input.chunks(SHARD) {
                    let mut part = SparseSum::<$t>::new();
                    for &(x, _) in chunk {
                        part.push(x).unwrap();
                    }
                    total.merge(&part).unwrap();
                }
            } else {
                for &(x, _) in input {
                    total.push(x).unwrap();
                }
            }
            $finish!(total)
        };
        let dot: Run<$t> = |input, merge| {
            let mut total = SparseDot::<$t>::new();
            if merge {
                for chunk in input.chunks(SHARD) {
                    let mut part = SparseDot::<$t>::new();
                    for &(x, y) in chunk {
                        part.add_product(x, y).unwrap();
                    }
                    total.merge(&part).unwrap();
                }
            } else {
                for &(x, y) in input {
                    total.add_product(x, y).unwrap();
                }
            }
            $finish!(total)
        };
        let [s, d] = $expected;
        measure($name, rows, "sum", sum, s, $same);
        measure($name, rows, "dot", dot, d, $same);
    }};
}

macro_rules! cents {
    ($total:ident) => {
        $total.finish_to(2, NEAREST).unwrap()
    };
}
macro_rules! ieee {
    ($total:ident) => {
        $total.finish_round(NEAREST)
    };
}

fn inputs<T: Copy>(
    n: usize,
    mut make: impl FnMut(i128, usize) -> (T, T, T),
    tail: (T, T),
) -> Vec<(T, T)> {
    let mut state = 17u64;
    let mut rows = vec![tail; n];
    for i in 0..n / 2 {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        let (x, minus_x, y) = make(i128::from(state % 999_999_999 + 1), i);
        rows[i] = (x, y);
        rows[i + n / 2] = (minus_x, y);
    }
    rows
}

// Exact scale-4 sum and scale-6 dot product. The largest absolute raw
// product after alignment is < 10^19, so fewer than 10^4 fit in i128.
fn prices(rows: &[(Scaled128, Scaled128)]) -> [(Scaled128, Status); 2] {
    let mut sum = 0;
    let mut dot = 0;
    for &(x, y) in rows {
        let raw = x.raw() * 10i128.pow((4 - x.scale()) as u32);
        sum += raw;
        dot += raw * y.raw();
    }
    let round = |x: i128, divisor: i128| {
        let q = x.div_euclid(divisor);
        let r = x.rem_euclid(divisor);
        let up = 2 * r > divisor || (2 * r == divisor && q % 2 != 0);
        let flags = if r != 0 {
            Status::ROUNDED | Status::INEXACT
        } else if x != 0 {
            Status::ROUNDED
        } else {
            Status::EMPTY
        };
        (Scaled128::new(q + i128::from(up), 2), flags)
    };
    [round(sum, 100), round(dot, 10_000)]
}

fn main() {
    println!(
        "profile,operation,merge,rows,input_bytes,state_bytes,allocations,peak_extra_bytes,q1_ns_row,median_ns_row,q3_ns_row"
    );
    let flags = Status::INEXACT | Status::ROUNDED;
    for n in [9, 1025, 8193] {
        for label in ["near", "gaps", "boundary", "wide"] {
            let a = Scaled128::new;
            let mut rows = inputs(
                n,
                |m, i| {
                    let (x, s, y, t) = match label {
                        "near" => (m, (i % 5) as i32, 1 + m % 1_000_000, 2),
                        "gaps" => {
                            let s = [i32::MIN, -3500, -1, 3500, i32::MAX][i % 5];
                            (m, s, 1 + m % 1_000_000, s)
                        }
                        "boundary" => (10i128.pow(19) - 1 + (i % 3) as i128, 1, 1, 0),
                        _ => (i128::MAX - m, 4, i128::MAX - 2 * m, 2),
                    };
                    (a(x, s), a(-x, s), a(y, t))
                },
                (a(1005, 3), a(1, 0)),
            );
            let expected = if label == "near" {
                // Retain some credits. Other rows are charges and need
                // not cancel. Use a common two-place multiplier scale.
                for (i, (x, _)) in rows.iter_mut().enumerate() {
                    if x.raw() < 0 && i % 3 != 0 {
                        *x = x.checked_neg().unwrap();
                    }
                }
                rows[n - 1].1 = a(100, 2);
                prices(&rows)
            } else {
                [(a(100, 2), flags); 2]
            };
            run!(
                label,
                rows,
                Scaled128,
                expected,
                |x, y| x.raw() == y.raw() && x.scale() == y.scale(),
                cents
            );
        }
        let b = Scaled256::from_i128;
        let rows = inputs(
            n,
            |m, i| {
                let x = Scaled256::new([m as u64, 13, 17, u64::MAX >> 1], (i % 5) as i32);
                (x, x.checked_neg().unwrap(), x)
            },
            (b(1005, 3), b(1, 0)),
        );
        run!(
            "wide256",
            rows,
            Scaled256,
            [(b(100, 2), flags); 2],
            |x, y| x.raw() == y.raw() && x.scale() == y.scale(),
            cents
        );

        let tie = Bid256::parse_quantum("1.005").unwrap();
        let rows = inputs(
            n,
            |m, i| {
                let e = 1000 * (i % 8);
                let x = Bid256::parse_quantum(&format!("{m}e{e}")).unwrap();
                (x, -x, x)
            },
            (tie, Bid256::ONE),
        );
        run!(
            "bid256",
            rows,
            Bid256,
            [(tie, Status::EMPTY); 2],
            |x, y| x.to_bits() == y.to_bits(),
            ieee
        );
    }
}
