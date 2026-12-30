//! Compare fresh and retained destinations on repeated groups of fractions.
//! Construction, exact integer references and output stay outside timing.
#[path = "../src/counter.rs"]
mod counter;

use std::{hint::black_box, sync::atomic::Ordering::Relaxed, time::Instant};

use numkit::{BigInt, BigUint, Rational, RationalDot, RationalSum};

const ROWS: usize = 33;

struct Group {
    terms: Vec<Rational>,
    left: Vec<Rational>,
    right: Vec<Rational>,
    sum: Rational,
    dot: Rational,
    split: bool,
}

fn inputs(bits: usize, profile: &str) -> Group {
    let d = BigUint::from(1u8) << (bits - 1);
    let mut terms = Vec::with_capacity(ROWS);
    let mut left = Vec::with_capacity(ROWS);
    let mut right = Vec::with_capacity(ROWS);
    let mut total = BigInt::from(0);
    let split = profile == "cancel";
    for i in 0..ROWS {
        let j = i % (ROWS / 2);
        let mut raw = BigInt::from(&d + (2 * j as u32 + 1));
        if split && i >= ROWS / 2 {
            raw = -raw;
        }
        let x = Rational::from_ratio(raw.clone(), d.clone()).unwrap();
        let active = match profile {
            "select" => i == ROWS / 2,
            "sparse" => i % 8 == 7,
            "cancel" => i != ROWS - 1,
            _ => true,
        };
        if active {
            total += raw;
            terms.push(x.clone());
            left.push(x);
            right.push(Rational::from_integer(if profile == "dense" {
                3
            } else {
                1
            }));
        } else {
            terms.push(Rational::ZERO);
            let (a, b) = if i % 2 == 0 {
                (x, Rational::ZERO)
            } else {
                (Rational::ZERO, x)
            };
            left.push(a);
            right.push(b);
        }
    }
    let sum = Rational::from_ratio(total.clone(), d.clone()).unwrap();
    if profile == "dense" {
        total *= 3;
    }
    let dot = Rational::from_ratio(total, d).unwrap();
    Group {
        terms,
        left,
        right,
        sum,
        dot,
        split,
    }
}

fn sum(dst: &mut RationalSum, group: &Group) {
    dst.clear();
    let end = if group.split { ROWS / 2 } else { ROWS };
    for x in &group.terms[..end] {
        dst.push(x).unwrap();
    }
    if group.split {
        let mut tail = RationalSum::default();
        for x in &group.terms[end..] {
            tail.push(x).unwrap();
        }
        dst.merge(&tail).unwrap();
    }
}

fn dot(dst: &mut RationalDot, group: &Group) {
    dst.clear();
    let end = if group.split { ROWS / 2 } else { ROWS };
    dst.add_products(&group.left[..end], &group.right[..end])
        .unwrap();
    if group.split {
        let mut tail = RationalDot::default();
        tail.add_products(&group.left[end..], &group.right[end..])
            .unwrap();
        dst.merge(&tail).unwrap();
    }
}

// One limit check on the full batch, even for the cancellation profile.
struct Capped(RationalDot);

impl Default for Capped {
    fn default() -> Self {
        Self(RationalDot::with_max_bits(8192).unwrap())
    }
}

fn live() -> usize {
    counter::LIVE.load(Relaxed)
}

fn measure<T: Default>(
    bits: usize,
    profile: &str,
    operation: &str,
    data: &Group,
    apply: fn(&mut T, &Group),
    read: fn(&T) -> &Rational,
    expected: &Rational,
) {
    let apply = black_box(apply);
    let iters = match (profile, bits) {
        ("select", _) | (_, 48) => 128,
        ("sparse", _) | (_, 320) => 16,
        _ => 8,
    };
    for reuse in [false, true] {
        let empty = live();
        {
            let mut state = T::default();
            let mut run = |check| {
                let mut fresh;
                let dst = if reuse {
                    &mut state
                } else {
                    fresh = T::default();
                    &mut fresh
                };
                apply(dst, black_box(data));
                let actual = black_box(read(dst));
                if check {
                    assert_eq!(actual, expected);
                }
            };
            run(true);
            let retained = live() - empty;
            let before = counter::calls();
            counter::PEAK.store(live(), Relaxed);
            run(true);
            let peak = counter::PEAK.load(Relaxed) - empty;
            let calls = counter::calls() - before;
            let mut samples = [0u128; 9];
            for t in &mut samples {
                let start = Instant::now();
                for _ in 0..iters {
                    run(false);
                }
                *t = start.elapsed().as_nanos();
            }
            samples.sort_unstable();
            let ns = |i: usize| samples[i] as f64 / iters as f64;
            println!(
                "{profile},{bits},{operation},{reuse},{calls},{retained},{peak},{:.2},{:.2},{:.2}",
                ns(2),
                ns(4),
                ns(6)
            );
        }
        assert_eq!(live(), empty);
    }
}

fn main() {
    println!("profile,bits,operation,reuse,calls,retained_bytes,peak_bytes,q1_ns,median_ns,q3_ns");
    for bits in [48, 320, 1000, 2000, 4096] {
        for profile in ["dense", "unit", "sparse", "select", "cancel"] {
            let data = inputs(bits, profile);
            if profile != "unit" {
                measure(
                    bits,
                    profile,
                    "sum",
                    &data,
                    sum,
                    RationalSum::value,
                    &data.sum,
                );
            }
            measure(
                bits,
                profile,
                "dot",
                &data,
                dot,
                RationalDot::value,
                &data.dot,
            );
            measure(
                bits,
                profile,
                "capped",
                &data,
                |dst: &mut Capped, g| {
                    dst.0.clear();
                    dst.0.add_products(&g.left, &g.right).unwrap();
                },
                |dst| dst.0.value(),
                &data.dot,
            );
        }
    }
}
