//! Compare arithmetic on identical dyadic operands after an MPFR check.
#![forbid(unsafe_code)]

use std::{cmp::Ordering, hint::black_box, time::Instant};

use binary_float_lab::{Binary, Context, MAX_EXPONENT, Round, Rounded};
use num_bigint::BigInt;
use num_traits::One;
use rug::{Float, Integer, float::Round as M, integer::Order};

fn sample<R>(batch: u32, operation: impl Fn() -> R) -> u128 {
    let start = Instant::now();
    let mut count = 0u128;
    loop {
        for _ in 0..batch {
            black_box(operation());
        }
        count += u128::from(batch);
        let elapsed = start.elapsed();
        if elapsed.as_millis() >= 10 {
            return elapsed.as_nanos() / count;
        }
    }
}

fn exact(bits: u32, x: &Binary) -> Float {
    let n = Integer::from_digits(&x.limbs().collect::<Vec<_>>(), Order::Lsf);
    let n = if x.negative() { -n } else { n };
    let (out, relation) = Float::with_val_round(bits, n, M::Nearest);
    assert_eq!(relation, Ordering::Equal);
    out << x.exponent()
}

fn measure(op: &str, bits: u32, lab: impl Fn() -> Rounded, mpfr: impl Fn() -> (Float, Ordering)) {
    let out = lab();
    assert_eq!((exact(bits, &out.value), out.relation), mpfr());
    let batch = (65536 / bits).clamp(8, 512);
    let mut pairs = [[0; 2]; 7];
    for (i, pair) in pairs.iter_mut().enumerate() {
        for backend in [i % 2, 1 - i % 2] {
            pair[backend] = if backend == 0 {
                sample(batch, &lab)
            } else {
                sample(batch, &mpfr)
            };
        }
    }
    let [a, b] = [0, 1].map(|i| {
        let mut times = pairs.map(|pair| pair[i]);
        times.sort_unstable();
        times[3]
    });
    println!("{op},{bits},{batch},{a},{b}");
}

fn main() {
    println!("operation,bits,batch,lab_ns,mpfr_ns");
    for bits in [24, 53, 64, 128, 256, 1024, 4096, 8192] {
        let cx = Context::new(bits, Round::NearestEven).unwrap();
        let input = |n: BigInt, e: i32| {
            let v = cx.from_parts(&n, e).unwrap();
            assert_eq!(v.relation, Ordering::Equal);
            let f = exact(bits, &v.value);
            (v.value, f)
        };
        let shift = bits as i32 - 1;
        let m: BigInt = (BigInt::one() << (bits - 1)) + 1;
        let (x, a) = input(m.clone(), -shift);
        let (y, b) = input((BigInt::from(3) << (bits - 2)) + 1, -shift);
        let (z, c) = input((-1).into(), 0);
        let (small, l) = input(m, -MAX_EXPONENT - shift);
        let (large, h) = input(1.into(), MAX_EXPONENT);
        measure(
            "sqrt",
            bits,
            || cx.sqrt(black_box(&x)).unwrap(),
            || Float::with_val_round(bits, black_box(&a).sqrt_ref(), M::Nearest),
        );
        for (op, u, v, d, e) in [
            ("hypot", &x, &y, &a, &b),
            ("hypot_gap", &large, &small, &h, &l),
        ] {
            measure(
                op,
                bits,
                || cx.hypot(black_box(u), black_box(v)).unwrap(),
                || Float::with_val_round(bits, black_box(d).hypot_ref(black_box(e)), M::Nearest),
            );
        }
        for (op, u, v, w, d, e, f) in [
            ("mul_add", &x, &y, &z, &a, &b, &c),
            ("mul_add_gap", &small, &small, &large, &l, &l, &h),
        ] {
            measure(
                op,
                bits,
                || {
                    cx.mul_add(black_box(u), black_box(v), black_box(w))
                        .unwrap()
                },
                || {
                    Float::with_val_round(
                        bits,
                        black_box(d).mul_add_ref(black_box(e), black_box(f)),
                        M::Nearest,
                    )
                },
            );
        }
    }
}
