//! Exact dense products including denominator clearing and reduction.
//! Run with --check to verify all routes without timing them.
extern crate alloc;

use core::hint::black_box;
use std::time::Instant;

use num_bigint::{BigInt, BigUint, Sign};
use num_integer::Integer;
use numkit::{ConversionError, Rational, RationalPolynomial as P};

#[path = "rational_polynomial/coefficients.rs"]
mod coefficients;
#[path = "../src/polynomial/rational/denominator.rs"]
mod denominator;
#[path = "../src/polynomial/rational/product/kronecker.rs"]
mod kronecker;
#[path = "rational_polynomial/limbs.rs"]
mod limbs;
#[path = "../src/coeff/ntt.rs"]
mod ntt;

#[derive(Clone, Copy, Debug)]
enum Method {
    Schoolbook,
    Operator,
    Cleared,
    Karatsuba,
    Packed,
    Transform,
}

const METHODS: [Method; 6] = [
    Method::Schoolbook,
    Method::Operator,
    Method::Cleared,
    Method::Karatsuba,
    Method::Packed,
    Method::Transform,
];

fn schoolbook(a: &[Rational], b: &[Rational]) -> P {
    let mut out = vec![Rational::ZERO; a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (slot, y) in out.iter_mut().skip(i).zip(b) {
            *slot += x * y;
        }
    }
    P::new(out)
}

fn clear(a: &[Rational]) -> (Vec<BigInt>, BigUint) {
    let d = denominator::common_denominator(a, u64::MAX);
    let values = denominator::clear_denominators(a, &d);
    (values, d)
}

fn measure((values, d): (Vec<BigInt>, BigUint)) -> kronecker::Cleared {
    let bits = values.iter().map(BigInt::bits).max().unwrap_or(0);
    (values, d, bits)
}

fn product(method: Method, a: &P, b: &P) -> Result<P, ConversionError> {
    if matches!(method, Method::Operator) {
        return Ok(a * b);
    }
    if a.is_zero() || b.is_zero() {
        return Ok(P::ZERO);
    }
    let (a, b) = (a.coefficients(), b.coefficients());
    if matches!(method, Method::Schoolbook) {
        return Ok(schoolbook(a, b));
    }
    let (a, b) = (clear(a), clear(b));
    if matches!(method, Method::Packed | Method::Transform) {
        let (a, b) = (measure(a), measure(b));
        let c = match method {
            Method::Packed => kronecker::multiply(a, b, |x, y| x * y),
            _ => kronecker::multiply(a, b, limbs::multiply),
        };
        return Ok(P::new(c.ok_or(ConversionError::Range)?));
    }
    let values = match method {
        Method::Karatsuba => coefficients::karatsuba(&a.0, &b.0),
        _ => coefficients::schoolbook(&a.0, &b.0),
    };
    let d = a.1 * b.1;
    let out = values
        .into_iter()
        .map(|c| Rational::from_ratio(c, d.clone()))
        .collect::<Result<Vec<_>, _>>()?;
    Ok(P::new(out))
}

fn verify(a: &P, b: &P) -> Result<(), ConversionError> {
    let reference = product(Method::Schoolbook, a, b)?;
    for m in METHODS.into_iter().skip(1) {
        assert_eq!(
            product(m, a, b)?,
            reference,
            "{m:?} on {} by {} terms",
            a.coefficients().len(),
            b.coefficients().len()
        );
    }
    Ok(())
}

// Deterministic signed numerators of the requested bit length before
// fraction reduction. The mixed denominators keep their LCM bounded.
fn input(n: usize, bits: usize, mixed: bool, mut state: u64) -> Result<P, ConversionError> {
    let mut out = Vec::with_capacity(n);
    let bytes = bits / 8;
    for i in 0..n {
        let mut x = Vec::with_capacity(bytes);
        for _ in 0..bytes {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            x.push((state >> 8) as u8);
        }
        x[0] |= 128;
        let sign = if state & 1 == 0 {
            Sign::Plus
        } else {
            Sign::Minus
        };
        let denominator = if mixed { [3u8, 5, 7, 11][i % 4] } else { 1 };
        out.push(Rational::from_ratio(
            BigInt::from_bytes_be(sign, &x),
            BigUint::from(denominator),
        )?);
    }
    Ok(P::new(out))
}

fn differential() -> Result<(), ConversionError> {
    for (n, m) in [
        (0, 0),
        (0, 8),
        (1, 1),
        (1, 37),
        (8, 9),
        (9, 9),
        (12, 13),
        (19, 13),
        (29, 58),
        (31, 33),
        (47, 49),
        (93, 93),
    ] {
        for bits in [8, 64, 320] {
            let a = input(n, bits, true, 11)?;
            let b = input(m, bits, false, 19)?;
            verify(&a, &b)?;
            verify(&b, &a)?;
        }
    }
    // Long zero runs stress borrow propagation. Every other product
    // coefficient cancels in the alternating convolution.
    for n in [9, 16, 31, 32, 65, 129] {
        let mut sparse = vec![Rational::ZERO; n];
        sparse[0] = -Rational::ONE;
        sparse[n - 1] = Rational::ONE;
        let ones = P::new(vec![Rational::ONE; n]);
        let alternating = P::new(
            (0..n)
                .map(|i| {
                    if i % 2 == 0 {
                        Rational::ONE
                    } else {
                        -Rational::ONE
                    }
                })
                .collect::<Vec<_>>(),
        );
        verify(&P::new(sparse), &alternating)?;
        verify(&ones, &alternating)?;
    }
    Ok(())
}

fn median_us<T>(
    mut op: impl FnMut() -> Result<T, ConversionError>,
) -> Result<f64, ConversionError> {
    let start = Instant::now();
    black_box(op()?);
    let ns = start.elapsed().as_nanos().max(1);
    let repeats = (500_000 / ns).clamp(1, 64) as u32;
    let mut samples = [0.0; 7];
    for time in &mut samples {
        let start = Instant::now();
        for _ in 0..repeats {
            black_box(op()?);
        }
        *time = start.elapsed().as_secs_f64() * 1e6 / f64::from(repeats);
    }
    samples.sort_by(f64::total_cmp);
    Ok(samples[3])
}

fn main() -> Result<(), ConversionError> {
    let check = cfg!(debug_assertions) || std::env::args().any(|s| s == "--check");
    differential()?;
    if !check {
        println!(
            "coefficients,terms,schoolbook_us,operator_us,bits,clear_us,integer_schoolbook_us,karatsuba_us,packed_biguint_us,packed_ntt_us"
        );
    }
    for mixed in [false, true] {
        let family = if mixed { "mixed" } else { "integer" };
        for bits in [8, 64, 320] {
            for n in [8, 16, 32, 64, 128, 256, 512] {
                let a = input(n, bits, mixed, 0x1546_98ab)?;
                let b = input(n, bits, mixed, 0x8755_1ecc)?;
                verify(&a, &b)?;
                if check {
                    continue;
                }
                let clear_us = median_us(|| {
                    Ok((
                        clear(black_box(a.coefficients())),
                        clear(black_box(b.coefficients())),
                    ))
                })?;
                let mut times = [0.0; METHODS.len()];
                for (time, m) in times.iter_mut().zip(METHODS) {
                    *time = median_us(|| product(m, black_box(&a), black_box(&b)))?;
                }
                let [school, operator, integer, karatsuba, packed, ntt] = times;
                println!(
                    "{family},{n},{school:.2},{operator:.2},{bits},{clear_us:.2},{integer:.2},{karatsuba:.2},{packed:.2},{ntt:.2}"
                );
            }
        }
    }
    if check {
        println!("All polynomial products matched the rational schoolbook reference.");
    }
    Ok(())
}
