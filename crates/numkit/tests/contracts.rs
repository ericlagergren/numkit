//! Independent small-domain checks spanning public API families.
use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64, Complex, ConversionError, Dpd32, Dpd64, Dpd96,
    Dpd128, Dpd256, Dual, ExactVariance, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, Numeric,
    Population, Rounding, Scaled96, Scaled128, Scaled256, Status, batch::BatchError,
};

type Test = Result<(), ConversionError>;

/// Truncate a signed integer ratio, then apply the rule to the remainder.
fn rounded(n: i64, d: i64, mode: Rounding) -> i64 {
    let (q, r) = (n / d, (n % d).abs());
    let inc = match mode {
        Rounding::HalfEven => 2 * r > d || (2 * r == d && q % 2 != 0),
        Rounding::HalfUp => 2 * r >= d,
        Rounding::HalfCeiling => 2 * r > d || (2 * r == d && n > 0),
        Rounding::HalfFloor => 2 * r > d || (2 * r == d && n < 0),
        Rounding::HalfDown => 2 * r > d,
        Rounding::Ceiling => n > 0,
        Rounding::Floor => n < 0,
        Rounding::Down => false,
        Rounding::Up => true,
        Rounding::ZeroFiveUp => q % 5 == 0,
    };
    q + if inc && r != 0 { n.signum() } else { 0 }
}

const MODES: [Rounding; 10] = [
    Rounding::HalfEven,
    Rounding::HalfDown,
    Rounding::HalfCeiling,
    Rounding::HalfFloor,
    Rounding::HalfUp,
    Rounding::Floor,
    Rounding::Ceiling,
    Rounding::Up,
    Rounding::Down,
    Rounding::ZeroFiveUp,
];

#[test]
fn signed_division_grid() -> Test {
    // ±1 around half, even and odd ties, 05up, and exact quotients.
    for n in -125..=125 {
        for mode in MODES {
            let want = rounded(n, 10, mode).to_string();
            let text = n.to_string();
            macro_rules! fixed {
                ($($t:ty),*) => {$({
                    let a = <$t>::parse_exact(&text)?;
                    let b = <$t>::parse_exact("10")?;
                    assert_eq!(a.checked_div(b, mode)?.to_string(), want,
                               "{} {n} {mode:?}", stringify!($t));
                    assert_eq!(a.checked_div(<$t>::ZERO, mode),
                               Err(ConversionError::DivisionByZero));
                })*};
            }
            fixed!(Fixed32<0>, Fixed64<0>, Fixed96<0>, Fixed128<0>, Fixed256<0>,
                   Numeric<3, 0>, Numeric<76, 0>);
            macro_rules! runtime {
                ($($t:ty),*) => {$({
                    let a = <$t>::parse_exact(&text)?;
                    let b = <$t>::parse_exact("10")?;
                    for scale in [-1, 0, 1] {
                        let z = a.checked_div_to(b, scale, mode)?;
                        let expected = rounded(n, 10i64.pow((1 - scale) as u32), mode);
                        assert_eq!(z.scale(), scale);
                        assert_eq!(z, <$t>::parse_exact(&format!("{expected}e{}", -scale))?);
                    }
                })*};
            }
            runtime!(Compact64, Scaled96, Scaled128, Scaled256);
        }
    }
    Ok(())
}

#[test]
fn mixed_encoding_halfway() -> Test {
    macro_rules! check {
        ($left:ty,$right:ty) => {{
            type L = $left;
            type R = $right;
            let p = L::DIGITS;
            for mode in MODES {
                for sign in [-1, 1] {
                    for t in [49, 50, 51] {
                        let x = L::parse_exact(&sign.to_string())?;
                        let y = R::parse_exact(&format!("{}e-{}", sign * t, p + 1))?;
                        let increment = rounded(sign * t, 100, mode) != 0;
                        let last = if increment { 1 } else { 0 };
                        let expected = format!(
                            "{}1.{}{last}",
                            if sign < 0 { "-" } else { "" },
                            "0".repeat(p - 2)
                        );
                        let (z, flags) = x.add_round(y, mode);
                        assert_eq!(z.to_string(), expected, "{} {t} {mode:?}", stringify!(L));
                        assert_eq!(flags, Status::INEXACT | Status::ROUNDED);
                    }
                }
            }
        }};
    }
    macro_rules! both {
        ($b:ty,$d:ty) => {
            check!($b, $d);
            check!($d, $b);
        };
    }
    both!(Bid32, Dpd32);
    both!(Bid64, Dpd64);
    both!(Bid96, Dpd96);
    both!(Bid128, Dpd128);
    both!(Bid256, Dpd256);
    Ok(())
}

#[test]
fn first_bad_field_preserves_suffix() {
    type C = Fixed64<2>;
    for size in [1, 7, 8, 9, 31, 32, 33, 65] {
        for bad in 0..size {
            for malformed in ["2e+", "１.23", "1.2.3", "--0"] {
                let mut fields = vec!["-1.23"; size];
                fields[bad] = malformed;
                let mut output: Vec<_> =
                    (0..size + 2).map(|i| C::from_raw(77 + i as i64)).collect();
                let result = C::batch_parse_exact(&fields, &mut output[1..=size]);
                assert_eq!(
                    result,
                    Err(BatchError::Row {
                        index: bad,
                        error: ConversionError::Invalid
                    })
                );
                for (i, x) in output.iter().enumerate() {
                    assert_eq!(
                        x.raw(),
                        if (1..=bad).contains(&i) {
                            -123
                        } else {
                            77 + i as i64
                        }
                    );
                }
            }
        }
    }
}

#[test]
fn centered_statistics_with_large_offsets() -> Test {
    type T = Fixed64<2>;
    let offset = 9_000_000_000_000_000_000;
    for residuals in [[-17, 3, 1, 9, 4], [-10, 0, 0, 0, 10], [1, 1, 1, 1, 1]] {
        let sum = residuals.iter().sum::<i64>();
        let numerator = 5 * residuals.iter().map(|n| n * n).sum::<i64>() - sum * sum;
        for split in 0..=5 {
            let mut left = ExactVariance::<T>::new();
            let mut right = ExactVariance::<T>::new();
            for (i, n) in residuals.iter().enumerate() {
                let target = if i < split { &mut left } else { &mut right };
                target.push(T::from_raw(offset + n))?;
            }
            left.merge(&right)?;
            for (population, d) in [(Population::Entire, 2500), (Population::Sample, 2000)] {
                for mode in MODES {
                    let (z, flags) = left.variance_round(population, mode)?;
                    assert_eq!(z.raw(), rounded(numerator, d, mode));
                    assert_eq!(
                        flags,
                        if numerator % d == 0 {
                            Status::EMPTY
                        } else {
                            Status::ROUNDED | Status::INEXACT
                        }
                    );
                }
            }
        }
    }
    Ok(())
}

#[test]
fn component_products() -> Test {
    for a in -5i32..=5 {
        for b in -5i32..=5 {
            let f = |i: i32| Bid64::try_from(i);
            let z = Complex::new(f(a)?, f(b)?) * Complex::new(f(3)?, f(-2)?);
            assert_eq!(z, Complex::new(f(3 * a + 2 * b)?, f(3 * b - 2 * a)?));
            let x = Dual::variable(f(a)?);
            let y = x * x * x + Dual::constant(f(b)?) * x;
            assert_eq!(y, Dual::new(f(a * a * a + b * a)?, f(3 * a * a + b)?));
        }
    }
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn reused_buffers_grow_and_shrink() -> Result<(), Box<dyn std::error::Error>> {
    use numkit::{Context, Decimal, DecimalBuffer};
    let mut dst = DecimalBuffer::default();
    let mut cx = Context::new(100_000)?;
    // (10^k-1)^2 = 10^(2k) - 2*10^k + 1. Force carries across storage transitions.
    for k in [1, 19, 38, 39, 40, 76, 77, 256, 1024, 4096, 8192, 39, 1] {
        let n = "9".repeat(k).parse::<Decimal>()?;
        let product = cx.mul_into(&mut dst, &n, &n);
        assert_eq!(
            product.to_string(),
            format!("{}8{}1", "9".repeat(k - 1), "0".repeat(k - 1))
        );
        assert_eq!(cx.clear_status(), Status::EMPTY);
    }
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn repeating_fractions_match_geometric_series() -> Test {
    use numkit::Rational;
    for digits in 1..=4 {
        let denominator = 10u128.pow(digits) - 1;
        for prefix in [0, 1, 23] {
            for tail in [0, 1, 5, 9, denominator - 1, denominator] {
                for sign in ["", "-"] {
                    let text = format!("{sign}{prefix}.({tail:0width$})", width = digits as usize);
                    let n = (prefix * denominator + tail) as i128;
                    let want = Rational::new(if sign.is_empty() { n } else { -n }, denominator)?;
                    assert_eq!(Rational::parse_decimal(&text)?, want, "{text}");
                }
            }
        }
    }
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn finite_geometric_sum_is_rounded_once() {
    use numkit::{Context, Decimal, Factors};
    for count in 0..=20 {
        let mut cx = Context::new(32).unwrap();
        let mut visited = Vec::new();
        let result = cx.binary_split(7..7 + count, |i| {
            visited.push(i);
            Factors {
                a: Decimal::ONE,
                b: Decimal::ONE,
                p: Decimal::ONE,
                q: Decimal::from(2),
            }
        });
        let numerator = 10i128.pow(count as u32) - 5i128.pow(count as u32);
        assert_eq!(result, Decimal::new(numerator, count as i32));
        assert_eq!(cx.status(), Status::EMPTY);
        assert_eq!(visited, (7..7 + count).collect::<Vec<_>>());
    }
}

#[test]
fn factored_cubics_and_derivatives() -> Test {
    use numkit::{Polynomial, RootStop};
    type T = Fixed64<0>;
    for a in -4..=4 {
        // (x-a)(x²+1) has exactly one real root and no other sign changes.
        let coefficients = [0, 1, -a, 1, -a].map(T::from_raw);
        let p = Polynomial::new(&coefficients);
        assert_eq!(p.coefficients(), coefficients);
        assert_eq!(p.degree(), Some(3));
        for x in -10..=10 {
            let y = T::from_raw((x - a) * (x * x + 1));
            let dy = T::from_raw(x * x + 1 + 2 * x * (x - a));
            let arg = T::from_raw(x);
            assert_eq!(p.evaluate(&arg)?, y);
            assert_eq!(p.evaluate_with_derivative(&arg)?, (y, dy));
            for mode in MODES {
                assert_eq!(p.evaluate_round(&arg, mode)?, y);
                assert_eq!(p.evaluate_with_derivative_round(&arg, mode)?, (y, dy));
            }
        }
        let r = p.root(T::from_raw(a - 2), T::from_raw(a + 2), 1)?;
        assert_eq!(r.stop, RootStop::Exact);
        assert_eq!((r.lower.raw(), r.upper.raw()), (a, a));
    }
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn products_and_division_across_decimal_limb_thresholds() -> Result<(), Box<dyn std::error::Error>>
{
    use numkit::{BigUint, Context, Decimal, DecimalBuffer, DecimalUint};
    // Exercise schoolbook, recursive, Toom and transform boundaries used by
    // either native architecture. num-bigint computes the expected product.
    let mut cx = Context::new(50_000)?;
    let mut buffer = DecimalBuffer::default();
    for threshold in [14usize, 32, 40, 48, 128, 160, 320, 384, 448, 512, 960] {
        for n in threshold - 1..=threshold + 1 {
            let words = vec![DecimalUint::RADIX - 1; n];
            let x = Decimal::from_decimal_limbs(false, &words, 0)?;
            let a = BigUint::from(10u8).pow(19 * n as u32) - 1u8;
            let square = cx.mul_into(&mut buffer, &x, &x);
            assert_eq!(square.to_string(), (&a * &a).to_string(), "square {n}");
            for m in [n, n / 3] {
                let mut other = vec![DecimalUint::RADIX - 1; m];
                other[0] -= 1;
                let y = Decimal::from_decimal_limbs(false, &other, 0)?;
                let b = BigUint::from(10u8).pow(19 * m as u32) - 2u8;
                let product = cx.mul_into(&mut buffer, &x, &y);
                assert_eq!(product.to_string(), (&a * &b).to_string(), "{n} × {m}");
                // Deliberately land one unit short of an exact multiple.
                let dividend = cx.sub(product, &Decimal::ONE);
                let (q, r) = cx.div_rem(&dividend, &y);
                assert_eq!(q.to_string(), (&a - 1u8).to_string());
                assert_eq!(r.to_string(), (&b - 1u8).to_string());
                assert_eq!(cx.clear_status(), Status::EMPTY);
            }
        }
    }
    Ok(())
}

#[test]
fn batch_rounds_signed_ties_in_every_lane() {
    // Multiple full blocks and a scalar tail. Rotate both even and odd
    // halfway cases through every position. 05up forces the fallback.
    for mode in MODES {
        for shift in 0..20 {
            let amounts: [Fixed64<1>; 65] =
                std::array::from_fn(|i| Fixed64::from_raw(100 + (i + shift) as i64 % 20));
            let factors: [Fixed64<0>; 65] =
                std::array::from_fn(|i| Fixed64::from_raw(if i % 2 == 0 { -1 } else { 1 }));
            let signed = std::array::from_fn::<_, 65, _>(|i| {
                Fixed64::<1>::from_raw(amounts[i].raw() * factors[i].raw())
            });
            let expected = signed.map(|x| Fixed64::<0>::from_raw(rounded(x.raw(), 10, mode)));
            let mut scaled = [Fixed64::MAX; 65];
            let mut product = [Fixed64::MIN; 65];
            Fixed64::batch_rescale(&signed, &mut scaled, mode).unwrap();
            Fixed64::batch_mul_to(&amounts, &factors, &mut product, mode).unwrap();
            assert_eq!(scaled, expected, "rescale {shift} {mode:?}");
            assert_eq!(product, expected, "multiply {shift} {mode:?}");
        }
    }
}
