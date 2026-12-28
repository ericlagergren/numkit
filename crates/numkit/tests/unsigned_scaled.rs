//! Runtime scales, representation invariants and direct settlement rounding.

use std::hash::{DefaultHasher, Hash, Hasher};

use numkit::{
    Bid128,
    ConversionError::{self, DivisionByZero, Inexact, NonFinite, Range},
    DecimalConvert,
    Rounding::{self, *},
    Scaled128, UFixed64, UFixed128, UScaled128 as U,
};

type Test = Result<(), Box<dyn std::error::Error>>;
const MODES: [Rounding; 10] = [
    HalfEven,
    HalfCeiling,
    HalfFloor,
    HalfDown,
    HalfUp,
    Up,
    Down,
    Ceiling,
    Floor,
    ZeroFiveUp,
];

fn parts(x: U) -> (u128, i32) {
    (x.coefficient(), x.scale())
}

fn hash(x: U) -> u64 {
    let mut h = DefaultHasher::new();
    x.hash(&mut h);
    h.finish()
}

#[test]
fn identities_and_quanta() -> Test {
    assert_eq!(size_of::<U>(), 20);
    let wide = U::new(u128::MAX, 18);
    assert_eq!(wide.to_string(), "340282366920938463463.374607431768211455");
    for x in [
        wide,
        U::MAX,
        U::new(0, i32::MIN),
        U::new(1, i32::MAX),
        U::new(0, i32::MAX),
    ] {
        let text = x.to_string();
        assert!(text.len() < 60);
        assert_eq!(parts(U::parse_quantum(&text)?), parts(x));
    }
    for (a, b) in [
        (U::new(0, i32::MIN), U::new(0, i32::MAX)),
        (U::new(12000, 3), U::new(12, 0)),
        (U::new(10, i32::MIN), U::new(100, i32::MIN + 1)),
        (U::new(10_u128.pow(38), i32::MAX), U::new(1, i32::MAX - 38)),
    ] {
        assert_eq!(a, b);
        assert_eq!(hash(a), hash(b));
    }
    assert!(U::MAX > wide);
    assert!(U::new(1, i32::MAX) > U::ZERO);
    assert!(wide > U::new(u128::MAX - 1, 18));
    assert!(wide < U::new(u128::MAX / 10 + 1, 17));
    Ok(())
}

#[test]
fn sign_and_fixed_conversions() -> Test {
    const SOURCE: UFixed128<18> = UFixed128::MAX;
    const OUT: Result<U, ConversionError> = U::const_from_exact(SOURCE.const_operand());
    const BACK: Result<UFixed128<18>, ConversionError> =
        UFixed128::const_from_exact(U::new(u128::MAX, 18).const_operand());
    assert_eq!(parts(OUT?), (u128::MAX, 18));
    assert_eq!(BACK?, SOURCE);
    assert_eq!(UFixed128::<18>::try_from(U::from(SOURCE))?, SOURCE);
    assert_eq!(
        UFixed64::<2>::try_from(U::from(UFixed64::<2>::MAX))?,
        UFixed64::MAX
    );
    assert_eq!(UFixed64::<2>::try_from(U::new(1, 3)), Err(Inexact));
    assert_eq!(UFixed64::<2>::try_from(U::new(u128::MAX, 2)), Err(Range));
    assert_eq!(
        UFixed64::<2>::try_from_rounded(&U::new(125, 3), HalfEven)?.raw(),
        12
    );
    assert_eq!(
        U::try_from_exact(&Bid128::parse_exact("123.000")?)?.scale(),
        3
    );
    assert_eq!(U::try_from_exact(&Scaled128::MIN), Err(Range));
    assert_eq!(Scaled128::try_from_exact(&U::MAX), Err(Range));
    assert_eq!(U::try_from(-1), Err(Range));
    assert_eq!(u128::try_from(U::try_from(u128::MAX)?)?, u128::MAX);
    assert_eq!(U::parse_exact("NaN"), Err(NonFinite));
    assert_eq!(U::parse_quantum("-0.00"), Err(Inexact));
    assert_eq!(parts("-0.00".parse()?), (0, 2));
    for mode in MODES {
        assert_eq!(U::parse_round("-1e-9999999999", mode), Err(Range));
        assert_eq!(
            U::try_from_rounded(&Scaled128::new(-1, i32::MAX), mode),
            Err(Range)
        );
    }
    Ok(())
}

#[test]
fn exact_arithmetic_and_rescaling() -> Test {
    let a: U = "1.20".parse()?;
    let b: U = "0.050".parse()?;
    assert_eq!(parts(a.checked_add(b)?), (1250, 3));
    assert_eq!(parts(a.checked_sub(b)?), (1150, 3));
    assert_eq!(parts(a.checked_sub(a)?), (0, 2));
    assert_eq!(b.checked_sub(a), Err(Range));
    assert_eq!(parts(a.checked_mul_exact(b)?), (6000, 5));
    assert_eq!(parts(a.checked_div_exact(b)?), (24, 0));
    assert_eq!(parts(a.checked_div_exact(U::new(3, 0))?), (40, 2));
    assert_eq!(U::new(1, 0).checked_div_exact(U::new(3, 0)), Err(Inexact));
    assert_eq!(
        parts(U::new(1, 0).checked_div(U::new(3, 0), HalfEven)?),
        (10_u128.pow(38) / 3 * 10 + 3, 39)
    );
    assert_eq!(parts(a.checked_rem(U::new(7, 1))?), (50, 2));
    assert_eq!(a.checked_rem(U::ZERO), Err(DivisionByZero));
    assert_eq!(a.checked_div(U::ZERO, Down), Err(DivisionByZero));
    assert_eq!(a.checked_mul_div_to(b, U::ZERO, 0, Up), Err(DivisionByZero));
    assert_eq!(parts(a.rescale_exact(1)?), (12, 1));
    assert_eq!(a.rescale_exact(0), Err(Inexact));
    // Exact carry is recoverable by removing a trailing zero.
    let max = U::new(u128::MAX, 0);
    assert_eq!(
        parts(max.checked_add(U::new(5, 0))?),
        (u128::MAX / 10 + 1, -1)
    );
    assert_eq!(max.checked_add(U::new(1, 0)), Err(Inexact));
    assert_eq!(max.checked_mul_to(U::new(10, 0), 0, Down), Err(Range));
    assert_eq!(
        parts(max.checked_mul_exact(U::new(10, 0))?),
        (u128::MAX, -1)
    );
    Ok(())
}

#[test]
fn extreme_scale_gaps() -> Test {
    let tiny = U::new(1, i32::MAX);
    let huge = U::new(1, i32::MIN);
    let one = U::new(1, 0);
    assert_eq!(parts(tiny.rescale(i32::MIN, Up)?), (1, i32::MIN));
    assert_eq!(huge.rescale(i32::MAX, Down), Err(Range));
    assert_eq!(huge.checked_add(tiny), Err(Inexact));
    assert_eq!(tiny.checked_sub(huge), Err(Range));
    assert_eq!(parts(huge.checked_rem(U::new(3, i32::MAX))?), (1, i32::MAX));
    assert_eq!(parts(tiny.checked_rem(huge)?), (1, i32::MAX));
    assert_eq!(parts(tiny.checked_div(huge, Ceiling)?), (1, i32::MAX));
    assert_eq!(parts(tiny.checked_div(huge, HalfEven)?), (0, i32::MAX));
    assert_eq!(huge.checked_div(tiny, Down), Err(Range));
    assert_eq!(parts(tiny.checked_mul(tiny, Up)?), (1, i32::MAX));
    assert_eq!(parts(tiny.checked_mul(tiny, HalfEven)?), (0, i32::MAX));
    assert_eq!(huge.checked_mul(huge, Down), Err(Range));
    assert_eq!(
        parts(huge.checked_mul_div_to(tiny, huge, i32::MAX, HalfEven)?),
        parts(tiny)
    );
    assert_eq!(parts(huge.checked_div_to(huge, 0, HalfEven)?), parts(one));
    assert_eq!(
        parts(U::new(0, i32::MIN).checked_div(tiny, Down)?),
        (0, i32::MIN)
    );
    assert_eq!(parts(U::parse_exact("1e2147483649")?), (10, i32::MIN));
    assert_eq!(
        parts(U::parse_round("5e-2147483648", HalfEven)?),
        (0, i32::MAX)
    );
    assert_eq!(
        parts(U::parse_round("5e-2147483648", HalfUp)?),
        (1, i32::MAX)
    );
    Ok(())
}

#[test]
fn carry_retry_uses_original_input() -> Test {
    let text = format!("{}.{}1", u128::MAX, "0".repeat(4096));
    assert_eq!(
        parts(U::parse_round(&text, Ceiling)?),
        (u128::MAX / 10 + 1, -1)
    );
    assert_eq!(parts(U::parse_round(&text, HalfDown)?), (u128::MAX, 0));
    // Neither fine-grid integer fits. Rounding first to that grid would
    // manufacture a halfway case in both directions on the coarser grid.
    let q = u128::MAX / 10 + 1;
    let high = format!("{q}5.{}1", "0".repeat(4096));
    let low = format!("{q}4.{}", "9".repeat(4096));
    assert_eq!(parts(U::parse_round(&high, HalfDown)?), (q + 1, -1));
    assert_eq!(parts(U::parse_round(&low, HalfUp)?), (q, -1));
    for text in [high, low] {
        assert_eq!(U::parse_exact(&text), Err(Inexact));
        #[cfg(feature = "alloc")]
        {
            let d: numkit::Decimal = text.parse()?;
            for mode in MODES {
                assert_eq!(
                    parts(U::round_from(&d, mode)?),
                    parts(U::parse_round(&text, mode)?)
                );
            }
        }
    }
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn unbounded_reference() {
    use num_bigint::BigUint;

    fn at(n: &BigUint, d: &BigUint, shift: i32, mode: Rounding) -> Result<u128, ConversionError> {
        let n = n * BigUint::from(10_u8).pow(shift.max(0) as u32);
        let d = d * BigUint::from(10_u8).pow((-shift).max(0) as u32);
        let q = u128::try_from(&n / &d).map_err(|_| Range)?;
        let r = &n % &d;
        if r == BigUint::default() {
            return Ok(q);
        }
        let twice = r * 2_u8;
        let up = match mode {
            Down | Floor => false,
            Up | Ceiling => true,
            HalfEven => twice > d || twice == d && q % 2 != 0,
            HalfUp | HalfCeiling => twice >= d,
            HalfDown | HalfFloor => twice > d,
            ZeroFiveUp => q.is_multiple_of(5),
        };
        q.checked_add(u128::from(up)).ok_or(Range)
    }

    // Try decimal grids in order using unbounded integer arithmetic.
    // Exact quotients stop at their preferred scale or first exact grid.
    fn best(
        n: &BigUint,
        d: &BigUint,
        s: i32,
        mode: Rounding,
    ) -> Result<(u128, i32), ConversionError> {
        let mut shift = 0;
        if let Ok(mut q) = at(n, d, 0, mode) {
            while n * BigUint::from(10_u8).pow(shift as u32) % d != BigUint::default() {
                let Ok(next) = at(n, d, shift + 1, mode) else {
                    break;
                };
                q = next;
                shift += 1;
            }
            return Ok((q, s + shift));
        }
        for k in 1..=40 {
            if let Ok(q) = at(n, d, -k, mode) {
                return Ok((q, s - k));
            }
        }
        Err(Range)
    }

    let one = BigUint::from(1_u8);
    for (a, b, c) in [
        (u128::MAX, 1, u128::MAX),
        (1, 3, 7),
        (17, 20, 30),
        (0, 12345, 2),
        (u128::MAX - 1, u128::MAX - 2, u128::MAX - 3),
        (1 << 127, 1 << 125, 1 << 126),
        (
            314159265358979323846,
            271828182845904523536,
            141421356237309504880,
        ),
    ] {
        let (m, n, d) = (BigUint::from(a), BigUint::from(b), BigUint::from(c));
        let product = &m * &n;
        for (sa, sb, sc, out) in [
            (0, 0, 0, 0),
            (18, 10, 2, 4),
            (-7, 19, 8, 15),
            (37, -15, -20, -4),
            (42, 59, 23, 30),
            (-41, -38, 34, 71),
        ] {
            let (x, y, z) = (U::new(a, sa), U::new(b, sb), U::new(c, sc));
            for mode in MODES {
                assert_eq!(
                    x.checked_mul(y, mode).map(parts),
                    best(&product, &one, sa + sb, mode)
                );
                assert_eq!(
                    x.checked_div(y, mode).map(parts),
                    best(&m, &n, sa - sb, mode)
                );
                assert_eq!(
                    x.checked_mul_to(y, out, mode).map(parts),
                    at(&product, &one, out - sa - sb, mode).map(|q| (q, out))
                );
                assert_eq!(
                    x.checked_div_to(y, out, mode).map(parts),
                    at(&m, &n, out - sa + sb, mode).map(|q| (q, out))
                );
                assert_eq!(
                    x.checked_mul_div_to(y, z, out, mode).map(parts),
                    at(&product, &d, out - sa - sb + sc, mode).map(|q| (q, out))
                );
                assert_eq!(
                    x.rescale(out, mode).map(parts),
                    at(&m, &one, out - sa, mode).map(|q| (q, out))
                );
            }
        }
    }
}
