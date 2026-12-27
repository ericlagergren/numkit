//! Direct rounding of mixed-width sums and differences of products.
use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, Fixed64, Fixed256,
    Rounding, Scaled256, Status,
};
type Test = Result<(), Box<dyn std::error::Error>>;
const MODES: [Rounding; 10] = [
    Rounding::HalfEven,
    Rounding::HalfUp,
    Rounding::HalfDown,
    Rounding::HalfCeiling,
    Rounding::HalfFloor,
    Rounding::Down,
    Rounding::Up,
    Rounding::Floor,
    Rounding::Ceiling,
    Rounding::ZeroFiveUp,
];

#[test]
fn cancellation_in_the_last_of_154_digits() -> Test {
    // (N + 1)(N - 1) − N² for N = 4 × 10^76. Neither product
    // fits decimal32, and decimal256 would lose the deciding digit.
    type F = Fixed256<0>;
    let a = format!("4{}1", "0".repeat(75))
        .parse::<F>()?
        .const_operand();
    let b = format!("3{}", "9".repeat(76)).parse::<F>()?.const_operand();
    let n = format!("4{}", "0".repeat(76)).parse::<F>()?.const_operand();
    let m = format!("-4{}", "0".repeat(76))
        .parse::<F>()?
        .const_operand();
    for r in MODES {
        assert_eq!(
            Bid32::const_mul_sub_mul_from(a, b, n, n, r),
            (-Bid32::ONE, Status::EMPTY)
        );
        assert_eq!(
            Dpd256::const_mul_add_mul_from(a, b, m, n, r),
            (-Dpd256::ONE, Status::EMPTY)
        );
        let (zero, flags) = Dpd64::const_mul_sub_mul_from(a, b, b, a, r);
        assert!(zero.is_zero());
        assert_eq!(zero.is_sign_negative(), r == Rounding::Floor);
        assert_eq!(flags, Status::EMPTY);
    }
    Ok(())
}

#[test]
fn signed_discarded_products_decide_ties() -> Test {
    const HALF: Fixed64<1> = Fixed64::from_raw(5);
    const X: (Dpd64, Status) = Dpd64::const_mul_add_mul_from(
        HALF.const_operand(),
        Bid32::ONE.const_operand(),
        Dpd128::ONE.const_operand(),
        HALF.const_operand(),
        Rounding::HalfEven,
    );
    const Y: (Bid64, Status) = Bid64::const_mul_sub_mul_from(
        Bid256::ONE.const_operand(),
        Dpd128::ONE.const_operand(),
        HALF.const_operand(),
        HALF.const_operand(),
        Rounding::Floor,
    );
    assert_eq!(X, (Dpd64::ONE, Status::EMPTY));
    assert_eq!(Y, ("0.75".parse()?, Status::EMPTY));

    let a = "0.50000000000000025".parse::<Bid128>()?.const_operand();
    let b = "0.50000000000000075".parse::<Dpd128>()?.const_operand();
    let two = "2".parse::<Bid32>()?.const_operand();
    let r = Rounding::HalfEven;
    // The second product is smaller than every destination subnormal.
    // Use full coefficients to exercise the wide borrow as well.
    for tiny in [
        Scaled256::from_i128(1, i32::MAX),
        Scaled256::new(Fixed256::<0>::MAX.raw(), i32::MAX),
    ] {
        let t = tiny.const_operand();
        let want = (
            "1.000000000000001".parse::<Bid64>()?,
            Status::INEXACT | Status::ROUNDED,
        );
        assert_eq!(Bid64::const_mul_add_mul_from(a, two, t, t, r), want);
        assert_eq!(Bid64::const_mul_sub_mul_from(b, two, t, t, r), want);
        assert_eq!(
            Bid64::const_mul_sub_mul_from(t, t, b, two, r),
            (-want.0, want.1)
        );
    }
    Ok(())
}

#[test]
fn special_operands_keep_their_classification() -> Test {
    let tiny = Bid256::MIN_POSITIVE_SUBNORMAL.const_operand();
    let huge = Dpd256::MAX.const_operand();
    let inf = Bid128::INFINITY.const_operand();
    let zero = Dpd128::ZERO.const_operand();
    let q = "NaN12345678".parse::<Bid128>()?.const_operand();
    let s = "-sNaN98765432".parse::<Dpd256>()?.const_operand();
    let r = Rounding::HalfEven;
    assert_eq!(
        Bid32::const_mul_sub_mul_from(huge, huge, tiny, inf, r),
        (Bid32::NEG_INFINITY, Status::EMPTY)
    );
    let (z, flags) = Bid32::const_mul_sub_mul_from(q, huge, tiny, s, r);
    assert!(z.is_nan() && !z.is_signaling() && z.is_sign_negative());
    assert_eq!(z.payload(), Some(765432));
    assert_eq!(flags, Status::INVALID_OPERATION);
    for (v, f) in [
        Dpd32::const_mul_sub_mul_from(tiny, inf, huge, inf, r),
        Dpd32::const_mul_add_mul_from(inf, zero, q, huge, r),
    ] {
        assert!(v.is_nan());
        assert_eq!(f, Status::INVALID_OPERATION);
    }
    Ok(())
}

#[test]
fn same_format_bits_and_flags() {
    macro_rules! check {
        ($($t:ty),+) => {$({
            type T = $t;
            let inputs = [T::ONE,-T::ZERO,T::MAX,T::MIN_POSITIVE_SUBNORMAL,T::INFINITY,T::NAN,-T::SNAN];
            for x in inputs {
                for y in inputs {
                    for z in inputs {
                        for w in inputs {
                            let (a,b,c,d) = (x.const_operand(),y.const_operand(),z.const_operand(),w.const_operand());
                            for r in MODES {
                                for (got,want) in [
                                    (T::const_mul_add_mul_from(a,b,c,d,r), x.const_mul_add_mul_round(y,z,w,r)),
                                    (T::const_mul_sub_mul_from(a,b,c,d,r), x.const_mul_sub_mul_round(y,z,w,r))
                                ] {
                                    assert_eq!((got.0.to_bits(),got.1),(want.0.to_bits(),want.1),
                                        "{x} {y} {z} {w} {r:?} {got:?} {want:?}");
                                }
                            }
                        }
                    }
                }
            }
        })+};
    }
    check!(
        Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256
    );
}

#[cfg(feature = "alloc")]
#[test]
fn exact_products_before_context_rounding() -> Test {
    use numkit::{Context, Decimal};
    macro_rules! input {
        ($e:expr) => {{
            let v = $e;
            (v.const_operand(), Decimal::from(v))
        }};
    }
    let inputs = [
        input!("1.0000000000000005".parse::<Bid128>()?),
        input!("1E-40".parse::<Dpd128>()?),
        input!("5E-399".parse::<Bid96>()?),
        input!("1E+500".parse::<Dpd256>()?),
        input!("-0.000".parse::<Dpd32>()?),
        input!(Fixed256::<0>::MIN),
        input!(Fixed256::<70>::MAX),
    ];
    let mut exact = Context::UNLIMITED;
    let mut pairs = Vec::new();
    for (a, x) in &inputs {
        for (b, y) in &inputs {
            pairs.push((*a, *b, exact.mul(x, y)));
        }
    }
    for &(a, b, ref x) in &pairs {
        for &(c, d, ref y) in &pairs {
            for r in MODES {
                exact.rounding = r;
                let sum = exact.add(x, y);
                let diff = exact.sub(x, y);
                assert_eq!(exact.status(), Status::EMPTY);
                macro_rules! check {
                    ($cx:ident,$bid:ident,$dpd:ident) => {{
                        for (result, (bid, s), (dpd, t)) in [
                            (
                                &sum,
                                $bid::const_mul_add_mul_from(a, b, c, d, r),
                                $dpd::const_mul_add_mul_from(a, b, c, d, r),
                            ),
                            (
                                &diff,
                                $bid::const_mul_sub_mul_from(a, b, c, d, r),
                                $dpd::const_mul_sub_mul_from(a, b, c, d, r),
                            ),
                        ] {
                            let mut cx = Context::$cx.with_rounding(r);
                            let expected = cx.round(result);
                            for (v, flags) in [(Decimal::from(bid), s), (Decimal::from(dpd), t)] {
                                assert!(
                                    v.total_cmp(&expected).is_eq() && flags == cx.status(),
                                    "{} {x} ± {y} {r:?} {v} {flags:?} vs {expected} {:?}",
                                    stringify!($cx),
                                    cx.status()
                                );
                            }
                        }
                    }};
                }
                check!(DECIMAL32, Bid32, Dpd32);
                check!(DECIMAL64, Bid64, Dpd64);
                check!(DECIMAL96, Bid96, Dpd96);
                check!(DECIMAL128, Bid128, Dpd128);
                check!(DECIMAL256, Bid256, Dpd256);
            }
        }
    }
    Ok(())
}
