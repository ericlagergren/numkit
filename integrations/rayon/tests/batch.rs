//! Reproduce every serial row, exceptional status and partial commit.
#![allow(clippy::unwrap_used, reason = "a failure here should fail the test")]

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64, ConversionError, DotNetDecimal, Dpd32, Dpd64,
    Dpd96, Dpd128, Dpd256, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, Numeric, Rounding,
    Scaled96, Scaled128, Scaled256, Status,
};
use numkit_rayon::{Error, ParallelBatch};
use rayon::ThreadPoolBuilder;

type Test = Result<(), Box<dyn std::error::Error + Send + Sync>>;

const MODES: [Rounding; 10] = [
    Rounding::HalfEven,
    Rounding::HalfUp,
    Rounding::HalfDown,
    Rounding::HalfCeiling,
    Rounding::HalfFloor,
    Rounding::Up,
    Rounding::Down,
    Rounding::Floor,
    Rounding::Ceiling,
    Rounding::ZeroFiveUp,
];

fn pools(check: impl Fn() -> Test + Sync) -> Test {
    for workers in [1, 4] {
        ThreadPoolBuilder::new()
            .num_threads(workers)
            .build()?
            .install(&check)?;
    }
    Ok(())
}

#[test]
fn ieee_bits_and_flags() -> Test {
    macro_rules! check {
        ($t:ty) => {{
            type T = $t;
            let x = [
                T::ONE,
                T::ZERO,
                T::MAX,
                T::ONE,
                -T::ZERO,
                T::NAN,
                T::INFINITY,
                T::ONE,
            ];
            let y = [
                T::ZERO,
                T::ZERO,
                T::parse_exact("3")?,
                T::parse_exact("7")?,
                T::ONE,
                T::ONE,
                T::ZERO,
                T::ONE,
            ];
            for mode in MODES {
                for chunk in [1, 3, 8, usize::MAX] {
                    let mut out = [(T::ZERO, Status::EMPTY); 8];
                    let mut div = out;
                    let mut fma = out;
                    x.par_batch_mul(&y, &mut out, mode, chunk)?;
                    x.par_batch_div(&y, &mut div, mode, chunk)?;
                    x.par_batch_mul_add(&y, &x, &mut fma, mode, chunk)?;
                    for i in 0..x.len() {
                        for ((a, bits), (b, expected)) in [
                            (out[i], x[i].mul_round(y[i], mode)),
                            (div[i], x[i].div_round(y[i], mode)),
                            (fma[i], x[i].mul_add_round(y[i], x[i], mode)),
                        ] {
                            assert_eq!(a.to_bits(), b.to_bits());
                            assert_eq!(bits, expected);
                        }
                    }
                    assert!(div[0].1.contains(Status::DIVISION_BY_ZERO));
                    assert!(div[1].1.contains(Status::INVALID_OPERATION));
                    assert!(out[2].1.contains(Status::OVERFLOW));
                    assert!(div[3].1.contains(Status::INEXACT));
                    assert!(div[7].1.is_empty());
                }
            }
        }};
    }
    pools(|| {
        check!(Bid32);
        check!(Bid64);
        check!(Bid96);
        check!(Bid128);
        check!(Bid256);
        check!(Dpd32);
        check!(Dpd64);
        check!(Dpd96);
        check!(Dpd128);
        check!(Dpd256);
        Ok(())
    })
}

#[test]
fn checked_values_and_scales() -> Test {
    macro_rules! check {
        ($t:ty) => {{
            type T = $t;
            let x = ["1.25", "-2.75", "0.05", "2", "-0.15"].map(|s| T::parse_exact(s).unwrap());
            let y = ["0.50", "0.5", "0.30", "3", "0.1"].map(|s| T::parse_exact(s).unwrap());
            for mode in MODES {
                let mut actual = x;
                let mut expected = x;
                x.par_batch_mul(&y, &mut actual, mode, 2)?;
                T::batch_mul(&x, &y, &mut expected, mode)?;
                assert_eq!(
                    actual.map(|v| v.to_string()),
                    expected.map(|v| v.to_string())
                );
                x.par_batch_div(&y, &mut actual, mode, 3)?;
                T::batch_div(&x, &y, &mut expected, mode)?;
                assert_eq!(
                    actual.map(|v| v.to_string()),
                    expected.map(|v| v.to_string())
                );
                x.par_batch_mul_add(&y, &x, &mut actual, mode, 1)?;
                T::batch_mul_add(&x, &y, &x, &mut expected, mode)?;
                assert_eq!(
                    actual.map(|v| v.to_string()),
                    expected.map(|v| v.to_string())
                );
            }
        }};
    }
    pools(|| {
        check!(Fixed32<2>);
        check!(Fixed64<2>);
        check!(Fixed96<2>);
        check!(Fixed128<2>);
        check!(Fixed256<2>);
        check!(Numeric<7, 2>);
        check!(Numeric<76, 2>);
        check!(Compact64);
        check!(Scaled96);
        check!(Scaled128);
        check!(Scaled256);
        check!(DotNetDecimal);
        Ok(())
    })
}

#[test]
fn mixed_failures_commit_only_the_serial_prefix() -> Test {
    type T = Fixed32<0>;
    let mode = Rounding::HalfEven;
    let one = T::from_raw(1);
    let sentinel = T::from_raw(-95);
    let n = 141;
    pools(|| {
        for chunk in [1, 3, 8, 17, 64, usize::MAX] {
            for k in 0..n {
                let mut x = vec![one; n];
                let mut y = x.clone();
                let mut out = vec![sentinel; n];
                y[k..].fill(T::ZERO);
                let source = if k % 2 == 0 {
                    x[k] = T::MIN;
                    y[k] = T::from_raw(-1);
                    ConversionError::Range
                } else {
                    ConversionError::DivisionByZero
                };
                assert_eq!(
                    x.par_batch_div(&y, &mut out, mode, chunk),
                    Err(Error::Element { index: k, source })
                );
                assert!(out[..k].iter().all(|&v| v == one));
                assert!(out[k..].iter().all(|&v| v == sentinel));
            }
        }

        let max = T::MAX;
        let x = [max, max, max, one];
        let y = [one, T::from_raw(2), T::from_raw(2), one];
        let z = [T::ZERO, T::MIN, T::ZERO, T::ZERO];
        let mut out = [sentinel; 4];
        assert_eq!(
            x.par_batch_mul(&y, &mut out, mode, 1),
            Err(Error::Element {
                index: 1,
                source: ConversionError::Range,
            })
        );
        assert_eq!(out, [max, sentinel, sentinel, sentinel]);
        // Row 1 would overflow with an intermediate product rounding.
        assert_eq!(
            x.par_batch_mul_add(&y, &z, &mut out, mode, 1),
            Err(Error::Element {
                index: 2,
                source: ConversionError::Range,
            })
        );
        assert_eq!(out, [max, T::from_raw(i32::MAX - 1), sentinel, sentinel]);
        Ok(())
    })
}

#[test]
fn preflight_order_empty_and_untouched_outputs() -> Test {
    let mode = Rounding::HalfEven;
    let a = [Bid64::ONE; 3];
    let mut out = [(Bid64::MAX, Status::INEXACT); 3];
    let sentinel = out;
    let mismatch = |right| Err(Error::Length { left: 3, right });
    assert_eq!(
        a.par_batch_mul_add(&a[..1], &a[..2], &mut out[..0], mode, 0),
        mismatch(1)
    );
    assert_eq!(
        a.par_batch_mul_add(&a, &a[..2], &mut out[..0], mode, 0),
        mismatch(2)
    );
    assert_eq!(
        a.par_batch_mul_add(&a, &a, &mut out[..0], mode, 0),
        mismatch(0)
    );
    assert_eq!(a.par_batch_div(&a, &mut out[..2], mode, 1), mismatch(2));
    assert_eq!(
        a.par_batch_mul(&a, &mut out, mode, 0),
        Err(Error::ZeroChunkSize)
    );
    assert_eq!(out, sentinel);
    let x = [Fixed64::<3>::ZERO; 0];
    assert_eq!(
        x.par_batch_div(&[], &mut [], mode, 0),
        Err(Error::ZeroChunkSize)
    );
    x.par_batch_mul(&[], &mut [], mode, usize::MAX)?;
    a[..0].par_batch_mul_add(&[], &[], &mut [], mode, 1)?;
    Ok(())
}
