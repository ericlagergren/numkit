//! Exact runtime-scale streams with user-selected sparse storage.

use numkit::{
    Compact64, ConversionError, DotNetDecimal, Rounding, Scaled96, Scaled128, Scaled256, SparseDot,
    SparseSum, Status,
};

type Test = Result<(), Box<dyn std::error::Error>>;

const MODES: [Rounding; 10] = [
    Rounding::HalfEven,
    Rounding::HalfUp,
    Rounding::HalfDown,
    Rounding::HalfFloor,
    Rounding::HalfCeiling,
    Rounding::Up,
    Rounding::Down,
    Rounding::Floor,
    Rounding::Ceiling,
    Rounding::ZeroFiveUp,
];

#[test]
fn runtime_formats() -> Test {
    macro_rules! check {
        ($t:ident) => {{
            let mut sum = SparseSum::<$t>::new();
            let mut dot = SparseDot::<$t>::new();
            let half = Rounding::HalfEven;
            assert_eq!(sum.finish_round(half)?, ($t::ZERO, Status::EMPTY));
            assert_eq!(sum.mean_round(half), Err(ConversionError::Invalid));
            assert_eq!(dot.finish_to(2, half)?.0.scale(), 2);
            let one: $t = "1".parse()?;
            let x: $t = "1.25".parse()?;
            let y: $t = "0.001".parse()?;
            for term in [x, y] {
                sum.push(term)?;
                dot.add_product(term, one)?;
            }
            assert_eq!(sum.finish_round(half)?.0.to_string(), "1.251");
            assert_eq!(sum.finish_to(1, half)?.0.to_string(), "1.3");
            for mode in MODES {
                assert_eq!(sum.mean_round(mode), $t::mean_round(&[x, y], mode));
                assert_eq!(sum.finish_to(1, mode), dot.finish_to(1, mode));
            }
            // The products overflow individually. Merging must cancel
            // them before deciding the value or reporting overflow.
            let max = $t::MAX;
            let mut shard = SparseDot::<$t, 10>::new();
            shard.add_product(max.checked_neg()?, max)?;
            dot.add_product(max, max)?;
            assert_eq!(dot.finish_to(1, half), Err(ConversionError::Range));
            dot.merge(&shard)?;
            assert_eq!(dot.finish_to(1, half), sum.finish_to(1, half));
            assert_eq!(dot.len(), 4);
            assert_eq!(shard.len(), 1);
        }};
    }
    check!(Compact64);
    check!(Scaled96);
    check!(Scaled128);
    check!(Scaled256);
    check!(DotNetDecimal);
    Ok(())
}

#[test]
fn extreme_exponents_and_signs() -> Test {
    let mut sum = SparseSum::<Scaled256, 3>::new();
    let tiny = Scaled256::from_i128(1, i32::MAX);
    let big = Scaled256::from_i128(1, i32::MIN);
    sum.push(big)?;
    sum.push(tiny.checked_neg()?)?;
    let flags = Status::INEXACT | Status::ROUNDED;
    assert_eq!(
        sum.finish_to(i32::MIN, Rounding::Floor)?,
        (Scaled256::ZERO, flags)
    );
    assert_eq!(sum.finish_to(i32::MIN, Rounding::Ceiling)?, (big, flags));
    sum.push(big.checked_neg()?)?;
    assert_eq!(
        sum.finish_round(Rounding::Down)?,
        (tiny.checked_neg()?, Status::EMPTY)
    );

    let mut zero = SparseSum::<DotNetDecimal, 0>::new();
    zero.push(-DotNetDecimal::ZERO)?;
    assert!(zero.finish_round(Rounding::HalfEven)?.0.is_sign_negative());
    zero.push(DotNetDecimal::ZERO)?;
    assert!(zero.finish_to(2, Rounding::Floor)?.0.is_sign_negative());
    assert!(!zero.finish_to(2, Rounding::HalfEven)?.0.is_sign_negative());
    assert_eq!(
        zero.finish_to(29, Rounding::HalfEven),
        Err(ConversionError::Range)
    );
    Ok(())
}

#[test]
fn failed_changes_are_atomic() -> Test {
    let mut sum = SparseSum::<Scaled128, 1>::new();
    let one = Scaled128::new(1, 0);
    let distant = Scaled128::new(1, 2000);
    let mut chunk = SparseSum::<Scaled128, 2>::new();
    sum.push(one)?;
    chunk.push(one)?;
    chunk.push(distant)?;
    assert_eq!(sum.push(distant), Err(ConversionError::Range));
    assert_eq!(sum.merge(&chunk), Err(ConversionError::Range));
    assert_eq!(sum.len(), 1);
    assert_eq!(sum.finish_round(Rounding::HalfEven)?, (one, Status::EMPTY));
    for _ in 0..63 {
        sum.merge(&sum.clone())?;
    }
    let before = sum.finish_round(Rounding::HalfEven)?;
    assert_eq!(sum.merge(&sum.clone()), Err(ConversionError::Range));
    assert_eq!(sum.len(), 1 << 63);
    assert_eq!(sum.finish_round(Rounding::HalfEven)?, before);
    sum.clear();
    assert!(sum.is_empty());
    sum.push(distant)?;
    Ok(())
}

#[test]
fn permutations_and_merges_match_integer_totals() -> Test {
    let rows = [(125, 1), (-342, 3), (555, 27), (-925, 11), (37, -1)];
    let total: i128 = rows.iter().map(|(x, y)| x * y).sum();
    let exact = Scaled128::new(total, 4);
    for offset in 0..rows.len() {
        for split in 0..=rows.len() {
            let mut left = SparseDot::<Scaled128, 3>::new();
            let mut right = SparseDot::<Scaled128, 3>::new();
            for (i, &(x, y)) in rows
                .iter()
                .cycle()
                .skip(offset)
                .take(rows.len())
                .enumerate()
            {
                let part = if i < split { &mut left } else { &mut right };
                part.add_product(Scaled128::new(x, 3), Scaled128::new(y, 1))?;
            }
            left.merge(&right)?;
            for mode in MODES {
                for scale in -1..=5 {
                    let (z, flags) = left.finish_to(scale, mode)?;
                    assert_eq!(z.scale(), scale);
                    assert_eq!(z, exact.rescale(scale, mode)?);
                    assert_eq!(flags.contains(Status::INEXACT), z != exact);
                }
            }
        }
    }
    Ok(())
}

#[test]
fn distant_digits_decide_the_midpoint() -> Test {
    let mut sum = SparseSum::<Scaled128, 3>::new();
    let mode = Rounding::HalfEven;
    sum.push(Scaled128::new(1245, 3))?;
    sum.push(Scaled128::new(1, i32::MAX))?;
    // Fitting a runtime coefficient first would erase the deciding tail.
    assert_eq!(
        sum.finish_round(mode)?.0.rescale(2, mode)?,
        Scaled128::new(124, 2)
    );
    assert_eq!(
        sum.finish_to(2, mode)?,
        (Scaled128::new(125, 2), Status::ROUNDED | Status::INEXACT)
    );
    Ok(())
}
