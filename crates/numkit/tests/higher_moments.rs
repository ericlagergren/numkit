//! Third and fourth central moments, including extreme cancellation.
use numkit::{
    Bid32, Bid256, ConversionError, Dpd64, ExactHigherMoments, Fixed64, Fixed256, Rounding, Status,
};

type Test = Result<(), Box<dyn std::error::Error>>;
type F = Fixed64<2>;

#[test]
fn fractions_splits_and_rotations() -> Test {
    for line in include_str!("higher_moments.txt").lines() {
        let data = line
            .split_whitespace()
            .map(str::parse::<i64>)
            .collect::<Result<Vec<_>, _>>()?;
        let [t, tf, tc, f, ff, fc, row @ ..] = data.as_slice() else {
            return Err("incomplete reference".into());
        };
        let mut values: Vec<_> = row.iter().copied().map(F::from_raw).collect();
        for _ in 0..values.len() {
            for at in 0..=values.len() {
                let mut first = ExactHigherMoments::<F>::new();
                let mut second = ExactHigherMoments::<F, 24>::new();
                let (left, right) = values.split_at(at);
                for &x in left {
                    first.push(x)?;
                }
                for &x in right.iter().rev() {
                    second.push(x)?;
                }
                first.merge(&second)?;
                assert_eq!(first.len(), row.len() as u64);
                assert_eq!(first.third()?.raw(), *t, "{line}");
                assert_eq!(first.fourth()?.raw(), *f, "{line}");
                for (mode, third, fourth) in
                    [(Rounding::Floor, *tf, *ff), (Rounding::Ceiling, *tc, *fc)]
                {
                    let (a, flags) = first.third_round(mode)?;
                    assert_eq!(a.raw(), third);
                    assert_eq!(flags.contains(Status::INEXACT), tf != tc);
                    let (b, flags) = first.fourth_round(mode)?;
                    assert_eq!(b.raw(), fourth);
                    assert_eq!(flags.contains(Status::INEXACT), ff != fc);
                }
                let exact = |x, ok| {
                    if ok {
                        Ok(F::from_raw(x))
                    } else {
                        Err(ConversionError::Inexact)
                    }
                };
                assert_eq!(first.third_exact(), exact(*t, tf == tc));
                assert_eq!(first.fourth_exact(), exact(*f, ff == fc));
            }
            values.rotate_left(1);
        }
    }
    Ok(())
}

#[test]
fn full_width_and_count() -> Test {
    type Z = Fixed256<0>;
    let mut state = ExactHigherMoments::<Z>::new();
    let hi = Z::MAX;
    let lo = hi.checked_add(Z::from_i128(-3))?;
    for x in [lo, lo, hi] {
        state.push(x)?;
    }
    let three = state.clone();
    for _ in 1..32 {
        state.merge(&state.clone())?;
        state.merge(&state.clone())?;
        state.merge(&three)?;
    }
    assert_eq!(state.len(), u64::MAX);
    assert_eq!(state.third_exact()?, Z::from_i128(2));
    assert_eq!(state.fourth_exact()?, Z::from_i128(6));
    assert_eq!(state.push(lo), Err(ConversionError::Range));
    assert_eq!(state.merge(&three), Err(ConversionError::Range));
    assert_eq!(state.fourth_exact()?, Z::from_i128(6));
    let mut huge = ExactHigherMoments::<Z>::new();
    huge.push(Z::MIN)?;
    huge.push(Z::MAX)?;
    assert_eq!(huge.third_exact()?, Z::ZERO);
    assert_eq!(huge.fourth(), Err(ConversionError::Range));
    Ok(())
}

#[test]
fn invalid_and_capacity_are_atomic() -> Test {
    let mut state = ExactHigherMoments::<Dpd64, 1>::new();
    assert!(state.is_empty());
    assert_eq!(state.third(), Err(ConversionError::Invalid));
    assert_eq!(state.push(Dpd64::NAN), Err(ConversionError::NonFinite));
    assert_eq!(state.push(Dpd64::INFINITY), Err(ConversionError::NonFinite));
    state.push(Dpd64::ONE)?;
    let mut other = ExactHigherMoments::<Dpd64>::new();
    let high = "1e100".parse()?;
    other.push(high)?;
    assert_eq!(state.merge(&other), Err(ConversionError::Range));
    assert_eq!(state.push(high), Err(ConversionError::Range));
    assert_eq!(state.len(), 1);
    assert_eq!(state.fourth_exact()?, Dpd64::ZERO);
    assert_eq!(other.len(), 1);
    // Both inputs fit but cubing the combined column needs extra positions.
    let mut tiny = ExactHigherMoments::<Dpd64, 2>::new();
    tiny.push(Dpd64::ONE)?;
    tiny.push(high)?;
    assert_eq!(tiny.third(), Err(ConversionError::Range));
    assert_eq!(tiny.len(), 2);
    let mut retry = ExactHigherMoments::<Dpd64>::new();
    retry.merge(&tiny)?;
    assert_eq!(retry.third_exact()?, Dpd64::ZERO);
    Ok(())
}

#[test]
fn sparse_cancellation_and_rounding() -> Test {
    let h = "1e1000000".parse::<Bid256>()?;
    let t = "1e-1000000".parse::<Bid256>()?;
    let mut state = ExactHigherMoments::<Bid256>::new();
    for x in [-h, t, h] {
        state.push(x)?;
    }
    // m3 = -2 t h^2 / 3 + 2 t^3 / 27.
    let lower = "-6.666666666666666666666666666666666666666666666666666666666666666666667e999999"
        .parse::<Bid256>()?;
    assert_eq!(state.third_round(Rounding::Floor)?.0, lower);
    assert_eq!(state.third_round(Rounding::Ceiling)?.0, lower.next_up());
    let mut extreme = ExactHigherMoments::<Bid32>::new();
    extreme.push(Bid32::MAX)?;
    extreme.push(-Bid32::MAX)?;
    assert_eq!(extreme.third_exact()?, Bid32::ZERO);
    let (x, flags) = extreme.fourth_round(Rounding::HalfEven)?;
    assert!(flags.contains(Status::OVERFLOW | Status::INEXACT));
    assert_eq!(x, Bid32::INFINITY);
    assert_eq!(extreme.fourth_exact(), Err(ConversionError::Range));
    Ok(())
}
