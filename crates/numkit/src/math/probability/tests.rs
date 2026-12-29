//! Quantile verification with an exact uniform beta law.

use super::{B, Pass, complement, verify};
use crate::{Context, ConversionError, Decimal, Small};

/// The uniform beta law has CDF x and survival 1 - x.
fn uniform(c: &mut Context, x: &Decimal, upper: bool) -> Pass {
    let x = B::finite_point(x.clone());
    if upper { complement(c, &x) } else { Ok(x) }
}

#[test]
fn quantile_proposals_require_both_inequalities() -> Result<(), crate::InvalidContext> {
    let mut c = Context::new(28)?;
    let root = Decimal::new(4, 1);
    for (upper, target) in [(false, root.clone()), (true, Decimal::new(6, 1))] {
        for proposal in [Decimal::new(2, 1), Decimal::new(7, 1)] {
            assert_eq!(
                verify(&mut c, &proposal, &target, upper, true, |c, x| uniform(
                    c, x, upper
                )),
                Err(ConversionError::Inexact)
            );
        }
    }
    assert_eq!(
        verify(&mut c, &Decimal::from(2), &root, false, true, |c, x| {
            uniform(c, x, false)
        }),
        Err(ConversionError::Inexact)
    );
    assert_eq!(
        verify(&mut c, &Decimal::INFINITY, &root, false, true, |c, x| {
            uniform(c, x, false)
        }),
        Err(ConversionError::Range)
    );
    Ok(())
}

#[test]
fn quantile_brackets_can_reach_the_support_limits() -> Result<(), crate::InvalidContext> {
    let mut c = Context::new(28)?;
    let tiny = Decimal::raw(false, Small(1), c.etiny());
    let near_one = { Context::UNLIMITED }.sub(&Decimal::ONE, &Decimal::new(1, 30));
    let low = verify(&mut c, &tiny, &tiny, false, true, |c, x| {
        uniform(c, x, false)
    });
    assert!(low.is_ok_and(|b| b.as_bounds().0.is_zero() && b.as_bounds().1 > &tiny));
    let high = verify(&mut c, &near_one, &near_one, false, true, |c, x| {
        uniform(c, x, false)
    });
    assert!(high.is_ok_and(|b| b.as_bounds().0 < &near_one && b.as_bounds().1 == &Decimal::ONE));
    Ok(())
}
