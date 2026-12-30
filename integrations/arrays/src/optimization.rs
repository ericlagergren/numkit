//! Shared exact rational helpers for optimization solvers.
use numkit::Rational as Q;

pub(crate) struct Limit;

pub(crate) fn bounded(x: Q) -> Result<Q, Limit> {
    Ok(x)
}

pub(crate) fn add_product(sum: &Q, a: &Q, b: &Q) -> Result<Q, Limit> {
    Ok(sum + a * b)
}

pub(crate) fn dot<'a>(left: impl Iterator<Item = &'a Q>, right: &[Q]) -> Result<Q, Limit> {
    left.zip(right)
        .try_fold(Q::ZERO, |s, (a, b)| add_product(&s, a, b))
}
