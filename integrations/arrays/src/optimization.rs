//! Shared component limits for small exact optimization problems.
use numkit::Rational as Q;

pub(crate) struct Limit;

fn fits(x: &Q, bits: usize) -> bool {
    x.numerator_limbs().len() <= bits / 64 && x.denominator_limbs().len() <= bits / 64
}

pub(crate) fn fits_input(x: &Q) -> bool {
    fits(x, 512)
}

pub(crate) fn bounded(x: Q) -> Result<Q, Limit> {
    if fits(&x, 8192) { Ok(x) } else { Err(Limit) }
}

pub(crate) fn add_product(sum: &Q, a: &Q, b: &Q) -> Result<Q, Limit> {
    bounded(sum + bounded(a * b)?)
}

pub(crate) fn dot<'a>(left: impl Iterator<Item = &'a Q>, right: &[Q]) -> Result<Q, Limit> {
    left.zip(right)
        .try_fold(Q::ZERO, |s, (a, b)| add_product(&s, a, b))
}
