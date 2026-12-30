//! Verify the side of a possible F rounding boundary.

use alloc::vec::Vec;
use core::cmp::{Ordering, Reverse};

use super::{Bounds, Context, Decimal, HALF, Op, Pass, point};
use crate::{BigUint, Small, Status};

/// Near the median of F(d,d), use monotonicity before a tiny change
/// in x or p can vanish in a guarded beta argument.
pub(super) fn central(cx: &mut Context, op: Op, x: &Decimal) -> Option<Decimal> {
    if op == Op::Pdf || !(-1..=0).contains(&x.adjusted()) {
        return None;
    }
    let inverse = matches!(op, Op::Inv | Op::Isf);
    let one = Decimal::ONE;
    let (center, image) = if inverse {
        (&HALF, &one)
    } else {
        (&one, &HALF)
    };
    let mut exact = Context::UNLIMITED;
    let delta = exact.sub(x, center);
    // For h=ln(x), the log-variate density g satisfies
    // g(h) = g(0) cosh(h/2)^(-d). Its integral is one. On h ≥ 0
    // cosh(h/2) ≤ exp(h/2), and for h ≥ 3 it is ≥ exp(h/4).
    // Thus 1/(6+8/d) ≤ g(0) ≤ d/4. On |x−1| ≤ 1e−7, |h| ≤ 2e−7
    // so 1e−14 < g(h)/x < 1e6 throughout 1e−12 ≤ d < 1e6.
    // For inversion the two points 1 ± 10^(-p-6) bracket every
    // probability less than 10^(-p-20) away from 1/2.
    let guard = if inverse { 20 } else { 13 };
    if delta.is_zero() || delta.adjusted() >= -(cx.p as i64) - guard {
        return None;
    }
    Some(cx.near(
        image,
        delta.is_sign_negative() != matches!(op, Op::Sf | Op::Isf),
    ))
}

/// Shape range shared by the integer Fisher kernels.
pub(super) fn shapes(a: &Decimal, b: &Decimal) -> Option<(u32, u32)> {
    let (a, b) = (u32::try_from(a).ok()?, u32::try_from(b).ok()?);
    (a.checked_add(b)? <= 65).then_some((a, b))
}

/// Enclose an integer-shape F tail directly on both beta coordinates.
/// Rounding the incomplete beta first can require as many digits as
/// the input exponent gap even if a polynomial comparison settles the
/// final rounding at once. For n=a+b−1 the lower tail sums j>=a in
/// (u+v)^n, the upper tail j<a. The 65-factor comparison kernel uses
/// the same shape range. All binomials and their updates fit u128.
pub(super) fn tail(cx: &mut Context, u: &Bounds, v: &Bounds, a: u32, b: u32, upper: bool) -> Pass {
    let n = a + b - 1;
    let mut sum = Bounds::decimal_point(0, 0);
    let mut choose = 1u128;
    for j in 0..=n {
        if (j < a) == upper {
            let term = u
                .powi_with(j as i32, cx)?
                .mul_with(&v.powi_with((n - j) as i32, cx)?, cx)?
                .mul_with(&point(&Decimal::from(choose)), cx)?;
            sum = sum.add_with(&term, cx)?;
        }
        if j < n {
            choose = choose * u128::from(n - j) / u128::from(j + 1);
        }
    }
    Ok(sum)
}

/// Exact sign of the sum of at most 131 terms. Before merging the
/// next term with adjusted exponent e, the unvisited tail is less
/// than 131·10^(e+1) in magnitude. Stop if it cannot reverse the sign.
/// Otherwise the partial sum has adjusted exponent ≤ e+3. Its lowest
/// place comes from a term at least as high as e, with a width bounded by the input and cut coefficients.
/// Each dense addition is therefore bounded independently of the
/// exponent gap, including after exact cancellation.
fn sign(mut terms: Vec<(i128, Decimal)>) -> Option<Ordering> {
    let top = |exp: i128, value: &Decimal| exp + value.precision() as i128;
    terms.sort_unstable_by_key(|(exp, value)| Reverse(top(*exp, value)));
    let mut exact = Context::UNLIMITED;
    let mut sum = Decimal::ZERO;
    let mut scale = 0;
    for (exp, mut term) in terms {
        if sum.is_zero() {
            sum = term;
            scale = exp;
        } else {
            if top(scale, &sum) >= top(exp, &term) + 4 {
                break;
            }
            // Rebase before entering decimal arithmetic. Only the gap
            // between these overlapping coefficients is materialized.
            let common = scale.min(exp);
            sum.exp = i64::try_from(scale - common).ok()?;
            term.exp = i64::try_from(exp - common).ok()?;
            sum = exact.add(&sum, &term);
            scale = common;
        }
    }
    if exact
        .status()
        .intersects(Status::INEXACT | Status::INSUFFICIENT_STORAGE)
    {
        return None;
    }
    sum.partial_cmp(&Decimal::ZERO)
}

/// Compare the desired value against a positive decimal cut. For
/// inverse tails evaluate the forward tail at the cut and use strict
/// monotonicity to orient the result.
fn compare(op: Op, arg: &Decimal, a: u32, b: u32, cut: &Decimal) -> Option<Ordering> {
    let (x, y) = if matches!(op, Op::Inv | Op::Isf) {
        (cut, arg)
    } else {
        (arg, cut)
    };
    let pdf = op == Op::Pdf;
    let upper = matches!(op, Op::Sf | Op::Isf);
    // U = ax, V = b, n = a+b−1. The CDF sums binomial terms
    // j ≥ a in (U+V)^n. The SF sums j < a. For the PDF use n=a+b:
    // x f(x) (U+V)^n = a C(n−1,a) U^a V^b.
    let n = if pdf { a + b } else { a + b - 1 };
    let mut rhs = y.coefficient();
    let mut rhs_exp = i128::from(y.exp);
    if pdf {
        rhs *= x.coefficient();
        rhs_exp += i128::from(x.exp);
    }
    let mut terms = Vec::with_capacity(2 * (n as usize + 1));
    let u = x.coefficient() * a;
    let mut power = BigUint::from(1u8);
    let mut choose = 1u128;
    for j in 0..=n {
        // The caller checks coefficient widths, including the binomial
        // and multiplier. Keep exponents outside Decimal's range until
        // comparing terms after factoring out their common scale.
        let coefficient = &power * BigUint::from(b).pow(n - j);
        let exp = i128::from(x.exp) * i128::from(j);
        let base = &coefficient * choose;
        terms.push((exp + rhs_exp, Decimal::raw(true, (&rhs * &base).into(), 0)));
        if pdf {
            if j == a {
                let weight = choose * u128::from(a * b) / u128::from(n);
                terms.push((exp, Decimal::raw(false, (coefficient * weight).into(), 0)));
            }
        } else if (j < a) == upper {
            terms.push((exp, Decimal::raw(false, base.into(), 0)));
        }
        if j < n {
            // C(65,j) < 2^65. All weights fit even with the PDF's
            // extra a*b or the recurrence numerator's factor n−j.
            power *= &u;
            choose = choose * u128::from(n - j) / u128::from(j + 1);
        }
    }
    let order = sign(terms)?;
    Some(if op == Op::Inv {
        order.reverse()
    } else {
        order
    })
}

/// For integer beta shapes with a+b ≤ 65 check any possible grid point
/// or midpoint approached to eight extra digits.
pub(super) fn resolve(
    cx: &mut Context,
    op: Op,
    arg: &Decimal,
    d: &Decimal,
    e: &Decimal,
    estimate: &Decimal,
) -> Option<Decimal> {
    if estimate.is_zero() || estimate.is_sign_negative() || !d.is_integer() || !e.is_integer() {
        return None;
    }
    let (m, n) = (u32::try_from(d).ok()?, u32::try_from(e).ok()?);
    if !m.is_multiple_of(2) || !n.is_multiple_of(2) || m.checked_add(n)? > 130 {
        return None;
    }
    let mut guard = Context {
        p: cx.p + 8,
        ..Context::DEFAULT
    };
    let cut = guard.reduce(estimate);
    if cut.precision() > cx.p + 1 {
        return None;
    }
    // There are at most 65 factors with at most two extra digits
    // each from the degrees, plus a binomial weight and x*y. Reserve
    // room for the neighboring cut and the rebased sum as well.
    let span = (arg.precision() as u64).max(cx.p as u64).checked_add(8)?;
    let digits = span.checked_mul(67)?.checked_add(32)?;
    if digits > Context::MAX_PRECISION as u64 || !crate::coeff::fits(digits) {
        return None;
    }
    let cmp = |v: &Decimal| compare(op, arg, m / 2, n / 2, v);
    let Some(side) = cmp(&cut) else {
        return Some(cx.limit());
    };
    if side == Ordering::Equal {
        return Some(cx.round(&cut));
    }
    // At and around this decade, even accounting for a smaller
    // spacing just below a power of ten, all grid points and half
    // points are multiples of 0.5·10^(adj−p). This also covers
    // coarser subnormal grids. The cut itself is a multiple of
    // 10^(adj−p). Prove the answer stays strictly on one side and
    // within 0.001 of that unit before using the one-sided proxy.
    let below = side == Ordering::Less;
    let mut exact = Context::UNLIMITED;
    let edge = exact.add(
        &cut,
        &Decimal::raw(below, Small(1), cut.adjusted() - cx.p as i64 - 3),
    );
    match cmp(&edge) {
        Some(other) if other != side => Some(cx.near(&cut, below)),
        _ => Some(cx.limit()),
    }
}

#[cfg(test)]
mod tests {
    use super::{Context, Decimal, HALF, Op, Status, resolve};

    #[test]
    fn wide_cut_and_large_even_degrees() {
        let mut cx = Context::new(97).unwrap();
        let d = Decimal::from(4);
        let e = Decimal::from(2);
        // F(4,2) at 1/2 equals 1/4, independently of the requested width.
        let quarter = Decimal::new(25, 2);
        assert_eq!(
            resolve(&mut cx, Op::Cdf, &HALF, &d, &e, &quarter),
            Some(quarter)
        );
        assert_eq!(cx.status(), Status::EMPTY);
        let large = Decimal::from(u32::MAX - 1);
        assert!(resolve(&mut cx, Op::Cdf, &HALF, &large, &d, &HALF).is_none());
    }

    #[test]
    fn an_unbracketed_cut_is_not_projected() {
        let mut cx = Context::DEFAULT;
        let d = Decimal::from(4);
        let arg = Decimal::from(2);
        // The actual CDF exceeds both 1/2 and the nearby upper probe.
        let result = resolve(&mut cx, Op::Cdf, &arg, &d, &d, &HALF);
        assert!(result.is_some_and(|x| x.is_nan()));
        assert_eq!(cx.status(), Status::INSUFFICIENT_STORAGE);
    }
}
