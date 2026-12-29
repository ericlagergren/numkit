//! Isolate an indexed simple zero, then round from a strict sign bracket.

use crate::{Context, Decimal, Status};

/// Abscissa and a signed approximation used for secant proposals.
struct Sample {
    /// Point in the supported series domain.
    x: Decimal,
    /// The sign is certified. The magnitude only guides interpolation.
    y: Decimal,
}

/// Require the entire interval to be on one side of zero.
pub(super) fn signed(
    mut p: usize,
    bounds: impl Fn(usize) -> Option<(Decimal, Decimal)>,
) -> Option<Decimal> {
    loop {
        let (lo, hi) = bounds(p)?;
        if lo > Decimal::ZERO {
            return Some(lo);
        }
        if hi < Decimal::ZERO {
            return Some(hi);
        }
        if p == 192 {
            return None;
        }
        p = (2 * p).min(192);
    }
}

/// The caller supplies a monotone grid starting before the first root,
/// with at most one simple zero in each cell. Return the kth sign
/// change with lower abscissa first, even for a descending scan.
fn isolate(
    mut k: u32,
    mut grid: impl Iterator<Item = Decimal>,
    sample: &impl Fn(Decimal, usize) -> Option<Sample>,
) -> Option<(Sample, Sample)> {
    let mut a = sample(grid.next()?, 40)?;
    for x in grid {
        let b = sample(x, 40)?;
        if a.y.neg != b.y.neg {
            k -= 1;
            if k == 0 {
                return Some(if a.x < b.x { (a, b) } else { (b, a) });
            }
        }
        a = b;
    }
    None
}

/// Use the last two samples to propose a point strictly inside the
/// bracket. If a proposal rounds to a boundary, try the adjacent point.
fn secant(c: &mut Context, a: &Sample, b: &Sample, lo: &Decimal, hi: &Decimal) -> Option<Decimal> {
    let dy = c.sub(&b.y, &a.y);
    if dy.is_zero() {
        return None;
    }
    let dx = c.sub(&b.x, &a.x);
    let step = c.mul_div(&b.y, &dx, &dy);
    let mut x = c.sub(&b.x, &step);
    if x == *lo {
        x = c.next_plus(lo);
    } else if x == *hi {
        x = c.next_minus(hi);
    }
    (x > *lo && x < *hi).then_some(x)
}

/// Agree on value, quantum and flags. Exclude a representable value
/// strictly inside the bracket since it might be the exact zero.
fn rounded(cx: &Context, lo: &Decimal, hi: &Decimal) -> Option<(Decimal, Status)> {
    let mut c = *cx;
    c.clear_status();
    let x = c.round(lo);
    let flags = c.clear_status();
    let y = c.round(hi);
    (flags.contains(Status::INEXACT)
        && flags == c.status()
        && x.total_cmp(&y).is_eq()
        && (x <= *lo || x >= *hi))
        .then_some((x, flags))
}

/// Secant proposals are optional. Only a certified sign moves a bound.
pub(super) fn refine(
    cx: &Context,
    k: u32,
    grid: impl Iterator<Item = Decimal>,
    evaluate: impl Fn(&Decimal, usize) -> Option<Decimal>,
) -> Option<(Decimal, Status)> {
    let sample = |x: Decimal, p| {
        let y = evaluate(&x, p)?;
        Some(Sample { x, y })
    };
    let (mut a, mut b) = isolate(k, grid, &sample)?;
    let (mut lo, mut hi) = (a.x.clone(), b.x.clone());
    let left_negative = a.y.neg;
    let mut c = Context {
        p: cx.p + 12,
        ..Context::DEFAULT
    };
    for i in 0..176 {
        let proposal = if i < 16 {
            secant(&mut c, &a, &b, &lo, &hi)
        } else {
            None
        };
        let x = proposal.unwrap_or_else(|| {
            let sum = c.add(&lo, &hi);
            c.div(&sum, &Decimal::from(2))
        });
        if x <= lo || x >= hi {
            return None;
        }
        let next = sample(x, cx.p + 52)?;
        if next.y.neg == left_negative {
            lo = next.x.clone();
        } else {
            hi = next.x.clone();
        }
        if let Some(result) = rounded(cx, &lo, &hi) {
            return Some(result);
        }
        a = b;
        b = next;
    }
    None
}
