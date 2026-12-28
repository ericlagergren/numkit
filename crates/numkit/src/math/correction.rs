//! Corrections too small to cross an interior rounding boundary.

use crate::{Context, Decimal, Small};

/// Whether x² is smaller than both the input quantum and the grid
/// spacing in [`round`]. This also implies |x| < 1/2.
pub(super) const fn tiny(x: &Decimal, p: usize) -> bool {
    let a = x.adjusted();
    let upper = 2 * (a + 1);
    upper <= x.exp && upper < a - p as i64
}

/// Round x ± d for 0 < d < min(10^x.exp, H), H = 10^(adj(x) − p − 1).
/// Every rounding boundary near x is a multiple of H, even one decade
/// closer to zero. The correction stays in the same open cell as this
/// proxy. Retain at most p + 2 digits before appending its guard digit.
pub(super) fn round(cx: &mut Context, x: &Decimal, negative: bool) -> Decimal {
    let e = x.adjusted() - cx.p as i64 - 1;
    let (units, lost) = if x.exp >= e {
        (x.coeff.scale((x.exp - e) as usize), false)
    } else {
        let (q, lost, _) = x.coeff.discard(e - x.exp, false);
        (q, lost)
    };
    // Move towards zero only for an exact grid point with an opposite
    // correction. A discarded nonzero fraction always exceeds d.
    let scaled = units.scale(1);
    let proxy = if x.neg != negative && !lost {
        scaled.sub(&Small(1))
    } else {
        scaled.add(&Small(1))
    };
    cx.finish(Decimal::raw(x.neg, proxy, e - 1), false)
}
