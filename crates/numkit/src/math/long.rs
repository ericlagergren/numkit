//! Projection of fixed-format trigonometric bounds.

use crate::{Context, Decimal};

impl Context {
    /// Round both ends of an interval with fresh flags. Reject any difference
    /// in sign, last digit, quantum or status. Never leak speculative flags.
    pub(super) fn enclosed(&mut self, lo: Decimal, hi: Decimal, nearest: bool) -> Option<Decimal> {
        let mut a = *self;
        a.clear_status();
        let mut b = a;
        let lo = a.approximate(lo, nearest);
        let hi = b.approximate(hi, nearest);
        if lo.neg != hi.neg
            || lo.kind != hi.kind
            || lo.exp != hi.exp
            || lo.coeff != hi.coeff
            || a.flags != b.flags
        {
            return None;
        }
        self.flags |= a.flags;
        Some(lo)
    }
}
