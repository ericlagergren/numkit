//! Fixed cash coupons at equally spaced dates.

mod settlement;

use core::cmp::Ordering;

use numkit::{Context, ConversionError, Decimal, RootBracket, Rounding, Status};
pub use settlement::{BondSettlement, CouponEntitlement, FirstCouponPeriod};

use super::{exact, growth};
use crate::{
    rates::{align_span, decide_bounds, direct_digits},
    support::{bisect, finer, fits, power_within, wide_decimal},
};

/// A noncallable bond settled immediately after a coupon date. The next
/// payment is one full period away. All rates are effective per period.
/// Accrued interest is zero, so clean and dirty prices coincide.
///
/// ```
/// use numkit::{Context, Decimal};
/// use numkit_finance::FixedCouponBond;
/// let bond = FixedCouponBond::new(Decimal::from(100), Decimal::from(5), 10)?;
/// let mut cx = Context::new(16)?;
/// let y = Decimal::new(5, 2);
/// assert_eq!(bond.price(&y, &mut cx)?, Decimal::from(100));
/// let bracket = bond.yield_to_maturity(&Decimal::from(100), Decimal::ZERO,
///                                      Decimal::new(1, 1), 8)?;
/// assert_eq!(bracket.lower, y);
/// assert_eq!(bracket.upper, y);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Debug, PartialEq)]
pub struct FixedCouponBond {
    /// Positive face value due at maturity.
    face: Decimal,
    /// Cash amount per period, including a zero coupon.
    coupon: Decimal,
    /// Number of remaining coupon periods, including the redemption date.
    periods: u32,
}

/// Price and yield sensitivities, each rounded once from an exact ratio.
#[derive(Clone, Debug, PartialEq)]
pub struct BondMeasures {
    /// Present value of all remaining coupons and principal.
    pub price: Decimal,
    /// Present-value weighted mean payment time in periods.
    pub macaulay_duration: Decimal,
    /// Minus the first yield derivative of price divided by price.
    pub modified_duration: Decimal,
    /// Second yield derivative of price divided by price.
    pub convexity: Decimal,
}

/// Build an unclamped wide-exponent workspace at precision `p` (`1..=Context::MAX_PRECISION`).
fn workspace(p: usize, mode: Rounding) -> Context {
    Context::wide_workspace(p.clamp(1, Context::MAX_PRECISION), mode)
        .unwrap_or_else(|_| Context::DEFAULT.with_rounding(mode))
}

/// Exact common-denominator sums for `n` level unit payments at growth `q`:
/// `Q = q^n`, `A = Σ q^(n-t)`, `B = Σ t q^(n-t)`, `D = Σ t(t+1) q^(n-t)`.
struct ExactBlock {
    /// Block length in periods.
    len: u64,
    /// `q^len`.
    q: Decimal,
    /// Unweighted sum.
    a: Decimal,
    /// First-moment sum (computed when `MOMENTS`).
    b: Decimal,
    /// Second factorial-moment sum (computed when `MOMENTS`).
    d: Decimal,
}

/// Multiply two decimals in an exact workspace without rounding.
fn exact_mul(work: &mut Context, a: &Decimal, b: &Decimal) -> Result<Decimal, ConversionError> {
    let value = work.mul(a, b);
    exact(work, value)
}

/// Add two decimals in an exact workspace without rounding.
fn exact_add(work: &mut Context, a: &Decimal, b: &Decimal) -> Result<Decimal, ConversionError> {
    let value = work.add(a, b);
    exact(work, value)
}

/// Concatenate blocks of length `a.len` and `b.len` in exact arithmetic.
fn exact_concat<const MOMENTS: bool>(
    cx: &mut Context,
    a: &ExactBlock,
    b: &ExactBlock,
) -> Result<ExactBlock, ConversionError> {
    let q = exact_mul(cx, &a.q, &b.q)?;
    let qa = exact_mul(cx, &b.q, &a.a)?;
    let a_sum = exact_add(cx, &qa, &b.a)?;
    let (b_sum, d_sum) = if MOMENTS {
        let len_a = u128::from(a.len);
        let k1 = Decimal::from(len_a);
        let k2 = Decimal::from(len_a * 2);
        let k12 = Decimal::from(len_a * (len_a + 1));
        let qb = exact_mul(cx, &b.q, &a.b)?;
        let shift_b = exact_mul(cx, &k1, &b.a)?;
        let b_mid = exact_add(cx, &qb, &b.b)?;
        let b_sum = exact_add(cx, &b_mid, &shift_b)?;
        let qd = exact_mul(cx, &b.q, &a.d)?;
        let d_mid = exact_add(cx, &qd, &b.d)?;
        let d_t1 = exact_mul(cx, &k2, &b.b)?;
        let d_t2 = exact_mul(cx, &k12, &b.a)?;
        let d_sum = exact_add(cx, &d_mid, &d_t1)?;
        let d_sum = exact_add(cx, &d_sum, &d_t2)?;
        (b_sum, d_sum)
    } else {
        (Decimal::ZERO, Decimal::ZERO)
    };
    Ok(ExactBlock {
        len: a.len + b.len,
        q,
        a: a_sum,
        b: b_sum,
        d: d_sum,
    })
}

/// Evaluate exact common-denominator block sums for `n >= 1` in `O(log n)` steps.
fn exact_moments<const MOMENTS: bool>(
    q: &Decimal,
    mut n: u32,
) -> Result<ExactBlock, ConversionError> {
    let mut cx = Context::UNLIMITED;
    let mut acc: Option<ExactBlock> = None;
    let mut blk = ExactBlock {
        len: 1,
        q: q.clone(),
        a: Decimal::ONE,
        b: if MOMENTS { Decimal::ONE } else { Decimal::ZERO },
        d: if MOMENTS {
            Decimal::from(2)
        } else {
            Decimal::ZERO
        },
    };
    while n != 0 {
        if n & 1 != 0 {
            acc = Some(match acc {
                Some(a) => exact_concat::<MOMENTS>(&mut cx, &a, &blk)?,
                None => ExactBlock {
                    len: blk.len,
                    q: blk.q.clone(),
                    a: blk.a.clone(),
                    b: blk.b.clone(),
                    d: blk.d.clone(),
                },
            });
        }
        n >>= 1;
        if n != 0 {
            blk = exact_concat::<MOMENTS>(&mut cx, &blk, &blk)?;
        }
    }
    acc.ok_or(ConversionError::Invalid)
}

/// Nonnegative discount-factor sums for `n` unit payments at `v = 1 / (1 + r)`:
/// `p = v^n`, `s0 = Σ v^t`, `s1 = Σ t v^t`, `t2 = Σ t(t+1) v^t`.
struct DiscountBlock {
    /// Block length in periods.
    len: u64,
    /// `v^len`.
    p: Decimal,
    /// Unweighted present-value sum.
    s0: Decimal,
    /// First-moment present-value sum (when `MOMENTS`).
    s1: Decimal,
    /// Second factorial-moment present-value sum (when `MOMENTS`).
    t2: Decimal,
}

/// Concatenate two nonnegative discount blocks in one directed workspace.
fn discount_concat<const MOMENTS: bool>(
    cx: &mut Context,
    a: &DiscountBlock,
    b: &DiscountBlock,
) -> DiscountBlock {
    let p = cx.mul(&a.p, &b.p);
    let ps0 = cx.mul(&a.p, &b.s0);
    let s0 = cx.add(&a.s0, &ps0);
    let (s1, t2) = if MOMENTS {
        let len_a = u128::from(a.len);
        let k1 = Decimal::from(len_a);
        let k2 = Decimal::from(len_a * 2);
        let k12 = Decimal::from(len_a * (len_a + 1));
        let shift1 = cx.mul(&k1, &b.s0);
        let inner1 = cx.add(&b.s1, &shift1);
        let scaled1 = cx.mul(&a.p, &inner1);
        let s1 = cx.add(&a.s1, &scaled1);
        let shift2a = cx.mul(&k2, &b.s1);
        let shift2b = cx.mul(&k12, &b.s0);
        let inner2 = cx.add(&b.t2, &shift2a);
        let inner2 = cx.add(&inner2, &shift2b);
        let scaled2 = cx.mul(&a.p, &inner2);
        let t2 = cx.add(&a.t2, &scaled2);
        (s1, t2)
    } else {
        (Decimal::ZERO, Decimal::ZERO)
    };
    DiscountBlock {
        len: a.len + b.len,
        p,
        s0,
        s1,
        t2,
    }
}

/// Evaluate outward-rounded discount-factor moments in `O(log n)` steps.
fn discount_moments<const MOMENTS: bool>(
    v: &Decimal,
    v_strict: bool,
    mut n: u32,
    prec: usize,
    mode: Rounding,
) -> (DiscountBlock, bool, Status) {
    let mut cx = workspace(prec, mode);
    let mut acc: Option<DiscountBlock> = None;
    let mut blk = DiscountBlock {
        len: 1,
        p: v.clone(),
        s0: v.clone(),
        s1: if MOMENTS { v.clone() } else { Decimal::ZERO },
        t2: if MOMENTS {
            cx.mul(v, &Decimal::from(2))
        } else {
            Decimal::ZERO
        },
    };
    while n != 0 {
        if n & 1 != 0 {
            acc = Some(match acc {
                Some(a) => discount_concat::<MOMENTS>(&mut cx, &a, &blk),
                None => DiscountBlock {
                    len: blk.len,
                    p: blk.p.clone(),
                    s0: blk.s0.clone(),
                    s1: blk.s1.clone(),
                    t2: blk.t2.clone(),
                },
            });
        }
        n >>= 1;
        if n != 0 {
            blk = discount_concat::<MOMENTS>(&mut cx, &blk, &blk);
        }
    }
    let flags = cx.status();
    let block = acc.unwrap_or(DiscountBlock {
        len: 0,
        p: Decimal::ONE,
        s0: Decimal::ZERO,
        s1: Decimal::ZERO,
        t2: Decimal::ZERO,
    });
    (block, v_strict || flags.contains(Status::INEXACT), flags)
}

/// Nonnegative complement sums for `n` unit payments at `v = 1 / (1 + r)`:
/// `p = v^n`, `s0 = Σ v^t`, `g1 = Σ (n - t) v^t`, `g2 = Σ (n(n+1) - t(t+1)) v^t`.
struct GapBlock {
    /// Block length in periods.
    len: u64,
    /// `v^len`.
    p: Decimal,
    /// Unweighted present-value sum.
    s0: Decimal,
    /// Complement first-moment sum.
    g1: Decimal,
    /// Complement second factorial-moment sum.
    g2: Decimal,
}

/// Concatenate two nonnegative complement blocks in one directed workspace.
fn gap_concat(cx: &mut Context, a: &GapBlock, b: &GapBlock) -> GapBlock {
    let la = u128::from(a.len);
    let lb = u128::from(b.len);
    let p = cx.mul(&a.p, &b.p);
    let ps0 = cx.mul(&a.p, &b.s0);
    let s0 = cx.add(&a.s0, &ps0);
    let lb_dec = Decimal::from(lb);
    let g1_shift = cx.mul(&lb_dec, &a.s0);
    let g1_tail = cx.mul(&a.p, &b.g1);
    let g1 = cx.add(&a.g1, &g1_shift);
    let g1 = cx.add(&g1, &g1_tail);
    let k_s0 = Decimal::from(lb * (2 * la + lb + 1));
    let k_g1 = Decimal::from(2 * la);
    let g2_shift = cx.mul(&k_s0, &a.s0);
    let g2_mid = cx.mul(&k_g1, &b.g1);
    let g2_inner = cx.add(&b.g2, &g2_mid);
    let g2_tail = cx.mul(&a.p, &g2_inner);
    let g2 = cx.add(&a.g2, &g2_shift);
    let g2 = cx.add(&g2, &g2_tail);
    GapBlock {
        len: a.len + b.len,
        p,
        s0,
        g1,
        g2,
    }
}

/// Evaluate outward-rounded complement moment sums in `O(log n)` steps.
fn gap_moments(
    v: &Decimal,
    v_strict: bool,
    mut n: u32,
    prec: usize,
    mode: Rounding,
) -> (GapBlock, bool, Status) {
    let mut cx = workspace(prec, mode);
    let mut acc: Option<GapBlock> = None;
    let mut blk = GapBlock {
        len: 1,
        p: v.clone(),
        s0: v.clone(),
        g1: Decimal::ZERO,
        g2: Decimal::ZERO,
    };
    while n != 0 {
        if n & 1 != 0 {
            acc = Some(match acc {
                Some(a) => gap_concat(&mut cx, &a, &blk),
                None => GapBlock {
                    len: blk.len,
                    p: blk.p.clone(),
                    s0: blk.s0.clone(),
                    g1: blk.g1.clone(),
                    g2: blk.g2.clone(),
                },
            });
        }
        n >>= 1;
        if n != 0 {
            blk = gap_concat(&mut cx, &blk, &blk);
        }
    }
    let flags = cx.status();
    let block = acc.unwrap_or(GapBlock {
        len: 0,
        p: Decimal::ONE,
        s0: Decimal::ZERO,
        g1: Decimal::ZERO,
        g2: Decimal::ZERO,
    });
    (block, v_strict || flags.contains(Status::INEXACT), flags)
}

/// Directed difference `a - b` in one workspace.
fn sub_directed(
    a: &Decimal,
    a_strict: bool,
    b: &Decimal,
    b_strict: bool,
    p: usize,
    mode: Rounding,
) -> (Decimal, bool, Status) {
    let mut cx = workspace(p, mode);
    let val = cx.sub(a, b);
    let flags = cx.status();
    (
        val,
        a_strict || b_strict || flags.contains(Status::INEXACT),
        flags,
    )
}

/// Raise `v` to `n` in one directed workspace.
fn pow_directed(
    v: &Decimal,
    v_strict: bool,
    mut n: u32,
    prec: usize,
    mode: Rounding,
) -> (Decimal, bool, Status) {
    let mut cx = workspace(prec, mode);
    let mut base = v.clone();
    let mut out = Decimal::ONE;
    while n != 0 {
        if n & 1 != 0 {
            out = cx.mul(&out, &base);
        }
        n >>= 1;
        if n != 0 {
            base = cx.mul(&base, &base);
        }
    }
    let flags = cx.status();
    (out, v_strict || flags.contains(Status::INEXACT), flags)
}

/// Directed bounds on `q = 1 + rate` and `v = 1 / q`.
struct Factors {
    /// Lower bound on `1 + rate`.
    q_lo: Decimal,
    /// Whether `q_lo < 1 + rate` strictly.
    q_lo_strict: bool,
    /// Upper bound on `1 + rate`.
    q_hi: Decimal,
    /// Whether `1 + rate < q_hi` strictly.
    q_hi_strict: bool,
    /// Lower bound on `1 / (1 + rate)`.
    v_lo: Decimal,
    /// Whether `v_lo < 1 / (1 + rate)` strictly.
    v_lo_strict: bool,
    /// Upper bound on `1 / (1 + rate)`.
    v_hi: Decimal,
    /// Whether `1 / (1 + rate) < v_hi` strictly.
    v_hi_strict: bool,
}

/// Compute directed bounds for `q = 1 + rate` and `v = 1 / q`. Returns
/// `Ok(None)` when `q_lo` rounded down to zero and precision should increase.
fn rate_factors(
    rate: &Decimal,
    exact_q: Option<&Decimal>,
    p: usize,
) -> Result<Option<Factors>, ConversionError> {
    let (q_lo, q_lo_strict, dl_flags) = if let Some(q) = exact_q {
        (q.clone(), false, Status::EMPTY)
    } else {
        let mut cx = workspace(p, Rounding::Floor);
        let q = cx.add(&Decimal::ONE, rate);
        let flags = cx.status();
        (q, flags.contains(Status::INEXACT), flags)
    };
    let (q_hi, q_hi_strict, dh_flags) = if let Some(q) = exact_q {
        (q.clone(), false, Status::EMPTY)
    } else {
        let mut cx = workspace(p, Rounding::Ceiling);
        let q = cx.add(&Decimal::ONE, rate);
        let flags = cx.status();
        (q, flags.contains(Status::INEXACT), flags)
    };
    if (dl_flags | dh_flags).contains(Status::INSUFFICIENT_STORAGE) {
        return Err(ConversionError::Range);
    }
    if q_lo.is_zero() || !q_lo.is_finite() || !q_hi.is_finite() {
        return if exact_q.is_some() {
            Err(ConversionError::Range)
        } else {
            Ok(None)
        };
    }
    let mut lo_cx = workspace(p, Rounding::Floor);
    let v_lo = lo_cx.div(&Decimal::ONE, &q_hi);
    let v_lo_strict = q_hi_strict || lo_cx.status().contains(Status::INEXACT);

    let mut hi_cx = workspace(p, Rounding::Ceiling);
    let v_hi = hi_cx.div(&Decimal::ONE, &q_lo);
    let v_hi_strict = q_lo_strict || hi_cx.status().contains(Status::INEXACT);
    if (lo_cx.status() | hi_cx.status()).contains(Status::INSUFFICIENT_STORAGE)
        || !v_lo.is_finite()
        || !v_hi.is_finite()
    {
        return Err(ConversionError::Range);
    }
    Ok(Some(Factors {
        q_lo,
        q_lo_strict,
        q_hi,
        q_hi_strict,
        v_lo,
        v_lo_strict,
        v_hi,
        v_hi_strict,
    }))
}

/// Exact `1 + rate` when it fits `limit` digits, or always when `rate` is near `-1`.
fn maybe_exact_q(rate: &Decimal, limit: u64) -> Option<Decimal> {
    let span = align_span(rate, &Decimal::ONE);
    if (span <= u128::from(limit) || (rate.is_sign_negative() && rate.adjusted() == -1))
        && u64::try_from(span).ok().is_some_and(fits)
    {
        growth(rate).ok()
    } else {
        None
    }
}

/// Compute `face * r == coupon` exactly when the product fits the allocator.
fn is_par(face: &Decimal, coupon: &Decimal, rate: &Decimal) -> bool {
    let digits = (face.precision() as u128).saturating_add(rate.precision() as u128);
    if u64::try_from(digits).ok().is_none_or(|d| !fits(d)) {
        return false;
    }
    let mut exact = Context::UNLIMITED;
    let fr = exact.mul(face, rate);
    fr.is_finite()
        && !exact
            .status()
            .intersects(Status::INSUFFICIENT_STORAGE | Status::OVERFLOW | Status::INEXACT)
        && fr == *coupon
}

/// Sum `n` for `1..=n` in `u128` without overflow for any `n: u32`.
const fn tri(n: u32) -> u128 {
    let n = n as u64;
    let (a, b) = if n.is_multiple_of(2) {
        (n / 2, n + 1)
    } else {
        (n, n.div_ceil(2))
    };
    (a as u128) * (b as u128)
}

/// Sum `t * (t + 1)` for `1..=n` in `u128` without overflow for any `n: u32`.
const fn sum_t_t1(n: u32) -> u128 {
    let (mut a, mut b, mut c) = (n as u64, n as u64 + 1, n as u64 + 2);
    if a.is_multiple_of(3) {
        a /= 3;
    } else if b.is_multiple_of(3) {
        b /= 3;
    } else {
        c /= 3;
    }
    (a as u128) * (b as u128) * (c as u128)
}

/// Divide `num` by `den` using a fresh copy of `cx` and merge status flags.
fn divide_into(cx: &mut Context, num: &Decimal, den: &Decimal) -> Result<Decimal, ConversionError> {
    let mut local = *cx;
    local.clear_status();
    let value = local.div(num, den);
    finish(cx, &local, value)
}

/// Round `val` using a fresh copy of `cx` and merge status flags.
fn round_into(cx: &mut Context, val: &Decimal) -> Result<Decimal, ConversionError> {
    divide_into(cx, val, &Decimal::ONE)
}

/// Directed endpoint paired with whether earlier rounding made it strict.
type DirectedBound = (Decimal, bool);

/// Compute `lo` / `hi` for a bond's price at `v` (directed), optionally omitting
/// the first coupon payment.
fn directed_price(
    bond: &FixedCouponBond,
    skip_first: bool,
    v: &Decimal,
    v_strict: bool,
    p: usize,
    mode: Rounding,
) -> (Decimal, bool, Status) {
    let mut cx = workspace(p, mode);
    if bond.coupon.is_zero() || (skip_first && bond.periods == 1) {
        let (vn, vn_strict, flags) = pow_directed(v, v_strict, bond.periods, p, mode);
        if flags.contains(Status::INSUFFICIENT_STORAGE) {
            return (Decimal::NAN, true, flags);
        }
        let val = cx.mul(&bond.face, &vn);
        let out_flags = flags | cx.status();
        return (
            val,
            vn_strict || cx.status().contains(Status::INEXACT),
            out_flags,
        );
    }
    let count = if skip_first {
        bond.periods - 1
    } else {
        bond.periods
    };
    let (blk, b_strict, flags) = discount_moments::<false>(v, v_strict, count, p, mode);
    if flags.contains(Status::INSUFFICIENT_STORAGE) {
        return (Decimal::NAN, true, flags);
    }
    let cs = cx.mul(&bond.coupon, &blk.s0);
    let fp = cx.mul(&bond.face, &blk.p);
    let mut val = cx.add(&cs, &fp);
    if skip_first {
        val = cx.mul(&val, v);
    }
    let out_flags = flags | cx.status();
    (
        val,
        b_strict || cx.status().contains(Status::INEXACT),
        out_flags,
    )
}

/// Compute `lo` / `hi` for `(P, B_pv, D_pv)` at `v` (directed) when `coupon > 0`.
fn directed_moments(
    bond: &FixedCouponBond,
    v: &Decimal,
    v_strict: bool,
    p: usize,
    mode: Rounding,
) -> (DirectedBound, DirectedBound, DirectedBound, Status) {
    let (blk, b_strict, flags) = discount_moments::<true>(v, v_strict, bond.periods, p, mode);
    if flags.contains(Status::INSUFFICIENT_STORAGE) {
        return (
            (Decimal::NAN, true),
            (Decimal::NAN, true),
            (Decimal::NAN, true),
            flags,
        );
    }
    let mut cx = workspace(p, mode);
    let n = u128::from(bond.periods);
    let n_dec = Decimal::from(n);
    let nn1_dec = Decimal::from(n * (n + 1));

    let fp = cx.mul(&bond.face, &blk.p);
    let cs0 = cx.mul(&bond.coupon, &blk.s0);
    let total = cx.add(&cs0, &fp);
    let t_flags = cx.status();

    cx.clear_status();
    let nfp = cx.mul(&fp, &n_dec);
    let cs1 = cx.mul(&bond.coupon, &blk.s1);
    let first = cx.add(&cs1, &nfp);
    let f_flags = cx.status();

    cx.clear_status();
    let nn1fp = cx.mul(&fp, &nn1_dec);
    let ct2 = cx.mul(&bond.coupon, &blk.t2);
    let second = cx.add(&ct2, &nn1fp);
    let s_flags = cx.status();

    let all_flags = flags | t_flags | f_flags | s_flags;
    let base_strict = b_strict || t_flags.contains(Status::INEXACT);
    (
        (total, base_strict),
        (first, base_strict || f_flags.contains(Status::INEXACT)),
        (second, base_strict || s_flags.contains(Status::INEXACT)),
        all_flags,
    )
}

/// Directed quotient `num / den` for nonnegative intervals.
fn div_directed(
    num: &Decimal,
    num_strict: bool,
    den: &Decimal,
    den_strict: bool,
    p: usize,
    mode: Rounding,
) -> (Decimal, bool, Status) {
    let mut cx = workspace(p, mode);
    let val = cx.div(num, den);
    let flags = cx.status();
    (
        val,
        num_strict || den_strict || flags.contains(Status::INEXACT),
        flags,
    )
}

/// Directed product `a * b` for nonnegative values.
fn mul_directed(
    a: &Decimal,
    a_strict: bool,
    b: &Decimal,
    b_strict: bool,
    p: usize,
    mode: Rounding,
) -> (Decimal, bool, Status) {
    let mut cx = workspace(p, mode);
    let val = cx.mul(a, b);
    let flags = cx.status();
    (
        val,
        a_strict || b_strict || flags.contains(Status::INEXACT),
        flags,
    )
}

/// Directed interval tracking whether rounding or inputs made each endpoint strict.
#[derive(Clone)]
struct StrictIv {
    /// Lower endpoint.
    lo: Decimal,
    /// Whether `lo < x` strictly.
    lo_s: bool,
    /// Upper endpoint.
    hi: Decimal,
    /// Whether `x < hi` strictly.
    hi_s: bool,
}

impl StrictIv {
    /// Exact point interval `[x, x]`.
    fn exact(x: Decimal) -> Self {
        Self {
            lo: x.clone(),
            lo_s: false,
            hi: x,
            hi_s: false,
        }
    }

    /// True only for exact `[0, 0]`.
    const fn is_zero_exact(&self) -> bool {
        self.lo.is_zero() && self.hi.is_zero() && !self.lo_s && !self.hi_s
    }

    /// True when both endpoints are finite.
    const fn is_finite(&self) -> bool {
        self.lo.is_finite() && self.hi.is_finite()
    }

    /// Negate interval `[-hi, -lo]`, preserving strictness.
    fn negate(&self) -> Self {
        Self {
            lo: -self.hi.clone(),
            lo_s: self.hi_s,
            hi: -self.lo.clone(),
            hi_s: self.lo_s,
        }
    }

    /// Directed sum `[lo, hi]`.
    fn add(&self, b: &Self, p: usize) -> (Self, Status) {
        let mut lcx = workspace(p, Rounding::Floor);
        let lo = lcx.add(&self.lo, &b.lo);
        let lo_s = self.lo_s || b.lo_s || lcx.status().contains(Status::INEXACT);
        let mut hcx = workspace(p, Rounding::Ceiling);
        let hi = hcx.add(&self.hi, &b.hi);
        let hi_s = self.hi_s || b.hi_s || hcx.status().contains(Status::INEXACT);
        (Self { lo, lo_s, hi, hi_s }, lcx.status() | hcx.status())
    }

    /// Directed difference `[lo, hi]`.
    fn sub(&self, b: &Self, p: usize) -> (Self, Status) {
        let (lo, lo_s, lf) = sub_directed(&self.lo, self.lo_s, &b.hi, b.hi_s, p, Rounding::Floor);
        let (hi, hi_s, hf) = sub_directed(&self.hi, self.hi_s, &b.lo, b.lo_s, p, Rounding::Ceiling);
        (Self { lo, lo_s, hi, hi_s }, lf | hf)
    }

    /// Directed product for one endpoint pair when `y >= 0`.
    fn mul_edge_pos(
        x: &Decimal,
        xs: bool,
        y: &Decimal,
        ys: bool,
        p: usize,
        mode: Rounding,
    ) -> (Decimal, bool, Status) {
        if (x.is_zero() && !xs) || (y.is_zero() && !ys) {
            return (Decimal::ZERO, false, Status::EMPTY);
        }
        mul_directed(x, xs, y, ys, p, mode)
    }

    /// Directed product assuming `b >= 0` (if `b.lo == 0 && b.lo_s`, then `b > 0`).
    fn mul_pos(&self, b: &Self, p: usize) -> (Self, Status) {
        if self.is_zero_exact() || b.is_zero_exact() {
            return (Self::exact(Decimal::ZERO), Status::EMPTY);
        }
        if !self.lo.is_sign_negative() || self.lo.is_zero() {
            let (lo, lo_s, lf) =
                Self::mul_edge_pos(&self.lo, self.lo_s, &b.lo, b.lo_s, p, Rounding::Floor);
            let (hi, hi_s, hf) =
                Self::mul_edge_pos(&self.hi, self.hi_s, &b.hi, b.hi_s, p, Rounding::Ceiling);
            (Self { lo, lo_s, hi, hi_s }, lf | hf)
        } else if self.hi.is_sign_negative() || self.hi.is_zero() {
            let (lo, lo_s, lf) =
                Self::mul_edge_pos(&self.lo, self.lo_s, &b.hi, b.hi_s, p, Rounding::Floor);
            let (hi, hi_s, hf) =
                Self::mul_edge_pos(&self.hi, self.hi_s, &b.lo, b.lo_s, p, Rounding::Ceiling);
            (Self { lo, lo_s, hi, hi_s }, lf | hf)
        } else {
            let (lo, lo_s, lf) =
                Self::mul_edge_pos(&self.lo, self.lo_s, &b.hi, b.hi_s, p, Rounding::Floor);
            let (hi, hi_s, hf) =
                Self::mul_edge_pos(&self.hi, self.hi_s, &b.hi, b.hi_s, p, Rounding::Ceiling);
            (Self { lo, lo_s, hi, hi_s }, lf | hf)
        }
    }

    /// General sign-aware directed product reduced to `mul_pos`.
    fn mul(&self, b: &Self, p: usize) -> (Self, Status) {
        if !b.lo.is_sign_negative() || b.lo.is_zero() {
            self.mul_pos(b, p)
        } else if b.hi.is_sign_negative() || b.hi.is_zero() {
            self.negate().mul_pos(&b.negate(), p)
        } else {
            let pos = Self {
                lo: Decimal::ZERO,
                lo_s: false,
                hi: b.hi.clone(),
                hi_s: b.hi_s,
            };
            let neg_mag = Self {
                lo: Decimal::ZERO,
                lo_s: false,
                hi: -b.lo.clone(),
                hi_s: b.lo_s,
            };
            let (p_iv, pf) = self.mul_pos(&pos, p);
            let (n_iv, nf) = self.negate().mul_pos(&neg_mag, p);
            let (lo, lo_s) = if n_iv.lo < p_iv.lo {
                (n_iv.lo, n_iv.lo_s)
            } else if p_iv.lo < n_iv.lo {
                (p_iv.lo, p_iv.lo_s)
            } else {
                (p_iv.lo, p_iv.lo_s && n_iv.lo_s)
            };
            let (hi, hi_s) = if n_iv.hi > p_iv.hi {
                (n_iv.hi, n_iv.hi_s)
            } else if p_iv.hi > n_iv.hi {
                (p_iv.hi, p_iv.hi_s)
            } else {
                (p_iv.hi, p_iv.hi_s && n_iv.hi_s)
            };
            (Self { lo, lo_s, hi, hi_s }, pf | nf)
        }
    }

    /// Directed quotient assuming `b.lo > 0`.
    fn div_pos(&self, b: &Self, p: usize) -> (Self, Status) {
        let (lo, lo_s, lf) = if self.lo.is_zero() && !self.lo_s {
            (Decimal::ZERO, false, Status::EMPTY)
        } else if !self.lo.is_sign_negative() || self.lo.is_zero() {
            div_directed(&self.lo, self.lo_s, &b.hi, b.hi_s, p, Rounding::Floor)
        } else {
            div_directed(&self.lo, self.lo_s, &b.lo, b.lo_s, p, Rounding::Floor)
        };
        let (hi, hi_s, hf) = if self.hi.is_zero() && !self.hi_s {
            (Decimal::ZERO, false, Status::EMPTY)
        } else if !self.hi.is_sign_negative() || self.hi.is_zero() {
            div_directed(&self.hi, self.hi_s, &b.lo, b.lo_s, p, Rounding::Ceiling)
        } else {
            div_directed(&self.hi, self.hi_s, &b.hi, b.hi_s, p, Rounding::Ceiling)
        };
        (Self { lo, lo_s, hi, hi_s }, lf | hf)
    }
}

/// Perpetuity-offset decomposition pieces for `r > 0`, `C > 0`, `n >= 2`.
struct PerpPrice {
    /// Enclosed `E = F - C / r` (exact zero when `par`).
    excess: StrictIv,
    /// Enclosed `P = base + E * v^n` (`base = C / (r * q)` when `skip_first`).
    price: StrictIv,
}

/// Evaluate `P = base + (F - C / r) * v^n` for `r > 0`, `C > 0`, `n >= 2`.
fn perp_price_iv(
    bond: &FixedCouponBond,
    rate: &Decimal,
    skip_first: bool,
    par: bool,
    f: &Factors,
    vn: &StrictIv,
    p: usize,
) -> Result<PerpPrice, ConversionError> {
    let r_iv = StrictIv::exact(rate.clone());
    let c_iv = StrictIv::exact(bond.coupon.clone());
    let f_iv = StrictIv::exact(bond.face.clone());
    let (c_over_r, f1) = c_iv.div_pos(&r_iv, p);
    let (excess, f2) = if par {
        (StrictIv::exact(Decimal::ZERO), Status::EMPTY)
    } else {
        f_iv.sub(&c_over_r, p)
    };
    let (base, f3) = if skip_first {
        let q_iv = StrictIv {
            lo: f.q_lo.clone(),
            lo_s: f.q_lo_strict,
            hi: f.q_hi.clone(),
            hi_s: f.q_hi_strict,
        };
        c_over_r.div_pos(&q_iv, p)
    } else {
        (c_over_r, Status::EMPTY)
    };
    let (offset, f4) = excess.mul_pos(vn, p);
    let (price, f5) = base.add(&offset, p);
    if (f1 | f2 | f3 | f4 | f5).contains(Status::INSUFFICIENT_STORAGE) {
        return Err(ConversionError::Range);
    }
    Ok(PerpPrice { excess, price })
}

/// Resolve one measure into `slot` when its directed interval decides rounding.
fn try_resolve(
    cx: &mut Context,
    slot: &mut Option<Decimal>,
    lo: &Decimal,
    lo_strict: bool,
    hi: &Decimal,
    hi_strict: bool,
) -> Result<(), ConversionError> {
    if slot.is_some() {
        return Ok(());
    }
    if lo == hi && !lo_strict && !hi_strict {
        *slot = Some(round_into(cx, lo)?);
        return Ok(());
    }
    let mut local = *cx;
    local.clear_status();
    if let Some(value) = decide_bounds(&mut local, lo, lo_strict, hi, hi_strict) {
        *slot = Some(finish(cx, &local, value)?);
    }
    Ok(())
}

/// Starting working precision for a bond evaluation.
fn start_precision(cx: &Context) -> Option<usize> {
    let p = cx
        .precision()
        .saturating_add(16)
        .min(Context::MAX_PRECISION);
    fits(p as u64).then_some(p)
}

impl FixedCouponBond {
    /// Construct from positive face value, nonnegative cash coupon per
    /// period and the count of remaining payments. The coupon is an amount
    /// in the same currency as the face value.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite or invalid amounts and zero remaining periods.
    pub fn new(face: Decimal, coupon: Decimal, periods: u32) -> Result<Self, ConversionError> {
        if !face.is_finite() || !coupon.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if face <= Decimal::ZERO || coupon < Decimal::ZERO || periods == 0 {
            return Err(ConversionError::Invalid);
        }
        let coupon = if coupon.is_zero() {
            Decimal::ZERO
        } else {
            coupon
        };
        Ok(Self {
            face,
            coupon,
            periods,
        })
    }

    /// Face value due at maturity.
    pub(super) const fn face(&self) -> &Decimal {
        &self.face
    }

    /// Price at a periodic yield greater than −1. The caller's context
    /// rounds the final result and accumulates the division flags.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite or invalid yields. Returns `Range` if the exact
    /// work or final result exceeds the allocator or exponent limits and
    /// `Inexact` for a repeating price in an exact context.
    pub fn price(&self, rate: &Decimal, cx: &mut Context) -> Result<Decimal, ConversionError> {
        self.price_with(rate, false, cx)
    }

    /// Price a bond while optionally excluding the upcoming coupon payment.
    pub(super) fn price_with(
        &self,
        rate: &Decimal,
        skip_first: bool,
        cx: &mut Context,
    ) -> Result<Decimal, ConversionError> {
        if !rate.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if *rate <= -Decimal::ONE {
            return Err(ConversionError::Invalid);
        }
        if rate.is_zero() {
            let mut work = Context::UNLIMITED;
            let count = if skip_first {
                self.periods - 1
            } else {
                self.periods
            };
            let fc_span = align_span(&self.face, &self.coupon);
            let total = if self.coupon.is_zero() || count == 0 {
                self.face.clone()
            } else if cx.is_exact()
                || (fc_span <= direct_digits(cx) as u128
                    && u64::try_from(fc_span).ok().is_some_and(fits))
            {
                let coupons = exact_mul(&mut work, &self.coupon, &Decimal::from(count))?;
                exact_add(&mut work, &self.face, &coupons)?
            } else {
                let mut local = *cx;
                local.clear_status();
                let value = local.fma(&self.coupon, &Decimal::from(count), &self.face);
                return finish(cx, &local, value);
            };
            return round_into(cx, &total);
        }
        if !skip_first && !self.coupon.is_zero() && is_par(&self.face, &self.coupon, rate) {
            return round_into(cx, &self.face);
        }
        let limit = direct_digits(cx);
        if let Some(res) = self.price_exact(rate, skip_first, limit, cx) {
            return res;
        }
        if cx.is_exact() {
            cx.raise(Status::INSUFFICIENT_STORAGE);
            return Err(ConversionError::Range);
        }
        self.price_interval(rate, skip_first, cx)
    }

    /// Exact `O(log n)` bond price with common denominator `q^periods`.
    fn price_exact(
        &self,
        rate: &Decimal,
        skip_first: bool,
        limit: u64,
        cx: &mut Context,
    ) -> Option<Result<Decimal, ConversionError>> {
        let span = align_span(rate, &Decimal::ONE);
        if span > u128::from(limit) || u64::try_from(span).ok().is_none_or(|d| !fits(d)) {
            return None;
        }
        let q = growth(rate).ok()?;
        let q_coeff = q.clone().into_coefficient();
        if !power_within(&q_coeff, self.periods, limit) {
            return None;
        }
        let exp_digits = q
            .exponent()
            .unsigned_abs()
            .checked_mul(u64::from(self.periods))?;
        if exp_digits > limit || !fits(exp_digits) {
            return None;
        }
        let pow_exp = q.exponent().checked_mul(i64::from(self.periods))?;
        if !self.coupon.is_zero() {
            let fc_span = align_span(&self.face, &self.coupon);
            if fc_span > u128::from(limit) || u64::try_from(fc_span).ok().is_none_or(|d| !fits(d)) {
                return None;
            }
        }
        let mut work = Context::UNLIMITED;
        let (total, denominator) = if self.coupon.is_zero() || (skip_first && self.periods == 1) {
            let den = wide_decimal(false, q_coeff.pow(self.periods as usize), pow_exp)?;
            (self.face.clone(), den)
        } else {
            let count = if skip_first {
                self.periods - 1
            } else {
                self.periods
            };
            let blk = exact_moments::<false>(&q, count).ok()?;
            let coupons = exact_mul(&mut work, &self.coupon, &blk.a).ok()?;
            let total = exact_add(&mut work, &coupons, &self.face).ok()?;
            let den = if skip_first {
                exact_mul(&mut work, &blk.q, &q).ok()?
            } else {
                blk.q
            };
            (total, den)
        };
        Some(divide_into(cx, &total, &denominator))
    }

    /// Outward-rounded `O(log n)` bond price refinement loop.
    fn price_interval(
        &self,
        rate: &Decimal,
        skip_first: bool,
        cx: &mut Context,
    ) -> Result<Decimal, ConversionError> {
        let limit = direct_digits(cx);
        let exact_q = maybe_exact_q(rate, limit);
        let Some(mut p) = start_precision(cx) else {
            cx.raise(Status::INSUFFICIENT_STORAGE);
            return Err(ConversionError::Range);
        };
        let use_perp = !rate.is_sign_negative()
            && !rate.is_zero()
            && !self.coupon.is_zero()
            && self.periods >= 2;
        let par = use_perp && is_par(&self.face, &self.coupon, rate);
        let mut tried_budget = 0u64;
        loop {
            let Some(f) = rate_factors(rate, exact_q.as_ref(), p)? else {
                let Some(next) = finer(p) else {
                    cx.raise(Status::INSUFFICIENT_STORAGE);
                    return Err(ConversionError::Range);
                };
                p = next;
                continue;
            };
            if use_perp {
                let (vn_lo, vn_lo_s, vlf) =
                    pow_directed(&f.v_lo, f.v_lo_strict, self.periods, p, Rounding::Floor);
                let (vn_hi, vn_hi_s, vhf) =
                    pow_directed(&f.v_hi, f.v_hi_strict, self.periods, p, Rounding::Ceiling);
                if (vlf | vhf).contains(Status::INSUFFICIENT_STORAGE) {
                    cx.raise(Status::INSUFFICIENT_STORAGE);
                    return Err(ConversionError::Range);
                }
                if vn_hi.is_finite() && vn_hi < Decimal::new(5, 1) {
                    let vn = StrictIv {
                        lo: vn_lo,
                        lo_s: vn_lo_s,
                        hi: vn_hi,
                        hi_s: vn_hi_s,
                    };
                    let pp = match perp_price_iv(self, rate, skip_first, par, &f, &vn, p) {
                        Ok(pp) => pp,
                        Err(e) => {
                            cx.raise(Status::INSUFFICIENT_STORAGE);
                            return Err(e);
                        }
                    };
                    if pp.price.is_finite() {
                        let mut slot = None;
                        try_resolve(
                            cx,
                            &mut slot,
                            &pp.price.lo,
                            pp.price.lo_s,
                            &pp.price.hi,
                            pp.price.hi_s,
                        )?;
                        if let Some(value) = slot {
                            return Ok(value);
                        }
                    }
                }
            }
            let (lo, lo_strict, lo_flags) =
                directed_price(self, skip_first, &f.v_lo, f.v_lo_strict, p, Rounding::Floor);
            let (hi, hi_strict, hi_flags) = directed_price(
                self,
                skip_first,
                &f.v_hi,
                f.v_hi_strict,
                p,
                Rounding::Ceiling,
            );
            if (lo_flags | hi_flags).contains(Status::INSUFFICIENT_STORAGE) {
                cx.raise(Status::INSUFFICIENT_STORAGE);
                return Err(ConversionError::Range);
            }
            let mut slot = None;
            try_resolve(cx, &mut slot, &lo, lo_strict, &hi, hi_strict)?;
            if let Some(value) = slot {
                return Ok(value);
            }
            if !lo.is_finite() || !hi.is_finite() {
                cx.raise(Status::INSUFFICIENT_STORAGE);
                return Err(ConversionError::Range);
            }
            let budget = (p as u64).saturating_mul(4).max(100_000);
            if budget > tried_budget && align_span(rate, &Decimal::ONE) <= p as u128 {
                tried_budget = budget;
                if let Some(res) = self.price_exact(rate, skip_first, budget, cx) {
                    return res;
                }
            }
            let Some(next) = finer(p) else {
                cx.raise(Status::INSUFFICIENT_STORAGE);
                return Err(ConversionError::Range);
            };
            p = next;
        }
    }

    /// Price, Macaulay duration, modified duration and convexity. No
    /// intermediate rounding of the price enters the sensitivities.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite yields and yields at or below −1. Returns `Range`
    /// on allocator exhaustion or output overflow. A repeating result in an
    /// exact context gives `Inexact`.
    pub fn measures(
        &self,
        rate: &Decimal,
        cx: &mut Context,
    ) -> Result<BondMeasures, ConversionError> {
        if !rate.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if *rate <= -Decimal::ONE {
            return Err(ConversionError::Invalid);
        }
        let mut out = *cx;
        out.clear_status();
        let result = if rate.is_zero() {
            self.measures_zero(&mut out)
        } else if self.coupon.is_zero() {
            self.measures_zero_coupon(rate, &mut out)
        } else {
            let limit = direct_digits(&out);
            if let Some(res) = self.measures_exact(rate, limit, &mut out) {
                res
            } else if out.is_exact() {
                out.raise(Status::INSUFFICIENT_STORAGE);
                Err(ConversionError::Range)
            } else {
                self.measures_interval(rate, &mut out)
            }
        };
        match result {
            Ok(measures) => {
                cx.raise(out.status());
                Ok(measures)
            }
            Err(ConversionError::Range) => {
                if out.status().contains(Status::INSUFFICIENT_STORAGE) {
                    cx.raise(Status::INSUFFICIENT_STORAGE);
                } else if out.status().contains(Status::OVERFLOW) {
                    cx.raise(Status::OVERFLOW | Status::INEXACT | Status::ROUNDED);
                } else {
                    cx.raise(out.status());
                }
                Err(ConversionError::Range)
            }
            Err(err) => {
                cx.raise(out.status());
                Err(err)
            }
        }
    }

    /// Closed-form exact measures at zero yield for any `periods: u32`.
    fn measures_zero(&self, cx: &mut Context) -> Result<BondMeasures, ConversionError> {
        let mut work = Context::UNLIMITED;
        let n = u128::from(self.periods);
        let n_dec = Decimal::from(n);
        let nn1_dec = Decimal::from(n * (n + 1));
        if !self.coupon.is_zero() && !cx.is_exact() {
            let fc_span = align_span(&self.face, &self.coupon);
            if fc_span > direct_digits(cx) as u128
                || u64::try_from(fc_span).ok().is_none_or(|d| !fits(d))
            {
                return self.measures_zero_interval(cx);
            }
        }
        let (total, first, second) = if self.coupon.is_zero() {
            let total = self.face.clone();
            let first = exact_mul(&mut work, &self.face, &n_dec)?;
            let second = exact_mul(&mut work, &self.face, &nn1_dec)?;
            (total, first, second)
        } else {
            let s1 = Decimal::from(tri(self.periods));
            let s2 = Decimal::from(sum_t_t1(self.periods));
            let coupons = exact_mul(&mut work, &self.coupon, &n_dec)?;
            let total = exact_add(&mut work, &self.face, &coupons)?;
            let fn_term = exact_mul(&mut work, &self.face, &n_dec)?;
            let c1 = exact_mul(&mut work, &self.coupon, &s1)?;
            let first = exact_add(&mut work, &fn_term, &c1)?;
            let fnn1 = exact_mul(&mut work, &self.face, &nn1_dec)?;
            let c2 = exact_mul(&mut work, &self.coupon, &s2)?;
            let second = exact_add(&mut work, &fnn1, &c2)?;
            (total, first, second)
        };
        Ok(BondMeasures {
            price: round_into(cx, &total)?,
            macaulay_duration: divide_into(cx, &first, &total)?,
            modified_duration: divide_into(cx, &first, &total)?,
            convexity: divide_into(cx, &second, &total)?,
        })
    }

    /// Outward-rounded zero-yield measures when `face` and `coupon` span widely.
    fn measures_zero_interval(&self, cx: &mut Context) -> Result<BondMeasures, ConversionError> {
        let n = u128::from(self.periods);
        let n_dec = Decimal::from(n);
        let nn1_dec = Decimal::from(n * (n + 1));
        let mut local = *cx;
        local.clear_status();
        let raw_price = local.fma(&self.coupon, &n_dec, &self.face);
        let price = finish(cx, &local, raw_price)?;
        if self.periods == 1 {
            let one = round_into(cx, &Decimal::ONE)?;
            return Ok(BondMeasures {
                price,
                modified_duration: one.clone(),
                macaulay_duration: one,
                convexity: round_into(cx, &Decimal::from(2))?,
            });
        }
        let s1 = Decimal::from(tri(self.periods));
        let s2 = Decimal::from(sum_t_t1(self.periods));
        let (mut out_mac, mut out_conv) = (None, None);
        let use_gap = self.face.adjusted() > self.coupon.adjusted();
        let use_coupon_base = !use_gap;
        let t1 = if use_gap {
            Decimal::from(tri(self.periods - 1))
        } else {
            Decimal::ZERO
        };
        let t2 = if use_gap {
            Decimal::from(sum_t_t1(self.periods - 1).saturating_mul(2))
        } else {
            Decimal::ZERO
        };
        let two = Decimal::from(2);
        let three = Decimal::from(3);
        let n1_dec = Decimal::from(n - 1);
        let np1_dec = Decimal::from(n + 1);
        let np1_np2_dec = Decimal::from((n + 1) * (n + 2));
        let two_nm1_np1_dec = Decimal::from(2 * (n - 1) * (n + 1));
        let Some(mut p) = start_precision(cx) else {
            cx.raise(Status::INSUFFICIENT_STORAGE);
            return Err(ConversionError::Range);
        };
        loop {
            let eval = |mode: Rounding| {
                let mut w = workspace(p, mode);
                let total = w.fma(&self.coupon, &n_dec, &self.face);
                let t_strict = w.status().contains(Status::INEXACT);
                let t_flags = w.status();
                if use_gap {
                    w.clear_status();
                    let g1 = w.mul(&self.coupon, &t1);
                    let f_strict = w.status().contains(Status::INEXACT);
                    let f_flags = w.status();
                    w.clear_status();
                    let g2 = w.mul(&self.coupon, &t2);
                    let s_strict = w.status().contains(Status::INEXACT);
                    let s_flags = w.status();
                    return (
                        (total, t_strict),
                        (g1, f_strict),
                        (g2, s_strict),
                        t_flags | f_flags | s_flags,
                    );
                }
                if use_coupon_base {
                    w.clear_status();
                    let f1 = w.mul(&self.face, &n1_dec);
                    let f_strict = w.status().contains(Status::INEXACT);
                    let f_flags = w.status();
                    w.clear_status();
                    let f2 = w.mul(&self.face, &two_nm1_np1_dec);
                    let s_strict = w.status().contains(Status::INEXACT);
                    let s_flags = w.status();
                    return (
                        (total, t_strict),
                        (f1, f_strict),
                        (f2, s_strict),
                        t_flags | f_flags | s_flags,
                    );
                }
                w.clear_status();
                let fn_term = w.mul(&self.face, &n_dec);
                let c1 = w.mul(&self.coupon, &s1);
                let first = w.add(&fn_term, &c1);
                let f_strict = w.status().contains(Status::INEXACT);
                let f_flags = w.status();
                w.clear_status();
                let fnn1 = w.mul(&self.face, &nn1_dec);
                let c2 = w.mul(&self.coupon, &s2);
                let second = w.add(&fnn1, &c2);
                let s_strict = w.status().contains(Status::INEXACT);
                let s_flags = w.status();
                (
                    (total, t_strict),
                    (first, f_strict),
                    (second, s_strict),
                    t_flags | f_flags | s_flags,
                )
            };
            let ((p_lo, p_lo_s), (f_lo, f_lo_s), (s_lo, s_lo_s), lf) = eval(Rounding::Floor);
            let ((p_hi, p_hi_s), (f_hi, f_hi_s), (s_hi, s_hi_s), hf) = eval(Rounding::Ceiling);
            if (lf | hf).contains(Status::INSUFFICIENT_STORAGE)
                || p_lo.is_zero()
                || !p_lo.is_finite()
                || !p_hi.is_finite()
            {
                cx.raise(Status::INSUFFICIENT_STORAGE);
                return Err(ConversionError::Range);
            }
            if out_mac.is_none() {
                let (lo, lo_s, lf1) =
                    div_directed(&f_lo, f_lo_s, &p_hi, p_hi_s, p, Rounding::Floor);
                let (hi, hi_s, hf1) =
                    div_directed(&f_hi, f_hi_s, &p_lo, p_lo_s, p, Rounding::Ceiling);
                if (lf1 | hf1).contains(Status::INSUFFICIENT_STORAGE) {
                    cx.raise(Status::INSUFFICIENT_STORAGE);
                    return Err(ConversionError::Range);
                }
                if use_gap {
                    let (mlo, mlo_s, sf1) =
                        sub_directed(&n_dec, false, &hi, hi_s, p, Rounding::Floor);
                    let (mhi, mhi_s, sf2) =
                        sub_directed(&n_dec, false, &lo, lo_s, p, Rounding::Ceiling);
                    if (sf1 | sf2).contains(Status::INSUFFICIENT_STORAGE) {
                        cx.raise(Status::INSUFFICIENT_STORAGE);
                        return Err(ConversionError::Range);
                    }
                    try_resolve(cx, &mut out_mac, &mlo, mlo_s, &mhi, mhi_s)?;
                } else if use_coupon_base {
                    let (dlo, dlo_s, df1) =
                        div_directed(&lo, lo_s, &two, false, p, Rounding::Floor);
                    let (dhi, dhi_s, df2) =
                        div_directed(&hi, hi_s, &two, false, p, Rounding::Ceiling);
                    let (blo, blo_s, bf1) =
                        div_directed(&np1_dec, false, &two, false, p, Rounding::Floor);
                    let (bhi, bhi_s, bf2) =
                        div_directed(&np1_dec, false, &two, false, p, Rounding::Ceiling);
                    let mut lcx = workspace(p, Rounding::Floor);
                    let mlo = lcx.add(&blo, &dlo);
                    let mlo_s = blo_s || dlo_s || lcx.status().contains(Status::INEXACT);
                    let mut hcx = workspace(p, Rounding::Ceiling);
                    let mhi = hcx.add(&bhi, &dhi);
                    let mhi_s = bhi_s || dhi_s || hcx.status().contains(Status::INEXACT);
                    if (df1 | df2 | bf1 | bf2 | lcx.status() | hcx.status())
                        .contains(Status::INSUFFICIENT_STORAGE)
                    {
                        cx.raise(Status::INSUFFICIENT_STORAGE);
                        return Err(ConversionError::Range);
                    }
                    try_resolve(cx, &mut out_mac, &mlo, mlo_s, &mhi, mhi_s)?;
                } else {
                    try_resolve(cx, &mut out_mac, &lo, lo_s, &hi, hi_s)?;
                }
            }
            if out_conv.is_none() {
                let (lo, lo_s, lf1) =
                    div_directed(&s_lo, s_lo_s, &p_hi, p_hi_s, p, Rounding::Floor);
                let (hi, hi_s, hf1) =
                    div_directed(&s_hi, s_hi_s, &p_lo, p_lo_s, p, Rounding::Ceiling);
                if (lf1 | hf1).contains(Status::INSUFFICIENT_STORAGE) {
                    cx.raise(Status::INSUFFICIENT_STORAGE);
                    return Err(ConversionError::Range);
                }
                if use_gap {
                    let (clo, clo_s, sf1) =
                        sub_directed(&nn1_dec, false, &hi, hi_s, p, Rounding::Floor);
                    let (chi, chi_s, sf2) =
                        sub_directed(&nn1_dec, false, &lo, lo_s, p, Rounding::Ceiling);
                    if (sf1 | sf2).contains(Status::INSUFFICIENT_STORAGE) {
                        cx.raise(Status::INSUFFICIENT_STORAGE);
                        return Err(ConversionError::Range);
                    }
                    try_resolve(cx, &mut out_conv, &clo, clo_s, &chi, chi_s)?;
                } else if use_coupon_base {
                    let (dlo, dlo_s, df1) =
                        div_directed(&lo, lo_s, &three, false, p, Rounding::Floor);
                    let (dhi, dhi_s, df2) =
                        div_directed(&hi, hi_s, &three, false, p, Rounding::Ceiling);
                    let (blo, blo_s, bf1) =
                        div_directed(&np1_np2_dec, false, &three, false, p, Rounding::Floor);
                    let (bhi, bhi_s, bf2) =
                        div_directed(&np1_np2_dec, false, &three, false, p, Rounding::Ceiling);
                    let mut lcx = workspace(p, Rounding::Floor);
                    let clo = lcx.add(&blo, &dlo);
                    let clo_s = blo_s || dlo_s || lcx.status().contains(Status::INEXACT);
                    let mut hcx = workspace(p, Rounding::Ceiling);
                    let chi = hcx.add(&bhi, &dhi);
                    let chi_s = bhi_s || dhi_s || hcx.status().contains(Status::INEXACT);
                    if (df1 | df2 | bf1 | bf2 | lcx.status() | hcx.status())
                        .contains(Status::INSUFFICIENT_STORAGE)
                    {
                        cx.raise(Status::INSUFFICIENT_STORAGE);
                        return Err(ConversionError::Range);
                    }
                    try_resolve(cx, &mut out_conv, &clo, clo_s, &chi, chi_s)?;
                } else {
                    try_resolve(cx, &mut out_conv, &lo, lo_s, &hi, hi_s)?;
                }
            }
            if let (Some(macaulay_duration), Some(convexity)) = (out_mac.clone(), out_conv.clone())
            {
                return Ok(BondMeasures {
                    price,
                    modified_duration: macaulay_duration.clone(),
                    macaulay_duration,
                    convexity,
                });
            }
            let Some(next) = finer(p) else {
                cx.raise(Status::INSUFFICIENT_STORAGE);
                return Err(ConversionError::Range);
            };
            p = next;
        }
    }

    /// Zero-coupon measures decouple duration and convexity from `q^periods`.
    fn measures_zero_coupon(
        &self,
        rate: &Decimal,
        cx: &mut Context,
    ) -> Result<BondMeasures, ConversionError> {
        self.single_time_measures(rate, self.periods, cx)
    }

    /// Price plus single-date duration and convexity (`t = periods`, independent of cash amounts).
    fn single_time_measures(
        &self,
        rate: &Decimal,
        periods: u32,
        cx: &mut Context,
    ) -> Result<BondMeasures, ConversionError> {
        let price = self.price_with(rate, false, cx)?;
        let n = u128::from(periods);
        let n_dec = Decimal::from(n);
        let nn1_dec = Decimal::from(n * (n + 1));
        let macaulay_duration = round_into(cx, &n_dec)?;

        let limit = direct_digits(cx);
        if let Some(q) = maybe_exact_q(rate, limit) {
            let mut work = Context::UNLIMITED;
            let q2 = exact_mul(&mut work, &q, &q)?;
            let modified_duration = divide_into(cx, &n_dec, &q)?;
            let convexity = divide_into(cx, &nn1_dec, &q2)?;
            return Ok(BondMeasures {
                price,
                macaulay_duration,
                modified_duration,
                convexity,
            });
        }
        if cx.is_exact() {
            cx.raise(Status::INSUFFICIENT_STORAGE);
            return Err(ConversionError::Range);
        }

        let Some(mut p) = start_precision(cx) else {
            cx.raise(Status::INSUFFICIENT_STORAGE);
            return Err(ConversionError::Range);
        };
        let (mut modified, mut convexity) = (None, None);
        loop {
            let Some(f) = rate_factors(rate, None, p)? else {
                let Some(next) = finer(p) else {
                    cx.raise(Status::INSUFFICIENT_STORAGE);
                    return Err(ConversionError::Range);
                };
                p = next;
                continue;
            };
            if modified.is_none() {
                let (lo, lo_s, lf) =
                    mul_directed(&n_dec, false, &f.v_lo, f.v_lo_strict, p, Rounding::Floor);
                let (hi, hi_s, hf) =
                    mul_directed(&n_dec, false, &f.v_hi, f.v_hi_strict, p, Rounding::Ceiling);
                if (lf | hf).contains(Status::INSUFFICIENT_STORAGE) {
                    cx.raise(Status::INSUFFICIENT_STORAGE);
                    return Err(ConversionError::Range);
                }
                try_resolve(cx, &mut modified, &lo, lo_s, &hi, hi_s)?;
            }
            if convexity.is_none() {
                let (v2_lo, v2_lo_s, lf1) = mul_directed(
                    &f.v_lo,
                    f.v_lo_strict,
                    &f.v_lo,
                    f.v_lo_strict,
                    p,
                    Rounding::Floor,
                );
                let (v2_hi, v2_hi_s, hf1) = mul_directed(
                    &f.v_hi,
                    f.v_hi_strict,
                    &f.v_hi,
                    f.v_hi_strict,
                    p,
                    Rounding::Ceiling,
                );
                let (lo, lo_s, lf2) =
                    mul_directed(&nn1_dec, false, &v2_lo, v2_lo_s, p, Rounding::Floor);
                let (hi, hi_s, hf2) =
                    mul_directed(&nn1_dec, false, &v2_hi, v2_hi_s, p, Rounding::Ceiling);
                if (lf1 | hf1 | lf2 | hf2).contains(Status::INSUFFICIENT_STORAGE) {
                    cx.raise(Status::INSUFFICIENT_STORAGE);
                    return Err(ConversionError::Range);
                }
                try_resolve(cx, &mut convexity, &lo, lo_s, &hi, hi_s)?;
            }
            if let (Some(modified_duration), Some(convexity)) =
                (modified.clone(), convexity.clone())
            {
                return Ok(BondMeasures {
                    price,
                    macaulay_duration,
                    modified_duration,
                    convexity,
                });
            }
            let Some(next) = finer(p) else {
                cx.raise(Status::INSUFFICIENT_STORAGE);
                return Err(ConversionError::Range);
            };
            p = next;
        }
    }

    /// Exact `O(log n)` common-denominator evaluation for all four measures.
    fn measures_exact(
        &self,
        rate: &Decimal,
        limit: u64,
        cx: &mut Context,
    ) -> Option<Result<BondMeasures, ConversionError>> {
        let span = align_span(rate, &Decimal::ONE);
        if span > u128::from(limit) || u64::try_from(span).ok().is_none_or(|d| !fits(d)) {
            return None;
        }
        let fc_span = align_span(&self.face, &self.coupon);
        if fc_span > u128::from(limit) || u64::try_from(fc_span).ok().is_none_or(|d| !fits(d)) {
            return None;
        }
        let q = growth(rate).ok()?;
        let q_coeff = q.clone().into_coefficient();
        if !power_within(&q_coeff, self.periods, limit) {
            return None;
        }
        let exp_digits = q
            .exponent()
            .unsigned_abs()
            .checked_mul(u64::from(self.periods))?;
        if exp_digits > limit || !fits(exp_digits) {
            return None;
        }
        let blk = exact_moments::<true>(&q, self.periods).ok()?;
        let mut work = Context::UNLIMITED;
        let n = u128::from(self.periods);
        let n_dec = Decimal::from(n);
        let nn1_dec = Decimal::from(n * (n + 1));

        let ca = exact_mul(&mut work, &self.coupon, &blk.a).ok()?;
        let total = exact_add(&mut work, &ca, &self.face).ok()?;
        let cb = exact_mul(&mut work, &self.coupon, &blk.b).ok()?;
        let nf = exact_mul(&mut work, &self.face, &n_dec).ok()?;
        let first = exact_add(&mut work, &cb, &nf).ok()?;
        let cd = exact_mul(&mut work, &self.coupon, &blk.d).ok()?;
        let nn1f = exact_mul(&mut work, &self.face, &nn1_dec).ok()?;
        let second = exact_add(&mut work, &cd, &nn1f).ok()?;
        let once = exact_mul(&mut work, &total, &q).ok()?;
        let twice = exact_mul(&mut work, &once, &q).ok()?;

        Some((|| {
            Ok(BondMeasures {
                price: divide_into(cx, &total, &blk.q)?,
                macaulay_duration: divide_into(cx, &first, &total)?,
                modified_duration: divide_into(cx, &first, &once)?,
                convexity: divide_into(cx, &second, &twice)?,
            })
        })())
    }

    /// Outward-rounded `O(log n)` block-doubling refinement for all four measures.
    fn measures_interval(
        &self,
        rate: &Decimal,
        cx: &mut Context,
    ) -> Result<BondMeasures, ConversionError> {
        if self.periods == 1 {
            return self.single_time_measures(rate, 1, cx);
        }
        let limit = direct_digits(cx);
        let exact_q = maybe_exact_q(rate, limit);
        let par = is_par(&self.face, &self.coupon, rate);
        let mut out_price = if par {
            Some(round_into(cx, &self.face)?)
        } else {
            None
        };
        let (mut out_mac, mut out_mod, mut out_conv) = (None, None, None);
        let Some(mut p) = start_precision(cx) else {
            cx.raise(Status::INSUFFICIENT_STORAGE);
            return Err(ConversionError::Range);
        };
        let use_perp = !rate.is_sign_negative() && !rate.is_zero();
        let n_u128 = u128::from(self.periods);
        let r_iv = StrictIv::exact(rate.clone());
        let c_iv = StrictIv::exact(self.coupon.clone());
        let one_iv = StrictIv::exact(Decimal::ONE);
        let two_iv = StrictIv::exact(Decimal::from(2));
        let n_iv = StrictIv::exact(Decimal::from(n_u128));
        let two_n_iv = StrictIv::exact(Decimal::from(n_u128 * 2));
        let nn1_iv = StrictIv::exact(Decimal::from(n_u128 * (n_u128 + 1)));
        loop {
            let Some(f) = rate_factors(rate, exact_q.as_ref(), p)? else {
                let Some(next) = finer(p) else {
                    cx.raise(Status::INSUFFICIENT_STORAGE);
                    return Err(ConversionError::Range);
                };
                p = next;
                continue;
            };
            if use_perp {
                let (vn_lo, vn_lo_s, vlf) =
                    pow_directed(&f.v_lo, f.v_lo_strict, self.periods, p, Rounding::Floor);
                let (vn_hi, vn_hi_s, vhf) =
                    pow_directed(&f.v_hi, f.v_hi_strict, self.periods, p, Rounding::Ceiling);
                if (vlf | vhf).contains(Status::INSUFFICIENT_STORAGE) {
                    cx.raise(Status::INSUFFICIENT_STORAGE);
                    return Err(ConversionError::Range);
                }
                if vn_hi.is_finite() && vn_hi < Decimal::new(5, 1) {
                    let vn = StrictIv {
                        lo: vn_lo,
                        lo_s: vn_lo_s,
                        hi: vn_hi,
                        hi_s: vn_hi_s,
                    };
                    let pp = match perp_price_iv(self, rate, false, par, &f, &vn, p) {
                        Ok(pp) => pp,
                        Err(e) => {
                            cx.raise(Status::INSUFFICIENT_STORAGE);
                            return Err(e);
                        }
                    };
                    if pp.price.is_finite()
                        && !pp.price.lo.is_sign_negative()
                        && !pp.price.lo.is_zero()
                    {
                        try_resolve(
                            cx,
                            &mut out_price,
                            &pp.price.lo,
                            pp.price.lo_s,
                            &pp.price.hi,
                            pp.price.hi_s,
                        )?;
                        let q_iv = StrictIv {
                            lo: f.q_lo.clone(),
                            lo_s: f.q_lo_strict,
                            hi: f.q_hi.clone(),
                            hi_s: f.q_hi_strict,
                        };
                        let (r2_iv, r2f) = r_iv.mul_pos(&r_iv, p);
                        let (q_over_r, qrf) = q_iv.div_pos(&r_iv, p);
                        let (one_over_r, orf) = one_iv.div_pos(&r_iv, p);
                        let (two_over_r2, trf) = two_iv.div_pos(&r2_iv, p);
                        if (r2f | qrf | orf | trf).contains(Status::INSUFFICIENT_STORAGE) {
                            cx.raise(Status::INSUFFICIENT_STORAGE);
                            return Err(ConversionError::Range);
                        }
                        if out_mac.is_none() || out_mod.is_none() {
                            // num1 = (n - q/r) * E - C * q / r^2
                            let (n_minus_qr, f1) = n_iv.sub(&q_over_r, p);
                            let (t1_a, f2) = n_minus_qr.mul(&pp.excess, p);
                            let (cq, f3) = c_iv.mul_pos(&q_iv, p);
                            let (t1_b, f4) = cq.div_pos(&r2_iv, p);
                            let (num1, f5) = t1_a.sub(&t1_b, p);
                            let (num1_vn, f6) = num1.mul_pos(&vn, p);
                            let (off1, f7) = num1_vn.div_pos(&pp.price, p);
                            if (f1 | f2 | f3 | f4 | f5 | f6 | f7)
                                .contains(Status::INSUFFICIENT_STORAGE)
                            {
                                cx.raise(Status::INSUFFICIENT_STORAGE);
                                return Err(ConversionError::Range);
                            }
                            if out_mac.is_none() {
                                let (mac_iv, mf) = q_over_r.add(&off1, p);
                                if mf.contains(Status::INSUFFICIENT_STORAGE) {
                                    cx.raise(Status::INSUFFICIENT_STORAGE);
                                    return Err(ConversionError::Range);
                                }
                                if mac_iv.is_finite() {
                                    try_resolve(
                                        cx,
                                        &mut out_mac,
                                        &mac_iv.lo,
                                        mac_iv.lo_s,
                                        &mac_iv.hi,
                                        mac_iv.hi_s,
                                    )?;
                                }
                            }
                            if out_mod.is_none() {
                                let (off1_mod, f8) = off1.div_pos(&q_iv, p);
                                let (mod_iv, mf) = one_over_r.add(&off1_mod, p);
                                if (f8 | mf).contains(Status::INSUFFICIENT_STORAGE) {
                                    cx.raise(Status::INSUFFICIENT_STORAGE);
                                    return Err(ConversionError::Range);
                                }
                                if mod_iv.is_finite() {
                                    try_resolve(
                                        cx,
                                        &mut out_mod,
                                        &mod_iv.lo,
                                        mod_iv.lo_s,
                                        &mod_iv.hi,
                                        mod_iv.hi_s,
                                    )?;
                                }
                            }
                        }
                        if out_conv.is_none() {
                            // num2 = (n(n+1)/q^2 - 2/r^2) * E - 2C/r^3 - 2nC/(r^2 * q)
                            let (q2_iv, f1) = q_iv.mul_pos(&q_iv, p);
                            let (nn1_over_q2, f2) = nn1_iv.div_pos(&q2_iv, p);
                            let (coef2, f3) = nn1_over_q2.sub(&two_over_r2, p);
                            let (t2_a, f4) = coef2.mul(&pp.excess, p);
                            let (r3_iv, f5) = r2_iv.mul_pos(&r_iv, p);
                            let (two_c, f6) = two_iv.mul_pos(&c_iv, p);
                            let (t2_b, f7) = two_c.div_pos(&r3_iv, p);
                            let (r2q_iv, f8) = r2_iv.mul_pos(&q_iv, p);
                            let (two_nc, f9) = two_n_iv.mul_pos(&c_iv, p);
                            let (t2_c, f10) = two_nc.div_pos(&r2q_iv, p);
                            let (t2_sub, f11) = t2_a.sub(&t2_b, p);
                            let (num2, f12) = t2_sub.sub(&t2_c, p);
                            let (num2_vn, f13) = num2.mul_pos(&vn, p);
                            let (off2, f14) = num2_vn.div_pos(&pp.price, p);
                            let (conv_iv, f15) = two_over_r2.add(&off2, p);
                            if (f1
                                | f2
                                | f3
                                | f4
                                | f5
                                | f6
                                | f7
                                | f8
                                | f9
                                | f10
                                | f11
                                | f12
                                | f13
                                | f14
                                | f15)
                                .contains(Status::INSUFFICIENT_STORAGE)
                            {
                                cx.raise(Status::INSUFFICIENT_STORAGE);
                                return Err(ConversionError::Range);
                            }
                            if conv_iv.is_finite() {
                                try_resolve(
                                    cx,
                                    &mut out_conv,
                                    &conv_iv.lo,
                                    conv_iv.lo_s,
                                    &conv_iv.hi,
                                    conv_iv.hi_s,
                                )?;
                            }
                        }
                        if let (
                            Some(price),
                            Some(macaulay_duration),
                            Some(modified_duration),
                            Some(convexity),
                        ) = (
                            out_price.clone(),
                            out_mac.clone(),
                            out_mod.clone(),
                            out_conv.clone(),
                        ) {
                            return Ok(BondMeasures {
                                price,
                                macaulay_duration,
                                modified_duration,
                                convexity,
                            });
                        }
                    }
                }
            }
            let ((p_lo, p_lo_s), (b_lo, b_lo_s), (d_lo, d_lo_s), lf) =
                directed_moments(self, &f.v_lo, f.v_lo_strict, p, Rounding::Floor);
            let ((p_hi, p_hi_s), (b_hi, b_hi_s), (d_hi, d_hi_s), hf) =
                directed_moments(self, &f.v_hi, f.v_hi_strict, p, Rounding::Ceiling);
            if (lf | hf).contains(Status::INSUFFICIENT_STORAGE) {
                cx.raise(Status::INSUFFICIENT_STORAGE);
                return Err(ConversionError::Range);
            }
            try_resolve(cx, &mut out_price, &p_lo, p_lo_s, &p_hi, p_hi_s)?;
            if p_lo.is_zero() || !p_lo.is_finite() || !p_hi.is_finite() {
                cx.raise(Status::INSUFFICIENT_STORAGE);
                return Err(ConversionError::Range);
            }
            if out_mac.is_none() || out_mod.is_none() || out_conv.is_none() {
                let n = u128::from(self.periods);
                let n_dec = Decimal::from(n);
                let nn1_dec = Decimal::from(n * (n + 1));
                let try_gap = self.periods >= 2 && self.face.adjusted() > self.coupon.adjusted();
                let gap_pair = if try_gap {
                    let (g_lo, g_lo_s, glf) =
                        gap_moments(&f.v_lo, f.v_lo_strict, self.periods, p, Rounding::Floor);
                    let (g_hi, g_hi_s, ghf) =
                        gap_moments(&f.v_hi, f.v_hi_strict, self.periods, p, Rounding::Ceiling);
                    if (glf | ghf).contains(Status::INSUFFICIENT_STORAGE) {
                        cx.raise(Status::INSUFFICIENT_STORAGE);
                        return Err(ConversionError::Range);
                    }
                    let (cg1_lo, cg1_lo_s, cf1) =
                        mul_directed(&self.coupon, false, &g_lo.g1, g_lo_s, p, Rounding::Floor);
                    let (cg1_hi, cg1_hi_s, cf2) =
                        mul_directed(&self.coupon, false, &g_hi.g1, g_hi_s, p, Rounding::Ceiling);
                    let (cg2_lo, cg2_lo_s, cf3) =
                        mul_directed(&self.coupon, false, &g_lo.g2, g_lo_s, p, Rounding::Floor);
                    let (cg2_hi, cg2_hi_s, cf4) =
                        mul_directed(&self.coupon, false, &g_hi.g2, g_hi_s, p, Rounding::Ceiling);
                    if (cf1 | cf2 | cf3 | cf4).contains(Status::INSUFFICIENT_STORAGE) {
                        cx.raise(Status::INSUFFICIENT_STORAGE);
                        return Err(ConversionError::Range);
                    }
                    Some((
                        (cg1_lo, cg1_lo_s),
                        (cg1_hi, cg1_hi_s),
                        (cg2_lo, cg2_lo_s),
                        (cg2_hi, cg2_hi_s),
                    ))
                } else {
                    None
                };

                if out_mac.is_none() {
                    if let Some(((cg1_lo, cg1_lo_s), (cg1_hi, cg1_hi_s), _, _)) = &gap_pair {
                        let (d_lo, d_lo_s, lf1) =
                            div_directed(cg1_lo, *cg1_lo_s, &p_hi, p_hi_s, p, Rounding::Floor);
                        let (d_hi, d_hi_s, hf1) =
                            div_directed(cg1_hi, *cg1_hi_s, &p_lo, p_lo_s, p, Rounding::Ceiling);
                        if (lf1 | hf1).contains(Status::INSUFFICIENT_STORAGE) {
                            cx.raise(Status::INSUFFICIENT_STORAGE);
                            return Err(ConversionError::Range);
                        }
                        if d_hi.is_finite() && d_hi < Decimal::from(self.periods / 2) {
                            let (lo, lo_s, sf1) =
                                sub_directed(&n_dec, false, &d_hi, d_hi_s, p, Rounding::Floor);
                            let (hi, hi_s, sf2) =
                                sub_directed(&n_dec, false, &d_lo, d_lo_s, p, Rounding::Ceiling);
                            if (sf1 | sf2).contains(Status::INSUFFICIENT_STORAGE) {
                                cx.raise(Status::INSUFFICIENT_STORAGE);
                                return Err(ConversionError::Range);
                            }
                            try_resolve(cx, &mut out_mac, &lo, lo_s, &hi, hi_s)?;
                        }
                    }
                    if out_mac.is_none() {
                        let (lo, lo_s, lf1) =
                            div_directed(&b_lo, b_lo_s, &p_hi, p_hi_s, p, Rounding::Floor);
                        let (hi, hi_s, hf1) =
                            div_directed(&b_hi, b_hi_s, &p_lo, p_lo_s, p, Rounding::Ceiling);
                        if (lf1 | hf1).contains(Status::INSUFFICIENT_STORAGE) {
                            cx.raise(Status::INSUFFICIENT_STORAGE);
                            return Err(ConversionError::Range);
                        }
                        try_resolve(cx, &mut out_mac, &lo, lo_s, &hi, hi_s)?;
                    }
                }
                if out_mod.is_none() {
                    let (den_lo, den_lo_s, df1) =
                        mul_directed(&p_lo, p_lo_s, &f.q_lo, f.q_lo_strict, p, Rounding::Floor);
                    let (den_hi, den_hi_s, df2) =
                        mul_directed(&p_hi, p_hi_s, &f.q_hi, f.q_hi_strict, p, Rounding::Ceiling);
                    if (df1 | df2).contains(Status::INSUFFICIENT_STORAGE) {
                        cx.raise(Status::INSUFFICIENT_STORAGE);
                        return Err(ConversionError::Range);
                    }
                    if !den_lo.is_zero() && den_lo.is_finite() && den_hi.is_finite() {
                        if let Some(((cg1_lo, cg1_lo_s), (cg1_hi, cg1_hi_s), _, _)) = &gap_pair {
                            let (base_lo, base_lo_s, bf1) = div_directed(
                                &n_dec,
                                false,
                                &f.q_hi,
                                f.q_hi_strict,
                                p,
                                Rounding::Floor,
                            );
                            let (base_hi, base_hi_s, bf2) = div_directed(
                                &n_dec,
                                false,
                                &f.q_lo,
                                f.q_lo_strict,
                                p,
                                Rounding::Ceiling,
                            );
                            let (d_lo, d_lo_s, lf1) = div_directed(
                                cg1_lo,
                                *cg1_lo_s,
                                &den_hi,
                                den_hi_s,
                                p,
                                Rounding::Floor,
                            );
                            let (d_hi, d_hi_s, hf1) = div_directed(
                                cg1_hi,
                                *cg1_hi_s,
                                &den_lo,
                                den_lo_s,
                                p,
                                Rounding::Ceiling,
                            );
                            if (bf1 | bf2 | lf1 | hf1).contains(Status::INSUFFICIENT_STORAGE) {
                                cx.raise(Status::INSUFFICIENT_STORAGE);
                                return Err(ConversionError::Range);
                            }
                            let (half_base, _, _) = div_directed(
                                &base_lo,
                                base_lo_s,
                                &Decimal::from(2),
                                false,
                                p,
                                Rounding::Floor,
                            );
                            if d_hi.is_finite() && d_hi < half_base {
                                let (lo, lo_s, sf1) = sub_directed(
                                    &base_lo,
                                    base_lo_s,
                                    &d_hi,
                                    d_hi_s,
                                    p,
                                    Rounding::Floor,
                                );
                                let (hi, hi_s, sf2) = sub_directed(
                                    &base_hi,
                                    base_hi_s,
                                    &d_lo,
                                    d_lo_s,
                                    p,
                                    Rounding::Ceiling,
                                );
                                if (sf1 | sf2).contains(Status::INSUFFICIENT_STORAGE) {
                                    cx.raise(Status::INSUFFICIENT_STORAGE);
                                    return Err(ConversionError::Range);
                                }
                                try_resolve(cx, &mut out_mod, &lo, lo_s, &hi, hi_s)?;
                            }
                        }
                        if out_mod.is_none() {
                            let (lo, lo_s, lf1) =
                                div_directed(&b_lo, b_lo_s, &den_hi, den_hi_s, p, Rounding::Floor);
                            let (hi, hi_s, hf1) = div_directed(
                                &b_hi,
                                b_hi_s,
                                &den_lo,
                                den_lo_s,
                                p,
                                Rounding::Ceiling,
                            );
                            if (lf1 | hf1).contains(Status::INSUFFICIENT_STORAGE) {
                                cx.raise(Status::INSUFFICIENT_STORAGE);
                                return Err(ConversionError::Range);
                            }
                            try_resolve(cx, &mut out_mod, &lo, lo_s, &hi, hi_s)?;
                        }
                    }
                }
                if out_conv.is_none() {
                    let (q2_lo, q2_lo_s, qf1) = mul_directed(
                        &f.q_lo,
                        f.q_lo_strict,
                        &f.q_lo,
                        f.q_lo_strict,
                        p,
                        Rounding::Floor,
                    );
                    let (q2_hi, q2_hi_s, qf2) = mul_directed(
                        &f.q_hi,
                        f.q_hi_strict,
                        &f.q_hi,
                        f.q_hi_strict,
                        p,
                        Rounding::Ceiling,
                    );
                    let (den2_lo, den2_lo_s, df1) =
                        mul_directed(&p_lo, p_lo_s, &q2_lo, q2_lo_s, p, Rounding::Floor);
                    let (den2_hi, den2_hi_s, df2) =
                        mul_directed(&p_hi, p_hi_s, &q2_hi, q2_hi_s, p, Rounding::Ceiling);
                    if (qf1 | qf2 | df1 | df2).contains(Status::INSUFFICIENT_STORAGE) {
                        cx.raise(Status::INSUFFICIENT_STORAGE);
                        return Err(ConversionError::Range);
                    }
                    if !den2_lo.is_zero() && den2_lo.is_finite() && den2_hi.is_finite() {
                        if let Some((_, _, (cg2_lo, cg2_lo_s), (cg2_hi, cg2_hi_s))) = &gap_pair {
                            let (base_lo, base_lo_s, bf1) =
                                div_directed(&nn1_dec, false, &q2_hi, q2_hi_s, p, Rounding::Floor);
                            let (base_hi, base_hi_s, bf2) = div_directed(
                                &nn1_dec,
                                false,
                                &q2_lo,
                                q2_lo_s,
                                p,
                                Rounding::Ceiling,
                            );
                            let (d_lo, d_lo_s, lf1) = div_directed(
                                cg2_lo,
                                *cg2_lo_s,
                                &den2_hi,
                                den2_hi_s,
                                p,
                                Rounding::Floor,
                            );
                            let (d_hi, d_hi_s, hf1) = div_directed(
                                cg2_hi,
                                *cg2_hi_s,
                                &den2_lo,
                                den2_lo_s,
                                p,
                                Rounding::Ceiling,
                            );
                            if (bf1 | bf2 | lf1 | hf1).contains(Status::INSUFFICIENT_STORAGE) {
                                cx.raise(Status::INSUFFICIENT_STORAGE);
                                return Err(ConversionError::Range);
                            }
                            let (half_base, _, _) = div_directed(
                                &base_lo,
                                base_lo_s,
                                &Decimal::from(2),
                                false,
                                p,
                                Rounding::Floor,
                            );
                            if d_hi.is_finite() && d_hi < half_base {
                                let (lo, lo_s, sf1) = sub_directed(
                                    &base_lo,
                                    base_lo_s,
                                    &d_hi,
                                    d_hi_s,
                                    p,
                                    Rounding::Floor,
                                );
                                let (hi, hi_s, sf2) = sub_directed(
                                    &base_hi,
                                    base_hi_s,
                                    &d_lo,
                                    d_lo_s,
                                    p,
                                    Rounding::Ceiling,
                                );
                                if (sf1 | sf2).contains(Status::INSUFFICIENT_STORAGE) {
                                    cx.raise(Status::INSUFFICIENT_STORAGE);
                                    return Err(ConversionError::Range);
                                }
                                try_resolve(cx, &mut out_conv, &lo, lo_s, &hi, hi_s)?;
                            }
                        }
                        if out_conv.is_none() {
                            let (lo, lo_s, lf1) = div_directed(
                                &d_lo,
                                d_lo_s,
                                &den2_hi,
                                den2_hi_s,
                                p,
                                Rounding::Floor,
                            );
                            let (hi, hi_s, hf1) = div_directed(
                                &d_hi,
                                d_hi_s,
                                &den2_lo,
                                den2_lo_s,
                                p,
                                Rounding::Ceiling,
                            );
                            if (lf1 | hf1).contains(Status::INSUFFICIENT_STORAGE) {
                                cx.raise(Status::INSUFFICIENT_STORAGE);
                                return Err(ConversionError::Range);
                            }
                            try_resolve(cx, &mut out_conv, &lo, lo_s, &hi, hi_s)?;
                        }
                    }
                }
            }
            if let (
                Some(price),
                Some(macaulay_duration),
                Some(modified_duration),
                Some(convexity),
            ) = (
                out_price.clone(),
                out_mac.clone(),
                out_mod.clone(),
                out_conv.clone(),
            ) {
                return Ok(BondMeasures {
                    price,
                    macaulay_duration,
                    modified_duration,
                    convexity,
                });
            }
            let Some(next) = finer(p) else {
                cx.raise(Status::INSUFFICIENT_STORAGE);
                return Err(ConversionError::Range);
            };
            p = next;
        }
    }

    /// Compare `price(rate)` against `target` without allocating `O(periods)` memory.
    fn price_cmp(&self, rate: &Decimal, target: &Decimal) -> Result<Ordering, ConversionError> {
        if !rate.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if *rate <= -Decimal::ONE {
            return Err(ConversionError::Invalid);
        }
        if rate.is_zero() {
            if self.coupon.is_zero() {
                return self
                    .face
                    .partial_cmp(target)
                    .ok_or(ConversionError::NonFinite);
            }
            if *target <= self.face {
                return Ok(Ordering::Greater);
            }
            let fc_span = align_span(&self.face, &self.coupon);
            if fc_span <= 100_000 && u64::try_from(fc_span).ok().is_some_and(fits) {
                let mut work = Context::UNLIMITED;
                let coupons = exact_mul(&mut work, &self.coupon, &Decimal::from(self.periods))?;
                let total = exact_add(&mut work, &self.face, &coupons)?;
                return total.partial_cmp(target).ok_or(ConversionError::NonFinite);
            }
            let n_dec = Decimal::from(self.periods);
            let mut p = 64usize;
            if !fits(p as u64) {
                return Err(ConversionError::Range);
            }
            loop {
                let mut lo_cx = workspace(p, Rounding::Floor);
                let lo = lo_cx.fma(&self.coupon, &n_dec, &self.face);
                let mut hi_cx = workspace(p, Rounding::Ceiling);
                let hi = hi_cx.fma(&self.coupon, &n_dec, &self.face);
                if (lo_cx.status() | hi_cx.status()).contains(Status::INSUFFICIENT_STORAGE) {
                    return Err(ConversionError::Range);
                }
                if lo.is_finite() && lo > *target {
                    return Ok(Ordering::Greater);
                }
                if hi.is_finite() && hi < *target {
                    return Ok(Ordering::Less);
                }
                if lo.is_finite() && lo == hi {
                    return lo.partial_cmp(target).ok_or(ConversionError::NonFinite);
                }
                if !lo.is_finite() && !hi.is_finite() {
                    return Err(ConversionError::Range);
                }
                let Some(next) = finer(p) else {
                    return Err(ConversionError::Range);
                };
                p = next;
            }
        }
        if !self.coupon.is_zero() && *target == self.face {
            let mut work = Context::UNLIMITED;
            let fr = exact_mul(&mut work, &self.face, rate)?;
            // P(r) - F = (F*r - C) * (v^n - 1) / r, and (v^n - 1) / r < 0 for r != 0.
            return self
                .coupon
                .partial_cmp(&fr)
                .ok_or(ConversionError::NonFinite);
        }
        if !self.coupon.is_zero() {
            let mut work = Context::UNLIMITED;
            if let Ok(tr) = exact_mul(&mut work, target, rate)
                && tr == self.coupon
                && let Ok(fr) = exact_mul(&mut work, &self.face, rate)
            {
                // P(r) - C/r = (F - C/r) * v^n, and v^n > 0 for all r > -1.
                let ord = fr
                    .partial_cmp(&self.coupon)
                    .ok_or(ConversionError::NonFinite)?;
                return Ok(if rate.is_sign_negative() {
                    ord.reverse()
                } else {
                    ord
                });
            }
        }
        let mut p = 64usize;
        if !fits(p as u64) {
            return Err(ConversionError::Range);
        }
        let span = align_span(rate, &Decimal::ONE);
        let use_perp = !rate.is_sign_negative() && !self.coupon.is_zero() && self.periods >= 2;
        let par = use_perp && is_par(&self.face, &self.coupon, rate);
        let mut exact_q = maybe_exact_q(rate, 100_000);
        loop {
            let Some(f) = rate_factors(rate, exact_q.as_ref(), p)? else {
                let Some(next) = finer(p) else {
                    return Err(ConversionError::Range);
                };
                p = next;
                continue;
            };
            if use_perp {
                let (vn_lo, vn_lo_s, vlf) =
                    pow_directed(&f.v_lo, f.v_lo_strict, self.periods, p, Rounding::Floor);
                let (vn_hi, vn_hi_s, vhf) =
                    pow_directed(&f.v_hi, f.v_hi_strict, self.periods, p, Rounding::Ceiling);
                if (vlf | vhf).contains(Status::INSUFFICIENT_STORAGE) {
                    return Err(ConversionError::Range);
                }
                if vn_hi.is_finite() && vn_hi < Decimal::new(5, 1) {
                    let vn = StrictIv {
                        lo: vn_lo,
                        lo_s: vn_lo_s,
                        hi: vn_hi,
                        hi_s: vn_hi_s,
                    };
                    let pp = perp_price_iv(self, rate, false, par, &f, &vn, p)?;
                    if pp.price.lo.is_finite()
                        && (pp.price.lo > *target || (pp.price.lo == *target && pp.price.lo_s))
                    {
                        return Ok(Ordering::Greater);
                    }
                    if pp.price.hi.is_finite()
                        && (pp.price.hi < *target || (pp.price.hi == *target && pp.price.hi_s))
                    {
                        return Ok(Ordering::Less);
                    }
                }
            }
            let (lo, lo_s, lo_flags) =
                directed_price(self, false, &f.v_lo, f.v_lo_strict, p, Rounding::Floor);
            let (hi, hi_s, hi_flags) =
                directed_price(self, false, &f.v_hi, f.v_hi_strict, p, Rounding::Ceiling);
            if (lo_flags | hi_flags).contains(Status::INSUFFICIENT_STORAGE) {
                return Err(ConversionError::Range);
            }
            if lo.is_finite() && (lo > *target || (lo == *target && lo_s)) {
                return Ok(Ordering::Greater);
            }
            if hi.is_finite() && (hi < *target || (hi == *target && hi_s)) {
                return Ok(Ordering::Less);
            }
            if lo.is_finite() && lo == hi {
                return lo.partial_cmp(target).ok_or(ConversionError::NonFinite);
            }
            let budget = (p as u64).saturating_mul(4).max(100_000);
            if exact_q.is_none() && span <= p as u128 && u64::try_from(span).ok().is_some_and(fits)
            {
                exact_q = growth(rate).ok();
            }
            if let Some(q) = &exact_q
                && let Some(exp_digits) = q
                    .exponent()
                    .unsigned_abs()
                    .checked_mul(u64::from(self.periods))
                && exp_digits <= budget
                && fits(exp_digits)
            {
                let q_coeff = q.clone().into_coefficient();
                if power_within(&q_coeff, self.periods, budget) {
                    let mut work = Context::UNLIMITED;
                    let (total, den) = if self.coupon.is_zero() {
                        let pow_exp = q
                            .exponent()
                            .checked_mul(i64::from(self.periods))
                            .ok_or(ConversionError::Range)?;
                        (
                            self.face.clone(),
                            wide_decimal(false, q_coeff.pow(self.periods as usize), pow_exp)
                                .ok_or(ConversionError::Range)?,
                        )
                    } else {
                        let blk = exact_moments::<false>(q, self.periods)?;
                        let ca = exact_mul(&mut work, &self.coupon, &blk.a)?;
                        (exact_add(&mut work, &ca, &self.face)?, blk.q)
                    };
                    let rhs = exact_mul(&mut work, target, &den)?;
                    return total.partial_cmp(&rhs).ok_or(ConversionError::NonFinite);
                }
            }
            if !lo.is_finite() && !hi.is_finite() {
                return Err(ConversionError::Range);
            }
            let Some(next) = finer(p) else {
                return Err(ConversionError::Range);
            };
            p = next;
        }
    }

    /// Bracket the unique periodic yield for a positive price. Nonnegative
    /// cash flows and a positive redemption make price strictly decreasing
    /// on yields above −1. The returned bracket records the stopping reason.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite or nonpositive prices, invalid or unbracketed rates
    /// and allocator or exponent limits.
    pub fn yield_to_maturity(
        &self,
        price: &Decimal,
        lower: Decimal,
        upper: Decimal,
        limit: u32,
    ) -> Result<RootBracket<Decimal>, ConversionError> {
        if !price.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if *price <= Decimal::ZERO {
            return Err(ConversionError::Invalid);
        }
        if !lower.is_finite() || !upper.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if lower <= -Decimal::ONE {
            return Err(ConversionError::Invalid);
        }
        bisect(
            core::iter::once(price),
            lower,
            upper,
            limit,
            |rate| self.price_cmp(rate, price).map(Some),
            Decimal::mean_exact,
        )
    }
}

/// Keep earlier caller conditions separate from this particular quotient.
fn finish(cx: &mut Context, work: &Context, value: Decimal) -> Result<Decimal, ConversionError> {
    let flags = work.status();
    cx.raise(flags);
    if flags.intersects(Status::OVERFLOW | Status::INSUFFICIENT_STORAGE) {
        Err(ConversionError::Range)
    } else if !value.is_finite() {
        Err(if cx.is_exact() {
            ConversionError::Inexact
        } else {
            ConversionError::Range
        })
    } else {
        Ok(value)
    }
}
