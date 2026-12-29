//! Word kernels for the Gaussian integral. The offline bounds use bins
//! enlarged by 1/1024, much wider than the error of Arg::real.
#![expect(
    clippy::indexing_slicing,
    reason = "generated lengths bound each table index"
)]
use super::{
    Approx, Arg, Real,
    gaussian_table::{LENGTHS, SERIES},
    log10_e, some,
};

/// Add the absolute truncation bound 2^(20-64N) in significand units.
const fn bounded<const N: usize>(mut v: Real<N>) -> Option<Real<N>> {
    if v.e < -30 || v.err >= 1 << 56 {
        return None;
    }
    v.err += if v.e < 20 { 1 << (20 - v.e) } else { 1 };
    Some(v)
}

/// Evaluate the alternating expansion of erf(x) sqrt(pi)/(2x).
/// A Horner suffix can be negative even though the final value is positive.
const fn central<const N: usize>(z: Real<N>, mut k: usize) -> Option<Real<N>> {
    k -= 1;
    let mut s = Real::table(&SERIES[k].0, SERIES[k].1 as i64);
    let mut neg = false;
    while k > 0 {
        k -= 1;
        let a = Real::table(&SERIES[k].0, SERIES[k].1 as i64);
        (s, neg) = a.combine(z.times(s), !neg);
        if s.err >= 1 << 56 {
            return None;
        }
    }
    if neg {
        return None;
    }
    bounded(s)
}

/// The generated depth encloses D/x to width 2^(20-64N) by the
/// determinant of adjacent convergents. At each level x+k/(2d) is
/// nonexpanding in log(d), so sum the local log errors. With u=2^-64N,
/// each local relative error is <= 2*err*u, hence the log error is
/// <= 4*err*u. Converting back to relative error costs at most another 2.
const fn fraction<const N: usize>(x: Real<N>, mut k: usize) -> Option<Real<N>> {
    let mut d = x;
    let mut err = x.err;
    while k > 0 {
        d.err = 0;
        let a = some!(Real::integer([k as u64, 0, 0, 0]));
        d = x.plus(a.over(d).scale(-1));
        err += d.err;
        if err >= 1 << 50 {
            return None;
        }
        k -= 1;
    }
    // D >= x. The truncation allowance below covers the relative
    // width plus its product with the accumulated arithmetic error.
    d.err = 8 * err + (1 << 21);
    Some(d.recip())
}

/// erfc(x) x sqrt(pi) exp(x²). Integration by parts gives a remainder
/// bounded by the first omitted term. All retained ratios are below one.
const fn asymptotic<const N: usize>(z: Real<N>, mut k: usize) -> Option<Real<N>> {
    let r = z.recip().scale(-1);
    let mut s = Real::ONE;
    while k > 1 {
        k -= 1;
        let odd = some!(Real::integer([2 * k as u64 - 1, 0, 0, 0]));
        s = Real::ONE.minus(r.times(odd).times(s));
        if s.err >= 1 << 56 {
            return None;
        }
    }
    bounded(s)
}

impl<const N: usize> Approx<N> {
    /// Keep the exponential decade separate throughout the positive tail.
    pub(super) const fn gaussian(arg: Arg, complement: bool) -> Option<Self> {
        let x = some!(arg.real::<N>());
        if x.e > 20 || x.err > 1024 {
            return None;
        }
        let z = x.times(x);
        let row = match N {
            2 => 0,
            3 => 1,
            5 => 2,
            _ => return None,
        };
        let bin = if x.e < -3 {
            0
        } else if x.e > 11 {
            14
        } else {
            (x.e + 3) as usize
        };
        let n = LENGTHS[row][bin];
        let inv_root = const { Self::pi().sqrt().recip() };
        if x.e <= 2 {
            let y = some!(central(z, n)).times(x).times(inv_root).scale(1);
            return if complement {
                let v = if arg.neg {
                    Real::ONE.plus(y)
                } else {
                    Real::ONE.minus(y)
                };
                Some(Self::new(false, v, 0))
            } else {
                Some(Self::new(arg.neg, y, 0))
            };
        }
        let direct = complement && !arg.neg;
        // Saturated values require the caller's directed rounding logic.
        if !direct && x.e > 4 {
            return None;
        }
        let scale = if x.e <= 4 {
            some!(fraction(x, n))
        } else {
            some!(asymptotic(z, n)).over(x)
        };
        let (m, e) = some!(z.times(log10_e()).exp10(true));
        let y = m.times(scale).times(inv_root);
        if direct {
            return Some(Self::new(false, y, e));
        }
        let limit = Real::ONE.scale(complement as i64);
        let v = limit.minus(y.times(some!(Real::ten(e))));
        Some(Self::new(!complement && arg.neg, v, 0))
    }
}

#[cfg(test)]
mod tests {
    use super::{Approx, Arg};
    use crate::Rounding;

    #[test]
    fn accepted_bins() {
        fn check<const N: usize>(p: usize) {
            let mut accepted = 0;
            for j in 1..=512 {
                let a = Arg {
                    neg: false,
                    c: [j * 125, 0, 0, 0],
                    exp: -3,
                };
                let hit = Approx::<N>::gaussian(a, true)
                    .and_then(|v| v.round(p, Rounding::HalfEven))
                    .is_some();
                if j == 320 {
                    assert!(hit, "erfc(40) at p{p}");
                }
                accepted += usize::from(hit);
            }
            assert!(accepted >= 480, "p{p} accepted {accepted}/512");
        }
        check::<2>(16);
        check::<3>(34);
        check::<5>(70);
    }
}
