//! Decimal bit burst for sine and cosine on [0, 1).
//! See docs/math/certified-trig.md for truncation and reconstruction bounds.

use crate::{
    BigUint, Small,
    coeff::{Coeff, fits},
};

/// Fixed-point centers and their common error radius, in decimal units.
pub(super) struct Pair {
    /// Center of the sine enclosure.
    pub sine: BigUint,
    /// Center of the cosine enclosure.
    pub cosine: BigUint,
    /// Maximum absolute error in either center.
    pub radius: BigUint,
}

/// The final term in a block with n indices has numerator p = c^n
/// before multiplication by i^n. Its denominator is q times 10^(e*n).
/// The sum over the same denominator has numerator -re + i*im.
struct Split {
    /// Final term numerator without its unit complex factor.
    p: Coeff,
    /// Factorial product for the term range.
    q: Coeff,
    /// Magnitude of the real sum numerator.
    re: Coeff,
    /// Magnitude of the imaginary sum numerator.
    im: Coeff,
}

/// Relative to the term with factorial index a, sum the following n
/// terms. The workspace check bounds every index product and shift.
fn split(c: &Coeff, e: usize, a: usize, n: usize) -> Split {
    if n == 1 {
        return Split {
            p: c.clone(),
            q: Small((a + 1) as u128),
            re: Small(0),
            im: c.clone(),
        };
    }
    let l = n / 2;
    let r = n - l;
    let left = split(c, e, a, l);
    let right = split(c, e, a + l, r);
    let re = left.re.mul(&right.q).scale(e * r);
    let im = left.im.mul(&right.q).scale(e * r);
    let right_re = left.p.mul(&right.re);
    let right_im = left.p.mul(&right.im);
    // Rotate the second sum by i^l. Both alternating subsequences
    // have decreasing terms, so the magnitude subtractions are ordered.
    let (re, im) = match l % 4 {
        0 => (re.add(&right_re), im.add(&right_im)),
        1 => (re.add(&right_im), im.sub(&right_re)),
        2 => (re.sub(&right_re), im.sub(&right_im)),
        _ => (re.sub(&right_im), im.add(&right_re)),
    };
    Split {
        p: if l == r {
            left.p.square()
        } else {
            left.p.mul(&right.p)
        },
        q: left.q.mul(&right.q),
        re,
        im,
    }
}

/// Bound -log10 of the n-th term by counting the factors of the
/// factorial at or above each power of ten.
const fn decay(n: usize, gap: usize) -> u128 {
    let mut result = n as u128 * gap as u128;
    let mut start = 10u128;
    while start <= n as u128 {
        result += n as u128 + 1 - start;
        start *= 10;
    }
    result
}

/// First degree whose term is at most one working unit.
fn terms(w: usize, gap: usize) -> Option<usize> {
    let mut lo = 0usize;
    let mut hi = w.checked_add(9)?;
    while hi - lo > 1 {
        let mid = lo.midpoint(hi);
        if decay(mid, gap) >= w as u128 {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    Some(hi)
}

/// Bound the largest decimal offset and coefficient used in the split.
fn workspace(w: usize) -> Option<usize> {
    let n = terms(w, 0)?;
    let factorial = n.checked_mul(n.ilog10() as usize + 1)?;
    // e*n <= 4w+18 across all windows. This also covers the largest
    // scale adjustment before division and any reconstruction product.
    let size = w.checked_mul(5)?.checked_add(factorial)?.checked_add(20)?;
    (size <= usize::MAX / 16).then_some(size)
}

/// Floor t/(q·10^shift) in units of 10^-w.
fn scaled_floor(t: &Coeff, q: &Coeff, shift: usize, w: usize) -> Coeff {
    let numerator = if shift > w {
        t.discard((shift - w) as i64, false).0
    } else {
        t.scale(w - shift)
    };
    numerator.div_rem(q).0
}

/// Return sine and 1 - cosine within two decimal units, each in
/// [0, B]. The cosine correction has a short coefficient for late chunks.
fn chunk(c: &Coeff, e: usize, w: usize) -> Option<(Coeff, Coeff)> {
    let n = terms(w, e.checked_sub(c.digits())?)?;
    let Split { q, re, im, .. } = split(c, e, 0, n);
    Some((
        scaled_floor(&im, &q, e * n, w),
        scaled_floor(&re, &q, e * n, w),
    ))
}

/// Apply the angle addition identities using the next chunk's cosine
/// correction, avoiding products with a coefficient close to B.
fn add_angles(
    (s, c): (Coeff, Coeff),
    (t, delta): (Coeff, Coeff),
    w: usize,
    unit: &Coeff,
) -> (Coeff, Coeff) {
    let floor = |v: Coeff| v.discard(w as i64, false).0;
    let increase = c.mul(&t);
    let decrease = s.mul(&delta);
    // Round the sine correction toward zero. Since delta ≤ B, any
    // negative correction costs at most s units.
    let sine = if increase >= decrease {
        s.add(&floor(increase.sub(&decrease))).min(unit.clone())
    } else {
        s.sub(&floor(decrease.sub(&increase)))
    };
    let correction = floor(c.mul(&delta).add(&s.mul(&t)));
    let cosine = if c >= correction {
        c.sub(&correction)
    } else {
        Small(0)
    };
    (sine, cosine)
}

/// Evaluate both components of the given reduced magnitude.
pub(super) fn evaluate(magnitude: &BigUint, w: usize) -> Option<Pair> {
    // Keep the small-precision recurrence, where conversion and the
    // split tree's overhead can exceed the savings from bit burst.
    if w < 1024 || !fits(workspace(w)? as u64) {
        return None;
    }
    let unit = Small(1).scale(w);
    let mut head = Coeff::from(magnitude.clone());
    if head >= unit {
        return None;
    }
    let places = w - head.strip(w);
    let mut end = 2;
    let mut pair = None;
    let mut radius = BigUint::ZERO;
    while head != Small(0) {
        end = end.min(places);
        let rest = places - end;
        let (mut c, _, _) = head.discard(rest as i64, false);
        if c != Small(0) {
            head = head.sub(&c.scale(rest));
            let e = end - c.strip(end);
            let next = chunk(&c, e, w)?;
            pair = Some(if let Some(previous) = pair {
                // Every component is in [0, 1], so each product adds
                // at most the sum of the two input errors.
                radius = (&radius << 1usize) + 5u8;
                add_angles(previous, next, w, &unit)
            } else {
                radius = 2u8.into();
                (next.0, unit.sub(&next.1))
            });
        }
        end *= 2;
    }
    let (sine, cosine) = pair.unwrap_or((Small(0), unit));
    Some(Pair {
        sine: sine.big(),
        cosine: cosine.big(),
        radius,
    })
}

#[cfg(test)]
mod tests {
    use super::{decay, evaluate, split, terms};
    use crate::{BigUint, Small, coeff::ten};

    /// Each rotation appears among the eight tested split lengths.
    #[test]
    fn split_rotates_all_four_ways() {
        // Expansion of exp(i/10) through each indicated index.
        let expect = [
            (1, 0, 1),
            (2, 1, 20),
            (6, 30, 599),
            (24, 1199, 23960),
            (120, 59950, 1198001),
            (720, 3597001, 71880060),
            (5040, 251790070, 5031604199),
            (40320, 20143205599, 402528335920),
        ];
        for (j, (q, re, im)) in expect.into_iter().enumerate() {
            let got = split(&Small(1), 1, 0, j + 1);
            assert_eq!((got.q, got.re, got.im), (Small(q), Small(re), Small(im)));
        }
    }

    /// The cutoff is minimal even with a late window and a tiny angle.
    #[test]
    fn plans_and_tiny_chunk() -> Result<(), &'static str> {
        let w = 4096;
        for gap in [0, 1, 2, 19, w / 2, w - 1] {
            let n = terms(w, gap).ok_or("missing term count")?;
            assert!(decay(n, gap) >= w as u128);
            assert!(decay(n - 1, gap) < w as u128);
        }
        let pair = evaluate(&BigUint::from(1u8), w).ok_or("missing enclosure")?;
        assert_eq!(pair.sine, BigUint::from(1u8));
        assert_eq!(pair.cosine, ten(w));
        assert_eq!(pair.radius, BigUint::from(2u8));
        Ok(())
    }
}
