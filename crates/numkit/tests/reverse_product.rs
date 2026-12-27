//! Reverse multiplication, checking solutions by exact forward products.
use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64, ConversionError, Decoration, DotNetDecimal,
    Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, ExtendedInterval, Fixed32, Fixed64, Fixed96, Fixed128,
    Fixed256, Numeric, Scaled96, Scaled128, Scaled256,
};

type F = Fixed32<0>;
type I = ExtendedInterval<F>;
type Test = Result<(), ConversionError>;
type Set = (i32, i32);
const INF: i32 = 64;

fn interval((a, b): Set) -> I {
    I::new(
        (a != -INF).then(|| F::from_raw(a)),
        (b != INF).then(|| F::from_raw(b)),
    )
}

// Every finite quotient boundary is a multiple of 1/6 and has magnitude
// at most 3. Points ±4 therefore recognize rays. For every nonzero test
// x, replacing a missing factor bound by ±64 reaches beyond every finite
// product endpoint. A missing product bound must stay unbounded.
fn possible((a, b): Set, (c, d): Set, k: i32) -> bool {
    let lo = (k * a).min(k * b);
    let hi = (k * a).max(k * b);
    (c == -INF || hi >= 6 * c) && (d == INF || lo <= 6 * d)
}

// Outward bounds on the integer grid, including unattained zero limits.
fn hull(points: &[i32]) -> I {
    let (Some(&lo), Some(&hi)) = (points.first(), points.last()) else {
        return I::empty();
    };
    let a = if lo == -24 { -INF } else { lo.div_euclid(6) };
    let b = if hi == 24 { INF } else { -(-hi).div_euclid(6) };
    interval((a, b))
}

#[test]
fn grid_of_forward_product_witnesses() -> Test {
    let mut sets = Vec::new();
    for a in (-3..=3).chain([-INF]) {
        for b in (a.max(-3)..=3).chain([INF]) {
            sets.push((a, b));
        }
    }
    assert_eq!(sets.len(), 43);
    for &b in &sets {
        for &c in &sets {
            let (factor, product) = (interval(b), interval(c));
            let points: Vec<_> = (-24..=24).filter(|&k| possible(b, c, k)).collect();
            let mut groups = points.chunk_by(|&x, &y| y == x + 1);
            let (left, right) = factor.try_mul_rev_to_pair(product)?;
            for part in [left, right] {
                assert_eq!(
                    part.bounds(),
                    hull(groups.next().unwrap_or_default()).bounds(),
                    "{b:?} {c:?}"
                );
            }
            assert!(groups.next().is_none());
            let grade = if factor.contains(F::ZERO) {
                Decoration::Trv
            } else {
                factor.decoration().min(product.decoration())
            };
            assert_eq!(left.decoration(), grade);
            assert_eq!(right.decoration(), Decoration::Trv);
            let all = factor.try_mul_rev(product)?;
            assert_eq!(all.bounds(), hull(&points).bounds());
            assert_eq!(all.decoration(), Decoration::Trv);
            for &x in &sets {
                let lo = points.partition_point(|&k| k < 6 * x.0);
                let hi = points.partition_point(|&k| k <= 6 * x.1);
                let got = factor.try_mul_rev_in(product, interval(x))?;
                assert_eq!(
                    got.bounds(),
                    hull(&points[lo..hi]).bounds(),
                    "{b:?} {c:?} {x:?}"
                );
                assert_eq!(got.decoration(), Decoration::Trv);
            }
        }
    }
    Ok(())
}

#[test]
fn ill_empty_and_weakened_inputs() -> Test {
    let (ill, empty) = (I::ill(), I::empty());
    for x in [empty, I::entire(), interval((2, 3))] {
        for (a, b) in [(x, ill), (ill, x)] {
            assert_eq!(a.try_mul_rev_to_pair(b)?, (ill, ill));
            assert_eq!(a.try_mul_rev_in(b, empty)?, ill);
        }
        assert_eq!(x.try_mul_rev_to_pair(empty)?, (empty, empty));
        assert_eq!(empty.try_mul_rev_to_pair(x)?, (empty, empty));
        assert_eq!(x.try_mul_rev_in(x, ill)?, ill);
        assert_eq!(x.try_mul_rev_in(x, empty)?, empty);
    }
    let positive = interval((2, 3));
    let weakened = interval((-1, 4)).try_sqrt()?;
    let (q, r) = positive.try_mul_rev_to_pair(weakened)?;
    assert_eq!(q.decoration(), Decoration::Trv);
    assert_eq!(r, empty);
    assert_eq!(
        weakened.try_mul_rev_to_pair(positive)?.0.decoration(),
        Decoration::Trv
    );
    Ok(())
}

#[test]
fn zero_signs_and_unattained_limits() -> Test {
    let point = |n| ExtendedInterval::new(Some(n), Some(n));
    let one = point(Bid32::ONE);
    for zero in [Bid32::ZERO, -Bid32::ZERO] {
        let z = point(zero);
        let (all, empty) = z.try_mul_rev_to_pair(z)?;
        assert_eq!(all.bounds(), Some((None, None)));
        assert_eq!(all.decoration(), Decoration::Trv);
        assert!(empty.is_empty());
        assert_eq!(z.try_mul_rev_to_pair(one)?, (empty, empty));
        let (left, right) = ExtendedInterval::entire().try_mul_rev_to_pair(one)?;
        assert_eq!(left.bounds(), Some((None, Some(zero))));
        assert_eq!(right.bounds(), Some((Some(zero), None)));
        assert!(
            ExtendedInterval::entire()
                .try_mul_rev_in(one, z)?
                .is_empty()
        );
        assert_eq!(one.try_mul_rev_in(z, z)?.bounds(), z.bounds());
    }
    let tiny = point(Bid32::MIN_POSITIVE_SUBNORMAL);
    let two = Bid32::try_from(2_i64)?;
    let b = ExtendedInterval::new(Some(-two), Some(two));
    let (left, right) = b.try_mul_rev_to_pair(tiny)?;
    let Some((None, Some(l))) = left.bounds() else {
        return Err(ConversionError::Invalid);
    };
    let Some((Some(r), None)) = right.bounds() else {
        return Err(ConversionError::Invalid);
    };
    assert_eq!(l, Bid32::ZERO);
    assert_eq!(r, Bid32::ZERO);
    assert!(l.is_sign_negative() && !r.is_sign_negative());
    assert!(b.try_mul_rev_in(tiny, point(Bid32::ZERO))?.is_empty());
    // Ordinary division still merges touching rounded pieces.
    assert!(tiny.try_div_split(b)?.1.is_none());
    Ok(())
}

#[test]
fn clipping_can_discard_unrepresentable_edges() -> Test {
    let min = interval((i32::MIN, i32::MIN));
    let negative = interval((-1, -1));
    assert_eq!(
        negative.try_mul_rev_to_pair(min),
        Err(ConversionError::Range)
    );
    assert!(
        negative
            .try_mul_rev_in(min, interval((0, i32::MAX)))?
            .is_empty()
    );
    let mixed = interval((-1, 1));
    assert_eq!(mixed.try_mul_rev_to_pair(min), Err(ConversionError::Range));
    assert_eq!(mixed.try_mul_rev(min)?.bounds(), I::entire().bounds());
    assert_eq!(
        mixed.try_mul_rev_in(min, interval((-INF, 0)))?.bounds(),
        interval((-INF, i32::MIN)).bounds()
    );
    Ok(())
}

#[test]
fn compare_before_rounding_in_all_formats() -> Test {
    fn check<T: numkit::IntervalEndpoint + core::str::FromStr + core::fmt::Debug>() -> Test {
        let point = |s: &str| -> Result<_, ConversionError> {
            let n = s.parse::<T>().map_err(|_| ConversionError::Invalid)?;
            Ok(ExtendedInterval::new(Some(n), Some(n)))
        };
        let (one, three) = (point("1")?, point("3")?);
        let third = three.try_mul_rev_to_pair(one)?.0;
        let (Some(a), Some(b)) = third.bounds().ok_or(ConversionError::Invalid)? else {
            return Err(ConversionError::Invalid);
        };
        assert!(a < b);
        for x in [a, b] {
            let single = ExtendedInterval::new(Some(x), Some(x));
            assert!(three.try_mul_rev_in(one, single)?.is_empty());
        }
        assert_eq!(three.try_mul_rev_in(one, third)?.bounds(), third.bounds());
        let half = point("-0.5")?;
        assert_eq!(
            point("-2")?.try_mul_rev_in(one, half)?.bounds(),
            half.bounds()
        );
        Ok(())
    }
    macro_rules! formats {
        ($($t:ty),+) => {$(check::<$t>()?;)+};
    }
    formats!(Bid32,Bid64,Bid96,Bid128,Bid256,Dpd32,Dpd64,Dpd96,Dpd128,Dpd256,
        Fixed32<2>,Fixed64<2>,Fixed96<2>,Fixed128<2>,Fixed256<2>,Numeric<10,2>,
        Compact64,DotNetDecimal,Scaled96,Scaled128,Scaled256);
    // A negative scale cannot even encode the multiplicative identity.
    let n = Fixed32::<-1>::from_raw;
    let x = |k| ExtendedInterval::new(Some(n(k)), Some(n(k)));
    assert!(x(2).try_mul_rev_in(x(1), x(0))?.is_empty());
    Ok(())
}

#[test]
fn full_width_product_rejects_a_near_miss() -> Result<(), Box<dyn std::error::Error>> {
    // (1 + 10^-75)(1 - 10^-75) differs from 1 only in place 150.
    let point = |x: Fixed256<75>| ExtendedInterval::new(Some(x), Some(x));
    let above = point(format!("1.{}1", "0".repeat(74)).parse()?);
    let below = point(format!("0.{}", "9".repeat(75)).parse()?);
    let one = point("1".parse()?);
    assert!(below.is_subset(above.try_mul_rev_to_pair(one)?.0));
    assert!(above.try_mul_rev_in(one, below)?.is_empty());
    assert!(below.try_mul_rev_in(one, above)?.is_empty());
    Ok(())
}
