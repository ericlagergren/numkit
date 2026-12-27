//! Arithmetic on extended intervals. The oracle works on scaled integers
//! with a sentinel for infinity, taking extrema over every corner.
#![cfg(test)]

use core::fmt::Debug;

use numkit::{
    Bid32, Bid64, Bid256, Compact64, ConversionError, Decoration, DotNetDecimal, Dpd64, Dpd128,
    ExtendedInterval, Fixed32, Fixed64, Fixed256, Interval, IntervalEndpoint, Numeric, Scaled128,
};

/// One decimal place, so that products and quotients round.
type F = Fixed32<1>;
type I = ExtendedInterval<F>;

const INF: i64 = 1 << 40;

/// Closed set in tenths, with ±INF for a missing bound.
type Set = (i64, i64);

fn endpoint(x: i64) -> Option<F> {
    (x.abs() < INF).then(|| F::from_raw(x as i32))
}

fn interval((a, b): Set) -> I {
    I::new(endpoint(a), endpoint(b))
}

/// Every closed set with integer endpoints up to n, including rays.
fn sets(n: i64) -> Vec<Set> {
    let mut v = Vec::new();
    for a in (-n..=n).chain([-INF]) {
        for b in (a.max(-n)..=n).chain([INF]) {
            v.push((a, b));
        }
    }
    v
}

/// Limits at infinity, where zero times infinity is zero.
fn times(x: i64, y: i64) -> i64 {
    if x.abs().max(y.abs()) == INF {
        x.signum() * y.signum() * INF
    } else {
        x * y
    }
}

fn floor(x: i64, d: i64) -> i64 {
    if x.abs() >= INF {
        x.signum() * INF
    } else {
        x.div_euclid(d)
    }
}

fn ceil(x: i64, d: i64) -> i64 {
    -floor(-x, d)
}

/// Hull of the products in hundredths.
fn products(x: Set, y: Set) -> Set {
    let p = [(x.0, y.0), (x.0, y.1), (x.1, y.0), (x.1, y.1)].map(|(a, b)| times(a, b));
    (*p.iter().min().unwrap(), *p.iter().max().unwrap())
}

/// The decoration of an operation that is continuous everywhere.
fn continuous(xs: &[Set]) -> Decoration {
    if xs.iter().all(|x| x.0 != -INF && x.1 != INF) {
        Decoration::Com
    } else {
        Decoration::Dac
    }
}

#[track_caller]
fn check(got: Result<I, ConversionError>, want: Set, d: Decoration, what: &impl Debug) {
    let got = got.unwrap();
    assert_eq!(got.bounds(), interval(want).bounds(), "{what:?}");
    assert_eq!(got.decoration(), d, "{what:?}");
}

#[test]
fn grid() {
    let sets = sets(4);
    for &x in &sets {
        let i = interval(x);
        let d = continuous(&[x]);
        check(i.try_neg(), (-x.1, -x.0), d, &x);
        let low = if x.0 <= 0 && x.1 >= 0 {
            0
        } else {
            x.0.abs().min(x.1.abs()).pow(2)
        };
        let high = x.0.abs().max(x.1.abs());
        check(
            i.try_square(),
            (floor(low, 10), ceil(times(high, high), 10)),
            d,
            &x,
        );
        for &y in &sets {
            let j = interval(y);
            let d = continuous(&[x, y]);
            let add = |a: i64, b: i64| {
                if a.abs().max(b.abs()) == INF {
                    INF
                } else {
                    a + b
                }
            };
            let sum = (
                if x.0 == -INF || y.0 == -INF {
                    -INF
                } else {
                    add(x.0, y.0)
                },
                add(x.1, y.1),
            );
            check(i.try_add(j), sum, d, &(x, y));
            let difference = (
                if x.0 == -INF || y.1 == INF {
                    -INF
                } else {
                    add(x.0, -y.1)
                },
                add(x.1, -y.0),
            );
            check(i.try_sub(j), difference, d, &(x, y));
            let p = products(x, y);
            check(i.try_mul(j), (floor(p.0, 10), ceil(p.1, 10)), d, &(x, y));

            let common = (x.0.max(y.0), x.1.min(y.1));
            let got = i.intersection(j);
            if common.0 > common.1 {
                assert_eq!(got, I::empty());
            } else {
                check(Ok(got), common, d, &(x, y));
            }
            assert_eq!(got, j.intersection(i));
        }
    }
}

#[test]
fn fused_grid() {
    let sets = sets(2);
    let addends = [(0, 0), (-7, -3), (3, 3), (-1, INF), (-INF, 2), (-INF, INF)];
    for &x in &sets {
        for &y in &sets {
            for z in addends {
                let p = products(x, y);
                let lo = if p.0 == -INF || z.0 == -INF {
                    -INF
                } else {
                    p.0 + 10 * z.0
                };
                let hi = if p.1 == INF || z.1 == INF {
                    INF
                } else {
                    p.1 + 10 * z.1
                };
                check(
                    interval(x).try_mul_add(interval(y), interval(z)),
                    (floor(lo, 10), ceil(hi, 10)),
                    continuous(&[x, y, z]),
                    &(x, y, z),
                );
            }
        }
    }
}

#[test]
fn reciprocals() {
    for x in sets(15) {
        let got = interval(x).try_recip().unwrap();
        if x == (0, 0) {
            assert_eq!(got, I::empty());
            continue;
        }
        // The reciprocal of n tenths is 100/n tenths. Sample every
        // element of the grid along with the limits at the ends.
        let inside = |lo: bool, n: i64, d: i64| {
            let (n, d) = (n * d.signum(), d.abs());
            let (a, b) = got.bounds().unwrap();
            if lo {
                a.is_none_or(|a| i64::from(a.raw()) * d <= n)
            } else {
                b.is_none_or(|b| i64::from(b.raw()) * d >= n)
            }
        };
        let mut want = (INF, -INF);
        for d in x.0.max(-1000)..=x.1.min(1000) {
            if d != 0 {
                assert!(inside(true, 100, d) && inside(false, 100, d), "{x:?} {d}");
                want.0 = want.0.min(floor(100 * d.signum(), d.abs()));
                want.1 = want.1.max(ceil(100 * d.signum(), d.abs()));
            }
        }
        if x.0 == -INF || x.1 == INF {
            want = (want.0.min(0), want.1.max(0));
        }
        if x.0 < 0 && x.1 >= 0 {
            want.0 = -INF;
        }
        if x.0 <= 0 && x.1 > 0 {
            want.1 = INF;
        }
        let d = if x.0 <= 0 && x.1 >= 0 {
            Decoration::Trv
        } else {
            continuous(&[x])
        };
        check(Ok(got), want, d, &x);
        // The general quotient selects its bounds independently.
        assert_eq!(interval((10, 10)).try_div(interval(x)), Ok(got));
    }

    // One is not on these grids, but the bounds still hold.
    type Thousands = Fixed64<-3>;
    let n = Thousands::from_raw;
    let x = ExtendedInterval::new(Some(n(-4)), Some(n(-1)));
    assert_eq!(
        x.try_recip().unwrap().bounds(),
        Some((Some(n(-1)), Some(n(0))))
    );
    let x = ExtendedInterval::new(Some(n(2)), None);
    assert_eq!(
        x.try_recip().unwrap().bounds(),
        Some((Some(n(0)), Some(n(1))))
    );
    type Tiny = Fixed32<10>;
    let zero = Tiny::ZERO;
    let x = ExtendedInterval::new(Some(zero), None);
    assert_eq!(x.try_recip().unwrap().bounds(), Some((Some(zero), None)));
    let x = ExtendedInterval::new(Some(Tiny::MAX), None);
    assert_eq!(x.try_recip(), Err(ConversionError::Range));
}

#[test]
fn missing_sets_and_decorations() {
    let (ill, empty) = (I::ill(), I::empty());
    let x = interval((-3, 5));
    let ray = interval((2, INF));
    for f in [I::try_neg, I::try_square, I::try_recip] {
        assert_eq!(f(ill), Ok(ill));
        assert_eq!(f(empty), Ok(empty));
    }
    for f in [I::try_add, I::try_sub, I::try_mul] {
        for y in [x, ray, empty, ill] {
            assert_eq!(f(ill, y), Ok(ill));
            assert_eq!(f(y, ill), Ok(ill));
        }
        for y in [x, ray, empty] {
            assert_eq!(f(empty, y), Ok(empty));
            assert_eq!(f(y, empty), Ok(empty));
        }
    }
    let all = [ill, empty, x, ray];
    for a in all {
        for b in all {
            for c in all {
                let got = a.try_mul_add(b, c).unwrap();
                assert_eq!(got.is_ill(), a.is_ill() || b.is_ill() || c.is_ill());
                if !got.is_ill() {
                    assert_eq!(got.is_empty(), a.is_empty() || b.is_empty() || c.is_empty());
                }
            }
        }
        assert_eq!(ill.intersection(a), ill);
        assert_eq!(a.intersection(ill), ill);
    }
    assert_eq!(empty.intersection(x), empty);
    assert_eq!(x.intersection(empty), empty);

    // A bounded result cannot regain a lost guarantee.
    let weak = interval((-1, 4)).try_sqrt().unwrap();
    assert_eq!(weak.decoration(), Decoration::Trv);
    let dac = ray.try_recip().unwrap();
    assert_eq!(dac.bounds(), interval((0, 50)).bounds());
    assert_eq!(dac.decoration(), Decoration::Dac);
    for (y, d) in [(weak, Decoration::Trv), (dac, Decoration::Dac)] {
        assert_eq!(y.try_neg().unwrap().decoration(), d);
        assert_eq!(y.try_square().unwrap().decoration(), d);
        assert_eq!(y.intersection(x).decoration(), d);
        for z in [
            x.try_add(y),
            y.try_sub(x),
            y.try_mul(x),
            y.try_mul_add(x, x),
            x.try_mul_add(y, x),
            x.try_mul_add(x, y),
        ] {
            assert_eq!(z.unwrap().decoration(), d);
        }
    }
    assert_eq!(dac.try_mul(weak).unwrap().decoration(), Decoration::Trv);
}

/// Bounded operands give the same bounds and errors as [`Interval`].
fn bounded<T: IntervalEndpoint + Debug>(points: &[T]) {
    let mut xs = Vec::new();
    for &a in points {
        for &b in points {
            xs.extend(Interval::new(a, b).ok());
        }
    }
    let same = |a: Result<ExtendedInterval<T>, _>, b: Result<Interval<T>, _>| {
        assert_eq!(a, b.map(ExtendedInterval::from));
    };
    for &x in &xs {
        let i = ExtendedInterval::from(x);
        same(i.try_neg(), x.try_neg());
        same(i.try_square(), x.try_square());
        if !x.contains_zero() {
            same(i.try_recip(), x.try_recip());
        }
        for &y in &xs {
            let j = ExtendedInterval::from(y);
            same(i.try_add(j), x.try_add(y));
            same(i.try_sub(j), x.try_sub(y));
            same(i.try_mul(j), x.try_mul(y));
            same(i.try_mul_add(j, i), x.try_mul_add(y, x));
            match x.intersection(y) {
                Some(z) => assert_eq!(i.intersection(j), z.into()),
                None => assert!(i.intersection(j).is_empty()),
            }
        }
    }
}

#[test]
fn agrees_on_bounded_operands() {
    macro_rules! words {
        ($($t:ident),+) => {$(
            let tiny = $t::MIN_POSITIVE_SUBNORMAL;
            bounded(&[
                $t::MIN, -$t::ONE, -$t::MIN_POSITIVE, -tiny, -$t::ZERO, $t::ZERO, tiny,
                $t::MIN_POSITIVE, "0.3".parse().unwrap(), $t::ONE.next_up(), $t::MAX,
            ]);
        )+};
    }
    words!(Bid32, Bid64, Bid256, Dpd64, Dpd128);
    macro_rules! fixed {
        ($($t:ty),+) => {$(
            let mut points = ["-7", "-0.1", "0", "0.1", "3"].map(|s| s.parse().unwrap()).to_vec();
            points.extend([<$t>::MIN, <$t>::MAX]);
            bounded::<$t>(&points);
        )+};
    }
    fixed!(Fixed32<1>, Fixed64<9>, Fixed256<2>, Numeric<5, 2>, DotNetDecimal);
    bounded::<Compact64>(&["-7", "-0.1", "0", "0.1", "3"].map(|s| s.parse().unwrap()));
    bounded::<Scaled128>(&["-7", "-0.1", "0", "0.1", "3"].map(|s| s.parse().unwrap()));
}

#[test]
fn range_limits() {
    let max = Bid32::MAX;
    let n = |s: &str| Some(s.parse::<Bid32>().unwrap());
    let range = Err(ConversionError::Range);
    let new = ExtendedInterval::new;
    // An overflow in a direction with no finite bound is harmless.
    let x = new(n("10"), None);
    assert_eq!(
        x.try_mul(new(n("1"), Some(max))).unwrap().bounds(),
        x.bounds()
    );
    let x = new(n("-1"), None);
    assert_eq!(
        x.try_mul(new(Some(-max), Some(max))),
        Ok(ExtendedInterval::entire())
    );
    let (x, y) = (new(Some(-max), Some(max)), new(n("-2"), None));
    assert_eq!(x.try_mul(y), Ok(ExtendedInterval::entire()));
    assert_eq!(y.try_mul(x), Ok(ExtendedInterval::entire()));
    assert_eq!(x.try_mul(new(None, n("2"))), Ok(ExtendedInterval::entire()));
    assert_eq!(new(Some(max), None).try_mul(new(n("2"), n("3"))), range);
    assert_eq!(new(Some(max), None).try_square(), range);
    assert_eq!(
        new(None, Some(max)).try_square().unwrap().bounds(),
        Some((n("0"), None))
    );
    assert_eq!(new(Some(max), None).try_add(new(Some(max), None)), range);
    // Only the final fused result has to fit.
    let x = new(Some(max), None);
    let got = x.try_mul_add(new(n("2"), n("2")), new(Some(-max), Some(-max)));
    assert_eq!(got.unwrap().bounds(), x.bounds());

    // Underflow rounds away from the exact bound, even to signed zero.
    let tiny = Bid32::MIN_POSITIVE_SUBNORMAL;
    let x = new(Some(tiny), None);
    let y = x.try_mul(new(n("0.1"), n("0.5"))).unwrap();
    assert_eq!(y.bounds(), Some((n("0"), None)));
    let y = x
        .try_neg()
        .unwrap()
        .try_mul(new(n("0.1"), n("0.5")))
        .unwrap();
    assert_eq!(y.bounds(), Some((None, n("0"))));
    let y = new(Some(max), None).try_recip().unwrap().bounds().unwrap();
    assert_eq!(y.0, n("0"));
    assert!(y.1.unwrap() > Bid32::ZERO);
    assert_eq!(new(Some(tiny), None).try_recip(), range);
    // Both signs of zero are the same number.
    for z in [Bid32::ZERO, -Bid32::ZERO] {
        let zero = new(Some(z), Some(z));
        assert!(zero.try_recip().unwrap().is_empty());
        let y = zero.try_mul(ExtendedInterval::entire()).unwrap();
        assert_eq!(y.bounds(), Some((n("0"), n("0"))));
        assert_eq!(
            new(Some(z), n("1")).try_recip().unwrap().bounds(),
            Some((n("1"), None))
        );
        assert_eq!(
            new(n("-1"), Some(z)).try_recip().unwrap().bounds(),
            Some((None, n("-1")))
        );
        assert_eq!(
            zero.intersection(new(Some(-z), n("1"))).bounds(),
            zero.bounds()
        );
    }
    let min = ExtendedInterval::new(Some(Fixed32::<0>::MIN), None);
    assert_eq!(min.try_neg(), Err(ConversionError::Range));
}
