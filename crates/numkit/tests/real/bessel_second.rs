//! Schläfli and Nicholson bounds, monotone K and order symmetry.

use numkit::{
    Ball, Complex, Context, Decimal as D,
    real::{Bounds, ComplexSetImage, DecimalSet as RealSet, PartialRange, RealError, SetImage},
};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;
type Evaluate = fn(&RealSet, i32, usize) -> core::result::Result<SetImage, RealError>;
const BOTH: [Evaluate; 2] = [RealSet::bessel_y_at, RealSet::bessel_k_at];

fn defined(image: SetImage) -> Result<Bounds> {
    match image {
        SetImage::Defined(y) => Ok(y),
        other => Err(format!("expected full domain, got {other:?}").into()),
    }
}

fn ball(c: D, r: D) -> Result<RealSet> {
    Ok(Ball::new(c, r)?.into())
}

fn pair(lo: D, hi: D) -> Result<[RealSet; 2]> {
    let mut exact = Context::UNLIMITED;
    let mid = exact.add(&lo, &hi);
    let span = exact.sub(&hi, &lo);
    let c = exact.div(&mid, &D::from(2));
    let r = exact.div(&span, &D::from(2));
    Ok([Bounds::new(lo, hi)?.into(), ball(c, r)?])
}

#[test]
fn singleton_bounds_match_directed_arb_references() -> Result {
    let mut count = 0;
    for line in include_str!("../bessel_second.txt").lines() {
        let (order, rest) = line.split_once(' ').ok_or("missing order")?;
        let n: i32 = order.parse()?;
        let [x, yl, yh, kl, kh]: [D; 5] = rest
            .split_whitespace()
            .map(str::parse)
            .collect::<core::result::Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "expected five columns")?;
        let p = if x == D::from(64) { 256 } else { 40 };
        let mut out = Context::new(p)?;
        let y = Bounds::new(yl, yh)?.round_with(&mut out)?;
        let k = Bounds::new(kl, kh)?.round_with(&mut out)?;
        // The scalar references extend past the measured domain.
        let outside = n.abs() > 64 || x > D::from(64) || x < D::new(1, 1000);
        for arg in [Bounds::singleton(x.clone())?.into(), ball(x, D::ZERO)?] {
            if outside {
                assert_eq!(arg.bessel_y_at(n, p), Err(RealError::Limit));
                assert_eq!(arg.bessel_k_at(n, p), Err(RealError::Limit));
                count += 2;
                continue;
            }
            assert_eq!(defined(arg.bessel_y_at(n, p)?)?, y);
            assert_eq!(defined(arg.bessel_k_at(n, p)?)?, k);
            count += 2;
        }
    }
    assert_eq!(count, 108);
    Ok(())
}

#[test]
fn arb_windows_capture_interior_extrema_and_monotone_endpoints() -> Result {
    let mut count = 0;
    for line in include_str!("bessel_second_ranges.txt").lines() {
        let (order, rest) = line.split_once(' ').ok_or("missing order")?;
        let n: i32 = order.parse()?;
        let [a, b, yl, yh, kl, kh]: [D; 6] = rest
            .split_whitespace()
            .map(str::parse)
            .collect::<core::result::Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "expected six columns")?;
        let mut cx = Context::new(46)?;
        let samples = Bounds::new(yl, yh)?;
        let k = Bounds::new(kl, kh)?.round_with(&mut cx)?;
        for x in pair(a.clone(), b.clone())? {
            let y = defined(x.bessel_y_at(n, 46)?)?;
            assert!(y.encloses(samples.clone()));
            assert_eq!(defined(x.bessel_k_at(n, 46)?)?, k);
            if a == D::from(10) {
                // Both extrema are interior. Nicholson's cap at 10
                // keeps the result much narrower than the Schläfli bound.
                assert!(y.width_with(&mut cx)? < D::new(51, 2));
                assert!(y.contains(D::new(-23, 2)) && y.contains(D::new(23, 2)));
            } else if a == D::new(1875, 3) {
                let left = defined(ball(a.clone(), D::ZERO)?.bessel_y_at(n, 46)?)?;
                let right = defined(ball(b.clone(), D::ZERO)?.bessel_y_at(n, 46)?)?;
                assert!(samples.as_bounds().1 > left.as_bounds().1);
                assert!(samples.as_bounds().1 > right.as_bounds().1);
            } else if n == 0 {
                // Adjacent decimals around the first root of Y₀.
                assert!(y.contains_zero());
                assert!(y.width_with(&mut cx)? < D::new(4, 35));
            }
            count += 2;
        }
    }
    assert_eq!(count, 36);
    Ok(())
}

#[test]
fn order_symmetry_reflects_both_rounded_sides() -> Result {
    for x in [
        ball(D::new(625, 3), D::new(5, 2))?,
        ball(D::from(13), D::from(4))?,
    ] {
        for p in [1, 17] {
            for n in [1, 4, 11] {
                let y = defined(x.bessel_y_at(n, p)?)?;
                let expected = if n % 2 == 0 { y } else { y.try_neg()? };
                assert_eq!(defined(x.bessel_y_at(-n, p)?)?, expected);
                assert_eq!(x.bessel_k_at(-n, p)?, x.bessel_k_at(n, p)?);
            }
        }
    }
    Ok(())
}

#[test]
fn contact_at_zero_is_an_unbounded_ray() -> Result {
    let huge: D = "-1e1000000000000000001".parse()?;
    let x = D::from(64);
    let k = defined(ball(x.clone(), D::ZERO)?.bessel_k_at(1, 20)?)?;
    let positive = SetImage::Partial(PartialRange::AtLeast(k.as_bounds().0.clone()));
    for arg in [
        Bounds::new(huge, x.clone())?.into(),
        ball(D::ZERO, x)?,
        ball(D::from(32), D::from(32))?,
    ] {
        assert_eq!(arg.bessel_k_at(-1, 20)?, positive);
        assert_eq!(
            arg.bessel_y_at(1, 20)?,
            SetImage::Partial(PartialRange::AtMost(D::ONE))
        );
        assert_eq!(
            arg.bessel_y_at(-1, 20)?,
            SetImage::Partial(PartialRange::AtLeast(-D::ONE))
        );
    }
    for arg in pair(D::ZERO, D::new(1, 1000))? {
        let SetImage::Partial(PartialRange::AtMost(upper)) = arg.bessel_y_at(1, 17)? else {
            return Err("missing lower ray".into());
        };
        assert!(upper < -D::ONE);
        assert_eq!(
            arg.bessel_y_at(-1, 17)?,
            SetImage::Partial(PartialRange::AtLeast(-upper))
        );
        assert!(matches!(
            arg.bessel_k_at(0, 17)?,
            SetImage::Partial(PartialRange::AtLeast(_))
        ));
    }
    Ok(())
}

#[test]
fn nonpositive_inputs_and_work_limits() -> Result {
    let x = ball(D::ONE, D::ZERO)?;
    for evaluate in BOTH {
        assert_eq!(evaluate(&RealSet::Empty, 0, 1)?, SetImage::Empty);
        for arg in [
            ball(-D::ONE, D::ONE)?,
            ball(D::ZERO, D::ZERO)?,
            ball(-D::ZERO, D::ZERO)?,
        ] {
            assert_eq!(evaluate(&arg, 0, 1)?, SetImage::Undefined);
        }
        for n in [65, -65, i32::MIN, i32::MAX] {
            assert_eq!(evaluate(&x, n, 1), Err(RealError::Limit));
        }
        for p in [0, 257, usize::MAX] {
            assert_eq!(evaluate(&x, 0, p), Err(RealError::Limit));
        }
        for unsupported in [
            ball(D::from(64), D::new(1, 400))?,
            ball(D::new(1, 1000), D::new(1, 1500))?,
            // Even the upper endpoint is strictly below 10⁻¹⁰⁰⁰.
            ball(D::new(-1, 1500), D::new(1, 1000))?,
            // A strictly positive lower endpoint projects to zero.
            ball(
                "2e-1000000000000004000".parse()?,
                "1e-1000000000000004000".parse()?,
            )?,
        ] {
            assert_eq!(evaluate(&unsupported, 0, 12), Err(RealError::Limit));
        }
    }
    let hard = ball(format!("0.{}e-900", "9".repeat(800)).parse()?, D::ZERO)?;
    // K₁(x) is just above 1/x, itself just above 10⁹⁰⁰.
    let mut cx = Context::new(34)?;
    let floor = D::new(1, -900);
    let expected = Bounds::new(floor.clone(), cx.next_plus(&floor))?;
    assert_eq!(defined(hard.bessel_k_at(1, 34)?)?, expected);
    Ok(())
}

fn rectangle(image: ComplexSetImage) -> Result<Complex<Bounds>> {
    match image {
        ComplexSetImage::Defined(y) => Ok(y),
        other => Err(format!("expected full domain, got {other:?}").into()),
    }
}

#[test]
fn hankel_singletons_match_complex_k() -> Result {
    let mut count = 0;
    for line in include_str!("../hankel.txt").lines() {
        let (order, rest) = line.split_once(' ').ok_or("missing order")?;
        let n: i32 = order.parse()?;
        let [x, rl, rh, il, ih]: [D; 5] = rest
            .split_whitespace()
            .map(str::parse)
            .collect::<core::result::Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "expected five columns")?;
        let p = if x == D::from(64) { 256 } else { 40 };
        let outside = n.abs() > 64 || x > D::from(64) || x < D::new(1, 1000);
        let arg = ball(x, D::ZERO)?;
        if outside {
            // The measured domain is narrower than the scalar one.
            assert_eq!(arg.hankel_1_at(n, p), Err(RealError::Limit));
            assert_eq!(arg.hankel_2_at(n, p), Err(RealError::Limit));
            count += 2;
            continue;
        }
        let mut cx = Context::new(p)?;
        let re = Bounds::new(rl, rh)?.round_with(&mut cx)?;
        let im = Bounds::new(il, ih)?;
        let first = rectangle(arg.hankel_1_at(n, p)?)?;
        let second = rectangle(arg.hankel_2_at(n, p)?)?;
        assert_eq!(first.re, re);
        assert_eq!(second.re, re);
        assert_eq!(first.im, im.round_with(&mut cx)?);
        assert_eq!(second.im, im.try_neg()?.round_with(&mut cx)?);
        count += 2;
    }
    assert_eq!(count, 56);
    Ok(())
}

#[test]
fn hankel_rectangles_capture_interior_samples() -> Result {
    let mut count = 0;
    for line in include_str!("hankel_ranges.txt").lines() {
        let (order, rest) = line.split_once(' ').ok_or("missing order")?;
        let n: i32 = order.parse()?;
        let [a, b, rl, rh, il, ih]: [D; 6] = rest
            .split_whitespace()
            .map(str::parse)
            .collect::<core::result::Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "expected six columns")?;
        let real = Bounds::new(rl, rh)?;
        let imag = Bounds::new(il, ih)?;
        let mut cx = Context::new(32)?;
        for x in pair(a.clone(), b.clone())? {
            let first = rectangle(x.hankel_1_at(n, 32)?)?;
            let second = rectangle(x.hankel_2_at(n, 32)?)?;
            assert!(first.re.encloses(real.clone()));
            assert!(first.im.encloses(imag.clone()));
            assert_eq!(second.re, first.re);
            assert_eq!(second.im, first.im.clone().try_neg()?);
            assert_eq!(first.im, defined(x.bessel_y_at(n, 32)?)?);
            if b <= D::ONE {
                assert_eq!(first.re, real.round_with(&mut cx)?);
            } else if a == D::from(10) {
                assert!(first.re.width_with(&mut cx)? < D::new(51, 2));
            }
            count += 2;
        }
    }
    assert_eq!(count, 36);
    Ok(())
}

#[test]
fn partial_hankel_boxes_have_bounded_real_coordinates() -> Result {
    let clipped = Bounds::new("-1e1000000000000000001".parse()?, D::ONE)?;
    for x in [clipped.into(), ball(D::new(5, 1), D::new(5, 1))?] {
        for n in [0, 1, -1, -2] {
            let ComplexSetImage::Partial(first) = x.hankel_1_at(n, 3)? else {
                return Err("expected partial H1".into());
            };
            let ComplexSetImage::Partial(second) = x.hankel_2_at(n, 3)? else {
                return Err("expected partial H2".into());
            };
            assert_eq!(first.re, second.re);
            let PartialRange::Bounded(re) = first.re else {
                return Err("unbounded J at zero".into());
            };
            let (lo, hi) = re.as_bounds();
            match n {
                0 => assert_eq!(*hi, D::ONE),
                -1 => assert!(hi.is_zero() && hi.is_sign_negative() && *lo < D::ZERO),
                _ => assert!(lo.is_zero() && !lo.is_sign_negative() && *hi > D::ZERO),
            }
            let (lower, upper) = if n == -1 {
                (second.im, first.im)
            } else {
                (first.im, second.im)
            };
            let (PartialRange::AtMost(r), PartialRange::AtLeast(l)) = (lower, upper) else {
                return Err("incorrect ray orientation".into());
            };
            assert_eq!(l, -r);
        }
    }
    let broad = ball(D::ZERO, D::from(64))?;
    let ComplexSetImage::Partial(wide) = broad.hankel_1_at(0, 8)? else {
        return Err("expected partial broad window".into());
    };
    assert_eq!(
        wide.re,
        PartialRange::Bounded(Bounds::new(-D::ONE, D::ONE)?)
    );
    assert_eq!(wide.im, PartialRange::AtMost(D::ONE));
    Ok(())
}

#[test]
fn hankel_limits_and_order_parity() -> Result {
    let x = ball(D::from(2), D::new(125, 3))?;
    for evaluate in [RealSet::hankel_1_at, RealSet::hankel_2_at] {
        for n in [1, 4] {
            let value = rectangle(evaluate(&x, n, 3)?)?;
            let reflected = rectangle(evaluate(&x, -n, 3)?)?;
            if n == 1 {
                assert_eq!(reflected.re, value.re.try_neg()?);
                assert_eq!(reflected.im, value.im.try_neg()?);
            } else {
                assert_eq!(reflected, value);
            }
        }
        assert_eq!(evaluate(&RealSet::Empty, 0, 1)?, ComplexSetImage::Empty);
        for arg in [ball(-D::ONE, D::ONE)?, ball(-D::ZERO, D::ZERO)?] {
            assert_eq!(evaluate(&arg, 0, 1)?, ComplexSetImage::Undefined);
        }
        for (n, p) in [(0, 0), (0, 257), (65, 1), (i32::MIN, 1)] {
            assert_eq!(evaluate(&x, n, p), Err(RealError::Limit));
        }
        let bad = ball(D::from(64), D::new(1, 400))?;
        assert_eq!(evaluate(&bad, 0, 1), Err(RealError::Limit));
    }
    Ok(())
}
