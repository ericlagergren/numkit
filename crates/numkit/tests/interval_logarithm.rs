//! Directed interval logarithms using exact powers and MPFR bounds.
use core::fmt::Debug;

use numkit::{
    Ball, Bid32, Bid64, Bid96, Bid128, Bid256, ConversionError, DecimalArithmetic, DecimalConvert,
    DecimalExpRound, DecimalMean, Decoration, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256,
    ExtendedInterval as E, Fixed64, Interval, IntervalEndpoint, Rounding,
};

type Test = Result<(), Box<dyn std::error::Error>>;

// A positive input 2^k gives k or −k. Include zero, a negative point and
// both missing bounds to distinguish unbounded images from clipped ones.
fn grid<T: DecimalArithmetic + DecimalConvert + Debug>(
    mut evaluate: impl FnMut(E<T>, T) -> Result<E<T>, ConversionError>,
) -> Test {
    let number = |raw| T::try_from_rounded(&Fixed64::<2>::from_raw(raw), Rounding::HalfEven);
    let inputs = [
        (-4, None),
        (-3, Some(-100)),
        (-2, Some(0)),
        (-1, Some(50)),
        (0, Some(100)),
        (1, Some(200)),
        (2, Some(400)),
        (3, None),
    ];
    for (a, x) in inputs.into_iter().filter(|(a, _)| *a != 3) {
        for (b, y) in inputs.into_iter().filter(|(b, _)| *b >= a && *b != -4) {
            for (base, sign) in [(200, 1), (50, -1)] {
                let input = E::new(x.map(number).transpose()?, y.map(number).transpose()?);
                let cap = if a <= -2 {
                    Decoration::Trv
                } else {
                    input.decoration()
                };
                let expected = if b <= -2 {
                    E::empty()
                } else {
                    let lo = (a > -2).then(|| number(sign * a * 100)).transpose()?;
                    let hi = (b != 3).then(|| number(sign * b * 100)).transpose()?;
                    if sign == 1 {
                        E::new(lo, hi).weaken(cap)
                    } else {
                        E::new(hi, lo).weaken(cap)
                    }
                };
                assert_eq!(evaluate(input, number(base)?)?, expected, "{a} {b} {base}");
            }
        }
    }
    Ok(())
}

fn word<T: DecimalExpRound + DecimalMean + IntervalEndpoint + Debug>() -> Test {
    grid(E::<T>::try_log_base)?;
    let one = Interval::singleton(T::ONE)?;
    let zero = Interval::singleton(T::ZERO)?;
    let two = T::parse_exact("2")?;
    for b in [T::ZERO, T::ONE, T::parse_exact("-1")?] {
        assert_eq!(one.try_log_base(b), Err(ConversionError::Invalid));
        assert_eq!(E::from(one).try_log_base(b), Err(ConversionError::Invalid));
    }
    for b in [T::INFINITY, T::NEG_INFINITY, T::NAN] {
        assert_eq!(one.try_log_base(b), Err(ConversionError::NonFinite));
        assert_eq!(
            E::from(one).try_log_base(b),
            Err(ConversionError::NonFinite)
        );
        for absent in [E::empty(), E::nai()] {
            assert_eq!(absent.try_log_base(b)?, absent);
        }
    }
    assert_eq!(zero.try_log_base(two), Err(ConversionError::Invalid));
    let span = Interval::new(T::parse_exact("0.5")?, T::parse_exact("3")?)?;
    assert_eq!(span.try_log_base(two)?, span.try_log2()?);
    let ten = T::parse_exact("10")?;
    assert_eq!(span.try_log_base(ten)?, span.try_log10()?);
    let weak = E::from(span).weaken(Decoration::Def);
    assert_eq!(weak.try_log_base(two)?.decoration(), Decoration::Def);
    let ball = Ball::new(T::parse_exact("2.5")?, T::parse_exact("1.5")?)?;
    let reversed = ball.try_log_base(T::parse_exact("0.5")?)?;
    assert_eq!(reversed.into_parts(), (T::parse_exact("-1")?, T::ONE));
    let touching = Ball::new(T::ONE, T::ONE)?;
    assert_eq!(touching.try_log_base(two), Err(ConversionError::Invalid));

    let mut count = 0;
    for line in include_str!("log_base.txt").lines() {
        let mut fields = line.split_whitespace();
        if fields.next().unwrap_or_default().parse::<usize>()? != T::DIGITS {
            continue;
        }
        let [x, b, l, h] = [(); 4].map(|_| fields.next().unwrap_or_default());
        let input = Interval::singleton(T::parse_exact(x)?)?;
        let base = T::parse_exact(b)?;
        let expected = Interval::new(T::parse_exact(l)?, T::parse_exact(h)?)?;
        assert_eq!(input.try_log_base(base)?, expected);
        assert_eq!(E::from(input).try_log_base(base)?, E::from(expected));
        let point = Ball::new(input.lower(), T::ZERO)?;
        let image = point.try_log_base(base)?;
        assert!(image.try_interval()?.encloses(expected));
        let gap = expected.upper().try_sub(&expected.lower())?;
        assert_eq!(*image.radius(), gap);
        count += 1;
    }
    assert_eq!(count, 20);
    Ok(())
}

#[test]
fn all_word_formats() -> Test {
    macro_rules! formats {
        ($($t:ty),+) => {$(word::<$t>()?;)+};
    }
    formats!(
        Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256
    );
    Ok(())
}

#[cfg(feature = "alloc")]
mod decimal {
    use numkit::{Context, Decimal as D, Status};

    use super::{Ball, ConversionError, Decoration, E, Interval, Rounding, Test, grid};

    #[test]
    fn exact_reversed_domains() -> Test {
        let mut cx = Context::UNLIMITED;
        grid(|x: E<D>, b| x.log_base_with(&b, &mut cx))?;
        let x = Interval::new(D::new(25, 2), D::from(8))?;
        let half = D::new(5, 1);
        assert_eq!(
            x.log_base_with(&half, &mut cx)?.into_bounds(),
            (D::from(-3), D::from(2))
        );
        assert_eq!(
            x.log2_with(&mut cx)?.into_bounds(),
            (D::from(-2), D::from(3))
        );
        let one = Interval::singleton(D::ONE)?;
        let signed = one.log_base_with(&half, &mut cx)?;
        assert!(signed.as_bounds().0.is_sign_negative());
        let y = E::from(x).weaken(Decoration::Def);
        assert_eq!(y.log2_with(&mut cx)?.decoration(), Decoration::Def);
        let whole = E::new(Some(D::ZERO), None);
        assert_eq!(
            whole.log10_with(&mut cx)?,
            E::entire().weaken(Decoration::Trv)
        );
        let ten = Interval::new("1E-300".parse::<D>()?, "1E+500".parse()?)?;
        assert_eq!(
            ten.log10_with(&mut cx)?.into_bounds(),
            (D::from(-300), D::from(500))
        );
        assert_eq!(
            ten.log_base_with(&D::from(10), &mut cx)?,
            ten.log10_with(&mut cx)?
        );
        assert!(cx.status().is_empty());
        Ok(())
    }

    #[test]
    fn decimal_mpfr() -> Test {
        for line in include_str!("log_base.txt").lines() {
            let mut fields = line.split_whitespace();
            let p = fields.next().unwrap_or_default().parse()?;
            let [x, b, l, h] = [(); 4].map(|_| fields.next().unwrap_or_default());
            let mut cx = Context::new(p)?
                .with_rounding(Rounding::ZeroFiveUp)
                .with_traps(Status::INEXACT);
            cx.raise(Status::OVERFLOW);
            let input = Interval::singleton(x.parse::<D>()?)?;
            let base = b.parse::<D>()?;
            let expected = Interval::new(l.parse()?, h.parse()?)?;
            assert_eq!(input.log_base_with(&base, &mut cx)?, expected);
            let point = Ball::new(input.as_bounds().0.clone(), D::ZERO)?;
            let image = point.log_base_with(&base, &mut cx)?;
            let (lo, hi) = expected.as_bounds();
            assert!(image.contains(lo) && image.contains(hi));
            let mut exact = Context::UNLIMITED;
            assert_eq!(image.radius(), &exact.sub(hi, lo));
            assert_eq!(
                E::from(input).log_base_with(&base, &mut cx)?,
                E::from(expected)
            );
            assert_eq!(cx.rounding, Rounding::ZeroFiveUp);
            assert_eq!(cx.check(), Err(Status::INEXACT));
            assert!(cx.status().contains(Status::OVERFLOW | Status::ROUNDED));
        }
        Ok(())
    }

    #[test]
    fn ball_domains_and_exact_powers() -> Test {
        // [1, 4] maps to [0, 2] or [-2, 0] depending on the base.
        let x = Ball::new(D::new(25, 1), D::new(15, 1))?;
        let unit = Ball::new(D::ONE, D::ONE)?;
        let mut exact = Context::UNLIMITED;
        assert_eq!(x.log2_with(&mut exact)?, unit);
        let reversed = Ball::new(-D::ONE, D::ONE)?;
        assert_eq!(x.log_base_with(&D::new(5, 1), &mut exact)?, reversed);
        let span = Ball::new(D::new(505, 1), D::new(495, 1))?;
        assert_eq!(span.log10_with(&mut exact)?, unit);
        assert!(exact.status().is_empty());

        // An invalid base is rejected first. With a valid base the
        // positive center rounds down to zero in the input enclosure.
        let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
        let tiny = Ball::new(D::new(1, 5), D::ZERO)?;
        let invalid = tiny.log_base_with(&D::ONE, &mut cx);
        assert_eq!(invalid, Err(ConversionError::Invalid));
        assert!(cx.status().is_empty());
        assert_eq!(tiny.log10_with(&mut cx), Err(ConversionError::Invalid));
        assert!(cx.status().contains(Status::UNDERFLOW));
        Ok(())
    }

    #[test]
    fn precision_and_domain_errors() -> Test {
        let mut cx = Context::UNLIMITED;
        let x = Interval::singleton(D::from(3))?;
        for b in [D::ZERO, D::ONE, -D::ONE] {
            assert_eq!(x.log_base_with(&b, &mut cx), Err(ConversionError::Invalid));
        }
        assert_eq!(
            x.log_base_with(&D::INFINITY, &mut cx),
            Err(ConversionError::NonFinite)
        );
        for input in [E::<D>::empty(), E::nai()] {
            assert_eq!(input.log_base_with(&D::ONE, &mut cx)?, input);
        }
        assert_eq!(
            Interval::singleton(D::ZERO)?.log10_with(&mut cx),
            Err(ConversionError::Invalid)
        );
        assert!(cx.status().is_empty());
        assert_eq!(x.log2_with(&mut cx), Err(ConversionError::Range));
        assert!(cx.clear_status().contains(Status::INSUFFICIENT_STORAGE));
        let long = Interval::singleton(format!("1.{}1", "0".repeat(4096)).parse::<D>()?)?;
        let mut cx = Context::new(5)?;
        assert_eq!(
            long.log_base_with(&D::from(3), &mut cx),
            Err(ConversionError::Range)
        );
        assert!(cx.status().contains(Status::INSUFFICIENT_STORAGE));
        let mut cx = Context::new(3)?.with_exponents(-1, 1)?;
        let ray = E::new(None, Some("1E+150".parse::<D>()?));
        assert_eq!(ray.log10_with(&mut cx), Err(ConversionError::Range));
        assert!(cx.clear_status().contains(Status::OVERFLOW));
        Ok(())
    }
}
