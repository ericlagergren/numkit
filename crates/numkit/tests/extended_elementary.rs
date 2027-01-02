//! Extended domains, one-sided limits and directed endpoint comparisons.

use core::fmt::Debug;

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64, ConversionError, DecimalExpRound,
    DecimalHyperbolicRound, DecimalTrigRound,
    Decoration::{Com, Dac, Trv},
    DotNetDecimal, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, ExtendedInterval as E, Fixed32, Fixed64,
    Fixed96, Fixed128, Fixed256, Interval, IntervalEndpoint, Numeric, Scaled96, Scaled128,
    Scaled256,
};

type Test = Result<(), ConversionError>;

fn finite<T: DecimalExpRound + DecimalHyperbolicRound + DecimalTrigRound + Debug>() -> Test {
    let (z, one, tiny) = (T::ZERO, T::ONE, T::MIN_POSITIVE_SUBNORMAL);
    let half = T::parse_exact("0.5").map_err(|_| ConversionError::Invalid)?;
    let two = T::parse_exact("2").map_err(|_| ConversionError::Invalid)?;
    let minus_one = one.try_neg()?;
    macro_rules! same {
        ($x:expr, $($f:ident),+) => {{
            let x = $x;
            let extended = E::from(x);
            $(assert_eq!(extended.$f(),x.$f().map(E::from),"{} on {x:?}",stringify!($f));)+
        }};
    }
    for (a, b) in [
        (z.try_neg()?, z),
        (tiny.try_neg()?, tiny),
        (half.try_neg()?, half),
        (minus_one, one),
        (minus_one, two),
    ] {
        let x = Interval::new(a, b)?;
        same!(
            x, try_cbrt, try_exp, try_exp2, try_exp10, try_exp_m1, try_sinh, try_cosh, try_tanh,
            try_asinh, try_atan
        );
        if b <= one {
            same!(x, try_asin, try_acos);
        }
        if a > minus_one && b < one {
            same!(x, try_ln_1p, try_atanh);
        }
    }
    for x in [Interval::new(tiny, half)?, Interval::new(one, two)?] {
        same!(x, try_ln, try_log2, try_log10);
    }
    same!(Interval::new(one, two)?, try_acosh);
    for x in [E::<T>::empty(), E::<T>::ill()] {
        macro_rules! unchanged {
            ($($f:ident),+) => {$(assert_eq!(x.$f()?,x);)+};
        }
        unchanged!(
            try_cbrt, try_exp, try_exp2, try_exp10, try_exp_m1, try_ln, try_ln_1p, try_log2,
            try_log10, try_sinh, try_cosh, try_tanh, try_asinh, try_acosh, try_atanh, try_asin,
            try_acos, try_atan
        );
    }
    Ok(())
}

fn domains<T: DecimalExpRound + DecimalHyperbolicRound + DecimalTrigRound + Debug>() -> Test {
    let z = T::ZERO;
    let one = T::ONE;
    let minus = one.try_neg()?;
    let span = |a, b| E::new(Some(a), Some(b));
    let lower = |b| E::new(None, Some(b));
    let upper = |a| E::new(Some(a), None);
    let all = E::<T>::entire();
    let empty = E::empty();
    let check = |image: E<T>, set: E<T>, d| {
        assert_eq!(image.bounds(), set.bounds());
        assert_eq!(image.decoration(), d);
    };
    check(all.try_exp()?, upper(z), Dac);
    check(all.try_exp2()?, upper(z), Dac);
    check(all.try_exp10()?, upper(z), Dac);
    check(lower(z).try_exp10()?, span(z, one), Dac);
    check(upper(z).try_exp10()?, upper(one), Dac);
    check(all.try_exp_m1()?, upper(minus), Dac);
    check(lower(z).try_exp()?, span(z, one), Dac);
    check(upper(z).try_exp2()?, upper(one), Dac);
    for x in [
        all.try_ln()?,
        all.try_log2()?,
        all.try_log10()?,
        all.try_ln_1p()?,
        all.try_atanh()?,
    ] {
        check(x, all, Trv);
    }
    for zero in [z, z.try_neg()?] {
        for input in [lower(zero), span(minus, zero), span(zero, zero)] {
            assert_eq!(input.try_ln()?, empty);
            assert_eq!(input.try_log10()?, empty);
            assert_eq!(input.try_log2()?, empty);
        }
        let x = span(zero, one);
        for y in [x.try_ln()?, x.try_log10()?, x.try_log2()?] {
            check(y, lower(z), Trv);
        }
        check(upper(zero).try_ln()?, all, Trv);
    }
    check(upper(one).try_ln()?, upper(z), Dac);
    check(span(one, one).try_ln()?, span(z, z), Com);
    check(lower(minus).try_ln_1p()?, empty, Trv);
    check(span(minus, z).try_ln_1p()?, lower(z), Trv);
    check(
        span(minus.next_up(), z).try_ln_1p()?,
        E::from(Interval::new(minus.next_up(), z)?.try_ln_1p()?),
        Com,
    );
    for x in [all.try_sinh()?, all.try_asinh()?, all.try_cbrt()?] {
        check(x, all, Dac);
    }
    check(all.try_cosh()?, upper(one), Dac);
    check(all.try_tanh()?, span(minus, one), Dac);
    check(all.try_acosh()?, upper(z), Trv);
    check(lower(one).try_acosh()?, span(z, z), Trv);
    check(upper(one).try_acosh()?, upper(z), Dac);
    assert_eq!(lower(one.next_down()).try_acosh()?, empty);
    check(lower(z).try_atanh()?, lower(z), Trv);
    check(upper(z).try_atanh()?, upper(z), Trv);
    assert_eq!(lower(minus).try_atanh()?, empty);
    assert_eq!(upper(one).try_atanh()?, empty);
    let inside = Interval::new(minus.next_up(), one.next_down())?;
    check(
        E::from(inside).try_atanh()?,
        E::from(inside.try_atanh()?),
        Com,
    );
    check(span(minus, z).try_atanh()?, lower(z), Trv);
    check(span(z, one).try_atanh()?, upper(z), Trv);
    let unit = Interval::new(minus, one)?;
    let angles = E::from(unit.try_asin()?);
    check(all.try_atan()?, angles, Dac);
    check(all.try_asin()?, angles, Trv);
    check(all.try_acos()?, E::from(unit.try_acos()?), Trv);
    check(upper(one).try_acos()?, span(z, z), Trv);
    assert_eq!(upper(one.next_up()).try_asin()?, empty);
    assert_eq!(lower(minus.next_down()).try_acos()?, empty);
    // A later bounded image cannot strengthen a previous partial evaluation.
    let weak = span(minus, one).try_sqrt()?;
    assert_eq!(weak.try_exp()?.decoration(), Trv);
    assert_eq!(weak.try_exp10()?.decoration(), Trv);
    assert_eq!(weak.try_asin()?.decoration(), Trv);
    assert_eq!(weak.try_cosh()?.decoration(), Trv);
    Ok(())
}

fn extremes<T: DecimalExpRound + DecimalHyperbolicRound + Debug>() -> Test {
    let max = E::new(Some(T::MAX), None);
    let min = E::new(None, Some(T::MIN));
    let range = Err(ConversionError::Range);
    assert_eq!(max.try_exp(), range);
    assert_eq!(max.try_exp2(), range);
    assert_eq!(max.try_exp10(), range);
    assert_eq!(max.try_exp_m1(), range);
    assert_eq!(max.try_sinh(), range);
    assert_eq!(max.try_cosh(), range);
    assert_eq!(min.try_sinh(), range);
    assert_eq!(min.try_cosh(), range);
    for x in [min.try_exp()?, min.try_exp2()?, min.try_exp10()?] {
        assert_eq!(
            x.bounds(),
            Some((Some(T::ZERO), Some(T::MIN_POSITIVE_SUBNORMAL)))
        );
        assert_eq!(x.decoration(), Dac);
    }
    // Irrelevant finite extremes must not overflow an unbounded cosh image.
    for x in [E::new(Some(T::MIN), None), E::new(None, Some(T::MAX))] {
        assert_eq!(x.try_cosh()?, E::new(Some(T::ONE), None));
    }
    let x = E::new(Some(T::ZERO.try_neg()?), Some(T::ZERO));
    for y in [x.try_exp_m1()?, x.try_ln_1p()?, x.try_tanh()?] {
        let Some((Some(l), Some(h))) = y.bounds() else {
            return Err(ConversionError::Invalid);
        };
        assert!(l.is_zero() && h.is_zero());
        assert!(l.is_sign_negative() && !h.is_sign_negative());
    }
    Ok(())
}

macro_rules! formats {
    ($f:ident) => {{
        $f::<Bid32>()?;
        $f::<Bid64>()?;
        $f::<Bid96>()?;
        $f::<Bid128>()?;
        $f::<Bid256>()?;
        $f::<Dpd32>()?;
        $f::<Dpd64>()?;
        $f::<Dpd96>()?;
        $f::<Dpd128>()?;
        $f::<Dpd256>()?;
        Ok(())
    }};
}

#[test]
fn finite_endpoints_and_missing_sets() -> Test {
    formats!(finite)
}

#[test]
fn whole_line_rays_and_clipped_domains() -> Test {
    formats!(domains)
}

#[test]
fn overflow_directed_underflow_and_zero_signs() -> Test {
    formats!(extremes)
}

#[test]
fn fixed_cube_roots() -> Test {
    fn check<T: IntervalEndpoint + core::str::FromStr + Debug>() -> Test {
        let parse = |s: &str| s.parse::<T>().map_err(|_| ConversionError::Invalid);
        let (a, b) = (parse("-8")?, parse("27")?);
        let x = Interval::new(a, b)?;
        assert_eq!(E::from(x).try_cbrt()?, E::from(x.try_cbrt()?));
        assert_eq!(
            E::new(None, Some(a)).try_cbrt()?,
            E::new(None, Some(parse("-2")?))
        );
        assert_eq!(
            E::new(Some(b), None).try_cbrt()?,
            E::new(Some(parse("3")?), None)
        );
        Ok(())
    }
    check::<Fixed32<1>>()?;
    check::<Fixed64<1>>()?;
    check::<Fixed96<1>>()?;
    check::<Fixed128<1>>()?;
    check::<Fixed256<1>>()?;
    check::<Numeric<5, 1>>()?;
    check::<Compact64>()?;
    check::<DotNetDecimal>()?;
    check::<Scaled96>()?;
    check::<Scaled128>()?;
    check::<Scaled256>()
}
