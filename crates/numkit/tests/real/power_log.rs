//! Independent moments, signed Taylor remainders and both endpoint tails.
use numkit::{
    Context, Decimal as D, Rational as Q,
    real::{
        Bounds, PowerLog, RealError, TanhSinhStop as Stop,
        integrate_power_log_tanh_sinh as integrate,
    },
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn weight(a: u32, b: u32, m: u32) -> PowerLog {
    PowerLog {
        numerator: a,
        denominator: b,
        log_power: m,
    }
}

// With x=exp(−s), the full integral of x^j against this measure
// is m!/(j+a/b)^(m+1). All tested integers fit i128 and u128.
fn moment(w: PowerLog, j: u32) -> Result<Q, RealError> {
    let n = w.log_power + 1;
    let factorial = (1..n).product::<u32>();
    Ok(Q::new(
        i128::from(factorial) * i128::from(w.denominator).pow(n),
        u128::from(j * w.denominator + w.numerator).pow(n),
    )?)
}

fn contains(x: &Bounds, expected: &Q) -> Result<bool, RealError> {
    let (lo, hi) = x.as_bounds();
    Ok(&lo.to_rational()? <= expected && expected <= &hi.to_rational()?)
}

#[test]
fn all_log_powers_and_retained_degrees() -> Test {
    for (a, b, p) in [(1, 4096, 64), (5, 7, 48), (4096, 4096, 48)] {
        for m in 0..=4 {
            let w = weight(a, b, m);
            for k in 0..=8 {
                let r = integrate(w, 8, p, &D::new(1, 36), 0, |x| x.powi(k))?;
                assert_eq!(r.stop, Stop::Target, "{w:?} k={k} {:?}", r.bounds);
                assert!(contains(&r.bounds, &moment(w, k as u32)?)?, "{w:?} k={k}");
            }
        }
    }
    Ok(())
}

#[test]
fn reflected_polynomial_and_ordinary_weight() -> Test {
    // Right endpoint weight on x³, evaluated as (1−x)³ on left.
    for w in [
        weight(1, 1, 0),
        weight(1, 2, 0),
        weight(3, 4, 3),
        weight(1, 4096, 4),
    ] {
        let r = integrate(w, 3, 128, &D::new(1, 103), 0, |x| {
            x.constant(D::ONE)?.sub(x)?.powi(3)
        })?;
        let three = Q::from_integer(3);
        let expected =
            moment(w, 0)? - &three * moment(w, 1)? + &three * moment(w, 2)? - moment(w, 3)?;
        assert_eq!(r.stop, Stop::Target);
        assert!(contains(&r.bounds, &expected)?);
    }
    // Ordinary weight, both halves contribute even with signed cancellation.
    let r = integrate(weight(4, 4, 0), 1, 24, &D::ZERO, 0, |x| {
        x.add(x)?.sub(&x.constant(D::ONE)?)
    })?;
    assert_eq!(r.bounds, Bounds::singleton(D::ZERO)?);
    Ok(())
}

#[test]
fn exponential_series_and_nonzero_signed_remainder() -> Test {
    let w = weight(2, 3, 2);
    // Integrated alternating series for exp(−x) on [0,1]. The
    // absolute terms decrease, so adjacent sums enclose the answer.
    let mut sum = moment(w, 0)?;
    let mut coefficient = Q::ONE;
    for k in 1..=28 {
        coefficient = coefficient.checked_div(&Q::from_integer(-i128::from(k)))?;
        sum += &coefficient * moment(w, k)?;
    }
    let lower = &sum - (coefficient * moment(w, 29)?).checked_div(&Q::from_integer(29))?;
    let r = integrate(w, 6, 24, &D::new(1, 8), 32, |x| {
        x.constant(D::ZERO)?.sub(x)?.exp()
    })?;
    assert_eq!(r.stop, Stop::Target);
    assert!(r.splits > 0 && r.tail_splits > 0);
    assert!(contains(&r.bounds, &sum)? && contains(&r.bounds, &lower)?);
    assert!(r.bounds.width_with(&mut Context::new(28)?)? <= D::new(1, 8));
    Ok(())
}

#[test]
fn partial_remainders_and_repeated_partitions() -> Test {
    let w = weight(1, 2, 1);
    let mut prior: Option<Bounds> = None;
    for budget in [0, 1, 2, 4, 8, 16] {
        let mut calls = 0;
        let r = integrate(w, 1, 12, &D::ZERO, budget, |x| {
            calls += 1;
            x.mul(x)?.sub(x)
        })?;
        assert_eq!(r.stop, Stop::Budget);
        assert_eq!(calls, 2 + 2 * budget);
        assert!(contains(&r.bounds, &(moment(w, 2)? - moment(w, 1)?))?);
        if let Some(previous) = prior {
            assert!(previous.encloses(r.bounds.clone()));
        }
        prior = Some(r.bounds);
    }
    Ok(())
}

#[test]
fn tiny_panel_masses_survive_rounded_endpoint_contact() -> Test {
    // Keep uncertainty only on one tail of the identically zero
    // integrand. At t=6, w<10^−275 and the upper x bound rounds to 1.
    for right in [false, true] {
        let mut calls = 0;
        let r = integrate(weight(1, 4096, 4), 1, 8, &D::ZERO, 16, |x| {
            calls += 1;
            let tail = if calls <= 2 {
                (calls == 2) == right
            } else {
                calls % 2 == 0
            };
            if tail {
                assert!(x.domain().contains(if right { D::ONE } else { D::ZERO }));
                let loose = x.mul(x)?;
                loose.sub(&loose)
            } else {
                x.constant(D::ZERO)
            }
        })?;
        assert_eq!(
            (r.stop, r.splits, r.tail_splits, calls),
            (Stop::Stalled, 6, 6, 14)
        );
        let (lo, hi) = r.bounds.into_bounds();
        assert!(lo < D::ZERO && hi > D::ZERO);
        assert!(hi < D::new(1, if right { 1250 } else { 500 }));
    }
    Ok(())
}

#[test]
fn invalid_or_excessive_weights_precede_callbacks() {
    for (w, error) in [
        (weight(0, 1, 1), RealError::Domain),
        (weight(1, 0, 1), RealError::Domain),
        (weight(2, 1, 0), RealError::Domain),
        (weight(1, 4097, 0), RealError::Limit),
        (weight(1, 1, 5), RealError::Limit),
        (weight(u32::MAX, u32::MAX, u32::MAX), RealError::Limit),
    ] {
        let mut called = false;
        let result = integrate(w, 1, 8, &D::ZERO, 1, |_| {
            called = true;
            Err(RealError::Unresolved)
        });
        assert!(!called);
        assert_eq!(result, Err(error));
    }
}
