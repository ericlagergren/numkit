//! F distribution cuts checked against elementary rational identities.
#![cfg(feature = "special")]

use numkit::{Context, Decimal as D, Rounding as R, Status};

type Test = Result<(), Box<dyn std::error::Error>>;

const MODES: [R; 10] = [
    R::Ceiling,
    R::Floor,
    R::Down,
    R::Up,
    R::ZeroFiveUp,
    R::HalfEven,
    R::HalfDown,
    R::HalfUp,
    R::HalfFloor,
    R::HalfCeiling,
];

/// A point on the specified side at one part in 10^12. In each
/// application the true answer lies strictly between the supplied
/// boundary and this proxy, with no other rounding cuts in between.
fn side(x: &D, below: bool) -> D {
    let mut exact = Context::UNLIMITED;
    exact.mul(
        x,
        &D::new(
            if below {
                999_999_999_999
            } else {
                1_000_000_000_001
            },
            12,
        ),
    )
}

#[test]
fn symmetric_medians_and_density() -> Test {
    let half = D::new(5, 1);
    let one = D::ONE;
    for d in [D::new(1, 12), D::new(125, 3), D::from(4), D::from(999_999)] {
        for direction in [-1, 1] {
            let mut exact = Context::UNLIMITED;
            let x = exact.add(&one, &D::new(direction, 80));
            let p = exact.add(&half, &D::new(direction, 80));
            let below = direction < 0;
            for mode in MODES {
                let mut cx = Context::new(8)?
                    .with_rounding(mode)
                    .with_traps(Status::INEXACT);
                let mut reference = cx;
                cx.raise(Status::CLAMPED);
                assert_eq!(cx.f_cdf(&x, &d, &d), reference.round(&side(&half, below)));
                assert_eq!(cx.f_sf(&x, &d, &d), reference.round(&side(&half, !below)));
                assert_eq!(cx.f_inv(&p, &d, &d), reference.round(&side(&one, below)));
                assert_eq!(cx.f_isf(&p, &d, &d), reference.round(&side(&one, !below)));
                if d == D::from(4) {
                    // 6x/(1+x)^4 is decreasing around x = 1.
                    assert_eq!(
                        cx.f_pdf(&x, &d, &d),
                        reference.round(&side(&D::new(375, 3), !below))
                    );
                }
                assert_eq!(cx.check(), Err(Status::INEXACT));
                assert_eq!(
                    cx.status(),
                    Status::CLAMPED | Status::INEXACT | Status::ROUNDED
                );
            }
        }
    }
    Ok(())
}

#[test]
fn f_four_tails_on_both_sides_of_one() -> Test {
    // For d=e=4, P(t)=t²(3+t)/(1+t)³, Q(1/t)=P(t).
    // At t ≤ 10^-80 this is just below 3t². Substitution of
    // t(1+10^-12) gives a strict upper bracket for inv(3t²).
    // The reciprocal reverses those inequalities for isf.
    let d = D::from(4);
    for k in [80, 200_000, 400_000] {
        let t = D::new(1, k);
        let r = D::new(1, -k);
        let p = D::new(3, 2 * k);
        for mode in MODES {
            let mut cx = Context::new(8)?.with_rounding(mode);
            let mut reference = cx;
            let small = reference.round(&side(&p, true));
            assert_eq!(cx.f_cdf(&t, &d, &d), small, "{k} {mode:?}");
            assert_eq!(cx.f_sf(&r, &d, &d), small, "{k} {mode:?}");
            assert_eq!(
                cx.f_pdf(&t, &d, &d),
                reference.round(&side(&D::new(6, k), true))
            );
            assert_eq!(
                cx.f_pdf(&r, &d, &d),
                reference.round(&side(&D::new(6, 3 * k), true))
            );
            if k <= 200_000 && (k == 80 || matches!(mode, R::Ceiling | R::Floor)) {
                assert_eq!(cx.f_inv(&p, &d, &d), reference.round(&side(&t, false)));
                assert_eq!(cx.f_isf(&p, &d, &d), reference.round(&side(&r, true)));
            }
            assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
        }
    }
    Ok(())
}

#[test]
fn asymmetric_exact_cuts_and_ties() -> Test {
    // F(4,2) has CDF (2x/(1+2x))². At x=1/2 the
    // probabilities are 1/4 and 3/4, both half ties at p=1.
    // At x=1/8 the lower tail is .04, so inv(.04) ties at p=2.
    let d = D::from(4);
    let e = D::from(2);
    for direction in [-1, 0, 1] {
        let mut exact = Context::UNLIMITED;
        let delta = D::new(direction, 80);
        let x = exact.add(&D::new(5, 1), &delta);
        let p = exact.add(&D::new(4, 2), &delta);
        let q = exact.sub(&D::ONE, &p);
        let shifted = |v: D, below: bool| if direction == 0 { v } else { side(&v, below) };
        for mode in MODES {
            let mut cx = Context::new(1)?.with_rounding(mode);
            let mut reference = cx;
            assert_eq!(
                cx.f_cdf(&x, &d, &e),
                reference.round(&shifted(D::new(25, 2), direction < 0))
            );
            assert_eq!(
                cx.f_sf(&x, &d, &e),
                reference.round(&shifted(D::new(75, 2), direction > 0))
            );
            let mut cx = Context::new(2)?.with_rounding(mode);
            let mut reference = cx;
            let answer = reference.round(&shifted(D::new(125, 3), direction < 0));
            assert_eq!(cx.f_inv(&p, &d, &e), answer, "{mode:?} {direction}");
            assert_eq!(cx.f_isf(&q, &d, &e), answer, "{mode:?} {direction}");
        }
    }
    let mut cx = Context::new(4)?;
    assert_eq!(cx.f_inv(&D::new(4, 2), &d, &e), D::new(125, 3));
    assert_eq!(cx.f_pdf(&D::new(125, 3), &d, &e), D::new(512, 3));
    assert!(cx.status().is_empty());
    Ok(())
}

#[test]
fn clamping_and_subnormal_flags() -> Test {
    let d = D::from(4);
    let tiny = D::new(1, 80);
    for emin in [-159, -152] {
        for mode in MODES {
            let mut cx = Context::new(8)?
                .with_exponents(emin, 8)?
                .with_clamp(true)
                .with_rounding(mode);
            let mut reference = cx;
            let value = cx.f_cdf(&tiny, &d, &d);
            let expected = reference.round(&side(&D::new(3, 160), true));
            assert_eq!(value.to_string(), expected.to_string());
            assert_eq!(cx.status(), reference.status(), "{emin} {mode:?}");
        }
    }
    Ok(())
}

#[test]
fn tails_at_the_global_exponent_limit() -> Test {
    let (two, four, sixty_four) = (D::from(2), D::from(4), D::from(64));
    let small: D = "1e-500000000000000000".parse()?;
    let smaller: D = "1e-600000000000000000".parse()?;
    let large: D = "1e500000000000000000".parse()?;
    let larger: D = "1e600000000000000000".parse()?;
    let beyond_emax: D = "1e1000000000000000000".parse()?;
    let one_square: D = "1e-1000000000000000000".parse()?;
    let three_squares: D = "3e-1000000000000000000".parse()?;
    let six_smaller: D = "6e-600000000000000000".parse()?;
    let below_etiny: D = "1e-1000000000000000010".parse()?;
    for mode in MODES {
        let mut cx = Context::new(6)?.with_rounding(mode);
        let mut reference = cx;
        let expected = reference.round(&side(&one_square, true));
        assert_eq!(cx.f_pdf(&large, &two, &two), expected, "{mode:?}");
        assert_eq!(cx.clear_status(), reference.clear_status());
        let expected = reference.round(&below_etiny);
        assert_eq!(cx.f_pdf(&larger, &two, &two), expected, "{mode:?}");
        assert_eq!(cx.clear_status(), reference.clear_status());
        let expected = reference.round(&side(&one_square, true));
        assert_eq!(cx.f_sf(&beyond_emax, &two, &two), expected, "{mode:?}");
        assert_eq!(cx.clear_status(), reference.clear_status());
        let expected = reference.round(&side(&three_squares, true));
        assert_eq!(cx.f_cdf(&small, &four, &four), expected, "{mode:?}");
        assert_eq!(cx.clear_status(), reference.clear_status());
        let expected = reference.round(&side(&three_squares, true));
        assert_eq!(cx.f_sf(&large, &four, &four), expected, "{mode:?}");
        assert_eq!(cx.clear_status(), reference.clear_status());
        let expected = reference.round(&side(&six_smaller, true));
        assert_eq!(cx.f_pdf(&smaller, &four, &four), expected, "{mode:?}");
        assert_eq!(cx.clear_status(), reference.clear_status());
        // 1 - (1+1/(32x))^-32 is just below 1/x. Terms of its
        // comparison polynomial have exponent magnitudes beyond i64.
        let expected = reference.round(&side(&small, true));
        assert_eq!(cx.f_sf(&large, &sixty_four, &two), expected, "{mode:?}");
        assert_eq!(cx.clear_status(), reference.clear_status());
        let expected = reference.round(&side(&one_square, true));
        assert_eq!(
            cx.f_sf(&beyond_emax, &sixty_four, &two),
            expected,
            "{mode:?}"
        );
        assert_eq!(cx.clear_status(), reference.clear_status());
    }
    Ok(())
}

#[test]
fn fisher_density_with_a_large_variate() -> Test {
    let (two, four, six) = (D::from(2), D::from(4), D::from(6));
    let beyond_emax: D = "1e1000000000000000000".parse()?;
    let far_below_etiny: D = "1e-1000000000000000010".parse()?;
    let near_cut: D = "1e250000000000000001".parse()?;
    let leading: D = "81e-1000000000000000004".parse()?;
    for mode in MODES {
        let mut cx = Context::new(6)?.with_rounding(mode);
        let mut reference = cx;
        // When x exceeds emax these densities are below half a unit
        // at etiny. Upward modes must still return a positive value.
        let expected = reference.round(&far_below_etiny);
        for (d, e) in [(&four, &four), (&two, &four), (&four, &two), (&two, &six)] {
            assert_eq!(cx.f_pdf(&beyond_emax, d, e), expected, "{d} {e} {mode:?}");
            assert_eq!(cx.clear_status(), reference.status(), "{d} {e} {mode:?}");
        }
        reference.clear_status();
        // For F(2,6), f(x)=(1+x/3)^-4 is just below 81/x^4.
        let expected = reference.round(&side(&leading, true));
        assert_eq!(cx.f_pdf(&near_cut, &two, &six), expected, "{mode:?}");
        assert_eq!(cx.clear_status(), reference.clear_status());
        // At x=3 the same density is 1/16, a midpoint at p=2.
        for p in [2, 6] {
            let mut cx = Context::new(p)?.with_rounding(mode);
            let mut reference = cx;
            let expected = reference.round(&D::new(625, 4));
            assert_eq!(cx.f_pdf(&D::from(3), &two, &six), expected, "{p} {mode:?}");
            assert_eq!(cx.status(), reference.status());
        }
    }
    Ok(())
}
