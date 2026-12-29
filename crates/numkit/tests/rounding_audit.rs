//! Adversarial cases at exact boundaries, near ties and beyond former cutoffs.
//! tools/rounding_audit.py verifies the three midpoint grids with integer fractions.
#![cfg(feature = "alloc")]

use core::cmp::Ordering;

use numkit::{
    Bid32, BigUint, Context, ConversionError, Decimal as D, MAX_EXPONENT as E, Rounding as R,
    Status,
    binary::{Context as C, Float as F},
    real::{BinaryReal, DecimalReal as X, RealError},
};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn an_included_negative_zero_does_not_prove_strict_negativity() -> Test {
    let cx = Context::new(3)?.with_exponents(-2, 2)?;
    let exact = -X::pi().sin().powi(2);
    assert!(!exact.round_with(&cx)?.is_sign_negative());
    assert!(!exact.round_to::<Bid32>(R::HalfEven)?.is_sign_negative());
    for x in [
        -X::pi().sin().powi(2),
        -(X::pi() * X::from(2)).sin().powi(2),
        -(X::from(2).pow(X::from(1) + X::from(1)) - X::from(4)).powi(2),
    ] {
        let mut e = x.evaluator();
        for _ in 0..3 {
            e.step()?;
            if let Some(d) = e.try_round_with(&cx)? {
                assert!(d.is_zero() && !d.is_sign_negative());
            }
            if let Some(d) = e.try_round_to::<Bid32>(R::HalfEven)? {
                assert!(d.is_zero() && !d.is_sign_negative());
            }
        }
    }
    let x = -BinaryReal::pi().sin().powi(2);
    let mut e = x.evaluator();
    e.step()?;
    let tiny = C::new(3)?.with_exponents(-2, 2)?;
    if let Some(z) = e.try_round_with(&tiny)? {
        assert!(z.is_zero() && !z.is_sign_negative());
    }
    // Keep a genuine two-sided equality probe independent of any
    // sin(pi) simplification. Squaring gives a closed contact at zero.
    macro_rules! contact {
        ($real:ident, $context:ident) => {{
            let x = -($real::from(1).sin().powi(2) + $real::from(1).cos().powi(2) - $real::from(1))
                .powi(2);
            let mut e = x.evaluator();
            e.refine_with(&$context::new(256)?)?;
            let b = e.bounds().ok_or("missing enclosure")?;
            assert!(!b.is_singleton() && b.contains_zero());
            assert_eq!(e.try_sign()?, None);
            assert!(
                e.try_round_with(&$context::new(3)?.with_exponents(-2, 2)?)?
                    .is_none()
            );
            assert!(e.try_round_to::<Bid32>(R::HalfEven)?.is_none());
        }};
    }
    contact!(X, Context);
    contact!(BinaryReal, C);
    let negative_binary = BinaryReal::try_from(F::from_parts(true, BigUint::ONE, -500)?)?;
    assert!(negative_binary.round_with(&tiny)?.is_sign_negative());
    assert!(
        negative_binary
            .round_to::<Bid32>(R::HalfEven)?
            .is_sign_negative()
    );
    let negative = X::try_from(D::new(-1, 200))?;
    assert!(negative.round_with(&cx)?.is_sign_negative());
    assert!(negative.round_to::<Bid32>(R::HalfEven)?.is_sign_negative());
    Ok(())
}

#[test]
fn exact_and_nearby_binary_logs() -> Test {
    for (x, b) in [(3, 9), (6, 36), (7, 49), (9, 81)] {
        for mode in [R::Floor, R::Ceiling, R::HalfEven] {
            let mut cx = C::new(8)?.with_rounding(mode);
            assert_eq!(cx.log_base(&F::from(x), &F::from(b)), F::from(0.5));
            assert_eq!(cx.status(), Status::EMPTY);
        }
    }
    let b = BigUint::from(9u8) << 512usize;
    for (sig, mode, want) in [
        (&b - 1u8, R::Ceiling, 0.50390625),
        (&b + 1u8, R::Floor, 0.498046875),
    ] {
        let mut cx = C::new(8)?.with_rounding(mode);
        assert_eq!(
            cx.log_base(&F::from(3), &F::from_parts(false, sig, -512)?),
            F::from(want)
        );
        assert_eq!(cx.status(), Status::ROUNDED | Status::INEXACT);
    }
    Ok(())
}

#[test]
fn binary_exp_straddles_five_quarters() -> Test {
    let n="2991865876826214397989906512715563783463097963631840454095389554907943584457548086123151018886718868326449391131203034475197010128131056673305068570096362".parse::<BigUint>().map_err(|_|"bad grid")?;
    for i in 0..=1u8 {
        let f = F::from_parts(false, &n + i, -512)?;
        let mut t = C::new(2)?;
        let want = if i == 0 { F::ONE } else { F::from(1.5) };
        assert_eq!(t.exp(&f), want);
        assert_eq!(BinaryReal::from_exact(f)?.exp().round_with(&t)?, want);
    }
    Ok(())
}

type Grid = [(D, D, D); 2];

fn grids() -> Result<Grid, Box<dyn std::error::Error>> {
    let p="11750309741540459713510785677094926377799517500934925822969068079189070478869126990064485267005656135467648498".parse::<BigUint>().map_err(|_|"bad grid")?;
    let x="13353139262452262314634362093134997458941567349890457390264987854260100315701487902993148240138453563294274885".parse::<BigUint>().map_err(|_|"bad grid")?;
    Ok([
        (
            D::from_parts(false, p.clone(), -110)?,
            D::from_parts(false, x.clone(), -110)?,
            D::new(12, 2),
        ),
        (
            D::from_parts(false, p + 1u8, -110)?,
            D::from_parts(false, x + 1u8, -110)?,
            D::new(13, 2),
        ),
    ])
}

#[test]
fn weibull_forward_and_inverse_straddle_one_eighth() -> Test {
    let one = D::ONE;
    for (p, x, want) in grids()? {
        let mut c = Context::new(2)?;
        let both = (c.weibull_inv(&p, &one, &one), c.weibull_cdf(&x, &one, &one));
        assert_eq!(both, (want.clone(), want.clone()));
        let ten = D::from(10);
        let mut exact = Context::UNLIMITED;
        let scaled_x = exact.mul(&x, &ten);
        let scaled_want = exact.mul(&want, &ten);
        assert_eq!(c.weibull_cdf(&scaled_x, &one, &ten), want);
        assert_eq!(c.weibull_inv(&p, &one, &ten), scaled_want);
        assert_eq!(c.gamma_cdf(&scaled_x, &one, &ten), want);
        assert_eq!(c.gamma_inv(&p, &one, &ten), scaled_want);
    }
    Ok(())
}

#[test]
fn gamma_probabilities_straddle_one_eighth() -> Test {
    for (p, x, want) in grids()? {
        let mut c = Context::new(2)?;
        assert_eq!(c.gamma_p(&D::ONE, &x), want);
        assert_eq!(c.gamma_p_inv(&D::ONE, &p), want);
    }
    Ok(())
}

#[test]
fn binary_workspace_boundary() -> Test {
    for p in [299904, 299905] {
        let mut c = C::new(p)?;
        let value = c.exp(&F::ONE);
        assert!(value.is_finite() && value > F::from(2) && value < F::from(3));
        assert_eq!(c.status(), Status::ROUNDED | Status::INEXACT);
    }
    Ok(())
}

#[test]
fn permanent_overflow_from_carry_and_power() -> Test {
    let big = X::try_from(D::from_parts(false, 2u8.into(), E)?)?;
    for x in [&big * X::from(6), big.powi(2)] {
        assert_eq!(
            x.evaluator().step(),
            Err(RealError::Arithmetic(ConversionError::Range))
        );
    }
    Ok(())
}

#[test]
fn open_boundaries_resolve_in_one_pass() -> Test {
    let cx = Context::new(3)?.with_exponents(-2, 2)?;
    for x in [
        X::try_from(D::new(-1, -19))?.exp(),
        X::try_from(D::new(1, -10))?.normal_sf(),
    ] {
        let mut e = x.evaluator();
        e.step()?;
        assert_eq!(e.try_sign()?, Some(Ordering::Greater));
        assert_eq!(
            e.try_round_with(&cx.with_rounding(R::Ceiling))?,
            Some(D::new(1, 4))
        );
        assert_eq!(e.try_round_with(&cx)?, Some(D::ZERO));
        let fixed = e
            .try_round_to::<Bid32>(R::Ceiling)?
            .ok_or("open underflow")?;
        assert_eq!(fixed.to_string(), "1E-101");
        let mut neg = (-x).evaluator();
        neg.step()?;
        assert!(
            neg.try_round_with(&cx)?
                .ok_or("negative underflow")?
                .is_sign_negative()
        );
    }
    Ok(())
}

#[test]
fn tanh_does_not_require_representable_cosh() -> Test {
    for s in [-1, 1] {
        let mut e = X::try_from(D::new(s, -19))?.tanh().evaluator();
        e.step()?;
        let cx = Context::new(3)?;
        assert_eq!(e.try_round_with(&cx)?, Some(D::from(s)));
        assert_eq!(
            e.try_round_with(&cx.with_rounding(R::Down))?,
            Some(D::new(s * 999, 3))
        );
    }
    Ok(())
}

#[test]
fn expression_shape_and_padding_do_not_hide_rationals() -> Test {
    let cx = Context::new(3)?.with_rounding(R::Ceiling);
    for (x, want) in [
        (X::from(9).pow(X::try_from(D::new(5, 1))?), 3),
        (
            X::from(9).pow(X::try_from(
                "0.50000000000000000000000000000000000000".parse::<D>()?,
            )?),
            3,
        ),
        (X::from(8).pow(X::from(1) / X::from(3)), 2),
        (X::from(8).pow(X::from(1) / (X::from(2) + X::from(1))), 2),
        (X::from(2).pow(X::from(1) + X::from(1)), 4),
        (X::from(2).powi(2).log(X::from(2)), 2),
    ] {
        let mut e = x.evaluator();
        e.refine_with(&Context::new(128)?)?;
        assert_eq!(e.try_round_with(&cx)?, Some(D::from(want)));
    }
    Ok(())
}

#[test]
fn logarithm_weights_have_no_affine_cutoff() -> Test {
    for k in [4096, 4097, 100000000] {
        let a = X::try_from(D::new(1, k))?;
        let b = X::try_from(D::new(2, k))?;
        let expr = a * X::from(4).ln() - b * X::from(2).ln();
        let mut e = expr.evaluator();
        e.step()?;
        assert_eq!(e.try_sign()?, Some(Ordering::Equal));
    }
    Ok(())
}

#[test]
fn interruption_preserves_nodes_and_large_angles_return_promptly() -> Test {
    let x = X::from(3) + X::pi();
    let mut e = x.evaluator();
    assert!(!e.step_with_budget(3)?);
    assert!(e.bounds().is_none());
    e.step()?;
    let mut whole = x.evaluator();
    whole.step()?;
    assert_eq!(e.progress(), whole.progress());
    assert_eq!(e.bounds(), whole.bounds());
    assert_eq!(e.try_round_with(&Context::new(3)?)?, Some(D::new(614, 2)));
    let x = X::try_from(D::new(1, -100_000_000))?.sin();
    let mut e = x.evaluator();
    assert!(e.step_with_budget(10)?);
    assert!(e.bounds().ok_or("missing coarse result")?.contains_zero());
    Ok(())
}

#[test]
fn packed_constants_work_in_non_test_library_builds() -> Test {
    let mut c = Context::new(7)?;
    let p = D::new(46, 2);
    let a = D::new(125, 3);
    let x = c.gamma_p_inv(&a, &p);
    assert!(x > D::ZERO && x < D::new(1, 2));
    let mut high = Context::new(16)?;
    assert!(high.gamma_p(&a, &x) > D::new(45999, 5));
    assert!(high.gamma_p(&a, &x) < D::new(46001, 5));
    Ok(())
}

#[test]
fn exponential_overflow_after_reduction() -> Test {
    let x = BinaryReal::try_from(F::from(1_000_000_000_000_000_000u64))?;
    let mut e = x.exp().evaluator();
    for _ in 0..6 {
        if e.step() == Err(RealError::Arithmetic(ConversionError::Range)) {
            return Ok(());
        }
    }
    Err("no range proof".into())
}

#[test]
fn exact_beta_beyond_the_small_binomial_table() -> Test {
    // I_(1/2)(65, 2) = (66 + 1) / 2^66.
    let mut c = Context::new(80)?.with_rounding(R::Floor);
    let want = c.div(&D::from(67), &D::from(1u128 << 66));
    assert_eq!(
        c.regularized_beta(&D::new(5, 1), &D::from(65), &D::from(2)),
        want
    );
    assert!(c.status().is_empty());
    Ok(())
}

#[test]
fn exact_binary_conversion_above_ten_million() -> Test {
    C::new(10_000_001)?;
    let x = F::from_parts(false, BigUint::from(1u8), -10_000_001)?;
    let (_, denominator) = x.to_ratio()?;
    assert_eq!(denominator.bits(), 10_000_002);
    Ok(())
}

#[test]
fn wide_power_components_and_exact_binary_cube() -> Test {
    let n = 4_294_967_297i64;
    let base = X::try_from(D::from_parts(false, BigUint::ONE, n)?)?;
    let exponent = X::try_from(D::from(n))?;
    let mut root = base.pow(X::from(1) / exponent.clone()).evaluator();
    root.step()?;
    let c = Context::new(5)?.with_rounding(R::Ceiling);
    assert_eq!(root.try_round_with(&c)?, Some(D::from(10)));
    let mut power = X::from(10).pow(exponent).evaluator();
    power.step()?;
    assert_eq!(
        power.try_round_with(&c)?,
        Some(D::from_parts(false, BigUint::ONE, n)?)
    );
    let mut cube = BinaryReal::from(27)
        .pow(BinaryReal::from(1) / BinaryReal::from(3))
        .evaluator();
    cube.step()?;
    assert_eq!(
        cube.try_round_with(&C::new(5)?.with_rounding(R::Ceiling))?,
        Some(F::from(3))
    );
    Ok(())
}

#[test]
fn binary_gamma_extreme_odd_significand() -> Test {
    for neg in [true, false] {
        let x = F::from_parts(neg, BigUint::from(3u8), -E)?;
        for mode in [R::Floor, R::Ceiling, R::HalfEven] {
            let mut c = C::new(9)?.with_rounding(mode);
            let mut reference = c;
            assert_eq!(c.gamma(&x), reference.div(&F::ONE, &x));
            assert_eq!(c.status(), reference.status());
        }
    }
    Ok(())
}

#[test]
fn exact_transformed_densities_and_tails_do_not_raise_inexact() -> Test {
    let two = D::from(2);
    let four = D::from(4);
    for mode in [R::Floor, R::Ceiling, R::HalfEven] {
        let mut c = Context::new(8)?.with_rounding(mode);
        assert_eq!(c.beta_pdf(&D::new(5, 1), &two, &two), D::new(15, 1));
        assert_eq!(c.student_t_pdf(&D::ZERO, &four), D::new(375, 3));
        assert_eq!(c.student_t_sf(&D::new(15, 1), &four), D::new(104, 3));
        assert_eq!(c.f_pdf(&D::ONE, &four, &four), D::new(375, 3));
        assert!(c.status().is_empty());
    }
    Ok(())
}
