//! Exact maximum errors and independent witnesses for supplied approximants.
#![cfg(feature = "alloc")]

use numkit::{ConversionError, Rational as Q, RationalPolynomial as P};

type Test = Result<(), ConversionError>;

fn poly<const N: usize>(a: [i128; N]) -> P {
    P::new(a.map(Q::from_integer))
}

fn pow2(n: i32) -> Result<Q, ConversionError> {
    Q::from_integer(2).checked_powi(n)
}

#[test]
fn constants_singletons_and_identical_inputs() -> Test {
    let x = poly([1, 0]);
    let c = Q::new(5, 7)?;
    for steps in [0, 128] {
        let domain = -Q::ONE..=Q::ONE;
        for (p, q, exact) in [
            (&P::ZERO, &P::ZERO, Q::ZERO),
            (&x, &x, Q::ZERO),
            (&poly([-2]), &poly([3]), Q::from_integer(5)),
            (&x, &P::new([c.clone()]), &c + Q::ONE),
        ] {
            let bounds = p.uniform_error_bounds(q, domain.clone(), steps)?;
            assert_eq!(bounds, exact.clone()..=exact);
        }
        let point = c.clone()..=c.clone();
        let bounds = poly([1, 0, 0]).uniform_error_bounds(&x, point, steps)?;
        assert_eq!(bounds, Q::new(10, 49)?..=Q::new(10, 49)?);
    }
    Ok(())
}

#[test]
fn cubic_against_irrational_maximum_after_large_translation() -> Test {
    let x = poly([1, 0]);
    let cubic = poly([1, 0, 0, 0]);
    let a = Q::from_integer(10).checked_powi(20)?;
    let shifted = P::new([Q::ONE, -&a]);
    let translated = cubic.compose(&shifted);
    let mut last = Q::new(3, 8)?..=Q::new(7, 16)?;
    for steps in [0, 1, 3, 20, 64, 128] {
        let b = cubic.uniform_error_bounds(&x, Q::ZERO..=Q::ONE, steps)?;
        let m2 = Q::new(4, 27)?;
        assert!(b.start().checked_powi(2)? < m2 && m2 < b.end().checked_powi(2)?);
        assert_eq!(b.end() - b.start(), pow2(-4 - steps as i32)?);
        assert!(last.contains(b.start()) && last.contains(b.end()));
        let domain = a.clone()..=(&a + Q::ONE);
        assert_eq!(shifted.uniform_error_bounds(&translated, domain, steps)?, b);
        last = b;
    }
    Ok(())
}

#[test]
fn a_tangent_contact_attains_the_level_for_either_sign() -> Test {
    // f = 1 − (x − 1/4)². The third trial level is exactly 1.
    let f = P::new([-Q::ONE, Q::new(1, 2)?, Q::new(15, 16)?]);
    for (p, q) in [(&f, &P::ZERO), (&P::ZERO, &f)] {
        for (steps, lo, hi) in [(0, 15, 23), (2, 15, 17), (3, 16, 17)] {
            let b = p.uniform_error_bounds(q, -Q::ONE..=Q::ONE, steps)?;
            assert_eq!(b, Q::new(lo, 16)?..=Q::new(hi, 16)?);
        }
    }
    Ok(())
}

#[test]
fn degree_sixteen_exact_and_interior_extrema() -> Test {
    let domain = -Q::ONE..=Q::ONE;
    let mut coeffs = vec![Q::ZERO; 17];
    coeffs[0] = Q::ONE;
    let t = P::from_chebyshev(&coeffs);
    assert_eq!(
        t.uniform_error_bounds(&P::ZERO, domain.clone(), 128)?,
        Q::ONE..=Q::ONE
    );

    coeffs[2] = -Q::ONE;
    let f = P::new(coeffs);
    // |x^16 − x^14| is largest at x² = 7/8.
    let error = Q::new(7i128.pow(7), 8u128.pow(8))?;
    let b = f.uniform_error_bounds(&P::ZERO, domain, 128)?;
    assert!(b.contains(&error));
    assert!(b.end() - b.start() < pow2(-128)?);
    Ok(())
}

#[test]
fn input_and_budget_limits() -> Test {
    let domain = -Q::ONE..=Q::ONE;
    let range = Err(ConversionError::Range);
    let x = poly([1, 0]);
    let p = P::new(vec![Q::ONE; 18]);
    assert_eq!(
        x.uniform_error_bounds(&x, Q::ONE..=Q::ZERO, 0),
        Err(ConversionError::Invalid)
    );
    assert_eq!(x.uniform_error_bounds(&x, domain.clone(), 129), range);
    for (a, b) in [(&p, &x), (&x, &p), (&p, &p)] {
        assert_eq!(a.uniform_error_bounds(b, domain.clone(), 0), range);
    }
    for sign in [-1, 1] {
        let ok = pow2(sign * 255)?;
        let big = pow2(sign * 256)?;
        let f = P::new([ok.clone()]);
        f.uniform_error_bounds(&P::ZERO, -&ok..=ok.clone(), 128)?;
        let g = P::new([big.clone()]);
        assert_eq!(f.uniform_error_bounds(&g, domain.clone(), 0), range);
        assert_eq!(g.uniform_error_bounds(&f, domain.clone(), 0), range);
        assert_eq!(x.uniform_error_bounds(&x, -&big..=Q::ONE, 0), range);
        assert_eq!(x.uniform_error_bounds(&x, Q::ZERO..=big, 0), range);
    }
    Ok(())
}

#[test]
fn the_sturm_cap_applies_only_when_a_level_test_is_needed() -> Test {
    for sign in [-1, 1] {
        let a = pow2(sign * 63)?;
        let domain = -&a..=a.clone();
        for k in [15, 16] {
            // Centered scale 2^(±(16·63+k)) has 1024 or 1025 bits.
            let mut coeffs = vec![Q::ZERO; 17];
            coeffs[0] = pow2(sign * k)?;
            let exact = pow2(sign * (16 * 63 + k))?;
            let mono = P::new(coeffs.clone());
            let b = mono.uniform_error_bounds(&P::ZERO, domain.clone(), 128)?;
            assert_eq!(b, exact.clone()..=exact);

            coeffs[2] = -pow2(sign * (126 + k))?;
            let f = P::new(coeffs);
            let b = f.uniform_error_bounds(&P::ZERO, domain.clone(), 0)?;
            assert_eq!(b.start(), &Q::ZERO);
            assert!(b.end() > &Q::ZERO);
            let refined = f.uniform_error_bounds(&P::ZERO, domain.clone(), 1);
            if k == 16 {
                assert_eq!(refined, Err(ConversionError::Range));
            } else {
                let r = refined?;
                assert_eq!(r.end() - r.start(), b.end() * Q::new(1, 2)?);
            }
        }
    }
    Ok(())
}

#[test]
fn dense_degree_sixteen() -> Test {
    // For (1−x²)g(x), isolate all roots of the derivative with SymPy
    // (intervals at width 2^−360). Bound the value on each by a sample
    // plus the width times the derivative coefficient one-norm.
    let base = [13, -5, 7, -3, 2, -11, 19, -17, 41, -23, 17, -2, 11, 13, 23];
    for (wide, lo, hi) in [
        (false, 895960661128171, 1791921322524575),
        (
            true,
            516486156748219781906608802062183,
            1032972313651065360785822099063979,
        ),
    ] {
        let g = P::new(
            base.iter()
                .enumerate()
                .map(|(i, &v)| {
                    let a = if wide {
                        v * ((1i128 << 59) + 137 * i as i128) + 1
                    } else {
                        v
                    };
                    Q::from_integer(a)
                })
                .collect::<Vec<_>>(),
        );
        let f = poly([-1, 0, 1]) * g;
        let b = f.uniform_error_bounds(&P::ZERO, -Q::ONE..=Q::ONE, 32)?;
        assert_eq!(b, Q::new(lo, 1u128 << 45)?..=Q::new(hi, 1u128 << 46)?);
    }
    Ok(())
}
