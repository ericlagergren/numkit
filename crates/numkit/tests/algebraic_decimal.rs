//! Exact decimal cuts, flags and preferred exponents of real algebraic numbers.
#![cfg(feature = "alloc")]

use numkit::{
    AlgebraicReal as A, BigUint, Context, ConversionError, Decimal, Rational as Q,
    RationalPolynomial as P, Rounding, Status,
};

type Test = Result<(), Box<dyn std::error::Error>>;

const MODES: [Rounding; 10] = [
    Rounding::Down,
    Rounding::Up,
    Rounding::Floor,
    Rounding::Ceiling,
    Rounding::ZeroFiveUp,
    Rounding::HalfEven,
    Rounding::HalfUp,
    Rounding::HalfDown,
    Rounding::HalfFloor,
    Rounding::HalfCeiling,
];

fn ten(k: i32) -> Result<Q, ConversionError> {
    Q::from_integer(10).checked_powi(k)
}

// The two other roots are nonreal. Keep both endpoints far from
// the chosen rational, including when its sign is negative.
fn hidden(q: &Q) -> Result<A, ConversionError> {
    let bound = ten(6)?;
    A::new(P::new([Q::ONE, -q, Q::ONE, -q]), -&bound..=bound)
}

fn same(x: &A, reference: &Q, cx: Context) {
    let mut control = cx;
    let mut actual = cx;
    let want = reference.to_decimal(&mut control);
    let got = x.to_decimal(&mut actual);
    let same_value = got == want || got.is_nan() && want.is_nan();
    assert!(
        same_value && got.same_quantum(&want) && got.is_sign_negative() == want.is_sign_negative(),
        "root {x:?}, context {cx:?}, got {got}, expected {want}"
    );
    assert_eq!(
        actual.status(),
        control.status(),
        "root {x:?}, context {cx:?}"
    );
    assert_eq!(actual.check(), control.check());
}

#[test]
fn hidden_rationals_keep_quantum_and_flags() -> Test {
    for value in [
        Q::ZERO,
        Q::ONE,
        Q::from_integer(100),
        Q::from_integer(1200),
        Q::new(1, 3)?,
        Q::new(25, 2)?,
        Q::new(19, 2000)?,
        Q::new(1, 2000)?,
        Q::new(1, 2500)?,
        Q::new(1, 10000)?,
        Q::new(501, 1000)?,
        Q::new(1999, 2)?,
    ] {
        for q in [value.clone(), -value] {
            let x = hidden(&q)?;
            let original = x.clone();
            for mode in MODES {
                for (p, narrow) in [(1, false), (2, false), (2, true), (5, true)] {
                    let mut cx = Context::new(p)?.with_rounding(mode);
                    if narrow {
                        cx = cx.with_exponents(-2, 2)?.with_clamp(true);
                    }
                    cx.traps = Status::ALL;
                    same(&x, &q, cx);
                }
            }
            same(&x, &q, Context::UNLIMITED);
            same(&x, &q, Context::new(A::MAX_DECIMAL_PRECISION + 1)?);
            assert_eq!(x.bounds(), original.bounds());
        }
    }
    Ok(())
}

#[test]
fn exact_halfway_and_irrational_neighbors() -> Test {
    // At the chosen two-digit precision each t is a boundary.
    // The offset of √(t² ± 10⁻¹²⁸) from t is less than 10⁻¹²⁸/t,
    // so the rational witness 10⁻⁷⁰ away stays on the same side
    // and crosses no further rounding boundary.
    for t in [
        Q::new(5, 4)?,
        Q::new(27, 20)?,
        Q::new(199, 20)?,
        Q::new(1, 2000)?,
        Q::new(19, 2000)?,
        Q::from_integer(995),
    ] {
        let squared = &t * &t;
        for direction in [-1, 0, 1] {
            let k = Q::from_integer(direction);
            let target = &squared + &k * ten(-128)?;
            let witness = &t + &k * ten(-70)?;
            let p = P::new([Q::ONE, Q::ZERO, -target]);
            let pos = A::new(p.clone(), Q::ZERO..=ten(4)?)?;
            let neg = A::new(p, -ten(4)?..=Q::ZERO)?;
            for mode in MODES {
                let cx = Context::new(2)?.with_exponents(-2, 2)?.with_rounding(mode);
                same(&pos, &witness, cx);
                same(&neg, &-&witness, cx);
            }
        }
    }
    Ok(())
}

#[test]
fn adjusted_exponent_extremes() -> Test {
    let max = Q::from_integer(2).checked_powi(512)? - Q::ONE;
    let small = max.checked_recip()?;
    let bound = ten(309)?;
    for (a, b) in [(&small, &max), (&max, &small)] {
        for signed in [b.clone(), -b] {
            let x = A::new(P::new([a.clone(), -&signed]), -&bound..=bound.clone())?;
            let q = signed.checked_div(a)?;
            for mode in MODES {
                same(&x, &q, Context::new(7)?.with_rounding(mode));
            }
            same(&x, &q, Context::new(901)?);
            same(&x, &q, Context::UNLIMITED);
        }
    }
    Ok(())
}

#[test]
fn high_precision_and_exact_irrationals() -> Test {
    let two = Q::from_integer(2);
    let x = A::new(P::new([Q::ONE, Q::ZERO, -&two]), Q::ONE..=two.clone())?;
    for precision in [900, 901, 1250] {
        let mut down = Context::new(precision)?.with_rounding(Rounding::Floor);
        down.traps = Status::INSUFFICIENT_STORAGE;
        let mut up = down.with_rounding(Rounding::Ceiling);
        let lo = x.to_decimal(&mut down).to_rational()?;
        let hi = x.to_decimal(&mut up).to_rational()?;
        assert!(&lo * &lo < two);
        assert!(&hi * &hi > two);
        assert_eq!(hi - lo, ten(1 - precision as i32)?);
        for cx in [down, up] {
            assert_eq!(cx.status(), Status::ROUNDED | Status::INEXACT);
            assert_eq!(cx.check(), Ok(()));
        }
    }
    let mut exact = Context::UNLIMITED;
    exact.traps = Status::INVALID_OPERATION;
    assert!(x.to_decimal(&mut exact).is_nan());
    assert_eq!(exact.status(), Status::INVALID_OPERATION);
    assert_eq!(exact.check(), Err(Status::INVALID_OPERATION));
    Ok(())
}

#[test]
fn rational_theorem_uses_the_cleared_leading_coefficient() -> Test {
    // −(2x − 1/5)(x² + 1) / 7. The reduced denominator 10 need
    // not divide the numerator of the original leading coefficient.
    let p = P::new([
        Q::new(-2, 7)?,
        Q::new(1, 35)?,
        Q::new(-2, 7)?,
        Q::new(1, 35)?,
    ]);
    let x = A::new(&p * &p, -Q::ONE..=Q::ONE)?;
    let mut cx = Context::UNLIMITED;
    assert_eq!(x.to_decimal(&mut cx), Decimal::new(1, 1));
    assert_eq!(cx.status(), Status::EMPTY);
    same(&x, &Q::new(1, 10)?, Context::new(999)?);
    Ok(())
}

#[test]
fn retains_prior_flags_and_traps() -> Test {
    let x = A::new(
        P::new([1, 0, 0, -2].map(Q::from_integer)),
        Q::ZERO..=ten(1)?,
    )?;
    let mut cx = Context::new(8)?;
    cx.traps = Status::INEXACT;
    assert!(cx.div(&Decimal::ONE, &Decimal::ZERO).is_infinite());
    assert_eq!(x.to_decimal(&mut cx), Decimal::new(12599210, 7));
    assert_eq!(
        cx.status(),
        Status::DIVISION_BY_ZERO | Status::ROUNDED | Status::INEXACT
    );
    assert_eq!(cx.check(), Err(Status::INEXACT));
    assert_eq!(cx.precision(), 8);
    assert_eq!(cx.rounding, Rounding::HalfEven);
    Ok(())
}

#[test]
fn high_precision_subnormal_in_every_mode() -> Test {
    // Enclose √2·10⁻⁶⁵ in a cell of width 10⁻⁹⁶⁶ by integer square root.
    // The center lies on the same side of every 901-digit rounding
    // boundary, including subnormal boundaries at exponent −908.
    let two = Q::from_integer(2);
    let k = (BigUint::from(10u8).pow(1802) * 2u8).sqrt();
    let step = ten(-966)?;
    let lo = Q::from_ratio(k.into(), BigUint::ONE)? * &step;
    let hi = &lo + &step;
    let witness = &lo + &step * Q::new(1, 2)?;
    let target = two * ten(-130)?;
    assert!(&lo * &lo < target && &hi * &hi > target);
    let f = P::new([Q::ONE, Q::ZERO, -target]);
    let pos = A::new(f.clone(), lo.clone()..=hi.clone())?;
    let neg = A::new(f, -hi..=-lo)?;
    for mode in MODES {
        let mut cx = Context::new(901)?
            .with_rounding(mode)
            .with_exponents(-8, 8)?;
        cx.traps = Status::ALL;
        same(&pos, &witness, cx);
        same(&neg, &-&witness, cx);
    }
    Ok(())
}

#[test]
fn short_exact_results_need_no_precision_sized_grid() -> Test {
    for q in [Q::ZERO, Q::ONE, Q::new(-1, 2)?] {
        same(&hidden(&q)?, &q, Context::new(Context::MAX_PRECISION)?);
    }
    Ok(())
}

#[test]
fn clipped_grid_keeps_unrelated_roots_out_and_decade_hits_in() -> Test {
    let far = Q::from_integer(2).checked_powi(16_384)?;
    let near = far.checked_recip()?;
    for sign in [Q::ONE, -Q::ONE] {
        // The unrelated root at ±0.8 is outside the isolator. Evaluating
        // the factor across that root would reverse the selected sign.
        let target = &sign * Q::new(101, 100)?;
        let factor = P::new([Q::ONE, -&target]);
        let p = &factor * P::new([Q::ONE, -&sign * Q::new(4, 5)?]);
        let a = &sign * Q::new(9, 10)?;
        let b = &sign * Q::new(7, 5)?;
        let span = if a < b { a..=b } else { b..=a };
        let root = A::new(p, span)?;
        for digits in [1, 3, 901] {
            same(&root, &target, Context::new(digits)?);
        }

        // A degree-two factor selects exactly the lower decade boundary.
        let f = P::new([Q::ONE, Q::ZERO, -Q::ONE]);
        let span = if sign == Q::ONE {
            near.clone()..=far.clone()
        } else {
            -&far..=-&near
        };
        let root = A::new(f, span)?;
        for digits in [2, 901, Context::MAX_PRECISION] {
            same(&root, &sign, Context::new(digits)?);
        }
        same(&root, &sign, Context::UNLIMITED);
    }
    Ok(())
}

#[test]
fn signed_decades_and_zero_factors() -> Test {
    for exponent in [-400, 400] {
        for value in [ten(exponent)?, -ten(exponent)?] {
            // x²(x²+1)(x−value) has a double zero and a hidden simple
            // root exactly on the first grid point of its decade.
            let f = P::new([Q::ONE, -&value, Q::ONE, -&value, Q::ZERO, Q::ZERO]);
            let a = &value * Q::new(1, 2)?;
            let b = &value * Q::from_integer(2);
            let root = A::new(f.clone(), if a < b { a..=b } else { b..=a })?;
            let radius = ten(exponent - 1)?;
            let zero = A::new(f, -&radius..=radius)?;
            assert_eq!(zero.multiplicity(), 2);
            same(&zero, &Q::ZERO, Context::UNLIMITED);
            same(&root, &value, Context::UNLIMITED);
            same(&root, &value, Context::new(901)?);
            for mode in MODES {
                let mut cx = Context::new(34)?.with_rounding(mode);
                cx.traps = Status::ALL;
                same(&root, &value, cx);
                same(&root, &value, cx.with_exponents(-8, 8)?);
            }
        }
    }
    Ok(())
}

#[test]
fn scaled_irrationals_beyond_the_original_cauchy_bound() -> Test {
    // Place a rational witness in the same 70-place cell as √2.
    let k = (BigUint::from(10u8).pow(140) * 2u8).sqrt();
    let witness = (Q::from_ratio(k.into(), BigUint::ONE)? + Q::new(1, 2)?) * ten(-70)?;
    for exponent in [-400, 400] {
        let scale = ten(exponent)?;
        let w = &witness * &scale;
        let upper = &scale * Q::from_integer(2);
        let f = P::new([Q::ONE, Q::ZERO, -Q::from_integer(2) * &scale * &scale]);
        let pos = A::new(f.clone(), Q::ZERO..=upper.clone())?;
        let neg = A::new(f, -upper..=Q::ZERO)?;
        for mode in MODES {
            let mut cx = Context::new(34)?.with_rounding(mode);
            cx.traps = Status::ALL;
            for context in [cx, cx.with_exponents(-8, 8)?] {
                same(&pos, &w, context);
                same(&neg, &-&w, context);
            }
        }
        let mut exact = Context::UNLIMITED;
        assert!(pos.to_decimal(&mut exact).is_nan());
        assert_eq!(exact.status(), Status::INVALID_OPERATION);
    }
    Ok(())
}
