//! Exact real root selection, power resultants and work limits.
#![cfg(feature = "alloc")]

use numkit::{
    AlgebraicReal as A, BigInt, BigUint, ConversionError, Rational as Q, RationalPolynomial as P,
};

type Test = Result<(), ConversionError>;

fn p<const N: usize>(c: [i128; N]) -> P {
    P::new(c.map(Q::from_integer))
}

fn root(poly: P, a: i128, b: i128) -> Result<A, ConversionError> {
    A::new(poly, Q::from_integer(a)..=Q::from_integer(b))
}

fn unique(value: Result<Option<A>, ConversionError>) -> Result<A, ConversionError> {
    value?.ok_or(ConversionError::Invalid)
}

#[test]
fn powers_of_cubic_roots() -> Test {
    for sign in [-1, 1] {
        // The only real root is ±∛2. Retain a wide initial interval.
        let x = root(p([-3, 0, 0, 6 * sign]), -3, 3)?;
        let squared = unique(x.checked_powi(2, 0))?;
        assert_eq!(squared.polynomial(), &p([1, 0, 0, -4]));
        assert_eq!(squared, root(p([1, 0, 0, -4]), 1, 2)?);
        let cubed = unique(x.checked_powi(3, 0))?;
        assert_eq!(cubed.polynomial(), &p([1, -6 * sign, 12, -8 * sign]));
        assert_eq!(cubed.multiplicity(), 3);
        assert_eq!(cubed, A::try_from(Q::from_integer(2 * sign))?);
        assert_eq!(
            unique(x.checked_powi(-2, 0))?,
            root(p([4, 0, 0, -1]), 0, 1)?
        );
        assert_eq!(
            unique(x.checked_powi(-3, 0))?,
            A::try_from(Q::new(sign, 2)?)?
        );
        assert_eq!(unique(cubed.checked_nth_root(3, 0))?, x);
        assert_eq!(unique(x.checked_powi(-1, 0))?, x.checked_recip()?);
    }
    Ok(())
}

#[test]
fn signed_and_nested_radicals() -> Test {
    let neg = root(p([1, 0, -2]), -2, 1)?;
    let pos = root(p([1, 0, -2]), -1, 2)?;
    assert_eq!(neg.checked_nth_root(2, 32), Err(ConversionError::Invalid));
    let cube = unique(neg.checked_nth_root(3, 0))?;
    assert_eq!(cube, root(p([1, 0, 0, 0, 0, 0, -2]), -2, -1)?);
    assert_eq!(unique(cube.checked_powi(3, 0))?, neg);
    let squared = unique(neg.checked_powi(2, 0))?;
    assert_eq!(unique(squared.checked_nth_root(2, 0))?, pos);

    // The positive square root of √2 + √3 is the large positive root
    // of t⁸ − 10t⁴ + 1, distinct from the root below one.
    let quartic = p([1, 0, -10, 0, 1]);
    let sum = root(quartic.clone(), 3, 4)?;
    let radical = unique(sum.checked_nth_root(2, 0))?;
    assert_eq!(radical, root(p([1, 0, 0, 0, -10, 0, 0, 0, 1]), 1, 2)?);
    let recovered = unique(radical.checked_powi(2, 0))?;
    assert_eq!(recovered, sum);
    assert_eq!(recovered.polynomial(), &(&quartic * &quartic));
    assert_eq!(recovered.multiplicity(), 2);
    Ok(())
}

#[test]
fn isolate_with_the_requested_number_of_steps() -> Test {
    // 2 and 3 have distinct fourth roots in [1, 2]. Only the
    // second cut at 5/4 separates the selected root from its neighbor.
    let upper = Q::new(3, 2)?;
    let x = A::new(p([1, 0, -5, 0, 6]), Q::ONE..=upper.clone())?;
    assert_eq!(x.checked_nth_root(2, 0)?, None);
    assert_eq!(x.checked_nth_root(2, 1)?, None);
    let y = unique(x.checked_nth_root(2, 2))?;
    assert_eq!(y, root(p([1, 0, 0, 0, -2]), 1, 2)?);
    assert_eq!(x.bounds(), (&Q::ONE, &upper));

    // These polynomials have a real root ±2 and two nonreal roots
    // whose fourth powers both equal 1. Clipping at zero makes the
    // first midpoint exact on either side.
    for (k, a, b) in [(2, -1, 4), (-2, -4, 1)] {
        let t = root(p([1, -k, 1, -k]), a, b)?;
        assert_eq!(t.checked_powi(4, 0)?, None);
        let fourth = unique(t.checked_powi(4, 1))?;
        assert_eq!(fourth.polynomial(), &p([1, -18, 33, -16]));
        assert_eq!(fourth, A::try_from(Q::from_integer(16))?);
        assert_eq!(t.bounds(), (&Q::from_integer(a), &Q::from_integer(b)));
    }
    Ok(())
}

#[test]
fn zero_conjugate_and_small_nonzero_roots() -> Test {
    // An outward integer bound introduces zero, another root of the
    // transformed polynomial. The first cut excludes it on either side.
    for (sign, n) in [(1, 2), (-1, 3)] {
        let (a, b) = if sign > 0 {
            (Q::new(1, 2)?, Q::from_integer(2))
        } else {
            (Q::from_integer(-2), Q::new(-1, 2)?)
        };
        let x = A::new(p([1, 0, -2, 0]), a..=b)?;
        assert_eq!(x.checked_nth_root(n, 0)?, None);
        let y = unique(x.checked_nth_root(n, 1))?;
        assert_eq!(unique(y.checked_powi(n as i32, 0))?, x);
        let inverse_square = unique(x.checked_powi(-2, 0))?;
        assert_eq!(inverse_square.polynomial().degree(), Some(2));
        assert_eq!(inverse_square, A::try_from(Q::new(1, 2)?)?);
    }
    // The sixteenth root of 2⁻²⁵⁰ is strictly between 2⁻¹⁶ and
    // 2⁻¹⁵. Both candidates survive 15 cuts but only one survives 16.
    let two = Q::from_integer(2);
    let tiny = P::new([Q::ONE, -two.checked_powi(-250)?, Q::ZERO]);
    let x = A::new(tiny, two.checked_powi(-251)?..=Q::ONE)?;
    assert_eq!(x.checked_nth_root(16, 15)?, None);
    let y = unique(x.checked_nth_root(16, 16))?;
    assert_eq!(
        y.bounds(),
        (&two.checked_powi(-16)?, &two.checked_powi(-15)?)
    );
    Ok(())
}

#[test]
fn rational_cuts_and_outward_integer_bounds() -> Test {
    // The upper endpoint has integer part 4, but rounding its square
    // root down to 2 would discard the selected root.
    let fifths = A::new(p([5, -21]), Q::from_integer(4)..=Q::new(17, 4)?)?;
    let radical = unique(fifths.checked_nth_root(2, 0))?;
    assert_eq!(radical.bounds(), (&Q::from_integer(2), &Q::from_integer(3)));
    assert_eq!(radical, root(p([5, 0, -21]), 2, 3)?);
    let low = A::new(p([10, 81]), Q::new(-33, 4)?..=Q::from_integer(-8))?;
    let negative = unique(low.checked_nth_root(3, 0))?;
    assert_eq!(
        negative.bounds(),
        (&Q::from_integer(-3), &Q::from_integer(-2))
    );
    assert_eq!(negative, root(p([10, 0, 0, 81]), -3, -2)?);

    // The first cut at 3/2 exactly recovers the square root of 9/4
    // while excluding the neighboring square root of 5/2.
    let paired = A::new(p([8, -38, 45]), Q::from_integer(2)..=Q::new(12, 5)?)?;
    assert_eq!(paired.checked_nth_root(2, 0)?, None);
    let exact = unique(paired.checked_nth_root(2, 1))?;
    assert_eq!(exact.bounds(), (&Q::new(3, 2)?, &Q::new(3, 2)?));
    Ok(())
}

#[test]
fn signed_rational_grid() -> Test {
    for i in -5..=5 {
        let value = Q::new(i, 3)?;
        let x = root(p([3, -i, 3, -i]), -2, 2)?;
        for k in -5i32..=5 {
            if i == 0 && k < 0 {
                assert_eq!(x.checked_powi(k, 64), Err(ConversionError::DivisionByZero));
                continue;
            }
            let y = value.checked_powi(k)?;
            assert_eq!(unique(x.checked_powi(k, 64))?, A::try_from(y.clone())?);
            if k > 0 {
                let concealed = root(P::new([Q::ONE, -y]) * p([1, 0, 1]), -16, 16)?;
                let expected = if i < 0 && k % 2 == 0 {
                    -&value
                } else {
                    value.clone()
                };
                assert_eq!(
                    unique(concealed.checked_nth_root(k as u32, 64))?,
                    A::try_from(expected)?
                );
            }
        }
    }
    Ok(())
}

#[test]
fn degrees_and_special_values() -> Test {
    let zero = root(p([1, 0, 0]), -1, 1)?;
    let one = A::try_from(Q::ONE)?;
    assert_eq!(unique(zero.checked_powi(0, 0))?, one);
    assert_eq!(
        zero.checked_powi(-1, 0),
        Err(ConversionError::DivisionByZero)
    );
    assert_eq!(zero.checked_nth_root(0, 0), Err(ConversionError::Invalid));
    assert_eq!(unique(zero.checked_nth_root(A::MAX_POWER, 0))?, zero);
    assert_eq!(unique(one.checked_nth_root(A::MAX_POWER, 0))?, one);
    assert_eq!(unique(zero.checked_nth_root(1, u32::MAX))?, zero);
    assert_eq!(unique(one.checked_powi(0, u32::MAX))?, one);
    for k in [i32::MIN, -33, 33, i32::MAX] {
        assert_eq!(unique(one.checked_powi(k, 0))?, one);
        assert_eq!(unique(one.checked_nth_root(k.unsigned_abs(), 0))?, one);
    }

    let two = A::try_from(Q::from_integer(2))?;
    let full = unique(two.checked_nth_root(32, 0))?;
    assert_eq!(full.polynomial().degree(), Some(A::MAX_DEGREE));
    let higher = unique(full.checked_nth_root(2, 0))?;
    assert_eq!(higher.polynomial().degree(), Some(64));
    let mut expected = vec![Q::ZERO; 65];
    expected[0] = Q::ONE;
    expected[64] = Q::from_integer(-2);
    assert_eq!(higher.polynomial(), &P::new(expected));
    assert_eq!(unique(higher.checked_powi(2, 0))?, full);
    let recovered = unique(full.checked_powi(32, 0))?;
    assert_eq!(recovered.multiplicity(), 32);
    assert_eq!(recovered, two);
    Ok(())
}

#[test]
fn wide_power_images_and_repeated_roots() -> Test {
    let two = |n: usize| Q::from_ratio(BigInt::from(1u8) << n, BigUint::from(1u8));
    let x = A::new(p([1, 0, -2]), Q::ZERO..=two(2047)?)?;
    assert_eq!(
        unique(x.checked_powi(2, 0))?,
        A::try_from(Q::from_integer(2))?
    );
    let y = A::new(p([1, 0, -2]), Q::ZERO..=two(2048)?)?;
    assert_eq!(
        unique(y.checked_powi(2, 0))?,
        A::try_from(Q::from_integer(2))?
    );
    assert_eq!(y.bounds(), (&Q::ZERO, &two(2048)?));
    let z = A::new(p([1, 0, -2]), Q::ZERO..=two(1364)? * Q::from_integer(3))?;
    assert_eq!(unique(z.checked_powi(3, 0))?, root(p([1, 0, -8]), 2, 3)?);
    let negative = A::new(p([1, 0, -2]), -two(4098)?..=-Q::ONE)?;
    assert_eq!(
        unique(negative.checked_powi(3, 0))?,
        root(p([1, 0, -8]), -3, -2)?
    );
    let wide = A::new(P::new([Q::ONE, Q::ZERO, -two(300)?]), Q::ZERO..=two(151)?)?;
    let squared = unique(wide.checked_powi(2, 0))?;
    assert_eq!(squared, A::try_from(two(300)?)?);
    assert_eq!(squared.multiplicity(), 2);
    assert_eq!(
        squared.polynomial(),
        &P::new([Q::ONE, -two(301)?, two(600)?])
    );
    Ok(())
}

#[test]
fn powered_cut_beyond_4096_bits() -> Test {
    // The selected root is 3. Rounding the lower endpoint down to 1
    // brings √2 into the candidate interval for √3. The first midpoint
    // exceeds 2^2049, so squaring it needs over 4096 bits.
    let hi = Q::from_integer(2).checked_powi(4100)?;
    let x = A::new(p([1, -5, 6]), Q::new(5, 2)?..=hi)?;
    assert_eq!(x.checked_nth_root(2, 1)?, None);
    Ok(())
}

#[test]
fn full_width_indices_on_zero_and_hidden_units() -> Test {
    let zero = root(p([1, 0, 1, 0]), -1, 1)?;
    assert_eq!(
        zero.checked_powi(i32::MIN, 0),
        Err(ConversionError::DivisionByZero)
    );
    assert_eq!(unique(zero.checked_powi(i32::MAX, 0))?, zero);
    assert_eq!(unique(zero.checked_nth_root(u32::MAX, 0))?, zero);

    // A nonlinear factor and a wide interval conceal ±1. Neither
    // endpoint powers nor dense substitutions are needed.
    let one = root(p([1, -1, 1, -1]), -2, 2)?;
    let minus = root(p([1, 1, 1, 1]), -2, 2)?;
    for x in [&one, &minus] {
        assert_eq!(unique(x.checked_powi(i32::MIN, 0))?, one);
        assert_eq!(unique(x.checked_powi(i32::MAX, 0))?, *x);
        assert_eq!(unique(x.checked_nth_root(u32::MAX, 0))?, *x);
    }
    assert_eq!(
        minus.checked_nth_root(u32::MAX - 1, 0),
        Err(ConversionError::Invalid)
    );
    Ok(())
}

#[test]
fn large_powers_of_repeated_nonmonic_roots() -> Test {
    let p = p([2, 0, -3]);
    let ratio = Q::new(3, 2)?;
    for neg in [false, true] {
        let (lo, hi) = if neg { (-2, -1) } else { (1, 2) };
        let x = root(&p * &p, lo, hi)?;
        for k in [-127, -126, -33, 33, 126, 127] {
            let y = unique(x.checked_powi(k, 0))?;
            if k % 2 == 0 {
                assert_eq!(y, A::try_from(ratio.checked_powi(k / 2)?)?);
                assert_eq!(y.multiplicity(), 4);
            } else {
                let square = ratio.checked_powi(k)?;
                let bound = &square + Q::ONE;
                let interval = if neg {
                    -bound..=Q::ZERO
                } else {
                    Q::ZERO..=bound
                };
                let factor = P::new([Q::ONE, Q::ZERO, -square]);
                assert_eq!(y.polynomial(), &(&factor * &factor));
                assert_eq!(y, A::new(factor, interval)?);
                assert_eq!(y.multiplicity(), 2);
            }
        }
    }
    Ok(())
}

#[test]
fn high_degree_roots_and_colliding_powers() -> Test {
    let two = A::try_from(Q::from_integer(2))?;
    let x = unique(two.checked_nth_root(127, 0))?;
    assert_eq!(x.polynomial().degree(), Some(127));
    let recovered = unique(x.checked_powi(127, 0))?;
    assert_eq!(recovered, two);
    assert_eq!(recovered.multiplicity(), 127);
    let neg = A::try_from(Q::from_integer(-2))?;
    let y = unique(neg.checked_nth_root(33, 0))?;
    assert_eq!(unique(y.checked_powi(33, 0))?, neg);
    Ok(())
}

#[test]
fn large_exact_rational_images() -> Test {
    // A genuine rational point with an exact high-degree root.
    let two = Q::from_integer(2);
    let x = A::try_from(two.checked_powi(1024)?)?;
    assert_eq!(unique(x.checked_nth_root(1024, 0))?, A::try_from(two)?);

    // The nonreal conjugates of 2/3 remain nonreal for odd powers.
    let y = root(p([3, -2, 3, -2]), 0, 1)?;
    let expected = Q::new(2, 3)?.checked_powi(4097)?;
    assert_eq!(unique(y.checked_powi(4097, 0))?, A::try_from(expected)?);
    Ok(())
}
