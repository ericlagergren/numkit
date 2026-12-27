//! Exact polynomial arithmetic, coefficient order and conversion to borrowed views.
#![cfg(feature = "alloc")]

use numkit::{
    Context, ConversionError, Decimal, DecimalClassify, Polynomial, Rational as R,
    RationalPolynomial as P, Rounding, Status, d64,
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn integers<const N: usize>(coefficients: [i128; N]) -> P {
    P::new(coefficients.map(R::from_integer))
}

#[test]
fn views_and_normalization() -> Test {
    // DecimalClassify remains sufficient in downstream generic code.
    fn degree<T: DecimalClassify>(c: &[T]) -> Option<usize> {
        Polynomial::degree(&Polynomial::new(c))
    }
    assert_eq!(degree(&[d64::ZERO, d64::ONE]), Some(0));
    let c = [R::ZERO, R::new(2, 3)?, R::ZERO, -R::ONE];
    let view = Polynomial::new(&c);
    assert_eq!(view.coefficients(), c);
    assert_eq!(view.degree(), Some(2));
    let x = R::new(3, 2)?;
    let expected = (R::new(1, 2)?, R::from_integer(2));
    for mode in [Rounding::Floor, Rounding::Ceiling] {
        assert_eq!(view.evaluate_round(&x, mode)?, expected.0);
        assert_eq!(view.evaluate_with_derivative_round(&x, mode)?, expected);
    }
    let owned = P::from(view);
    assert_eq!(owned.evaluate_with_derivative(&x), expected);
    assert_eq!(owned.coefficients(), &c[1..]);
    assert_eq!(owned.degree(), Some(2));
    let borrowed = owned.as_polynomial();
    assert!(core::ptr::eq(borrowed.coefficients(), owned.coefficients()));
    assert_eq!(borrowed.evaluate(&x)?, expected.0);
    assert_eq!(borrowed.evaluate_with_derivative(&x)?, expected);
    assert_eq!(owned.into_coefficients(), &c[1..]);
    Ok(())
}

#[test]
fn decimal_inputs_preserve_exact_values() -> Test {
    let c = [-Decimal::ZERO, Decimal::new(125, 2), Decimal::new(-25, 2)];
    let p = P::try_from(Polynomial::new(&c))?;
    assert_eq!(p.coefficients(), &[R::new(5, 4)?, R::new(-1, 4)?]);
    assert_eq!(p.evaluate(&R::new(1, 5)?), R::ZERO);
    assert_eq!(P::try_from(Polynomial::new(&[d64::ONE]))?, integers([1]));
    assert_eq!(
        P::try_from(Polynomial::new(&[d64::ONE, d64::INFINITY])),
        Err(ConversionError::NonFinite)
    );
    assert_eq!(
        P::try_from(Polynomial::new(&[Decimal::new(1, -100_000_000)])),
        Err(ConversionError::Range)
    );
    Ok(())
}

#[test]
fn zero_and_constants() {
    let c = integers([0, 7]);
    for zero in [P::ZERO, P::default(), integers([]), integers([0, 0])] {
        assert_eq!(zero.degree(), None);
        assert!(zero.is_zero());
        assert!(zero.coefficients().is_empty());
        assert_eq!(zero.as_polynomial().degree(), None);
        assert_eq!(zero.evaluate_with_derivative(&R::ONE), (R::ZERO, R::ZERO));
        assert_eq!(&zero + &c, c);
        assert_eq!(&zero - &c, -&c);
        assert_eq!(&c * &zero, zero);
        assert_eq!(zero.derivative(), zero);
        assert_eq!(zero.integral(R::ZERO), zero);
        assert_eq!(zero.integral(R::from_integer(7)), c);
        assert_eq!(zero.gcd(&zero), zero);
        assert_eq!(zero.gcd(&c), integers([1]));
        assert_eq!(zero.checked_div_rem(&c), Ok((P::ZERO, P::ZERO)));
        assert_eq!(
            c.checked_div_rem(&zero),
            Err(ConversionError::DivisionByZero)
        );
        assert_eq!(
            zero.checked_div_rem(&zero),
            Err(ConversionError::DivisionByZero)
        );
    }
    assert_eq!(c.derivative(), P::ZERO);
    assert_eq!(
        c.evaluate_with_derivative(&R::ONE),
        (R::from_integer(7), R::ZERO)
    );
}

#[test]
fn formal_calculus_and_coefficient_alignment() -> Test {
    let cubic = P::new([R::new(1, 2)?, R::ZERO, R::new(-2, 3)?, R::from_integer(3)]);
    let linear = P::new([R::new(2, 3)?, R::new(1, 4)?]);
    let sum = &cubic + &linear;
    assert_eq!(
        sum,
        P::new([R::new(1, 2)?, R::ZERO, R::ZERO, R::new(13, 4)?])
    );
    assert_eq!(&sum - &cubic, linear);
    assert_eq!(&linear - &sum, -&cubic);
    assert_eq!(&sum - &sum, P::ZERO);
    let d = P::new([R::new(3, 2)?, R::ZERO, R::new(-2, 3)?]);
    assert_eq!(cubic.derivative(), d);
    assert_eq!(d.integral(R::from_integer(3)), cubic);
    let primitive = cubic.integral(R::new(-1, 7)?);
    assert_eq!(
        primitive,
        P::new([
            R::new(1, 8)?,
            R::ZERO,
            R::new(-1, 3)?,
            R::from_integer(3),
            R::new(-1, 7)?
        ])
    );
    assert_eq!(primitive.derivative(), cubic);
    let product = &cubic * &linear;
    assert_eq!(
        product.derivative(),
        &d * &linear + &cubic * linear.derivative()
    );
    for x in [R::ZERO, R::ONE, R::new(-3, 5)?] {
        assert_eq!(
            product.evaluate(&x),
            cubic.evaluate(&x) * linear.evaluate(&x)
        );
        assert_eq!(cubic.evaluate_with_derivative(&x).1, d.evaluate(&x));
    }
    Ok(())
}

#[test]
fn quotient_remainder_and_monic_gcd() -> Test {
    let common = integers([1, -2]);
    let b = &common * integers([2, 1]);
    let q = P::new([R::new(1, 3)?, R::ZERO, R::new(-1, 7)?]);
    let a = &b * &q + &common;
    assert_eq!(&a / &b, q);
    assert_eq!(&a % &b, common);
    assert_eq!(a.gcd(&b), common);
    assert_eq!(b.gcd(&a), common);
    assert_eq!(a.gcd(&P::ZERO).coefficients().first(), Some(&R::ONE));
    let repeated = integers([-3, 6]) * &common * &common;
    assert_eq!(repeated.gcd(&repeated.derivative()), integers([1, -4, 4]));
    assert_eq!(common.gcd(&integers([1, 2])), integers([1]));
    Ok(())
}

#[test]
fn division_identity_on_small_signed_polynomials() -> Test {
    let mut cases = Vec::new();
    for a in -1..=1 {
        for b in -1..=1 {
            for c in -1..=1 {
                cases.push(P::new([R::new(a, 2)?, R::new(b, 3)?, R::new(c, 5)?]));
            }
        }
    }
    for a in &cases {
        for b in cases.iter().filter(|b| !b.is_zero()) {
            let (q, r) = a.checked_div_rem(b)?;
            assert!(r.degree() < b.degree());
            assert_eq!(&(b * q + r), a);
        }
    }
    Ok(())
}

#[test]
fn large_components_cancel_before_decimal_conversion() -> Test {
    let big = R::from_integer(2).checked_powi(400)?;
    let x = R::new(1, 3)?;
    let a = P::new([big.clone(), -(&big * &x), x.clone()]);
    let b = P::new([R::ONE, -&x]);
    let (q, r) = a.checked_div_rem(&b)?;
    assert_eq!(q, P::new([big, R::ZERO]));
    assert_eq!(r, P::new([x.clone()]));
    let mut cx = Context::new(3)?;
    let value = a.evaluate(&x);
    assert_eq!(value, x);
    assert_eq!(cx.status(), Status::EMPTY);
    assert_eq!(value.to_decimal(&mut cx), Decimal::new(333, 3));
    assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

#[test]
fn individual_checked_division_operations() {
    let a = integers([1, 0, 1]);
    let b = integers([1, -1]);
    assert_eq!(a.checked_div(&b), Ok(integers([1, 1])));
    assert_eq!(a.checked_rem(&b), Ok(integers([2])));
    for x in [&a, &P::ZERO] {
        assert_eq!(
            x.checked_div(&P::ZERO),
            Err(ConversionError::DivisionByZero)
        );
        assert_eq!(
            x.checked_rem(&P::ZERO),
            Err(ConversionError::DivisionByZero)
        );
    }
}

#[test]
fn dense_products_match_convolution() -> Test {
    let wide = R::from_integer(2).checked_powi(400)?;
    for (n, m) in [(31, 32), (32, 32), (33, 64), (63, 65), (128, 32)] {
        let input = |len: i128, step: i128| -> Result<P, ConversionError> {
            let c = (0..len)
                .map(|i| {
                    let x = R::new((i * step) % 19 - 9, (i % 7 + 1) as u128)?;
                    Ok::<_, ConversionError>(if i % 3 == 1 { &wide * x } else { x })
                })
                .collect::<Result<Vec<_>, _>>()?;
            Ok(P::new(c))
        };
        let a = input(n, 3)?;
        let b = input(m, 5)?;
        let mut c = vec![R::ZERO; (n + m - 1) as usize];
        for (i, x) in a.coefficients().iter().enumerate() {
            for (j, y) in b.coefficients().iter().enumerate() {
                c[i + j] += x * y;
            }
        }
        let expected = P::new(c);
        assert_eq!(&a * &b, expected);
        assert_eq!(-&b * &a, -expected);
    }

    // With 32 terms of magnitude one the signed bound fills a byte.
    // Alternating signs force borrows across canceled and zero slots.
    let a = P::new(vec![R::ONE; 32]);
    let b = P::new(
        (0..32)
            .map(|i| if i % 2 == 0 { R::ONE } else { -R::ONE })
            .collect::<Vec<_>>(),
    );
    let product = &a * &b;
    assert_eq!(product.checked_div_rem(&b)?, (a, P::ZERO));

    // Pack enough words to exercise the large integer kernels.
    // The common denominators cancel across the two inputs.
    let scale = &wide + R::ONE;
    let a = P::new(vec![-&scale; 1024]);
    let b = P::new(vec![scale.checked_recip()?; 1024]);
    let expected = (1i128..=1024)
        .chain((1..1024).rev())
        .map(|i| R::from_integer(-i));
    assert!((&a * &b).into_coefficients().into_iter().eq(expected));
    Ok(())
}

#[test]
fn resultant_conventions_and_large_degree_drops() -> Test {
    let c = integers([-3]);
    let f = integers([2, 0, 0, 0, 0, 1]);
    let g = integers([-2, 0, 0, 0, 0, 3]);
    assert_eq!(f.resultant(&P::ZERO), R::ZERO);
    assert_eq!(P::ZERO.resultant(&c), R::ZERO);
    assert_eq!(c.resultant(&integers([4])), R::ONE);
    assert_eq!(f.resultant(&c), R::from_integer(-243));
    assert_eq!(c.resultant(&g), R::from_integer(-243));
    assert_eq!(f.resultant(&g), R::from_integer(8i128.pow(5)));
    assert_eq!(g.resultant(&f), -f.resultant(&g));
    assert_eq!(f.resultant(&(&g * &f)), R::ZERO);
    let root = R::new(-3, 7)?;
    let linear = P::new([R::ONE, -&root]);
    assert_eq!(linear.resultant(&f), f.evaluate(&root));
    assert_eq!(f.resultant(&linear), -f.evaluate(&root));
    Ok(())
}

/// Independent reference using Gaussian elimination on the Sylvester matrix.
fn sylvester(a: &P, b: &P) -> R {
    let (Some(m), Some(n)) = (a.degree(), b.degree()) else {
        return R::ZERO;
    };
    let mut rows = vec![vec![R::ZERO; m + n]; m + n];
    let (top, bottom) = rows.split_at_mut(n);
    for (block, p) in [(top, a), (bottom, b)] {
        for (i, row) in block.iter_mut().enumerate() {
            row[i..i + p.coefficients().len()].clone_from_slice(p.coefficients());
        }
    }
    let mut det = R::ONE;
    for i in 0..rows.len() {
        let Some(j) = (i..rows.len()).find(|&j| rows[j][i] != R::ZERO) else {
            return R::ZERO;
        };
        if i != j {
            rows.swap(i, j);
            det = -det;
        }
        let (top, rest) = rows.split_at_mut(i + 1);
        let pivot = &top[i];
        det *= &pivot[i];
        for row in rest {
            let factor = &row[i] / &pivot[i];
            for (x, y) in row.iter_mut().zip(pivot).skip(i) {
                *x -= &factor * y;
            }
        }
    }
    det
}

#[test]
fn subresultants_match_determinants_and_euclidean_gcd() -> Test {
    let mut cases = vec![integers([2, 0, 0, -3]), integers([-3, 0, 0, 0, 0, 5])];
    for i in 1..=12 {
        let c = (0..=i % 6 + 1)
            .map(|j| R::new((i * i + j * i + 3 * j) % 13 - 6, (2 + (i + j) % 5) as u128))
            .collect::<Result<Vec<_>, _>>()?;
        cases.push(P::new(c));
    }
    for a in &cases {
        for b in &cases {
            assert_eq!(a.resultant(b), sylvester(a, b));
            let (mut x, mut y) = (a.clone(), b.clone());
            while !y.is_zero() {
                (x, y) = (y.clone(), &x % &y);
            }
            let lead = P::new([x.coefficients()[0].clone()]);
            assert_eq!(a.gcd(b), x / lead);
        }
    }
    Ok(())
}

#[test]
fn square_free_groups_multiplicities_and_preserves_unit() -> Test {
    assert_eq!(P::ZERO.square_free_factorization(), None);
    let unit = R::new(-7, 11)?;
    let c = P::new([unit.clone()]);
    let constant = c.square_free_factorization().unwrap();
    assert_eq!(constant.unit, unit);
    assert!(constant.factors.is_empty());

    let a = integers([1, 0, 1]) * integers([1, 0]);
    let b = P::new([R::ONE, R::new(-1, 3)?]);
    let d = integers([1, 2]);
    let f = c * &a * &b * &b * &d * &d * &d * &d;
    let result = f.square_free_factorization().unwrap();
    assert_eq!(result.unit, unit);
    assert_eq!(result.factors, [(a, 1), (b, 2), (d, 4)]);
    let mut reconstructed = P::new([result.unit]);
    for (factor, power) in result.factors {
        assert_eq!(factor.gcd(&factor.derivative()), integers([1]));
        assert_eq!(factor.gcd(&reconstructed), integers([1]));
        for _ in 0..power {
            reconstructed *= &factor;
        }
    }
    assert_eq!(reconstructed, f);
    Ok(())
}

#[test]
fn coefficient_caps_reject_growth_before_cancellation() -> Test {
    // All inputs and outputs fit two bits. The middle coefficient
    // accumulates 3 + 1 - 1, exceeding the limit before cancellation.
    let a = integers([1, 1, -1]);
    let b = integers([1, 1, 3]);
    let range = ConversionError::Range;
    assert_eq!(&a * &b, integers([1, 2, 3, 2, -3]));
    assert_eq!(a.checked_mul_with_max_bits(&b, 2), Err(range));
    assert_eq!(a.checked_mul_with_max_bits(&b, 3)?, &a * &b);
    assert_eq!(a.checked_mul_with_max_bits(&P::ZERO, 2)?, P::ZERO);
    assert_eq!(
        a.checked_mul_with_max_bits(&b, 0),
        Err(ConversionError::Invalid)
    );

    let dividend = integers([1, 0, 0, 0]);
    let divisor = integers([2, -1]);
    // The remainder after dividing x^3 by 2x-1 is 1/8.
    assert_eq!(
        dividend.checked_div_rem_with_max_bits(&divisor, 3),
        Err(range)
    );
    assert_eq!(
        dividend.checked_div_rem_with_max_bits(&divisor, 4)?,
        dividend.checked_div_rem(&divisor)?
    );
    assert_eq!(
        dividend.checked_div_rem_with_max_bits(&P::ZERO, 3),
        Err(ConversionError::DivisionByZero)
    );
    assert_eq!(
        dividend.checked_div_rem_with_max_bits(&divisor, 0),
        Err(ConversionError::Invalid)
    );
    assert_eq!(
        P::ZERO.checked_div_rem_with_max_bits(&divisor, 1),
        Err(range)
    );
    Ok(())
}
