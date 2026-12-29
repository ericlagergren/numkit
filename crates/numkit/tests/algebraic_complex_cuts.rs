//! FLINT computes the operation in complex qqbar before projection.
#![cfg(feature = "alloc")]

use core::cmp::Ordering::{Equal, Greater, Less};

use numkit::{
    AlgebraicReal as A, BigUint, Complex, ConversionError, Rational as Q, RationalPolynomial as P,
};

type Test = Result<(), Box<dyn std::error::Error>>;
type Z = Complex<A>;

fn root<const N: usize>(p: [i128; N], a: i128, b: i128) -> Result<A, ConversionError> {
    A::new(
        P::new(p.map(Q::from_integer)),
        Q::from_integer(a)..=Q::from_integer(b),
    )
}

fn input(name: &str) -> Result<Z, ConversionError> {
    let s = |k: i128| root([1, 0, -k], 0, 3);
    // Give the axis zeros nonlinear polynomials with nonreal roots.
    let zero = || root([1, 0, 1, 0], -1, 1);
    Ok(match name {
        "rad" => Z::new(s(2)?, s(3)?),
        "other" => Z::new(s(5)?, root([1, 0, -7], -3, 0)?),
        "cubic" => Z::new(root([1, 0, 0, -2], 1, 2)?, s(3)?),
        "shift" => Z::new(s(2)?, A::try_from(Q::ONE)?),
        "den" => Z::new(A::try_from(Q::ONE)?, root([1, 0, 0, -5], 1, 2)?),
        "swap" => Z::new(s(3)?, s(2)?),
        "turn" => Z::new(root([1, 0, -3], -2, 0)?, s(2)?),
        "equal" => Z::new(root([3, 0, -6], 1, 2)?, root([-2, 0, 6], 1, 2)?),
        "bar" => Z::new(s(2)?, root([1, 0, -3], -2, 0)?),
        "real" => Z::new(s(5)?, zero()?),
        "imag" => Z::new(zero()?, root([1, 0, -5], -3, 0)?),
        // Principal roots of 1 ± i have positive real part, with squared
        // components (√2+1)/2 and (√2−1)/2 respectively.
        "upper" | "lower" => {
            let (a, b) = if name == "upper" { (0, 1) } else { (-1, 0) };
            Z::new(
                root([4, 0, -4, 0, -1], 1, 2)?,
                root([4, 0, 4, 0, -1], a, b)?,
            )
        }
        // The principal cube root of −1 is (1 + i√3)/2.
        "unit" => Z::new(A::try_from(Q::new(1, 2)?)?, root([4, 0, -3], 0, 1)?),
        _ => return Err(ConversionError::Invalid),
    })
}

fn check(x: &A, witness: &str, line: &str) -> Test {
    if let Some((n, d)) = witness.split_once('/') {
        let q = Q::from_ratio(
            n.parse().map_err(|_| ConversionError::Invalid)?,
            d.parse().map_err(|_| ConversionError::Invalid)?,
        )?;
        assert_eq!(x.try_cmp_rational(&q)?, Equal, "{line}");
    } else {
        let k = witness
            .parse::<numkit::BigInt>()
            .map_err(|_| ConversionError::Invalid)?;
        let scale = BigUint::from(10u8).pow(80);
        let lo = Q::from_ratio(k.clone(), scale.clone())?;
        let hi = Q::from_ratio(k + 1, scale)?;
        assert_eq!(x.try_cmp_rational(&lo)?, Greater, "{line}");
        assert_eq!(x.try_cmp_rational(&hi)?, Less, "{line}");
    }
    Ok(())
}

#[test]
fn projected_results() -> Test {
    let mut pairs = 0;
    let mut norms = 0;
    let mut exact = 0;
    for line in include_str!("algebraic_complex_cuts.txt").lines() {
        let [op, lhs, rhs, re, im]: [&str; 5] = line
            .split_ascii_whitespace()
            .collect::<Vec<_>>()
            .try_into()
            .unwrap();
        exact += usize::from(re.contains('/')) + usize::from(im.contains('/'));
        let x = input(lhs)?;
        let result = match op {
            "norm" => {
                assert_eq!((rhs, im), ("-", "-"));
                let norm = x.try_norm_sqr(64)?.ok_or(line)?;
                check(&norm, re, line)?;
                norms += 1;
                continue;
            }
            "conj" => {
                assert_eq!(rhs, "-");
                x.try_conj()?
            }
            "add" => x.try_add(&input(rhs)?, 64)?.ok_or(line)?,
            "sub" => x.try_sub(&input(rhs)?, 64)?.ok_or(line)?,
            "mul" => x.try_mul(&input(rhs)?, 64)?.ok_or(line)?,
            "div" => x.try_div(&input(rhs)?, 64)?.ok_or(line)?,
            _ => return Err(line.into()),
        };
        check(&result.re, re, line)?;
        check(&result.im, im, line)?;
        pairs += 1;
    }
    assert_eq!((pairs, norms, exact), (53, 6, 35));
    Ok(())
}
