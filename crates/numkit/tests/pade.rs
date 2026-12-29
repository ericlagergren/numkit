//! Exact Padé equations, singular systems and degree bounds.
#![cfg(feature = "alloc")]

use numkit::{ConversionError, Rational as Q, RationalPolynomial as P};

type Test = Result<(), ConversionError>;

fn integers<const N: usize>(c: [i128; N]) -> P {
    P::new(c.map(Q::from_integer))
}

fn verify(f: &P, p: &P, q: &P, m: usize, n: usize) {
    assert!(p.degree().is_none_or(|d| d <= m));
    assert!(q.degree().is_some_and(|d| d <= n));
    assert_eq!(q.coefficients().last(), Some(&Q::ONE));
    assert_eq!(p.gcd(q), integers([1]));
    let residual = f * q - p;
    assert!(
        residual
            .coefficients()
            .iter()
            .rev()
            .take(m + n + 1)
            .all(|x| *x == Q::ZERO)
    );
}

#[test]
fn exponential_diagonal_and_ignored_high_powers() -> Test {
    // exp(x) through x^4, with an arbitrary x^5 coefficient.
    let f = P::new([
        Q::from_integer(-99),
        Q::new(1, 24)?,
        Q::new(1, 6)?,
        Q::new(1, 2)?,
        Q::ONE,
        Q::ONE,
    ]);
    let (p, q) = f.pade(2, 2)?;
    assert_eq!(p, P::new([Q::new(1, 12)?, Q::new(1, 2)?, Q::ONE]));
    assert_eq!(q, P::new([Q::new(1, 12)?, Q::new(-1, 2)?, Q::ONE]));
    verify(&f, &p, &q, 2, 2);
    for m in 0..=4 {
        let (p, q) = f.pade(m, 4 - m)?;
        verify(&f, &p, &q, m, 4 - m);
    }
    Ok(())
}

#[test]
fn defective_and_impossible_orders() -> Test {
    // Many Q with Q(0)=1 solve these equations. Return the reduced pair.
    let f = integers([1, 1, 1, 1, 1, 1, 1]);
    let (p, q) = f.pade(3, 3)?;
    assert_eq!(p, integers([1]));
    assert_eq!(q, integers([-1, 1]));
    verify(&f, &p, &q, 3, 3);

    // Dropping a shared factor x from a formal solution would lose
    // a required coefficient in both of these examples.
    assert_eq!(integers([1, 0]).pade(0, 1), Err(ConversionError::Invalid));
    assert_eq!(
        integers([1, 0, 1]).pade(1, 1),
        Err(ConversionError::Invalid)
    );
    assert_eq!(P::ZERO.pade(2, 3)?, (P::ZERO, integers([1])));
    assert_eq!(
        integers([3, 0, -1]).pade(1, 0)?,
        (integers([-1]), integers([1]))
    );
    Ok(())
}

// Independent consistency test for n = 2. The first two columns
// contain the two coefficients of Q and the last is the right hand side.
fn consistent(rows: [[i128; 3]; 2]) -> bool {
    let [[a, b, c], [d, e, f]] = rows;
    if a * e != b * d {
        true
    } else if [a, b, d, e] == [0; 4] {
        c == 0 && f == 0
    } else {
        a * f == c * d && b * f == c * e
    }
}

#[test]
fn singular_and_regular_two_by_two_systems() {
    for mut code in 0..3u32.pow(5) {
        let mut c = [0i128; 5];
        for coefficient in &mut c {
            *coefficient = i128::from(code % 3) - 1;
            code /= 3;
        }
        let [e, d, c, b, a] = c;
        let f = integers([e, d, c, b, a]);
        for (m, rows) in [
            (0, [[a, 0, -b], [b, a, -c]]),
            (1, [[b, a, -c], [c, b, -d]]),
            (2, [[c, b, -d], [d, c, -e]]),
        ] {
            let answer = f.pade(m, 2);
            if consistent(rows) {
                let (p, q) = answer.unwrap();
                verify(&f, &p, &q, m, 2);
            } else {
                assert_eq!(answer, Err(ConversionError::Invalid));
            }
        }
    }
}

#[test]
fn large_matching_orders() -> Test {
    // Truncations of 1/(1−x) have the same reduced approximant.
    let f = P::new(vec![Q::ONE; 513]);
    for (m, n) in [(0, 256), (128, 128), (256, 256)] {
        let (p, q) = f.pade(m, n)?;
        assert_eq!(p, integers([1]));
        assert_eq!(q, integers([-1, 1]));
        verify(&f, &p, &q, m, n);
    }
    // For x^256, Q(0) = 1 forces a nonzero term just beyond m.
    let mut coefficients = vec![Q::ZERO; 257];
    coefficients[0] = Q::ONE;
    assert_eq!(
        P::new(coefficients).pade(255, 1),
        Err(ConversionError::Invalid)
    );
    Ok(())
}

#[test]
fn matched_length_and_monomial_storage() -> Test {
    for (m, n) in [(usize::MAX, 0), (1, usize::MAX), (usize::MAX - 1, 1)] {
        assert_eq!(P::ZERO.pade(m, n), Err(ConversionError::Range));
    }
    let x = integers([1, 0]);
    // This exact answer needs no monomial, even at the largest matched length.
    assert_eq!(x.pade(1, usize::MAX - 2)?, (x.clone(), integers([1])));
    // Here x^(n+1) is required. Its length overflows or cannot fit a Vec.
    for n in [usize::MAX - 1, isize::MAX as usize] {
        assert_eq!(x.pade(0, n), Err(ConversionError::Range));
    }
    Ok(())
}
