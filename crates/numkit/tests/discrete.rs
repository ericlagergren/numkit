//! Independent combinatorial identities and exact rational references.
#![cfg(feature = "stats")]

use numkit::{
    BigInt, BigUint, ConversionError, Rational,
    discrete::{
        MAX_BINOMIAL_TERMS, MAX_EVEN_BERNOULLI, MAX_FACTORIAL, MAX_FIBONACCI, MAX_HARMONIC,
        bernoulli, binomial, factorial, fibonacci, harmonic,
    },
};

type Test = Result<(), ConversionError>;

/// Pascal's addition rule, independent of the product quotient.
fn pascal(n: u32) -> Vec<i128> {
    let mut row = vec![1];
    for _ in 0..n {
        let mut next = vec![1];
        next.extend(row.windows(2).map(|pair| pair[0] + pair[1]));
        next.push(1);
        row = next;
    }
    row
}

#[test]
fn integer_products_and_subsets() -> Test {
    let mut product = BigUint::from(1u8);
    for n in 0..=256 {
        assert_eq!(factorial(n)?, product);
        product *= n + 1;
    }
    for n in 0..=70 {
        for (k, ways) in pascal(n).into_iter().enumerate() {
            assert_eq!(binomial(n, k as u32)?, BigUint::from(ways as u128));
        }
        assert_eq!(binomial(n, n + 1)?, BigUint::ZERO);
    }
    // Python math.comb(2**32 - 1, 9), exercising both ends of the row.
    let expected =
        "1370489503965891341301000317428824485061902590527830065295254589492217096632795135"
            .parse::<BigUint>()
            .unwrap();
    for k in [9, u32::MAX - 9] {
        assert_eq!(binomial(u32::MAX, k)?, expected);
    }
    assert_eq!(binomial(u32::MAX, u32::MAX)?, BigUint::from(1u8));
    assert_eq!(binomial(u32::MAX, 0)?, BigUint::ONE);
    for k in [1, u32::MAX - 1] {
        assert_eq!(binomial(u32::MAX, k)?, BigUint::from(u32::MAX));
    }
    Ok(())
}

#[test]
fn binomial_beyond_ten_thousand_factors() -> Test {
    assert_eq!(MAX_BINOMIAL_TERMS, 10_000);
    let k = MAX_BINOMIAL_TERMS + 1;
    // Python math.comb(n, k).bit_length() and math.comb(n, k) % 1_000_000_007.
    for (n, bits, residue) in [
        (2 * k, 19_995, 789_734_811u32),
        (u32::MAX, 201_561, 768_673_683),
    ] {
        let coefficient = binomial(n, k)?;
        assert_eq!(coefficient.bits(), bits);
        assert_eq!(&coefficient % 1_000_000_007u32, BigUint::from(residue));
    }
    Ok(())
}

#[test]
fn fibonacci_matches_the_additive_recurrence() -> Test {
    let (mut a, mut b) = (BigUint::ZERO, BigUint::from(1u8));
    for n in 0..=1025 {
        assert_eq!(fibonacci(n)?, a, "F({n})");
        let next = &a + &b;
        (a, b) = (b, next);
    }
    Ok(())
}

#[test]
fn fibonacci_beyond_one_million() -> Test {
    assert_eq!(MAX_FIBONACCI, u32::MAX);
    // Independent small-word recurrence modulo 10^18.
    const M: u64 = 1_000_000_000_000_000_000;
    let (mut a, mut b) = (0u64, 1u64);
    let mut index = 0;
    // Bit counts from GMP mpz_fib_ui and mpz_sizeinbase(F_n, 2).
    for (n, bits) in [
        (1_000_000, 694_241),
        (1_000_001, 694_242),
        (1 << 20, 727_965),
    ] {
        while index < n {
            (a, b) = (b, (a + b) % M);
            index += 1;
        }
        let high = fibonacci(n)?;
        assert_eq!(high.bits(), bits, "F({n})");
        assert_eq!(high % M, BigUint::from(a), "F({n})");
    }
    Ok(())
}

#[test]
fn alternating_harmonic_identity() -> Test {
    // Integrate (1 - (1 - x)^n)/x on [0,1] after expanding the binomial.
    for n in 0..=50 {
        let mut sum = Rational::ZERO;
        for (k, ways) in pascal(n).into_iter().enumerate().skip(1) {
            let signed = if k % 2 == 1 { ways } else { -ways };
            sum += Rational::new(signed, k as u128)?;
        }
        assert_eq!(harmonic(n)?, sum);
    }
    // Python sum(Fraction(1, k) for k in range(1, 101)).
    assert_eq!(
        harmonic(100)?.to_string(),
        "14466636279520351160221518043104131447711/2788815009188499086581352357412492142272"
    );
    Ok(())
}

#[test]
fn harmonic_beyond_ten_thousand() -> Test {
    assert_eq!(MAX_HARMONIC, u32::MAX);
    // Use a single common denominator and sum integers without
    // reducing any intermediate fraction.
    let n = 10_001;
    let denominator = factorial(n)?;
    let numerator: BigUint = (1..=n).map(|k| &denominator / k).sum();
    let value = harmonic(n)?;
    assert_eq!(value, Rational::from_ratio(numerator.into(), denominator)?);
    assert_eq!(value - harmonic(n - 1)?, Rational::new(1, u128::from(n))?);
    Ok(())
}

#[test]
fn bernoulli_generating_function() -> Test {
    assert_eq!(bernoulli(0)?, Rational::ONE);
    assert_eq!(bernoulli(1)?, Rational::new(-1, 2)?);
    assert_eq!(bernoulli(2)?, Rational::new(1, 6)?);
    assert_eq!(bernoulli(4)?, Rational::new(-1, 30)?);
    for n in [3, 5, 1025, 1027, u32::MAX] {
        assert_eq!(bernoulli(n)?, Rational::ZERO);
    }
    // Multiply the generating series by exp(t) − 1. Every coefficient
    // after the linear one vanishes.
    for n in 1..=40 {
        let mut sum = Rational::ZERO;
        for (k, c) in pascal(n + 1).into_iter().take(n as usize + 1).enumerate() {
            sum += bernoulli(k as u32)? * Rational::from_integer(c);
        }
        assert_eq!(sum, Rational::ZERO);
    }
    // The same independent recurrence using Python fractions.Fraction.
    assert_eq!(
        bernoulli(100)?.to_string(),
        "-94598037819122125295227433069493721872702841533066936133385696204311395415197247711/33330"
    );
    Ok(())
}

#[test]
fn factorial_beyond_one_hundred_thousand() -> Test {
    // Independent modular product, with bit lengths from GMP mpz_fac_ui.
    const M: u64 = 1_000_000_007;
    let mut residue = 1u64;
    let mut index = 0;
    for (n, bits) in [(100_000, 1_516_705), (100_001, 1_516_721)] {
        while index < n {
            index += 1;
            residue = residue * u64::from(index) % M;
        }
        let value = factorial(n)?;
        assert_eq!(value.bits(), bits);
        assert_eq!(value.trailing_zeros(), Some(99_994));
        assert_eq!(value % M, BigUint::from(residue));
    }
    Ok(())
}

#[test]
fn factorial_index_fits_the_output_type() {
    #[cfg(target_pointer_width = "32")]
    {
        assert_eq!(MAX_FACTORIAL, 618_821_159);
        for n in [MAX_FACTORIAL + 1, u32::MAX] {
            assert_eq!(factorial(n), Err(ConversionError::Range));
        }
    }
    #[cfg(target_pointer_width = "64")]
    assert_eq!(MAX_FACTORIAL, u32::MAX);
}

#[test]
fn budget_edges() -> Test {
    assert_eq!(
        binomial(u32::MAX, MAX_BINOMIAL_TERMS + 1)?,
        binomial(u32::MAX, u32::MAX - MAX_BINOMIAL_TERMS - 1)?
    );

    let k = MAX_BINOMIAL_TERMS;
    assert_eq!(binomial(2 * k, k)? * k, binomial(2 * k, k - 1)? * (k + 1));
    // Von Staudt–Clausen gives exactly these primes for index 1024.
    assert_eq!(
        bernoulli(MAX_EVEN_BERNOULLI)?.denominator(),
        BigUint::from(2 * 3 * 5 * 17 * 257u32)
    );
    Ok(())
}

#[test]
fn bernoulli_beyond_1024() -> Test {
    assert_eq!(MAX_EVEN_BERNOULLI, 1024);
    // Von Staudt–Clausen gives the denominators. For prime p > n+1,
    // Faulhaber's formula reduces to sum(k^n, 1 ≤ k < p) = p B_n mod p².
    const P: u64 = 1031;
    for (n, denominator) in [(1026, 2 * 3 * 7 * 19u32), (1028, 2 * 3 * 5)] {
        let b = bernoulli(n)?;
        assert_eq!(b.denominator(), BigUint::from(denominator));
        let mut sum = 0;
        for k in 1..P {
            let power = (0..n).fold(1, |x, _| x * k % (P * P));
            sum = (sum + power) % (P * P);
        }
        assert_eq!(sum % P, 0);
        assert_eq!(
            (b.numerator() - BigInt::from(sum / P) * denominator) % P,
            BigInt::ZERO
        );
    }
    Ok(())
}

#[cfg(target_pointer_width = "32")]
#[test]
fn bernoulli_row_exceeds_the_address_space() {
    for n in [1 << 20, u32::MAX - 1] {
        assert_eq!(bernoulli(n), Err(ConversionError::Range));
    }
}
