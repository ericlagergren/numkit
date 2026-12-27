//! Saturating, wrapping and overflowing operations at fixed scales, and
//! saturating operations on .NET decimals, against exact integers.
#![cfg(test)]
use numkit::{
    ConversionError, DotNetDecimal, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, Numeric,
    Rounding,
};

const MODES: [Rounding; 10] = [
    Rounding::HalfEven,
    Rounding::HalfUp,
    Rounding::HalfDown,
    Rounding::HalfCeiling,
    Rounding::HalfFloor,
    Rounding::Up,
    Rounding::Down,
    Rounding::Floor,
    Rounding::Ceiling,
    Rounding::ZeroFiveUp,
];

/// Whether to move an inexact quotient q, truncated toward zero, away from
/// zero. `side` compares the discarded part with half a unit.
fn away(mode: Rounding, neg: bool, side: core::cmp::Ordering, odd: bool, fives: bool) -> bool {
    match mode {
        Rounding::HalfEven => side.is_gt() || (side.is_eq() && odd),
        Rounding::HalfUp => side.is_ge(),
        Rounding::HalfDown => side.is_gt(),
        Rounding::HalfCeiling => side.is_gt() || (side.is_eq() && !neg),
        Rounding::HalfFloor => side.is_gt() || (side.is_eq() && neg),
        Rounding::Up => true,
        Rounding::Down => false,
        Rounding::Floor => neg,
        Rounding::Ceiling => !neg,
        Rounding::ZeroFiveUp => fives,
    }
}

/// Round n / d to an integer.
fn rounded(n: i128, d: i128, mode: Rounding) -> i128 {
    let (q, rem) = (n / d, (n % d).abs());
    if rem == 0 {
        return q;
    }
    let neg = (n < 0) != (d < 0);
    let up = away(mode, neg, (2 * rem).cmp(&d.abs()), q % 2 != 0, q % 5 == 0);
    q + if !up {
        0
    } else if neg {
        -1
    } else {
        1
    }
}

/// Every pair of one or two digits. The fused operation also takes every
/// one-digit addend, or those next to zero for longer factors.
#[test]
fn all_short_numbers() {
    fn check<const S: i16>() {
        let up = 10i128.pow(S.max(0) as u32);
        let down = 10i128.pow(S.min(0).unsigned_abs().into());
        macro_rules! digits {
            ($p:literal, $max:literal, $add:literal) => {{
                type T<const S: i16> = Numeric<$p, S>;
                let new = |n| T::<S>::from_i128(n).unwrap();
                let clamped = |n: i128| new(n.clamp(-$max, $max));
                for a in -$max..=$max {
                    let x = new(a);
                    assert_eq!(x.saturating_neg(), new(-a));
                    assert_eq!(x.saturating_abs(), new(a.abs()));
                    for b in -$max..=$max {
                        let y = new(b);
                        assert_eq!(x.saturating_add(y), clamped(a + b));
                        assert_eq!(x.saturating_sub(y), clamped(a - b));
                        for mode in MODES {
                            assert_eq!(
                                x.saturating_mul(y, mode),
                                clamped(rounded(a * b * down, up, mode)),
                                "{a} * {b} at {S} ({mode:?})"
                            );
                            let want = if b == 0 {
                                Err(ConversionError::DivisionByZero)
                            } else {
                                Ok(clamped(rounded(a * up, b * down, mode)))
                            };
                            assert_eq!(
                                x.saturating_div(y, mode),
                                want,
                                "{a} / {b} at {S} ({mode:?})"
                            );
                            for c in -$add..=$add {
                                assert_eq!(
                                    x.saturating_mul_add(y, new(c), mode),
                                    clamped(rounded(a * b * down + c * up, up, mode)),
                                    "{a} * {b} + {c} at {S} ({mode:?})"
                                );
                            }
                        }
                    }
                }
            }};
        }
        digits!(1, 9i128, 9);
        digits!(2, 99i128, 1);
    }
    check::<-2>();
    check::<0>();
    check::<1>();
    check::<3>();
}

/// The exact result is outside the range, but rounding decides whether the
/// coefficient is.
#[test]
fn rounding_next_to_the_limits() {
    macro_rules! limits {
        ($t:ident) => {{
            type T = $t<1>;
            let (tenth, less) = ("0.1".parse::<T>().unwrap(), "-0.1".parse::<T>().unwrap());
            for mode in MODES {
                for tenths in 1..=9i128 {
                    let part = (1..tenths).fold(tenth, |z, _| z.checked_add(tenth).unwrap());
                    // MAX + 0.tenths and MIN - 0.tenths, in units of the
                    // last place.
                    let high = part.saturating_mul_add(tenth, T::MAX, mode);
                    let low = part.saturating_mul_add(less, T::MIN, mode);
                    assert_eq!((high, low), (T::MAX, T::MIN));
                    let up = |neg, odd, fives| away(mode, neg, tenths.cmp(&5), odd, fives);
                    let range = ConversionError::Range;
                    // Each maximum is odd. Each minimum is even.
                    let max = part.checked_mul_add(tenth, T::MAX, mode);
                    let fives = T::MAX.to_string().ends_with(['0', '5']);
                    assert_eq!(
                        max,
                        if up(false, true, fives) {
                            Err(range)
                        } else {
                            Ok(T::MAX)
                        }
                    );
                    let min = part.checked_mul_add(less, T::MIN, mode);
                    let fives = T::MIN.to_string().ends_with(['0', '5']);
                    let odd = T::MIN.to_string().ends_with(['1', '3', '5', '7', '9']);
                    assert_eq!(
                        min,
                        if up(true, odd, fives) {
                            Err(range)
                        } else {
                            Ok(T::MIN)
                        }
                    );
                }
            }
        }};
    }
    type Digits9<const S: i16> = Numeric<9, S>;
    type Digits18<const S: i16> = Numeric<18, S>;
    type Digits38<const S: i16> = Numeric<38, S>;
    type Digits76<const S: i16> = Numeric<76, S>;
    limits!(Fixed32);
    limits!(Fixed64);
    limits!(Fixed96);
    limits!(Fixed128);
    limits!(Fixed256);
    limits!(Digits9);
    limits!(Digits18);
    limits!(Digits38);
    limits!(Digits76);
}

/// Two's-complement reduction by the native casts.
#[test]
fn low_words() {
    fn check<const S: i16>() {
        let up = 10i128.pow(S.max(0) as u32);
        let down = 10i128.pow(S.min(0).unsigned_abs().into());
        let edges = [
            i32::MIN,
            i32::MIN + 1,
            -70_000,
            -3,
            0,
            1,
            7,
            65_536,
            i32::MAX - 1,
            i32::MAX,
        ];
        let low = |n: i128| {
            let z = n as i32;
            (Fixed32::<S>::from_raw(z), i128::from(z) != n)
        };
        for a in edges {
            for b in edges {
                let (x, y) = (Fixed32::from_raw(a), Fixed32::from_raw(b));
                let (a, b) = (i128::from(a), i128::from(b));
                assert_eq!(x.overflowing_add(y), low(a + b));
                assert_eq!(x.overflowing_sub(y), low(a - b));
                assert_eq!(x.overflowing_neg(), low(-a));
                assert_eq!(x.overflowing_abs(), low(a.abs()));
                for mode in MODES {
                    let want = low(rounded(a * b * down, up, mode));
                    assert_eq!(x.overflowing_mul(y, mode), want, "{a} * {b} {mode:?}");
                    assert_eq!(x.wrapping_mul(y, mode), want.0);
                }
            }
        }
    }
    check::<-12>();
    check::<-1>();
    check::<0>();
    check::<2>();
    check::<9>();
}

#[test]
fn dotnet_limits() -> Result<(), ConversionError> {
    type D = DotNetDecimal;
    const LIMIT: D = D::MIN.saturating_sub(D::ONE);
    assert_eq!(LIMIT.to_bits(), D::MIN.to_bits());
    let tenth: D = "0.1".parse()?;
    let half: D = "0.5".parse()?;
    let less: D = "0.4999999999999999999999999999".parse()?;
    // The maximum is odd, so that a tie rounds away from it.
    assert_eq!(D::MAX.checked_add(less)?.to_bits(), D::MAX.to_bits());
    assert_eq!(D::MAX.checked_add(half), Err(ConversionError::Range));
    for x in [less, half, D::ONE, D::MAX] {
        assert_eq!(D::MAX.saturating_add(x).to_bits(), D::MAX.to_bits());
        assert_eq!(D::MIN.saturating_sub(x).to_bits(), D::MIN.to_bits());
    }
    assert_eq!(D::MIN.saturating_mul(D::TWO).to_bits(), D::MIN.to_bits());
    assert_eq!(D::MIN.saturating_div(tenth)?.to_bits(), D::MIN.to_bits());
    let fused = D::MAX.saturating_mul_add(D::TWO, D::MIN, Rounding::HalfEven);
    assert_eq!(fused.to_bits(), D::MAX.to_bits());
    for x in [D::MAX, D::ZERO] {
        assert_eq!(
            x.saturating_div(D::ZERO),
            Err(ConversionError::DivisionByZero)
        );
    }
    Ok(())
}

#[test]
fn constant_expressions() {
    type T = Fixed64<2>;
    type N = Numeric<5, 2>;
    const MODE: Rounding = Rounding::HalfEven;
    const SUM: T = T::MAX.saturating_add(T::MAX);
    const GAP: T = T::ZERO.saturating_sub(T::MIN);
    const NEG: T = T::MIN.saturating_neg();
    const ABS: T = T::MIN.saturating_abs();
    const PRODUCT: N = N::MIN.saturating_mul(N::MAX, MODE);
    const QUOTIENT: Result<N, ConversionError> = N::MIN.saturating_div(N::ZERO, MODE);
    const FUSED: N = N::MAX.saturating_mul_add(N::MAX, N::MIN, MODE);
    const MOVED: Fixed64<4> = T::MIN.saturating_rescale(MODE);
    const WRAPPED: (T, bool) = T::MAX.overflowing_add(T::from_raw(1));
    const LOW: Fixed256<0> = Fixed256::<0>::MAX.wrapping_mul(Fixed256::<0>::MAX, MODE);
    assert_eq!(WRAPPED, (T::MIN, true));
    // (2^255 - 1)² is one more than a multiple of 2^256.
    assert_eq!(LOW, Fixed256::from_i128(1));
    assert_eq!([SUM, GAP, NEG, ABS], [T::MAX; 4]);
    assert_eq!(PRODUCT, N::MIN);
    assert_eq!(QUOTIENT, Err(ConversionError::DivisionByZero));
    assert_eq!(FUSED, N::MAX);
    assert_eq!(MOVED, Fixed64::MIN);
}

#[cfg(feature = "alloc")]
mod exact {
    use core::fmt::Debug;

    use num_traits::{Signed, Zero};
    use numkit::BigInt;

    use super::{
        ConversionError, DotNetDecimal, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, MODES,
        Numeric, Rounding, away,
    };

    /// Convert through the public integers or words.
    trait Coefficient: Copy + Debug + PartialEq {
        fn new(n: &BigInt) -> Self;
        fn get(self) -> BigInt;
    }

    /// Sign-extended words of an integer below 2^255.
    fn words(n: &BigInt) -> [u64; 4] {
        let bytes = n.to_signed_bytes_le();
        let fill = if n.is_negative() { 0xff } else { 0 };
        core::array::from_fn(|i| {
            u64::from_le_bytes(core::array::from_fn(|j| {
                bytes.get(8 * i + j).copied().unwrap_or(fill)
            }))
        })
    }

    fn integer(x: [u64; 4]) -> BigInt {
        BigInt::from_signed_bytes_le(x.map(u64::to_le_bytes).as_flattened())
    }

    macro_rules! coefficient {
        ($t:ident, |$n:ident| $new:expr, |$x:ident| $get:expr) => {
            impl<const S: i16> Coefficient for $t<S> {
                fn new($n: &BigInt) -> Self {
                    $new
                }
                fn get(self) -> BigInt {
                    let $x = self;
                    $get
                }
            }
        };
    }
    coefficient!(Fixed32, |n| Self::from_raw(n.try_into().unwrap()), |x| x
        .raw()
        .into());
    coefficient!(Fixed64, |n| Self::from_raw(n.try_into().unwrap()), |x| x
        .raw()
        .into());
    coefficient!(
        Fixed96,
        |n| Self::from_raw(n.try_into().unwrap()).unwrap(),
        |x| x.raw().into()
    );
    coefficient!(Fixed128, |n| Self::from_raw(n.try_into().unwrap()), |x| x
        .raw()
        .into());
    coefficient!(Fixed256, |n| Self::from_raw(words(n)), |x| integer(x.raw()));

    impl<const P: i16, const S: i16> Coefficient for Numeric<P, S>
    where
        (): numkit::NumericPrecision<P>,
    {
        fn new(n: &BigInt) -> Self {
            Self::from_raw(words(n)).unwrap()
        }
        fn get(self) -> BigInt {
            integer(self.raw())
        }
    }

    fn ten(n: i32) -> BigInt {
        BigInt::from(10).pow(n.max(0) as u32)
    }

    fn rounded(n: &BigInt, d: &BigInt, mode: Rounding) -> BigInt {
        let (q, rem) = (n / d, (n % d).abs());
        if rem.is_zero() {
            return q;
        }
        let neg = n.is_negative() != d.is_negative();
        let side = (rem * 2u8).cmp(&d.abs());
        if !away(mode, neg, side, q.bit(0), (&q % 5u8).is_zero()) {
            q
        } else if neg {
            q - 1
        } else {
            q + 1
        }
    }

    struct Samples(u64);

    impl Samples {
        fn word(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }

        /// An integer of any length up to the limit.
        fn integer(&mut self, max: &BigInt) -> BigInt {
            let wide = integer(core::array::from_fn(|_| self.word()));
            let cut = self.word() % max.bits();
            (wide % (max + 1)) >> cut
        }

        /// Pairs of limits, special numbers and random ones. Others have a
        /// product or quotient next to a limit.
        fn pairs(&mut self, min: &BigInt, max: &BigInt, scale: i32) -> Vec<(BigInt, BigInt)> {
            let mut list: Vec<BigInt> = [-10, -3, -1, 0, 1, 2, 5].map(BigInt::from).into();
            list.extend([min.clone(), min + 1, min / 2, max / 2, max - 1, max.clone()]);
            list.extend((0..5).map(|_| self.integer(max)));
            let mut pairs = Vec::new();
            for a in &list {
                pairs.extend(list.iter().map(|b| (a.clone(), b.clone())));
            }
            if scale.abs() > 200 {
                return pairs;
            }
            let (up, down) = (ten(scale), ten(-scale));
            for _ in 0..20 {
                let a = self.integer(max);
                if a.is_zero() {
                    continue;
                }
                for limit in [min, max] {
                    let product = limit * &up / (&a * &down);
                    let quotient = &a * &up / (limit * &down);
                    for b in [product, quotient] {
                        for b in [&b - 1, b.clone(), b + 1] {
                            if b >= *min && b <= *max {
                                pairs.push((a.clone(), b));
                            }
                        }
                    }
                }
            }
            pairs
        }
    }

    macro_rules! saturates {
        ($s:literal, $t:ident, $($out:literal),+) => {{
            type T = $t<$s>;
            let (min, max) = (T::MIN.get(), T::MAX.get());
            let clamped = |n: BigInt| T::new(&n.clamp(min.clone(), max.clone()));
            let (up, down) = (ten($s), ten(-$s));
            let mut samples = Samples(0x6a09_e667_f3bc_c909);
            for (a, b) in samples.pairs(&min, &max, $s) {
                let (x, y) = (T::new(&a), T::new(&b));
                assert_eq!(x.saturating_add(y), clamped(&a + &b), "{a} + {b}");
                assert_eq!(x.saturating_sub(y), clamped(&a - &b), "{a} - {b}");
                assert_eq!(x.saturating_neg(), clamped(-&a), "{a}");
                assert_eq!(x.saturating_abs(), clamped(a.abs()), "{a}");
                let product = &a * &b * &down;
                // The addend can bring a product back into range.
                let c = [
                    samples.integer(&max),
                    min.clone(),
                    max.clone(),
                    -(&product / &up).clamp(-&max, max.clone()),
                ];
                for (i, mode) in MODES.into_iter().enumerate() {
                    let want = clamped(rounded(&product, &up, mode));
                    assert_eq!(x.saturating_mul(y, mode), want, "{a} * {b} {mode:?}");
                    let want = if b.is_zero() {
                        Err(ConversionError::DivisionByZero)
                    } else {
                        Ok(clamped(rounded(&(&a * &up), &(&b * &down), mode)))
                    };
                    assert_eq!(x.saturating_div(y, mode), want, "{a} / {b} {mode:?}");
                    let c = &c[i % c.len()];
                    let want = clamped(rounded(&(&product + c * &up), &up, mode));
                    let z = x.saturating_mul_add(y, T::new(c), mode);
                    assert_eq!(z, want, "{a} * {b} + {c} {mode:?}");
                    $({
                        type U = $t<$out>;
                        let n = rounded(&(&a * ten($out - $s)), &ten($s - $out), mode);
                        let want = U::new(&n.clamp(min.clone(), max.clone()));
                        let z = x.saturating_rescale::<$out>(mode);
                        assert_eq!(z, want, "{a} from {} to {} {mode:?}", $s, $out);
                    })+
                }
            }
        }};
    }

    /// A .NET decimal overflows only if the exact value, rounded to an
    /// integer, exceeds 96 bits. Otherwise the checked result stands.
    #[test]
    fn dotnet() {
        type D = DotNetDecimal;
        let max = BigInt::from(D::MAX_COEFFICIENT);
        let mut samples = Samples(0x3c6e_f372_fe94_f82b);
        let mut list = vec![D::MAX, D::MIN, D::ONE, D::TWO, D::ZERO];
        for scale in [0, 1, 13, 14, 27, 28] {
            for m in [1, 5, D::MAX_COEFFICIENT / 2 + 1, D::MAX_COEFFICIENT] {
                list.push(D::new(scale % 2 == 0, m, scale).unwrap());
            }
            for _ in 0..2 {
                let m = samples.integer(&max).abs().try_into().unwrap();
                list.push(D::new(samples.word().is_multiple_of(2), m, scale).unwrap());
            }
        }
        // The integer coefficient at scale 28.
        let units = |x: D| {
            let m = BigInt::from(x.coefficient()) * ten(28 - i32::from(x.scale()));
            if x.is_sign_negative() { -m } else { m }
        };
        // Compare n / d with the range before accepting a checked result.
        let expect = |n: &BigInt, d: &BigInt, mode, z: Result<D, ConversionError>| {
            let whole = rounded(n, d, mode);
            if whole > max {
                assert_eq!(z, Err(ConversionError::Range));
                D::MAX.to_bits()
            } else if whole < -&max {
                assert_eq!(z, Err(ConversionError::Range));
                D::MIN.to_bits()
            } else {
                z.unwrap().to_bits()
            }
        };
        let one = ten(28);
        let square = ten(56);
        let even = Rounding::HalfEven;
        for &x in &list {
            for &y in &list {
                let (a, b) = (units(x), units(y));
                let want = expect(&(&a + &b), &one, even, x.checked_add(y));
                assert_eq!(x.saturating_add(y).to_bits(), want, "{x} + {y}");
                let want = expect(&(&a - &b), &one, even, x.checked_sub(y));
                assert_eq!(x.saturating_sub(y).to_bits(), want, "{x} - {y}");
                for mode in MODES {
                    let want = expect(&(&a * &b), &square, mode, x.checked_mul_round(y, mode));
                    let z = x.saturating_mul_round(y, mode);
                    assert_eq!(z.to_bits(), want, "{x} * {y} {mode:?}");
                    let z = x.saturating_div_round(y, mode);
                    if y.is_zero() {
                        assert_eq!(z, Err(ConversionError::DivisionByZero));
                    } else {
                        let want = expect(&a, &b, mode, x.checked_div_round(y, mode));
                        assert_eq!(z.unwrap().to_bits(), want, "{x} / {y} {mode:?}");
                    }
                    for c in [D::MAX, D::MIN, y] {
                        let n = &a * &b + units(c) * &one;
                        let want = expect(&n, &square, mode, x.checked_mul_add(y, c, mode));
                        let z = x.saturating_mul_add(y, c, mode);
                        assert_eq!(z.to_bits(), want, "{x} * {y} + {c} {mode:?}");
                    }
                }
                assert_eq!(
                    x.saturating_mul(y).to_bits(),
                    x.saturating_mul_round(y, even).to_bits()
                );
                assert_eq!(x.saturating_div(y), x.saturating_div_round(y, even));
            }
        }
    }

    macro_rules! wraps {
        ($s:expr, $t:ident) => {{
            type T = $t<{ $s }>;
            let (min, max) = (T::MIN.get(), T::MAX.get());
            let span = &max - &min + 1;
            // Add or remove whole spans until the integer is in range.
            let low = |n: BigInt| {
                let z = ((&n - &min) % &span + &span) % &span + &min;
                (T::new(&z), z != n)
            };
            let scale = i32::from($s);
            let (up, down) = (ten(scale), ten(-scale));
            let mut samples = Samples(0xbb67_ae85_84ca_a73b);
            for (a, b) in samples.pairs(&min, &max, scale) {
                let (x, y) = (T::new(&a), T::new(&b));
                let want = low(&a + &b);
                assert_eq!(x.overflowing_add(y), want, "{a} + {b}");
                assert_eq!(x.wrapping_add(y), want.0, "{a} + {b}");
                let want = low(&a - &b);
                assert_eq!(x.overflowing_sub(y), want, "{a} - {b}");
                assert_eq!(x.wrapping_sub(y), want.0, "{a} - {b}");
                assert_eq!(x.overflowing_neg(), low(-&a), "{a}");
                assert_eq!(x.wrapping_neg(), low(-&a).0, "{a}");
                assert_eq!(x.overflowing_abs(), low(a.abs()), "{a}");
                assert_eq!(x.wrapping_abs(), low(a.abs()).0, "{a}");
                let product = &a * &b * &down;
                for mode in MODES {
                    let want = low(rounded(&product, &up, mode));
                    assert_eq!(x.overflowing_mul(y, mode), want, "{a} * {b} {mode:?}");
                    assert_eq!(x.wrapping_mul(y, mode), want.0, "{a} * {b} {mode:?}");
                }
            }
        }};
    }

    /// A power of ten above 10^width has no low bits left, but one just
    /// below keeps some. Dropped places can exceed the whole product.
    #[test]
    fn low_bits() {
        macro_rules! scales {
            ($t:ident: $($s:expr),+) => {$( wraps!($s, $t); )+};
        }
        macro_rules! widths {
            ($($t:ident: $width:literal;)+) => {$(
                scales!($t: 0, 1, 9, 19, 20, 38, 39, 77, 78);
                scales!($t: 154, 155, i16::MAX);
                scales!($t: -1, -19, -20, -77, -154);
                scales!($t: 1 - $width, -$width, -1 - $width, -513, i16::MIN);
            )+};
        }
        widths! {
            Fixed32: 32;
            Fixed64: 64;
            Fixed96: 96;
            Fixed128: 128;
            Fixed256: 256;
        }
    }

    /// Scales on both sides of the point, through those that exceed the
    /// powers in each table.
    macro_rules! scales {
        ($($name:ident: $t:ident;)+) => {$(
            #[test]
            fn $name() {
                saturates!(-200, $t, -198, 0);
                saturates!(-3, $t, -5, 4);
                saturates!(0, $t, 0, 1, -40);
                saturates!(2, $t, 0, 1, 3);
                saturates!(9, $t, 2, 18, 100);
                saturates!(18, $t, 17, 20);
                saturates!(28, $t, 2);
                saturates!(38, $t, 0);
                saturates!(76, $t, 0);
                saturates!(155, $t, 0);
                saturates!(1000, $t, 999);
            }
        )+};
    }
    type Digits5<const S: i16> = Numeric<5, S>;
    type Digits18<const S: i16> = Numeric<18, S>;
    type Digits19<const S: i16> = Numeric<19, S>;
    type Digits38<const S: i16> = Numeric<38, S>;
    type Digits39<const S: i16> = Numeric<39, S>;
    type Digits76<const S: i16> = Numeric<76, S>;
    scales! {
        fixed32: Fixed32;
        fixed64: Fixed64;
        fixed96: Fixed96;
        fixed128: Fixed128;
        fixed256: Fixed256;
        digits5: Digits5;
        digits18: Digits18;
        digits19: Digits19;
        digits38: Digits38;
        digits39: Digits39;
        digits76: Digits76;
    }
}

/// Scales that no table of powers covers.
#[test]
fn extreme_scales() {
    macro_rules! ends {
        ($t:ident) => {{
            type Coarse = $t<{ i16::MIN }>;
            type Fine = $t<{ i16::MAX }>;
            for mode in MODES {
                let up = |neg| away(mode, neg, core::cmp::Ordering::Less, false, true);
                let x = Coarse::MAX;
                assert_eq!(x.saturating_mul(Coarse::MIN, mode), Coarse::MIN);
                assert_eq!(x.saturating_mul_add(x, Coarse::MIN, mode), Coarse::MAX);
                let one = if up(false) { unit() } else { Coarse::ZERO };
                assert_eq!(x.saturating_div(x, mode), Ok(one));
                let y = Fine::MIN;
                assert_eq!(y.saturating_div(Fine::MAX, mode), Ok(Fine::MIN));
                assert_eq!(
                    y.saturating_div(Fine::ZERO, mode),
                    Err(ConversionError::DivisionByZero)
                );
                assert_eq!(x.saturating_rescale::<{ i16::MAX }>(mode), Fine::MAX);
                assert_eq!(
                    Coarse::MIN.saturating_rescale::<{ i16::MAX }>(mode),
                    Fine::MIN
                );
                let small = y.saturating_rescale::<{ i16::MIN }>(mode);
                assert_eq!(small == Coarse::ZERO, !up(true));
            }
        }};
    }
    fn unit<T: core::str::FromStr>() -> T {
        "1e32768".parse().ok().unwrap()
    }
    type Digits18<const S: i16> = Numeric<18, S>;
    type Digits76<const S: i16> = Numeric<76, S>;
    ends!(Fixed32);
    ends!(Fixed64);
    ends!(Fixed96);
    ends!(Fixed128);
    ends!(Fixed256);
    ends!(Digits18);
    ends!(Digits76);
}
