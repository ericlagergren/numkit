//! The size of the workspace of a second, wider evaluation. The largest
//! allocation shows it, independent of the speed of the machine.
#![allow(unsafe_code, reason = "a global allocator needs it")]
#![allow(clippy::unwrap_used, reason = "literals in this file are valid")]

use std::{
    alloc::{GlobalAlloc, Layout, System},
    cell::Cell,
};

use numkit::{Context, Decimal, Status};

thread_local! {
    /// Bytes in the largest allocation of this thread.
    static LARGEST: Cell<usize> = const { Cell::new(0) };
    /// Limit each allocation for tests that exercise fallible growth.
    static LIMIT: Cell<usize> = const { Cell::new(usize::MAX) };
    /// Refuse only the next allocation, permitting the error path to run.
    static REFUSE_NEXT: Cell<bool> = const { Cell::new(false) };
}

/// Record the size of each request.
struct Largest;

#[global_allocator]
static ALLOCATOR: Largest = Largest;

fn record(size: usize) {
    LARGEST.with(|n| n.set(n.get().max(size)));
}

// SAFETY: Each method forwards its arguments to the system allocator.
unsafe impl GlobalAlloc for Largest {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        record(layout.size());
        if REFUSE_NEXT.replace(false) || layout.size() > LIMIT.get() {
            return std::ptr::null_mut();
        }
        // SAFETY: The caller upholds the contract of this method.
        unsafe { System.alloc(layout) }
    }

    unsafe fn dealloc(&self, p: *mut u8, layout: Layout) {
        // SAFETY: The caller upholds the contract of this method.
        unsafe { System.dealloc(p, layout) }
    }

    unsafe fn realloc(&self, p: *mut u8, layout: Layout, size: usize) -> *mut u8 {
        record(size);
        if REFUSE_NEXT.replace(false) || size > LIMIT.get() {
            return std::ptr::null_mut();
        }
        // SAFETY: The caller upholds the contract of this method.
        unsafe { System.realloc(p, layout, size) }
    }
}

#[test]
fn decimal_alignment_reuses_wide_storage_without_a_probe() -> Result<(), numkit::ConversionError> {
    // One digit of padding preserves the existing limb count, even
    // when the coefficient is wide enough to trigger a storage probe.
    let width = (1 << 21) / 19 + 2;
    let mut words = vec![0; width];
    words[0] = 1;
    words[width - 1] = 1;
    let mut value = Decimal::from_decimal_limbs(false, &words, 0)?;
    let precision = value.precision();
    LARGEST.set(0);
    value += Decimal::new(1, 1);
    assert_eq!(LARGEST.get(), 0);
    assert_eq!(value.precision(), precision + 1);
    assert_eq!(value.exponent(), -1);
    assert_eq!(value.coefficient_limbs().as_slice().first(), Some(&11));
    Ok(())
}

#[test]
fn decimal_alignment_reserves_the_partial_word_before_growing() {
    let words = 1024;
    let shift = 19 * words as i32 + 18;
    let high = Decimal::new(99, -shift);
    let mut cx = Context::UNLIMITED;
    for (x, y) in [(&Decimal::ONE, &high), (&high, &Decimal::ONE)] {
        LARGEST.set(0);
        let bytes = (words + 2) * size_of::<u64>();
        LIMIT.set(bytes);
        let sum = cx.add(x, y);
        LIMIT.set(usize::MAX);
        assert!(LARGEST.get() <= bytes);
        assert_eq!(sum.precision(), shift as usize + 2);
        assert_eq!(cx.sub(&sum, &high), Decimal::ONE);
        assert!(cx.clear_status().is_empty());
    }
}

#[test]
fn decimal_alignment_reports_a_refused_initial_allocation() {
    let mut cx = Context::UNLIMITED;
    let high = Decimal::new(1, -80);
    LIMIT.set(0);
    let value = cx.add(&high, &Decimal::ONE);
    LIMIT.set(usize::MAX);
    assert!(value.is_nan());
    assert_eq!(cx.status(), Status::INSUFFICIENT_STORAGE);
}

#[test]
fn decimal_sum_reports_refused_result_storage() {
    let max = Decimal::from(u128::MAX);
    let mut ctx = Context::new(39).unwrap();
    let mut out = Decimal::ONE;
    ctx.traps = Status::INSUFFICIENT_STORAGE;
    ctx.raise(Status::CLAMPED);
    REFUSE_NEXT.set(true);
    ctx.add_into(&mut out, &max, &Decimal::ONE);
    assert!(!REFUSE_NEXT.replace(false));
    assert!(out.total_cmp(&Decimal::NAN).is_eq());
    assert_eq!(ctx.check(), Err(Status::INSUFFICIENT_STORAGE));
    assert_eq!(ctx.status(), Status::INSUFFICIENT_STORAGE | Status::CLAMPED);
}

#[test]
fn decimal_sum_carry_reserves_only_four_words() {
    let nines = [9_999_999_999_999_999_999; 3];
    let x = Decimal::from_decimal_limbs(false, &nines, 0).unwrap();
    let expected = Decimal::from_decimal_limbs(false, &[0, 0, 0, 1], 0).unwrap();
    let mut out = x.clone();
    let mut ctx = Context::new(60).unwrap();
    LARGEST.set(0);
    let bytes = 4 * size_of::<u64>();
    LIMIT.set(bytes);
    ctx.add_into(&mut out, &x, &Decimal::ONE);
    LIMIT.set(usize::MAX);
    assert_eq!(LARGEST.get(), bytes);
    assert!(out.total_cmp(&expected).is_eq());
    assert!(ctx.status().is_empty());
}

#[test]
fn equal_scale_decimal_sums_round_without_allocating() {
    let a = Decimal::from_decimal_limbs(false, &[3_141_592_653_589_793_238; 512], 0).unwrap();
    let b = Decimal::from_decimal_limbs(false, &[1_234_567_890_123_456_789; 512], 0).unwrap();
    let mut ctx = Context::new(34).unwrap();
    let mut out = Decimal::ZERO;
    LARGEST.set(0);
    let sum = ctx.add(&a, &b);
    let diff = ctx.sub(&a, &b);
    ctx.add_into(&mut out, &a, &b);
    assert!(out.total_cmp(&sum).is_eq());
    ctx.sub_into(&mut out, &a, &b);
    assert!(out.total_cmp(&diff).is_eq());
    assert_eq!(LARGEST.get(), 0);
    assert_eq!(sum.precision(), 34);
    assert_eq!(diff.precision(), 34);
    assert_eq!(ctx.status(), Status::ROUNDED | Status::INEXACT);
}

#[test]
fn decimal_round_allocates_only_for_the_retained_prefix() {
    let x = Decimal::from_decimal_limbs(false, &[987_654_321; 512], 0).unwrap();
    let mut out = Decimal::ZERO;
    for p in [16, 37, 90, 37] {
        let mut cx = Context::new(p).unwrap();
        LARGEST.set(0);
        cx.round_into(&mut out, &x);
        assert!(LARGEST.get() <= if p == 90 { 6 * size_of::<u64>() } else { 0 });
        assert_eq!(out.precision(), p);
        assert_eq!(cx.clear_status(), Status::ROUNDED | Status::INEXACT);

        if p == 90 {
            let address = out.coefficient_limbs().as_slice().as_ptr();
            LARGEST.set(0);
            cx.round_into(&mut out, &x);
            assert_eq!(LARGEST.get(), 0);
            assert_eq!(out.coefficient_limbs().as_slice().as_ptr(), address);
        }
    }

    // Etiny limits the result to an inline coefficient at a wide precision.
    let x = Decimal::from_decimal_limbs(false, &[123_456_789; 512], -9806).unwrap();
    let mut cx = Context::new(70).unwrap().with_exponents(-20, 20).unwrap();
    LARGEST.set(0);
    cx.round_into(&mut out, &x);
    assert_eq!(LARGEST.get(), 0);
    assert_eq!(out.precision(), 1);
    assert_eq!(out.exponent(), -89);
    assert!(!out.is_zero());
}

#[test]
fn decimal_ball_hull_reports_a_refused_alignment() -> Result<(), numkit::ConversionError> {
    use numkit::{Ball, ConversionError};

    let center = "1e1000000000000".parse::<Decimal>().unwrap();
    let radius = "1e-1000000000000".parse::<Decimal>().unwrap();
    let point = Ball::new(center.clone(), Decimal::ZERO)?;
    let narrow = Ball::new(center, radius)?;
    let mut cx = Context::UNLIMITED;
    // Exercise the storage error without relying on the host's policy
    // for reserving virtual memory or committing it to physical pages.
    LIMIT.set(256);
    let result = point.hull_with(&narrow, &mut cx);
    LIMIT.set(usize::MAX);
    assert_eq!(result, Err(ConversionError::Range));
    assert_eq!(cx.status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}

/// Check each query separately so setup and sign changes stay outside
/// the measured region.
#[test]
fn binary_ball_comparisons_borrow_significands() {
    use std::hint::black_box;

    use numkit::{Ball, BigUint, Inspect, MAX_EXPONENT, binary::Float};

    fn no_alloc<T>(f: impl FnOnce() -> T) -> T {
        LARGEST.set(0);
        let value = black_box(f());
        assert_eq!(LARGEST.get(), 0);
        value
    }

    let sig = (BigUint::ONE << 512usize) + 1u8;
    let near = Float::from_parts(false, sig.clone(), -512).unwrap();
    let tiny = Float::from_parts(false, sig, -MAX_EXPONENT).unwrap();
    for sign in [false, true] {
        let signed = |x: Float| x.with_sign(sign);
        let unit = Ball::new(signed(Float::ONE), Float::ONE).unwrap();
        let zero = Ball::new(signed(Float::ZERO), Float::ZERO).unwrap();
        let narrow = Ball::new(signed(tiny.clone()), tiny.clone()).unwrap();
        let point = Ball::new(signed(near.clone()), Float::ZERO).unwrap();
        let outside = -narrow.center();

        assert_eq!(no_alloc(|| black_box(&near).iter_digits().sum::<u8>()), 2);
        assert!(no_alloc(|| black_box(&near) > black_box(&Float::ONE)));
        for x in [&zero, &point, &narrow] {
            assert!(no_alloc(|| black_box(&unit).contains_ball(black_box(x))));
            assert!(no_alloc(|| black_box(&unit).overlaps(black_box(x))));
            assert!(no_alloc(|| black_box(&unit).contains(black_box(x.center()))));
        }
        assert!(!no_alloc(|| black_box(&unit).contains(black_box(&outside))));
    }
}

/// The logarithm splits off the power of ten, so the leading zeros of its
/// operand need no digits. They used to ask for 100,000, or 41 KB, and the
/// calls took seconds. Exact powers need no large allocation at all.
#[test]
fn leading_zeros_of_logarithms() {
    let nines = "9".repeat(70);
    type Function = fn(&mut Context, &Decimal, &Decimal) -> Decimal;
    let calls: [(Function, &str, &str); 5] = [
        (|c, x, y| c.pow(x, y), "4E-100000", "1.5"),
        (|c, x, y| c.pow(x, y), "4E-100000", "-1.5"),
        (|c, x, y| c.pow(x, y), &format!("{nines}E-100000"), "1100"),
        (|c, x, y| c.log_base(x, y), "1E-3000", "1E-100000"),
        (|c, x, y| c.log_base(x, y), "1E-100000", "1E-2000"),
    ];
    for (f, x, y) in calls {
        let (a, b) = (x.parse().unwrap(), y.parse().unwrap());
        let mut cx = Context::DEFAULT;
        LARGEST.set(0);
        let z = f(&mut cx, &a, &b);
        let bytes = LARGEST.get();
        assert!(z.is_finite(), "{x} {y}");
        // A few hundred digits need less than 1 KB in one allocation, and
        // 100,000 digits need at least 41 KB.
        assert!(bytes < 4096, "{x} {y}: {bytes} bytes");
    }
}

/// Each large product needs a coefficient and transform scratch. Reuse both
/// after warming, including when the next operation is fused.
#[test]
fn repeated_products_reuse_scratch() {
    let x = Decimal::from_decimal_limbs(false, &[123; 512], 0).unwrap();
    let y = Decimal::from_decimal_limbs(true, &[456; 512], 0).unwrap();
    let mut ctx = Context::UNLIMITED;
    let expected = ctx.fma(&x, &y, &Decimal::ONE);
    let mut scratch = numkit::Scratch::default();
    let mut out = Decimal::ZERO;
    ctx.mul_into_with_scratch(&mut out, &x, &y, &mut scratch);
    LARGEST.set(0);
    for _ in 0..8 {
        std::hint::black_box(ctx.mul_into_with_scratch(&mut out, &x, &y, &mut scratch));
        std::hint::black_box(ctx.fma_into_with_scratch(
            &mut out,
            &x,
            &y,
            &Decimal::ONE,
            &mut scratch,
        ));
    }
    assert_eq!(LARGEST.get(), 0);
    assert_eq!(out, expected);
    assert!(ctx.status().is_empty());
}

#[test]
fn decimal_boundary_sum_and_difference_reuse_separate_destinations() {
    let max = Decimal::from(u128::MAX);
    let promoted = "340282366920938463463374607431768211456"
        .parse::<Decimal>()
        .unwrap();
    for p in [39, 60, 71, 80] {
        let mut ctx = Context::new(p).unwrap();
        let mut sum = Decimal::ZERO;
        let mut difference = Decimal::ZERO;
        ctx.add_into(&mut sum, &max, &Decimal::ONE);
        LARGEST.set(0);
        for _ in 0..8 {
            ctx.sub_into(&mut difference, &sum, &Decimal::ONE);
            ctx.add_into(&mut sum, std::hint::black_box(&difference), &Decimal::ONE);
        }
        assert_eq!(LARGEST.get(), 0, "precision {p}");
        assert!(sum.total_cmp(&promoted).is_eq());
        assert!(difference.total_cmp(&max).is_eq());
        assert!(ctx.status().is_empty());
    }
}

#[test]
fn decimal_boundary_product_and_quotient_reuse_warmed_storage() {
    let mut ctx = Context::new(60).unwrap();
    let mut scratch = numkit::Scratch::new();
    let mut x = Decimal::from(u128::MAX);
    let two = Decimal::from(2);
    let mut product = Decimal::ZERO;

    // Warm both the promoted product and the division workspace.
    ctx.mul_into_with_scratch(&mut product, &x, &two, &mut scratch);
    ctx.div_into_with_scratch(&mut x, &product, &two, &mut scratch);
    LARGEST.set(0);
    for _ in 0..8 {
        ctx.mul_into_with_scratch(&mut product, &x, &two, &mut scratch);
        ctx.div_into_with_scratch(&mut x, &product, &two, &mut scratch);
        std::hint::black_box(&x);
    }
    assert_eq!(LARGEST.get(), 0);
    assert_eq!(product.mantissa(), None);
    assert_eq!(x.mantissa(), Some(u128::MAX));
    assert_eq!(x.exponent(), 0);
    assert!(ctx.status().is_empty());
}

#[test]
fn clenshaw_curtis_allocates_only_for_complete_grids() {
    use numkit::ClenshawCurtisStop::{Converged, EvaluationLimit};

    LARGEST.set(0);
    let report = Decimal::clenshaw_curtis(
        Decimal::ZERO,
        Decimal::ONE,
        Context::MAX_PRECISION - 24,
        &Decimal::ZERO,
        2,
        |_, _| Err(numkit::ConversionError::Invalid),
    )
    .unwrap();
    assert_eq!(LARGEST.get(), 0);
    assert_eq!(report.stop, EvaluationLimit);
    assert_eq!(report.evaluations, 0);

    let run = |budget| {
        LARGEST.set(0);
        let report = Decimal::clenshaw_curtis(
            Decimal::ZERO,
            Decimal::ONE,
            24,
            &Decimal::new(1, 12),
            budget,
            |_, _| Ok(Decimal::ONE),
        )
        .unwrap();
        let largest = LARGEST.get();
        assert_eq!(report.stop, Converged);
        assert_eq!(report.evaluations, 9);
        largest
    };
    assert_eq!(run(9), run(u32::MAX));
}

#[test]
fn gauss_kronrod_allocates_only_for_started_panels() {
    use numkit::KronrodStop::{Converged, EvaluationLimit};

    LARGEST.set(0);
    let report = Decimal::gauss_kronrod(
        Decimal::ZERO,
        Decimal::ONE,
        Context::MAX_PRECISION - 24,
        &Decimal::ONE,
        u32::MAX,
        14,
        |_, _| Err(numkit::ConversionError::Invalid),
    )
    .unwrap();
    assert_eq!(LARGEST.get(), 0);
    assert_eq!(report.stop, EvaluationLimit);
    assert_eq!(report.evaluations, 0);

    let run = |splits, budget| {
        LARGEST.set(0);
        let report = Decimal::gauss_kronrod(
            Decimal::ZERO,
            Decimal::ONE,
            24,
            &Decimal::new(1, 12),
            splits,
            budget,
            |_, _| Ok(Decimal::ONE),
        )
        .unwrap();
        let largest = LARGEST.get();
        assert_eq!(report.stop, Converged);
        assert_eq!(report.evaluations, 15);
        assert_eq!(report.splits, 0);
        largest
    };
    assert_eq!(run(0, 15), run(u32::MAX, u32::MAX));
}

/// The exact product exceeds u128, but the binary kernel can round it
/// without growing even an empty scratch buffer.
#[test]
fn inline_operands_round_without_allocating() {
    let x = "9".repeat(34).parse::<Decimal>().unwrap();
    for p in [34, 38] {
        let mut ctx = Context::new(p).unwrap();
        let mut out = Decimal::ZERO;
        let mut scratch = numkit::Scratch::new();
        LARGEST.set(0);
        ctx.mul_into_with_scratch(&mut out, &x, &x, &mut scratch);
        assert_eq!(LARGEST.get(), 0);
        assert!(out.total_cmp(&ctx.mul(&x, &x)).is_eq());
    }
}

/// The square used to determine exactness can need all eight limbs.
#[test]
fn fixed_sqrt_allocates_nothing() {
    use numkit::{Fixed256, InterchangeContext, Rounding, Scaled128, Scaled256};

    let mut c = InterchangeContext::new(Rounding::Ceiling);
    let fixed = Fixed256::<76>::from_i128(2);
    let wide = Scaled256::new(Fixed256::<0>::from_i128(2).raw(), 0);
    let tiny = Scaled128::new(1, i32::MAX);
    LARGEST.set(0);
    assert!(c.fixed_sqrt(fixed).is_ok());
    assert!(c.fixed_sqrt(wide).is_ok());
    assert!(c.fixed_sqrt(tiny).is_ok());
    assert_eq!(LARGEST.get(), 0);
}

/// Products and quotients reuse the same eight-limb comparison.
#[test]
fn fixed_products_allocate_nothing() {
    use numkit::{Fixed256, InterchangeContext, Scaled128, Scaled256};

    let mut c = InterchangeContext::default();
    let a = "4".parse::<Fixed256<76>>().unwrap();
    let b = "1.25".parse::<Fixed256<76>>().unwrap();
    let wide = Scaled256::from_i128(3, 0);
    let tiny = Scaled128::new(1, i32::MAX);
    let huge = Scaled128::new(1, i32::MIN);
    LARGEST.set(0);
    let product = c.fixed_mul(a, b).unwrap();
    assert_eq!(c.fixed_div(product, b).unwrap(), a);
    assert!(c.fixed_div(Scaled256::from_i128(1, 0), wide).is_ok());
    assert!(c.fixed_mul(tiny, tiny).is_ok());
    assert!(c.fixed_div(huge, tiny).is_err());
    assert_eq!(c.fixed_mul_div(tiny, tiny, tiny).unwrap(), tiny);
    let min = Scaled256::new([0, 0, 0, 1 << 63], 0);
    assert_eq!(c.fixed_mul_div(min, min, min).unwrap(), min);
    assert!(c.fixed_mul_div(wide, wide, min).is_ok());
    assert_eq!(
        c.fixed_rem(huge, Scaled128::new(7, i32::MAX)).unwrap(),
        Scaled128::new(6, i32::MAX)
    );
    assert_eq!(LARGEST.get(), 0);
}

/// Exercise wide coefficients, scale rejection and extreme shifts.
#[test]
fn fixed_rounding_allocates_nothing() {
    use numkit::{InterchangeContext, Scaled256};

    let mut c = InterchangeContext::default();
    let x = Scaled256::new([0, 0, 0, 1 << 63], 1);
    LARGEST.set(0);
    assert!(c.fixed_round_to_int(x).is_ok());
    assert!(c.fixed_quantize(x, i64::MIN).is_err());
    assert!(c.fixed_scaleb(x, i32::MIN).is_ok());
    assert_eq!(LARGEST.get(), 0);
}

/// Even an i32-wide scale gap only needs the guarded alignment window.
#[test]
fn fixed_sums_allocate_nothing() {
    use numkit::{Fixed256, InterchangeContext, Scaled256};

    let mut c = InterchangeContext::default();
    let x = Fixed256::<76>::MIN;
    let tiny = Scaled256::from_i128(1, i32::MAX);
    let huge = Scaled256::from_i128(1, i32::MIN);
    LARGEST.set(0);
    assert_eq!(c.fixed_sub(x, x).unwrap(), Fixed256::ZERO);
    assert_eq!(c.fixed_add(tiny, huge).unwrap(), huge);
    assert_eq!(c.fixed_sub(huge, tiny).unwrap(), huge);
    assert_eq!(LARGEST.get(), 0);
}

/// Exercise the full product, cancellation and the long-gap sticky path.
#[test]
fn fixed_fma_allocates_nothing() {
    use numkit::{InterchangeContext, Scaled256};

    let x = Scaled256::parse_quantum(&format!("1{}1", "0".repeat(75))).unwrap();
    let y = Scaled256::parse_quantum(&"9".repeat(76)).unwrap();
    let add = Scaled256::from_i128(-1, -152);
    let tiny = Scaled256::from_i128(-1, i32::MAX);
    let mut c = InterchangeContext::default();
    LARGEST.set(0);
    assert_eq!(c.fixed_fma(x, y, add).unwrap(), Scaled256::from_i128(-1, 0));
    assert!(c.fixed_fma(x, y, tiny).is_ok());
    assert_eq!(
        c.fixed_mul_sub_mul(x, y, y, x).unwrap(),
        Scaled256::from_i128(0, 0)
    );
    assert!(c.fixed_mul_add_mul(x, y, tiny, tiny).is_ok());
    assert_eq!(LARGEST.get(), 0);
}

/// Rounding leaves no heap storage in the result. The next product must
/// reuse the full coefficient buffer in scratch instead.
#[test]
fn rounded_products_reuse_scratch() {
    let x = Decimal::from_decimal_limbs(false, &[123; 512], 0).unwrap();
    let y = Decimal::from_decimal_limbs(true, &[456; 512], -2).unwrap();
    let mut control = Context::new(34).unwrap();
    let expected = control.mul(&x, &y);
    let mut ctx = Context::new(34).unwrap();
    let mut scratch = numkit::Scratch::default();
    let mut out = Decimal::ZERO;
    ctx.mul_into_with_scratch(&mut out, &x, &y, &mut scratch);
    LARGEST.set(0);
    for _ in 0..8 {
        std::hint::black_box(ctx.mul_into_with_scratch(&mut out, &x, &y, &mut scratch));
    }
    assert_eq!(LARGEST.get(), 0);
    assert!(out.total_cmp(&expected).is_eq());
    assert_eq!(ctx.status(), control.status());
}

/// Equal-length repeated limbs cancel to the ratio of the repeated words.
/// A short quotient should only need the leading digits and warmed scratch.
#[test]
fn rounded_quotients_reuse_scratch() {
    let x = Decimal::from_decimal_limbs(false, &[123; 512], 0).unwrap();
    let y = Decimal::from_decimal_limbs(true, &[456; 512], 0).unwrap();
    let mut ctx = Context::new(34).unwrap();
    let mut control = ctx;
    let expected = control.div(&Decimal::from(123), &Decimal::from(-456));
    let mut out = Decimal::ZERO;
    let mut scratch = numkit::Scratch::new();
    LARGEST.set(0);
    ctx.div_into_with_scratch(&mut out, &x, &y, &mut scratch);
    assert!(LARGEST.get() < 512 * size_of::<u64>());
    LARGEST.set(0);
    ctx.div_into_with_scratch(&mut out, &x, &y, &mut scratch);
    assert_eq!(LARGEST.get(), 0);
    assert!(out.total_cmp(&expected).is_eq());
    assert_eq!(ctx.status(), control.status());
}

/// A distant remainder only needs the residue of the power of ten.
#[test]
fn distant_remainder_bounds_storage() {
    let x = "17e9000000".parse::<Decimal>().unwrap();
    let modulus = numkit::BigUint::from(10u8).pow(88) + 37u8;
    let power = numkit::BigUint::from(10u8).modpow(&9_000_000u32.into(), &modulus);
    let expected = Decimal::from(power * 17u8 % &modulus);
    let y = Decimal::from(modulus);
    let mut ctx = Context::UNLIMITED;
    let mut scratch = numkit::Scratch::new();
    let mut out = Decimal::ZERO;
    LARGEST.set(0);
    ctx.rem_into_with_scratch(&mut out, &x, &y, &mut scratch);
    assert!(LARGEST.get() < 4096);
    assert_eq!(out, expected);
    assert!(ctx.status().is_empty());
    LARGEST.set(0);
    ctx.rem_into_with_scratch(&mut out, &x, &y, &mut scratch);
    assert_eq!(LARGEST.get(), 0);
    assert_eq!(out, expected);
}

#[cfg(has_allocator_api)]
#[clippy::msrv = "1.100.0"]
mod custom {
    use std::{
        alloc::{AllocError, Allocator, Layout, System},
        cell::Cell,
        ptr::NonNull,
    };

    use numkit::{
        BarycentricTable, Context, CubicSpline, Decimal, GaussLegendre, PchipTable, Rational,
        Scratch, reverse::Tape,
    };

    /// Borrow this allocator to check that a result survives the scratch buffers.
    #[derive(Default)]
    struct Count {
        calls: Cell<usize>,
        live: Cell<usize>,
        fail: Cell<bool>,
        refuse: Cell<bool>,
    }

    // SAFETY: System handles every block and layout. Counters are local to
    // this instance and do not affect block ownership or lifetime.
    unsafe impl Allocator for Count {
        fn allocate(&self, layout: Layout) -> Result<NonNull<[u8]>, AllocError> {
            assert!(!self.fail.get(), "simulated allocator panic");
            if self.refuse.get() {
                return Err(AllocError);
            }
            let block = System.allocate(layout)?;
            self.calls.set(self.calls.get() + 1);
            self.live.set(self.live.get() + 1);
            Ok(block)
        }
        unsafe fn deallocate(&self, ptr: NonNull<u8>, layout: Layout) {
            self.live.set(self.live.get() - 1);
            // SAFETY: The block was allocated by System with this layout.
            unsafe { System.deallocate(ptr, layout) };
        }
    }

    #[test]
    fn quadrature_handles_node_and_sample_allocation_failures() {
        let alloc = Count::default();
        alloc.refuse.set(true);
        let failure = numkit::GaussLegendreError::Arithmetic(numkit::ConversionError::Range);
        assert_eq!(
            GaussLegendre::new_in(u32::MAX, 16, &alloc).err(),
            Some(failure)
        );
        alloc.refuse.set(false);
        let rule = GaussLegendre::new_in(2, 16, &alloc).unwrap();
        alloc.refuse.set(true);
        assert_eq!(
            rule.integrate(&Decimal::ZERO, &Decimal::ONE, |_, _| Ok(Decimal::ONE)),
            Err(failure),
        );
        assert_eq!(alloc.live.get(), 1);
        alloc.refuse.set(false);
        assert_eq!(
            rule.integrate(&Decimal::ZERO, &Decimal::ONE, |_, _| Ok(Decimal::ONE)),
            Ok(Decimal::ONE),
        );
    }

    #[test]
    fn clone_from_preserves_value_if_growth_panics() {
        let arena = Count::default();
        let mut dst = Decimal::parse_in(&"7".repeat(80), &arena).unwrap();
        let src = Decimal::parse_in(&"9".repeat(1024), &arena).unwrap();
        let before = dst.clone();
        arena.fail.set(true);
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            dst.clone_from(&src);
        }));
        arena.fail.set(false);
        assert!(result.is_err());
        assert_eq!(dst.precision(), before.precision());
        assert_eq!(dst, before);
        dst.clone_from(&src);
        assert_eq!(dst, src);
    }

    #[test]
    fn decimal_ownership_follows_the_left_operand_or_destination() {
        let left = Count::default();
        let right = Count::default();
        {
            let mut x = Decimal::one_in(&left);
            assert_eq!(left.calls.get(), 0);
            let text = "9".repeat(100);
            assert!(Decimal::parse_in("9x", &right).is_err());
            assert_eq!(right.calls.get(), 0);
            let y = Decimal::parse_in(&text, &right).unwrap();
            assert_eq!(right.live.get(), 1);
            let expected = text.parse::<Decimal>().unwrap();
            assert_eq!(y, expected);
            assert_eq!(y.to_string(), text);
            x += &y;
            assert!(std::ptr::eq(*x.allocator(), &left));
            assert_eq!(x, &expected + Decimal::ONE);
            assert_eq!(left.live.get(), 1);
            let calls = left.calls.get();
            x.clone_from(&y);
            assert_eq!(left.calls.get(), calls);
            assert!(std::ptr::eq(*x.allocator(), &left));
            assert_eq!(&x + &y, &expected + &expected);
            assert_eq!(&x * &y, &expected * &expected);
            assert_eq!(&x / &Decimal::ONE, &expected / &Decimal::ONE);
            assert_eq!(&x % &y, Decimal::ZERO);
            assert_eq!(Decimal::ONE + &x, Decimal::ONE + &expected);
            let parts = x.decompose_in(&right).unwrap();
            assert!(std::ptr::eq(*parts.coefficient.allocator(), &right));
            assert_eq!(Decimal::compose_in(&parts, &left).unwrap(), x);
            let words = x.into_coefficient();
            let n = numkit::DecimalUint::new_in(2, &left);
            assert_eq!((&words * &n).div_rem(&n).unwrap().0, words);
            assert_eq!((&words * &words).sqrt_rem().0, words);
            let ptr = words.limbs().as_slice().as_ptr();
            let x = Decimal::from_coefficient(false, words, 0).unwrap();
            let v = x.into_coefficient().into_limbs_le();
            assert_eq!(v.as_ptr(), ptr);
            assert!(std::ptr::eq(*v.allocator(), &left));
        }
        assert_eq!((left.live.get(), right.live.get()), (0, 0));
    }

    #[test]
    fn mixed_assignments_reuse_the_left_coefficient() {
        let arena = Count::default();
        let n = numkit::BigUint::from(10u8).pow(99);
        let mut x = Decimal::from(&n * 3u8).clone_in(&arena);
        let y = Decimal::from(&n * 8u8);
        let modulus = Decimal::from(&n * 4u8);
        let expected = Decimal::from(&n * 2u8);
        let calls = arena.calls.get();
        super::LARGEST.set(0);
        x -= &y;
        x += &y;
        x *= &Decimal::from(2);
        x %= &modulus;
        assert_eq!(super::LARGEST.get(), 0);
        assert_eq!(arena.calls.get(), calls);
        assert_eq!(x, expected);
        assert!(std::ptr::eq(*x.allocator(), &arena));
        x /= &Decimal::from(3);
        assert_eq!(arena.live.get(), 0);
        assert_eq!(x, expected / Decimal::from(3));
    }

    #[test]
    fn mixed_operands_reuse_short_quotient_scratch() {
        let arena = Count::default();
        let mut work = Scratch::new_in(&arena);
        let x = Decimal::from_decimal_limbs(false, &[123; 512], 0).unwrap();
        let y = Decimal::from_decimal_limbs(false, &[456; 512], 0).unwrap();
        let mut ctx = Context::new(34).unwrap();
        let mut out = Decimal::ZERO;
        ctx.div_into_with_scratch(&mut out, &x, &y, &mut work);
        let custom = y.clone_in(&arena);
        let mut dst = Decimal::zero_in(&arena);
        let calls = arena.calls.get();
        super::LARGEST.set(0);
        ctx.div_into_with_scratch(&mut dst, &x, &custom, &mut work);
        assert_eq!(super::LARGEST.get(), 0);
        assert_eq!(arena.calls.get(), calls);
        assert!(out.total_cmp(&dst).is_eq());
    }

    #[test]
    fn decimal_result_and_scratch_have_independent_allocators() {
        let storage = Count::default();
        let mut out = Decimal::zero_in(&storage);
        let expected = {
            let inputs = Count::default();
            let temp = Count::default();
            let x = Decimal::from_decimal_limbs_in(false, &[123; 512], 0, &inputs).unwrap();
            let y = Decimal::from_decimal_limbs_in(true, &[456; 512], 0, &inputs).unwrap();
            let mut scratch = Scratch::new_in(&temp);
            let mut cx = Context::UNLIMITED;
            let expected = cx.fma(&x, &y, &Decimal::ONE);
            cx.mul_into_with_scratch(&mut out, &x, &y, &mut scratch);
            assert!(temp.live.get() > 0);
            assert_eq!(storage.live.get(), 1);
            let calls = (inputs.calls.get(), temp.calls.get(), storage.calls.get());
            super::LARGEST.set(0);
            cx.mul_into_with_scratch(&mut out, &x, &y, &mut scratch);
            cx.fma_into_with_scratch(&mut out, &x, &y, &Decimal::ONE, &mut scratch);
            assert_eq!(super::LARGEST.get(), 0);
            assert_eq!(
                calls,
                (inputs.calls.get(), temp.calls.get(), storage.calls.get())
            );
            expected
        };
        assert_eq!(out, expected);
        out -= &expected;
        assert_eq!(out, Decimal::ZERO);
        assert_eq!(storage.live.get(), 0);
    }

    #[test]
    fn wide_product_reuses_allocators_and_can_decline_scratch_growth() {
        let (inputs, storage, temp) = (Count::default(), Count::default(), Count::default());
        let mut a = [123_456_789_816_527_394; 216];
        let mut b = [712_581_926_351_087_241; 216];
        a[215] = 3;
        b[215] = 4;
        let x = Decimal::from_decimal_limbs_in(false, &a, 0, &inputs).unwrap();
        let y = Decimal::from_decimal_limbs_in(true, &b, -2, &inputs).unwrap();
        let mut out = Decimal::zero_in(&storage);
        let mut scratch = Scratch::new_in(&temp);
        let mut unlimited = Context::UNLIMITED;
        unlimited.mul_into_with_scratch(&mut out, &x, &y, &mut scratch);
        let mut context = Context::new(4086).unwrap();
        let mut reference = context;
        let expected = reference.round(&out);

        // The padded high kernel needs more scratch than this exact
        // product's workspace. An allocator that refuses the growth
        // must still allow the exact path to reuse the existing buffer.
        let calls = (inputs.calls.get(), temp.calls.get(), storage.calls.get());
        temp.refuse.set(true);
        super::LARGEST.set(0);
        context.mul_into_with_scratch(&mut out, &x, &y, &mut scratch);
        temp.refuse.set(false);
        assert_eq!(super::LARGEST.get(), 0);
        assert_eq!(
            calls,
            (inputs.calls.get(), temp.calls.get(), storage.calls.get())
        );
        assert!(out.total_cmp(&expected).is_eq());
        assert_eq!(context.clear_status(), reference.status());

        context.mul_into_with_scratch(&mut out, &x, &y, &mut scratch);
        assert!(temp.calls.get() > calls.1);
        assert!(out.total_cmp(&expected).is_eq());
        assert_eq!(context.clear_status(), reference.status());
        let square = unlimited.mul(&x, &x);
        reference.clear_status();
        let square = reference.round(&square);
        let calls = (inputs.calls.get(), temp.calls.get(), storage.calls.get());
        super::LARGEST.set(0);
        context.mul_into_with_scratch(&mut out, &x, &x, &mut scratch);
        assert_eq!(super::LARGEST.get(), 0);
        assert_eq!(
            calls,
            (inputs.calls.get(), temp.calls.get(), storage.calls.get())
        );
        assert!(out.total_cmp(&square).is_eq());
        assert_eq!(context.status(), reference.status());
    }

    #[test]
    fn rounded_arithmetic_uses_only_the_selected_allocators() {
        let (inputs, storage, temp) = (Count::default(), Count::default(), Count::default());
        let x = Decimal::from_decimal_limbs_in(false, &[123; 512], 0, &inputs).unwrap();
        let y = Decimal::from_decimal_limbs_in(true, &[456; 512], -2, &inputs).unwrap();
        let mut scratch = Scratch::new_in(&temp);
        let mut out = Decimal::zero_in(&storage);
        // A rounded inline result can release its coefficient without
        // throwing away the product storage needed by the next operation.
        let mut rounded = Context::new(34).unwrap();
        rounded.mul_into_with_scratch(&mut out, &x, &y, &mut scratch);
        let calls = (inputs.calls.get(), temp.calls.get(), storage.calls.get());
        // Changing to global operands and output must reuse the same scratch.
        let a = x.clone_in(std::alloc::Global);
        let b = y.clone_in(std::alloc::Global);
        let mut global = Decimal::ZERO;
        super::LARGEST.set(0);
        rounded.mul_into_with_scratch(&mut global, &a, &b, &mut scratch);
        rounded.mul_into_with_scratch(&mut out, &x, &y, &mut scratch);
        assert_eq!(super::LARGEST.get(), 0);
        assert_eq!(
            calls,
            (inputs.calls.get(), temp.calls.get(), storage.calls.get())
        );
        assert_eq!(out.precision(), 34);
        let mut control = Context::new(34).unwrap();
        let expected = control.mul(&a, &b);
        assert!(global.total_cmp(&expected).is_eq());
        assert!(out.total_cmp(&expected).is_eq());
        assert_eq!(rounded.status(), control.status());
        for p in [34, 90] {
            let mut cx = Context::new(p).unwrap();
            super::LARGEST.set(0);
            cx.mul_into(&mut out, &x, &y);
            cx.mul_into_with_scratch(&mut out, &x, &y, &mut scratch);
            cx.fma_into_with_scratch(&mut out, &x, &y, &x, &mut scratch);
            cx.div_into_with_scratch(&mut out, &x, &y, &mut scratch);
            cx.rem_into_with_scratch(&mut out, &x, &y, &mut scratch);
            cx.round_into(&mut out, &x);
            cx.add_into(&mut out, &x, &y);
            cx.sub_into(&mut out, &x, &y);
            cx.div_into(&mut out, &x, &y);
            cx.rem_into(&mut out, &x, &y);
            assert_eq!(super::LARGEST.get(), 0);
            assert!(temp.calls.get() > 0);
            assert!(storage.calls.get() > 0);
        }
        // The default context returns an inline result. No ordinary copies
        // of the 512-word operands are necessary.
        let mut cx = Context::DEFAULT;
        super::LARGEST.set(0);
        assert_eq!(cx.mul(&x, &y).precision(), 16);
        assert_eq!(cx.add(&x, &y).precision(), 16);
        assert_eq!(cx.div(&x, &y).precision(), 16);
        assert_eq!(cx.rem(&x, &y).precision(), 16);
        assert_eq!(super::LARGEST.get(), 0);
        let a = x.into_coefficient();
        let b = y.into_coefficient();
        let product = &a * &b;
        let (q, r) = product.div_rem(&b).unwrap();
        assert_eq!(super::LARGEST.get(), 0);
        assert_eq!(q, a);
        assert_eq!(r, numkit::DecimalUint::new(0));
    }

    #[test]
    fn rounded_prefix_uses_only_destination_storage() {
        let source = Count::default();
        let result = Count::default();
        let x = Decimal::from_decimal_limbs_in(false, &[987_654_321; 512], 0, &source).unwrap();
        let mut out = Decimal::zero_in(&result);
        let source_calls = source.calls.get();

        let mut narrow = Context::new(37).unwrap();
        super::LARGEST.set(0);
        narrow.round_into(&mut out, &x);
        assert_eq!(super::LARGEST.get(), 0);
        assert_eq!(result.calls.get(), 0);
        assert_eq!(narrow.round(&x), out);

        let mut wide = Context::new(90).unwrap();
        wide.round_into(&mut out, &x);
        let calls = result.calls.get();
        let address = out.coefficient_limbs().as_slice().as_ptr();
        assert_eq!(result.live.get(), 1);
        super::LARGEST.set(0);
        wide.round_into(&mut out, &x);
        assert_eq!(super::LARGEST.get(), 0);
        assert_eq!(result.calls.get(), calls);
        assert_eq!(out.coefficient_limbs().as_slice().as_ptr(), address);

        narrow.round_into(&mut out, &x);
        assert_eq!(source.calls.get(), source_calls);
        assert_eq!(result.calls.get(), calls);
        assert_eq!(result.live.get(), 0);
        assert!(std::ptr::eq(*out.allocator(), &result));
    }

    #[test]
    fn mixed_wide_operands_borrow_stack_words() {
        let storage = Count::default();
        let mut out = Decimal::zero_in(&storage);
        let mut cx = Context::new(100).unwrap();
        let x = numkit::Fixed256::<2>::from_raw([7, 0, 0, 1]);
        let y = "99999999999999999999999999999999999999999999999999999999999"
            .parse::<numkit::Bid256>()
            .unwrap();
        let expected = cx.add(&x, &y);
        super::LARGEST.set(0);
        cx.add_into(&mut out, &x, &y);
        assert_eq!(super::LARGEST.get(), 0);
        assert!(out.total_cmp(&expected).is_eq());
    }

    #[test]
    fn custom_interchange_uses_only_the_byte_and_coefficient_allocators() {
        let storage = Count::default();
        let bytes = Count::default();
        for text in [
            "0.00",
            "-1",
            "18446744073709551615",
            "18446744073709551616",
            "340282366920938463463374607431768211456",
            &"9".repeat(1300),
            "Infinity",
            "-NaN123",
        ] {
            let x = Decimal::parse_in(text, &storage).unwrap();
            let ordinary = x.decompose().unwrap();
            let expected = Decimal::compose(&ordinary).unwrap();
            super::LARGEST.set(0);
            let parts = x.decompose_in(&bytes).unwrap();
            let round_trip = Decimal::compose_in(&parts, &storage).unwrap();
            assert_eq!(super::LARGEST.get(), 0);
            assert!(parts == ordinary);
            assert!(round_trip.total_cmp(&expected).is_eq());
        }
    }

    #[test]
    fn custom_results_match_global_rounding_and_flags() {
        let a = Count::default();
        let mut out = Decimal::zero_in(&a);
        let n = "8".repeat(90);
        for text in ["-0.00", "Infinity", "-sNaN123", "NaN123", &n] {
            let x = Decimal::parse_in(text, &a).unwrap();
            let y = text.parse::<Decimal>().unwrap();
            assert!(x.total_cmp(&y).is_eq());
        }
        let x = Decimal::parse_in(&n, &a).unwrap();
        for text in ["-1e-12", "1e3", "-2.50", "-Infinity", "-0", "NaN9", &n] {
            let y = Decimal::parse_in(text, &a).unwrap();
            for p in [7, 65, 200] {
                let mut cx = Context::new(p).unwrap();
                let mut control = cx;
                macro_rules! compare {
                    ($dest:ident,$op:ident,$($arg:expr),+) => {{
                        let expected=control.$op($(&$arg.clone_in(std::alloc::Global)),+);
                        cx.$dest(&mut out,$($arg),+);
                        assert!(out.total_cmp(&expected).is_eq(),"{} {text} {p}: {out} vs {expected}",stringify!($op));
                        assert_eq!(cx.status(),control.status());
                        cx=Context::new(p).unwrap();
                        control=cx;
                    }};
                }
                compare!(add_into, add, &x, &y);
                compare!(sub_into, sub, &x, &y);
                compare!(mul_into, mul, &x, &y);
                compare!(fma_into, fma, &x, &y, &x);
                compare!(div_into, div, &x, &y);
                compare!(rem_into, rem, &x, &y);
                assert_eq!(cx.status(), control.status());
            }
        }
    }

    #[test]
    fn owned_numeric_containers_retain_allocator() {
        use numkit::{BigFixed, FloatExpansion, RationalPolynomial};
        let a = Count::default();
        {
            let x = FloatExpansion::from_components_in(&[1.0, 1e-50], &a).unwrap();
            let square = x.try_mul(&x).unwrap();
            assert!(std::ptr::eq(*square.allocator(), &a));
            assert_eq!(square.hi(), 1.0);
            let p = RationalPolynomial::new_in([Rational::ZERO, Rational::ONE, Rational::ONE], &a);
            let product = &p * &p;
            assert_eq!(&product / &p, p);
            assert_eq!(
                product.derivative().evaluate(&Rational::ONE),
                Rational::from_integer(4)
            );
            assert!(std::ptr::eq(*product.into_coefficients().allocator(), &a));
            let cents = BigFixed::<2>::parse_exact_in(&"1".repeat(100), &a).unwrap();
            let twice = cents.checked_add(&cents).unwrap();
            assert!(std::ptr::eq(*twice.allocator(), &a));
            assert_eq!(twice.raw(), cents.raw() * 2);
            assert_eq!(
                twice.checked_div_exact(&cents).unwrap(),
                BigFixed::<2>::from_i128(200)
            );
        }
        assert_eq!(a.live.get(), 0);
    }

    #[test]
    fn temporary_storage_uses_borrowed_allocator() {
        let x = Decimal::from_decimal_limbs(false, &[123; 512], 0).unwrap();
        let y = Decimal::from_decimal_limbs(false, &[456; 513], -2).unwrap();
        let mut product = Decimal::ZERO;
        let mut quotient = Decimal::ZERO;
        let mut rem = Decimal::ZERO;
        let mut ctx = Context::new(20_000).unwrap();
        let mut control = ctx;
        let result = {
            let alloc = Count::default();
            let mut scratch = Scratch::new_in(&alloc);
            assert!(std::ptr::eq(*scratch.allocator(), &alloc));
            assert_eq!(alloc.calls.get(), 0);
            ctx.mul_into_with_scratch(&mut product, &x, &y, &mut scratch);
            assert_eq!(product, control.mul(&x, &y));
            assert!(alloc.live.get() > 0);
            ctx.div_into_with_scratch(&mut quotient, &x, &y, &mut scratch);
            assert_eq!(
                quotient.total_cmp(&control.div(&x, &y)),
                std::cmp::Ordering::Equal
            );
            // The column divider writes directly into the destination.
            // Only the shared work buffer and cached transform roots remain.
            assert_eq!(alloc.live.get(), 2);
            let warmed = alloc.calls.get();
            ctx.mul_into_with_scratch(&mut product, &x, &y, &mut scratch);
            assert_eq!(alloc.calls.get(), warmed);
            assert_eq!(product, control.mul(&x, &y));
            ctx.rem_into_with_scratch(&mut rem, &y, &x, &mut scratch);
            assert_eq!(
                rem.total_cmp(&control.rem(&y, &x)),
                std::cmp::Ordering::Equal
            );
            let calls = alloc.calls.get();
            ctx.div_into_with_scratch(&mut quotient, &x, &y, &mut scratch);
            ctx.rem_into_with_scratch(&mut rem, &y, &x, &mut scratch);
            let z = ctx.fma_into_with_scratch(&mut product, &x, &y, &Decimal::ONE, &mut scratch);
            assert_eq!(alloc.calls.get(), calls);
            drop(scratch);
            assert_eq!(alloc.live.get(), 0);
            z
        };
        assert_eq!(result, &control.fma(&x, &y, &Decimal::ONE));
        assert_eq!(ctx.status(), control.status());
    }

    #[test]
    fn reusable_tables_and_tape_use_the_supplied_allocator() {
        let alloc = Count::default();
        let points = [(0, 0), (1, 1), (2, 4)]
            .map(|(x, y)| (Rational::from_integer(x), Rational::from_integer(y)));
        let r = Rational::ONE;
        {
            let table = BarycentricTable::new_in(&points, &alloc).unwrap();
            assert_eq!(table.at(&r).unwrap(), r);
            assert_eq!(alloc.live.get(), 2);
            let curve = PchipTable::new_in(&points, &alloc).unwrap();
            assert_eq!(curve.at(&r).unwrap(), r);
            assert_eq!(alloc.live.get(), 3);
            for spline in [
                CubicSpline::natural_in(&points, &alloc).unwrap(),
                CubicSpline::clamped_in(&points, &r, &r, &alloc).unwrap(),
                CubicSpline::akima_in(&points, &alloc).unwrap(),
            ] {
                assert_eq!(spline.at(&r).unwrap(), r);
                assert!(alloc.live.get() > 3);
            }
            let rule = GaussLegendre::new_in(2, 16, &alloc).unwrap();
            assert_eq!(alloc.live.get(), 4);
            let area = rule
                .integrate(&Decimal::ZERO, &Decimal::ONE, |_, _| Ok(Decimal::ONE))
                .unwrap();
            assert_eq!(area, Decimal::ONE);
            let mut tape = Tape::new_in(2, &alloc);
            let x = tape.input(r).unwrap();
            let square = tape.mul(&x, &x).unwrap();
            assert_eq!(alloc.live.get(), 5);
            let before = alloc.calls.get();
            assert_eq!(
                tape.gradient(&square, &[&x]).unwrap(),
                [Rational::from_integer(2)]
            );
            assert!(alloc.calls.get() > before);
            tape.reset();
            assert!(tape.value(&x).is_err());
        }
        assert_eq!(alloc.live.get(), 0);
    }

    #[test]
    fn root_counter_retains_the_coefficient_lists() {
        let alloc = Count::default();
        let p = numkit::RationalPolynomial::new([Rational::ONE, Rational::ZERO, -Rational::ONE]);
        let counter = p.real_root_counter_in(&alloc).unwrap();
        assert_eq!(counter.count(..).distinct, 2);
        assert_eq!(counter.count(..Rational::ZERO).distinct, 1);
        // Outer list, one chain and three coefficient vectors.
        assert_eq!(alloc.live.get(), 5);
        drop(counter);
        assert_eq!(alloc.live.get(), 0);
    }

    #[test]
    fn adaptive_bins_spill_and_clone_in_the_supplied_allocator() {
        use numkit::{Bid128, ExactDot, ExactSum, Rounding};
        let alloc = Count::default();
        let mut sum = ExactSum::<Bid128>::new_in(&alloc);
        let mut dot = ExactDot::<Bid128>::new_in(&alloc);
        let one = Bid128::ONE;
        let large = "1e2000".parse::<Bid128>().unwrap();
        sum.push(one).unwrap();
        dot.add_product(one, one).unwrap();
        assert_eq!(alloc.calls.get(), 0);
        sum.push(large).unwrap();
        dot.add_product(large, one).unwrap();
        assert_eq!(alloc.live.get(), 2);
        let mut part = sum.clone();
        part.push(-large).unwrap();
        assert_eq!(alloc.live.get(), 3);
        sum.merge(&part).unwrap();
        sum.push(-large).unwrap();
        dot.add_product(-large, one).unwrap();
        assert_eq!(sum.finish_round(Rounding::HalfEven).0, one + one);
        assert_eq!(dot.finish_round(Rounding::HalfEven).0, one);
        drop((part, sum, dot));
        assert_eq!(alloc.live.get(), 0);
    }
}

#[test]
fn dirichlet_beta_propagates_workspace_allocation_failures() {
    let storage = Status::INSUFFICIENT_STORAGE;
    for (mut cx, argument, limit, minimum) in [
        // Initial table and high-precision limb preflight.
        (Context::new(10).unwrap(), Decimal::ONE, 0, 1),
        (Context::new(2048).unwrap(), Decimal::ONE, 65536, 1 << 20),
        // Minimum Euler coefficient storage and the Euler row table.
        (Context::UNLIMITED, Decimal::from(-128), 0, 252),
        (Context::UNLIMITED, Decimal::from(-4), 1, 2),
    ] {
        cx.traps = storage;
        cx.raise(Status::DIVISION_BY_ZERO);
        LARGEST.set(0);
        LIMIT.set(limit);
        let value = cx.dirichlet_beta(&argument);
        LIMIT.set(usize::MAX);
        assert!(LARGEST.get() >= minimum);
        assert!(value.is_nan());
        assert_eq!(cx.status(), storage | Status::DIVISION_BY_ZERO);
        assert_eq!(cx.check(), Err(storage));
    }
}

#[test]
fn certified_exp_reports_refused_split_workspace() {
    let mut cx = Context::new(10_000).unwrap();
    cx.traps = Status::INSUFFICIENT_STORAGE;
    cx.raise(Status::CLAMPED);
    REFUSE_NEXT.set(true);
    let result = cx.exp_certified(&Decimal::new(7, 1));
    assert!(!REFUSE_NEXT.replace(false));
    assert!(result.is_nan());
    assert_eq!(cx.check(), Err(Status::INSUFFICIENT_STORAGE));
    assert_eq!(cx.status(), Status::INSUFFICIENT_STORAGE | Status::CLAMPED);
}
