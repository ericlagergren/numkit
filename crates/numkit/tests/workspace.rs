//! The size of the workspace of a second, wider evaluation. The largest
//! allocation shows it, independent of the speed of the machine.
#![allow(unsafe_code, reason = "a global allocator needs it")]
#![allow(clippy::unwrap_used, reason = "literals in this file are valid")]

use std::{
    alloc::{GlobalAlloc, Layout, System},
    cell::Cell,
};

use numkit::{Context, Decimal};

thread_local! {
    /// Bytes in the largest allocation of this thread.
    static LARGEST: Cell<usize> = const { Cell::new(0) };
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
        // SAFETY: The caller upholds the contract of this method.
        unsafe { System.alloc(layout) }
    }

    unsafe fn dealloc(&self, p: *mut u8, layout: Layout) {
        // SAFETY: The caller upholds the contract of this method.
        unsafe { System.dealloc(p, layout) }
    }

    unsafe fn realloc(&self, p: *mut u8, layout: Layout, size: usize) -> *mut u8 {
        record(size);
        // SAFETY: The caller upholds the contract of this method.
        unsafe { System.realloc(p, layout, size) }
    }
}

/// The logarithm splits off the power of ten, so the leading zeros of its
/// operand need no digits. They used to ask for 100,000, or 41 KB, and the
/// calls took seconds.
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
        assert!(z.is_finite() && bytes > 0, "{x} {y}");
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
    let mut work = numkit::Workspace::default();
    let mut out = Decimal::ZERO;
    let mut cx = ctx.with_workspace(&mut work);
    cx.mul_into(&mut out, &x, &y);
    LARGEST.set(0);
    for _ in 0..8 {
        std::hint::black_box(cx.mul_into(&mut out, &x, &y));
        std::hint::black_box(cx.fma_into(&mut out, &x, &y, &Decimal::ONE));
    }
    assert_eq!(LARGEST.get(), 0);
    assert_eq!(out, expected);
    assert!(ctx.status().is_empty());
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
        Workspace, reverse::Tape,
    };

    /// Borrow this allocator to check that a result survives its workspace.
    #[derive(Default)]
    struct Count {
        calls: Cell<usize>,
        live: Cell<usize>,
    }

    // SAFETY: System handles every block and layout. Counters are local to
    // this instance and do not affect block ownership or lifetime.
    unsafe impl Allocator for Count {
        fn allocate(&self, layout: Layout) -> Result<NonNull<[u8]>, AllocError> {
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
            let mut work = Workspace::new_in(&alloc);
            assert!(std::ptr::eq(*work.allocator(), &alloc));
            let mut cx = ctx.with_workspace(&mut work);
            assert_eq!(alloc.calls.get(), 0);
            cx.mul_into(&mut product, &x, &y);
            assert_eq!(product, control.mul(&x, &y));
            assert!(alloc.live.get() > 0);
            cx.div_into(&mut quotient, &x, &y);
            assert_eq!(
                quotient.total_cmp(&control.div(&x, &y)),
                std::cmp::Ordering::Equal
            );
            assert_eq!(alloc.live.get(), 2);
            cx.rem_into(&mut rem, &y, &x);
            assert_eq!(
                rem.total_cmp(&control.rem(&y, &x)),
                std::cmp::Ordering::Equal
            );
            let calls = alloc.calls.get();
            cx.div_into(&mut quotient, &x, &y);
            cx.rem_into(&mut rem, &y, &x);
            let z = cx.fma_into(&mut product, &x, &y, &Decimal::ONE);
            assert_eq!(alloc.calls.get(), calls);
            drop(work);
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

    #[test]
    fn sparse_bins_preserve_order_limits_and_cancellation() {
        use numkit::{DecimalDot, DecimalSum};
        let alloc = Count::default();
        let mut sum = DecimalSum::with_limits_in(20_000, 3, &alloc).unwrap();
        let mut dot = DecimalDot::new_in(&alloc);
        let mut ctx = Context::new(12).unwrap();
        for x in [Decimal::ONE, Decimal::new(1, -5000), Decimal::new(1, 5000)] {
            sum.push(&x).unwrap();
            dot.add_product(&x, &Decimal::ONE).unwrap();
        }
        assert_eq!(alloc.live.get(), 2);
        assert!(sum.push(&Decimal::new(1, 8000)).is_err());
        assert_eq!(sum.occupied_bins(), 3);
        let mut part = DecimalSum::new_in(&alloc);
        for x in [Decimal::new(-1, 5000), Decimal::new(-1, -5000)] {
            part.push(&x).unwrap();
            dot.add_product(&x, &Decimal::ONE).unwrap();
        }
        sum.merge(&part).unwrap();
        assert_eq!(sum.finish_round(&mut ctx), Decimal::ONE);
        assert_eq!(dot.finish_round(&mut ctx), Decimal::ONE);
        drop((sum, dot, part));
        assert_eq!(alloc.live.get(), 0);
    }
}
