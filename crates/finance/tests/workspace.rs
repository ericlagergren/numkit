//! Refused-allocation checks for annuity, cash-flow, dated-flow and bond workspace probes.
#![allow(unsafe_code, reason = "a global allocator needs it")]
#![allow(clippy::unwrap_used, reason = "literals in this file are valid")]

use std::{
    alloc::{GlobalAlloc, Layout, System},
    cell::Cell,
};

use numkit::{Context, ConversionError, Decimal, Status};
use numkit_finance::{CivilDate, ContextFinance, DayCount, DecimalFinance, FixedCouponBond};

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
fn annuity_reports_refused_bound_workspace() {
    let rate = "1e500000000000000000".parse::<Decimal>().unwrap();
    let amount = "1e-1000000000000000010".parse::<Decimal>().unwrap();
    let mut cx = Context::new(60).unwrap();
    REFUSE_NEXT.set(true);
    let result = cx.future_value(&rate, 5, &amount);
    assert!(!REFUSE_NEXT.replace(false));
    assert!(result.is_nan(), "{result:?}");
    assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
}

#[test]
fn irr_reports_refused_exact_workspace() {
    let flows = [-1, 1].map(Decimal::from);
    let upper = Decimal::new(1, -(1 << 21));
    // Refuse the exact growth-factor alignment probe independently of
    // the host allocator's virtual memory policy.
    REFUSE_NEXT.set(true);
    let result = Decimal::irr(&flows, Decimal::ZERO, upper, 1);
    assert!(!REFUSE_NEXT.replace(false));
    assert_eq!(result, Err(ConversionError::Range));
}

#[test]
fn dated_flows_report_refused_exact_workspace() -> Result<(), ConversionError> {
    const LIMIT_BYTES: usize = 4096;
    let flows = [
        (CivilDate::new(2024, 1, 1)?, -Decimal::ONE),
        (CivilDate::new(2024, 3, 1)?, Decimal::ONE),
    ];
    let basis = DayCount::Actual365Fixed;
    let rate = Decimal::new(1, -(1 << 21));
    let mut cx = Context::new(3).unwrap();
    cx.traps = Status::INSUFFICIENT_STORAGE;

    // Allow the schedule to allocate while refusing the exact alignment probe.
    LARGEST.set(0);
    LIMIT.set(LIMIT_BYTES);
    let value = cx.checked(|c| c.xnpv(&rate, &flows, basis));
    let xnpv_bytes = LARGEST.replace(0);
    let root = Decimal::xirr(&flows, basis, Decimal::ZERO, rate, 1);
    let xirr_bytes = LARGEST.get();
    LIMIT.set(usize::MAX);

    assert!(xnpv_bytes > LIMIT_BYTES && xirr_bytes > LIMIT_BYTES);
    assert_eq!(value, Err(Status::INSUFFICIENT_STORAGE));
    assert_eq!(root, Err(ConversionError::Range));
    Ok(())
}

#[test]
fn bond_measures_report_refused_exact_workspace() -> Result<(), ConversionError> {
    let bond = FixedCouponBond::new(Decimal::from(100), Decimal::ONE, 2)?;
    let rate = Decimal::new(1, 1 << 21);
    let mut cx = Context::UNLIMITED;
    cx.raise(Status::DIVISION_BY_ZERO);
    // Refuse the exact alignment probe without depending on whether the
    // system allocator accepts an impractically large virtual reservation.
    REFUSE_NEXT.set(true);
    let result = bond.measures(&rate, &mut cx);
    assert!(!REFUSE_NEXT.replace(false));
    assert_eq!(result, Err(ConversionError::Range));
    assert_eq!(
        cx.status(),
        Status::DIVISION_BY_ZERO | Status::INSUFFICIENT_STORAGE
    );
    Ok(())
}
