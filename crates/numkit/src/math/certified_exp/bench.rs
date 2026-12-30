//! Opt-in, single-process release measurement. See docs/math/certified-exp.md.
#![allow(unsafe_code, reason = "forward allocation requests to System")]
use std::{
    alloc::{GlobalAlloc, Layout, System},
    sync::atomic::{AtomicUsize, Ordering::Relaxed},
    time::{Duration, Instant},
};

use super::{Context, Decimal, Status};

/// Requested live bytes, including the harness baseline.
static LIVE: AtomicUsize = AtomicUsize::new(0);
/// Highest live count since the start of the call.
static PEAK: AtomicUsize = AtomicUsize::new(0);

/// Count successful requests without allocating inside the instrumentation.
struct Meter;
#[global_allocator]
static METER: Meter = Meter;

// SAFETY: unchanged layouts and pointers are forwarded to System.
unsafe impl GlobalAlloc for Meter {
    unsafe fn alloc(&self, l: Layout) -> *mut u8 {
        // SAFETY: caller supplied a valid allocation layout.
        let p = unsafe { System.alloc(l) };
        if !p.is_null() {
            PEAK.fetch_max(LIVE.fetch_add(l.size(), Relaxed) + l.size(), Relaxed);
        }
        p
    }
    unsafe fn dealloc(&self, p: *mut u8, l: Layout) {
        LIVE.fetch_sub(l.size(), Relaxed);
        // SAFETY: caller supplied the original allocation and layout.
        unsafe { System.dealloc(p, l) }
    }
    unsafe fn realloc(&self, p: *mut u8, l: Layout, n: usize) -> *mut u8 {
        // SAFETY: caller supplied a valid resize request.
        let q = unsafe { System.realloc(p, l, n) };
        if !q.is_null() {
            LIVE.fetch_sub(l.size(), Relaxed);
            PEAK.fetch_max(LIVE.fetch_add(n, Relaxed) + n, Relaxed);
        }
        q
    }
}

#[test]
#[ignore = "run in isolation with NUMKIT_EXP arguments"]
fn measure_exp() -> Result<(), Box<dyn std::error::Error>> {
    let args = std::env::var("NUMKIT_EXP")?;
    let mut fields = args.split_whitespace();
    let method = fields.next().ok_or("method")?;
    let p: usize = fields.next().ok_or("precision")?.parse()?;
    assert!(matches!(method, "control" | "burst" | "adaptive"));
    let input = fields.next().ok_or("argument")?;
    let x: Decimal = input.parse()?;
    let mut cx = Context::new(p)?;
    let (mut red, mut sum, mut rec) = (Duration::ZERO, Duration::ZERO, Duration::ZERO);
    let (mut tries, mut last) = (0, 0);
    let base = LIVE.load(Relaxed);
    PEAK.store(base, Relaxed);
    let start = Instant::now();
    let result = cx.exp_certified_using(&x, Context::MAX_PRECISION, |x, w, negative| {
        tries += 1;
        last = w;
        let t = Instant::now();
        let (pair, k, width) = match method {
            "burst" => {
                let (a, k) = super::burst::reduce(x, w)?;
                red += t.elapsed();
                let t = Instant::now();
                let pair = super::burst::series(a, w)?;
                sum += t.elapsed();
                (pair, k, w)
            }
            "control" | "adaptive" => {
                let k = super::halvings(x, w);
                let width = if method == "adaptive" {
                    w.checked_add(k.div_ceil(3))?
                } else {
                    w
                };
                let a = super::reduce(x, width, k);
                red += t.elapsed();
                let t = Instant::now();
                let pair = super::series(a, width)?;
                sum += t.elapsed();
                (pair, k, width)
            }
            _ => return None,
        };
        let t = Instant::now();
        let out =
            super::reconstruct_with(pair, width, k, negative, |i| width - (width - w).min(i / 3));
        rec += t.elapsed();
        out
    });
    let elapsed = start.elapsed();
    let bytes = PEAK.load(Relaxed) - base;
    assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    assert_eq!(result.precision(), p);
    let rest = elapsed - red - sum - rec;
    println!(
        "EXP,{method},{p},{input},{tries},{last},{bytes},{},{},{},{},{}",
        red.as_nanos(),
        sum.as_nanos(),
        rec.as_nanos(),
        rest.as_nanos(),
        elapsed.as_nanos()
    );
    if let Ok(path) = std::env::var("NUMKIT_EXP_OUT") {
        std::fs::write(path, result.to_string())?;
    }
    Ok(())
}
