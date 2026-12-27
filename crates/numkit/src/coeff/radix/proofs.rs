//! Verify the production steps and check changes to their specification.

use super::{BASE, add, baseline, contract, sub};

const _: () = assert!(BASE == contract::RADIX);

#[kani::proof]
fn radix_add() {
    let (x, y, c) = kani::any();
    kani::assume(contract::domain(x, y, c));
    let out = add(x, y, c);
    assert!(contract::sum(x, y, c, out), "radix add identity");
    kani::cover!(!c && !out.1, "radix add 00");
    kani::cover!(!c && out.1, "radix add 01");
    kani::cover!(c && !out.1, "radix add 10");
    kani::cover!(c && out.1, "radix add 11");
    kani::cover!(
        x == BASE - 2 && y == 1 && c && out == (0, true),
        "radix add boundary"
    );
}

#[kani::proof]
fn radix_sub() {
    let (x, y, c) = kani::any();
    kani::assume(contract::domain(x, y, c));
    let out = sub(x, y, c);
    assert!(contract::difference(x, y, c, out), "radix sub identity");
    kani::cover!(!c && !out.1, "radix sub 00");
    kani::cover!(!c && out.1, "radix sub 01");
    kani::cover!(c && !out.1, "radix sub 10");
    kani::cover!(c && out.1, "radix sub 11");
    kani::cover!(
        x == 1 && y == 1 && c && out == (BASE - 1, true),
        "radix sub boundary"
    );
}

/// The new domain must still include every previously supported input.
#[kani::proof]
fn radix_domain() {
    let (x, y, c) = kani::any();
    kani::assume(baseline::domain(x, y, c));
    assert!(contract::domain(x, y, c), "radix domain preserved");
}

/// Quantify over all proposed answers, including those Rust never returns.
#[kani::proof]
fn radix_sum_contract() {
    let (x, y, c, out) = kani::any();
    kani::assume(baseline::domain(x, y, c));
    kani::assume(contract::sum(x, y, c, out));
    assert!(baseline::sum(x, y, c, out), "radix sum preserved");
}

#[kani::proof]
fn radix_difference_contract() {
    let (x, y, c, out) = kani::any();
    kani::assume(baseline::domain(x, y, c));
    kani::assume(contract::difference(x, y, c, out));
    assert!(
        baseline::difference(x, y, c, out),
        "radix difference preserved"
    );
}
