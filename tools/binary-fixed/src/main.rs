//! Cross-library checks and operation timings for binary fixed point.

#[cfg(test)]
mod verify;

/// Repeatable input stream. Use one draw per 64-bit word.
fn next(state: &mut u64) -> u64 {
    *state ^= *state << 13;
    *state ^= *state >> 7;
    *state ^= *state << 17;
    *state
}

#[path = "../../noalloc/src/counter.rs"]
mod counter;
mod timing;

fn main() {
    let process = std::env::args().nth(1).map_or(1, |n| n.parse().unwrap());
    timing::compare(process);
}
