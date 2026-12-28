# Reuse rational sums and dot products

The [host example](../tools/noalloc/examples/rational_reuse.rs)
compares repeated groups of 33 rows using `RationalSum` and
`RationalDot`. Run it from the repository root with the counting
allocator enabled. The same source runs against an earlier checkout
with these public accumulator APIs and the `counter` module. Copy the
example and its `[[example]]` entry in `tools/noalloc/Cargo.toml`
to that checkout when comparing.

```sh
cargo run --release --locked --manifest-path tools/noalloc/Cargo.toml --features count --example rational_reuse
```

## What is reused

`clear()` keeps the previous destination. A borrowed first value can
copy into matching storage. An additive zero leaves the storage
available, even if every term in the group is zero. A weight of +1
allows the dot product to borrow the other factor. Other products and
subsequent additions may still allocate. Dropping the accumulator
releases its retained storage.

The optional component cap still applies to the reduced stored value.
A single `add_product` checks the result of that update. A capped
`add_products` computes a full exact subtotal before adding it to
the destination and checking the result. Opposite products can cancel
before this check. The cap does not bound temporary storage.

## Workloads

For each width b in 48, 320, 1,000, 2,000 and 4,096 bits, the positive
inputs are (d + 2j + 1) / d with d = 2^(b − 1) and j the row number
modulo 16, starting at zero. An integer sum over the common denominator
gives an independent exact reference. Every profile compares new
destinations with those reused across groups.

| Profile | Operations |
| --- | --- |
| dense | Sum all fractions. Dot products use weight 3 throughout. |
| unit | Dot products use +1 throughout. The corresponding sum is the dense sum. |
| sparse | Include rows 7, 15, 23 and 31. All other summands are zero. For dot products, selected rows have unit weight and others alternate which factor is zero. |
| select | Keep only row 16 with unit weight. |
| cancel | Merge 16 terms with their 16 negatives and a zero. Dot products use unit weights on nonzeros. |

Each capped dot product processes one complete group at a time with an
8,192-bit cap, including the cancellation profile. Uncapped sums and
dots use two states and one merge for `cancel`. The second state is
always fresh. The other profiles use a single state.

## Measurement

One CSV row represents a whole group. Each operation clears its
destination, performs checked updates and reads the exact result.
The fresh variant also constructs and drops the destination on every
call. The retained variant starts one destination outside the loop.
Two warmup groups verify the result. The first gives the retained
live bytes above the input baseline. The second counts calls to
allocate, zero-allocate or reallocate and the peak live requested
bytes above that same baseline, including retained storage. All
groups require the original live byte count after dropping the state.

The allocator counter stays active during timing. Input setup, exact
checks and CSV output are outside the timer. Each of nine samples
covers 128 groups for `select` or 48-bit inputs, 16 for the remaining
`sparse` or 320-bit cases and eight otherwise. The CSV gives the third,
fifth and seventh ordered times in nanoseconds per group. This yields
140 cases in each process.

## Sample comparison

The baseline was 629b144a. Both libraries used the locked release
build of numkit with `alloc` on Rust 1.100.1, LLVM 23.1.5. The same
driver linked against each library with `rustc -O -Ctarget-cpu=x86-64`.
The two processes ran in alternating order on logical CPU 4 of a
shared Linux AMD EPYC 9V74 guest. Each case uses the median ratio
of baseline to changed group time over 18 pairs of process medians.
The ranges below span fresh and retained states and all relevant
operations. Larger ratios mean faster groups. MAD is the median
absolute deviation of ratios for a single case.

| Profile | 48-bit ratios | 320–4,096-bit ratios | Largest case MAD |
| --- | ---: | ---: | ---: |
| dense | 0.944–1.544 | 0.975–1.076 | 0.176 |
| unit | 1.160–1.874 | 1.103–1.235 | 0.144 |
| sparse | 3.086–10.834 | 1.482–4.709 | 0.432 |
| select | 3.577–22.371 | 11.372–348.088 | 14.954 |
| cancel | 1.022–1.823 | 0.997–1.276 | 0.185 |

**Dense tradeoff.** The 48-bit uncapped dense dot product slowed
from 947 to 991 ns per fresh group and from 947 to 987 ns for a reused
destination. The median ratios were 0.945 and 0.944, with MAD 0.025
and 0.176 respectively. The corresponding capped cases improved to
ratios 1.517 and 1.544. Dense 48-bit sums were close to parity.
The largest gains occurred with a single selected term, where the
result can be copied into retained storage. Those ratios depend
strongly on the distribution of zeros, units and promoted values.

For 1,000-bit inputs using a retained destination, the allocator
reported these counts and peak requested bytes on the second group.

| Profile | Operation | Calls before → after | Peak bytes before → after |
| --- | --- | ---: | ---: |
| sparse | sum | 183 → 67 | 1,808 → 1,808 |
| sparse | dot | 290 → 67 | 2,064 → 1,808 |
| sparse | capped dot | 290 → 68 | 2,320 → 2,064 |
| select | sum | 86 → 0 | 1,024 → 256 |
| select | dot | 187 → 0 | 1,152 → 256 |
| select | capped dot | 187 → 1 | 1,408 → 512 |

Each destination in that table held 256 bytes after the first group.
Across all cases the largest retained payload was 1,536 bytes and
the maximum observed peak was 8,736 bytes in both builds. The 320-bit
sparse sums used 464 peak bytes instead of 456, and the 4,096-bit
sparse sums used 5,656 instead of 5,648. The 8-byte increase applied
to fresh and retained sums at those two widths. No case required
additional allocation calls.

The linked driver changed from 527,809 to 526,593 bytes of `.text`
and from 38,940 to 38,972 bytes of `.rodata`. It adds no lookup
table. Individual x86-64 prologues reserved 184 bytes for the sum
driver and 168 for the dot driver in both builds. The frame for
`add_products` fell from 456 to 328 bytes. The sum's `combine`
frame grew from 200 to 216 bytes. These estimates exclude nested
calls and depend on compiler code generation.
