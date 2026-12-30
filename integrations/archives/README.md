# numkit-archives

Use `Num<T>` for a checked field in a binary record. This separate crate
enables numkit's `alloc` and `serde` features. Archive libraries are
optional and stay outside the core dependency graph.

## Borsh

Enable the `borsh` feature. A field uses the Borsh `Vec<u8>` layout, a
four-byte little-endian length followed by exactly that many payload bytes.
The length excludes itself. For example, −2/3 is `03 00 00 00 81 02 03`.
You can put `Num<T>` directly into a record using Borsh derives.

```rust
# #[cfg(feature = "borsh")]
# {
use numkit::{Rational32, Rational64};
use numkit_archives::Num;

let field = Num(Rational32::new(-2, 3)?);
let bytes = borsh::to_vec(&field)?;
let restored: Num<Rational64> = borsh::from_slice(&bytes)?;
assert_eq!(restored.0, Rational64::new(-2, 3)?);
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

## rkyv

Enable the `rkyv` feature to derive archived records containing `Num<T>`.
The archived form is an `ArchivedVec<u8>` holding only the payload. The
pinned rkyv 0.8 format uses aligned fields, little-endian offsets and
32-bit pointers. Keep these options and the record schema when reading
persisted data.

Checked `access` validates pointers and lengths and exposes borrowed
**bytes**. It cannot establish that those bytes represent a valid number.
Use `deserialize` on a selected field or `from_bytes` on the entire record
to validate numeric invariants and recover typed values. Keep input
buffers aligned and bound the overall archive size before loading it.

```rust
# #[cfg(feature = "rkyv")]
# {
use numkit::Fixed64;
use numkit_archives::Num;
use rkyv::{Archived, access, deserialize, rancor::Error, to_bytes};

type Price = Num<Fixed64<2>>;
let price = Num(Fixed64::<2>::from_raw(12345));
let bytes = to_bytes::<Error>(&price)?;
let field = access::<Archived<Price>, Error>(&bytes)?;
assert_eq!(field.as_slice(), &[1, 0xfe, 0x30, 0x39]);
assert_eq!(deserialize::<Price, Error>(field)?, price);
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

## Payload contract

`Num::to_bytes` and `Num::from_bytes` operate on just the payload.
The schema supplies the numeric type. Keep the same family, width,
encoding and scale on both sides unless intentionally converting
compatible representations. No field contains a Rust memory image.

The payload is the [binary Serde representation](../../SUPPORT.md#serde-representation)
of a numkit scalar. All five rational widths share a reduced numerator and
denominator encoding. IEEE BID and DPD words use raw big-endian bits,
including noncanonical declets, signed zero and NaN payloads. Fixed,
runtime-scaled and arbitrary decimals retain their exponents.
`Compact64` and `DotNetDecimal` use their documented bit layouts.

Readers apply numkit's checks and require the result to re-encode to
the original bytes. This rejects even exact rescaling to a different
fixed scale. A well-formed payload can still describe another valid
number, so use an integrity check in the outer protocol if required.

`Number::MAX_BYTES` bounds fixed-width fields (`Some(n)` up to 65 bytes),
while arbitrary-precision `Decimal` and `Rational` have no fixed byte cap
(`None`). Borsh checks bounded lengths before reading and reads payloads
incrementally without trusting the declared length to pre-allocate. Bound
the whole message and collection counts separately. Large integer
conversion and fraction reduction can require additional time and scratch
memory.

The [compatibility tests](tests/serde_compat.rs) read the scalar fields of
the [historical Serde corpus](../../crates/numkit/tests/serde_compat.tsv).
They remove Postcard framing, wrap the payload in each enabled archive
format and compare the decoded number's Postcard bytes to the original
field. This preserves redundant DPD declets even when text would normalize
them. Complex numbers are tested as two scalar fields.

```sh
cargo test --locked
cargo test --locked --features borsh
cargo test --locked --features rkyv
cargo test --locked --all-features
```
