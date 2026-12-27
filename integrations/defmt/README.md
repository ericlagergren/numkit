# numkit-defmt

Log numkit decimals and arithmetic conditions from a `no_std` application
without an allocator. Add a path dependency on `integrations/defmt` and
use the application's existing defmt 1 logger. This standalone crate
keeps numkit's own dependencies and feature set unchanged.

```rust
use numkit::{Bid64, Rounding};
use numkit_defmt::{Flags, Raw, Value};

let x = "-12.30".parse::<Bid64>()?;
let (y, flags) = x.div_round(Bid64::ONE, Rounding::HalfEven);
defmt::info!("x={} y={} BID64={:x} conditions={}", Value(x), Value(y), Raw(y), Flags::from(flags));
# Ok::<(), numkit::ParseError>(())
```

- `Value(x)` logs a signed integer coefficient followed by `e` and its
  decimal exponent. For example, `-12.30` appears as `-1230e-2` and
  `-0.00` as `-0e-2` when the format preserves signed zero. Infinities,
  quiet NaNs and signaling NaNs retain sign and class.
- `Raw(x)` logs the native BID or DPD word as hexadecimal bytes, most
  significant first, including redundant encodings and NaN diagnostics.
  Include the format in the log label to distinguish BID and DPD.
- `Flags::from(status)` maps the 14 named numkit conditions to a defmt
  bitflags value. The host decoder renders the flag names.

`Value` supports BID and DPD at all five widths, Fixed32 through Fixed256,
Numeric, Compact64, Scaled96 through Scaled256, DotNetDecimal, UFixed64
and UFixed128. Arbitrary-precision types are outside this adapter.

For signed formats, the target sends up to nine binary `u32` groups
of at most nine decimal digits each and an `i64` exponent. The decoder
pads every group after the first to nine digits. The unsigned fixed
formats send their native coefficient and an `i32` exponent. No operation
expands a run of implied zeros. Use `Raw` to skip decimal digit extraction.

## Verification

Run the following in this directory. Host-only tests enable defmt's
`unstable-test` mock to inspect the encoded fields. The bare-metal build
uses the normal defmt encoder. Firmware supplies its own transport and
linker configuration.

```text
cargo +1.94.0 test --locked
rustup target add thumbv7em-none-eabihf --toolchain 1.94.0
cargo +1.94.0 build --locked --release --lib --target thumbv7em-none-eabihf
```
