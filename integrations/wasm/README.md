# numkit-wasm

Use IEEE decimal128 arithmetic in JavaScript through a
`wasm-bindgen` crate. numkit uses its core-only BID128 implementation.
The binding uses Wasm memory for text and returns ordinary JavaScript
strings, arrays and objects. No handles need to be freed.

```js
const { exact128, add128, quantize128 } = require("../../target/node/numkit_wasm.js");

exact128("9007199254740993.00");          // "9007199254740993.00"
add128("1.20", "2", "halfEven");          // { value: "3.20", flags: [] }
quantize128("2.345", 2, "halfEven");      // { value: "2.34", flags: ["INEXACT", "ROUNDED"] }
```

## Contract

Pass **primitive strings** for all decimal inputs, including those read
from JSON. A JavaScript number may have lost precision before the call.
Text is limited to 65,536 UTF-16 code units per argument before copying.

- `exact128(text)` returns normalized text for the same value, sign and
  decimal exponent. It preserves trailing zeros, negative zero, infinities
  and NaN diagnostics. Spelling can change. It rejects inputs that need
  rounding, clamping or dropping trailing zeros to fit.
- `round128(text, mode)` explicitly permits one rounding to decimal128.
- `add128(a, b, mode)`, `sub128`, `mul128`, `div128` and
  `fma128(a, b, c, mode)` require exact decimal128 inputs. FMA rounds
  `a * b + c` once.
- `quantize128(text, scale, mode)` rounds to a number of fractional places.
  Scale is a safe JavaScript integer. A negative scale rounds to tens,
  hundreds and so forth.

Modes are `halfEven`, `halfUp`, `halfDown`, `halfCeiling`, `halfFloor`,
`down`, `up`, `ceiling`, `floor` and `zeroFiveUp`. Every operation with a
mode returns `{ value: string, flags: string[] }`. Flags are the numkit
condition names for that operation only. Check them even for finite
results. Arithmetic exceptions follow decimal floating-point semantics.
For example, `div128("1", "0", "down")` returns `"Infinity"` with
`DIVISION_BY_ZERO`, and an unrepresentable target scale can yield
`"NaN"` with `INVALID_OPERATION`.

The API throws `TypeError` for wrong input types and `SyntaxError` for
malformed literals. `RangeError` covers invalid modes, unsafe or
fractional scales, oversized strings and unrepresentable exact values.

## Build and test

Run in this directory with Rust 1.94 or later and Node.js 22 or later.
The generator version must match the pinned library. The generated files
and TypeScript declarations stay under `target/` at the repository root.

```sh
rustup target add wasm32-unknown-unknown
cargo install wasm-bindgen-cli --version '=0.2.130' --locked --debug --no-default-features --bin wasm-bindgen
cargo test --locked
cargo build --locked --release --target wasm32-unknown-unknown
wasm-bindgen --target nodejs --out-dir ../../target/node ../../target/wasm32-unknown-unknown/release/numkit_wasm.wasm
node tests/node.cjs
python3 tests/oracle.py
```

Use `--target web --out-dir ../../target/web` for a browser ES module. Import
the default initialization function and await it before calling any
named exports.

The Wasm CI job runs both checks on the generated Node bindings. To
match its faster development build, omit `--release` and replace
`release/` with `debug/` in the Wasm input path. The Node suite uses BigInt to round products of up to 68 digits under all ten modes.
It checks the returned text and flags after a JSON round trip, including
signed halfway cases and discarded zeros. The Python script compares 2,800
results and flag sets with the eight rounding modes shared by numkit and
Python's decimal128 context.
