# One C ABI for numkit

Use **by-value results with per-call status** for every width. Keep one
generated [numkit.h](include/numkit.h), one `numkit_` namespace, and one
implementation in `numkit-capi`. A caller can accumulate conditions with an
OR. It cannot recover which operation raised a condition from a sticky bit
that was already set.

## Review of the alternatives

[PR #589](https://github.com/ericlagergren/numkit/pull/589) provided nine
decimal64 functions in `integrations/c`. Its 16-byte return contained a
64-bit word, 16-bit flags, an 8-bit error and five reserved bytes. It kept
Rust free of caller pointer accesses, including for text. A text argument
required initializing all 64 bytes, limited input to 63 characters, and
made even a short literal a large aggregate.

[PR #595](https://github.com/ericlagergren/numkit/pull/595) added
`integrations/capi`. It covered three BID widths, elementary functions,
fixed point and arbitrary precision. BID operands already traveled by
value. The difference was how results reached the caller.

| Decision | #595 | Unified interface |
| --- | --- | --- |
| Floating arithmetic and parsing | Return a word or handle, OR conditions into a nullable `uint32_t *` | Return `{value, flags}`. A new handle still has one owner. |
| Comparisons and paired functions | Write flags, and for `sincos` write up to two outputs | Return `{value, flags}` for numerical comparisons, `{sin, cos, flags}` for the pair. Total order returns an order. |
| Fixed point | Return an error, write through a required destination on success | Return `{value, error}`. The caller decides when to replace an old value. |
| Text | Input slice and output buffer | Keep the explicit lengths, size query and no-truncation rule. |
| Strict parsing and scale | BID parsing rounds, quantization takes a second decimal | Also expose #589's quantum-preserving parse and signed-scale quantization for all three widths. |

A pointer works well when a loop only cares about the final flags, when a
caller discards flags with null, or when a binding can return only scalars.
A non-null sticky word introduces a read-modify-write dependency. It must
be initialized, aligned, writable and protected from concurrent access.
Aliasing it with other inputs or outputs complicates the Rust borrow rules.
Separate per-call results remove that contract from all bounded arithmetic.
There is no global context, hidden thread-local flag word or implicit trap.

## What the machine passes

These layouts use naturally aligned C structs containing integers or
pointers. They are neither hardware floating-point values nor SIMD vectors.
The table assumes 64-bit pointers, 8-byte alignment for `uint64_t` and the
ordinary C calling convention. Locations name the result registers or the
register holding the address of caller-provided result storage.

| Result | Bytes | AArch64 AAPCS64 and Apple arm64 | x86-64 System V | Windows x64 |
| --- | ---: | --- | --- | --- |
| BID32 and flags, or order and flags | 8 | x0 | RAX | RAX |
| BID64 and flags, or handle and flags | 16 | x0, x1 | RAX, RDX | indirect via RCX |
| BID128 and flags | 24 | indirect via x8 | indirect via RDI | indirect via RCX |
| Scaled128 and error | 32 | indirect via x8 | indirect via RDI | indirect via RCX |

The checked BID types have the same sizes as the flagged types. Padding
after the 32-bit status is native padding. Never pack these structs, compare
their padding or serialize their memory images. The paired results occupy
12, 24 and 40 bytes. The 12-byte pair fits in two registers on AArch64
and System V. All three pairs return indirectly on Windows x64.

For a binary BID64 add, AArch64 uses x0, x1 and w2 for the arguments.
System V uses RDI, RSI and EDX. The pointer version needs x3 or RCX for
the flag address and returns the word alone in x0 or RAX. With a local
flag word Clang initializes a stack slot, passes its address and reloads
it. The by-value version can consume both outputs straight from registers.
On Windows x64 the pointer version can return the 8-byte word in RAX.
The 16-byte result instead occupies caller storage and shifts the three
arguments to RDX, R8 and R9.

BID128 illustrates the tradeoff. Two limbs alone can return in x0/x1 or
RAX/RDX with a separate flags pointer. Adding status takes the return
above 16 bytes. AArch64 has a dedicated x8 result address, leaving x0–x3
for the two operands and w4 for the mode. On System V the hidden address
takes RDI, shifting the operands and mode one register over. With FMA,
register pressure can spill arguments to the stack. Both x86-64 ABIs
return the hidden address in RAX. Windows x64 already returns a 16-byte
integer struct indirectly and passes each 16-byte input by reference to
a copy. For a 24-byte Scaled128 argument, AArch64 and Windows x64 pass
a pointer to a copy and System V passes it in memory on the stack.

An indirect return can cost loads and stores. It requires no heap allocation
and exposes no pointer precondition in the C signature. We accept it for
wide results to keep one rule across widths. The probe shows register
use and memory traffic. Measure latency on representative workloads
before introducing a second interface for performance.

Reproduce the comparison with [calling.c](tests/c/calling.c). Clang 19
was used for these four targets. The probe uses the public header and
declares a hypothetical sticky alternative. It consumes both outputs.
It needs no target libraries or sysroot.

```sh
mkdir -p target
for target in aarch64-linux-gnu arm64-apple-darwin x86_64-linux-gnu x86_64-pc-windows-msvc
do
    clang --target="$target" -ffreestanding -O2 -S -Iinclude tests/c/calling.c -o "target/$target.s"
done
```

See [AAPCS64, result return and parameter passing](https://github.com/ARM-software/abi-aa/blob/main/aapcs64/aapcs64.rst),
[System V AMD64, section 3.2.3](https://gitlab.com/x86-psABIs/x86-64-ABI)
and [Microsoft's x64 calling convention](https://learn.microsoft.com/en-us/cpp/build/x64-calling-convention).

## Example declarations and bindings

A shortened header for C99, omitting docs, constants and C++ linkage, looks
like this. Include the generated header in real code.

```c
#include <stddef.h>
#include <stdint.h>

typedef struct { uint64_t bits; } numkit_bid64;
typedef struct { uint64_t lo, hi; } numkit_bid128;
typedef int32_t numkit_error;
typedef struct { numkit_bid64 value; uint32_t flags; } numkit_bid64_result;
typedef struct { numkit_bid128 value; uint32_t flags; } numkit_bid128_result;
typedef struct { numkit_bid64 value; numkit_error error; } numkit_bid64_checked;

numkit_bid64_result numkit_bid64_add(numkit_bid64 x, numkit_bid64 y, int32_t mode);
numkit_bid128_result numkit_bid128_div(numkit_bid128 x, numkit_bid128 y, int32_t mode);
numkit_bid64_checked numkit_bid64_parse_quantum(const char *text, size_t len);
size_t numkit_bid64_format(numkit_bid64 x, char *buf, size_t size);
```

A caller that prefers sticky flags can put this in its own header.
It adds no exported library symbols.

```c
#include "numkit.h"

static inline numkit_bid64 collect64(numkit_bid64_result r, uint32_t *sticky) {
    if (sticky) *sticky |= r.flags;
    return r.value;
}
```

- C and C++ can use the generated header directly. In Rust mirror the
  nested structures with `#[repr(C)]` and use `extern "C"`. Swift's C
  importer and Go's cgo can import the declarations. Do not pass a
  language-native decimal or assume `_Decimal64` uses BID.
- Python's [ctypes example](tests/bindings.py) uses explicit `argtypes`
  and `restype`, including nested structs. Use sequential native layouts
  in .NET and account for tail padding in Java FFM layouts. Let the
  compiler or FFI implement hidden return buffers. Never manually append
  an extra argument to a struct-returning declaration.
- For a scalar-only FFI, compile a small C shim with the calling program.
  For example, take two `uint64_t` words, wrap them with
  `numkit_bid64_from_bits`, call `numkit_bid64_add`, and return
  `collect64(result, sticky).bits`. The shim owns the pointer contract.
- Use `size_t` for byte lengths. A foreign runtime must pin or copy
  borrowed bytes for the duration of the call. Null and oversized input
  lengths can be rejected before forming a slice. A plausible length
  cannot prove a non-null pointer is valid. An invalid address, racing
  access or double free is undefined behavior. Panic containment cannot
  repair these mistakes. Wrap owned Decimal handles in a single owner
  with a destructor calling `numkit_decimal_free`, including for NaNs.

## Allocation checks

The BID entry points use the fixed-width kernels, local interchange
contexts and bounded elementary functions. Scaled128 uses checked
coefficient arithmetic. Parsing borrows a slice. Formatting renders into
a 64-byte stack buffer and copies a complete string only when it fits.
Bounded storage does not bound the time to scan arbitrary-length input.
The optional Decimal operations allocate handles and may allocate digits
and formatting buffers.

[The allocation test](tests/noalloc.rs) uses the repository's counting
allocator in a separate single-threaded process. It checks representative
C entry points, including inexact results, extreme scales, elementary
functions and text. A Decimal allocation serves as a positive control
when enabled. The bounded-only build also compiles the core without
`alloc`. These checks cover normal calls, including reported numeric errors.
They make no promise about panic handling, runtime startup, foreign binding
allocations or a freestanding link.

## Implementation and migration plan

1. Keep #595's word layouts, mode validation, condition mapping and
   panic policy. Generate concrete C result types from Rust `repr(C)`
   types. Separate IEEE conditions from checked errors so callers have
   one status field to inspect for each operation.
2. Move every arithmetic family and comparison to the same return
   convention. Reserve raw pointers for byte spans and opaque handles.
   Keep the core library unchanged and isolate the optional Decimal code.
3. Replace #589's `numkit_value_bid64_parse_exact` with
   `numkit_bid64_parse_quantum` and its quantize with
   `numkit_bid64_quantize_scale`. Replace the fixed text box with a slice
   or output buffer. Remove the duplicate crate and header.
4. Rebuild every consumer against the new header. Replace #595 flag
   arguments with explicit OR where needed. Assign fixed-point results
   only on success. Read the BID128 halves directly. Never load the new
   library into a process built against the old signatures.
5. Check the generated header, exported symbols, layouts, C and C++
   callers, independent vectors, allocation counts and foreign binding on
   native x86-64 and ARM64 in CI. Keep the assembly probe for reviewing
   future layout changes.
