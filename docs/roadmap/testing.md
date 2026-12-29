# Testing and benchmarking numkit

Start by making missing comparisons fail. Then check each numerical
contract against an independent answer and measure it on representative
inputs. [SUPPORT.md](../../SUPPORT.md) defines the public promises,
[VERIFICATION.md](../../VERIFICATION.md) records past runs and
[the proof guide](../../proofs/README.md) states what the verifiers cover.
[The contract inventory](contracts.tsv) records the checks in place by
family. Each row names the test binary and test, oracle, expected observations,
benchmark and scope. A partial row has working checks with remaining gaps.
[Verification](../../VERIFICATION.md#test-audit) records measured results
and reproduction commands. The [per-file snapshot](coverage.csv) includes
nightly branch counters for the all-features build. The sections below give the
original risks and acceptance criteria for further work.

## P0. Make the test and benchmark results trustworthy

At `e93fc21` the root package had 134 Rust files under `tests/`, 14 Cargo
benchmark targets and 13 examples configured as tests. The following gaps
now have regression tests. Run [the mutation driver](../../tools/mutations.py)
to verify detection in a disposable copy and [the paired-driver tests](../../tools/test_paired.py)
for invalid timing streams.

1. **Reject empty benchmark runs.** In a trial with two drivers that exited
   successfully without printing samples, [paired.py](../../tools/paired.py)
   accepted a run with only a CSV header. Require
   nonempty matching case sets in every trial, positive times and matching
   results. Test empty, duplicate, missing and changed rows as in
   [test_run.py](../../tools/kernels/test_run.py).
2. **Protect reference fixtures.** The loops in [gamma.rs](../../crates/numkit/tests/gamma.rs)
   and [gaussian.rs](../../crates/numkit/tests/gaussian.rs) could succeed on empty files.
   Check the identities of all 20 gamma, 108 near-integer and 19 Gaussian
   inputs. Deleting a row or duplicating another in its place must fail.
3. **Check rejected products too.** In [generators.rs](../../crates/numkit/tests/generators.rs),
   `fixed_products` checked only nonnegativity on success. For the raw
   coefficient `x` of `Fixed64<4>`, square it in `i128`, divide by 10,000
   for floor rounding and check the exact raw result or `Range`. Include
   guaranteed fits, zero, discarded digits and both signed extrema. Always
   returning zero or an error must fail. In [differential.rs](../../crates/numkit/tests/differential.rs),
   stop mapping every fixed error to overflow. Check the exact error
   variant and add explicit zero-divisor vectors.
4. **Account for each comparison.** In [dectest.rs](../../crates/numkit/tests/dectest.rs),
   `native_words` counted by operation across types and required only a
   positive total. Remove all DPD64 comparisons or one required operation
   in a temporary run and require a failure naming the missing group.
   Test malformed directives, missing arrows, unknown conditions, truncated
   input and a one-bit change to an expected flag.
5. **Publish the first [coverage inventory](#coverage-inventory).** List
   uncovered paths and missing test groups. Pilot an [offline benchmark](#benchmark-workloads)
   with the Treasury data. Dropping a bill or returning a wrong yield must
   invalidate the run before any timings are reported.

### Generator baseline

These are emitted rows measured with CPython 3.12.14 and libmpdec 4.0.0
using the commands in [check.sh](../../tools/check.sh). Rust comparisons
and skips need separate counters. Both streams contain 45 operation names.

| [libmpdec.py](../../tools/libmpdec.py) arguments | Attempts | Rows | Distinct (precision, operation, mode) groups | Deliberate omissions |
| --- | ---: | ---: | ---: | --- |
| `1739 200000` | 200,000 | 199,375 | 2,512 | Precision 1, `nexttoward` |
| `7219 200000 words` | 200,000 | 200,000 | 1,800 | None |

Record attempts, generator exclusions, emitted IDs, parsed IDs and outcomes
per suite. For each native format, partition inputs by incompatible context,
unsupported operation or semantics, unrepresentable operand/result and
executed comparison. Split executions into pass and fail. Reconcile totals
and compare group counts with a reviewed manifest for each pinned corpus.
Use file plus case ID where names repeat across files. Fail on an unknown
skip, unaccounted row, missing required group or newly ignored test.
Allow known archive metadata explicitly. Keep unpinned user corpora usable
without imposing the pinned counts. For randomized runs require named
boundary cases alongside generated data, and save seeds and minimized inputs.

## Coverage inventory

Extend [the rustdoc inventory](../../tools/kernels/inventory.py) beyond
inherent methods in core and alloc. Include traits and implementations,
operators, macros, free functions, feature-specific exports and
[real enclosures](../real/README.md). Reconcile with [crate exports](../../crates/numkit/src/lib.rs),
Cargo targets and the test names listed by each build. Inventory internal
dispatch and fallback paths separately. An exported method can reach several
kernels and many methods can share one.

Track each contract in a checked-in table. Include the type family, operation,
feature/target, rule and source version, test name, independent reference,
required outcomes, benchmark or reason it needs none, and status. Use
`missing`, `partial`, `tested` or a scoped exception with rationale,
reviewer and revisit condition. Allow grouped rows only when the harness
reports every represented type. For example, `Bid96/Dpd96 × exp_round`
has local [limit tests](../../crates/numkit/tests/elementary_limits.rs) and a
25-digit [directed MPFR comparison](../../crates/numkit/tests/transcendental.rs).
Both encodings run in all ten rounding modes.

Collect per-module line and region coverage with `cargo llvm-cov`, keeping
core, alloc and all features reports separate as well as merged.
Collect branch coverage with the pinned nightly. Report production code
separately from fixtures, proofs and generated tables. Review uncovered
branches for rounding, sign, special values, error returns, capacity and
dispatch first. Require a test or explained exception for every changed
branch in those paths and for every new public contract. Ratchet module
baselines after the first measurement. Check const evaluation, hardware
dispatch and feature exclusions explicitly where instrumentation cannot
show execution.

### Precision and workspace boundaries

Treat precision, operand scale and available guard digits as independent
inputs. A tiny number at 16 digits can round unambiguously while the same
number at 50,001 digits lands next to a midpoint. A code coverage report
cannot distinguish those cases.

- For each approximation, derive the sign and size of its first omitted term.
  Choose operands whose leading term is below, on and above a rounding
  boundary. Check both signs, even and odd last digits, and the change of
  spacing on either side of a power of ten.
- Cross p = 16/17, 34/35 and 70/71 with the precision where the deciding
  term stops fitting. For `exp(5 × 10^-p)`, the second term is
  `1.25 × 10^(1-2p)`. At p = 50,001 it lies beyond 100,000 places but
  still moves the result above halfway. At p = 99,968 the initial 32
  guard places just fit. At 99,969 check the failure signal separately.
- Include inputs where the nonlinear term crosses a boundary, so always
  setting a sticky bit also fails. Verify the quantum, flags, traps and
  restoration of rounding mode. For an enclosure require containment or
  explicit exhaustion. Two evaluations that both saturate at the same
  workspace limit cannot provide independent answers.
- [Six small-argument functions](../../crates/numkit/tests/fast_elementary.rs)
  have analytic midpoint checks. Extend this approach to powers close
  to one, cancellation near log zeros and trigonometric range reduction.
  Record remaining gaps even when the line coverage target passes.

### What a passing test must establish

- Compute expected results independently. A round trip, agreement between
  two wrappers around the same kernel, or commutativity can all pass with a
  broken implementation. Pair them with a known answer, exact integer model,
  external bytes or independently rounded bounds. Keep [the tiny-context
  model](../../crates/numkit/tests/gda_model.rs) independent of production helpers.
- Assert the promised observations separately. Include value, sign of zero,
  quantum, NaN kind and payload, raw bytes, **complete** status mask, error
  variant and state after failure where applicable. Check both fresh and
  sticky flags. For instance, at precision two, rounding `1.20` to `1.2`
  raises only `ROUNDED`. Rounding `1.21` to `1.2` under half-even also raises
  `INEXACT`. Reset between isolated cases and test accumulation separately.
- Require positive and negative witnesses for each conditional property.
  Count attempts, rejections and successes by class. Seed valid examples
  before fuzzing malformed input. Treat an unexpected panic, timeout,
  exhausted generator or unavailable required oracle as a failed run.
- Run targeted mutations in disposable builds, starting with changing a
  tie comparison, losing a sticky bit, dropping a flag, swapping byte order,
  always returning `Range` and writing one row past a batch failure.
  Require a named failing test for each. Review equivalent mutations
  separately from survivors, build failures and timeouts. Keep minimized
  regressions runnable offline in ordinary test builds.

## Standards and interoperability

### P1. Decimal arithmetic

1. Map each [GDA 1.70](https://speleotrove.com/decimal/decarith.html)
   operation, conversion, condition and context rule to [worked examples](../../crates/numkit/tests/gda_spec.rs),
   the tiny model, [native parity](../../crates/numkit/tests/gda_native.rs) and external
   vectors. Include extended and simplified arithmetic, all eight GDA modes where
   selectable, both clamp settings, exponent limits, deferred traps, lost
   digits and detailed invalid conditions with their aggregate flag.
   Test documented implementation choices and [native differences](../../SUPPORT.md#general-decimal-arithmetic)
   directly, including logs of zero, fixed half-even operations and power.
   Keep fixed-point policies outside the GDA tally.
2. Preserve archive hashes and exact counts for `Context` (65,127 extended
   cases in 144 files and 16,164 subset cases in 32 files). Report the 1,361
   flags-only cases separately. Retain the single scoped `ln116` correction
   and [exact bounds](../../tools/check_ln.py). Verify that a changed input
   cannot receive the correction. Account for operations such as `power`
   absent from the generated 45-operation set through other sources.
3. Replay the [stress profile](../../VERIFICATION.md#differential-fuzzing-against-decnumber)
   separately from bounded CI. Minimize and classify historical disagreements
   by value, representation and flags, starting with precision-one
   `nexttoward` and directed half powers. Use the written rule, exact
   products or directed bounds to adjudicate. Record unresolved cases and
   require review of each new difference. Avoid a blanket one-ulp tolerance.
4. Map [IEEE 754-2019](https://doi.org/10.1109/IEEESTD.2019.8766229)
   decimal encoding, arithmetic, comparisons and exceptions to the supported
   operations. Check decimal32/64/128 with GCC BID, decNumber DPD and the
   [independent word model](../../crates/numkit/src/interchange/reference.rs). Exercise
   multiple redundant declets together, special prefixes and payload limits.
   Check 96/256 as numkit extensions against explicit layout rules and
   independent arithmetic. Record the supported subset and exceptions per
   format before making conformance claims.

### P1. Stored and transmitted values

For each codec, test independently authored bytes in both directions,
malformed and truncated payloads, length and sign boundaries, and the
documented buffer guarantees. Pin reference implementations and keep small
fixtures with provenance for offline runs. Run live consumers separately.

| Contract | Required checks |
| --- | --- |
| [RFC 8949 §§3.4.3–4](https://www.rfc-editor.org/rfc/rfc8949#section-3.4.3) and [CBOR tests](../../crates/numkit/tests/cbor.rs) | Tag 4 pair, negative exponent, preferred integer widths, tags 2/3 around 64 bits, negative magnitude rule, 256-bit and scale limits. Distinguish accepted nonpreferred widths from rejected indefinite or trailing items. |
| [RFC 8259 §6](https://www.rfc-editor.org/rfc/rfc8259#section-6) and [JSON adapter](../../crates/numkit/tests/json_number.rs) | Reject illegal number tokens, leading plus/zeros, incomplete exponents and nonfinite output. Preserve digits beyond 2⁵³ and signed zero where supported. Test quoted input, buffered fields and opt-in shortest conversion separately. |
| [Serde wire formats](../../SUPPORT.md#serde-representation) | Freeze previous-version bytes and strings for decimal and rational types. Test raw words, minimal lengths, scale changes, unreduced fractions and invalid headers with postcard and ciborium. |
| [PostgreSQL NUMERIC](../../crates/numkit/src/fixed/postgres.rs) | Compare against a pinned server's `numeric_send` and query results through postgres-types, Diesel and SQLx. Cover base-10,000 boundaries, display scale, typmod rounding, normalized zero, NaN, version-specific infinities, NULL and arrays. [SQLx](../../crates/numkit/tests/sqlx.rs) checks encoding and type metadata. The [live client](../../tools/interop/src/main.rs) also checks reads. |
| [Arrow](https://arrow.apache.org/docs/format/Columnar.html) and [Parquet DECIMAL](https://github.com/apache/parquet-format/blob/master/LogicalTypes.md#decimal) | Compare scalar payloads with independent writers/readers. Vary Arrow width, signed scale and byte order. Check Parquet PLAIN integers versus big-endian signed byte arrays, minimal sign extension and invalid schema limits. Keep framing outside the scalar contract. |
| [Packed fields](../../crates/numkit/src/fixed/packed.rs) and [System.Decimal.GetBits](https://learn.microsoft.com/dotnet/api/system.decimal.getbits) | Use IBM COMP-3/Db2 records for padding, accepted signs and bad digits. Label extended widths. Capture .NET runtime vectors for scale 0–28, reserved bits, signed zero, trailing zeros, overflow and division. Compare layout separately from arithmetic policy. |

## P2. Complete the family audit

Use the inventory to pick the highest-risk missing cases in each row.
Start with shared rounding and storage kernels, then public operations,
then compositions. Pair each change with a focused benchmark and a test
that catches a specific wrong result. Check every supported
width and mode at its boundaries. Use exhaustive small domains and seeded
pairwise combinations for larger grids, plus explicit cases where three or
more conditions interact. Reuse the workload in the last column for the
implementations behind each public operation.

| Area and starting tests | Next independent checks | Benchmark input |
| --- | --- | --- |
| `bounded`, `limbs`, `coeff`, `midpoint`, `cancel` and `decimal_limbs` | Compare to unbounded integers around each dispatch threshold and limb boundary. Force long carry/borrow, sticky tails, reciprocal correction, unbalanced products, squaring, NTT and fallback. Check quotient/remainder identities and scratch reuse. | Short coefficients, powers of ten ±1, balanced and skewed widths around each crossover |
| `decimal`, `expression`, `decimal_assign`, `decimal_destination`, `slow_inputs` | Compare returning, assigning and reused destinations to external answers through grow/shrink cycles, traps and cancellation. Cover inline promotion, unlimited division, huge gaps, precision limits, finite series and binary splitting against exact fractions. | Invoice and bill calculations, cold and reused buffers, long quotients |
| `interchange`, `bid`, `dpd`, `status`, `gda_native` | Exercise both orders of mixed encodings, tie ± one last-place step, cancellation in FMA, normal/subnormal transitions, overflow, exact zero signs and NaN precedence. Check raw and canonical words separately. | Price and rate columns in both encodings, normal and exceptional paths separately |
| `fixed`, `numeric`, `mixed_scale`, `allocate`, `runtime_*` | Extend [Fraction checks](../../tools/fixed.py) beyond 64/96/128 and half-even to all Fixed, Scaled, Numeric and Compact64 policies. Vary negative scales, precision 1–76, MIN negation, division by zero, post-round overflow, exact rescaling and tied allocation remainders. | Usage tiers, partial payments, signed adjustments and scales near limits |
| `traits`, `ordered`, `spacing`, `generic`, `const_*` | Check concrete, generic, operator, borrowed, assignment and true const evaluations against shared external vectors. Include integer endpoints, float bit boundaries, decomposition, equal-key hashing, cohort order and steps across zero. Compile invalid literal/trait uses as negative tests. | Mixed conversions, sort and key lookup, compile time separately |
| `literal`, `dec!`, `grouping`, `simd`, `batch_*` | Compare exact, quantum and rounded parse, engineering and grouped output with independent text. Test empty input, Unicode lookalikes, malformed and huge exponents, 31/32/33 bytes, block tails and misalignment. Verify no writes on length mismatch, the committed prefix on row errors and unchanged suffixes in both output buffers. | ECB text and invoice fields, varied signs and lengths, short buffers, malformed rows |
| `rational`, `fraction`, `rational_native`, `rational_text` | Use Python Fraction and exhaustive small denominator searches. Test reduction before overflow, zero denominator, negative extrema, nonterminating cycles, budget ±1, exact versus simplest binary conversion, approximation ties and promotion. | Rate conversion, recurring splits, shared factors, coprime and Fibonacci pairs |
| `reduction`, `interchange/reductions`, `decimal256_storage`, `merge_moments` | Compute sums, dots, means, norms, variance and covariance from exact totals. Vary permutation and merge tree, signed weights summing to zero, empty and singleton populations, sparse capacity ±1 and recovery after errors. Check interpolation and quadrature against exact sample formulas. | Clock drift, VWAP, large offsets with small residuals, dense and sparse streams |
| `elementary`, `math`, `transcendental`, `large_trig`, `gamma`, `gaussian` | Retain precision 25 in [MPFR generation](../../tools/transcendental.py) and consumption. Require bounds to round identically for directed cases. Cover poles, tails, quadrant changes, high cancellation, exact powers and storage exhaustion. Give guard-digit approximations per-function error budgets and independent high-precision samples. | Ordinary arguments, near-pole values, table/window transitions and slow paths |
| `interval`, `ball`, `surd`, `enclosures`, `real/tests` | Use exact rational bounds or refine independent directed bounds until containment is decidable. Check zero-crossing division, outward endpoints, ambiguous rounding, conjugates and perfect squares. For real expressions require absolute width ≤ 10⁻ᵈ, shared-node reuse and distinct Domain, Limit and Unresolved outcomes. | Calibration, repeated subexpressions, cancellation and increasing requested digits |
| `pairs`, `polynomial`, `roots`, `algebra` | Use exact component formulas for complex products, analytic derivatives for duals and known factorizations for roots. Check branch cuts where applicable, leading zeros, false rounded roots, bracket containment and each stopping reason. | Rotation, toolpaths, polynomial degree and iteration budgets |
| `integrations`, `generators`, `rand`, `*_traits` | Check num-traits conversions, bytemuck layout, ctutils selections and comparisons, zeroization, generator class coverage and shrinking. Drive random endpoints and rejection paths with controlled bytes. Keep functional claims separate from timing guarantees. | Seeded sampling, conversion and selection over columns, codec throughput by width |
| Examples, docs, tools, proofs and comparison clients | Run doctests and sample reports, malformed input and CLI exits. Test oracle parsers and summaries on corrupt data. Regenerate tables/vectors and diff them. Map each proof assumption and unproved fallback to a test. Exercise standalone clients with their own locks. | Whole reports, comparison drivers, table size and compiler cost |

## Benchmark workloads

The original 14 benchmark targets support diagnosis. The [workload
driver](../../crates/numkit/benches/workloads.rs) uses [the example data and source notes](../../crates/numkit/examples/README.md).
Separate pre-parsed arithmetic from parse-to-report runs. Read files outside
the clock and consume all output. Share the calculation code with the
examples so the benchmark exercises the same implementation. For example,
reuse [the bill pricing and audit functions](../../crates/numkit/examples/treasury_bills.rs)
and check both formula branches against the published fields before timing.

| Corpus | Expected work and result |
| --- | --- |
| 2025 U.S. Treasury bills | Match both published price and investment rate on 336 rows, including 323 simple and 13 quadratic yields. Three 183-day bills exercise the cutoff. |
| December 2025 ECB rates and synthetic receivables | Use 21 publication dates across three currencies. Match every row of `close.tsv`, including −62.59 realized and −125.55 unrealized EUR. |
| Synthetic usage and clock samples | Match `invoice.tsv` including the retry, tied cents and 64.23 total. Match `drift.tsv` including the worst residual on line 9. |

For codecs, time encode and decode separately on columns of the same
amounts, with exact output lengths and expected bytes checked outside the
loop. Keep server round-trip latency separate from field conversion.

For larger runs, publish the seed, generator version, input hash, row count
and distributions of digit lengths, scales, signs, exponents and retries.
Keep source order and correlations in the replay. Label synthetic expansions
separately and vary IDs to avoid accidental deduplication. Measure tiny,
cache-resident and streaming batches. Report deliberately malformed,
overflowing and adversarial inputs separately with expected error counts.
For example, supplement [batch_parse](../../crates/numkit/benches/batch_parse.rs)'s seven
repeated fields with variable-length columns and first/middle/last failures.

Use [the paired kernel driver](../../tools/kernels/README.md) as the model.
Run identical release drivers and corpora against base and candidate, warm
up, alternate order for 20 pairs and retain raw samples. Check a known
answer independently before comparing output digests and operation counts.
Use `black_box` on inputs and results. Validate the expected success or
error for each operation, including [elementary benchmarks](../../crates/numkit/benches/elementary.rs)
that now check each `Result`. Compare other
libraries only on matching precision, rounding and overflow contracts.

Record commits, Rust version, flags, features, CPU, target, enabled SIMD
and corpus ID. Report median ns/op, rows/s or bytes/s, paired ratios and
spread by workload. Measure allocations, peak live bytes, stack and binary
size separately. Fail correctness and zero-allocation violations immediately.
Calibrate timing noise with unchanged builds on each host. Flag slowdowns
outside that range for a second run on a controlled host and require a
documented decision for a repeatable regression. Keep elapsed time out of
unit tests.

## CI and completion

- **On pull requests** retain [current CI](../../.github/workflows/ci.yml),
  including the Rust 1.94 subset, representative lints, external conformance,
  bounded fuzzing, wasm no-allocator link, allocation counts and automatic
  [proof checks](../../.github/workflows/proofs.yml). Add fixture validation,
  workload correctness and coverage review for changed contracts. Check
  that expected tests actually ran under their feature gates.
- **On main and manual runs** retain stable/MSRV feature combinations,
  lints for every combination, both DPD table sizes, individual
  integrations, i686 runtime, release-only sweeps and native AArch64.
  Run the root separately because workspace feature unification can enable
  alloc. Add a required SIMD run on capable x86-64 hardware with a positive
  execution counter. [vectors_match_lanes](../../crates/numkit/src/simd.rs)
  currently returns early on unsupported CPUs. Report those as unavailable.
- **Scheduled or before release** run stress and rotating seeds, targeted
  mutations, byte fuzzing for parsers and codecs, live consumers and paired
  benchmarks on x86-64 and AArch64. Exercise the scalar path under Miri
  where supported. Track the native masked load on actual hardware.
  [Kernel CI](../../.github/workflows/kernels.yml) runs on driver, source,
  example and benchmark changes in pull requests labeled `full-ci`. It also
  runs weekly on both architectures against the first-parent revision from
  a week earlier (the previous commit for younger repositories). The x86-64
  run archives the core, alloc and all-feature API inventory. [Audit CI](../../.github/workflows/audit.yml)
  collects feature coverage and runs mutations and live consumers.

To close the audit, require a passing test for each inventory row and
either a benchmark or a documented reason to omit one. List approved
exceptions separately and leave them out of tested totals. Resolve all
unexplained skips, untriaged discrepancies and surviving non-equivalent
targeted mutations. Archive per-feature coverage, corpus counts, seeds,
raw timings and proof scope with the revision. Update the verification
guide from those artifacts and narrow any unsupported claims.

### Reproduce the starting checks

Run from the repository root. The last two commands need the external
dependencies and pinned archives in [the verification guide](../../VERIFICATION.md#reproduce-the-external-checks).
The default workspace selection omits `numkit-comparison` and the [integrations](../../integrations/README.md).
[The comparison client tests](../../crates/comparison/tests/cli.rs) verify exact
sums, products and quotients for five backends and reject malformed jobs.
The bench build checks compilation only. Use the [paired driver](../../tools/kernels/README.md) for measurements.

```bash
set -eo pipefail
python3 tools/links.py
python3 -B tools/test_audit.py
python3 -B tools/test_paired.py
python3 -B tools/kernels/test_run.py
python3 tools/check_ln.py
cargo test --locked
cargo test --locked --features alloc --test gda_spec --test gda_model --test gda_native
cargo test --locked --features proptest,arbitrary --test generators
cargo test --locked --all-features
cargo test --locked -p numkit-comparison --test cli
cargo test --locked --release --lib interchange
cargo run --locked --release --manifest-path tools/noalloc/Cargo.toml --features count
cargo bench --locked --features alloc --no-run
tools/check.sh
tools/fuzz.sh 7219 24000
```
