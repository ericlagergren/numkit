# Downstream arithmetic probes

From a Linux checkout with two compatible revisions, run

```sh
python3 tools/kernels/test_run.py
python3 tools/kernels/run.py BASE HEAD scalar numeric wide moments ntt scratch storage
```

Select just the suites affected by the change. Add storage to include both
feature configurations even without the ntt suite. Move any prior
kernel-results directory first. The driver links the identical probe against
both locked release libraries. A PR run uses the tested merge and its base.
The timing binary has no allocation instrumentation. A second process uses
the existing standalone system allocator probe to count calls and peak
additional live requested bytes, excluding generation and output formatting.

Each pair uses one deterministic seed. Even pairs run base first and odd
pairs reverse it. Inputs for wide and moments are fixed across seeds.
Checks include matching case sets, operation counts and output fingerprints.
Fingerprints are regression guards. Independent arithmetic tests are still
required. Check both medians, the median of paired base/candidate times
and variability across seeds. Repeat close calls on independent hosts.

- samples.csv records suite, seed, revision (0 base or 1 candidate), case,
  count, elapsed ns, digest and two zero placeholders for memory fields.
- memory.csv records suite, revision, case, count, allocation calls and
  peak additional bytes. Timed scalar loops must allocate zero times.
- The storage line reports sum/dot sizes in bytes for BID128 then BID256,
  the first passing thread stack budget in KiB for a complete dot lifecycle,
  and section sizes of the downstream driver. This is a bracket on required
  thread stack, including thread overhead. Each failed attempt is isolated.
- methods.csv inventories inherent methods and const signatures in the
  default and alloc rustdoc builds. Generic parameters in the signatures
  expose mixed operands. Internal dispatch needs source inspection.

The rational workload uses odd numerators over a shared power of two.
The proof in proofs/KernelPairs.lean covers the schedule and remainder
bound. Neither compiler behavior nor timings are formal claims.

The storage workload compares two decimal256 policies on the same inputs.
For the old core build it instantiates dense exact accumulators. For the new
core build it instantiates SparseSum and SparseDot with the default 32 slots.
Both alloc builds use the adaptive policy. Only bounded workloads that fit
the sparse state are comparable. Full-capacity borrowed storage is tested
separately in tests/decimal256_storage.rs.

The scratch suite measures public decimal remainders at exponent gaps
2,097,153 and 2,097,151. Both use repeated squaring. The latter also
multiplies at every step. Widths count 19-digit words. The one-shot
multiplication and squaring cases are controls. Divide the
allocation calls by the operation count for calls per result. Peak bytes
are measured over the loop. The counted driver also checks that live
requested bytes return to the starting value after dropping all results.
The private buffer lasts for one shifted remainder. It keeps at most the
largest word request so far. The result owns its own storage.

### Reusable decimal destinations

Run `python3 tools/kernels/run.py BASE HEAD destinations` on two revisions
that support `Context::mul_into` and `Context::fma_into` with a mutable
`Decimal`. The native jobs run this suite with alloc on both CPUs.

- `batch-N-K` starts with `Decimal::ZERO` and stores K equal-width products
  of N decimal limbs in the same destination. Timing includes setup and teardown.
- `warm-N` and `cold-N` time one multiplication with the previous result
  still in the destination. The cold case follows a 128 MiB sweep outside
  the timer to create cache pressure.
- `return-N` measures the returning `Context::mul` method. `mixed-fma` times
  eight multiply-adds with a single destination across changing widths.

A destination can reuse the coefficient allocation while it remains large.
The counted driver allows one scratch allocation per product in the warm,
cold and mixed cases. It checks that dropping the destination releases its
storage and that an exact large ratio avoids a precision-sized dividend.
