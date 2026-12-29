# Decimal arithmetic measurements

These are local release measurements against `b52e77b8` on one shared
Linux x86-64 host (AMD EPYC 9V74, rustc 1.101.0, `alloc`). The two
revisions were linked with the same downstream
[driver](../../tools/kernels/README.md#word-kernels-and-caller-owned-scratch).
The driver alternated order and pinned each pair to the same logical CPU.
There were nine pairs for elementary functions and products, five for cold
and mixed operations, and three for divisions. The default driver runs
twenty. Timing and allocation counting ran separately. These measurements
precede the rebase onto `52fa92c6` and the removal of redundant temporary
root storage for unbalanced products.

## Word kernels

The Decimal timings below measured the original word dispatch. The current
Decimal methods use directed refinements. Positive noninteger gamma uses
the generated Stirling schedule in a directed decimal first pass, and the
Gaussian continued fraction shares each exact numerator between its two
endpoint divisions. The bounded runtime Gaussian methods use the word
dispatch measured here.

Median nanoseconds per call and allocation calls per operation follow.
The Gaussian cases use a direct positive tail. Gamma uses 1.2345678901234567.

| Function | Digits | Base ns | Candidate ns | Base allocations | Candidate allocations |
| --- | ---: | ---: | ---: | ---: | ---: |
| erfc(40) | 16 | 12,519 | 282 | 262 | 0 |
| erfc(40) | 34 | 20,754 | 717 | 404 | 0 |
| erfc(40) | 70 | 33,689 | 2,384 | 548 | 4 |
| Gamma | 16 | 71,445 | 479 | 1,134 | 0 |
| Gamma | 34 | 93,973 | 1,019 | 1,343 | 0 |
| Gamma | 70 | 174,693 | 2,928 | 1,862 | 4 |

Runtime BID128 erfc(40) went from 41,900 to 678 ns. Calling the const
implementation at runtime stayed near 41 µs. The Decimal baseline uses
arbitrary-precision guard digits. Its allocation counts include the work
to produce and round the result. At 100 digits the revised continued
fraction reduced erfc(40) from 547 to 389 allocations. At 1024 digits
exp went from 503 to 486 allocations.

[Exact rational generation](../../tools/word_series.py) selects truncation
lengths for each of three word counts. The central erf polynomial below 4
uses an alternating-series remainder. Between 4 and 16 the determinant
of consecutive continued fractions bounds the error of a single backward
evaluation. At and above 16 the first omitted asymptotic term bounds the
error. The bins include a margin for operand conversion. These boundaries
are conservative, with no claim of an optimal crossover. The measured
revision used the word rounding interval test for Decimal and the bounded
runtime methods. Its original implementations handled ambiguous cases
and explicit work limits.

For positive nonintegral gamma, minimum arguments 14, 24 and 44 and
correction lengths 19, 29 and 50 minimize the sum of shift threshold and
series length in the generator's search under the first omitted term bound.
An exploratory Taylor expansion of log Gamma around 8 showed mixed results
on this one input. It did not establish a general advantage or a certified
remainder over the full input range. The implementation keeps the shift
product separate. The current Decimal implementation uses directed
refinement for reflection.

## Reusing Scratch

The following are medians of paired base/candidate time ratios with the
median absolute deviation of those ratios. Widths count 19-digit words.

| Workload | Speedup | MAD |
| --- | ---: | ---: |
| 512 × 32,768 warm | 1.43× | 0.11 |
| 2,048 × 16,384 warm | 1.47× | 0.10 |
| 10,240 × 10,240 warm | 0.97× | 0.04 |
| 10,241 × 10,241 warm | 1.39× | 0.28 |
| 10,241 × 10,241 cold | 1.40× | 0.11 |
| 16 divisions, one 2,048-word divisor, four windows | 1.53× | 0.02 |
| 16 divisions, alternating 2,048-word divisors | 0.94× | 0.10 |

The first division prepares the reciprocal. The 16-division batch needed
one more allocation and 16,384 extra peak bytes. Alternating divisors miss
the single-entry cache. The mixed FMA probe allocated zero times after
warmup. Its final Scratch held 983,040 bytes, down from 1,114,144 for this
particular order of widths. The root tables and prepared divisor each
have a 768 KiB retention limit. Mutable workspace can grow beyond these
limits. Spectra are valid for one product only.

For 3:2 products, the private-kernel experiment compared warmed block
multiplication, direct schoolbook and asymmetric Toom-3×2. Each strategy
produced the same coefficients in all 216 samples. At 128 × 192 words the
median times were 30.6, 26.2 and 19.8 µs respectively. At 2,048 × 3,072
words they were 1.94, 7.97 and 2.29 ms. The Toom variant remains an
experiment pending a wider sweep of shapes and architectures.

Other builds ran on this host and variability was substantial. Some
individual controls differed by more than 5% in both directions. Longer
runs of the exponential and trigonometric controls moved several of those
differences, including exp at 16 digits, back within 5%. After the builds
finished, a 40-pair follow-up for exp, ln, sin, atan and erfc(1.25) at
100, 256 and 1024 digits had median paired ratios from 0.965 to 1.028
(400, 170 and 22 calls per sample respectively). Rerun on dedicated
native hosts before interpreting close differences or changing dispatch
thresholds. No ARM timing is included.

## GCD

The [extended sweep](rational/README.md#extended-gcd-crossover) checked
32 pairs per cell against Python. On random inputs, the experimental
half-GCD took 4.0–6.1 times the time of the existing Lehmer implementation
across 32,768 through 524,288 bits. At 65,536 bits the half-GCD and Lehmer
medians were 7.45 and 1.70 ms. GMP, FLINT and native Malachite were
1.65, 1.69 and 1.80 ms. For the same width, half-GCD beat Lehmer with
intermittent large quotients (13.67 vs 16.62 ms), was close for unequal
lengths, and lost on Fibonacci and shared-factor inputs. Keep half-GCD
in the comparison crate until a repeatable crossover is established.
