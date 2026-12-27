# Non-vacuous verification for numkit

This is the rollout plan in [#471](https://github.com/ericlagergren/numkit/issues/471).
The [proof guide](README.md#how-the-checks-can-fail) describes the checks
implemented so far. Start with one operation where a wrong Rust result
escaped the model checks. Make both the implementation and the strength of
its contract independently checkable, then apply that pattern to larger claims.

## A wrong answer that passed the radix proofs

In a disposable copy of `e93fc21`, I ran the four `proofs/radix_*.py` scripts
with the [radix workflow's](../.github/workflows/radix.yml) Z3 package
4.15.4.0. The baseline passed. I then changed addition to bitwise OR in
the incoming carry expression, first in Rust and separately in Python.

| Edit | Observed result |
| --- | --- |
| Change the `+` in [Rust's `y + carry as u64`](https://github.com/ericlagergren/numkit/blob/e93fc21/src/coeff/radix.rs#L509) | All four scripts passed with identical output |
| Change the inner `+` in [the model's `bias+(y+c)`](https://github.com/ericlagergren/numkit/blob/e93fc21/proofs/radix_engine.py#L37) | Z3 rejected “biased carry and residue” |
| Keep the broken model and add `c == 0` to that obligation's premises | All 46 checks in that script passed |
| Keep the broken model and drop the exact sum equation, retaining the bounds checks | All 46 checks passed |
| Give the original obligation the impossible premise `c == 2` | The existing premise check rejected it |

With `B = 10^19`, `x = B − 2`, `y = 1` and carry set, the correct
result is `(0, true)`. The edited expression gives
`(B − 1, false)`. The Rust result follows by arithmetic. This experiment ran
the Python proofs only. It makes no claim about whether Rust tests would
catch the change.

The solver helper checks satisfiability of the premises before checking
the negated goal. That catches an empty domain. A nonempty domain can still omit
the only failing cases, and an in-range digit can still be wrong.

## 1. Prove the real carry step and protect its contract

Add an `alloc` Kani harness inside [the radix module](../crates/numkit/src/coeff/radix.rs)
so it can call private `add` directly. Use arbitrary `u64` operands and an
arbitrary Boolean carry. Define the decimal radix independently and check
that the production `BASE` equals it. Widen operands to `u128` before doing
any reference arithmetic. For input `(x, y, c)` and output `(z, b)`, require
the following, interpreting Booleans as zero or one.

```text
D = x < 10^19 and y < 10^19
P = z < 10^19 and z + b × 10^19 = x + y + c
```

These bounds and the equation uniquely determine both returned fields. Use
the same approach for subtraction, with `z + y + c = x + b × 10^19`.
Retain the Z3 algebra as a separate model. Keep the Rust harness independent
of the implementation's bias, wrapping and overflow tests.

**Make changes to the check observable.** Keep the reviewed domain and
postcondition separate from the proposed ones. In CI, take the reviewed
version from the base revision, including its constants and helpers. For
the pilot, compile both versions as separate modules. Use pure predicates
in the actual harness and in two additional Kani checks over arbitrary
input tuples `i` and arbitrary output tuples `o`.

| Check | What a counterexample means |
| --- | --- |
| `D_base(i) → D_new(i)` | A previously supported input disappeared |
| `D_base(i) ∧ P_new(i, o) → P_base(i, o)` | The new contract permits a previously forbidden result |

Do not assume the new domain before testing the first implication or restrict
the second to outputs the current implementation happens to produce. In a
scratch Z3 check, these queries found a lost input for the `c == 0` edit
and a forbidden output for the bounds-only contract.

The main harness must still prove that Rust returns a result satisfying
`P_new` for every input in `D_new`, with panic, overflow and unwinding
checks enabled. That rejects an impossible postcondition. Also replay the
base harness on the proposed Rust when the interface is stable. This catches
attempts to bypass the predicates with a second assumption, a stub or a
different input generator when they hide a regression.

Where both versions can be expressed in the same prover, prove these
implications mechanically. Otherwise flag any change to the statement,
generator, bounds or trusted dependencies for explicit review. An intentional
contract change needs a documented replacement claim. Equivalent rewrites
should pass.

**Exit test.** Require Kani to reach all four combinations of incoming and
outgoing carry, including the exact boundary above. Repeat for borrow.
The Rust OR edit must fail the arithmetic assertion. Excluding incoming
carry must fail the domain check. Dropping the equation must fail the
postcondition check even with correct Rust. Replacing the whole assertion
with `true` must fail the gate if the arithmetic assertion can no longer
detect the faulty Rust. An equivalent refactor is a positive control.

## 2. Make missing and unreachable checks fail CI

Add a small reviewed inventory under `proofs/`, starting with the pilot.
Give each advertised guarantee a stable name, Rust entry point if any,
domain, observable outputs, configuration, checker targets, assumptions,
required cases and deliberate faults it must detect. Group supporting lemmas
under their top-level claims. Generate the scope table in the proof guide
from this inventory. Report four kinds of evidence separately.

| Evidence | What can be claimed |
| --- | --- |
| Production Rust | The named function body meets the contract for the stated inputs, configurations and bounds |
| Conditional Rust | The named body meets the contract given listed substitutions, axioms or unproved caller obligations |
| Mathematical model | The theorem holds for the model. Record any constants imported from Rust |
| Test or comparison | The specified cases agreed. State when a finite domain was exhausted |

At `e93fc21`, the runner discovered Lean files by glob. Removing
one of the 134 files could silently remove its claims from the run.
Compare expected targets against **what actually ran** on this revision.
Use expanded harness names per feature set, checked Verus roots and functions,
Lean declaration names and types, named Z3 obligations, and required const
checks and tests. Reject missing or duplicate targets, empty runs, unknown
solver results, missing reports, timeouts and skipped required cases. Compare
against the base inventory so deleting a claim and its check in one change
requires review. A total count alone permits one proof to replace another.
Test the runner by removing a harness, disconnecting a Verus module and
deleting a Lean theorem while leaving its file in place.

For each Rust claim, follow the compiled call from the harness to the
production symbol. Check module paths, feature flags, macro expansions
and `cfg(kani)` or `cfg(verus_keep_ghost)` substitutions. Require review of
any difference in executable code. Track every assumption, stub and axiom
with its exact statement, justification and dependent claims. Reject new
unlisted trust and invalidate dependent claims when supporting evidence fails.

The original guide had drifted. The [candidate harness](../crates/numkit/src/fixed/scaled/proofs.rs)
uses `i64::MIN + 77` and budgets 17, 29, 39 and 77. The guide described
`+39` and budgets 29 and 39. The [BID harness](../crates/numkit/src/proofs/interchange.rs)
also includes Bid96. Reconcile the intended domains before recording them.

For each top-level claim, require evidence that the premises and each
promised case can actually occur.

* **Kani.** Put named `kani::cover!` checks after assumptions and at the
  relevant results. Require each to be satisfied in the report, regardless
  of process exit status. Cover success and rejection, both signs, each
  rounding mode, ties of both parities and overflow where applicable.
  Record unwinding bounds and reject unwinding failures.
* **Verus.** Derive preconditions from caller inputs. Supply concrete valid
  inputs and prove the returned fields and flags. For example, supplement
  the implications in [the layout examples](limb_layouts.rs) by calling
  `decimal32` with positive `99999985`, exponent zero and HalfDown. Prove
  coefficients 9999998 and 9999999 without and with a tail, exponent one
  and mask 288. Also require an injected false assertion at a reachable
  point to fail.
* **Lean.** Check the expected theorem type and its transitive axioms.
  Reject proof holes and unreviewed axioms. Track the native evaluation
  used in [Gamma](Gamma.lean) and [Gaussian](Gaussian.lean). Construct
  witnesses for conditional claims and show that the intended callers
  supply the hypotheses. Keep handwritten models separate until a checked
  correspondence exists.
* **Z3.** Retain the premise SAT and counterexample UNSAT checks. Also ask
  for witnesses in each intended case, using the actual integer or bit-vector
  domain when the theorem uses a real relaxation. Check that an incorrect
  output violates the relation. For unconditional identities, check the
  identity directly and mutate one operand.

## 3. Close the most consequential gaps in order

1. **Rounding.** Connect [Lean's nearest](Rounding.lean) to
   [production rounding](../crates/numkit/src/midpoint.rs) through a six-entry decision
   table. For every proper remainder, prove in Lean that the increment
   depends only on quotient parity and comparison to half. Have Lean
   export the proved table. Regenerate it in CI and use [Kani](../crates/numkit/src/proofs.rs)
   to check the real HalfEven decision against all entries for every
   last digit and both signs. Keep the independent Verus proof that
   `round_parts` computes those inputs correctly and handles exact results
   and overflow. Record the table serialization and interpretation as a
   trust boundary. Flip HalfEven parity, discard the sticky bit at a tie,
   and change the [wide cutoff](../crates/numkit/src/bounded/limbs.rs) from `n > 154`
   to `n >= 154`.
   The last change loses the exact tie at `5 × 10^153`. Require the
   corresponding proof to reject each edit. Check value, sign, exponent
   and the complete status mask wherever returned.
2. **Tables and trusted code.** Map the five [layout axioms](limb_layouts.rs)
   to [entries_are_sound](../crates/numkit/src/interchange/kernel/layout/tests.rs) and
   the six standard-library assumptions to [their Kani harnesses](../crates/numkit/src/limbs/steps.rs).
   Make those checks and the [reciprocal const checks](../crates/numkit/src/interchange/reciprocal.rs)
   required dependencies. Audit `external_body`, especially [check(ok)](../crates/numkit/src/limbs/cuts.rs).
   Prefer proving a predicate on the actual compiled table or checking a
   certificate tied to every entry. Until then, retain the assumptions in
   the claim. A separate test cannot discharge a Verus axiom.
3. **Decimal128 division.** The [Verus root](rounding.rs) substitutes
   [a counting loop](dispatch.rs) for [production compact_digits](../crates/numkit/src/bounded/compact.rs).
   Verify the production helper directly if possible. Otherwise check that
   the Kani guarantee implies the exact Verus operand predicate, including
   power-table bounds. Do the same for the [U512 representation](../crates/numkit/src/proofs/wide.rs).
   If either correspondence remains manual, keep the result conditional.
   Require [complete](dispatch.rs) to reject a version of `quotient`
   that always returns `None`. Then prove the [outer dispatch](../crates/numkit/src/interchange/mod.rs)
   selects the right path on each target. Keep fallback, encoding and flag
   propagation outside the public claim until each is connected.
4. **Runtime scales and remaining models.** Connect [unsigned scaling](../crates/numkit/src/bounded/scaled.rs)
   to [signed narrowing and retry](../crates/numkit/src/fixed/scaled.rs), including fast
   paths, error precedence and retry from the original input. Use
   [the retry bound](FixedWidths.lean) as a model until the Rust call
   satisfies its hypotheses. For remaining Lean and Z3 models, prioritize
   shared kernels with many callers. Use generated constants, exhaustive
   finite comparisons or differential tests where direct proof is infeasible.
   State exactly which part each comparison covers.

## 4. Run the checks as a merge requirement

Extend [tools/prove.sh](../tools/prove.sh) and [the proof workflow](../.github/workflows/proofs.yml)
to give one required result for the revision under review. Include the
seven Python scripts currently split between the [coefficient](../.github/workflows/coeff.yml)
and [radix](../.github/workflows/radix.yml) workflows, plus the supporting
Rust tests. Run Kani with and without `alloc` on pull requests, in parallel
jobs if needed. Expect the radix harness only with `alloc`. Include changes
to proof tooling, manifests and feature configuration in the triggers.

Run a clean baseline first. In isolated copies apply one deliberate fault at
a time. Require the named assertion, contract, coverage or inventory check
to reject it. A patch that no longer applies, build error, unrelated failure
or solver timeout is an invalid experiment and must block the gate. Keep the
pilot and affected faults on pull requests. Run the full set on main and
before release. Publish the failing inputs and the specific claims affected.

Start by enforcing this for the pilot. Mark remaining claims as awaiting
audit and prevent new claims from bypassing the gate. Promote a claim only
when the intended domain is covered, the result is independently specified,
its dependencies ran and its deliberate faults were detected. Mutation
checks demonstrate sensitivity to those faults. The universal guarantee
comes from the proof within its recorded scope.
