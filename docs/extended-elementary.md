# Elementary functions on extended intervals

The [extended methods](../crates/numkit/src/extended/analytic.rs) enclose
the image of every real point where the function is defined. They use
fixed storage. All 21 bounded endpoint formats support cube roots. The
other methods use the directed kernels of the ten BID and DPD formats.

| Method | Real domain | Limits at missing endpoints or poles |
| --- | --- | --- |
| `try_cbrt`, `try_sinh`, `try_asinh` | All reals | −∞ and +∞ |
| `try_exp`, `try_exp2` | All reals | 0 and +∞ |
| `try_exp_m1` | All reals | −1 and +∞ |
| `try_ln`, `try_log2`, `try_log10` | (0, +∞) | −∞ and +∞ |
| `try_ln_1p` | (−1, +∞) | −∞ and +∞ |
| `try_cosh` | All reals | +∞ on either side |
| `try_tanh` | All reals | −1 and 1 |
| `try_acosh` | [1, +∞) | +∞ on the right |
| `try_atanh` | (−1, 1) | −∞ and +∞ |
| `try_asin`, `try_acos` | [−1, 1] | Both endpoints are ordinary inputs |
| `try_atan` | All reals | −π/2 and π/2 |

Angles are in radians. The image is closed outward, including finite
limits even when no finite input attains them. For example, applying
`try_exp` to (−∞, 0] yields [0, 1] with decoration `Dac`. A missing
bound represents an unbounded set of real points.

## Domains and decorations

An ill-formed or empty operand passes through unchanged. Evaluation on
a fully valid set preserves the input decoration. Discarding any input
point outside the real domain gives `Trv`, including an empty image.
For example, `try_atanh` on [0, 1] gives [0, +∞) and on [1, 2] gives
the empty set. Both results carry `Trv`. A closed domain endpoint
remains in the input, so `try_acosh` on [0, 1] gives the singleton {0}.

## Bounds and evidence

The functions increase on their domains except for `try_acos`, which
decreases, and `try_cosh`, which increases with absolute value. Thus
the lower bound for `try_cosh` is one whenever the input spans zero.
A ray always has unbounded upper image under `try_cosh`, so no finite
endpoint needs evaluation for that bound.

Finite bounds use the same directed rounding and error handling as
[finite intervals](interval-inverse.md). Directed underflow is allowed.
Overflow at a required finite endpoint, even a finite saturation, or an
unresolved rounding returns `ConversionError::Range`. The enclosures
depend on the [scalar kernel error bounds](../SUPPORT.md), which lack a
formal proof.

The [extended tests](../crates/numkit/tests/extended_elementary.rs)
compare valid finite cases to the corresponding `Interval` methods
and check rays, signed zeros, pole neighbors, partial domains and
extremes. The [finite function tests](../crates/numkit/tests/interval_functions.rs)
and [inverse tests](../crates/numkit/tests/interval_inverse.rs) exercise
the underlying directed bounds against reference values.
