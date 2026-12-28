# Maximum error of a polynomial approximation

Use [`target.uniform_error_bounds(&candidate, a..=b, steps)`](../../crates/numkit/src/polynomial/rational/sturm/uniform.rs)
to bound the largest absolute difference between two supplied polynomials
with rational coefficients. The result is a closed range of rational
numbers enclosing that maximum. This answers how well this candidate
approximates this target. Minimax optimality would require a separate
argument about all competing candidates.

For example, taking the candidate x for x³ on [0,1] gives the initial
range [3/8, 7/16]. The maximum occurs at 1/√3 and equals 2/(3√3).
Twenty bisections reduce the uncertainty to 2⁻²⁴. The same bounds
apply after translating both polynomials and the domain by 10²⁰.

## Initial bound

Substitute x = (a+b)/2 + t(b−a)/2 into the difference to get f(t) on
[−1,1]. This also handles a singleton domain, when f is constant.
Evaluate |f| at −1, 0 and 1 for a lower bound L. Expand f in the
first-kind Chebyshev basis with a full constant term. The sum U of
the coefficient magnitudes bounds |f| since |Tₖ(t)| ≤ 1.

For the cubic above, the expansion of x−x³ after substitution is
3/16 + T₁/32 − 3T₂/16 − T₃/32. Exactly translating before the basis
conversion avoids factors proportional to the offset in the bound.
A single Chebyshev term is an example where L = U already.

## Refinement by level tests

When L < U, set E = (L+U)/2. Both endpoint magnitudes are strictly
below E. By continuity, max |f| ≥ E exactly when f−E or f+E has a
root in (−1,1). An exact signed Sturm chain detects even tangencies
as well as crossings. At the endpoints the polynomial is nonzero,
so any common factor shared with the derivative can be divided out
of the chain without changing either variation count. A contact
raises L to E. Absence of both contacts lowers U to E. Each step
halves U−L, even if the true maximum equals the trial level.

Let D be the least common multiple of the power coefficient denominators
of f. Chebyshev conversion uses at most one division by two per Horner
step. For degree n and budget s, scaling every level by D·2ⁿ⁺ˢ makes
all trial levels integers. Positive rescaling preserves the Sturm
signs. The derivative of D·f is reused for both signs and every level.

## Work limits

Each input degree is at most 16. Reduced numerator and denominator
magnitudes of input coefficients and endpoints take at most 256 bits.
The bisection budget is at most 128. A reversed interval gives
`Invalid`. A limit violation gives `Range`.

Zero steps or L = U return the initial bounds directly. For refinement,
D and each coefficient of D·f must fit in 1,024 bits. Each monomial
has nonnegative Chebyshev coefficients summing to one. Thus D·U is
at most the sum of magnitudes of the coefficients of D·f. Including
the level shift, each scaled coefficient takes at most 1,173 bits
from at most 18 such terms and 144 additional binary places.
This limits inputs to the remainder sequence. The initial change of
variables and the remainders themselves can use larger integers.

Centering and basis conversion cost O(n²) rational operations. At most
2s Sturm chains are built, one at a time. Each takes O(n²) integer
operations including gcds and stores O(n²) integers. Bit costs vary
substantially with coefficient lengths and common factors.

## Degree-16 cost sample

The [dense regression](../../crates/numkit/tests/uniform_error_bounds.rs)
uses f = (1−x²)g(x) on [−1,1] with candidate zero. The same degree-14
factor is tested with small coefficients and with each descending
coefficient cᵢ replaced by cᵢ(2⁵⁹+137i)+1 (i starts at zero).
The table counts all signed chains, including the second sign when
needed. The bit columns give the largest magnitude in a returned
pseudo-remainder before dividing by content and in the stored chains
after reduction. They exclude temporary products within each division.

| Input bits | Steps | Chains | Raw bits | Stored bits | Median ms | Range ms |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 5 | 32 | 53 | 2,122 | 741 | 13.49 | 12.77–14.61 |
| 5 | 128 | 198 | 5,674 | 1,990 | 102.17 | 83.15–107.11 |
| 64 | 32 | 53 | 6,941 | 2,388 | 116.17 | 102.61–125.47 |
| 64 | 128 | 206 | 10,493 | 3,636 | 599.11 | 535.64–627.34 |

A separate integer implementation tracked the bit lengths. Isolating
all roots of f′ with SymPy to width 2⁻³⁶⁰ verified the resulting bounds.
Wall times include the complete call on prebuilt polynomials, five runs
after one warm-up on a shared AMD EPYC 9V74 runner pinned to one logical
CPU with Rust 1.94.0 in release mode. These samples illustrate coefficient
growth and timing variation. They provide no worst-case time guarantee.
