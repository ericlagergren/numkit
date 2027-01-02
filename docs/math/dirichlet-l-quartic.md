# Integer Dirichlet L-values for quartic characters

With `special`, [`Context::dirichlet_l_quartic_integer(s, chi)`](../../crates/numkit/src/math/dirichlet/integer/quartic.rs)
takes an `i32` order and an `&[Complex<i8>]` table. List χ(0), …, χ(q−1).
The table may describe any primitive or imprimitive character whose
order divides four. For example χ = [0, 1, i, −i, −1] modulo five
gives L(0, χ) = (3+i)/5.

For 1 ≤ q ≤ 32, require zero on nonunits and one of ±1, ±i on every
unit. Check this alphabet before multiplying any entries. Then check
χ(ab mod q) = χ(a)χ(b) on all q² pairs. A real table uses the
[real integer method](dirichlet-l.md) and gives imaginary part +0.
At s = 1 a principal character gives (+∞, +0) and `DIVISION_BY_ZERO`.

## Signed residue sums

If one unit takes value ±i, the image of the unit group contains all
four phases. Multiplication by that unit permutes the entire group.
Consequently Σχ = (±i) Σχ and both coordinate sums vanish. Each
coordinate has at least one nonzero term, and the supports are disjoint.

Split the table into real and imaginary weights. Apply the
[signed progression sum](dirichlet-l.md#residue-progressions-and-the-pole)
to each coordinate at positive integer orders. The two vanishing sums
allow the common pole at one to be removed separately in each coordinate.
Each nonempty sum has a strict truncation bound, so rounding can use
the one-sided endpoint test. Each coordinate refines independently
under the same working limit as the real character sum. The pair
evaluates at most q progressions per precision level. For nonpositive orders use the
[exact Bernoulli polynomial](dirichlet-l.md#nonpositive-orders)
on each signed table.

Round the signed coordinates in the context mode. Under directed rounding
the rounded result for the conjugate character can differ from the
conjugate of the rounded result. Exact zeros are positive. A nonzero
coordinate rounded to zero retains its sign. Both coordinates contribute
to sticky status and traps are observed through `Context::check`.

## Limits and failures

Orders −32 through 0 use exact rational continuations, with a final
conversion to each decimal. Positive orders through 64 require finite
precision with room for Hurwitz refinement, except at the principal
pole, which works at any precision.
An empty or malformed table in the size budget or a repeating component
in an exact context signals `INVALID_OPERATION`. Excess length, unsupported
order or precision and unresolved rounding signal `INSUFFICIENT_STORAGE`.
Either failure gives two quiet NaNs. Overflow and underflow follow the
usual scalar rules on each component.

## Independent checks

The [generator](../../tools/dirichlet_l_quartic.py) uses python-flint
0.9 to compute 33 [Acb references](../../crates/numkit/tests/dirichlet_l_quartic.txt)
and checks nonpositive orders by exact rational series division.
The [tests](../../crates/numkit/tests/dirichlet_l_quartic.rs) cover all ten
rounding modes, conjugate and induced tables, poles, invalid phases,
exact zeros, signed underflow and sticky flags. Run from the repository root.

```sh
python3 -B tools/dirichlet_l_quartic.py | diff -u crates/numkit/tests/dirichlet_l_quartic.txt -
cargo test --locked -p numkit --features special --test dirichlet_l_quartic --test dirichlet_l_integer
```
