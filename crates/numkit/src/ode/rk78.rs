//! Fehlberg's thirteen-stage embedded 8(7) formula.

use super::{
    Options, Solution,
    embedded::{
        Node::{self, At, End, Start},
        Pair, Row,
    },
};
use crate::{Context, ConversionError, Decimal};

/// Stages 2 through 13 in evaluation order. Node indices refer
/// to the sorted, distinct interior fractions in the solver below.
const STAGES: [(Node, Row); 12] = [
    (At(0), (&[2], 27)),
    (At(1), (&[1, 3], 36)),
    (At(2), (&[1, 0, 3], 24)),
    (At(4), (&[20, 0, -75, 75], 48)),
    (At(5), (&[1, 0, 0, 5, 4], 20)),
    (At(7), (&[-25, 0, 0, 125, -260, 250], 108)),
    (At(2), (&[93, 0, 0, 0, 244, -200, 13], 900)),
    (At(6), (&[180, 0, 0, -795, 1408, -1070, 67, 270], 90)),
    (
        At(3),
        (&[-455, 0, 0, 115, -3904, 3110, -171, 1530, -45], 540),
    ),
    (
        End,
        (
            &[2383, 0, 0, -8525, 17984, -15050, 2133, 2250, 1125, 1800],
            4100,
        ),
    ),
    (Start, (&[3, 0, 0, 0, 0, -30, -3, -15, 15, 30, 0], 205)),
    (
        End,
        (
            &[
                -1777, 0, 0, -8525, 17984, -14450, 2193, 2550, 825, 1200, 0, 4100,
            ],
            4100,
        ),
    ),
];

/// The eighth-order update uses the last two slopes.
const ADVANCE: Row = (&[0, 0, 0, 0, 0, 272, 216, 216, 27, 27, 0, 41, 41], 840);

/// The seventh-order formula substitutes slopes 1 and 11 for 12 and 13.
const DIFFERENCE: Row = (&[-41, 0, 0, 0, 0, 0, 0, 0, 0, 0, -41, 41, 41], 840);

/// Integrate a smooth nonstiff system with Fehlberg 8(7), accepting
/// the eighth-order state. Inputs and results match [`super::solve`].
///
/// **For derivatives depending only on time, the estimated error is
/// always zero.** Use independent quadrature or call the solver on
/// short successive subintervals and repeat with finer spacing.
/// The embedded difference can miss rapid variation, rounding and
/// accumulated error in other systems too.
///
/// Stage times repeat and can move backward within a forward trial.
/// The derivative must depend only on the supplied time and state.
/// A fresh trial takes 13 calls and a retry takes 12, reusing only the
/// initial derivative. Reject and halve for a scaled ratio above one.
/// Double the next magnitude after a ratio at most 1/256.
///
/// ```
/// use numkit::{Decimal as D, ode};
/// let options = ode::Options {
///     precision: 28,
///     initial_step: D::ONE,
///     absolute_tolerance: D::new(1, 12),
///     relative_tolerance: D::ZERO,
///     max_attempts: 100,
/// };
/// let r = ode::solve_rk78(D::ZERO, D::ONE, &[D::ONE], &options, |_, _, y, out| {
///     out.clone_from_slice(y);
///     Ok(())
/// })?;
/// assert_eq!(r.stop, ode::Stop::Reached);
/// assert_eq!(r.evaluations, 13 * r.accepted + 12 * r.rejected);
/// # Ok::<(), numkit::ConversionError>(())
/// ```
///
/// # Errors
///
/// As for [`super::solve_rk45`], including the 12,288-place span
/// limit on nonzero integer-weighted products per row and component.
pub fn solve_rk78(
    start: Decimal,
    end: Decimal,
    initial: &[Decimal],
    options: &Options,
    derivative: impl FnMut(
        &mut Context,
        &Decimal,
        &[Decimal],
        &mut [Decimal],
    ) -> Result<(), ConversionError>,
) -> Result<Solution, ConversionError> {
    Pair {
        nodes: [
            (2, 27),
            (1, 9),
            (1, 6),
            (1, 3),
            (5, 12),
            (1, 2),
            (2, 3),
            (5, 6),
        ],
        stages: &STAGES,
        advance: Some(ADVANCE),
        difference: DIFFERENCE,
        growth: Decimal::new(390625, 8),
    }
    .integrate(start, end, initial, options, derivative, ())
}
