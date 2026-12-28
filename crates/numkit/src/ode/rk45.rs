//! Dormand–Prince 5(4) with a reusable endpoint derivative.

use super::{
    Options, Solution,
    embedded::{
        Node::{self, At, End},
        Pair, Row,
    },
};
use crate::{Context, ConversionError, Decimal};

/// Stages 2 through 7. The last row also advances the accepted state.
const STAGES: [(Node, Row); 6] = [
    (At(0), (&[1], 5)),
    (At(1), (&[3, 9], 40)),
    (At(2), (&[44, -168, 160], 45)),
    (At(3), (&[19372, -76080, 64448, -1908], 6561)),
    (End, (&[477901, -1806240, 1495424, 46746, -45927], 167904)),
    (End, (&[12985, 0, 64000, 92750, -45927, 18656], 142464)),
];

/// Fifth-order weights minus the embedded fourth-order weights.
const DIFFERENCE: Row = (
    &[26341, 0, -90880, 790230, -1086939, 895488, -534240],
    21369600,
);

/// Integrate a smooth nonstiff decimal initial value problem with
/// Dormand–Prince 5(4). The callback and [`Options`] match [`super::solve`].
/// Use the fifth-order state and estimate its local error from the
/// difference with the fourth-order formula. The estimate can miss
/// rapid variation, arithmetic rounding and accumulated global error.
///
/// Reject a scaled ratio above one and halve the step. After accepting
/// a step, double its magnitude if the ratio is at most 1/32. The two
/// endpoint evaluations generally see different states. Reuse only
/// the last derivative on acceptance. A retry retains the starting
/// derivative. For K completed trials there are 1 + 6K evaluations
/// when K > 0 and none otherwise.
///
/// ```
/// use numkit::{Decimal as D, ode};
/// let options = ode::Options {
///     precision: 24,
///     initial_step: D::ONE,
///     absolute_tolerance: D::new(1, 8),
///     relative_tolerance: D::ZERO,
///     max_attempts: 100,
/// };
/// let r = ode::solve_rk45(D::ZERO, D::ONE, &[D::ONE], &options, |_, _, y, out| {
///     out.clone_from_slice(y);
///     Ok(())
/// })?;
/// assert_eq!(r.stop, ode::Stop::Reached);
/// assert_eq!(r.evaluations, 1 + 6 * (r.accepted + r.rejected));
/// # Ok::<(), numkit::ConversionError>(())
/// ```
///
/// # Errors
///
/// As for [`super::solve`]. The exact weighted numerators of the stage
/// and error increments must fit the decimal exponent range and their
/// nonzero products must span at most 12,288 digits. Excess work gives
/// [`ConversionError::Range`]. Callback errors propagate.
pub fn solve_rk45(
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
    pair().integrate(start, end, initial, options, derivative, ())
}

/// Dormand–Prince settings shared with terminal event integration.
pub(super) const fn pair() -> Pair<4> {
    Pair {
        nodes: [(1, 5), (3, 10), (4, 5), (8, 9)],
        stages: &STAGES,
        advance: None,
        difference: DIFFERENCE,
        growth: Decimal::new(3125, 5),
    }
}
