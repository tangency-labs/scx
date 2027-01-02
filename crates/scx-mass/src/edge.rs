// Written for solidcorex. Apache-2.0.
//! An edge's length: `∫ |C'(t)| dt` over its interval by the 7-point Kronrod rule, split at
//! a NURBS curve's knots, each piece held to a tenth of the accuracy against the larger of
//! its own length and its share of the edge's box.
//!
//! The pin's edge properties also integrate a tube of a given cross-section about the
//! curve (`edge_properties`' tube terms); no caller here asks for those, so they are not
//! ported.

use scx_brep::{Edge, EdgeShape, Entity};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_nurbs::Approach;

use crate::error::{MassDefect, MassError, MassUnsupported};
use crate::face::{FIRST_WORK, fail, reachable};
use crate::kronrod::{self, K7, Meter, Tol};
use crate::narrow::{self, Reading};
use crate::patch::short_of;
use crate::rounding::larger;
use crate::spec::{Estimate, RelAccuracy};

/// The edge's length; zero for a collapsed edge.
///
/// # Errors
///
/// [`MassUnsupported::NoBox`] for an edge with no box; the budget, the stop flag and the
/// integrator's defects.
pub fn edge_length(
    edge: Edge<'_>,
    accuracy: RelAccuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Estimate, MassError> {
    let at = Entity::from(edge.id());
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(Estimate {
            value: 0.0,
            error: 0.0,
            reached: true,
            edges: 0.0,
            gaps_proved: true,
            rounding_estimated: false,
            area_owed: None,
            owed: None,
        });
    };
    let bbox = edge
        .bounding_box()
        .ok_or(MassError::Unsupported(MassUnsupported::NoBox { at }))?;
    let size = bbox.max_length();
    // As a face's: the coordinates' rounding is what a piece cannot be held below.
    let noise = reachable(bbox.min(), bbox.max(), size);
    let (lo, hi) = (interval.min(), interval.max());
    let mut ends = vec![lo];
    if let Curve::Nurbs(n) = curve {
        for &k in n.knots() {
            if lo < k && k < hi && ends.last().is_some_and(|&l| l < k) {
                ends.push(k);
            }
        }
    }
    ends.push(hi);
    let mut meter = Meter::new(budget, stop);
    let width = hi - lo;
    let run = |held: f64, meter: &mut Meter<'_>| -> Result<(f64, f64), MassError> {
        let (mut value, mut error) = ([0.0], [0.0]);
        let (mut floors, mut counted) = (0.0, false);
        narrow::pay_edge(curve, ends.len(), meter).map_err(|f| fail(at, f))?;
        for w in ends.windows(2) {
            let [a, b] = *w else { continue };
            // Where the edge's own parameter has too few floats, its piece counted from `a`; what
            // is lost where it is read as it is goes into the error ([`narrow`]).
            let share = held / ends.len() as f64;
            let own = narrow::edge(curve, (a, b), (size, share), meter).map_err(|f| fail(at, f))?;
            let (curve, a, b) = match &own {
                Reading::Counted(c) => {
                    counted = true;
                    (c, 0.0, b - a)
                }
                Reading::AsIs(lost) => {
                    let [e] = &mut error;
                    *e += lost * size;
                    (curve, a, b)
                }
            };
            let floor = [size * own.floor((b - a) / width, 1.0 / ends.len() as f64)];
            floors += floor[0];
            let tol = Tol {
                accuracy: held,
                floor: &floor,
                within_rounding: false,
                noise: None,
                travel: None,
            };
            kronrod::integrate(
                &[&K7],
                (a, b),
                tol,
                &mut value,
                &mut error,
                meter,
                |t, out, _| {
                    let [d] = curve.jet::<1>(short_of(t, a, b), Approach::Above).d;
                    if let Some(v) = out.value.first_mut() {
                        *v = d.length();
                    }
                    Ok(())
                },
            )
            .map_err(|f| fail(at, f))?;
        }
        let ([value], [error]) = (value, error);
        // Beside a span so short the wire can all but stop at a knot, where the two rules may agree by
        // more than they are right by: 9.5e-10 off with 6.7e-10 stated, of 21.2 asked to 1e-9. So no
        // less is stated than every piece was held to: within the accuracy where the box is no larger than the
        // length, else [`Estimate::reached`] tells.
        let least = if counted {
            held * (value + floors)
        } else {
            0.0
        };
        Ok((value, larger(error, least)))
    };
    // As a face's ([`crate::face::integrate`]): where the coordinates' rounding is above
    // the accuracy, a first attempt on fewer pieces, then one held to the rounding.
    let held = accuracy.get() / 10.0;
    let (value, error, owed) = if noise <= held {
        let (v, e) = run(held, &mut meter)?;
        (v, e, None)
    } else {
        meter.allow(Some(FIRST_WORK));
        let first = run(held, &mut meter);
        meter.allow(None);
        match first {
            // Owed::ScxRetry (PF1222): scx's own retry, which the pin does not have (it holds
            // each piece to the curve's scale up front): the bounded first attempt gave up
            // with StepControl and the edge is integrated again held to the rounding. Kept:
            // as a face's (`crate::face::integrate`), deciding it up front loosens the stated
            // error where the first attempt meets the accuracy.
            Err(MassError::Defect(MassDefect::StepControl { .. })) => {
                let (v, e) = run(noise, &mut meter)?;
                (v, e + noise * size, Some(Owed::ScxRetry))
            }
            done => {
                let (v, e) = done?;
                (v, e, None)
            }
        }
    };
    Ok(Estimate {
        value,
        error,
        reached: accuracy.holds(value, error),
        edges: 0.0,
        gaps_proved: true,
        rounding_estimated: false,
        area_owed: None,
        owed,
    })
}
