// Written for solidcorex. Apache-2.0.
//! A shape's smooth seams counted (PF7701, [`crate::case::Expect::seams`]): its curve edges
//! proved G2 (one tangent plane and one curvature across) with no crease above [`CREASE`]
//! witnessed on them. Each is asked of [`scx_bodyq::join`] at the tolerances SolidCraft asks it
//! at, and has to be proved a seam or a crease; one that is neither fails the expectation.
//!
//! This is stricter than what the view leaves out: a crease of less than half a degree can pass
//! as G2 too, and SolidCraft then hides it. Here it is a crease.

use scx_bodyq::{JoinTolerances, join};
use scx_brep::{Brep, Edge, EdgeShape};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};

/// SolidCraft's angle for a smooth join, half a degree (radians): what shading does not show.
/// The curvatures may differ by as much over the edge's length.
const ANGLE: f64 = 0.5 * core::f64::consts::PI / 180.0;

/// The least angle that is read as a crease (radians), SolidCraft's: far above the rounding of
/// a proved angle.
const CREASE: f64 = 1e-9;

/// Why `body` does not have `want` smooth seams and creases everywhere else, or `None`.
pub(super) fn unmet(body: &Brep, want: usize, stop: &Stop) -> Option<String> {
    let mut seams = 0_usize;
    let mut unread: Vec<String> = Vec::new();
    for e in body.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        match smooth(body, e, stop) {
            Ok(true) => seams += 1,
            Ok(false) => {}
            Err(why) => {
                let p = curve.point(interval.mid());
                unread.push(format!("({:.3}, {:.3}, {:.3}) {why}", p.x, p.y, p.z));
            }
        }
    }
    if let Some(first) = unread.first() {
        return Some(format!(
            "seams: {} edges proved neither smooth nor a crease, the first at {first}",
            unread.len()
        ));
    }
    (seams != want).then(|| format!("seams: {seams} smooth, expected {want}"))
}

/// Whether the edge `e` is proved smooth (`true`) or a crease (`false`); else why neither.
fn smooth(body: &Brep, e: Edge<'_>, stop: &Stop) -> Result<bool, String> {
    let budget = &mut Budget::unlimited();
    let acc = RelAccuracy::new(1e-9).map_err(|e| e.to_string())?;
    let length = scx_mass::edge_length(e, acc, budget, stop)
        .map_err(|e| e.to_string())?
        .value;
    let tol = JoinTolerances {
        gap: body.resolution().zone(),
        angle: ANGLE,
        curvature: ANGLE / length,
    };
    let j = join(body, e.id(), &tol, budget, stop).map_err(|e| e.to_string())?;
    // a crease under the smooth angle can be both: here it is a crease (module docs)
    if j.crease(CREASE) {
        Ok(false)
    } else if j.smooth() {
        Ok(true)
    } else {
        Err(format!("is read as {j:?}"))
    }
}
