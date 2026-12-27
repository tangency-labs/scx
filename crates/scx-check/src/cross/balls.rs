// Written for solidcorex. Apache-2.0.
//! Two ball faces that a plane square to the line of their centres parts (row `PF8798`; the
//! `cross` module doc, "Two balls side by side").
//!
//! **The reading.** Let `d` be the unit vector from the first ball's centre to the second's. A
//! face is a closed part of its ball, so its height along `d` is greatest and least either on its
//! boundary or where the ball's own height is stationary: at the ball's two ends `c + r d` and
//! `c - r d`. The boundary lies on the images of the face's trims, each within its use's proved
//! bound ([`trim_bound_charged`]) of the edge's curve, and the curves' heights are read in closed
//! form or by their hulls ([`AxialRange`]). An end of the ball counts unless the face is proved not
//! to hold it. Where one face's heights end further below the other's than the pair's allowance,
//! every two points of the two faces are further apart than that: no crossing.
//!
//! What is not proved is not told, and the pair is asked as before: balls with one centre have no
//! line, and faces that lie side by side across it have heights in common.
//!
//! **Why before the closed form.** Two balls of one size whose centres are `e` apart meet in a
//! circle of nearly their own radius, midway. The corner balls of a cube of side `s` rounded by `r`
//! have `e = s - 2 r`, and each one's rims end `e / 2` short of that circle all along it: the search
//! that clears the circle of the rims works in steps of that size, `1 / e` of them. The heights part
//! the faces at once, at any `e` past the allowance.

use scx_brep::{EdgeShape, Face, Use, UvSide};
use scx_curve::AxialRange;
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Point3, UnitVec3};
use scx_surface::{Sphere, Surface};

use super::{Halt, WITHIN};
use crate::gaps::{allowance, trim_bound_charged};

/// Rounding of a height read from coordinates of size one: a few products and sums of doubles, as
/// `apart_across_meridian` takes it.
pub(super) const ROUND: f64 = 64.0 * f64::EPSILON;

/// Whether the ball faces `faces` are proved further apart than `allowed` along the line of their
/// balls' centres (module doc); `size` is the largest coordinate the body reaches. `Ok(false)` for
/// any other pair of faces and where it is not proved.
// perf: PF8798: a pair of ball faces with no edge in common pays for the height range of each edge
// of the two, in place of the search along the circle the balls meet in where that parts them. Only
// a gap the trims' allowances could close pays for their lifts too.
pub(super) fn apart(
    faces: [Face<'_>; 2],
    (allowed, zone, size): (f64, f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    let [Surface::Sphere(a), Surface::Sphere(b)] = faces.map(Face::surface) else {
        return Ok(false);
    };
    let Some(d) = (b.frame().origin() - a.frame().origin()).normalized() else {
        return Ok(false);
    };
    stop.check().map_err(|_| Halt::Cancelled)?;
    let from = a.frame().origin();
    let [fa, fb] = faces;
    let (Some([a_lo, a_hi]), Some([b_lo, b_hi])) = (
        range(fa, a, (from, d), (allowed, zone, size)),
        range(fb, b, (from, d), (allowed, zone, size)),
    ) else {
        return Ok(false);
    };
    // what is left of the gap for the two faces' trims to lie off the curves read
    let room = (b_lo - a_hi).max(a_lo - b_hi) - allowed;
    if room.is_nan() || room <= 0.0 {
        return Ok(false);
    }
    let given = faces.map(|f| f.uses().fold(0.0f64, |m, u| m.max(stated(u, zone))));
    if given[0] + given[1] < room {
        return Ok(true);
    }
    let mut off = [0.0f64; 2];
    for (face, off) in faces.into_iter().zip(&mut off) {
        for u in face.uses() {
            stop.check().map_err(|_| Halt::Cancelled)?;
            let records = [u.bound(), u.edge().accuracy()];
            let Some(lift) = trim_bound_charged(u, records, zone, budget) else {
                return Ok(false);
            };
            *off = off.max(lift);
        }
    }
    Ok(off[0] + off[1] < room)
}

/// How far `u`'s trim lies from its edge's curve at most, by what is stated of it: its allowance, or
/// a record where one is larger. [`trim_bound_charged`] is never more.
fn stated(u: Use<'_>, zone: f64) -> f64 {
    [u.bound(), u.edge().accuracy()]
        .into_iter()
        .flatten()
        .fold(allowance(u, zone), |m, r| m.max(r.acc.length().mm()))
}

/// Heights along `d` from `from` holding the curves of `face`'s edges and each end of `ball` that is
/// not proved off the face, rounded outward. `None` where they are not proved.
fn range(
    face: Face<'_>,
    ball: &Sphere,
    (from, d): (Point3, UnitVec3),
    (allowed, zone, size): (f64, f64, f64),
) -> Option<[f64; 2]> {
    let tol = allowed * WITHIN;
    let mut met = AxialRange::new(from, d, tol)?;
    for u in face.uses() {
        let e = u.edge();
        match e.shape() {
            EdgeShape::Curve { curve, interval } => met.add(curve, *interval)?,
            EdgeShape::Collapsed => met.add_point(e.start().point())?,
        }
    }
    let (centre, up) = (ball.frame().origin(), ball.frame().z().as_vec());
    for way in [1.0, -1.0] {
        let end = centre + d.as_vec() * (way * ball.radius().mm());
        // At a pole the angle round it says nothing, so an end there counts.
        let at_pole = (end - centre).cross(up).length() <= zone;
        let at = ball.invert(end, None).foot().at;
        if at_pole || face.contains_uv(at) != Some(UvSide::Outside) {
            met.add_point(end)?;
        }
    }
    let pad = tol + ROUND * (size + ball.radius().mm());
    let x = met.extent()?;
    (x.within_tolerance && pad.is_finite()).then_some([x.range[0] - pad, x.range[1] + pad])
}
