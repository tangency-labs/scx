// Written for solidcorex. Apache-2.0.
//! A straight edge that would touch a round wall just past the wall's end (PF13623).
//!
//! A shoulder goes over into an arc that turns off it by a small angle `a`: the arc's cylinder, carried
//! on past the arc's end, dips under the shoulder and comes back up `2 r a` further on, `r a^2 / 2` deep
//! between. Another body's edge that lies on the shoulder and runs into the arc crosses the cylinder
//! at both places. Where the dip is no deeper than the resolution the edge is read as touching the cylinder
//! once, in the middle, `r a` past the arc's end. That is off the face, so the edge had no contact with
//! the arc at all, and the two arcs' section, which ends on this edge, ended at no point
//! (`Defect(LooseSection)`: a radius of 3 and angles from 3.7e-6 to 2.6e-3).
//!
//! The section of the edge's own flat wall with the arc does not have that gap: where the touch is past
//! the arc's end it is given along that end (`scx_ssi::analytic`, the plane section's tangent line). The
//! edge lies in the flat wall, so it meets the arc where that section does ([`met_at`]).

use scx_brep::{Edge, Face, FaceId};
use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_ssi::analytic::{Intersection, Rims};
use scx_surface::{Closed, Cylinder, Surface};

use crate::error::BooleanError;
use crate::geom::{Operands, Side};
use crate::reading::Readings;
use crate::seam_strip::pay;

/// The parameters at which the straight edge `ed` of `side`, on `line` over `interval`, meets the round
/// wall `other`, read as `wall` over `over`, where it passes the wall's cylinder within `reach` of touching
/// it: the places the sections of the edge's flat walls with `other` run through, by the closed form
/// stage 4 asks. For an edge that has no contact with the wall otherwise.
///
/// Empty for an edge that is no such near touch, that has no flat wall, or whose flat walls'
/// sections are no lines or none that the edge runs through. Empty too where two flat walls each give
/// it places (a wedge too thin to tell its sides apart along the cylinder): neither is then known to be the edge's.
///
/// # Errors
///
/// [`Operands::closed_form`]'s and [`Readings::of`]'s; the budget spent or a stop asked.
// perf: a few products for a straight edge and a round wall with no contact; the closed form of each
// flat wall of the edge only where the edge passes within the reach of touching.
pub(crate) fn met_at(
    ops: Operands<'_>,
    (side, ed): (Side, Edge<'_>),
    (line, interval): (&Line, Extent1d),
    other: Face<'_>,
    (wall, over): (&Cylinder, &Extent2d),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<f64>, BooleanError> {
    if !nearly_touches(line, wall, reach) {
        return Ok(Vec::new());
    }
    let read = &mut Readings::default();
    let wall = Surface::Cylinder(*wall);
    let (mut at, mut from): (Vec<f64>, Option<FaceId>) = (Vec::new(), None);
    for (i, fin) in ed.fins().enumerate() {
        pay(i, budget, stop)?;
        let Some(flat) = ops.of(side).face(fin.face) else {
            continue;
        };
        let read = read.of(ops, side, flat, budget, stop)?;
        let (own, own_over) = match (read, flat.uv_box()) {
            (Some(r), _) => (r.surface(), *r.over()),
            (None, Some(over)) => (flat.surface(), over),
            (None, None) => continue,
        };
        if !matches!(own, Surface::Plane(_)) {
            continue;
        }
        // in stage 4's order: the first operand's wall first
        let (pair, extents, [p, q]) = match side {
            Side::A => ([own, &wall], [&own_over, over], [flat, other]),
            Side::B => ([&wall, own], [over, &own_over], [other, flat]),
        };
        let met = ops.closed_form(pair, extents, p.accuracy(), q.accuracy(), Rims::default())?;
        let Closed::Solved(Intersection::Pieces { curves, .. }) = met else {
            continue;
        };
        // a cylinder's plane section has two lines at most
        let mut here = Vec::new();
        for (i, c) in curves.iter().enumerate() {
            pay(i, budget, stop)?;
            if let Curve::Line(l) = &c.curve
                && let Some(t) = through((line, interval), (l, c.span), reach)
            {
                here.push(t);
            }
        }
        // an edge inside one face has that face on both sides
        if here.is_empty() || from == Some(fin.face) {
            continue;
        }
        if from.is_some() {
            return Ok(Vec::new());
        }
        (at, from) = (here, Some(fin.face));
    }
    Ok(at)
}

/// Whether `line` passes the cylinder `wall` as near touching it as twice `reach`, from either side: only
/// which edges are asked further hangs on it, never the answer.
fn nearly_touches(line: &Line, wall: &Cylinder, reach: f64) -> bool {
    let across = line.direction().cross(wall.frame().z().as_vec());
    let off = (line.origin() - wall.frame().origin()).dot(across).abs() / across.length();
    // no number where the two run along each other, and then false
    (off - wall.radius().mm()).abs() <= 2.0 * reach
}

/// The parameter inside `interval` at which `line` comes nearest the line `to` over `span`, where they
/// come within `reach` of each other there; a place past the end of `span` by no more than that counts.
fn through(
    (line, interval): (&Line, Extent1d),
    (to, span): (&Line, Extent1d),
    reach: f64,
) -> Option<f64> {
    let (d, e) = (line.direction(), to.direction());
    let (n, w) = (d.cross(e), to.origin() - line.origin());
    // no number where the two run along each other, and no span holds that
    let t = w.cross(e).dot(n) / n.dot(n);
    let s = w.cross(d).dot(n) / n.dot(n);
    (interval.contains_value(t, 0.0)
        && span.contains_value(s, reach / e.length())
        && line.point(t).distance(to.point(s)) <= reach)
        .then_some(t)
}

#[cfg(test)]
#[path = "touch_past_end_tests.rs"]
mod tests;
