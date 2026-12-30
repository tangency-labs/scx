// Written for solidcorex. Apache-2.0.
//! An edge that ends a hair off a face and dips through it and back beside that end, all within the
//! reach (PF9899).
//!
//! The intersector reads the touch at the end and each of the two crossings past it, as it knows only
//! the surface. Whether the crossings are places of their own is the trim's to say:
//! - where the face ends between them, or beside them, the crossing left on it is one: the edge comes
//!   in or goes out there;
//! - where the whole run lies on the face, it is one near run of an edge along a wall, read as one touch
//!   at its nearest place as any such run is ([`scx_surface::Contact::Tangent`]), here the end. The edge
//!   comes to the face and leaves it on one side.
//!
//! A crossing so near the end that the two places' neighbourhoods cover the edge between them is none of
//! its own either: two edges between them would be one (a crease 1.3e-5 long beside the round's rim).
//!
//! The face's box does not tell the two apart: a hole or an edge may lie inside it. A seam is no end of
//! the face.

use scx_brep::{Edge, EdgeId, EdgeShape, Face};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Recorded;
use scx_num::extent1d::Extent1d;
use scx_num::interval::{Ivl, round_up};
use scx_num::units::Resolution;
use scx_num::vector3d::Point3;
use scx_surface::{Contact, CurveSurfaceHit, GapError, Short, Surface};

use crate::contact::Scanned;
use crate::error::BooleanError;
use crate::faceface::{held_by_ends, stays_within, top_speed};
use crate::geom::{Operands, Side, recorded};
use crate::past_rim::apart;

/// The place on the edge, its parameter and its point, and whether it is a crossing.
type Place = (f64, Point3, bool);

/// `hits` of the edge `ed` with the face `fc` of `side`, less the two crossings of a run that starts at a
/// touch at an end of the edge and lies on the face whole, and less a first crossing the end's
/// neighbourhood and its own cover the way to (the module's doc). Every other hit stays.
///
/// # Errors
///
/// [`BooleanError::Cancelled`] and [`BooleanError::Exhausted`] from the searches.
// perf: nothing without a touch at an end and a crossing of a NURBS edge; with two crossings one gap
// search, and one distance from each edge of the face whose box comes near.
pub(crate) fn one_touch(
    ops: Operands<'_>,
    ed: Edge<'_>,
    (side, fc): (Side, Face<'_>),
    hits: Vec<CurveSurfaceHit>,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<CurveSurfaceHit>, BooleanError> {
    let EdgeShape::Curve { curve, interval } = ed.shape() else {
        return Ok(hits);
    };
    if !matches!(curve, Curve::Nurbs(_)) || hits.len() < 2 {
        return Ok(hits);
    }
    let mut places: Vec<Place> = hits
        .iter()
        .filter_map(|h| match *h {
            CurveSurfaceHit::Point {
                t, point, contact, ..
            } => Some((t, point, contact == Contact::Crossing)),
            CurveSurfaceHit::Overlap { .. } => None,
        })
        .collect();
    if places.len() < hits.len() {
        return Ok(hits);
    }
    places.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut gone: Vec<Extent1d> = Vec::new();
    for end in [interval.min(), interval.max()] {
        if let [(t, p, false), (near, _, true), ref rest @ ..] = places[..]
            && t == end
            && let Some(first) = Extent1d::new(t.min(near), t.max(near))
        {
            let whole = match rest {
                [(far, _, true), rest @ ..] => Extent1d::new(t.min(*far), t.max(*far))
                    .filter(|run| rest.first().is_none_or(|r| !run.contains_value(r.0, 0.0))),
                _ => None,
            };
            if let Some(run) = whole
                && lies_on(ops, curve, run, p, (side, fc), reach, budget, stop)?
            {
                gone.push(run);
            } else if held_by_ends(curve, first, reach) {
                gone.push(first);
            }
        }
        places.reverse();
    }
    let kept = |h: &CurveSurfaceHit| match h {
        CurveSurfaceHit::Point { t, contact, .. } => {
            *contact != Contact::Crossing || !gone.iter().any(|r| r.contains_value(*t, 0.0))
        }
        CurveSurfaceHit::Overlap { .. } => true,
    };
    Ok(hits.into_iter().filter(kept).collect())
}

/// `hits` of `curve` over `interval` with `surface`, read at the resolution `res`, less the crossings of
/// a run that starts at a touch at an end of it: those to which the curve is proved within the
/// resolution of the surface all the way from that end. The run is the touch, at that resolution.
///
/// # Errors
///
/// [`BooleanError::Cancelled`] and [`BooleanError::Exhausted`] from the search.
// perf: nothing without a touch at an end of a NURBS edge; there one gap search per crossing of the run,
// and one more past it.
pub(crate) fn past_touch(
    curve: &Curve,
    interval: &Extent1d,
    surface: &Surface,
    mut hits: Vec<CurveSurfaceHit>,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<CurveSurfaceHit>, BooleanError> {
    if !matches!(curve, Curve::Nurbs(_)) || hits.len() < 2 {
        return Ok(hits);
    }
    for end in [interval.min(), interval.max()] {
        let touch = |h: &CurveSurfaceHit| matches!(*h, CurveSurfaceHit::Point { t, contact: Contact::Tangent, .. } if t == end);
        if !hits.iter().any(touch) {
            continue;
        }
        let mut past: Vec<f64> = hits
            .iter()
            .filter_map(|h| match *h {
                CurveSurfaceHit::Point {
                    t,
                    contact: Contact::Crossing,
                    ..
                } => Some(t),
                _ => None,
            })
            .collect();
        past.sort_by(|a, b| (a - end).abs().total_cmp(&(b - end).abs()));
        let mut run = None;
        for t in past {
            let Some(to) = Extent1d::new(end.min(t), end.max(t)) else {
                break;
            };
            if !proved(curve, to, surface, res.zone().mm(), budget, stop)? {
                break;
            }
            run = Some(to);
        }
        hits.retain(|h| match (*h, run) {
            (
                CurveSurfaceHit::Point {
                    t,
                    contact: Contact::Crossing,
                    ..
                },
                Some(run),
            ) => !run.contains_value(t, 0.0),
            _ => true,
        });
    }
    Ok(hits)
}

/// A gap search that ended without its bracket: the caller's stop and budget end the operation; any
/// other end is no proof either way.
///
/// # Errors
///
/// [`BooleanError::Cancelled`] and [`BooleanError::Exhausted`].
pub(crate) const fn unproved(e: &GapError) -> Result<(), BooleanError> {
    match *e {
        GapError::Undecided {
            why: Short::Stopped,
            ..
        } => Err(BooleanError::Cancelled),
        GapError::Undecided {
            why: Short::Exhausted(x),
            ..
        } => Err(BooleanError::of_budget(x)),
        _ => Ok(()),
    }
}

/// Whether `curve` over `run` is proved within `reach` of `surface`. A search the working precision
/// leaves open is no proof: the crossings it was asked for stand.
///
/// # Errors
///
/// As [`unproved`].
pub(crate) fn proved(
    curve: &Curve,
    run: Extent1d,
    surface: &Surface,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    match stays_within(curve, &run, surface, reach, budget, stop) {
        Ok(within) => Ok(within),
        Err(e) => unproved(&e).map(|()| false),
    }
}

/// Whether `curve` over `run`, whose end `p` is on the face `fc` or on its rim, is proved within `reach`
/// of its surface and the face's rim, seams aside, proved clear of it ([`clear_of`]): the ball about `p`
/// that holds the run, wider by the reach, holds none.
///
/// # Errors
///
/// As [`unproved`].
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn lies_on(
    ops: Operands<'_>,
    curve: &Curve,
    run: Extent1d,
    p: Point3,
    (side, fc): (Side, Face<'_>),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let ball = round_up(round_up(top_speed(curve, run) * round_up(run.length())) + reach);
    if !ball.is_finite() {
        return Ok(false);
    }
    let mut scanned = Scanned::default();
    if !rims_clear(ops, (side, fc), None, (p, ball), &mut scanned, budget, stop)? {
        return Ok(false);
    }
    proved(curve, run, fc.surface(), reach, budget, stop)
}

/// Whether every boundary edge of the face `fc` of `side` but `but`, seams aside, is proved clear of the
/// ball about a point ([`clear_of`]). Each use and its fins are paid for as they are read.
///
/// # Errors
///
/// As [`unproved`].
pub(crate) fn rims_clear(
    ops: Operands<'_>,
    (side, fc): (Side, Face<'_>),
    but: Option<EdgeId>,
    ball: (Point3, f64),
    scanned: &mut Scanned,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let id = fc.id();
    for u in fc.uses() {
        stop.check()?;
        let rim = u.edge();
        scanned.pass(1 + rim.fins().len(), budget)?;
        if Some(rim.id()) != but
            && rim.fins().filter(|f| f.face == id).count() < 2
            && !clear_of(ops, side, rim, ball, budget, stop)?
        {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether the edge `rim` of `side` and its end vertices are proved farther than `ball` from `p`, each
/// past its own record: the boxes of the edge's pieces over its trim apart from the ball ([`apart`])
/// over its trim, its ends included. The curve's end is asked apart from its vertex, as the two may stand
/// a record apart. A distance left open is not clear.
///
/// # Errors
///
/// As [`unproved`].
// perf: two distances and the boxes, halved where one comes near
fn clear_of(
    ops: Operands<'_>,
    side: Side,
    rim: Edge<'_>,
    (p, ball): (Point3, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let past = |r: Option<&Recorded>| round_up(ball + recorded(r).map_or(0.0, |a| a.length().mm()));
    let within = past(rim.accuracy());
    let on_curve = match rim.shape() {
        EdgeShape::Curve { curve, interval } => Some((curve, interval)),
        EdgeShape::Collapsed => None,
    };
    for v in rim.ends() {
        let Some(v) = ops.of(side).vertex(v) else {
            return Ok(false);
        };
        // a collapsed edge is its vertex, held to the wider of the two records
        let own = past(v.accuracy());
        let need = if on_curve.is_some() {
            own
        } else {
            own.max(within)
        };
        if !beyond(v.point(), p, need) {
            return Ok(false);
        }
    }
    let Some((curve, interval)) = on_curve else {
        return Ok(true);
    };
    apart(
        p,
        curve,
        [interval.min(), interval.max()],
        within,
        budget,
        stop,
    )
}

/// Whether `a` is proved farther than `d` from `b`.
pub(crate) fn beyond(a: Point3, b: Point3, d: f64) -> bool {
    let sq = |x: f64, y: f64| (Ivl::from(x) - Ivl::from(y)).square();
    (sq(a.x, b.x) + sq(a.y, b.y) + sq(a.z, b.z)).sqrt().lo > d
}

#[cfg(test)]
mod tests;
