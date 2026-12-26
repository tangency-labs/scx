// Written for solidcorex. Apache-2.0.
//! The spine of a chamfer held from its edge ([`scx_surface::blend::Size::Chords`]): the curve
//! the edge's two faces meet in ([`scx_surface::blend::rim`], row `PF5548`), not the curve
//! fitted to it that the edge carries.
//!
//! Which of the two defines an edge is read from its faces, before anything is solved
//! ([`crate::wedge::keeps_side`]): where they are proved to cross at a fold all along it, their
//! own meeting; where the crease closes at an end the faces are tangent there and share no
//! direction, and the edge's curve is all there is; so it is where the proof settles neither. On
//! an edge whose faces cross, a meeting not solved, or further from the edge than the edge's own
//! accuracy, is an error: the edge's curve does not stand in for it.
//!
//! And only where the edge's curve is no spine for the chamfer at a sampled station (a knot of it,
//! or the middle between two), for either of two reasons, read before anything is solved and once
//! for the whole edge:
//!
//! - the chamfer is as deep as the curve's radius of curvature. The planes square to the edge cross
//!   inside it, its feet stand still or turn back, and how far they do rests on the curvature,
//!   which a curve fitted to the edge has only roughly;
//! - the curve turns a foot's path off by more than [`TURN`]. A foot runs on at the rate `1 - d k`,
//!   `k` the edge's curvature towards the face and `d` the depth, and off to one side by the
//!   face's own twist, so an error of `k` turns its path, the more the nearer `d k` is to 1. What
//!   `k` should be is read from the two faces at the same point ([`crate::wedge::Sides::runs_off`]).
//!
//! Every other chamfer keeps the edge's curve (row `PF1992`): no reason was read to leave it, which
//! is no proof that its feet run on along the edge between the stations.
//!
//! The meeting is measured between the places it is written at, not bounded, in every mode
//! (`Owed::RimBetween`, on every face built from a run that reads one, [`super::Run::rim`]). What
//! runs on it proves nothing by it: a run on a bending face is sampled as it is
//! (`Owed::ChamferAlong`), and the finished sheet is asked on its own points whether it turns back.

use scx_brep::{Brep, EdgeId, EdgeMeeting, MeetingOff};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_nurbs::Approach;
use scx_surface::blend::{RimError, RimOff, rim};

use crate::TraceError;
use crate::pieces::EdgePieces;

/// The part of the tolerance the rim's own errors may move a foot by.
const SHARE: f64 = 0.125;

/// The angle an edge's curve may turn a foot's path off by at a sampled station, in radians: half of
/// the bend the check calls a kink ([`scx_curve::COSINE_TOL`], one degree), as a knot of the edge has
/// two sides and the path may be turned off on each, one to either hand.
///
/// Past it the chamfer is traced along the faces' meeting. At or under it nothing is said of the
/// rails: the angle is of the first order in the depth, the curve's tangent is itself fitted, and
/// a peak between two stations is not read. What the rails do is the check's to judge.
const TURN: f64 = std::f64::consts::PI / 360.0;

/// The curve the faces of edge `e` meet in, on the edge's parameter, for a chamfer of depth up
/// to `depth` (mm); `None` where `curve`, the edge's own over `over`, defines it: a line, a
/// circle or another closed form, an edge whose crease closes at an end, or one whose curve
/// serves as the spine at this depth (the module docs).
///
/// The curvature is aimed at so that a foot at `depth`, whose rate along the rim it is off by
/// `depth` times as much, is moved by no more than [`SHARE`] of the tolerance over the whole
/// edge; the direction, so that the section's turn moves no foot by more than that.
///
/// Kept on `body` for the next that asks ([`Brep::edge_meeting`]): an edge's rim is read by its
/// own run, by its neighbours' past their joints, by each plan of the blend and by the judges of
/// its cuts.
///
/// # Errors
///
/// [`TraceError::Rim`]; as [`crate::wedge::keeps_side`]; the budget's and the stop's.
#[allow(clippy::too_many_arguments)]
pub(super) fn held(
    body: &Brep,
    e: EdgeId,
    curve: &Curve,
    [ta, tb]: [f64; 2],
    depth: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Curve>, TraceError> {
    if let Some(kept) = body.edge_meeting(e, [ta, tb], depth) {
        stop.check().map_err(|_| TraceError::Stopped)?;
        budget.charge(kept.work)?;
        return Ok(kept.curve.clone());
    }
    let before = budget.used();
    let (rim, off) = written(body, e, curve, [ta, tb], depth, budget, stop)?;
    body.keep_edge_meeting(
        e,
        EdgeMeeting {
            over: [ta, tb],
            depth,
            curve: rim.clone(),
            off,
            work: budget.used() - before,
        },
    );
    Ok(rim)
}

/// Whether a chamfer of depth `depth` (mm) is as deep as the radius of curvature of `curve`, an
/// edge's own over `[ta, tb]`, at a sampled station: one of its `knots` or the middles between them.
fn as_deep_as_it_bends(curve: &Curve, knots: &[f64], [ta, tb]: [f64; 2], depth: f64) -> bool {
    let bends = |t: f64, side: Approach| {
        let jet = curve.jet::<2>(t, side);
        let speed = jet.d[0].length();
        // the radius is `speed^3 / |d1 x d2|`; written so that a point at rest is no reason
        depth * jet.d[0].cross(jet.d[1]).length() >= speed * speed * speed && speed > 0.0
    };
    let mut at = vec![ta, tb];
    at.extend(knots.iter().copied().filter(|t| *t > ta && *t < tb));
    at.sort_by(f64::total_cmp);
    at.windows(2).any(|w| match w {
        [a, b] if a < b => {
            bends(*a, Approach::Above)
                || bends(0.5 * (a + b), Approach::Above)
                || bends(*b, Approach::Below)
        }
        _ => false,
    })
}

/// The largest angle, in radians, by which `curve` (an edge's own over `[ta, tb]`) turns the path
/// of a foot held at `depth` (mm) off the one the faces' own meeting gives it
/// ([`crate::wedge::Sides::runs_off`]), over the sampled stations: its `knots`, read from both
/// sides, and the middles between them. A station where a face has no normal is passed over.
fn turns_feet(
    sides: &crate::wedge::Sides<'_>,
    curve: &Curve,
    knots: &[f64],
    [ta, tb]: [f64; 2],
    depth: f64,
) -> f64 {
    let off = |t: f64, side: Approach| {
        let jet = curve.jet::<2>(t, side);
        let speed = jet.d[0].length();
        let along = jet.d[0].normalized()?.as_vec();
        let bend = (jet.d[1] - along * along.dot(jet.d[1])) / (speed * speed);
        sides.runs_off((t, side), (along, bend), depth)
    };
    let mut at = vec![ta, tb];
    at.extend(knots.iter().copied().filter(|t| *t > ta && *t < tb));
    at.sort_by(f64::total_cmp);
    at.windows(2)
        .flat_map(|w| match w {
            [a, b] if a < b => vec![
                off(*a, Approach::Above),
                off(0.5 * (a + b), Approach::Above),
                off(*b, Approach::Below),
            ],
            _ => Vec::new(),
        })
        .flatten()
        .fold(0.0, f64::max)
}

/// Whether [`held`] writes a rim for one of `edges`, whose faces keep their side, at `depth` (mm):
/// each is asked on its own curve, as an edge alone is.
pub(crate) fn is_asked(body: &Brep, edges: &EdgePieces, depth: f64) -> Result<bool, TraceError> {
    for e in edges.iter() {
        let (curve, over) = super::curve_of(body, e)?;
        let Curve::Nurbs(n) = curve else { continue };
        if as_deep_as_it_bends(curve, n.knots(), over, depth)
            || turns_feet(
                &crate::wedge::Sides::of(body, e)?,
                curve,
                n.knots(),
                over,
                depth,
            ) > TURN
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// [`held`], written anew, and how far it was measured from the faces' own meeting.
fn written(
    body: &Brep,
    e: EdgeId,
    curve: &Curve,
    [ta, tb]: [f64; 2],
    depth: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Option<Curve>, Option<MeetingOff>), TraceError> {
    let Curve::Nurbs(own) = curve else {
        return Ok((None, None));
    };
    let closes = match crate::wedge::keeps_side(body, e, budget, stop) {
        // not settled either way: no crossing is proved, so the edge's curve is the spine
        // (row PF1992; its run owes the wedge, `Owed::WedgeKept`)
        Err(TraceError::LeavesWedge { turns: false, .. }) => true,
        closes => closes?,
    };
    if closes {
        return Ok((None, None));
    }
    let sides = crate::wedge::Sides::of(body, e)?;
    if !as_deep_as_it_bends(curve, own.knots(), [ta, tb], depth)
        && turns_feet(&sides, curve, own.knots(), [ta, tb], depth) <= TURN
    {
        return Ok((None, None));
    }
    let Some(over) = Extent1d::new(ta, tb) else {
        return Ok((None, None));
    };
    let edge = body.edge(e).ok_or(TraceError::NoEdge { edge: e })?;
    let within = crate::chain::accuracy(body, edge);
    let share = SHARE * body.resolution().approx().mm();
    // no shorter than the run: the length of the control polygon
    let long = own
        .points()
        .windows(2)
        .map(|w| match w {
            [[ax, ay, az], [bx, by, bz]] => {
                scx_num::fmath::hypot(scx_num::fmath::hypot(bx - ax, by - ay), bz - az)
            }
            _ => 0.0,
        })
        .sum::<f64>();
    let aim = RimOff {
        off: share,
        turn: share / depth,
        bend: share / (depth * long),
    };
    let made = sides
        .meeting(|faces| rim(faces, own, over, aim, budget, stop))
        .map_err(|cause| match cause {
            RimError::Exhausted(e) => TraceError::Exhausted(e),
            RimError::Stopped => TraceError::Stopped,
            cause => TraceError::Rim { edge: e, cause },
        })?;
    // the branch found is the edge: within its accuracy of it, with the aim's own part
    if !(made.moved <= within + share) {
        return Err(TraceError::Rim {
            edge: e,
            cause: RimError::Strays { by: made.moved },
        });
    }
    let RimOff { off, turn, bend } = made.off;
    let off = MeetingOff {
        distance: off,
        turn,
        bend,
        missed: made.missed,
    };
    Ok((Some(Curve::Nurbs(made.curve)), Some(off)))
}

#[cfg(test)]
mod tests {
    #[test]
    fn a_foot_may_turn_by_half_the_checks_kink() {
        let kink = scx_curve::COSINE_TOL;
        assert!((scx_num::fmath::cos(2.0 * super::TURN) - kink).abs() < 1e-15);
    }
}
