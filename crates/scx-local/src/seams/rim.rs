// Written for solidcorex. Apache-2.0.
//! What a wall's rim loses when the face it opens in, or a side it ends at, moves (row
//! PF5711).
//!
//! A notch's wall opens in a face `f` along one arc of a circle about the wall's axis, between
//! two edges where the notch leaves the body through its side, and the wall's seam ends on that
//! arc, which its end parts in two. Moved, `f` cuts the wall in another circle, and the arc
//! runs between the points where that circle meets the sides: where the side leans, the arc
//! narrows from both its ends (a notch in a cone's rim, the cone's top raised), past the seam's
//! end wherever that lies but at the last place left. The seam is a parameterisation, so it goes
//! to the arc's new run.
//!
//! The new run is read up front from the input and the asked surfaces ([`new_run`]). It only
//! advises where the seam is put: where it is not read, or could be read two ways, the seam is
//! placed as without it. An arc that is consumed whole has no new run, and the replacement says
//! so ([`crate::ReplaceRefusal::EndsPassed`]).

use core::f64::consts::TAU;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::seam::{Hull, cut_frame, or_left};
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Face, FaceId, VertexId};
use scx_curve::{Circle, Curve};
use scx_num::budget::Budget;
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Accuracy;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_ssi::analytic::{self, Intersection};
use scx_surface::{Closed, Contact, CurveSurfaceHit, Surface, intersect_curve};

use super::{Uses, over_box, turn, unless_spent};
use crate::error::LocalError;

/// A place where a circle about an axis crosses a side's surface.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Crossing {
    /// The angle round the axis (radians).
    at: f64,
    /// Whether the circle, followed the positive way round, goes to the side the surface's
    /// normal points to.
    up: bool,
}

/// One end of a rim's arc: the way the arc's circle crosses the side there, and where the new
/// circle crosses that side.
#[derive(Debug, Clone, PartialEq)]
struct End {
    up: bool,
    crossings: Vec<Crossing>,
}

/// The new run of an arc from its end `lo`, the positive way round, to its end `hi`, as the two
/// angles; `None` where it is not the only one.
///
/// Each end stays on its own side's surface and is crossed the same way as before: the arc
/// comes in at `lo` and goes out at `hi`, wherever the new circle's crossings lie. Two crossings
/// that would do, none, a run narrower than `eps`, or a further crossing of either side within
/// it (the ends have passed one another, or the side cuts the run in two) leave it unread.
/// The order of the crossings plays no part.
fn new_run(lo: &End, hi: &End, eps: f64) -> Option<[f64; 2]> {
    let only = |end: &End| {
        let mut same = end.crossings.iter().filter(|c| c.up == end.up);
        let one = same.next()?.at;
        same.next().is_none().then_some(one)
    };
    let (from, to) = (only(lo)?, only(hi)?);
    let width = (to - from).rem_euclid(TAU);
    let within = |c: &Crossing| {
        let off = (c.at - from).rem_euclid(TAU);
        off > eps && off < width - eps
    };
    let whole = !lo.crossings.iter().chain(&hi.crossings).any(within);
    (width > eps && width < TAU - eps && whole).then_some([from, to])
}

/// What the rims the seam of wrapping face `g` ends on will lose to the replaced faces, where
/// the loss takes in the seam (module docs), as a hull on `g`'s seam frame: the rest of each new
/// circle, past the arc's new run. `None` where the seam's ends stay on their rims, or where
/// one of the rims is not read.
///
/// perf: for a wrapping neighbour whose seam ends between two arcs of a rim that moves only, one
/// closed-form section and two curve-surface intersections for each such end. The wall's edges
/// are read twice and the asked surfaces once, a unit of `budget` each.
///
/// # Errors
///
/// As [`super::room`].
pub(super) fn passed(
    body: &Brep,
    g: FaceId,
    uses: &Uses,
    with: &[(FaceId, Surface)],
    replaced: &BTreeSet<FaceId>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Hull>, LocalError> {
    let seam_ends: BTreeSet<VertexId> = uses
        .seams
        .iter()
        .filter_map(|&e| body.edge(e))
        .flat_map(Edge::ends)
        .collect();
    // The arcs of each face beside the wall that end where a seam does.
    let mut arcs: BTreeMap<(FaceId, VertexId), Vec<EdgeId>> = BTreeMap::new();
    for &e in &uses.once {
        turn(budget, cx.stop)?;
        let Some(edge) = body.edge(e) else { continue };
        let ends: BTreeSet<VertexId> = edge.ends().into_iter().collect();
        for &v in ends.intersection(&seam_ends) {
            for n in edge.fins().filter(|n| n.face != g) {
                arcs.entry((n.face, v)).or_default().push(e);
            }
        }
    }
    let rims: Vec<Rim> = arcs
        .into_iter()
        .filter_map(|((f, v), arcs)| {
            let arcs = <[EdgeId; 2]>::try_from(arcs).ok()?;
            Some(Rim { f, v, arcs })
        })
        .collect();
    if rims.is_empty() {
        return Ok(None);
    }
    let Ok((frame, spread)) = or_left(cut_frame(body, g), cx.trace) else {
        return Ok(None);
    };
    let Some(corners) = body.bounding_box().map(|b| b.corners()) else {
        return Ok(None);
    };
    let mut asked = BTreeMap::new();
    for (f, s) in with {
        turn(budget, cx.stop)?;
        asked.entry(*f).or_insert(s);
    }
    let mut at: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
    for &e in &uses.once {
        turn(budget, cx.stop)?;
        for v in body.edge(e).into_iter().flat_map(Edge::ends) {
            at.entry(v).or_default().push(e);
        }
    }
    let reach = body.resolution().zone().mm() + spread.mm();
    let read = Wall {
        body,
        corners,
        g,
        at,
        frame,
        asked,
    };
    let mut hull = Hull::new();
    for rim in &rims {
        // A rim that stays, between sides that stay, loses nothing.
        let mut moves = replaced.contains(&rim.f);
        for e in rim.arcs {
            let side = read.side(rim, e, budget, cx)?;
            moves |= side.is_some_and(|(_, h)| replaced.contains(&h));
        }
        if !moves {
            continue;
        }
        let Some((circle, rest)) = read.lost(rim, budget, cx)? else {
            return Ok(None);
        };
        hull.add_curve(&frame, &Curve::Circle(circle), rest, reach);
    }
    Ok(hull.holds(0.0).then_some(hull))
}

/// A seam's end `v` between two arcs of the wall's rim on face `f`.
struct Rim {
    f: FaceId,
    v: VertexId,
    arcs: [EdgeId; 2],
}

/// The wrapping face whose rims are read.
struct Wall<'a> {
    body: &'a Brep,
    /// The corners of the body's box.
    corners: [Point3; 8],
    g: FaceId,
    /// Its edges but for its seams, by the vertices they end at.
    at: BTreeMap<VertexId, Vec<EdgeId>>,
    /// Its seam frame.
    frame: Frame,
    /// The asked surfaces.
    asked: BTreeMap<FaceId, &'a Surface>,
}

impl Wall<'_> {
    /// The extent of `s` over the body's box.
    fn over_body(
        &self,
        s: &Surface,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Extent2d>, LocalError> {
        let m = self.corners[0].distance(self.corners[7]);
        over_box(s, &self.corners, m, budget, cx)
    }

    /// The angle of `p` round the wall's axis.
    fn round(&self, p: Point3) -> f64 {
        let d = p - self.frame.origin();
        fmath::atan2(
            d.dot(self.frame.y().as_vec()),
            d.dot(self.frame.x().as_vec()),
        )
    }

    /// Whether a circle about the axis, followed the positive way round, goes at `p` to the side
    /// the normal of `side` at `uv` points to; `None` where it runs along the surface.
    fn up(&self, side: &Surface, uv: Point2, p: Point3) -> Option<bool> {
        let way = self.frame.z().as_vec().cross(p - self.frame.origin());
        let rise = side.normal(uv, [Approach::Above; 2])?.as_vec().dot(way);
        (rise.abs() > PARALLEL_ANGLE_RAD * way.length()).then_some(rise > 0.0)
    }

    /// Whether `c`, a circle about the axis, runs the positive way round.
    fn runs_forward(&self, c: &Circle) -> bool {
        c.frame().z().as_vec().dot(self.frame.z().as_vec()) * c.sense().sign() > 0.0
    }

    /// The new circle of `rim`, and its stretch outside the arc's new run.
    fn lost(
        &self,
        rim: &Rim,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<(Circle, Extent1d)>, LocalError> {
        // a test's stop, set once the scan has begun
        #[cfg(test)]
        crate::replace::retry_tests::scanning(budget, cx.stop);
        turn(budget, cx.stop)?;
        let (Some(wall), Some(new)) = (self.body.face(self.g), self.after(rim.f)) else {
            return Ok(None);
        };
        let Some(on_wall) = self.over_body(wall.surface(), budget, cx)? else {
            return Ok(None);
        };
        let Some(on_new) = self.over_body(new, budget, cx)? else {
            return Ok(None);
        };
        // The new rim, the one curve the new surface cuts the wall in, a circle about its axis.
        let Closed::Solved(Intersection::Pieces { curves, .. }) = analytic::intersect(
            new,
            &on_new,
            wall.surface(),
            &on_wall,
            [Accuracy::ZERO; 2],
            self.body.resolution(),
        ) else {
            return Ok(None);
        };
        let [piece] = &curves[..] else {
            return Ok(None);
        };
        let Curve::Circle(circle) = piece.curve else {
            return Ok(None);
        };
        let tilt = circle.frame().z().as_vec().cross(self.frame.z().as_vec());
        if tilt.length() > PARALLEL_ANGLE_RAD {
            return Ok(None);
        }
        let (mut lo, mut hi) = (None, None);
        for e in rim.arcs {
            let Some((forward, end)) = self.end(rim, e, &circle, budget, cx)? else {
                return Ok(None);
            };
            // The arc that runs forward from the seam ends the run, the other starts it.
            *(if forward { &mut hi } else { &mut lo }) = Some(end);
        }
        let (Some(lo), Some(hi)) = (&lo, &hi) else {
            return Ok(None);
        };
        let eps = self.body.resolution().zone().mm() / circle.radius().mm();
        let Some([from, to]) = new_run(lo, hi, eps) else {
            return Ok(None);
        };
        // The circle's own parameter runs from its frame's x, either way round.
        let x = self.round(circle.frame().origin() + circle.frame().x().as_vec());
        let lost = TAU - (to - from).rem_euclid(TAU);
        let start = if self.runs_forward(&circle) {
            (to - x).rem_euclid(TAU)
        } else {
            (x - from).rem_euclid(TAU)
        };
        Ok(Extent1d::new(start, start + lost).map(|rest| (circle, rest)))
    }

    /// The surface of `f` after the replacement.
    fn after(&self, f: FaceId) -> Option<&Surface> {
        let kept = || self.body.face(f).map(Face::surface);
        self.asked.get(&f).copied().or_else(kept)
    }

    /// The far end of `rim`'s arc `e` from the seam, and the side the arc ends at there: the one
    /// other face of the wall's next edge.
    fn side(
        &self,
        rim: &Rim,
        e: EdgeId,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<(VertexId, FaceId)>, LocalError> {
        let Some([a, b]) = self.body.edge(e).map(Edge::ends) else {
            return Ok(None);
        };
        let far = if a == rim.v { b } else { a };
        if far == rim.v {
            return Ok(None);
        }
        let mut sides: BTreeSet<FaceId> = BTreeSet::new();
        for &o in self.at.get(&far).into_iter().flatten() {
            turn(budget, cx.stop)?;
            if o != e {
                let faces = self
                    .body
                    .edge(o)
                    .into_iter()
                    .flat_map(|o| o.fins().map(|n| n.face));
                sides.extend(faces.filter(|&h| h != self.g && h != rim.f));
            }
        }
        let one = sides.first().filter(|_| sides.len() == 1);
        Ok(one.map(|&h| (far, h)))
    }

    /// The far end of `rim`'s arc `e` from the seam, read on the new circle, and whether the arc
    /// runs there the positive way round.
    fn end(
        &self,
        rim: &Rim,
        e: EdgeId,
        circle: &Circle,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<(bool, End)>, LocalError> {
        let (body, res) = (self.body, self.body.resolution());
        let Some(edge) = body.edge(e) else {
            return Ok(None);
        };
        let EdgeShape::Curve {
            curve: Curve::Circle(arc),
            ..
        } = edge.shape()
        else {
            return Ok(None);
        };
        let Some((far, h)) = self.side(rim, e, budget, cx)? else {
            return Ok(None);
        };
        let forward = (edge.ends()[0] == rim.v) == self.runs_forward(arc);
        let (Some(side), Some(p)) = (body.face(h), body.vertex(far)) else {
            return Ok(None);
        };
        let (old, p) = (side.surface(), p.point());
        let Some(foot) = unless_spent(old.invert(p, None, None, budget, cx.stop))? else {
            return Ok(None);
        };
        let Some(was_up) = self.up(old, foot.foot().at, p) else {
            return Ok(None);
        };
        // A side that is replaced too: its new surface, whose normal may point the other way.
        let (new, alike) = match self.asked.get(&h).copied() {
            None => (old, true),
            Some(new) => {
                let points = crate::replace::side_points(side);
                let alike = crate::replace::faces_alike(
                    old,
                    new,
                    points,
                    || side.inner_point(),
                    res.zone(),
                    budget,
                    cx.stop,
                );
                let Some(Some(alike)) = unless_spent(alike)? else {
                    return Ok(None);
                };
                (new, alike)
            }
        };
        let (Some(extent), Some(turn)) =
            (self.over_body(new, budget, cx)?, Extent1d::new(0.0, TAU))
        else {
            return Ok(None);
        };
        let curve = Curve::Circle(*circle);
        let hits = intersect_curve(&curve, &turn, new, &extent, res, budget, cx.stop);
        let Some(hits) = unless_spent(hits)? else {
            return Ok(None);
        };
        let mut crossings: Vec<Crossing> = Vec::new();
        for hit in hits {
            // A touch, or a side the circle lies on: no crossing to follow.
            let CurveSurfaceHit::Point {
                uv,
                point,
                contact: Contact::Crossing,
                ..
            } = hit
            else {
                return Ok(None);
            };
            let Some(up) = self.up(new, uv, point) else {
                return Ok(None);
            };
            crossings.push(Crossing {
                at: self.round(point),
                up,
            });
        }
        // The circle's two ends are one point: a crossing there may be read at both.
        if let [first, .., last] = crossings[..] {
            let gap = (last.at - first.at).rem_euclid(TAU);
            if first.up == last.up && gap.min(TAU - gap) * circle.radius().mm() <= res.zone().mm() {
                crossings.pop();
            }
        }
        let up = was_up == alike;
        Ok(Some((forward, End { up, crossings })))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn crossing(degrees: f64, up: bool) -> Crossing {
        let at = degrees.to_radians();
        Crossing { at, up }
    }

    /// `new_run` in degrees, on the crossings as given and with each list reversed.
    fn run(lo: (bool, &[Crossing]), hi: (bool, &[Crossing])) -> Option<[f64; 2]> {
        let end = |(up, c): (bool, &[Crossing]), back: bool| {
            let mut crossings = c.to_vec();
            if back {
                crossings.reverse();
            }
            End { up, crossings }
        };
        let read = |a, b| new_run(&end(lo, a), &end(hi, b), 1e-6);
        let got = read(false, false);
        for (a, b) in [(true, false), (false, true), (true, true)] {
            assert_eq!(read(a, b), got);
        }
        got.map(|r| r.map(|t| (t.to_degrees() * 1e6).round() / 1e6))
    }

    /// One plane, its secant's roots turned from -10 and 10 degrees to 15 and 35 (t2 1222iV):
    /// both old ends stand nearest 15, but each new end is the one crossed its own way.
    #[test]
    fn a_run_that_turns_past_its_old_end_keeps_its_two_ends_apart() {
        let c = [crossing(15.0, true), crossing(35.0, false)];
        assert_eq!(run((true, &c), (false, &c)), Some([15.0, 35.0]));
        // Followed the other way about, the run is the rest of the circle.
        assert_eq!(run((false, &c), (true, &c)), Some([35.0, 15.0]));
    }

    /// Two sides, one crossing each of its own and one of the plane's far side: read while the
    /// ends are in order, not once they have passed one another.
    #[test]
    fn a_run_between_two_sides_is_read_until_they_pass() {
        let sides = |lo: f64, hi: f64| {
            (
                [crossing(lo, true), crossing(lo + 170.0, false)],
                [crossing(hi - 170.0, true), crossing(hi, false)],
            )
        };
        let (a, b) = sides(-10.0, 10.0);
        assert_eq!(run((true, &a), (false, &b)), Some([-10.0, 10.0]));
        let (a, b) = sides(10.0, -10.0);
        assert_eq!(run((true, &a), (false, &b)), None);
    }

    #[test]
    fn a_run_with_two_readings_or_none_is_left_unread() {
        let four = [(0.0, true), (20.0, false), (90.0, true), (120.0, false)];
        let four = four.map(|(t, up)| crossing(t, up));
        assert_eq!(run((true, &four), (false, &four)), None);
        assert_eq!(run((true, &four[..2]), (false, &four)), None);
        assert_eq!(run((true, &[]), (false, &[])), None);
        // Both ends crossed the same way: one place, no run.
        assert_eq!(run((true, &four[..2]), (true, &four[..2])), None);
    }
}
