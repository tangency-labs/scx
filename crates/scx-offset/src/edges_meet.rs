// Written for solidcorex. Apache-2.0.
//! Edges that come to lie on one another as faces are offset (row `PF9027`): two inside corners of
//! a notch, or a neck between two rooms, whose sides move until they meet exactly along a line.
//!
//! The material (or the space) is pinched to nothing there and still holds together elsewhere, or by the
//! line alone. The topology does not change, so the join carries both edges to one place; a body may
//! not hold one line twice. Both routes name it alike, by the two edges of the input:
//! [`apart`] reads the joined body, [`of_faces`] what the winding rule built.
//! An edge that the offset first makes, between faces that share none there, has no name in the input: the
//! cause then has the other edge alone, or none, with the faces round the line.
//! Two edges that share a stretch but no end, on one shell, are two edges: a pocket's floor that comes level
//! with a tunnel beside it. The body is sound and stays ([`held_twice`]).
//! A Boolean opens such a line only where both its ends are free (`PF8542`), and these end inside a
//! wall (`PF9030`).

use scx_brep::need::reach as recorded_reach;
use scx_brep::op::Done;
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Face, FaceId, FaceSide, Fin, Origin, ShellId};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::tol::{rounding_of_copies, zone_reach_3d};
use scx_num::units::Length;
use scx_num::vector3d::Point3;

use crate::error::{OffsetError, OffsetUnsupported, TopologyCause};
use crate::planar::spend;

/// A straight edge of the result.
struct Straight {
    id: EdgeId,
    ends: [Point3; 2],
    /// The farthest its curve stands off the line between them: none for a line.
    off: f64,
}

/// How far apart `s` and `r` may run and still touch, on two shells that share nothing: as the check of a body
/// held to `zone` reads it, the zone and the rounding of coordinates as large as theirs, and what their curves
/// may stand off their lines: two that are not shown apart are one.
fn reach(s: &Straight, r: &Straight, zone: f64) -> f64 {
    zone_reach_3d(Length::from_mm(zone), s.size().max(r.size())).mm() + s.off + r.off
}

/// How far apart the lines of `s` and `r` may run where their curves are shown to touch: [`reach`]'s allowances
/// taken from the zone, not added to it. Below nothing where the curves are not known well enough.
fn sure(s: &Straight, r: &Straight, zone: f64) -> f64 {
    2. * zone - reach(s, r, zone)
}

impl Straight {
    /// The largest coordinate of its ends.
    fn size(&self) -> f64 {
        let of = |p: Point3| p.x.abs().max(p.y.abs()).max(p.z.abs());
        self.ends.iter().fold(0., |m, &p| of(p).max(m))
    }
}

/// How far `p` stands from the line of `s`, and how far along it from its start.
fn on(s: &Straight, p: Point3) -> (f64, f64) {
    let [a, b] = s.ends;
    let along = (b - a) * (1. / a.distance(b));
    let t = (p - a).dot(along);
    ((p - (a + along * t)).length(), t)
}

/// Whether `s` and `r` have the same two ends, within `reach`: one edge, however short it is.
fn same_ends(s: &Straight, r: &Straight, reach: f64) -> bool {
    let [[a, b], [p, q]] = [s.ends, r.ends];
    let near = |x: Point3, y: Point3| x.distance(y) <= reach;
    (near(a, p) && near(b, q)) || (near(a, q) && near(b, p))
}

/// The stretch `s` shares with `r`: from where to where along `s`, less than nothing where they share none.
fn share(s: &Straight, r: &Straight) -> [f64; 2] {
    let [a, b] = r.ends.map(|x| on(s, x).1);
    let long = s.ends[0].distance(s.ends[1]);
    [a.min(b).max(0.), a.max(b).min(long)]
}

/// Whether `s` and `r` run within `reach` of each other over more than a zone.
fn together(s: &Straight, r: &Straight, zone: f64, reach: f64) -> bool {
    let [a, b] = r.ends.map(|x| on(s, x).1);
    let [lo, hi] = share(s, r);
    if hi - lo <= zone {
        return false;
    }
    // between the two ends `r` leaves `s` evenly: its distance is the largest at an end of what they share
    let [u, w] = r.ends;
    let at = |t: f64| on(s, u + (w - u) * ((t - a) / (b - a))).0;
    at(lo) <= reach && at(hi) <= reach
}

/// A straight edge of `b` longer than `zone`: a line, or another curve that its hull keeps within `zone` of
/// the line between its ends (the edge of two spline walls is a spline, `PF9302`).
fn straight(b: &Brep, id: EdgeId, zone: f64) -> Option<Straight> {
    let EdgeShape::Curve { curve, interval } = b.edge(id)?.shape() else {
        return None;
    };
    let ends = [interval.min(), interval.max()].map(|t| curve.point(t));
    if ends[0].distance(ends[1]) <= zone {
        return None;
    }
    let mut s = Straight { id, ends, off: 0. };
    if matches!(curve, Curve::Line(_)) {
        return Some(s);
    }
    let (hull, rounding) = curve.hull_points(interval.min(), interval.max())?;
    let far = hull.iter().map(|&p| on(&s, p).0);
    s.off = far.fold(0., f64::max) + 2. * rounding;
    (s.off <= zone).then_some(s)
}

/// The refusal naming the input's `edges` that meet, and the faces they bound with those of `round`.
pub(crate) fn meet(body: &Brep, edges: [Option<EdgeId>; 2], round: Vec<FaceId>) -> OffsetError {
    let mut faces = round;
    let of = edges.iter().filter_map(|&e| body.edge(e?));
    faces.extend(of.flat_map(|e| e.fins().map(|f| f.face)));
    faces.sort_unstable();
    faces.dedup();
    OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
        faces,
        cause: Some(TopologyCause::EdgesMeet { edges }),
    })
}

/// Whether `e` is [`meet`]'s refusal.
pub(crate) const fn is(e: &OffsetError) -> bool {
    matches!(
        e,
        OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
            cause: Some(TopologyCause::EdgesMeet { .. }),
            ..
        })
    )
}

/// Whether `b` holds its edges `s` and `r`, or a stretch they share, twice, as its check reads it. On two shells that
/// share nothing: they have the same two ends or run along one another, within `far`. On one shell: they have the
/// same two ends, or they run along one another and two of their ends are two vertices within `zone` of each other;
/// the zone as it is, or `far` where that is less, since what joins them there has a length the check decides exactly
/// (a riser one zone tall stands). With [`reach`] for `far` a pair that may touch is found, with [`sure`] one that does.
fn held_twice(b: &Brep, s: &Straight, r: &Straight, zone: f64, far: f64) -> bool {
    if !same_ends(s, r, far) && !together(s, r, zone, far) {
        return false;
    }
    let (Some(e), Some(f)) = (b.edge(s.id), b.edge(r.id)) else {
        return false;
    };
    let shells = |e: Edge| -> Vec<ShellId> {
        let faces = e.fins().filter_map(|f| b.face(f.face));
        let both = |f: Face| [FaceSide::Front, FaceSide::Back].map(|side| f.shell(side).id());
        faces.flat_map(both).collect()
    };
    let within = zone.min(far);
    let [p, q] = [e, f].map(|e| [e.start(), e.end()]);
    let of_r = shells(f);
    if !shells(e).iter().any(|x| of_r.contains(x)) {
        return true;
    }
    let near = p
        .iter()
        .any(|a| (q.iter()).any(|b| a.id() != b.id() && a.point().distance(b.point()) <= within));
    same_ends(s, r, within) || (near && together(s, r, zone, within))
}

/// Whether the edges `s` and `r` of `b` are shown to stand clear of one another ([`piece_clear`], all of `s`). The
/// allowance of [`reach`] has no side; this has, so a curve that bows away is clear.
fn clear(
    b: &Brep,
    s: &Straight,
    r: &Straight,
    zone: f64,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let Some(EdgeShape::Curve { interval, .. }) = b.edge(s.id).map(Edge::shape) else {
        return Ok(false);
    };
    piece_clear(b, s, *interval, r, zone, stop)
}

/// Whether the piece `over` of the edge `s` of `b` is shown to stand clear of its edge `r`: the curves, from hulls with
/// their rounding ([`Curve::proved_apart`]), and their ends, by more than the check's reach at the widest accuracy
/// recorded on any of them.
fn piece_clear(
    b: &Brep,
    s: &Straight,
    over: Extent1d,
    r: &Straight,
    zone: f64,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let (Some(e), Some(f)) = (b.edge(s.id), b.edge(r.id)) else {
        return Ok(false);
    };
    let (
        EdgeShape::Curve {
            curve: c,
            interval: x,
        },
        EdgeShape::Curve {
            curve: d,
            interval: y,
        },
    ) = (e.shape(), f.shape())
    else {
        return Ok(false);
    };
    let [p, q] = [e, f].map(|e| [e.start(), e.end()]);
    let held = p.iter().chain(&q).map(|v| v.accuracy());
    let held = held.chain([e.accuracy(), f.accuracy()]);
    let held = held.map(|a| recorded_reach(a, b.resolution()));
    let held = held.fold(zone, f64::max);
    let far = zone_reach_3d(Length::from_mm(held), s.size().max(r.size()) + zone);
    let far = far.mm().next_up();
    // the ends of `s` that are ends of the piece
    let ends = [over.min() <= x.min(), over.max() >= x.max()];
    let ends = ends.iter().zip(&p).filter(|(at, _)| **at);
    let mut ends = ends.flat_map(|(_, a)| q.iter().map(|b| a.point().distance(b.point())));
    if !ends.all(|d| d > far) {
        return Ok(false);
    }
    match c.proved_apart(over, d, *y, Length::from_mm(far), stop) {
        Ok(apart) => Ok(apart),
        Err(CurveError::Stopped) => Err(OffsetError::Stopped),
        Err(_) => Ok(false),
    }
}

/// Whether the piece `over` of `curve` is no more than its old end `end`, found again: in each coordinate all of the
/// piece stands off `end` by no more than the rounding of that coordinate there, and by no more than a thousandth of
/// `zone`, which that rounding passes some kilometres out. Neither the rest of the edge nor the other coordinates count: a
/// line that ends far away has no more rounding at its near end.
fn found_again(curve: &Curve, over: Extent1d, end: Point3, zone: f64) -> bool {
    let on = curve.enclose_over(over.min(), over.max());
    [(on.x, end.x), (on.y, end.y), (on.z, end.z)]
        .into_iter()
        .all(|(on, at)| {
            // a coordinate at nothing, no larger than the zone, has the zone's
            let near = rounding_of_copies(at.abs().max(zone)).mm().min(1e-3 * zone);
            on.hi - at <= near && at - on.lo <= near
        })
}

/// Whether the edges `now` of `made` run on the curves the edges `was` of `body` ran on, and come near one another only
/// where those did: two lines, wherever they end; otherwise each piece of either curve that its edge did not have, but for
/// an end [`found_again`], is shown clear of the other edge ([`piece_clear`]). What is left is a piece of the one against a piece of the other that
/// `body` had both. Another piece of the same spline may run elsewhere over the same stretch of the line between its ends.
fn run_on(
    body: &Brep,
    was: [&Straight; 2],
    made: &Brep,
    now: [&Straight; 2],
    zone: f64,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let mut lines = true;
    let mut fresh = Vec::new();
    for (i, (old, new)) in was.iter().zip(now).enumerate() {
        let shapes = [body.edge(old.id), made.edge(new.id)].map(|e| e.map(Edge::shape));
        let [
            Some(EdgeShape::Curve {
                curve: a,
                interval: x,
            }),
            Some(EdgeShape::Curve {
                curve: b,
                interval: y,
            }),
        ] = shapes
        else {
            return Ok(false);
        };
        if a != b {
            return Ok(false);
        }
        lines &= matches!(b, Curve::Line(_));
        let before = Extent1d::new(y.min(), y.max().min(x.min()));
        let after = Extent1d::new(y.min().max(x.max()), y.max());
        for (piece, end) in [(before, x.min()), (after, x.max())] {
            let new = |p: &Extent1d| p.min() < p.max() && !found_again(b, *p, b.point(end), zone);
            fresh.extend(piece.filter(new).map(|p| (i, p)));
        }
    }
    if lines {
        return Ok(true);
    }
    let [s, r] = now;
    for (i, piece) in fresh {
        let (on, other) = if i == 0 { (s, r) } else { (r, s) };
        if !piece_clear(made, on, piece, other, zone, stop)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether what `made` holds twice, its edges `now`, is what `body` held there, its edges `was`: the two [`run_on`], or
/// the two of `body` are shown to touch; and the stretch the two of `made` share is no longer than the one the two of
/// `body` shared. Two that only may have touched, and run elsewhere now, excuse nothing.
fn was_there(
    body: &Brep,
    was: [&Straight; 2],
    made: &Brep,
    now: [&Straight; 2],
    zone: f64,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let [[p, q], [s, r]] = [was, now];
    if p.id == q.id || !held_twice(body, p, q, zone, reach(p, q, zone)) {
        return Ok(false);
    }
    if !held_twice(body, p, q, zone, sure(p, q, zone)) && !run_on(body, was, made, now, zone, stop)?
    {
        return Ok(false);
    }
    let [lo, hi] = share(p, q);
    let [a, b] = s.ends;
    let along = (b - a) * (1. / a.distance(b));
    let new = share(s, r).map(|t| on(p, a + along * t).1);
    Ok(new.iter().all(|&t| lo - zone <= t && t <= hi + zone))
}

/// That no two straight edges of the join `done` of `body` are [`held_twice`]. Two that `body`
/// held twice are its own ([`was_there`]); two that only shared a stretch there are not. Asked only of two that are not
/// shown [`clear`] in the result. The work is charged to `budget` and added
/// to the report.
///
/// # Errors
///
/// [`meet`]'s refusal, for the first two in id order; [`OffsetError::Exhausted`] and
/// [`OffsetError::Stopped`].
// perf: one sweep over the straight edges, along the axis they reach furthest on, after every join that
// passes its gate.
pub(crate) fn apart<K>(
    body: &Brep,
    mut done: Done<K>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Done<K>, OffsetError> {
    let before = budget.used();
    let made = &done.body;
    let zone = made.resolution().zone().mm();
    let edges: Vec<Straight> = made
        .edges()
        .filter_map(|e| straight(made, e.id(), zone))
        .collect();
    let axes: [fn(Point3) -> f64; 3] = [|p| p.x, |p| p.y, |p| p.z];
    let spread = |axis: fn(Point3) -> f64| {
        let on = edges.iter().flat_map(|s| s.ends).map(axis);
        let (lo, hi) = on.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
            (lo.min(x), hi.max(x))
        });
        hi - lo
    };
    let Some((_, axis)) =
        (axes.map(|a| (spread(a), a)).into_iter()).max_by(|a, b| a.0.total_cmp(&b.0))
    else {
        return Ok(done);
    };
    // each with the least and largest place it has along that axis, its curve's stand off the line
    // in it; the sweep below reaches as far as any pair does (`together`)
    let mut all: Vec<([f64; 2], &Straight)> = (edges.iter())
        .map(|s| {
            let [a, b] = s.ends.map(axis);
            ([a.min(b) - s.off, a.max(b) + s.off], s)
        })
        .collect();
    all.sort_by(|(a, s), (b, r)| a[0].total_cmp(&b[0]).then(s.id.cmp(&r.id)));
    let size = edges.iter().map(Straight::size).fold(0., f64::max);
    let far = zone_reach_3d(Length::from_mm(zone), size).mm();
    // the input's edge that `id` was
    let from = |id: EdgeId| {
        body.edge(id).map(Edge::id).or_else(|| {
            let was = done.changes.edges.origins(id)?;
            was.iter().find_map(|o| match o {
                Origin::Edge(e) => Some(*e),
                _ => None,
            })
        })
    };
    let mut first: Option<[EdgeId; 2]> = None;
    for (i, (over, s)) in all.iter().enumerate() {
        let near = all.iter().skip(i + 1);
        let mut asked = 1;
        for (_, r) in near.take_while(|(at, _)| at[0] <= over[1] + far) {
            asked += 1;
            let mut pair = [s.id, r.id];
            pair.sort_unstable();
            if first.is_none_or(|f| pair < f)
                && held_twice(made, s, r, zone, reach(s, r, zone))
                && !clear(made, s, r, zone, stop)?
            {
                let had = [s.id, r.id].map(|e| straight(body, from(e)?, zone));
                let kept = match &had {
                    [Some(p), Some(q)] => was_there(body, [p, q], made, [s, r], zone, stop)?,
                    _ => false,
                };
                if !kept {
                    first = Some(pair);
                }
            }
        }
        spend(budget, stop, asked)?;
    }
    let Some([a, b]) = first else {
        done.report = done.report.plus_work(budget.used() - before);
        return Ok(done);
    };
    Err(meet(body, [from(a), from(b)], Vec::new()))
}

/// The edges of `body` between faces of `faces` that run along `line` past its middle, where the winding
/// rule's result has those faces round that line; none where they are more than two.
pub(crate) fn of_faces(body: &Brep, faces: &[FaceId], line: [Point3; 2]) -> [Option<EdgeId>; 2] {
    let zone = body.resolution().zone().mm();
    let along = (line[1] - line[0]) * (1. / line[0].distance(line[1]));
    let middle = line[0] + (line[1] - line[0]) * 0.5;
    let mut found = body.edges().filter(|e| {
        let fins: Vec<Fin> = e.fins().collect();
        let round = matches!(&fins[..], [f, g] if f.face != g.face
            && faces.contains(&f.face)
            && faces.contains(&g.face));
        round
            && straight(body, e.id(), zone).is_some_and(|s| {
                let [t, u] = s.ends.map(|p| (p - middle).dot(along));
                let long = s.ends[0].distance(s.ends[1]);
                ((t - u).abs() - long).abs() <= zone && t.min(u) < 0. && t.max(u) > 0.
            })
    });
    let pair = [found.next(), found.next()].map(|e| e.map(Edge::id));
    if found.next().is_some() {
        return [None; 2];
    }
    pair
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::PlainCx;
    use scx_brep::{Document, UseGeom, compound};
    use scx_check::{Finding, Scope};
    use scx_curve::{Curve2, Line, Line2};
    use scx_num::frame::Frame;
    use scx_num::math::Affine;
    use scx_num::vector3d::Vec3;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::*;

    /// The edge of `b` with its middle at `p`.
    fn edge_at(b: &Brep, p: Point3) -> EdgeId {
        let mid = |e: &Edge<'_>| {
            let [u, v] = [e.start().point(), e.end().point()];
            u + (v - u) * 0.5
        };
        let found = b.edges().find(|e| mid(e).distance(p) < 1e-3);
        found.map(Edge::id).unwrap()
    }

    /// `b` with its edge `id` on the piece `on` of `curve`, which has the same ends, its images in both faces with it.
    fn put(b: &Brep, id: EdgeId, curve: &Curve, on: [f64; 2]) -> Brep {
        let to = Extent1d::new(on[0], on[1]).unwrap();
        let mut d = b.clone().into_draft();
        d.edge_mut(id).unwrap().shape = EdgeShape::Curve {
            curve: curve.clone(),
            interval: to,
        };
        for f in b.faces() {
            let uses = d.face_mut(f.id()).unwrap().loops.iter_mut();
            for u in uses.flat_map(|l| &mut l.uses).filter(|u| u.edge == id) {
                let UseGeom::Pcurve { curve, interval } = &mut u.geom else {
                    panic!("a use without a curve");
                };
                let [a, z] = [interval.min(), interval.max()].map(|t| curve.point(t));
                let along = (z - a) * (1. / to.length());
                *curve = Curve2::Line(Line2::new(a - along * to.min(), along).unwrap());
                *interval = to;
            }
        }
        d.finish_unoriented(&Document::default())
            .map_err(|u| u.cause)
            .unwrap()
            .0
    }

    /// Two pieces of one spline between the same two ends: one bows away from the pocket's edge, the other towards it.
    /// An edge moved from the first to the second is not the edge it was, whichever comes first on the spline and
    /// whichever edge is named first; each is its own, also beside a pocket's edge that only grows above it, or whose end
    /// is found again off by rounding (review 1320F).
    #[test]
    fn another_piece_of_the_same_spline_is_another_edge() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let mut made = |lo: [f64; 3], hi: [f64; 3]| {
            let at = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
            let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]].map(Length::from_mm);
            scx_make::block(&at, size, cx).unwrap().body
        };
        let x = 7. - 1.2e-5;
        let hollow = made([4.; 3], [x, 8., 5.7]);
        let pocket = made([7., -5., 5.], [11., 4., 20.]);
        let blocks = [9., 9.5].map(|top| made([0.; 3], [33., 27., top]));
        let [low, high] = blocks.map(|b| {
            [&hollow, &pocket].into_iter().fold(b, |b, c| {
                boolean(&b, c, BooleanOp::Subtract, cx).unwrap().body
            })
        });
        let own = edge_at(&low, Point3::new(x, 4., 4.85));
        let e = low.edge(own).unwrap();
        let [p, q] = [e.start().point(), e.end().point()];
        let mid = p + (q - p) * 0.5;
        let by = |d: f64| mid + Vec3::X * d;
        let bent = |d: f64| {
            let on = [p, by(-d), q, by(-1.), p, by(d), q].map(|p| [p.x, p.y, p.z]);
            let knots = vec![0., 0., 0., 1., 1., 2., 2., 3., 3., 3.];
            let knots = KnotVector::new(2, knots).unwrap();
            let spline = NurbsCurve::new(knots, on.to_vec(), None).unwrap();
            Curve::Nurbs(std::sync::Arc::new(spline))
        };
        let own_high = edge_at(&high, Point3::new(x, 4., 4.85));
        let zone = low.resolution().zone().mm();
        let stop = Stop::new();
        let pair = |b: &Brep, top: f64| {
            let ids = [
                edge_at(b, Point3::new(x, 4., 4.85)),
                edge_at(b, Point3::new(7., 4., 0.5 * (5. + top))),
            ];
            ids.map(|id| straight(b, id, zone).unwrap())
        };
        let kept = |was: (&Brep, f64), now: (&Brep, f64)| {
            let ([p, q], [s, r]) = (pair(was.0, was.1), pair(now.0, now.1));
            assert!(held_twice(was.0, &p, &q, zone, reach(&p, &q, zone)));
            assert!(held_twice(now.0, &s, &r, zone, reach(&s, &r, zone)));
            let kept = was_there(was.0, [&p, &q], now.0, [&s, &r], zone, &stop).unwrap();
            let swapped = was_there(was.0, [&q, &p], now.0, [&r, &s], zone, &stop).unwrap();
            assert_eq!(kept, swapped);
            kept
        };
        // turned, since the check does not see so slight a touch along the axes
        let axis = Vec3::new(1., 2., 0.5) * (1. / 5.25_f64.sqrt());
        let turn = Affine::rotation(Point3::new(1., 2., 3.), axis, 0.7).unwrap();
        let mut touches = |b: &Brep| {
            let mut d = b.edit();
            d.transform(&turn, &doc).unwrap();
            let f = scx_check::check(&d.finish(&doc).unwrap().0, cx, Scope::Full).unwrap();
            assert!(f.undecided.is_empty(), "{:?}", f.undecided);
            let touch = |f: &Finding| matches!(f, Finding::ShellsTouch { .. });
            assert!(f.list.iter().all(touch), "{:?}", f.list);
            !f.list.is_empty()
        };
        for (d, first, last) in [(6e-6, [0., 1.], [2., 3.]), (-6e-6, [2., 3.], [0., 1.])] {
            let spline = bent(d);
            let [away, near] = [first, last].map(|on| put(&low, own, &spline, on));
            let taller = [first, last].map(|on| put(&high, own_high, &spline, on));
            let [s, r] = pair(&away, 9.);
            assert!(clear(&away, &s, &r, zone, &stop).unwrap());
            let [s, r] = pair(&near, 9.);
            assert!(!clear(&near, &s, &r, zone, &stop).unwrap());
            assert!(!touches(&away) && touches(&near));
            assert!(!kept((&away, 9.), (&near, 9.)));
            for (b, t) in [&away, &near].into_iter().zip(&taller) {
                assert!(kept((b, 9.), (b, 9.)));
                assert!(kept((b, 9.), (t, 9.5)));
                // an end found again, off by as much as was seen on a turned body
                let (id, more) = (edge_at(t, Point3::new(7., 4., 7.25)), t.clone());
                let Some(EdgeShape::Curve { curve, interval }) = more.edge(id).map(Edge::shape)
                else {
                    panic!("an edge without a curve");
                };
                let on = [interval.min() - f64::EPSILON, interval.max()];
                assert!(kept((t, 9.5), (&put(t, id, curve, on), 9.5)));
            }
        }
    }

    /// A line that grows by nearly a zone towards a spline beside it is a longer edge, however far away its other end is:
    /// the rounding of that end is none of the near one's. The spline is nearest to the line just below its old end. An
    /// end found again off by rounding is the old one, at either height (review 1322A).
    #[test]
    fn a_far_end_lends_the_near_one_no_rounding() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let mut made = |lo: [f64; 3], hi: [f64; 3]| {
            let at = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
            let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]].map(Length::from_mm);
            scx_make::block(&at, size, cx).unwrap().body
        };
        let x = 7. - 14e-6;
        let on = [
            [x, 4., 4.],
            [x, 4., 5. - 11e-6],
            [7. - 7e-6, 4., 5. - 8.5e-6],
            [x, 4., 5. - 6e-6],
            [x, 4., 5.7],
        ];
        let [a, b, c, d, e] = on.map(|p| p[2]);
        let knots = KnotVector::new(1, vec![a, a, b, c, d, e, e]).unwrap();
        let bent = NurbsCurve::new(knots, on.to_vec(), None).unwrap();
        let bent = Curve::Nurbs(std::sync::Arc::new(bent));
        let beside = made([4.; 3], [x, 8., 5.7]);
        let beside = put(
            &beside,
            edge_at(&beside, Point3::new(x, 4., 4.85)),
            &bent,
            [a, e],
        );
        let line = Curve::Line(Line::new(Point3::new(7., 4., 0.), Vec3::Z).unwrap());
        let stop = Stop::new();
        for top in [9., 4_294_967_296.] {
            let upright = Point3::new(7., 4., 0.5 * (5. + top));
            let mut from = |z: f64| {
                let b = made([7., 4., z], [11., 8., top]);
                let b = put(&b, edge_at(&b, upright), &line, [z, top]);
                compound(&[&beside, &b], &doc).unwrap().0
            };
            let [old, long, again] = [5., 5. - 9.5e-6, 5_f64.next_down()].map(&mut from);
            let zone = old.resolution().zone().mm();
            let pair = |b: &Brep| {
                [Point3::new(x, 4., 4.85), upright]
                    .map(|p| straight(b, edge_at(b, p), zone).unwrap())
            };
            let [p, q] = pair(&old);
            // apart by sqrt(7^2 + 8.5^2) millionths of a mm, which the check's reach passes at the far end's height
            assert_eq!(clear(&old, &p, &q, zone, &stop).unwrap(), top < 10.);
            for (now, same) in [(&old, true), (&again, true), (&long, false)] {
                let [s, r] = pair(now);
                assert!(held_twice(now, &s, &r, zone, reach(&s, &r, zone)));
                assert!(same || !clear(now, &s, &r, zone, &stop).unwrap());
                let ask = |was: [&Straight; 2], now_: [&Straight; 2]| {
                    [
                        run_on(&old, was, now, now_, zone, &stop).unwrap(),
                        was_there(&old, was, now, now_, zone, &stop).unwrap(),
                    ]
                };
                assert_eq!(ask([&p, &q], [&s, &r]), [same; 2], "{top}");
                assert_eq!(ask([&q, &p], [&r, &s]), [same; 2], "{top}");
            }
        }
    }

    /// Each coordinate of an end is held to its own rounding, and none to more than a thousandth of the zone.
    #[test]
    fn an_end_is_found_again_only_to_the_rounding_of_each_coordinate() {
        let far = 4_294_967_296.;
        let zone = 1e-5;
        let up = |x: f64, z: f64, by: f64| {
            let line = Curve::Line(Line::new(Point3::new(x, 0., 0.), Vec3::Z).unwrap());
            let over = Extent1d::new(z - by, z).unwrap();
            found_again(&line, over, line.point(z), zone)
        };
        assert!(up(7., 5., f64::EPSILON * 4.));
        assert!(!up(7., 5., 1e-13));
        // a large coordinate that stands still, and one that moves by its own rounding, past the cap
        assert!(!up(far, 5., 9.5e-6));
        assert!(!up(7., far, 9.5e-7));
    }
}
