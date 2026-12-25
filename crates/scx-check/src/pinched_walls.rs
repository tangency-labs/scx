// Written for solidcorex. Apache-2.0.
//! Walls that run through a point between their ends (row `PF7679`): [`run`] lists each NURBS face
//! drawn to one point across its middle, where the faces beside it are too, all the way round, as
//! [`Finding::FacePinched`].
//!
//! A loft of circles whose radius runs through 0 and back is a wall with every slice a circle. Its
//! two halves either side of the point meet there and nowhere else, so no two of its sheets lie
//! over each other ([`crate::fold`]) and no two of its faces cross. But the wall about that point
//! is two cones on one tip, no sheet, and there is no vertex to say so
//! ([`Finding::VertexNotManifold`] is the same body with one).
//!
//! **The test.** Three things, for a face over a net along either direction:
//!
//! - every slice of the net is one shape scaled ([`NurbsSurface::slice_scale`]) to an eighth of the
//!   zone, and the scale is proved of one sign on one side of a place and of the other on the other
//!   side. So the whole slice there is one point, to that accuracy;
//! - two uses of edges cross that slice in the face's plane, each once, and no other comes to it,
//!   so the slice is in the face from the one edge to the other;
//! - as a screen, the shape is scaled to more than twice the zone somewhere on either side, before
//!   the next such place: less is no room to tell a lobe from a point. That is the size of the
//!   whole slice's control points, not a bound on the width between the trims.
//!
//! One such face is not enough. A step's riser is drawn to a point where its two treads pass each
//! other and comes out the other way up, and the treads run on beside it: the wall is one sheet
//! there. So a face is listed only as one of a ring ([`ring`]): across each of its two edges is
//! the edge's one other use, whose face is drawn to a point at the same place on the edge, and so
//! on from face to face until the first is reached by its other edge, every point of the ring within
//! the zone of every other. Two places on an edge are the same where they are one parameter, or
//! where all of the edge between them is proved within the zone of both points ([`stays`]): an edge
//! that goes away and comes back leaves two places, however near their points are. A round wall is a ring by itself, its seam's two uses across from each
//! other. Two points of one face do not make a ring, however near, and an edge of more than two
//! uses is not crossed. Then a closed curve round the wall is one point, with wall on both sides.
//!
//! The signs and the stretches of edge are proved in interval arithmetic; the sizes and the places
//! on the edges are read in doubles. A wall not of one shape scaled, and one whose edges at the point are not straight in its parameters, is not asked.
//! Solidcore's check has no such test and calls these bodies valid.
//!
//! [`NurbsSurface::slice_scale`]: scx_nurbs_surface::NurbsSurface::slice_scale

use scx_brep::{Brep, EdgeId, EdgeShape, Face, FaceId, Fin, UseGeom};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;

use crate::error::CheckError;
use crate::findings::Finding;

/// At how many places on either side of a pinch the wall's width is read.
const PLACES: u32 = 8;

/// A face drawn to a point.
struct Pinch {
    face: FaceId,
    at: Point3,
    /// The uses its slice there runs between.
    sides: [Side; 2],
}

/// Where the slice of a pinch ends.
#[derive(Clone, Copy)]
struct Side {
    edge: EdgeId,
    fin: Fin,
    /// The edge's other use, where it has just the one.
    across: Option<Fin>,
    /// Where on the edge, by the edge's own parameter.
    place: f64,
}

/// The faces of `body` that are pinched.
pub(crate) fn run(
    body: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Finding>, CheckError> {
    let zone = body.resolution().zone().mm();
    let mut found = Vec::new();
    for face in body.faces() {
        let Surface::Nurbs(net) = face.surface() else {
            continue;
        };
        stop.check().map_err(|_| CheckError::Cancelled)?;
        budget
            .charge(net.points().points().len() as u64)
            .map_err(|e| CheckError::Exhausted { limit: e.limit })?;
        // perf: one pass over the net in doubles, twice; the rest only for a net whose slices turn
        // against each other (PF7679).
        if net.slices_may_turn(ParamAxis::U) {
            pinches(face, net, true, zone, &mut found);
        }
        if net.slices_may_turn(ParamAxis::V) {
            pinches(face, &net.swapped(), false, zone, &mut found);
        }
    }
    let near = |p: &Pinch, q: &Pinch| p.at.distance(q.at) <= zone;
    // perf: one enclosure of an edge for each hop between two places that are not one parameter.
    let joined = |edge: EdgeId, places: [f64; 2], at: [Point3; 2]| {
        body.edge(edge).is_some_and(|e| match e.shape() {
            EdgeShape::Curve { curve, .. } => stays(curve, places, at, zone),
            EdgeShape::Collapsed => false,
        })
    };
    Ok((0..found.len())
        .filter(|&k| {
            let ring = ring(&found, k, joined);
            ring.is_some_and(|all| all.iter().all(|p| all.iter().all(|q| near(p, q))))
        })
        .filter_map(|k| found.get(k))
        .map(|p| Finding::FacePinched {
            face: p.face,
            at: p.at,
        })
        .collect())
}

/// Whether `places` on `curve` are one, or all of it between them is proved within `zone` of both
/// points `at`; `false` is no answer.
fn stays(curve: &Curve, [a, b]: [f64; 2], at: [Point3; 2], zone: f64) -> bool {
    if a.total_cmp(&b).is_eq() {
        return true;
    }
    let between = curve.enclose_over(a.min(b), a.max(b));
    at.into_iter().all(|p| {
        let far = |x: Ivl, p: f64| {
            let by = x - Ivl::from(p);
            by.lo.abs().max(by.hi.abs())
        };
        let off = [
            far(between.x, p.x),
            far(between.y, p.y),
            far(between.z, p.z),
        ];
        norm3_upper(off) <= zone
    })
}

/// The pinch of `all`, and which of its sides, that ends nearest on the edge to side `s` of pinch
/// `k`, among those that end on the edge's other use.
fn nearest(all: &[Pinch], (k, s): (usize, usize)) -> Option<(usize, usize)> {
    let side = all.get(k)?.sides.get(s)?;
    let across = side.across?;
    all.iter()
        .enumerate()
        .flat_map(|(j, q)| q.sides.iter().enumerate().map(move |(r, t)| ((j, r), t)))
        .filter(|(_, t)| t.edge == side.edge && t.fin == across)
        .map(|(at, t)| (at, (t.place - side.place).abs()))
        .min_by(|a, b| a.1.total_cmp(&b.1))
        .map(|(at, _)| at)
}

/// The pinches met from pinch `k` across its second side and on, until it is reached again across
/// its first; `None` where that does not happen. Two sides are across from each other where each is
/// the [`nearest`] to the other, which only proposes them, and they are `joined`: at one place of
/// their edge, given the two places and the two points.
fn ring(
    all: &[Pinch],
    k: usize,
    joined: impl Fn(EdgeId, [f64; 2], [Point3; 2]) -> bool,
) -> Option<Vec<&Pinch>> {
    let mut out = Vec::new();
    let mut at = (k, 1);
    // Each side has one across from it at most, so no pinch is met twice before `k`.
    for _ in 0..all.len() {
        out.push(all.get(at.0)?);
        let next = nearest(all, at)?;
        if nearest(all, next)? != at {
            return None;
        }
        let (p, q) = (all.get(at.0)?, all.get(next.0)?);
        let (s, t) = (p.sides.get(at.1)?, q.sides.get(next.1)?);
        if !joined(s.edge, [s.place, t.place], [p.at, q.at]) {
            return None;
        }
        if next.0 == k {
            return (next.1 == 0).then_some(out);
        }
        at = (next.0, 1 - next.1);
    }
    None
}

/// Adds the places where `face`, over `net` with its slices along u, is drawn to a point. `as_is`:
/// `net` is the face's surface, else that with its parameters exchanged.
fn pinches(
    face: Face<'_>,
    net: &NurbsSurface<3>,
    as_is: bool,
    zone: f64,
    found: &mut Vec<Pinch>,
) -> Option<()> {
    let scale = net.slice_scale()?;
    if scale.off() > 0.125 * zone {
        return None;
    }
    let signed: Vec<(f64, f64, bool)> = scale
        .signs()?
        .into_iter()
        .filter_map(|c| Some((c.from, c.to, c.sign?)))
        .collect();
    let places: Vec<f64> = signed
        .windows(2)
        .filter_map(|w| match *w {
            [(from, _, a), (_, to, b)] if a != b => scale.zero([from, to], b),
            _ => None,
        })
        .collect();
    let dom = net.domain();
    for (k, &v) in places.iter().enumerate() {
        let Some((sides, [below, above])) = beside(face, as_is, v) else {
            continue;
        };
        let last = k.checked_sub(1).and_then(|k| places.get(k));
        let next = places.get(k + 1);
        let ends = [
            last.map_or(below, |&l| l.max(below)),
            next.map_or(above, |&n| n.min(above)),
        ];
        let wide = |end: f64| {
            (1..=PLACES).any(|i| {
                let at = v + (end - v) * f64::from(i) / f64::from(PLACES);
                scale.reach(at).is_some_and(|r| r > 2.0 * zone)
            })
        };
        let u = f64::midpoint(dom.x_min(), dom.x_max());
        if let (true, true, Ok(at)) = (
            wide(ends[0]),
            wide(ends[1]),
            net.point([u, v], [Approach::Above; 2]),
        ) {
            found.push(Pinch {
                face: face.id(),
                at: Point3::from_array(at),
                sides,
            });
        }
    }
    Some(())
}

/// The two uses the slice of `face` at `v` runs between, and how far both go on below and above
/// it; `None` where other than two straight uses, each once, come to it.
fn beside(face: Face<'_>, as_is: bool, v: f64) -> Option<([Side; 2], [f64; 2])> {
    let (mut sides, mut ends) = (Vec::new(), [f64::NEG_INFINITY, f64::INFINITY]);
    for u in face.uses() {
        let UseGeom::Pcurve { curve, interval } = u.geom() else {
            return None;
        };
        let height = |t: Ivl| {
            let p = curve.point_over(t);
            if as_is { p.y } else { p.x }
        };
        let all = height(Ivl::new(interval.min(), interval.max()));
        if all.hi < v || v < all.lo {
            continue;
        }
        let (a, b) = (
            height(Ivl::from(interval.min())),
            height(Ivl::from(interval.max())),
        );
        let (low, high) = if a.hi < b.lo { (a, b) } else { (b, a) };
        if !(matches!(curve, Curve2::Line(_)) && low.hi < v && v < high.lo) {
            return None;
        }
        ends = [ends[0].max(low.hi), ends[1].min(high.lo)];
        // A line's height is linear in its parameter, which is the edge's.
        let part = (v - a.mid()) / (b.mid() - a.mid());
        let mut others = u.edge().fins().filter(|&f| f != u.fin());
        let across = others.next().filter(|_| others.next().is_none());
        sides.push(Side {
            edge: u.edge().id(),
            fin: u.fin(),
            across,
            place: interval.min() + (interval.max() - interval.min()) * part,
        });
    }
    let sides: [Side; 2] = sides.try_into().ok()?;
    Some((sides, ends))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_num::frame::Sense;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::*;

    const ZONE: f64 = 1e-5;

    /// An edge that goes a millimetre away and comes back beside itself: between 0.1 and 0.9 it
    /// moves half a zone in all.
    fn detour() -> Curve {
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let x = 0.3125 * ZONE;
        let points = vec![[0.0; 3], [x, 0.0, 2.0], [2.0 * x, 0.0, 0.0]];
        Curve::Nurbs(NurbsCurve::new(knots, points, None).unwrap().into())
    }

    fn on(curve: &Curve, place: f64) -> Point3 {
        let p = curve.point_over(Ivl::from(place));
        Point3::new(p.x.mid(), p.y.mid(), p.z.mid())
    }

    /// Whether every pinch of `all` is in a ring, each edge being `curve`.
    fn rings(all: &[Pinch], curve: &Curve) -> bool {
        let joined = |_, places, at| stays(curve, places, at, ZONE);
        (0..all.len()).all(|k| ring(all, k, joined).is_some_and(|r| r.len() == all.len()))
    }

    /// Faces 0 and 1 between edges 0 and 1, pinched where they are at `a` and at `b` on both.
    fn two_faces(curve: &Curve, [a, b]: [f64; 2]) -> Vec<Pinch> {
        let fin = |face: u32, edge: u32| {
            let sense = if (face + edge).is_multiple_of(2) {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            Fin::new(FaceId::from_raw(face), sense)
        };
        let side = |face: u32, edge: u32, place: f64| Side {
            edge: EdgeId::from_raw(edge),
            fin: fin(face, edge),
            across: Some(fin(1 - face, edge)),
            place,
        };
        [(0, a), (1, b)]
            .map(|(face, place)| Pinch {
                face: FaceId::from_raw(face),
                at: on(curve, place),
                sides: [side(face, 0, place), side(face, 1, place)],
            })
            .into()
    }

    /// One face pinched across its seam, whose uses are at `a` and at `b`.
    fn seam(curve: &Curve, [a, b]: [f64; 2]) -> Vec<Pinch> {
        let face = FaceId::from_raw(0);
        let [one, other] = [Sense::Forward, Sense::Reversed].map(|s| Fin::new(face, s));
        let side = |fin, across, place| Side {
            edge: EdgeId::from_raw(0),
            fin,
            across: Some(across),
            place,
        };
        vec![Pinch {
            face,
            at: on(curve, a),
            sides: [side(one, other, a), side(other, one, b)],
        }]
    }

    /// Two places on an edge that goes away between them do not join, though their points are half
    /// a zone apart and each is the only one there is for the other. One place does, and so do two
    /// with a short residual of the edge between them. The same for a seam's two uses (PF7679).
    #[test]
    fn a_ring_is_joined_at_one_place_of_each_edge() {
        let curve = detour();
        let apart = on(&curve, 0.1).distance(on(&curve, 0.9));
        assert!((apart - 0.5 * ZONE).abs() < 1e-3 * ZONE, "{apart}");
        for (places, joins) in [
            ([0.1, 0.9], false),
            ([0.1, 0.1], true),
            ([0.1, 0.1 + 1e-6], true),
            ([0.1 + 1e-6, 0.1], true),
            // 3.2e-5 mm of the edge, more than the zone.
            ([0.1, 0.1 + 1e-5], false),
        ] {
            assert_eq!(
                rings(&two_faces(&curve, places), &curve),
                joins,
                "{places:?}"
            );
            assert_eq!(rings(&seam(&curve, places), &curve), joins, "{places:?}");
        }
    }
}
