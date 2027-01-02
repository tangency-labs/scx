// Written for solidcorex. Apache-2.0.
//! The wedge a deleted round or chamfer leaves between two planar walls, closed by a
//! Boolean (the pin's `heal_by_wedge`, `crates/kernel/src/delete_face.rs`, over
//! `solidcore/src/gap_wedge.rs`, #23071).
//!
//! The planar closure grows the walls to the sharp corner they meet at, looking at the gap
//! alone. Where that corner lies past another face of the part (a pocket's rounded corner
//! beside the part's rounded side), the grown walls run through that face, and
//! [`delete_faces`](crate::delete_faces) refuses the patch
//! ([`DeleteRefusal::PatchIntersectsFace`](crate::DeleteRefusal::PatchIntersectsFace)). The
//! wedge closes the gap instead: the convex solid bounded by the planes of the face's
//! neighbours (each on the side of the face's middle) and by the plane through its two
//! straight edges (on the corner's side) is taken away from the body where the face's
//! outward side looks away from the corner (a pocket's round: the wedge is material), or
//! added where it looks at it (a round on a block's edge: the wedge is air). The Boolean
//! trims the wedge against every face of the body, so the walls stop at the part's side.
//!
//! For a chamfer the wedge is the gap exactly. For a round it also holds the segment
//! between the round and the plane through its straight edges, on the round's other side;
//! a point of it is confirmed already as the Boolean leaves it (air for a cut, material for
//! a union), and the face's middle is confirmed on the body's boundary, so the wedge differs
//! from the gap only where the Boolean changes nothing.
//!
//! Every step decides exactly what the pin decides, in the same order; a shape that is not
//! this one is `None` and the caller keeps its refusal. The wedge's planes are the
//! neighbours' stored planes, its corners their three-plane meets.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, PointClass};
use scx_boolean::{BooleanError, BooleanOp};
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, Changes, EdgeShape, Entity, Face, FaceId, Origin};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::Accuracy;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Surface, recognize};

use crate::delete::Deleted;
use crate::error::{LocalDefect, LocalError};

/// The face the gap is: a plane (a chamfer) or a cylinder along its straight edges (a round).
#[derive(Clone, Copy, Debug)]
enum GapFace {
    /// A plane, with its outward normal.
    Plane { n: Vec3 },
    /// A cylinder: a point on its axis, the axis's unit direction, its radius, and whether
    /// its outward normal points away from the axis.
    Cylinder {
        o: Point3,
        a: Vec3,
        r: f64,
        convex: bool,
    },
}

/// A neighbour's plane `n . p = d`.
#[derive(Clone, Copy, Debug)]
struct FacePlane {
    face: FaceId,
    n: Vec3,
    d: f64,
}

/// The wedge of a gap: the half-spaces `n . p <= d` whose intersection it is, each with the
/// neighbour whose plane it is (`None` for the plane through the straight edges).
#[derive(Clone, Debug)]
struct Wedge {
    sides: Vec<(Vec3, f64, Option<FaceId>)>,
    /// Air to be added (the corner on the face's outward side), not material taken away.
    add: bool,
    /// The face's middle: a point on the body's boundary.
    middle: Point3,
    /// For a round, the middle of the segment between it and the plane through its
    /// straight edges, already as the Boolean leaves it.
    segment: Option<Point3>,
}

/// The pin's `gap_wedge::wedge`: the wedge for the face `face` with straight edges `edges`
/// (two, parallel, apart) between two walls among `planes` (each holding one edge alone,
/// the two distinct), the other planes those the gap's ends lie on. `None` for any other
/// shape.
fn wedge(
    edges: [(Point3, Point3); 2],
    face: GapFace,
    planes: &[FacePlane],
    tol: f64,
) -> Option<Wedge> {
    let [(a0, a1), (b0, b1)] = edges;
    let u = (a1 - a0).normalized()?.as_vec();
    if (b1 - b0).cross(u).length() > tol || (b0 - a0).cross(u).length() <= tol {
        return None;
    }
    let on = |pl: &FacePlane, p: Point3| (pl.n.dot(p.to_vec()) - pl.d).abs() <= tol;
    let wall = |a: Point3, b: Point3| {
        let mut found = planes.iter().filter(|pl| on(pl, a) && on(pl, b));
        match (found.next(), found.next()) {
            (Some(w), None) => Some(*w),
            _ => None,
        }
    };
    let (pa, pb) = (wall(a0, a1)?, wall(b0, b1)?);
    if pa.face == pb.face {
        return None;
    }
    let c = Point3::affine_combination(&[(a0, 0.25), (a1, 0.25), (b0, 0.25), (b1, 0.25)]);
    let (m, normal, segment) = match face {
        GapFace::Plane { n } => (c, n, None),
        GapFace::Cylinder { o, a, r, convex } => {
            if a.cross(u).length() > 1e-9 || !r.is_finite() {
                return None;
            }
            let q = o + a * (c - o).dot(a);
            let out = (c - q).normalized()?.as_vec();
            let m = q + out * r;
            (m, if convex { out } else { -out }, Some(m.midpoint(c)))
        }
    };
    // The sharp corner where the walls meet, level with the middle.
    let den = pa.n.dot(pb.n.cross(u));
    if den.abs() < 1e-9 {
        return None;
    }
    let x = (pb.n.cross(u) * pa.d + u.cross(pa.n) * pb.d + pa.n.cross(pb.n) * u.dot(m.to_vec()))
        * (1.0 / den);
    let toward = normal.dot(x - m.to_vec());
    if !x.is_finite() || toward.abs() <= tol {
        return None;
    }
    let mut sides = Vec::with_capacity(planes.len() + 1);
    for pl in planes {
        let s = pl.n.dot(m.to_vec()) - pl.d;
        if s.abs() <= tol {
            return None;
        }
        sides.push(if s < 0.0 {
            (pl.n, pl.d, Some(pl.face))
        } else {
            (-pl.n, -pl.d, Some(pl.face))
        });
    }
    let k = u.cross(b0 - a0).normalized()?.as_vec();
    let kd = k.dot(a0.to_vec());
    let s = k.dot(x) - kd;
    if s.abs() <= tol {
        return None;
    }
    sides.push(if s < 0.0 {
        (k, kd, None)
    } else {
        (-k, -kd, None)
    });
    Some(Wedge {
        sides,
        add: toward > 0.0,
        middle: m,
        segment,
    })
}

/// The convex polyhedron `n . p <= d` over `sides`: its corners (every three planes' meet
/// inside the rest, those within `tol` taken as one) and, for each side that bounds it with
/// an area, the ring of its corners counter-clockwise seen from outside, with the side's
/// index. `None` where it has no volume.
#[allow(clippy::type_complexity)]
fn corners(
    sides: &[(Vec3, f64, Option<FaceId>)],
    tol: f64,
) -> Option<(Vec<Point3>, Vec<(usize, Vec<usize>)>)> {
    let mut pts: Vec<Point3> = Vec::new();
    let n = sides.len();
    for i in 0..n {
        for j in i + 1..n {
            for k in j + 1..n {
                let (a, b, c) = (sides.get(i)?, sides.get(j)?, sides.get(k)?);
                let den = a.0.dot(b.0.cross(c.0));
                if den.abs() < 1e-9 {
                    continue;
                }
                let x = (b.0.cross(c.0) * a.1 + c.0.cross(a.0) * b.1 + a.0.cross(b.0) * c.1)
                    * (1.0 / den);
                if !x.is_finite() || sides.iter().any(|s| s.0.dot(x) - s.1 > tol) {
                    continue;
                }
                let p = x.to_point();
                if pts.iter().all(|q| q.distance(p) > tol) {
                    pts.push(p);
                }
            }
        }
    }
    let mut rings = Vec::new();
    for (i, s) in sides.iter().enumerate() {
        let on: Vec<usize> = (0..pts.len())
            .filter(|&k| {
                pts.get(k)
                    .is_some_and(|p| (s.0.dot(p.to_vec()) - s.1).abs() <= tol)
            })
            .collect();
        if on.len() < 3 {
            continue;
        }
        let at = |k: usize| pts.get(k).copied().unwrap_or(Point3::ORIGIN);
        let w = 1.0 / on.len() as f64;
        let mid = Point3::affine_combination(&on.iter().map(|&k| (at(k), w)).collect::<Vec<_>>());
        let e1 = (at(*on.first()?) - mid).normalized()?.as_vec();
        let e2 = s.0.cross(e1);
        let mut ring: Vec<(f64, usize)> = on
            .iter()
            .map(|&k| {
                let d = at(k) - mid;
                (fmath::atan2(d.dot(e2), d.dot(e1)), k)
            })
            .collect();
        ring.sort_by(|p, q| p.0.total_cmp(&q.0).then(p.1.cmp(&q.1)));
        rings.push((i, ring.into_iter().map(|(_, k)| k).collect()));
    }
    (pts.len() >= 4 && rings.len() >= 4).then_some((pts, rings))
}

/// The gap face's two straight edges, as their end points: `None` unless exactly two of
/// its edges are lines.
fn straight_edges(body: &Brep, face: FaceId) -> Option<[(Point3, Point3); 2]> {
    let f = body.face(face)?;
    let mut lines = Vec::new();
    let mut seen = BTreeSet::new();
    for u in f.uses() {
        let e = u.record().edge;
        if !seen.insert(e) {
            continue;
        }
        let edge = body.edge(e)?;
        if let EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        } = edge.shape()
        {
            let [s, t] = edge.geometry().ends;
            lines.push((body.vertex(s)?.point(), body.vertex(t)?.point()));
        }
    }
    match lines[..] {
        [a, b] => Some([a, b]),
        _ => None,
    }
}

/// The plane `n . p = d` a face lies in: its own, or for a spline copy of a flat the one its net lies in
/// ([`Face::outward_flat_by`]), paid for before it is read. `None` for any other face.
fn flat_of(f: Face<'_>, budget: &mut Budget) -> Result<Option<(Vec3, f64)>, LocalError> {
    let flat = match f.surface() {
        Surface::Plane(pl) => Some((pl.frame().origin(), pl.frame().z().as_vec())),
        Surface::Nurbs(_) => f
            .outward_flat_by(|units| budget.charge(units))
            .map_err(CurveError::Exhausted)?
            .map(|(at, n, _)| (at, n)),
        _ => None,
    };
    Ok(flat.map(|(at, n)| (n, n.dot(at.to_vec()))))
}

/// What the gap face is, its normal turned out of the material (`flipped` where its surface's own
/// points in). A spline copy of a flat is read by [`flat_of`], one of a round as the cylinder it is proved
/// to be.
fn gap_face(
    f: Face<'_>,
    flipped: bool,
    budget: &mut Budget,
    (zone, stop): (Accuracy, &Stop),
) -> Result<Option<GapFace>, LocalError> {
    let known;
    let surface = match f.surface() {
        s @ Surface::Nurbs(net) => {
            if let Some((n, _)) = flat_of(f, budget)? {
                return Ok(Some(GapFace::Plane { n }));
            }
            known = recognize(s, &net.domain(), zone, budget, stop)?.map(|r| r.surface);
            known.as_ref()
        }
        s => Some(s),
    };
    Ok(match surface {
        Some(Surface::Plane(pl)) => {
            let n = pl.frame().z().as_vec();
            Some(GapFace::Plane {
                n: if flipped { -n } else { n },
            })
        }
        Some(Surface::Cylinder(q)) => Some(GapFace::Cylinder {
            o: q.frame().origin(),
            a: q.frame().z().as_vec(),
            r: q.radius().mm(),
            convex: (q.sense() == Sense::Forward) != flipped,
        }),
        _ => None,
    })
}

/// A face closed by its wedge ([`heal_by_wedge`]).
#[derive(Debug)]
pub(crate) struct Wedged {
    pub(crate) done: Done<Deleted>,
    /// The wedge was added, not taken away.
    pub(crate) add: bool,
    /// The solid added or taken away.
    pub(crate) solid: Prism,
}

/// A wedge's solid: what its sides `n . p <= d` leave, and its corners.
#[derive(Debug)]
pub(crate) struct Prism {
    sides: Vec<(Vec3, f64)>,
    pts: Vec<Point3>,
}

impl Prism {
    /// Whether the plane of a side of one has the whole other beyond it, or on it within `tol`, so that
    /// the two share no volume however the body is turned. Two that only an oblique plane would part are
    /// not told apart.
    pub(crate) fn apart(&self, other: &Self, tol: f64) -> bool {
        let parts = |a: &Self, b: &Self| {
            let beyond = |&(n, d): &(Vec3, f64)| b.pts.iter().all(|p| n.dot(p.to_vec()) >= d - tol);
            a.sides.iter().any(beyond)
        };
        parts(self, other) || parts(other, self)
    }
}

/// Whether the wedge `w` is a gap's of `body` ([`Wedge::middle`], [`Wedge::segment`]).
///
/// # Errors
///
/// The stop, or the spent budget.
fn fits(body: &Brep, w: &Wedge, budget: &mut Budget, cx: &Cx<'_>) -> Result<bool, LocalError> {
    let mut class = |p: Point3| match scx_bodyq::classify_witness_under(
        body,
        p,
        cx.settings.proofs,
        budget,
        cx.stop,
    ) {
        Ok(at) => Ok(Some(at)),
        Err(BodyqError::Cancelled) => Err(LocalError::Stopped),
        Err(e @ BodyqError::Exhausted { .. }) => Err(LocalDefect::Query(e).into()),
        Err(_) => Ok(None),
    };
    let Some(PointClass::On(_)) = class(w.middle)? else {
        return Ok(false);
    };
    let Some(p) = w.segment else {
        return Ok(true);
    };
    let Some(PointClass::In(r)) = class(p)? else {
        return Ok(false);
    };
    // between a round and its chord: material where the wedge is added, air where it is
    // taken away
    Ok(body.region(r).is_some_and(scx_brep::Region::is_solid) == w.add)
}

/// The wedge of the face `face` of `body`, confirmed against it, or `None` ([`heal_by_wedge`]).
fn confirmed(
    body: &Brep,
    face: FaceId,
    flipped: impl Fn(FaceId) -> Result<bool, LocalError>,
    tol: f64,
    (budget, cx): (&mut Budget, &mut Cx<'_>),
) -> Result<Option<Wedge>, LocalError> {
    let Some(f) = body.face(face) else {
        return Ok(None);
    };
    let Some(edges) = straight_edges(body, face) else {
        return Ok(None);
    };
    let zone = body.resolution().zone_accuracy();
    let Some(gap) = gap_face(f, flipped(face)?, budget, (zone, cx.stop))? else {
        return Ok(None);
    };
    // The neighbours' planes, by face, so the wedge is the same on every run.
    let mut planes: BTreeMap<FaceId, FacePlane> = BTreeMap::new();
    for u in f.uses() {
        let Some(edge) = body.edge(u.record().edge) else {
            return Ok(None);
        };
        for n in edge.fins().map(|x| x.face).filter(|&x| x != face) {
            let Some(beside) = body.face(n) else {
                return Ok(None);
            };
            let Some((z, d)) = flat_of(beside, budget)? else {
                return Ok(None);
            };
            planes.insert(n, FacePlane { face: n, n: z, d });
        }
    }
    let planes: Vec<FacePlane> = planes.into_values().collect();
    let Some(w) = wedge(edges, gap, &planes, tol) else {
        return Ok(None);
    };
    cx.rest_on_nets(body);
    if !fits(body, &w, budget, cx)? {
        return Ok(None);
    }
    Ok(Some(w))
}

/// The deletion of the one face `face` closed by its wedge, or `None` where the gap is not
/// one face between two walls, its wedge does not confirm against the body, or the Boolean
/// refuses (the caller keeps its refusal). Every neighbour must be a plane, as the
/// pin's planar heal that this one stands behind asks, or a flat net (a spline copy of one).
///
/// The wedge is read off `body` and added to or taken from `at`: `body` itself, or what other wedges of
/// it left, which still has the walls by their ids (a split keeps the id on one piece). The report counts
/// what was read of `body`; where there is no report, that work is in the scratch.
///
/// # Errors
///
/// [`LocalError::Stopped`] when the stop flag was set, and a spent budget as such: neither says that no
/// wedge closes the gap. A defect of `flipped`.
pub(crate) fn heal_by_wedge(
    body: &Brep,
    at: &Brep,
    face: FaceId,
    flipped: impl Fn(FaceId) -> Result<bool, LocalError>,
    tol: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<Wedged>, LocalError> {
    let since = cx.scratch.unreported();
    let mut budget = cx.budget();
    let found = confirmed(body, face, flipped, tol, (&mut budget, cx));
    // what was read of the body, whatever came of it, as the tool's own look is ([`crate::plug::made`])
    cx.scratch.note_charged(budget.used());
    cx.scratch.note_unreported(budget.used());
    let Some(w) = found? else {
        return Ok(None);
    };
    let Some((pts, rings)) = corners(&w.sides, tol) else {
        return Ok(None);
    };
    let ring_list: Vec<&Vec<usize>> = rings.iter().map(|(_, r)| r).collect();
    let made = crate::plug::made(cx, |cx| scx_make::polyhedron(&pts, &ring_list, cx));
    let Some(made) = made? else {
        return Ok(None);
    };
    // The wedge's faces lie on the neighbours' planes: their pieces are those neighbours.
    let side_face: BTreeMap<FaceId, Option<FaceId>> = made
        .faces
        .faces
        .iter()
        .zip(&rings)
        .map(|(&g, (i, _))| (g, w.sides.get(*i).and_then(|s| s.2)))
        .collect();
    let op = if w.add {
        BooleanOp::Union
    } else {
        BooleanOp::Subtract
    };
    let done = match scx_boolean::boolean(at, &made.body, op, cx) {
        Ok(done) => done,
        Err(BooleanError::Cancelled) => return Err(LocalError::Stopped),
        Err(e @ BooleanError::Exhausted { .. }) => return Err(LocalError::Boolean(e)),
        Err(_) => return Ok(None),
    };
    let mut changes = done.changes;
    tool_faces_as(&mut changes, |g| side_face.get(&g).copied().flatten());
    let mut report = done.report.kind();
    report.work += cx.scratch.take_unreported(since);
    Ok(Some(Wedged {
        done: Done::new(done.body, changes, report),
        add: w.add,
        solid: Prism {
            sides: w.sides.iter().map(|&(n, d, _)| (n, d)).collect(),
            pts,
        },
    }))
}

/// A Boolean's changes against a tool (operand 1) read as an edit of the body: a tool face
/// `map` names is that face of the body (its lineage `Origin::Face`), every other tool entity
/// is new (`Origin::Free`), and no coincidence with the tool is reported.
pub(crate) fn tool_faces_as(changes: &mut Changes, map: impl Fn(FaceId) -> Option<FaceId>) {
    let tool = scx_brep::Operand::from_raw(1);
    operand_faces_as(changes, |op, g| if op == tool { map(g) } else { None });
}

/// [`tool_faces_as`] over several Booleans composed into one edit, each tool its own operand:
/// a face of operand `op` that `map` names is that face of the body, every other operand
/// entity is new.
pub(crate) fn operand_faces_as(
    changes: &mut Changes,
    map: impl Fn(scx_brep::Operand, FaceId) -> Option<FaceId>,
) {
    operand_as(changes, |op, x| match x {
        Entity::Face(g) => map(op, g).map(Origin::Face).into_iter().collect(),
        _ => Vec::new(),
    });
}

/// [`operand_faces_as`] for any kind: an operand entity stands for the body's entities `map`
/// names (as many as it names), or is new where it names none.
pub(crate) fn operand_as(
    changes: &mut Changes,
    map: impl Fn(scx_brep::Operand, Entity) -> Vec<Origin>,
) {
    changes.map_operand_origins(map);
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, PlainCx, Scratch, Settings};
    use scx_make::Span;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};

    /// A prism on the corner at `at`, `size` along x and y, one high, turned by `turn` about z.
    fn prism(at: [f64; 2], size: f64, turn: f64) -> Prism {
        let (c, s) = (fmath::cos(turn), fmath::sin(turn));
        let to = |x: f64, y: f64, z: f64| Point3::new(c * x - s * y, s * x + c * y, z);
        let n = |x: f64, y: f64| Vec3::new(c * x - s * y, s * x + c * y, 0.0);
        let ([x, y], r) = (at, core::f64::consts::FRAC_1_SQRT_2);
        let sides = vec![
            (n(-1.0, 0.0), -x),
            (n(0.0, -1.0), -y),
            (n(1.0, 1.0) * r, (x + y + size) * r),
            (Vec3::new(0.0, 0.0, -1.0), 0.0),
            (Vec3::new(0.0, 0.0, 1.0), 1.0),
        ];
        let ends = [[x, y], [x + size, y], [x, y + size]];
        let pts = (ends.iter())
            .flat_map(|&[x, y]| [to(x, y, 0.0), to(x, y, 1.0)])
            .collect();
        Prism { sides, pts }
    }

    /// Two wedges that share volume, one inside the other or across it, aren't apart. Two with a gap, or a side
    /// in common, are, though their boxes meet once they are turned. Either may ask.
    #[test]
    fn two_wedges_are_apart_where_a_side_parts_them() {
        for turn in [0.0, 0.3, 1.1] {
            let a = prism([0.0, 0.0], 4.0, turn);
            for (at, size, apart) in [
                ([1.0, 1.0], 0.5, false),
                ([-1.0, 1.0], 2.0, false),
                ([0.0, 0.0], 4.0, false),
                ([-2.0, 0.0], 2.0, true),
                ([-3.0, 0.0], 2.0, true),
                ([2.5, 2.5], 1.0, true),
            ] {
                let b = prism(at, size, turn);
                let why = format!("{at:?} {size} {turn}");
                assert_eq!([a.apart(&b, 1e-9), b.apart(&a, 1e-9)], [apart; 2], "{why}");
            }
        }
    }

    fn plane(face: u32, n: [f64; 3], d: f64) -> FacePlane {
        FacePlane {
            face: FaceId::from_raw(face),
            n: Vec3::new(n[0], n[1], n[2]),
            d,
        }
    }

    /// The pin's own case: a chamfer along the top front edge of a 10-unit cube, 1 unit each
    /// way. The corner is the cube's edge, on the chamfer's outward side, so the wedge is
    /// added and is the gap.
    #[test]
    fn a_chamfer_on_a_block_edge_is_a_wedge_added() {
        let p = Point3::new;
        let edges = [
            (p(0.0, 0.0, 9.0), p(10.0, 0.0, 9.0)),
            (p(0.0, 1.0, 10.0), p(10.0, 1.0, 10.0)),
        ];
        let n = Vec3::new(0.0, -1.0, 1.0) * core::f64::consts::FRAC_1_SQRT_2;
        let planes = [
            plane(0, [0.0, -1.0, 0.0], 0.0),
            plane(1, [0.0, 0.0, 1.0], 10.0),
            plane(2, [-1.0, 0.0, 0.0], 0.0),
            plane(3, [1.0, 0.0, 0.0], 10.0),
        ];
        let w = wedge(edges, GapFace::Plane { n }, &planes, 1e-9).unwrap();
        assert!(w.add);
        assert_eq!(w.segment, None);
        let inside = |q: Point3| {
            w.sides
                .iter()
                .all(|(n, d, _)| n.dot(q.to_vec()) <= d + 1e-12)
        };
        assert!(inside(p(5.0, 0.0, 10.0)));
        assert!(inside(p(5.0, 0.25, 9.75)));
        assert!(!inside(p(5.0, 1.0, 9.0)));
        let (pts, rings) = corners(&w.sides, 1e-9).unwrap();
        // a triangular prism: six corners, two triangles and three quadrilaterals
        assert_eq!(pts.len(), 6);
        let mut sizes: Vec<usize> = rings.iter().map(|(_, r)| r.len()).collect();
        sizes.sort_unstable();
        assert_eq!(sizes, [3, 3, 4, 4, 4]);
    }

    /// Two straight edges that are not parallel are no gap between walls.
    #[test]
    fn edges_not_parallel_are_no_wedge() {
        let p = Point3::new;
        let edges = [
            (p(0.0, 0.0, 9.0), p(10.0, 0.0, 9.0)),
            (p(0.0, 1.0, 10.0), p(10.0, 2.0, 10.0)),
        ];
        let n = Vec3::new(0.0, -1.0, 1.0);
        assert!(wedge(edges, GapFace::Plane { n }, &[], 1e-9).is_none());
    }

    /// A 10 mm cube with one upright edge rounded by 2, and the round.
    fn rounded_cube() -> (Brep, FaceId) {
        let doc = Document::default();
        let p = Point2::new;
        let outline = vec![
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::line(p(10.0, 0.0), p(10.0, 8.0)),
            Segment::arc(p(8.0, 8.0), p(10.0, 8.0), p(8.0, 10.0), Sense::Forward),
            Segment::line(p(8.0, 10.0), p(0.0, 10.0)),
            Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
        ];
        let region = Region::new(outline, vec![], doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
        let mut plain = PlainCx::new();
        let made = scx_make::extrude(&region, &Frame::WORLD, span, &mut plain.cx(&doc));
        let body = made.unwrap().body;
        let round = |f: &Face<'_>| matches!(f.surface(), Surface::Cylinder(_));
        let face = body.faces().find(round).unwrap().id();
        (body, face)
    }

    /// The [`rounded_cube`], on every budget up to the first that gives the sharp
    /// cube back: each below it says that it ran out, in the look for the round's side as in the Boolean, and
    /// none that there is no wedge.
    #[test]
    fn a_wedge_short_of_budget_is_not_a_missing_one() {
        let doc = Document::default();
        let (body, face) = rounded_cube();
        let tol = doc.resolution().xsect().mm();
        let run = |limit| {
            let mut short = PlainCx::with_budget(limit);
            heal_by_wedge(&body, &body, face, |_| Ok(false), tol, &mut short.cx(&doc))
        };
        let mut limit = 0;
        let done = loop {
            match run(limit) {
                Ok(made) => break made.unwrap().done,
                Err(e) => assert!(e.spent(), "{limit}: {e:?}"),
            }
            limit += 1;
        };
        assert!(limit > 100, "{limit}");
        let volume = scx_mass::volume(
            &done.body,
            scx_mass::RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert!((volume.unwrap().value - 1000.0).abs() < 1e-6);
    }

    /// What the two looks at the [`rounded_cube`] cost, for the round's middle and for the point between it
    /// and its chord, is in the report beside the tool's look and the Boolean. Where a look runs out, it
    /// stands in the scratch, for a caller that pays for the try.
    #[test]
    fn a_wedges_looks_at_the_body_are_reported() {
        let (doc, stop) = (Document::default(), Stop::new());
        let (body, face) = rounded_cube();
        let tol = doc.resolution().xsect().mm();
        let run = |settings: Settings| {
            let mut scratch = Scratch::new();
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let healed = heal_by_wedge(&body, &body, face, |_| Ok(false), tol, cx);
            (healed, scratch.charged(), scratch.unreported())
        };

        let edges = straight_edges(&body, face).unwrap();
        let round = GapFace::Cylinder {
            o: Point3::new(8.0, 8.0, 0.0),
            a: Vec3::Z,
            r: 2.0,
            convex: true,
        };
        let beside: BTreeSet<FaceId> = (body.face(face).unwrap().uses())
            .flat_map(|u| u.edge().fins().map(|x| x.face))
            .collect();
        let planes: Vec<FacePlane> = (beside.into_iter())
            .filter_map(|n| match body.face(n)?.surface() {
                Surface::Plane(p) => {
                    let z = p.frame().z().as_vec();
                    let d = z.dot(p.frame().origin().to_vec());
                    Some(FacePlane { face: n, n: z, d })
                }
                _ => None,
            })
            .collect();
        let w = wedge(edges, round, &planes, tol).unwrap();
        let settings = Settings::new();
        let mut looks = Budget::unlimited();
        for p in [w.middle, w.segment.unwrap()] {
            let proofs = settings.proofs;
            scx_bodyq::classify_witness_under(&body, p, proofs, &mut looks, &stop).unwrap();
        }
        let looks = looks.used();

        let (pts, rings) = corners(&w.sides, tol).unwrap();
        let rings: Vec<&Vec<usize>> = rings.iter().map(|(_, r)| r).collect();
        let mut scratch = Scratch::new();
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let tool = crate::plug::made(cx, |cx| scx_make::polyhedron(&pts, &rings, cx));
        let tool = tool.unwrap().unwrap().body;
        let union = scx_boolean::boolean(&body, &tool, BooleanOp::Union, cx).unwrap();
        let rest = union.report.work + scratch.unreported();

        let (healed, _, left) = run(settings);
        assert_eq!(healed.unwrap().unwrap().done.report.work, looks + rest);
        assert_eq!(left, 0);
        for limit in 0..looks {
            let (healed, charged, left) = run(Settings::new().with_budget(limit));
            assert!(healed.unwrap_err().spent(), "{limit}");
            assert!(left > limit, "{left} of {limit}");
            assert_eq!(charged, left);
        }
    }
}
