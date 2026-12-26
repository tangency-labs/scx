// Written for solidcorex. Apache-2.0.
//! The corner Roll-over at a ledge (row `PF901` group 9; the pin's #10876 and #16286,
//! `rollover::classify_roll_over` with `RollOverKind::Ledge`). A convex round `B1` ends
//! square on its end face `E` at a cliff, and the concave round `B2`, between `E` and the
//! plane face `T` both rounds are cut from, rolls over it: two passes, `B1` first
//! ([`super::cusp::roll`]), and what is left of `B2` with `B1`'s end arc on `E` is one
//! concave chain of a line and an arc. Its ball sweeps a torus about `B1`'s axis, trimmed
//! by the cliff faces continued.
//!
//! **The end face is one face** ([`level`]). The first pass ends `B1` in the plane of `E`,
//! beyond `E`'s own boundary, so its end is a cap beside `E` on one plane with it (the pin
//! extends `E` itself there). The chain's faces beside it are then `E` on the line and the cap
//! on the arc, two faces a rail would have to cross between at the vertex they share. The
//! cap is merged into `E` first, where the two are proved one plane.

use std::collections::BTreeSet;

use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, Draft, EdgeId, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Surface, plane_bound};

use super::cusp::{RollKind, RollOver};
use crate::corner::{MixedRing, PIN_TANGENCY_SIN};
use crate::plan::{Character, character};
use crate::retried::Retried;
use crate::{Bend, BlendAsk, InsertError, Plan};

/// The ledges of `plan`'s corners (the pin's `classify_roll_over`): a [`MixedRing`] of four
/// edges that is a [`ledge`]. Work: that test's, at such corners only.
///
/// # Errors
///
/// A spent budget or a stop while the ring's faces are read.
pub(crate) fn ledges(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<Vec<RollOver>>, InsertError> {
    let (mut found, mut retried) = (Vec::new(), None);
    for corner in plan.corners() {
        let Some(ring) = crate::corner::mixed_ring(body, plan, asks, corner) else {
            continue;
        };
        if ledge(body, &ring, corner.vertex(), tol, budget, stop)?.owing(&mut retried) {
            found.push(RollOver {
                vertex: corner.vertex(),
                kind: RollKind::Ledge,
                convex: ring.convex,
                concave: ring.concave,
            });
        }
    }
    Ok(Retried {
        value: found,
        retried,
    })
}

/// Whether `ring` at `v` is a ledge, each test to the pin's tangency:
///
/// - the cliff (`F1` and the face beyond it) runs on smoothly across the seam at `v`;
/// - its rim, the edge beyond, is sharp and not concave;
/// - `E` is a plane (as `T` is);
/// - `B1`'s edge is a line, along `E`'s normal;
/// - `F1` is a plane, or a cylinder whose axis runs along `B1`'s edge.
fn ledge(
    body: &Brep,
    ring: &MixedRing,
    v: VertexId,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<bool>, InsertError> {
    let Some(rim) = ring.beyond else {
        return Ok(Retried::clean(false));
    };
    let (Some(e), Some(f1), Some(along)) = (
        body.face(ring.f2),
        body.face(ring.f1),
        crate::runout::leaving(body, ring.convex, v),
    ) else {
        return Ok(Retried::clean(false));
    };
    let parallel = |p: Vec3| p.cross(along).length() <= PIN_TANGENCY_SIN;
    let square = matches!(e.surface(), Surface::Plane(p) if parallel(p.frame().z().as_vec()));
    let ruled_along = match f1.surface() {
        Surface::Plane(_) => true,
        Surface::Cylinder(c) => parallel(c.frame().z().as_vec()),
        _ => false,
    };
    if !square || !ruled_along || !crate::corner::straight(body, ring.convex, tol) {
        return Ok(Retried::clean(false));
    }
    let mut retried = None;
    let value = crate::corner::smooth_at(body, ring.seam, v, budget, stop)?.owing(&mut retried)
        && !crate::corner::smooth_at(body, rim, v, budget, stop)?.owing(&mut retried)
        && !matches!(
            character(body, rim, 0.0, budget, stop),
            Ok(Character::Sharp(Bend::Concave))
        );
    Ok(Retried { value, retried })
}

/// `body` with the end faces of `plan`'s concave chains made one where two links of a chain
/// meet (module docs), and the edit's changes: where an unasked edge leaves the vertex two
/// concave links share, between a face of each, both planes, the later face proved within the
/// approximation tolerance of the other's plane over its box. `None` where there is none, or
/// where a merge is not exact.
pub(crate) fn level(body: &Brep, plan: &Plan, cx: &Cx<'_>) -> Option<(Brep, Changes)> {
    let asked: BTreeSet<EdgeId> = plan
        .chains()
        .iter()
        .flat_map(|c| c.chain().links().iter().flat_map(|l| l.pieces().iter()))
        .collect();
    let mut splits = BTreeSet::new();
    for planned in plan.chains() {
        let links = planned.chain().links();
        for (a, b) in links.iter().zip(links.iter().cycle().skip(1)) {
            let pair = [a.end_piece(true), b.end_piece(false)];
            if pair
                .iter()
                .all(|&e| crate::corner::bend_of(plan, e) == Some(Bend::Concave))
            {
                splits.extend(between(body, &asked, pair));
            }
        }
    }
    if splits.is_empty() {
        return None;
    }
    let mut draft = body.edit();
    let mut survivors = BTreeSet::new();
    for split in splits {
        // an edge an earlier merge took with the pair's others
        let Some(edge) = draft.edge(split) else {
            continue;
        };
        let mut faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
        faces.sort_unstable();
        let &[kept, moved] = faces.as_slice() else {
            return None;
        };
        // a face that took another's loops is no longer the one its box is of
        if kept != moved && (survivors.contains(&moved) || !onto(body, &mut draft, moved, kept, cx))
        {
            return None;
        }
        draft.merge_faces_across(split, &asked, cx.doc).ok()?;
        survivors.insert(kept);
    }
    let (out, changes) = draft.finish(cx.doc).ok()?;
    Some((out, changes))
}

/// The unasked edges at the vertex `a` and `b` share that lie between a plane face of `a`
/// alone and a plane face of `b` alone.
fn between(body: &Brep, asked: &BTreeSet<EdgeId>, [a, b]: [EdgeId; 2]) -> Vec<EdgeId> {
    let (Some(ea), Some(eb)) = (body.edge(a), body.edge(b)) else {
        return Vec::new();
    };
    let of = |e: &scx_brep::Edge<'_>| e.fins().map(|f| f.face).collect::<BTreeSet<_>>();
    let (fa, fb) = (of(&ea), of(&eb));
    let flat = |f: &FaceId| {
        body.face(*f)
            .is_some_and(|x| matches!(x.surface(), Surface::Plane(_)))
    };
    let mut found = Vec::new();
    for v in ea.ends().into_iter().filter(|v| eb.ends().contains(v)) {
        let Some(v) = body.vertex(v) else { continue };
        for e in v.edges().filter(|e| !asked.contains(&e.id())) {
            let at = of(&e);
            let one = |own: &BTreeSet<FaceId>, not: &BTreeSet<FaceId>| {
                at.iter().any(|f| own.contains(f) && !not.contains(f))
            };
            if at.len() == 2 && at.iter().all(flat) && one(&fa, &fb) && one(&fb, &fa) {
                found.push(e.id());
            }
        }
    }
    found
}

/// Writes `moved`, a plane face of `body`, on `kept`'s plane, turned over where the two bound
/// their shells from opposite sides. Whether it is: not where it is farther from that plane
/// over its box than the approximation tolerance, its sides are other shells, or a pcurve
/// there is not exact.
fn onto(body: &Brep, draft: &mut Draft, moved: FaceId, kept: FaceId, cx: &Cx<'_>) -> bool {
    let (Some(m), Some(k)) = (body.face(moved), body.face(kept)) else {
        return false;
    };
    let (sides, [front, back]) = (m.record().sides, k.record().sides);
    let turned = sides != [front, back];
    if turned && sides != [back, front] {
        return false;
    }
    let plane = k.surface().clone();
    let towards = if turned {
        plane.reversed(ParamAxis::V).0
    } else {
        plane.clone()
    };
    let (Surface::Plane(from), Surface::Plane(to), Some(bx)) =
        (m.surface(), &towards, m.bounding_box())
    else {
        return false;
    };
    if !plane_bound(from, to, &bx).is_ok_and(|d| d <= cx.doc.resolution().approx().mm()) {
        return false;
    }
    let written = draft.edit_face(moved, |rec| {
        rec.surface = plane;
        rec.sides = [front, back];
        if turned {
            for l in &mut rec.loops {
                l.uses.reverse();
                for u in &mut l.uses {
                    u.sense = match u.sense {
                        Sense::Forward => Sense::Reversed,
                        Sense::Reversed => Sense::Forward,
                    };
                }
            }
        }
    });
    written.is_some() && draft.write_pcurves(moved, cx.doc).is_ok()
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
mod tests {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_brep::{Document, EdgeShape};
    use scx_make::{Span, block, cone, cylinder, extrude};
    use scx_num::fmath;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Point3;
    use scx_planar::{Region, Segment, Sense as Turn};
    use scx_surface::blend::Section;

    use super::*;
    use crate::Size;

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    fn v(x: f64, y: f64, z: f64) -> Vec3 {
        Vec3::new(x, y, z)
    }

    fn at(o: [f64; 3], z: Vec3, x: Vec3) -> Frame {
        Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap()
    }

    /// `profile` in x and z, swept along y from `lo` to `hi`.
    fn along_y(profile: Vec<Segment>, lo: f64, hi: f64, cx: &mut Cx<'_>) -> Brep {
        let region = Region::new(profile, Vec::new(), cx.doc.resolution()).unwrap();
        let f = at([0.0; 3], v(0.0, -1.0, 0.0), v(1.0, 0.0, 0.0));
        extrude(&region, &f, Span::new(mm(-hi), mm(-lo)), cx)
            .unwrap()
            .body
    }

    fn lines(points: &[(f64, f64)]) -> Vec<Segment> {
        (points.iter().zip(points.iter().cycle().skip(1)))
            .map(|(a, b)| Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1)))
            .collect()
    }

    /// One way a stair's corner differs from a ledge.
    #[derive(Debug, Clone, Copy)]
    enum Off {
        Nothing,
        /// The riser's wall leans away over the seam, in degrees.
        Wall(f64),
        /// The riser's front leans back, in degrees.
        Front(f64),
        /// The riser's front is a cylinder about an upright axis.
        RoundFront,
        /// The slab's top is a cylinder about an axis along the convex edge.
        RoundTop,
        /// The slab's wall is a cylinder about an upright axis, so the convex edge is an arc.
        ArcEdge,
        /// The slab's wall is a cone, the convex edge one of its rulings.
        ConeWall,
    }

    /// The pin's stair twin with `off`: the slab under z = 0 from y = -10 to 10 and the riser
    /// on it from y = 0, their walls at x = 0, the corner at the origin. The riser's wall
    /// leans a degree unless said otherwise, so the seam is an edge.
    fn stair(off: Off, cx: &mut Cx<'_>) -> Brep {
        let up = v(0.0, 0.0, 1.0);
        let x = v(1.0, 0.0, 0.0);
        let join =
            |a: &Brep, b: &Brep, o: BooleanOp, cx: &mut Cx<'_>| boolean(a, b, o, cx).unwrap().body;
        let lean = match off {
            Off::Wall(a) => a,
            _ => 1.0,
        };
        let lean = fmath::tan(lean.to_radians());
        let p = Point2::new;
        let wall = |z: f64| p(lean * z, z);
        let slab = match off {
            Off::RoundTop => {
                // the top sinks from x = 0 on, about (0, -40)
                let h = (1600.0f64 - 100.0).sqrt() - 40.0;
                let profile = vec![
                    Segment::line(p(0.0, -10.0), p(10.0, -10.0)),
                    Segment::line(p(10.0, -10.0), p(10.0, h)),
                    Segment::arc(p(0.0, -40.0), p(10.0, h), p(0.0, 0.0), Turn::Forward),
                    Segment::line(p(0.0, 0.0), p(0.0, -10.0)),
                ];
                along_y(profile, -10.0, 10.0, cx)
            }
            Off::ArcEdge => {
                let post = at([40.0, 0.0, -10.0], up, x);
                let post = cylinder(&post, mm(40.0), mm(10.0), cx).unwrap().body;
                let cut = block(
                    &at([-5.0, -10.0, -20.0], up, x),
                    [15.0, 20.0, 40.0].map(mm),
                    cx,
                );
                join(&post, &cut.unwrap().body, BooleanOp::Intersect, cx)
            }
            Off::ConeWall => {
                let (s, c) = fmath::sin_cos(10f64.to_radians());
                let wide = along_y(
                    lines(&[(-8.0, -10.0), (10.0, -10.0), (10.0, 0.0), (-8.0, 0.0)]),
                    -10.0,
                    10.0,
                    cx,
                );
                let pit = at([0.0, -30.0, 0.0], v(-s, c, 0.0), up);
                let radii = [mm(0.0), mm(60.0 * s / c)];
                let pit = cone(&pit, radii, mm(60.0), cx).unwrap().body;
                join(&wide, &pit, BooleanOp::Subtract, cx)
            }
            _ => along_y(
                lines(&[(0.0, -10.0), (10.0, -10.0), (10.0, 0.0), (0.0, 0.0)]),
                -10.0,
                10.0,
                cx,
            ),
        };
        // the riser, sunk into the slab beside the wall only as far as the slab's top sinks
        let foot = match off {
            Off::RoundTop => vec![
                Segment::arc(
                    p(0.0, -40.0),
                    p(0.0, 0.0),
                    p(10.0, (1600.0f64 - 100.0).sqrt() - 40.0),
                    Turn::Reversed,
                ),
                Segment::line(p(10.0, (1600.0f64 - 100.0).sqrt() - 40.0), p(10.0, 10.0)),
            ],
            _ => lines(&[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0)])[..2].to_vec(),
        };
        let mut profile = foot;
        profile.push(Segment::line(p(10.0, 10.0), wall(10.0)));
        profile.push(Segment::line(wall(10.0), p(0.0, 0.0)));
        let riser = match off {
            Off::Front(a) => {
                let long = along_y(profile, -5.0, 10.0, cx);
                let (s, c) = fmath::sin_cos(a.to_radians());
                // the half space in front of the plane through the corner leaning back
                let front = at([-20.0, 0.0, 0.0], v(0.0, s, c), x);
                let front = at(
                    [-20.0, -40.0 * c, 40.0 * s],
                    front.z().as_vec(),
                    front.x().as_vec(),
                );
                let low = v(0.0, -20.0 * s, -20.0 * c);
                let o = front.origin() + low;
                let front = at([o.x, o.y, o.z], front.z().as_vec(), x);
                let front = block(&front, [60.0, 40.0, 60.0].map(mm), cx).unwrap().body;
                join(&long, &front, BooleanOp::Subtract, cx)
            }
            Off::RoundFront => {
                let long = along_y(profile, -5.0, 10.0, cx);
                let post = at([0.0, 40.0, -10.0], up, x);
                let post = cylinder(&post, mm(40.0), mm(30.0), cx).unwrap().body;
                join(&long, &post, BooleanOp::Intersect, cx)
            }
            Off::ArcEdge => {
                // a cone on the slab wall's own rim
                let radii = [mm(40.0), mm(40.0 - 10.0 * lean)];
                let post = cone(&at([40.0, 0.0, 0.0], up, x), radii, mm(10.0), cx);
                let cut = block(
                    &at([-5.0, 0.0, -5.0], up, x),
                    [15.0, 10.0, 20.0].map(mm),
                    cx,
                );
                let (post, cut) = (post.unwrap().body, cut.unwrap().body);
                join(&post, &cut, BooleanOp::Intersect, cx)
            }
            _ => along_y(profile, 0.0, 10.0, cx),
        };
        join(&slab, &riser, BooleanOp::Union, cx)
    }

    /// Whether the corner of `stair(off)` is a ledge, its two edges asked at 1.
    fn is_ledge(off: Off) -> bool {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let b = stair(off, &mut cx);
        let corner = b
            .vertices()
            .find(|x| x.point().to_vec().length() <= 1e-9)
            .unwrap();
        // the two edges of the slab's top, the third of the corner's faces being off it
        let top = |e: &scx_brep::Edge<'_>| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let q = curve.point(0.5 * (interval.min() + interval.max()));
            q.z.abs() <= 1.3 && (q.y < -1.0 || q.x > 1.0)
        };
        let edges: Vec<EdgeId> = corner.edges().filter(top).map(scx_brep::Edge::id).collect();
        assert_eq!((edges.len(), corner.edges().count()), (2, 4), "{off:?}");
        let asks = [BlendAsk {
            edges,
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        }];
        let tol = doc.resolution().approx();
        let mut budget = Budget::unlimited();
        let plan = crate::plan::plan(&b, &asks, tol, &mut budget, &stop).unwrap();
        let found = ledges(&b, &plan, &asks, tol.mm(), &mut budget, &stop).unwrap();
        assert_eq!(found.retried, None);
        found.value.len() == 1
    }

    /// Each condition of the pin's `classify_roll_over` at the stair's corner: a body that
    /// just holds it and one that just fails it, or the next form of face.
    #[test]
    fn a_ledge_fails_each_of_the_pin_s_conditions_alone() {
        assert!(is_ledge(Off::Nothing));
        // the cliff's two faces smooth at the corner, to ten degrees
        assert!(is_ledge(Off::Wall(9.9)));
        assert!(!is_ledge(Off::Wall(10.1)));
        // the end face square to the convex edge, to ten degrees
        assert!(is_ledge(Off::Front(9.9)));
        assert!(!is_ledge(Off::Front(10.1)));
        // the end face and the common face planes
        assert!(!is_ledge(Off::RoundFront));
        assert!(!is_ledge(Off::RoundTop));
        // the convex edge a line, its wall a plane or a cylinder along it
        assert!(!is_ledge(Off::ArcEdge));
        assert!(!is_ledge(Off::ConeWall));
    }
}
