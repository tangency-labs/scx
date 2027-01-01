// Written for solidcorex. Apache-2.0.
//! Consumed protrusions (the pin's `offset_executive/consumed.rs` and `clip.rs`, research 88
//! "offset port slice 12 as built"): an inward shell of a body with a protrusion thinner than
//! twice the wall, standing beyond a planar shoulder, whose own faces the wall's offset turns
//! inside out (a flange with a rounded end: the round's radius collapses).
//!
//! **The protrusion.** Two planes of the body, neither open, whose material sides face each
//! other (outward normals opposite): the *seed* and the *persistent* wall, at most twice the
//! wall apart. The protrusion is the faces reached from the seed across edges, never the
//! persistent wall nor an open face, that lie in the slab between the two planes. It stands
//! beyond a *shoulder*: a plane neighbour of the seed, not parallel to it, with every face of
//! the protrusion on its outer side (the edge between seed and shoulder is then concave).
//! It is one only when it borders the persistent wall, that wall has one loop, none of its
//! planes is square to both seed and shoulder (a pillar, walled by its own sides, whose
//! collapse is the walls meeting across it), and every face it borders is a plane, not open.
//!
//! **Certificate.** Every face outside the protrusion is a plane that is either square to the
//! shoulder (a wall running out along its normal) or wholly on its inner side; every edge
//! outside it is on the inner side, or a line along the shoulder's normal between two such
//! walls ending on the protrusion (a seam running out with it). So beyond the shoulder the
//! body is the protrusion and the walls running through it: the body without the protrusion
//! is the body cut at the shoulder. The protrusion's faces lie in the slab: the planes',
//! cylinders' and cones' by their edges, each arc over its own angles (a ruled face's extent
//! along a direction is its boundary's), a sphere's by its ball, a NURBS face's by its control
//! net over its uv box.
//!
//! **The shell.** The protrusion's faces are deleted ([`scx_local::delete_faces`]: the
//! shoulder runs on to the persistent wall), as long as protrusions are found (each pass
//! deletes faces, so at most the body's face count of passes); the source left is offset,
//! and the shell is the whole body, the protrusion solid, less that offset: within the slab
//! no point is further than the wall from the slab's faces, so no cavity is lost.
//!
//! Called where the offset of the whole body collapses or changes topology and the other
//! routes declined; the shells that build keep their route. Not built: protrusions bordered
//! by a curved face, or a shoulder whose far side has other geometry.

use std::collections::BTreeSet;

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, EdgeShape, Face, FaceId};
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::units::Length;
use scx_num::vector3d::{Alignment, Point3, Vec3};
use scx_surface::Surface;

use crate::error::OffsetError;
use crate::join::{Join, offset_body_by};
use crate::shell::{Outer, Shelled, by_boolean};
use crate::thin::{net_hull, net_part, outward_plane};

/// A face's plane: a point on it and its unit normal pointing away from the material.
#[derive(Debug, Clone, Copy)]
struct Side {
    o: Point3,
    n: Vec3,
}

impl Side {
    fn of(face: Face<'_>) -> Option<Self> {
        outward_plane(face).map(|(o, n)| Self { o, n })
    }

    /// How far `q`'s extent `(lo, hi)` along `n` reaches beyond the plane.
    fn beyond(self, (lo, hi): (f64, f64)) -> (f64, f64) {
        let at = self.n.dot(self.o.to_vec());
        (lo - at, hi - at)
    }
}

/// The values `o + a cos t + b sin t` takes over the angles `interval` of a circle or ellipse
/// arc (its points read along `u`), as `(value, slack)` pairs for [`extent`]: at both ends, and
/// at the turning angles `atan2(b, a)` and that plus a half turn where they lie inside; the
/// whole conic, `o` give or take `hypot(a, b)`, where the interval is a turn or more. A
/// rounding of each value is the slack, so the bounds hold.
fn conic_reach(o: f64, a: f64, b: f64, interval: Extent1d) -> Vec<(f64, f64)> {
    use core::f64::consts::{PI, TAU};
    use scx_num::fmath::{atan2, cos, hypot, sin};
    let amp = hypot(a, b);
    let slack = 8.0 * f64::EPSILON * (o.abs() + amp);
    let (lo, hi) = (interval.min(), interval.max());
    if !(hi - lo).is_finite() || hi - lo >= TAU {
        return vec![(o, amp + slack)];
    }
    let at = |t: f64| o + a * cos(t) + b * sin(t);
    let mut out = vec![(at(lo), slack), (at(hi), slack)];
    let top = atan2(b, a);
    for turn in [top, top + PI] {
        // the angle's copy in [lo, lo + 2 pi)
        let k = ((turn - lo) / TAU).floor();
        let t = turn - k * TAU;
        if t > lo && t < hi {
            out.push((at(t), slack));
        }
    }
    out
}

/// [`conic_reach`] with nothing left to a rounded angle. The ends are read where they are stored. At a
/// turning angle the value is `o` and all of the amplitude, which no point of the conic is past, and
/// not the value at the angle's copy in the arc: far round, the copy is a rounding off and a point
/// beside it is higher. The arc has a turning angle unless no whole number of turns, each quantity
/// enclosed, leads from it into the arc.
fn conic_bound(o: f64, a: f64, b: f64, interval: Extent1d) -> Vec<(f64, f64)> {
    use core::f64::consts::{PI, TAU};
    use scx_num::fmath::{atan2, cos, hypot, sin};
    let amp = hypot(a, b);
    let slack = 8.0 * f64::EPSILON * (o.abs() + amp);
    let (lo, hi) = (interval.min(), interval.max());
    // the two constants are rounded down
    let (half, whole) = (Ivl::new(PI, PI.next_up()), Ivl::new(TAU, TAU.next_up()));
    let top = atan2(b, a);
    let top = Ivl::checked(top, top);
    let holds = |turn: Ivl| {
        let turns = (Ivl::new(lo, hi) - turn) / whole;
        // not finite counts as held
        !(turns.is_finite() && turns.lo.ceil() > turns.hi.floor())
    };
    let at = |t: f64| o + a * cos(t) + b * sin(t);
    let mut out = vec![(at(lo), slack), (at(hi), slack)];
    for (turn, high) in [(top, amp), (top + half, -amp)] {
        if holds(turn) {
            out.push((o + high, slack));
        }
    }
    out
}

/// Bounds on `u · q` over every point `q` of `face` (module docs), or `None` where the face
/// or one of its edges is of a kind not read.
pub(crate) fn extent(face: Face<'_>, u: Vec3) -> Option<(f64, f64)> {
    extent_from(face, Point3::ORIGIN, u)
}

/// [`extent`] measured from the point `from`: the bounds of `u · (q - from)`, rounded at the
/// size of the face and its distance from `from`, not at its distance from the origin.
pub(crate) fn extent_from(face: Face<'_>, from: Point3, u: Vec3) -> Option<(f64, f64)> {
    let height = |p| (u.dot(p - from), 0.0);
    extent_by(face, face.net_cover_past(), u, false, height)
}

/// The bounds of [`extent_from`] with the height of a point along `u` as `height` reads it: a value
/// and how far off it may be. With `enclosed` the arcs are read by [`conic_bound`], and what is added to
/// a height, a radius or a net's run past its end, is given its rounding too.
///
/// `cover` is the face's [`Face::net_cover_past`], which reads all of its trim: a caller on a budget pays for that
/// ([`Face::net_cover_past_within`]).
pub(crate) fn extent_by(
    face: Face<'_>,
    cover: Option<(Extent2d, f64)>,
    u: Vec3,
    enclosed: bool,
    mut height: impl FnMut(Point3) -> (f64, f64),
) -> Option<(f64, f64)> {
    // A circle's two turning terms are a dot, a product and a unit vector each: under 32 roundings.
    let rough = if enclosed { 32.0 * f64::EPSILON } else { 0.0 };
    let arc = if enclosed { conic_bound } else { conic_reach };
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let mut take = |(m, off): (f64, f64), size: f64| {
        let r = (off + size) * (1.0 + rough);
        lo = lo.min(m - r);
        hi = hi.max(m + r);
    };
    match face.surface() {
        Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) => {
            for e in face.uses().map(scx_brep::Use::edge) {
                match e.shape() {
                    EdgeShape::Collapsed => take(height(e.start().point()), 0.0),
                    EdgeShape::Curve { curve, interval } => match curve {
                        Curve::Line(_) => {
                            take(height(e.start().point()), 0.0);
                            take(height(e.end().point()), 0.0);
                        }
                        Curve::Circle(c) => {
                            let (fx, fy) = (c.frame().x().as_vec(), c.frame().y().as_vec());
                            let (r, s) = (c.radius().mm(), c.sense().sign());
                            let (o, off) = height(c.frame().origin());
                            for (m, h) in arc(o, r * fx.dot(u), r * s * fy.dot(u), *interval) {
                                take((m, off), h + rough * r);
                            }
                        }
                        Curve::Ellipse(c) => {
                            let (fx, fy) = (c.frame().x().as_vec(), c.frame().y().as_vec());
                            let (a, b) = (c.semi_x().mm(), c.semi_y().mm() * c.sense().sign());
                            let (o, off) = height(c.frame().origin());
                            for (m, h) in arc(o, a * fx.dot(u), b * fy.dot(u), *interval) {
                                take((m, off), h + rough * (a.abs() + b.abs()));
                            }
                        }
                        _ => return None,
                    },
                }
            }
        }
        Surface::Sphere(s) => take(height(s.frame().origin()), s.radius().mm()),
        Surface::Nurbs(s) => {
            let positive = s
                .weights()
                .is_none_or(|w| w.points().iter().all(|&x| x > 0.0));
            if !positive {
                return None;
            }
            let (uv, pad) = net_part(s, cover?)?;
            for p in net_hull(s, uv, 1)? {
                take(height(p), pad * u.length());
            }
        }
        _ => return None,
    }
    (lo <= hi).then_some((lo, hi))
}

/// The faces of `body` across an edge from `f`, `f` itself left out.
fn neighbours(body: &Brep, f: FaceId) -> BTreeSet<FaceId> {
    body.face(f)
        .into_iter()
        .flat_map(|face| face.uses().flat_map(|u| u.edge().fins().map(|x| x.face)))
        .filter(|&g| g != f)
        .collect()
}

/// The faces of a protrusion of `body` the inward wall `wall > 0` consumes (module docs), the
/// first found; `None` when there is none.
fn protrusion(body: &Brep, opened: &BTreeSet<FaceId>, wall: f64) -> Option<Vec<FaceId>> {
    let tol = body.resolution().xsect().mm();
    let planes: Vec<(FaceId, Side)> = body
        .faces()
        .filter(|f| !opened.contains(&f.id()))
        .filter_map(|f| Side::of(f).map(|s| (f.id(), s)))
        .collect();
    let plane = |f: FaceId| planes.iter().find(|&&(g, _)| g == f).map(|&(_, s)| s);
    for &(seed, a) in &planes {
        for &(persistent, p) in &planes {
            if seed == persistent || a.n.alignment(p.n, EFF_ZERO_RAD) != Alignment::Opposite {
                continue;
            }
            let gap = -p.n.dot(a.o - p.o);
            if !(gap > tol && gap <= 2.0 * wall + tol) {
                continue;
            }
            // Between the two planes: the height above the persistent wall, inward.
            let in_slab = |f: FaceId| {
                body.face(f)
                    .and_then(|face| extent(face, -p.n))
                    .is_some_and(|(lo, hi)| {
                        let at = -p.n.dot(p.o.to_vec());
                        lo - at >= -tol && hi - at <= gap + tol
                    })
            };
            if !in_slab(seed) {
                continue;
            }
            let mut group: Vec<FaceId> = vec![seed];
            let mut at = 0;
            while let Some(&f) = group.get(at) {
                for g in neighbours(body, f) {
                    if g != persistent && !opened.contains(&g) && !group.contains(&g) && in_slab(g)
                    {
                        group.push(g);
                    }
                }
                at += 1;
            }
            let inside: BTreeSet<FaceId> = group.iter().copied().collect();
            let border: BTreeSet<FaceId> = group
                .iter()
                .flat_map(|&f| neighbours(body, f))
                .filter(|g| !inside.contains(g))
                .collect();
            let one_loop = body.face(persistent).is_some_and(|f| f.loops().len() == 1);
            if !border.contains(&persistent)
                || !one_loop
                || border.iter().any(|&g| plane(g).is_none())
            {
                continue;
            }
            for s in neighbours(body, seed)
                .into_iter()
                .filter(|g| *g != persistent && !inside.contains(g))
                .filter_map(plane)
            {
                if a.n.alignment(s.n, EFF_ZERO_RAD) != Alignment::Neither {
                    continue;
                }
                let beyond = group.iter().all(|&f| {
                    body.face(f)
                        .and_then(|face| extent(face, s.n))
                        .is_some_and(|x| s.beyond(x).0 >= -tol)
                });
                let pillar = group.iter().filter(|&&f| f != seed).any(|&f| {
                    plane(f).is_some_and(|q| {
                        q.n.is_perpendicular_to(a.n, EFF_ZERO_RAD)
                            && q.n.is_perpendicular_to(s.n, EFF_ZERO_RAD)
                    })
                });
                if beyond && !pillar && clear_beyond(body, &inside, s, tol) {
                    return Some(group);
                }
            }
        }
    }
    None
}

/// Whether everything of `body` outside the faces `inside` stays on the inner side of the
/// shoulder `s`, but for walls square to it and their seams along its normal ending on
/// `inside` (module docs).
fn clear_beyond(body: &Brep, inside: &BTreeSet<FaceId>, s: Side, tol: f64) -> bool {
    let along = |f: FaceId| {
        body.face(f)
            .and_then(Side::of)
            .is_some_and(|q| q.n.is_perpendicular_to(s.n, EFF_ZERO_RAD))
    };
    let faces = body.faces().filter(|f| !inside.contains(&f.id())).all(|f| {
        Side::of(f).is_some()
            && (along(f.id()) || extent(f, s.n).is_some_and(|x| s.beyond(x).1 <= tol))
    });
    faces
        && body
            .edges()
            .filter(|e| e.fins().all(|x| !inside.contains(&x.face)))
            .all(|e| {
                let (p, q) = (e.start().point(), e.end().point());
                let (hp, hq) = (s.n.dot(p - s.o), s.n.dot(q - s.o));
                let line = matches!(
                    e.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Line(_),
                        ..
                    }
                );
                if line && hp.max(hq) <= tol {
                    return true;
                }
                let top = if hp >= hq { e.start() } else { e.end() };
                line && e.fins().all(|x| along(x.face))
                    && (q - p).alignment(s.n, EFF_ZERO_RAD) != Alignment::Neither
                    && top
                        .edges()
                        .any(|g| g.fins().any(|x| inside.contains(&x.face)))
            })
}

/// The inward shell of `body` by the wall `thickness` with `opened` open, its consumed
/// protrusions left solid (module docs): the body less the offset of the body without them.
/// `None` when there is none, or a step refuses (the caller's refusal stands); a stop or an
/// exhausted budget is returned.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`] from any step.
pub(crate) fn shell_without_consumed(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    outer: Outer<'_>,
    thickness: Length,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Shelled>>, OffsetError> {
    let wall = -thickness.mm();
    if wall <= 0.0 {
        return Ok(None);
    }
    let kept = |e: OffsetError| match e {
        OffsetError::Stopped => Err(e),
        e if e.out_of_work() => Err(OffsetError::of_spent(e.kind()).unwrap_or(e)),
        _ => Ok(None),
    };
    let mut source: Option<Brep> = None;
    let mut flats = scx_local::LeftFlats::default();
    let mut before = Report::<Shelled>::empty(0);
    for _ in 0..body.faces().len() {
        let on = source.as_ref().unwrap_or(body);
        let Some(faces) = protrusion(on, opened, wall) else {
            break;
        };
        let cut = match scx_local::delete_as_step(on, &faces, cx) {
            Ok((d, later)) => {
                // read on the offset, where the walls have moved (row PF13934)
                flats = flats
                    .through(&d.changes, cx)
                    .map_err(OffsetError::Local)?
                    .and(later);
                d
            }
            Err(e) => return OffsetError::of_spent(e.kind()).map_or(Ok(None), Err),
        };
        before = before.then(cut.report.kind());
        source = Some(cut.body);
    }
    let Some(source) = source else {
        return Ok(None);
    };
    let asks: Vec<(FaceId, Length)> = source
        .faces()
        .map(Face::id)
        .filter(|f| !opened.contains(f))
        .map(|f| (f, thickness))
        .collect();
    let other = match offset_body_by(&source, &asks, Join::Extend, cx) {
        Ok(o) => o,
        Err(e) => return kept(e),
    };
    if let Err(e) = flats.hold(&other.body, &other.changes, cx) {
        return OffsetError::of_spent(e.kind()).map_or(Ok(None), Err);
    }
    match by_boolean(outer, &other, thickness.mm(), before, cx) {
        Ok(done) => Ok(Some(done)),
        Err(e) => kept(e),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use std::sync::Arc;

    use scx_brep::op::{PlainCx, Proofs};
    use scx_brep::{Document, Use, UseGeom};
    use scx_curve::Curve2;
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};

    /// A block with a flange on its foot, the flange's end a half-round, shelled open at the top by a wall that
    /// consumes the flange. On every budget short of the least that builds it the answer is the spent budget, not
    /// that there is no such shell: in the deletion, its first step, and in the offset of what is left.
    #[test]
    fn a_shell_short_of_budget_says_so() {
        let doc = Document::default();
        let mm = Length::from_mm;
        let block = |x: f64, size: [f64; 3]| {
            let at = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            scx_make::block(&at, size.map(mm), &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body
        };
        let union = |a: &Brep, b: &Brep| {
            let op = scx_boolean::BooleanOp::Union;
            scx_boolean::boolean(a, b, op, &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body
        };
        let at = Frame::new(Point3::new(60.0, 0.0, 1.0), Vec3::Y, Vec3::X).unwrap();
        let end = scx_make::cylinder(&at, mm(1.0), mm(30.0), &mut PlainCx::new().cx(&doc)).unwrap();
        let flat = union(
            &block(0.0, [40.0, 30.0, 10.0]),
            &block(40.0, [20.0, 30.0, 2.0]),
        );
        let body = union(&flat, &end.body);
        let opened: BTreeSet<FaceId> = body
            .faces()
            .filter(|&f| Side::of(f).is_some_and(|s| s.n.z > 0.5 && s.o.z > 5.0))
            .map(Face::id)
            .collect();
        assert_eq!(opened.len(), 1);
        let shelled = |cx: &mut Cx<'_>| {
            shell_without_consumed(&body, &opened, Outer::own(&body, &opened), mm(-1.5), cx)
        };
        let mut short = 0;
        loop {
            match shelled(&mut PlainCx::with_budget(short).cx(&doc)) {
                Ok(Some(_)) => break,
                told => assert!(
                    matches!(told, Err(OffsetError::Exhausted)),
                    "{short}: {told:?}"
                ),
            }
            short += 1;
            assert!(short < 2_000);
        }
        assert!(short > 50, "{short}");
    }

    /// The level sheet at height 1 over `x` from 0 to `8192 end` and `y` from -0.5 to 1.5, `x`
    /// going 8192 for each unit of `u`, or of `v` where `swapped`.
    fn sheet(end: f64, swapped: bool) -> Surface {
        let knots = |e: f64| KnotVector::new(1, vec![0.0, 0.0, e, e]).unwrap();
        let x = 8192.0 * end;
        let (points, u, v) = if swapped {
            let p = [[0.0, 1.5], [x, 1.5], [0.0, -0.5], [x, -0.5]];
            (p, 1.0, end)
        } else {
            let p = [[0.0, -0.5], [0.0, 1.5], [x, -0.5], [x, 1.5]];
            (p, end, 1.0)
        };
        let points = points.map(|[x, y]| [x, y, 1.0]).to_vec();
        let net = Net::new(2, 2, points).unwrap();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(knots(u), knots(v), net, None).unwrap(),
        ))
    }

    /// A face that runs on past the end of its net by a 2^-30 of the net's length, 7.6e-6, under
    /// the zone a finished body allows, leaves the control points' hull by as much: its bound goes
    /// as far, and no further than the net's size times that. One that ends on the end stops there.
    #[test]
    fn a_face_a_hair_past_the_end_of_its_net_is_bounded_as_far_as_it_goes() {
        let doc = Document::default();
        let over = 1.0 + 1.0 / 1_073_741_824.0;
        for (swapped, reach) in [(false, over), (true, over), (false, 1.0), (true, 1.0)] {
            let size = [8192.0 * reach, 1.0, 1.0].map(Length::from_mm);
            let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
            let block = scx_make::block(&frame, size, &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body;
            let top = block
                .faces()
                .find(|f| f.uses().all(|u| u.start().point().z > 0.5))
                .unwrap()
                .id();
            let mut d = block.edit();
            d.face_mut(top).unwrap().surface = sheet(1.0 + 1.0 / 64.0, swapped);
            d.write_pcurves_fitting(
                top,
                &doc,
                Proofs::Prove,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let long = d.finish(&doc).unwrap().0;
            let (_, hi) = extent(long.face(top).unwrap(), Vec3::X).unwrap();
            assert!(hi >= 8192.0 * reach && hi < 8192.0 * reach + 1e-9, "{hi}");
            // the same loop on the net that ends at 1
            let mut d = long.edit();
            d.face_mut(top).unwrap().surface = sheet(1.0, swapped);
            let ended = d.finish(&doc).unwrap().0;
            let read = extent(ended.face(top).unwrap(), Vec3::X);
            let (_, hi) = read.unwrap();
            let far = 8192.0 * reach;
            assert!(hi >= far && hi < far + 1e-9, "swapped {swapped}: {hi}");
        }
    }

    /// A net whose last span is `2^-22` long and 8192 wide, from a first that starts at -1: the end
    /// `b = 1 + 2^-52` is not `-1 + (b + 1)`, which rounds to 1, 7.6e-6 short of it in space. The
    /// bound reads the net up to `b` itself, for a face that ends there and for one that runs on
    /// by as much again.
    #[test]
    fn a_face_to_the_end_of_a_short_last_span_is_bounded_to_the_end() {
        let doc = Document::default();
        let b = 1.0 + f64::EPSILON;
        let knee = b - 1.0 / 4_194_304.0;
        let past = 8192.0 / 1_073_741_824.0;
        let line = |k: Vec<f64>| KnotVector::new(1, k).unwrap();
        let (along, across) = (vec![-1.0, -1.0, knee, b, b], vec![0.0, 0.0, 1.0, 1.0]);
        for (swapped, end, far) in [
            (false, b, 8193.0),
            (true, b, 8193.0),
            (false, b + f64::EPSILON, 8193.0 + past),
            (true, b + f64::EPSILON, 8193.0 + past),
        ] {
            let size = [far, 1.0, 1.0].map(Length::from_mm);
            let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
            let block = scx_make::block(&frame, size, &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body;
            let top = block
                .faces()
                .find(|f| f.uses().all(|u| u.start().point().z > 0.5))
                .unwrap()
                .id();
            let xs = [0.0, 1.0, 8193.0];
            let net = if swapped {
                let points = [1.0, 0.0].map(|y| xs.map(|x| [x, y, 1.0])).concat();
                let net = Net::new(2, 3, points).unwrap();
                NurbsSurface::new(line(across.clone()), line(along.clone()), net, None)
            } else {
                let points = xs.map(|x| [0.0, 1.0].map(|y| [x, y, 1.0])).concat();
                let net = Net::new(3, 2, points).unwrap();
                NurbsSurface::new(line(along.clone()), line(across.clone()), net, None)
            };
            // each side's image: along x with a corner at the knee, as the net goes
            let image = |p: Point3| {
                let u = if p.x < 0.5 {
                    -1.0
                } else if p.x < 2.0 {
                    knee
                } else {
                    end
                };
                if swapped { [1.0 - p.y, u] } else { [u, p.y] }
            };
            let mut d = block.edit();
            let edges: Vec<_> = block.face(top).unwrap().uses().map(Use::edge).collect();
            let uses: Vec<_> = edges
                .iter()
                .map(|e| {
                    let EdgeShape::Curve { curve, interval } = e.shape() else {
                        panic!("a block's edge is a line");
                    };
                    let (t0, t1) = (interval.min(), interval.max());
                    let (p0, p1) = (curve.point(t0), curve.point(t1));
                    let (mut knots, mut points) = (vec![t0, t0], vec![image(p0)]);
                    if (p1.x - p0.x).abs() > 1.0 {
                        knots.push(t0 + (t1 - t0) * (1.0 - p0.x) / (p1.x - p0.x));
                        points.push(image(Point3::new(1.0, p0.y, p0.z)));
                    }
                    knots.extend([t1, t1]);
                    points.push(image(p1));
                    let curve = NurbsCurve::new(line(knots), points, None).unwrap();
                    UseGeom::Pcurve {
                        curve: Curve2::Nurbs(Arc::new(curve)),
                        interval: *interval,
                    }
                })
                .collect();
            d.edit_face(top, |r| {
                r.surface = Surface::Nurbs(Arc::new(net.unwrap()));
                let all = r.loops.iter_mut().flat_map(|l| &mut l.uses);
                for (u, geom) in all.zip(uses) {
                    u.geom = geom;
                }
            })
            .unwrap();
            let body = d.finish(&doc).unwrap().0;
            let (lo, hi) = extent(body.face(top).unwrap(), Vec3::X).unwrap();
            assert!(
                lo <= 0.0 && hi >= far && hi < far + 1e-8,
                "swapped {swapped}, to {far}: {lo} {hi}"
            );
        }
    }

    /// An arc a full 2^45 turns round, where the doubles are 1/32 apart: the angle of its top rounds to
    /// one that is 2.2e-4 lower than the double beside it. [`conic_bound`] is over every double of the
    /// arc, at the top as at the foot of the mirrored one, and [`conic_reach`] is not. Where no turning
    /// angle is near, both are the ends.
    #[test]
    fn an_arc_far_round_is_bounded_at_its_turning_angle() {
        use core::f64::consts::TAU;
        use scx_num::fmath::{cos, sin};
        let far = 35_184_372_088_832.0 * TAU;
        let (o, a, b) = (-1.0 + 8e-5, cos(0.014), sin(0.014));
        let arc = Extent1d::new(far - 0.5, far + 0.5).unwrap();
        let ends = |read: Vec<(f64, f64)>| {
            let lo = read.iter().map(|(m, h)| m - h);
            let hi = read.iter().map(|(m, h)| m + h);
            let least = lo.fold(f64::INFINITY, f64::min);
            [least, hi.fold(f64::NEG_INFINITY, f64::max)]
        };
        let beside = o + a * cos(far + 0.03125) + b * sin(far + 0.03125);
        assert!(beside > 4.2e-5);
        assert!(ends(conic_reach(o, a, b, arc))[1] < -1.7e-4);
        let up = ends(conic_bound(o, a, b, arc));
        let down = ends(conic_bound(-o, -a, -b, arc));
        for k in -16..=16 {
            let t = far + f64::from(k) / 32.0;
            let h = o + a * cos(t) + b * sin(t);
            assert!(h <= up[1] && -h >= down[0], "{k}");
        }
        assert!((up[1] - 8e-5).abs() < 1e-12 && (down[0] + 8e-5).abs() < 1e-12);
        // near home: over the top, past it, a quarter that starts on it, and over the foot
        for (from, to, want) in [
            (-0.5, 0.5, [cos(0.5), 1.0]),
            (0.5, 1.0, [cos(1.0), cos(0.5)]),
            (0.0, core::f64::consts::FRAC_PI_2, [0.0, 1.0]),
            (3.0, 3.5, [-1.0, cos(3.5)]),
        ] {
            let read = ends(conic_bound(0.0, 1.0, 0.0, Extent1d::new(from, to).unwrap()));
            for (r, w) in read.iter().zip(want) {
                assert!((r - w).abs() < 1e-14, "{from} {to}: {read:?}");
            }
        }
    }
}
