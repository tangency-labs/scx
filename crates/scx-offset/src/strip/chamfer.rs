// Written for solidcorex. Apache-2.0.
//! Parts of a chamfer that are no strip of a plane or cone (issue #3439).
//!
//! A bar's end is rounded along its top and one side's edges are chamfered: along the top, over the end of the
//! round and down the end. At a square end the part over the round is a sector of a cone, which `super` reads. At
//! a leaning end the round's axis leans on the side, and the part is a ruled strip between the side and the round
//! that turns about no axis. The angle between the two changes along it, so its inset closes at one end before
//! the other. The part along the top may be stored as such a strip too, though it is flat.
//!
//! **What decides it.** Inset by `d` the strip is the points `p - d n(p)`, `n` its normal out of the
//! material. It is eliminated where all of them are outside the cavity the insets N1' and N2' leave: they meet
//! across it as if the edge had never been chamfered. A point is outside of it where it is past a plane through
//! the ridge N1' and N2' meet in, the cavity on the one side. Such a plane is any mean of the two faces' own
//! planes; the one square to `n` is level along the strip's lines, so it tells of a whole line at once. A
//! round's inset is taken as the tangent plane at the point asked, which it lies under. How far the plane may
//! be short of the strip is the tolerance, as for a strip that is a plane (`super::ridge_outside`).
//!
//! Decided over the whole box of the face, cut in two where a piece is not decided, each piece with the plane
//! of its middle. Moved in by `d`, a point comes down by no more than `d` along that plane's normal, so the
//! enclosure of the piece's own points decides. A piece whose middle is short of the plane ends the reading:
//! the strip has something left. So does a piece not decided at [`CUTS`] cuts.
//!
//! **Which faces.** A stored chamfer ([`Section::Chord`]) of one loop of four sides, two opposite ones, its
//! rails, on its two supports ([`stored_supports`]), each a plane or a cylinder that bulges out of the material.
//! Both rails are convex: each lies under the other support all along, and the strip runs straight from the one
//! to the other. The cylinder may be as thin as the wall: it has no inset either, and the planes tangent to it
//! stand for it, which meet in a sharp corner then.
//!
//! **One part gone, the next one not.** The chamfer then ends somewhere along the next part, which the first one
//! runs into smoothly. That is not built: the shell is refused, and the next part named ([`ended`],
//! [`ShellWhy::ChamferEnds`](crate::ShellWhy::ChamferEnds)).

use std::collections::BTreeSet;

use scx_bodyq::{BodyqError, ConvexAlong, convex_along};
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide};
use scx_local::TANGENT_ANGLE;
use scx_local::blend::stored_supports;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::Section;
use scx_surface::{Cylinder, Definition, Surface};

use super::neighbour;
use crate::error::OffsetError;
use crate::extinct::{Halfspace, one_sided, plane_of};

/// How often a piece of the face is cut in two before it is taken as not decided.
const CUTS: u32 = 24;

/// Radians a chamfer may turn by where one part of it runs into the next. The parts are smooth there by
/// construction, but each is fitted apart: one a few hundredths of a millimetre short meets the next in a crease
/// of up to 0.01. At an end of the chamfer its face turns by far more.
const RUNS_ON: f64 = 0.1;

/// What an inward offset makes of a part of a chamfer.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Part {
    /// Nothing is left of it.
    Eliminated,
    /// Nothing is left of it, nor of the round (this face) it runs over.
    WithItsCylinder(FaceId),
    /// Some of it is left, or what is left is not decided.
    Left,
}

/// A face the strip runs along, that its inset may pass.
#[derive(Clone, Copy)]
enum Side<'a> {
    Plane(Halfspace),
    Round(&'a Cylinder),
}

impl Side<'_> {
    /// A plane that has all of the material under this side under it too, for a round the one that touches it
    /// nearest to `q`; `None` for a point on the round's axis.
    fn plane(&self, q: Point3) -> Option<Halfspace> {
        match self {
            &Self::Plane(h) => Some(h),
            Self::Round(c) => {
                let (origin, axis) = (c.frame().origin(), c.frame().z().as_vec());
                let from = q - origin;
                let outward = (from - axis * from.dot(axis)).length_and_unit()?.1.as_vec();
                let origin = origin + outward * c.radius().mm();
                Some(Halfspace { origin, outward })
            }
        }
    }

    /// How deep under this side the points of `q` lie, enclosed.
    fn depth(&self, q: Point3<Ivl>) -> Ivl {
        let from = |o: Point3| Vec3::new(q.x - o.x.into(), q.y - o.y.into(), q.z - o.z.into());
        match self {
            Self::Plane(h) => -from(h.origin).dot(h.outward.map(Ivl::from)),
            Self::Round(c) => {
                let axis = c.frame().z().as_vec().map(Ivl::from);
                let from = from(c.frame().origin());
                Ivl::from(c.radius().mm()) - from.cross(axis).norm()
            }
        }
    }
}

/// A rail of a strip: its edge, and the support it is on.
struct Rail<'a> {
    edge: EdgeId,
    face: FaceId,
    side: Side<'a>,
}

/// The mean of the planes `a` and `b` that is square to `n` as nearly as one of them is: its normal, as long as
/// the mean makes it, and the height of the plane along it. `None` where `a` and `b` are parallel.
fn mean(a: Halfspace, b: Halfspace, n: Vec3) -> Option<(Vec3, Ivl)> {
    let apart = a.outward - b.outward;
    let level = apart - n * apart.dot(n);
    let part = -level.dot(b.outward) / level.dot(level);
    if !part.is_finite() {
        return None;
    }
    let part = part.clamp(0.0, 1.0);
    let (x, y) = (a.outward * part, b.outward * (1.0 - part));
    Some((x + y, held(x, a.origin) + held(y, b.origin)))
}

/// `dir . p`, enclosed.
fn held(dir: Vec3, p: Point3) -> Ivl {
    dir.map(Ivl::from).dot((p - Point3::ORIGIN).map(Ivl::from))
}

/// What an offset of the faces `moved` by `d` into the material makes of face `p`, a part of a chamfer (module
/// docs); `None` for any other face.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
pub(super) fn read(
    body: &Brep,
    p: FaceId,
    (d, tol): (f64, f64),
    moved: &BTreeSet<FaceId>,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<Option<Part>, OffsetError> {
    let Some([one, two]) = rails(body, p, moved) else {
        return Ok(None);
    };
    let mut sides = Vec::new();
    let mut thin = None;
    for rail in [&one, &two] {
        match rail.side {
            Side::Round(c) if c.radius().mm() - d <= tol => {
                let beside = beside_the_round(body, rail.face, c, moved, tol);
                sides.extend(beside.into_iter().map(Side::Plane));
                thin = Some(rail.face);
            }
            side => sides.push(side),
        }
    }
    let gone = passes(body, p, &sides, (d, tol), (&mut *budget, stop))?
        && under(body, one.edge, two.side, tol, (&mut *budget, stop))?
        && under(body, two.edge, one.side, tol, (&mut *budget, stop))?;
    Ok(Some(if gone {
        thin.map_or(Part::Eliminated, Part::WithItsCylinder)
    } else {
        Part::Left
    }))
}

/// The part a chamfer ends along (module docs): the face with something left where one of `parts` meets a face
/// smoothly and only one of the two is of `gone`.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
pub(super) fn ended(
    body: &Brep,
    parts: &[FaceId],
    gone: &BTreeSet<FaceId>,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<Option<FaceId>, OffsetError> {
    for &p in parts {
        for (e, f) in around(body, p).into_iter().flatten() {
            if gone.contains(&p) == gone.contains(&f) {
                continue;
            }
            if runs_on(body, e, (&mut *budget, stop))? {
                return Ok(Some(if gone.contains(&p) { f } else { p }));
            }
        }
    }
    Ok(None)
}

/// The rails of face `p`, a stored chamfer, on its two supports; `None` for another face, and where a support is
/// not of `moved` or neither a plane nor a cylinder that bulges.
fn rails<'a>(body: &'a Brep, p: FaceId, moved: &BTreeSet<FaceId>) -> Option<[Rail<'a>; 2]> {
    let Surface::Procedural(s) = body.face(p)?.surface() else {
        return None;
    };
    let chord = matches!(s.definition(), Definition::Blend(b) if b.base().blend().section() == Section::Chord);
    if !chord || !one_sided(body, p) {
        return None;
    }
    let supports = stored_supports(body, p)?;
    let rail = |(edge, face): (EdgeId, FaceId)| {
        if !supports.contains(&face) || !moved.contains(&face) {
            return None;
        }
        let side = match (plane_of(body, face), body.face(face)?.surface()) {
            (Some(plane), _) => Side::Plane(plane),
            (None, Surface::Cylinder(c)) if bulges(body, face) => Side::Round(c),
            _ => return None,
        };
        Some(Rail { edge, face, side })
    };
    let [a, b, c, e] = around(body, p)?;
    [[a, c], [b, e]]
        .into_iter()
        .find_map(|[x, y]| Some([rail(x)?, rail(y)?]))
}

/// The four edges of face `p` in turn, each with the face across it; `None` for a face of more or fewer edges
/// or loops.
fn around(body: &Brep, p: FaceId) -> Option<[(EdgeId, FaceId); 4]> {
    let mut loops = body.face(p)?.loops();
    let only = loops.next()?;
    if loops.next().is_some() {
        return None;
    }
    let edges = only.uses().map(|u| {
        let e = u.edge().id();
        Some((e, neighbour(body, p, e)?))
    });
    edges.collect::<Option<Vec<_>>>()?.try_into().ok()
}

/// Whether edge `e` lies more than `tol` deep under `side` along all of it, on one unit of `budget` a piece.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
fn under(
    body: &Brep,
    e: EdgeId,
    side: Side<'_>,
    tol: f64,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<bool, OffsetError> {
    let Some(EdgeShape::Curve { curve, interval }) = body.edge(e).map(scx_brep::Edge::shape) else {
        return Ok(false);
    };
    let mut left = vec![(interval.min(), interval.max(), 0)];
    while let Some((a, b, cuts)) = left.pop() {
        stop.check().map_err(|_| OffsetError::Stopped)?;
        budget.charge(1).map_err(|_| OffsetError::Exhausted)?;
        let depth = side.depth(curve.enclose_over(a, b));
        if depth.lo > tol {
            continue;
        }
        if depth.hi <= tol || cuts >= CUTS {
            return Ok(false);
        }
        let mid = f64::midpoint(a, b);
        left.extend([(a, mid, cuts + 1), (mid, b, cuts + 1)]);
    }
    Ok(true)
}

/// Whether the faces across edge `e` run on into each other ([`RUNS_ON`]) along all of it.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
fn runs_on(
    body: &Brep,
    e: EdgeId,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<bool, OffsetError> {
    match convex_along(body, e, RUNS_ON, budget, stop) {
        Ok(turn) => Ok(turn == ConvexAlong::Tangent),
        Err(BodyqError::Cancelled) => Err(OffsetError::Stopped),
        Err(BodyqError::Exhausted { .. }) => Err(OffsetError::Exhausted),
        Err(_) => Ok(false),
    }
}

/// Whether face `f` is a cylinder with the material on its axis' side.
fn bulges(body: &Brep, f: FaceId) -> bool {
    let Some(face) = body.face(f) else {
        return false;
    };
    let Surface::Cylinder(c) = face.surface() else {
        return false;
    };
    let from_axis = c.normal(Point2::ORIGIN).as_vec();
    let from_axis = from_axis.dot(c.point(Point2::ORIGIN) - c.frame().origin()) > 0.0;
    one_sided(body, f) && from_axis == face.shell(FaceSide::Back).region().is_solid()
}

/// The planes of `moved` tangent to the cylinder `round` of face `f` along an edge of it: what is left of a
/// round that a wall as thick as its radius takes off.
fn beside_the_round(
    body: &Brep,
    f: FaceId,
    round: &Cylinder,
    moved: &BTreeSet<FaceId>,
    tol: f64,
) -> Vec<Halfspace> {
    let Some(face) = body.face(f) else {
        return Vec::new();
    };
    let axis = round.frame();
    let beside: BTreeSet<FaceId> = face
        .uses()
        .filter_map(|u| neighbour(body, f, u.edge().id()))
        .filter(|n| moved.contains(n))
        .collect();
    let touches = |h: &Halfspace| {
        let from = h.outward.dot(h.origin - axis.origin());
        h.outward.dot(axis.z().as_vec()).abs() <= scx_num::fmath::sin(TANGENT_ANGLE)
            && (from - round.radius().mm()).abs() <= tol
    };
    beside
        .into_iter()
        .filter_map(|n| plane_of(body, n))
        .filter(touches)
        .collect()
}

/// Whether face `p` moved in by `d` lies past the cavity that `sides` moved in leave (module docs), on one unit
/// of `budget` a piece.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
fn passes(
    body: &Brep,
    p: FaceId,
    sides: &[Side<'_>],
    (d, tol): (f64, f64),
    (budget, stop): (&mut Budget, &Stop),
) -> Result<bool, OffsetError> {
    let Some((face, over)) = body.face(p).and_then(|f| Some((f, f.uv_box()?))) else {
        return Ok(false);
    };
    let surface = face.surface();
    let out = if face.shell(FaceSide::Back).region().is_solid() {
        1.0
    } else {
        -1.0
    };
    let mut left = vec![(over, 0)];
    while let Some((uv, cuts)) = left.pop() {
        stop.check().map_err(|_| OffsetError::Stopped)?;
        budget.charge(1).map_err(|_| OffsetError::Exhausted)?;
        let (lo, hi) = (uv.min(), uv.max());
        let mid = Point2::new(0.5 * (lo.x + hi.x), 0.5 * (lo.y + hi.y));
        let Some(n) = surface.normal(mid, [Approach::Above; 2]) else {
            return Ok(false);
        };
        let (n, at) = (n.as_vec() * out, surface.point(mid));
        let planes: Vec<Halfspace> = sides.iter().filter_map(|s| s.plane(at - n * d)).collect();
        let (mut short, mut passed) = (true, false);
        for (i, &a) in planes.iter().enumerate() {
            for (m, height) in planes.iter().skip(i + 1).filter_map(|&b| mean(a, b, n)) {
                // how far down a point may lie before it is moved, along `m` as long as it is
                let long = Vec3::norm(m.map(Ivl::from));
                let most = Ivl::from(d) + (Ivl::from(tol) - Ivl::from(d)) * long;
                short &= (height - held(m, at)).lo > most.hi;
                passed |= (surface.range_along(m, uv)).is_some_and(|p| (height - p).hi <= most.lo);
            }
        }
        if passed {
            continue;
        }
        if short || cuts >= CUTS {
            return Ok(false);
        }
        // the longer way of the piece is cut
        let to = |x: f64, y: f64| surface.point(Point2::new(x, y));
        let along_u = (to(hi.x, mid.y) - to(lo.x, mid.y)).length();
        let along_v = (to(mid.x, hi.y) - to(mid.x, lo.y)).length();
        let halves = if along_u >= along_v {
            [
                (lo, Point2::new(mid.x, hi.y)),
                (Point2::new(mid.x, lo.y), hi),
            ]
        } else {
            [
                (lo, Point2::new(hi.x, mid.y)),
                (Point2::new(lo.x, mid.y), hi),
            ]
        };
        for (a, b) in halves {
            let Some(half) = Extent2d::from_corners(a, b) else {
                return Ok(false);
            };
            left.push((half, cuts + 1));
        }
    }
    Ok(true)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::super::ridge_outside;
    use super::{Halfspace, Side, mean};
    use scx_num::fmath::{cos, sin};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::Cylinder;

    fn plane(at: Point3, turned: f64) -> Halfspace {
        Halfspace {
            origin: at,
            outward: Vec3::new(sin(turned), 0.0, cos(turned)),
        }
    }

    /// Across a flat strip the mean plane, moved in with the two faces, stands as far from the strip as their
    /// ridge does, whatever the angle of the edge and however the chamfer leans on it.
    #[test]
    fn the_mean_plane_of_a_flat_strip_runs_through_the_ridge() {
        for edge in [0.4, 1.2, 1.57, 2.2] {
            for lean in [0.2, 0.5, 0.7] {
                let (a, b) = (plane(Point3::ORIGIN, 0.0), plane(Point3::ORIGIN, edge));
                // 0.6 under the edge, turned part of the way from the one face to the other
                let turned = lean * edge;
                let n = Vec3::new(sin(turned), 0.0, cos(turned));
                let strip = plane(Point3::ORIGIN - n * 0.6, turned);
                let (m, height) = mean(a, b, n).unwrap();
                assert!(
                    (m * (1.0 / m.length()) - n).length() < 1e-14,
                    "{edge} {lean}"
                );
                for d in [0.0, 0.7, 3.0] {
                    let ridge = ridge_outside(strip, a, b, d).unwrap();
                    let under = height.mid() - m.dot(strip.origin - Point3::ORIGIN) - d;
                    let far = under / m.length() + d;
                    assert!(
                        (far - ridge).abs() < 1e-13,
                        "{edge} {lean} {d}: {far} for {ridge}"
                    );
                }
            }
        }
        let (up, down) = (plane(Point3::ORIGIN, 0.0), plane(Point3::ORIGIN, 0.0));
        assert!(mean(up, down, Vec3::new(1.0, 0.0, 0.0)).is_none());
    }

    /// A round's plane at a point touches it there, and has the whole of it on its inner side.
    #[test]
    fn a_rounds_plane_touches_it_and_holds_it() {
        let round = Cylinder::new(Frame::WORLD, Length::from_mm(3.0), Sense::Forward).unwrap();
        let side = Side::Round(&round);
        for turned in [0.0, 1.0, 2.5, 4.0] {
            let to = Vec3::new(cos(turned), sin(turned), 0.0);
            let h = side
                .plane(Point3::ORIGIN + to * 1.3 + Vec3::new(0.0, 0.0, 7.0))
                .unwrap();
            assert!((h.outward - to).length() < 1e-15);
            for on in [0.0, 0.3, 1.0, 3.0, 5.0] {
                let p = Point3::ORIGIN + Vec3::new(cos(on), sin(on), 0.4) * 3.0;
                assert!(h.outward.dot(p - h.origin) < 1e-14, "{turned} {on}");
            }
            let touched = Point3::ORIGIN + to * 3.0;
            assert!(h.outward.dot(touched - h.origin).abs() < 1e-14);
        }
        assert!(side.plane(Point3::new(0.0, 0.0, 5.0)).is_none());
    }
}
