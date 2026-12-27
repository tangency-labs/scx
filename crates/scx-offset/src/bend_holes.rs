// Written for solidcorex. Apache-2.0.
//! Holes through a round beside a moved face, filled before the move and drilled again after it
//! (the pin's `offset_faces/through_holes.rs`, #37621, row `PF9349`).
//!
//! **Why.** A hole through the bend of a sheet opens on the bend's rounds, or cuts the lines
//! where they run into the flat faces. The round comes off for the move and goes back after it
//! ([`crate::blends`]), and a round with a hole in it does not come off. The part as modelled,
//! the move made before the hole was drilled, is the body with the hole filled, moved with its
//! rounds following, and drilled again where it stood.
//!
//! **Decided before the move**, where the pin moves first and takes this route on a refusal. A
//! hole is taken where it opens on a curved face that is tangent to an asked plane, and
//! that round follows the move once the hole is filled ([`crate::blends::follow_asks`]); where
//! none does, the body is moved as it is. No refusal is retried.
//!
//! **What a hole is.** Its walls either turn about one axis (cylinders and cones, with the flat
//! rings of a counterbore between them: a plain hole, a countersink, a stepped hole), or are
//! planes and cylinders along one direction that close round it (a slot, a punched square). It
//! runs through, or ends inside the part on a flat floor square to it or in a cone's point. The
//! material is outside its walls. A NURBS wall is read as the surface it is proved to be
//! ([`scx_surface::recognize`]). (The pin takes one cylinder.)
//!
//! **How.** The walls are deleted (`scx_local`): each face the hole opens on runs on over the
//! opening on its own surface. The tool is made of the hole's own profile, so it keeps its axis,
//! size and seam. At an open end it runs on past the wall by the farthest the move takes a round
//! and the hole's own half width; the walls go on as they are, a countersink opening wider.
//!
//! **Only its own wall.** The run past an open end crosses what was free space. Another solid of
//! the body standing there is set aside before the cut and put back as it was ([`apart`]); one
//! that cannot be told from the hole's own, or touches it, refuses the move. So does an end of the
//! tool left in the material, a second wall drilled, a face opened that is not beside the hole's
//! own mouths, and a whole hollow or piece swallowed ([`HoleWhy`]).
//!
//! **Bounded, not sampled.** What decides the geometry is read from proved bounds: a wall's
//! heights ([`scx_curve::AxialRange`]), a corner's line over its whole edge, and how far two walls
//! part over the length they run, not the angle between them. Points along an edge only propose
//! directions, which these then test. Nets are read as planes, cylinders and cones only where the
//! operation promotes geometry ([`Cx::promotes`]).

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Brep, Changes, Document, Edge, EdgeShape, Entity, EntityChanges, Face, FaceId, FaceSide, IdMap,
    Origin, Origins, RegionId, Tracked, UseGeom, Vertex,
};
use scx_curve::AxialRange;
use scx_local::Offsetting;
use scx_make::{Made, MakeError, Span, Turn};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Place, Region, Segment};
use scx_surface::{Cylinder, Surface, recognize};

use crate::error::{HoleWhy, OffsetDefect, OffsetError, OffsetUnsupported};
use crate::join::Offset;
use crate::margin::outward_sign;
use crate::read_nets::OwnSurfaces;
use crate::shell::solid_boolean;
use crate::standing::{beside, renamed, tangent};

/// The steps an edge is read in where it proposes a direction ([`hole_from`]); [`straight`] then
/// proves the corners along it.
const STEPS: u32 = 16;

/// How far apart two unit directions may turn before they are worth reading as two. It decides no
/// wall: those are held to a distance over their run ([`Axis::square`], [`ring`], [`alike`]).
const PARALLEL: f64 = 1e-6;

/// How a face's surface is read.
#[derive(Debug, Clone, Copy)]
struct Reads<'a> {
    stop: &'a Stop,
    /// Whether nets may be read as the plane, cylinder or cone they are proved to be.
    promotes: bool,
}

/// How the operation `cx` reads surfaces.
const fn reads<'a>(cx: &Cx<'a>) -> Reads<'a> {
    Reads {
        stop: cx.stop,
        promotes: cx.promotes(),
    }
}

/// A line in space the heights along a hole are measured on.
#[derive(Debug, Clone, Copy)]
struct Axis {
    origin: Point3,
    along: Vec3,
    unit: UnitVec3,
    /// Where the hole's first wall has its seam.
    x: Vec3,
}

impl Axis {
    fn height(&self, p: Point3) -> f64 {
        (p - self.origin).dot(self.along)
    }

    fn at(&self, h: f64) -> Point3 {
        self.origin + self.along * h
    }

    /// Whether a plane of unit normal `n` is square to the axis within `tol` over `size` across.
    fn square(&self, n: Vec3, size: f64, tol: f64) -> bool {
        n.cross(self.along).length() * size <= tol
    }
}

/// A wall that turns about the axis: its radius `at` height zero, growing by `slope`.
#[derive(Debug, Clone)]
struct Ring {
    at: f64,
    slope: f64,
    faces: Vec<FaceId>,
}

impl Ring {
    fn radius(&self, h: f64) -> f64 {
        self.at + self.slope * h
    }
}

/// What a hole is drilled with.
#[derive(Debug, Clone)]
enum Profile {
    /// Its rings from the lowest up, and the heights they join at.
    Turned { rings: Vec<Ring>, joints: Vec<f64> },
    /// Its section in the plane across the axis at the origin, and the faces of each side.
    Straight {
        frame: Frame,
        sides: Vec<(Segment, Vec<FaceId>)>,
    },
}

/// One end of a hole.
#[derive(Debug, Clone, Copy, PartialEq)]
enum End {
    /// It opens there; the farthest its rim is read at.
    Open(f64),
    /// A flat floor.
    Floor(f64, FaceId),
    /// The point of its last cone.
    Point(f64),
}

impl End {
    const fn height(self) -> f64 {
        match self {
            Self::Open(h) | Self::Floor(h, _) | Self::Point(h) => h,
        }
    }
}

/// A hole, as found before it is filled.
#[derive(Debug, Clone)]
struct Hole {
    axis: Axis,
    profile: Profile,
    /// The low end and the high one.
    ends: [End; 2],
    /// Every face of it: walls, rings, floors.
    faces: BTreeSet<FaceId>,
    /// Half its width at the widest, mm.
    half: f64,
}

/// The surface face `f` lies on: its own, or for a NURBS or procedural face, where the operation
/// promotes geometry, the plane, cylinder or cone it is proved to be within the body's resolution.
fn surface_of(body: &Brep, f: FaceId, rd: Reads<'_>) -> Option<Surface> {
    let face = body.face(f)?;
    match face.surface() {
        s @ (Surface::Nurbs(_) | Surface::Procedural(_)) if rd.promotes => {
            let zone = Accuracy::new(body.resolution().zone())?;
            // O(the face's patches): one certificate, a leaf query.
            recognize(s, &face.uv_box()?, zone, &mut Budget::unlimited(), rd.stop)
                .ok()?
                .map(|r| r.surface)
        }
        s => Some(s.clone()),
    }
}

/// A point of `face` and its normal out of the material, where it is a plane or reads as one.
fn flat_of(body: &Brep, face: Face<'_>, rd: Reads<'_>) -> Option<(Point3, Vec3)> {
    matches!(surface_of(body, face.id(), rd)?, Surface::Plane(_))
        .then(|| outward(face, |_| true))?
}

/// A point of `face`'s rim in the middle of an edge that `reads`, and the face's normal there,
/// out of the material.
fn outward(face: Face<'_>, reads: impl Fn(Edge<'_>) -> bool) -> Option<(Point3, Vec3)> {
    face.uses().filter(|u| reads(u.edge())).find_map(|u| {
        let edge = u.edge();
        let (EdgeShape::Curve { curve, interval }, UseGeom::Pcurve { curve: on, .. }) =
            (edge.shape(), u.geom())
        else {
            return None;
        };
        let t = interval.mid();
        let n = face.surface().normal(on.point(t), [Approach::Above; 2])?;
        Some((curve.point(t), n.as_vec() * outward_sign(face)))
    })
}

/// Points along `edge` at equal steps, its ends among them.
fn points(edge: Edge<'_>) -> Vec<Point3> {
    match edge.shape() {
        EdgeShape::Curve { curve, interval } => (0..=STEPS)
            .map(|i| {
                curve.point(interval.min() + interval.length() * f64::from(i) / f64::from(STEPS))
            })
            .collect(),
        EdgeShape::Collapsed => vec![edge.start().point()],
    }
}

/// The face across `edge` from `f`, if there is one alone; `Some(f)` at a seam.
fn across(edge: Edge<'_>, f: FaceId) -> Option<FaceId> {
    let mut other = edge.fins().map(|n| n.face).filter(|&g| g != f);
    match (other.next(), other.next()) {
        (None, _) => Some(f),
        (Some(g), None) => Some(g),
        _ => None,
    }
}

/// The length across face `f`'s box, which no two of its points are farther apart than.
fn size(body: &Brep, f: FaceId) -> f64 {
    body.face(f)
        .and_then(Face::bounding_box)
        .map_or(f64::INFINITY, |b| (b.max() - b.min()).length())
}

/// `s` as a ring about `axis`: a cylinder or cone whose axis stays within `tol` of it over the
/// heights `over`, the turn of the wall's own circles counted in.
fn ring(axis: &Axis, s: &Surface, over: [f64; 2], tol: f64) -> Option<(f64, f64)> {
    let (frame, r, slope) = match s {
        Surface::Cylinder(c) => (c.frame(), c.radius().mm(), 0.0),
        Surface::Cone(c) => (c.frame(), c.radius().mm(), c.slope()),
        _ => return None,
    };
    let z = frame.z().as_vec();
    let off = frame.origin() - axis.origin;
    let (h, c) = (off.dot(axis.along), z.dot(axis.along));
    if c.abs() < 0.5 {
        return None;
    }
    let slope = slope * c.signum();
    let own = (r - slope * h, slope);
    let turn = z.cross(axis.along).length();
    // the distance between two lines is convex along them: its most is at an end
    over.iter()
        .all(|&at| {
            let v = off + z * ((at - h) / c);
            let apart = (v - axis.along * v.dot(axis.along)).length();
            apart + turn * (own.0 + slope * at).abs() * (1.0 + slope.abs()) <= tol
        })
        .then_some(own)
}

/// Whether the walls `f` and `g` along one direction, which touch, lie on one plane or one
/// cylinder within `tol` over both their boxes.
fn alike(body: &Brep, (f, p): (FaceId, &Surface), (g, q): (FaceId, &Surface), tol: f64) -> bool {
    let over = size(body, f) + size(body, g);
    match (p, q) {
        (Surface::Plane(p), Surface::Plane(q)) => {
            let turn = p.frame().z().as_vec().cross(q.frame().z().as_vec());
            turn.length() * over <= tol
        }
        (Surface::Cylinder(p), Surface::Cylinder(q)) => {
            let Some(b) = body.face(f).and_then(Face::bounding_box) else {
                return false;
            };
            let mid = b.min() + (b.max() - b.min()) * 0.5;
            // the feet of one point near both on the two axes
            let foot = |c: &Cylinder| {
                let (o, z) = (c.frame().origin(), c.frame().z().as_vec());
                o + z * (mid - o).dot(z)
            };
            let turn = p.frame().z().as_vec().cross(q.frame().z().as_vec());
            (p.radius().mm() - q.radius().mm()).abs()
                + (foot(p) - foot(q)).length()
                + turn.length() * (over + p.radius().mm())
                <= tol
        }
        _ => false,
    }
}

/// Whether two rings are one surface over the heights `at`.
fn same_ring(p: (f64, f64), q: (f64, f64), at: [f64; 2], tol: f64) -> bool {
    at.iter()
        .all(|h| ((p.0 + p.1 * h) - (q.0 + q.1 * h)).abs() <= tol)
}

/// The lowest and highest of `at`.
fn span(at: impl IntoIterator<Item = f64>) -> [f64; 2] {
    at.into_iter()
        .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], h| {
            [lo.min(h), hi.max(h)]
        })
}

/// The heights the wall `f`, which turns about `axis` or runs along it, reaches: its rim's, each
/// end within `tol` of the true one. `None` where they are not bounded so.
fn rise(body: &Brep, f: FaceId, axis: &Axis, tol: f64) -> Option<[f64; 2]> {
    let mut range = AxialRange::new(axis.origin, axis.unit, tol)?;
    for u in body.face(f)?.uses() {
        match u.edge().shape() {
            EdgeShape::Curve { curve, interval } => range.add(curve, *interval)?,
            EdgeShape::Collapsed => range.add_point(u.edge().start().point())?,
        }
    }
    range
        .extent()
        .filter(|e| e.within_tolerance)
        .map(|e| e.range)
}

/// Whether plane face `f` is square to `axis` and every face beside it is in `walls`: a floor,
/// or the flat ring between two bores.
fn flat_within(
    body: &Brep,
    f: FaceId,
    axis: &Axis,
    walls: &BTreeSet<FaceId>,
    rd: Reads<'_>,
) -> bool {
    body.face(f).is_some_and(|face| {
        flat_of(body, face, rd)
            .is_some_and(|(_, n)| axis.square(n, size(body, f), body.resolution().zone().mm()))
            && face
                .uses()
                .all(|u| across(u.edge(), f).is_some_and(|g| g == f || walls.contains(&g)))
    })
}

/// The hole whose walls turn about the axis of the cylinder or cone `start`.
fn turned(body: &Brep, start: FaceId, rd: Reads<'_>) -> Option<Hole> {
    let tol = body.resolution().zone().mm();
    let first = surface_of(body, start, rd)?;
    let frame = match &first {
        Surface::Cylinder(c) => *c.frame(),
        Surface::Cone(c) => *c.frame(),
        _ => return None,
    };
    let axis = Axis {
        origin: frame.origin(),
        along: frame.z().as_vec(),
        unit: frame.z(),
        x: frame.x().as_vec(),
    };
    let ring_of = |f: FaceId| {
        let s = surface_of(body, f, rd)?;
        matches!(s, Surface::Cylinder(_) | Surface::Cone(_))
            .then(|| ring(&axis, &s, rise(body, f, &axis, tol)?, tol))?
    };
    // the rings, reached from wall to wall and across the flats between them
    let mut walls: BTreeMap<FaceId, (f64, f64)> = BTreeMap::new();
    walls.insert(start, ring_of(start)?);
    let mut near: BTreeSet<FaceId> = BTreeSet::new();
    let mut todo = vec![start];
    while let Some(f) = todo.pop() {
        for u in body.face(f)?.uses() {
            let g = across(u.edge(), f)?;
            if walls.contains_key(&g) || !near.insert(g) {
                continue;
            }
            if let Some(r) = ring_of(g) {
                walls.insert(g, r);
                near.remove(&g);
                todo.push(g);
            } else if flat_of(body, body.face(g)?, rd)
                .is_some_and(|(_, n)| axis.square(n, size(body, g), tol))
            {
                // a flat ring: every face beside it turns about the axis too
                let round: Option<Vec<(FaceId, (f64, f64))>> = body
                    .face(g)?
                    .uses()
                    .map(|u| {
                        let h = across(u.edge(), g).filter(|&h| h != g)?;
                        Some((h, ring_of(h)?))
                    })
                    .collect();
                for (h, r) in round.into_iter().flatten() {
                    if walls.insert(h, r).is_none() {
                        near.remove(&h);
                        todo.push(h);
                    }
                }
            }
        }
    }
    let ids: BTreeSet<FaceId> = walls.keys().copied().collect();
    let flats: Vec<FaceId> = near
        .into_iter()
        .filter(|&g| flat_within(body, g, &axis, &ids, rd))
        .collect();
    // the pieces of one surface that touch are one ring
    let mut rings: Vec<(Ring, [f64; 2])> = Vec::new();
    let mut left = ids.clone();
    while let Some(f) = left.pop_first() {
        let (own, mut at) = (*walls.get(&f)?, rise(body, f, &axis, tol)?);
        let mut faces = vec![f];
        let mut next = 0;
        while let Some(&g) = faces.get(next) {
            next += 1;
            for u in body.face(g)?.uses() {
                let h = across(u.edge(), g)?;
                if !left.contains(&h) {
                    continue;
                }
                let over = rise(body, h, &axis, tol)?;
                if same_ring(own, *walls.get(&h)?, over, tol) {
                    left.remove(&h);
                    at = [at[0].min(over[0]), at[1].max(over[1])];
                    faces.push(h);
                }
            }
        }
        let (r, slope) = own;
        rings.push((
            Ring {
                at: r,
                slope,
                faces,
            },
            at,
        ));
    }
    rings.sort_by(|a, b| (a.1[0] + a.1[1]).total_cmp(&(b.1[0] + b.1[1])));
    // the material is outside every wall
    for (r, _) in &rings {
        let (p, n) = outward(body.face(*r.faces.first()?)?, |_| true)?;
        if n.dot(p - axis.at(axis.height(p))) >= 0.0 {
            return None;
        }
    }
    // where each ring joins the next: at the circle they meet in, or at the flat between them
    let mut joints: Vec<f64> = Vec::new();
    for pair in rings.windows(2) {
        let [(a, _), (b, _)] = pair else { return None };
        let shared = |f: &FaceId| -> Vec<f64> {
            body.face(*f).map_or_else(Vec::new, |w| {
                w.uses()
                    .filter(|u| {
                        across(u.edge(), *f).is_some_and(|g| {
                            b.faces.contains(&g)
                                || (flats.contains(&g)
                                    && body.face(g).is_some_and(|flat| {
                                        beside(flat).iter().any(|(_, h)| b.faces.contains(h))
                                    }))
                        })
                    })
                    .map(|u| axis.height(u.edge().start().point()))
                    .collect()
            })
        };
        let [lo, hi] = span(a.faces.iter().flat_map(shared));
        if !lo.is_finite() || !hi.is_finite() || hi - lo > tol {
            return None;
        }
        joints.push(lo);
    }
    // the one below lies below the joint and the one above it above: no order taken from middles
    let stacked = rings.windows(2).zip(&joints).all(|(pair, j)| {
        matches!(pair, [(_, a), (_, b)] if a[1] <= j + 2.0 * tol && b[0] >= j - 2.0 * tol)
    });
    if !stacked {
        return None;
    }
    if joints.windows(2).any(|w| !matches!(w, [a, b] if b > a)) {
        return None;
    }
    // each end: a floor, which faces up at the low end and down at the high one, a cone's point,
    // or open
    let end = |(r, at): &(Ring, [f64; 2]), high: bool, joint: Option<f64>| -> Option<End> {
        for &g in &flats {
            let face = body.face(g)?;
            let (p, n) = flat_of(body, face, rd)?;
            let level = axis.height(p);
            let on_ring = beside(face).iter().all(|(_, w)| r.faces.contains(w));
            if on_ring
                && (n.dot(axis.along) < 0.0) == high
                && joint.is_none_or(|j| (level - j).abs() > tol)
            {
                return Some(End::Floor(level, g));
            }
        }
        let narrows = if high { r.slope < 0.0 } else { r.slope > 0.0 };
        let pointed = r.faces.iter().filter_map(|&f| body.face(f)).any(|f| {
            f.uses()
                .any(|u| matches!(u.edge().shape(), EdgeShape::Collapsed))
        });
        Some(if narrows && pointed {
            End::Point(-r.at / r.slope)
        } else {
            End::Open(if high { at[1] } else { at[0] })
        })
    };
    let (low, high) = (rings.first()?, rings.last()?);
    let ends = [
        end(low, false, joints.first().copied())?,
        end(high, true, joints.last().copied())?,
    ];
    let half = rings
        .iter()
        .flat_map(|(r, at)| at.map(|h| r.radius(h)))
        .fold(0.0, f64::max);
    let mut faces = ids;
    faces.extend(flats);
    Some(Hole {
        axis,
        profile: Profile::Turned {
            rings: rings.into_iter().map(|(r, _)| r).collect(),
            joints,
        },
        ends,
        faces,
        half,
    })
}

/// Whether `s` runs along `along`: a plane that holds it, or a cylinder about it,
/// within `tol` over the length `over`.
fn runs_along(s: &Surface, axis: &Axis, over: f64, tol: f64) -> bool {
    match s {
        Surface::Plane(p) => p.frame().z().as_vec().dot(axis.along).abs() * over <= tol,
        Surface::Cylinder(c) => axis.square(c.frame().z().as_vec(), over + c.radius().mm(), tol),
        _ => false,
    }
}

/// The hole whose walls run along `along` from the wall `start`, and close round it.
fn straight(body: &Brep, start: FaceId, along: Vec3, rd: Reads<'_>) -> Option<Hole> {
    let tol = body.resolution().zone().mm();
    let side = if along.x.abs() < 0.9 {
        Vec3::X
    } else {
        Vec3::Y
    };
    let origin = outward(body.face(start)?, |_| true)?.0;
    let frame = Frame::new(origin, along, side)?;
    let axis = Axis {
        origin,
        along: frame.z().as_vec(),
        unit: frame.z(),
        x: frame.x().as_vec(),
    };
    let flat = |p: Point3| {
        let v = p - origin;
        Point2::new(v.dot(frame.x().as_vec()), v.dot(frame.y().as_vec()))
    };
    // an edge that stays within `tol` of a line along the axis, whole
    let ruling = |e: Edge<'_>| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return false;
        };
        let a = e.start().point();
        let len = (e.end().point() - a).dot(axis.along);
        len.abs() > tol
            && curve
                .farthest_from_segment(interval.min(), interval.max(), a, a + axis.along * len)
                .is_some_and(|d| d <= tol)
    };
    // round the hole from corner to corner
    let mut sides: Vec<(Segment, Vec<FaceId>)> = Vec::new();
    let mut walls: BTreeSet<FaceId> = BTreeSet::new();
    let mut entry: Option<Point2> = None;
    let mut first: Option<Point2> = None;
    let mut at = start;
    loop {
        // the pieces of this wall's surface that touch, and the rulings it meets other walls at
        let own = surface_of(body, at, rd).filter(|s| runs_along(s, &axis, size(body, at), tol))?;
        let mut faces = vec![at];
        let mut corners: Vec<(Point2, FaceId)> = Vec::new();
        let mut next = 0;
        while let Some(&f) = faces.get(next) {
            next += 1;
            for u in body.face(f)?.uses() {
                let g = across(u.edge(), f)?;
                if faces.contains(&g) {
                    continue;
                }
                if surface_of(body, g, rd).is_some_and(|s| alike(body, (g, &s), (at, &own), tol)) {
                    faces.push(g);
                } else if ruling(u.edge()) {
                    let p = flat(u.start().point());
                    if corners.iter().all(|(q, _)| (*q - p).length() > tol) {
                        corners.push((p, g));
                    }
                }
            }
        }
        let &[one, other] = corners.as_slice() else {
            return None;
        };
        let (from, to) = match entry {
            Some(p) if (other.0 - p).length() <= tol => (other, one),
            Some(p) if (one.0 - p).length() > tol => return None,
            _ => (one, other),
        };
        let on = body.face(at)?;
        // a point of the wall between its corners
        let mid = on
            .uses()
            .filter(|u| !ruling(u.edge()))
            .filter_map(|u| u.edge().middle())
            .map(flat)
            .find(|m| (*m - from.0).length() > tol && (*m - to.0).length() > tol)?;
        let segment = match &own {
            Surface::Cylinder(c) => {
                let centre = flat(c.frame().origin());
                let (a, b, m) = (from.0 - centre, to.0 - centre, mid - centre);
                let turn = |v: scx_num::vector2d::Vec2| {
                    let t = fmath::atan2(a.cross(v), a.dot(v));
                    if t < 0.0 {
                        t + core::f64::consts::TAU
                    } else {
                        t
                    }
                };
                let sense = if turn(m) < turn(b) {
                    Sense::Forward
                } else {
                    Sense::Reversed
                };
                Segment::arc(centre, from.0, to.0, sense)
            }
            _ => Segment::line(from.0, to.0),
        };
        first = first.or(Some(from.0));
        if faces.iter().any(|f| !walls.insert(*f)) {
            return None;
        }
        sides.push((segment, faces));
        entry = Some(to.0);
        if first.is_some_and(|p| (p - to.0).length() <= tol) {
            break;
        }
        at = to.1;
    }
    let region = Region::new(
        sides.iter().map(|(s, _)| *s).collect(),
        Vec::new(),
        body.resolution(),
    )
    .ok()?;
    // the material is outside: a step from the first wall out of it goes into the section
    let (p, n) = outward(body.face(start)?, |e| !ruling(e))?;
    let into = Point2::new(n.dot(frame.x().as_vec()), n.dot(frame.y().as_vec()));
    let boxed = sides.iter().fold(
        [
            f64::INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NEG_INFINITY,
        ],
        |[x0, y0, x1, y1], (s, _)| {
            let q = s.start();
            [x0.min(q.x), y0.min(q.y), x1.max(q.x), y1.max(q.y)]
        },
    );
    let half = 0.5 * fmath::hypot(boxed[2] - boxed[0], boxed[3] - boxed[1]).max(tol)
        + sides
            .iter()
            .filter_map(|(_, f)| match surface_of(body, *f.first()?, rd)? {
                Surface::Cylinder(c) => Some(c.radius().mm()),
                _ => None,
            })
            .fold(0.0, f64::max);
    let q = flat(p);
    let step = Point2::new(q.x + 8.0 * tol * into.x, q.y + 8.0 * tol * into.y);
    if !matches!(region.classify(step), Ok(Place::Inside)) {
        return None;
    }
    let mut heights: Vec<f64> = Vec::new();
    for &f in &walls {
        heights.extend(rise(body, f, &axis, tol)?);
    }
    let [lo, hi] = span(heights);
    let mut ends = [End::Open(lo), End::Open(hi)];
    let mut faces = walls.clone();
    for g in walls
        .iter()
        .filter_map(|&f| body.face(f))
        .flat_map(|f| beside(f).into_iter().map(|b| b.1).collect::<Vec<_>>())
        .filter(|g| !walls.contains(g))
        .collect::<BTreeSet<_>>()
    {
        if flat_within(body, g, &axis, &walls, rd) {
            // a floor faces into the hole: up at the low end, down at the high one
            let (p, n) = flat_of(body, body.face(g)?, rd)?;
            let [bottom, top] = &mut ends;
            *(if n.dot(axis.along) > 0.0 { bottom } else { top }) = End::Floor(axis.height(p), g);
            faces.insert(g);
        }
    }
    Some(Hole {
        axis,
        profile: Profile::Straight { frame, sides },
        ends,
        faces,
        half,
    })
}

/// The hole that has `start` as a wall, open at one end at least, or `None`.
fn hole_from(body: &Brep, start: FaceId, rd: Reads<'_>) -> Option<Hole> {
    let made = turned(body, start, rd).or_else(|| {
        let s = surface_of(body, start, rd)?;
        let along: Vec<Vec3> = match &s {
            Surface::Cylinder(c) => vec![c.frame().z().as_vec()],
            Surface::Plane(_) => {
                // along a straight edge of it
                let mut dirs: Vec<Vec3> = Vec::new();
                for (e, _) in beside(body.face(start)?) {
                    let e = body.edge(e)?;
                    let v = e.end().point() - e.start().point();
                    let len = v.length();
                    let straight = len > 0.0
                        && points(e).iter().all(|&p| {
                            (p - e.start().point()).cross(v).length()
                                <= len * body.resolution().zone().mm()
                        });
                    let v = v * (1.0 / len.max(f64::MIN_POSITIVE));
                    if straight && dirs.iter().all(|d| d.cross(v).length() > PARALLEL) {
                        dirs.push(v);
                    }
                }
                dirs
            }
            _ => return None,
        };
        along.into_iter().find_map(|a| straight(body, start, a, rd))
    })?;
    made.ends
        .iter()
        .any(|e| matches!(e, End::Open(_)))
        .then_some(made)
}

/// Whether something may open on the round `face`: it has a loop inside its own, or meets a face
/// beside it in several edges, as where a hole cuts the line it runs into a flat along. Read
/// first, so a round with no hole in it costs a walk of its edges.
fn opened(face: Face<'_>) -> bool {
    let mut met = BTreeSet::new();
    face.loops().len() > 1
        || beside(face)
            .into_iter()
            .any(|(_, g)| g != face.id() && !met.insert(g))
}

/// The faces across one face from `face` that something opens on and that turn about the axis of
/// the round `face`, where it is nearer than the corner `face`'s two flats run on to: the other
/// side of a sheet's bend. The flats meet there while the round is off, past the far side, so
/// both rounds come off and go back together. A far side that the corner stays within is left.
fn other_side(body: &Brep, face: Face<'_>, own: &Cylinder, rd: Reads<'_>) -> Vec<FaceId> {
    let across: BTreeSet<FaceId> = beside(face)
        .into_iter()
        .filter_map(|(_, g)| body.face(g))
        .flat_map(beside)
        .map(|(_, h)| h)
        .filter(|&h| h != face.id() && body.face(h).is_some_and(opened))
        .collect();
    if across.is_empty() {
        return Vec::new();
    }
    let axis = Axis {
        origin: own.frame().origin(),
        along: own.frame().z().as_vec(),
        unit: own.frame().z(),
        x: own.frame().x().as_vec(),
    };
    let tol = body.resolution().zone().mm();
    let r = own.radius().mm();
    let flats: Vec<Vec3> = beside(face)
        .into_iter()
        .filter_map(|(_, g)| {
            let (p, n) = flat_of(body, body.face(g)?, rd)?;
            Some((p, n, size(body, g)))
        })
        .filter(|(p, n, over)| {
            n.dot(axis.along).abs() * over <= tol
                && ((*p - axis.origin).dot(*n).abs() - r).abs() <= tol
        })
        .map(|(_, n, _)| n)
        .collect();
    let corner = flats
        .iter()
        .flat_map(|n| flats.iter().map(|m| 1.0 + n.dot(*m)))
        .filter(|c| *c > PARALLEL)
        .map(|c| r * (2.0 / c).sqrt())
        .fold(r, f64::max);
    across
        .into_iter()
        .filter(|&h| {
            surface_of(body, h, rd)
                .filter(|s| matches!(s, Surface::Cylinder(_)))
                .and_then(|s| ring(&axis, &s, rise(body, h, &axis, tol)?, tol))
                .is_some_and(|(far, _)| far > r && far < corner)
        })
        .collect()
}

/// The rounds beside the asked planes that holes may open on.
#[derive(Default)]
struct Rounds {
    /// Cylinders along an asked plane and tangent to it, not asked themselves, where something opens on them
    /// or on the other side of their bend.
    beside: BTreeSet<FaceId>,
    /// Those something opens on, of `beside` and of the other sides ([`other_side`]).
    opened: BTreeSet<FaceId>,
}

/// The [`Rounds`] of `asks`.
fn rounds(body: &Brep, asks: &[(FaceId, Length)], cx: &mut Cx<'_>) -> Result<Rounds, OffsetError> {
    let asked = |f: FaceId| asks.iter().any(|a| a.0 == f);
    let mut out = Rounds::default();
    for &(f, _) in asks {
        let Some(face) = body.face(f) else { continue };
        let Some((_, n)) = flat_of(body, face, reads(cx)) else {
            continue;
        };
        for (e, g) in beside(face) {
            if asked(g) || out.beside.contains(&g) {
                continue;
            }
            let Some(round) = body.face(g) else { continue };
            // A round along a straight line, its axis along the plane. A rim's round (a ring) comes
            // off with its holes in it (`scx_local`'s mouths) and is left to that; a wall that
            // stands on the plane, as each hole of a plate does, is told here too.
            let own = match surface_of(body, g, reads(cx)) {
                Some(Surface::Cylinder(c))
                    if n.dot(c.frame().z().as_vec()).abs() * size(body, g)
                        <= body.resolution().zone().mm() =>
                {
                    c
                }
                _ => continue,
            };
            let mut found = other_side(body, round, &own, reads(cx));
            found.extend(opened(round).then_some(g));
            found.retain(|h| !asked(*h));
            if !found.is_empty()
                && body.edge(e).is_some_and(|e| e.fins().count() == 2)
                && tangent(body, e, cx)?
            {
                out.beside.insert(g);
                out.opened.extend(found);
            }
        }
    }
    Ok(out)
}

/// The holes that open on `rounds`, each once.
fn holes(
    body: &Brep,
    asks: &[(FaceId, Length)],
    rounds: &BTreeSet<FaceId>,
    cx: &Cx<'_>,
) -> Result<Vec<Hole>, OffsetError> {
    let mut out: Vec<Hole> = Vec::new();
    let mut read: BTreeSet<FaceId> = BTreeSet::new();
    for face in rounds.iter().filter_map(|&r| body.face(r)) {
        // the faces beside it, and those that only touch its rim: a hole that reaches the line where
        // the flat runs into the round and stops there
        let near = beside(face).into_iter().map(|(_, g)| g);
        let touching = face
            .uses()
            .flat_map(|u| u.edge().ends().to_vec())
            .filter_map(|v| body.vertex(v))
            .flat_map(|v| {
                v.edges()
                    .flat_map(|e| e.fins().map(|n| n.face).collect::<Vec<_>>())
                    .collect::<Vec<_>>()
            });
        for g in near.chain(touching) {
            if g == face.id()
                || rounds.contains(&g)
                || asks.iter().any(|a| a.0 == g)
                || !read.insert(g)
            {
                continue;
            }
            let hole = hole_from(body, g, reads(cx));
            // a wall whose proof was stopped is no hole: the stop is the answer
            cx.stop.check().map_err(|_| OffsetError::Stopped)?;
            if let Some(hole) = hole
                && hole
                    .faces
                    .iter()
                    .all(|f| !rounds.contains(f) && asks.iter().all(|a| a.0 != *f))
            {
                read.extend(hole.faces.iter().copied());
                out.push(hole);
            }
        }
    }
    Ok(out)
}

/// The farthest the move takes a point of a round between two planes, each asked by its
/// distance or standing: the travel of their edge.
fn travel(body: &Brep, asks: &[(FaceId, Length)], rounds: &BTreeSet<FaceId>, rd: Reads<'_>) -> f64 {
    let by = |f: FaceId| asks.iter().find(|a| a.0 == f).map_or(0.0, |a| a.1.mm());
    let mut far = asks.iter().map(|a| a.1.mm().abs()).fold(0.0, f64::max);
    for face in rounds.iter().filter_map(|&r| body.face(r)) {
        let flats: Vec<(FaceId, Vec3)> = beside(face)
            .into_iter()
            .filter_map(|(_, g)| Some((g, flat_of(body, body.face(g)?, rd)?.1)))
            .collect();
        for &(f, n) in flats.iter().filter(|p| asks.iter().any(|a| a.0 == p.0)) {
            for &(g, m) in flats.iter().filter(|p| p.0 != f) {
                let (a, b, c) = (by(f), by(g), n.dot(m));
                let sin = n.cross(m).length();
                if sin > PARALLEL {
                    far = far.max((a * a + b * b - 2.0 * a * b * c).max(0.0).sqrt() / sin);
                }
            }
        }
    }
    far
}

/// The refusal of the hole `hole` for `why`.
fn refused(hole: &Hole, why: HoleWhy) -> OffsetError {
    OffsetError::Unsupported(OffsetUnsupported::Hole {
        faces: hole.faces.iter().copied().collect(),
        why,
    })
}

/// The refusal of the holes `all` together for `why`.
fn refused_all(all: &[Placed], why: HoleWhy) -> OffsetError {
    let faces: BTreeSet<FaceId> = all.iter().flat_map(|p| p.hole.faces.clone()).collect();
    OffsetError::Unsupported(OffsetUnsupported::Hole {
        faces: faces.into_iter().collect(),
        why,
    })
}

/// A stop or a spent budget, which is no answer about a hole and is passed on as it is.
const fn unanswered(kind: ErrorKind) -> Option<OffsetError> {
    match kind {
        ErrorKind::Cancelled => Some(OffsetError::Stopped),
        ErrorKind::Exhausted => Some(OffsetError::Exhausted),
        _ => None,
    }
}

/// The faces that `of`, faces of the body `changes` were given, went to.
fn onward(changes: &Changes, of: &BTreeSet<FaceId>) -> BTreeSet<FaceId> {
    of.iter().flat_map(|&f| changes.faces.kept(f)).collect()
}

/// The faces on region `r`.
fn faces_on(body: &Brep, r: RegionId) -> BTreeSet<FaceId> {
    body.region(r)
        .into_iter()
        .flat_map(|r| {
            r.shells()
                .flat_map(|s| s.faces().map(|(f, _)| f.id()).collect::<Vec<_>>())
        })
        .collect()
}

/// The solids of a body a tool may cut, and those it must not.
struct Apart {
    /// The body to cut, its ids the whole body's.
    own: Brep,
    /// The other solids the tool's box meets, none where it meets none.
    others: Option<Brep>,
}

/// A box holding edge `e` and its end vertices, which need not lie in the edge's own box; `None`
/// where one of them has none.
fn edge_reach(e: Edge<'_>) -> Option<Extent3d> {
    let ends = e.start().bounding_box()?.union(e.end().bounding_box()?);
    Some(e.bounding_box()?.union(ends))
}

/// A box holding face `f`, its trim edges and their vertices, which need not lie in the face's own
/// box; `None` where one of them has none.
fn face_reach(f: Face<'_>) -> Option<Extent3d> {
    f.uses()
        .map(|u| edge_reach(u.edge()))
        .fold(f.bounding_box(), |a, b| Some(a?.union(b?)))
}

/// The box of each thing in `body` that bounds no solid: a face with none on either side, a wire, a
/// lone vertex; `None` for one that has no box.
fn loose(body: &Brep) -> Vec<Option<Extent3d>> {
    let sheets = body
        .faces()
        .filter(|f| {
            !FaceSide::BOTH
                .iter()
                .any(|&s| f.shell(s).region().is_solid())
        })
        .map(face_reach);
    let wires = body
        .shells()
        .flat_map(|s| s.wires().map(edge_reach).collect::<Vec<_>>());
    let points = body.shells().flat_map(|s| {
        s.lone_vertices()
            .map(Vertex::bounding_box)
            .collect::<Vec<_>>()
    });
    sheets.chain(wires).chain(points).collect()
}

/// `body` with every solid but the hole's own taken out that the box of `tool` meets. `at` is
/// where the hole stood in the body as given, which `changes` lead from.
///
/// # Errors
///
/// [`HoleWhy::OtherSolid`] where a solid the box meets is not told to be the hole's own or
/// another, touches across that line, or one lies in a hollow of the other; where a sheet, a wire or a
/// lone vertex lies in the box, which the cut may clip or take whole; and where the body holds one
/// anywhere and a solid is to be taken out.
fn apart(
    body: &Brep,
    changes: &Changes,
    at: &Stood,
    tool: &Brep,
    doc: Document,
) -> Result<Option<Apart>, HoleWhy> {
    let over = tool
        .faces()
        .map(face_reach)
        .reduce(|a, b| Some(a?.union(b?)))
        .flatten();
    // the box meets the tool's, or one of the two has none
    let meets = |own: Option<Extent3d>| match (own, over) {
        (Some(b), Some(t)) => b.intersect(t).is_some(),
        _ => true,
    };
    if loose(body).into_iter().any(meets) {
        return Err(HoleWhy::OtherSolid);
    }
    let lumps: Vec<RegionId> = body.lumps().collect();
    if lumps.len() < 2 {
        return Ok(None);
    }
    let near = |fs: &BTreeSet<FaceId>| {
        meets(
            fs.iter()
                .filter_map(|&f| body.face(f))
                .map(face_reach)
                .reduce(|a, b| Some(a?.union(b?)))
                .flatten(),
        )
    };
    let mut kept: Vec<RegionId> = Vec::new();
    let mut others: Vec<RegionId> = Vec::new();
    let mut owned = false;
    let (solid, rest) = (onward(changes, &at.solid), onward(changes, &at.rest));
    for l in lumps {
        let fs = faces_on(body, l);
        let (own, other) = (!fs.is_disjoint(&solid), !fs.is_disjoint(&rest));
        owned |= own;
        if own && !other || !near(&fs) {
            kept.push(l);
        } else if other && !own {
            others.push(l);
        } else {
            return Err(HoleWhy::OtherSolid);
        }
    }
    if !owned {
        return Err(HoleWhy::OtherSolid);
    }
    if others.is_empty() {
        return Ok(None);
    }
    let split = |a: RegionId, b: RegionId| others.contains(&a) != others.contains(&b);
    if body.region_contacts().iter().any(|c| {
        let [a, b] = c.regions;
        split(a, b)
    }) {
        return Err(HoleWhy::OtherSolid);
    }
    // one inside a hollow of the other has no place outside to be put back to
    for hollow in body.regions().filter(|r| !r.is_solid() && !r.is_outside()) {
        let on = faces_on(body, hollow.id());
        let beside: BTreeSet<bool> = on
            .iter()
            .filter_map(|&f| body.face(f))
            .flat_map(|f| [FaceSide::Front, FaceSide::Back].map(|s| f.shell(s).region()))
            .filter(|r| r.is_solid())
            .map(|r| others.contains(&r.id()))
            .collect();
        if beside.len() > 1 {
            return Err(HoleWhy::OtherSolid);
        }
    }
    let part = |regions: &[RegionId]| body.part(regions, &doc).map_err(|_| HoleWhy::OtherSolid);
    let (own, others) = (part(&kept)?.0, part(&others)?.0);
    // a part leaves out what bounds no solid of it: a sheet, a wire or a vertex in space is on
    // neither side, and could not be put back
    let one = |a: bool, b: bool| a != b;
    let whole = body
        .faces()
        .all(|f| one(own.face(f.id()).is_some(), others.face(f.id()).is_some()))
        && body
            .edges()
            .all(|e| one(own.edge(e.id()).is_some(), others.edge(e.id()).is_some()))
        && body.vertices().all(|v| {
            one(
                own.vertex(v.id()).is_some(),
                others.vertex(v.id()).is_some(),
            )
        });
    if !whole {
        return Err(HoleWhy::OtherSolid);
    }
    Ok(Some(Apart {
        own,
        others: Some(others),
    }))
}

/// `cut` with the solids `others` put back as they were: each of their faces, edges and vertices
/// gets a new id and comes from the one it was.
fn put_back(cut: Done<Offset>, others: &Brep, cx: &Cx<'_>) -> Result<Done<Offset>, OffsetError> {
    fn from<I: Tracked>(c: &mut EntityChanges<I>, was: Vec<I>, map: &IdMap) {
        c.created = was
            .iter()
            .filter_map(|&i| Some((i.renumbered(map)?, Origins::new(vec![i.origin()]))))
            .collect();
        c.created.sort_by_key(|c| c.0);
        c.removed = was;
        c.removed.sort_unstable();
    }
    let mut draft = cut.body.edit();
    let map = draft
        .append(others)
        .map_err(|e| OffsetError::Defect(OffsetDefect::Table(e)))?;
    let (body, mut changes) = draft
        .finish(cx.doc)
        .map_err(|u| OffsetError::Defect(OffsetDefect::Finish(u.cause)))?;
    from(
        &mut changes.faces,
        others.faces().map(Face::id).collect(),
        &map,
    );
    from(
        &mut changes.edges,
        others.edges().map(Edge::id).collect(),
        &map,
    );
    from(
        &mut changes.vertices,
        others.vertices().map(Vertex::id).collect(),
        &map,
    );
    Ok(cut.then(Done::new(body, changes, Report::empty(0))))
}

/// What a tool's faces are: the faces of the hole each stands for, none for an open end.
type Roles = BTreeMap<FaceId, Vec<FaceId>>;

impl Hole {
    /// The solid that drills the hole, run on `past` its open ends; `None` where its axis makes no
    /// frame.
    fn tool(&self, past: f64, cx: &mut Cx<'_>) -> Result<Option<(Brep, Roles)>, MakeError> {
        let run = |end: End, out: f64| match end {
            End::Open(h) => h + out * past,
            end => end.height(),
        };
        let (lo, hi) = (run(self.ends[0], -1.0), run(self.ends[1], 1.0));
        let floor = |end: End| match end {
            End::Floor(_, f) => vec![f],
            End::Open(_) | End::Point(_) => Vec::new(),
        };
        let mut roles = Roles::new();
        let mm = Length::from_mm;
        match &self.profile {
            Profile::Straight { frame, sides } => {
                let outer = sides.iter().map(|(s, _)| *s).collect();
                let region = Region::new(outer, Vec::new(), cx.doc.resolution())?;
                let Made { body, faces } =
                    scx_make::extrude(&region, frame, Span::new(mm(lo), mm(hi)), cx)?;
                roles.insert(faces.start, floor(self.ends[0]));
                roles.insert(faces.end, floor(self.ends[1]));
                for (&w, (_, of)) in faces.walls.iter().flatten().zip(sides) {
                    roles.insert(w, of.clone());
                }
                Ok(Some((body, roles)))
            }
            Profile::Turned { rings, joints } => {
                let Axis { along, x, .. } = self.axis;
                if let ([ring], true) = (rings.as_slice(), rings.iter().all(|r| r.slope == 0.0)) {
                    let Some(frame) = Frame::new(self.axis.at(lo), along, x) else {
                        return Ok(None);
                    };
                    let made = scx_make::cylinder(&frame, mm(ring.at), mm(hi - lo), cx)?;
                    roles.insert(made.faces.bottom, floor(self.ends[0]));
                    roles.insert(made.faces.top, floor(self.ends[1]));
                    roles.insert(made.faces.wall, ring.faces.clone());
                    return Ok(Some((made.body, roles)));
                }
                // The section, the axis its y: what each segment stands for beside it.
                let mut at: Vec<(Point2, Vec<FaceId>)> =
                    vec![(Point2::new(0.0, lo), floor(self.ends[0]))];
                for (i, r) in rings.iter().enumerate() {
                    let from = i.checked_sub(1).and_then(|j| joints.get(j)).copied();
                    let to = joints.get(i).copied();
                    // a cone narrowing past an open end stops at its point
                    let point = if r.slope == 0.0 {
                        None
                    } else {
                        Some(-r.at / r.slope)
                    };
                    let from = from.unwrap_or_else(|| match point {
                        Some(p) if r.slope > 0.0 => lo.max(p),
                        _ => lo,
                    });
                    let to = to.unwrap_or_else(|| match point {
                        Some(p) if r.slope < 0.0 => hi.min(p),
                        _ => hi,
                    });
                    at.push((Point2::new(r.radius(from).max(0.0), from), r.faces.clone()));
                    // the flat above it, or the high end
                    let above = if to == hi {
                        floor(self.ends[1])
                    } else {
                        Vec::new()
                    };
                    at.push((Point2::new(r.radius(to).max(0.0), to), above));
                }
                let top = at.last().map_or(hi, |p| p.0.y);
                at.push((Point2::new(0.0, top), Vec::new()));
                if let Some(low) = at.get(1).map(|p| p.0.y)
                    && let Some(p) = at.first_mut()
                {
                    p.0.y = low;
                }
                // no segment between two places the resolution holds as one
                let tol = cx.doc.resolution().zone().mm();
                let mut kept: Vec<(Point2, Vec<FaceId>)> = Vec::new();
                for (p, of) in at {
                    match kept.last_mut() {
                        Some(l) if (l.0 - p).length() <= tol => l.1 = of,
                        _ => kept.push((p, of)),
                    }
                }
                let ends = kept.iter().map(|p| p.0).cycle().skip(1);
                let outer = kept
                    .iter()
                    .zip(ends)
                    .map(|((p, _), q)| Segment::line(*p, q))
                    .collect();
                let region = Region::new(outer, Vec::new(), cx.doc.resolution())?;
                let Some(frame) = Frame::new(self.axis.origin, x.cross(along), x) else {
                    return Ok(None);
                };
                let made = scx_make::revolve(&region, &frame, Turn::Full, cx)?;
                for (w, (_, of)) in made.faces.walls.iter().flatten().zip(&kept) {
                    for f in w.faces() {
                        roles.insert(f, of.clone());
                    }
                }
                Ok(Some((made.body, roles)))
            }
        }
    }

    /// `moved` with the hole drilled in it, `past` its open ends.
    ///
    /// `at` is where it stood in the body as given.
    fn drilled(
        &self,
        moved: Done<Offset>,
        past: f64,
        at: &Stood,
        cx: &mut Cx<'_>,
    ) -> Result<Done<Offset>, OffsetError> {
        let (tool, roles) = self
            .tool(past, cx)
            .map_err(|e| unanswered(e.kind()).unwrap_or_else(|| refused(self, HoleWhy::Tool)))?
            .ok_or_else(|| refused(self, HoleWhy::Tool))?;
        let parted = apart(&moved.body, &moved.changes, at, &tool, *cx.doc)
            .map_err(|why| refused(self, why))?;
        let on = parted.as_ref().map_or(&moved.body, |a| &a.own);
        let mut cut = solid_boolean(on, &tool, BooleanOp::Subtract, cx)
            .map_err(|e| unanswered(e.kind()).unwrap_or_else(|| refused(self, HoleWhy::Drill)))?;
        // a hollow or a loose piece the tool holds whole leaves no wall to be seen by: its faces
        // are gone and nothing came of them
        let swallowed = on
            .lumps()
            .filter_map(|l| on.region(l))
            .flat_map(scx_brep::Region::shells)
            .any(|s| {
                s.faces()
                    .all(|(f, _)| cut.changes.faces.kept(f.id()).is_empty())
            });
        // what the tool left: its walls in one piece, and no open end
        let left: BTreeMap<FaceId, FaceId> = cut
            .body
            .faces()
            .filter_map(|f| {
                let of = cut.changes.faces.origins(f.id())?;
                of.iter().find_map(|o| match *o {
                    Origin::Operand(op, Entity::Face(t)) if op.raw() == 1 => Some((f.id(), t)),
                    _ => None,
                })
            })
            .collect();
        let open = |t: &FaceId| roles.get(t).is_none_or(Vec::is_empty);
        if left.values().any(|t| open(t) && !self.flat(&tool, *t)) {
            return Err(refused(self, HoleWhy::Short));
        }
        let Some((&start, _)) = left.first_key_value() else {
            return Err(refused(self, HoleWhy::Gone));
        };
        if swallowed {
            return Err(refused(self, HoleWhy::Swallows));
        }
        // it opens where it opened, or on a face beside that: a face from anywhere else that is on
        // its rim was drilled by the run past its end
        let now = |fs: &BTreeSet<FaceId>| onward(&cut.changes, &onward(&moved.changes, fs));
        let (near, far) = (now(&at.near), now(&at.far));
        let strange = left
            .keys()
            .filter_map(|&f| cut.body.face(f))
            .flat_map(beside)
            .any(|(_, g)| !left.contains_key(&g) && far.contains(&g) && !near.contains(&g));
        if strange {
            return Err(refused(self, HoleWhy::SecondWall));
        }
        let mut seen = BTreeSet::from([start]);
        let mut todo = vec![start];
        while let Some(f) = todo.pop() {
            for (_, g) in cut.body.face(f).map_or_default(beside) {
                if left.contains_key(&g) && seen.insert(g) {
                    todo.push(g);
                }
            }
        }
        if seen.len() != left.len() {
            return Err(refused(self, HoleWhy::SecondWall));
        }
        named(&mut cut.changes, &roles);
        let mut cut = cut.kind();
        if let Some(others) = parted.and_then(|a| a.others) {
            cut = put_back(cut, &others, cx)?;
        }
        Ok(moved.then(cut))
    }

    /// Whether the tool's face `t`, which stands for no face of the hole, is a flat ring between
    /// two of its walls and not an open end.
    fn flat(&self, tool: &Brep, t: FaceId) -> bool {
        let Some((p, _)) = tool.face(t).and_then(|f| {
            let stop = Stop::new();
            flat_of(
                tool,
                f,
                Reads {
                    stop: &stop,
                    promotes: false,
                },
            )
        }) else {
            return false;
        };
        let Profile::Turned { joints, .. } = &self.profile else {
            return false;
        };
        let (h, tol) = (self.axis.height(p), tool.resolution().zone().mm());
        joints.iter().any(|j| (j - h).abs() <= tol)
    }
}

/// `changes` with the tool's faces named as the faces of the hole they stand for.
fn named(changes: &mut Changes, roles: &Roles) {
    renamed(changes, &|o| match o {
        Origin::Operand(op, Entity::Face(t)) if op.raw() == 1 => roles
            .get(&t)
            .into_iter()
            .flatten()
            .map(|&f| Origin::Face(f))
            .collect(),
        Origin::Operand(op, e) if op.raw() == 0 => Origin::of(e).into_iter().collect(),
        Origin::Operand(..) => Vec::new(),
        o => vec![o],
    });
}

/// Where a hole stood, in faces of the body as given.
struct Stood {
    /// The faces of the solid it is drilled in.
    solid: BTreeSet<FaceId>,
    /// The faces of every other solid.
    rest: BTreeSet<FaceId>,
    /// The faces it opens on and those beside them.
    near: BTreeSet<FaceId>,
    /// Every other face but its own.
    far: BTreeSet<FaceId>,
}

/// A hole and where it stood.
struct Placed {
    hole: Hole,
    at: Stood,
}

impl Placed {
    /// `hole` in `body`; `None` where its walls bound no one solid.
    fn of(body: &Brep, hole: Hole) -> Option<Self> {
        let solids: BTreeSet<RegionId> = hole
            .faces
            .iter()
            .filter_map(|&f| body.face(f))
            .flat_map(|f| [FaceSide::Front, FaceSide::Back].map(|s| f.shell(s).region()))
            .filter(|r| r.is_solid())
            .map(scx_brep::Region::id)
            .collect();
        let mut one = solids.into_iter();
        let (Some(own), None) = (one.next(), one.next()) else {
            return None;
        };
        let step = |fs: &BTreeSet<FaceId>| -> BTreeSet<FaceId> {
            fs.iter()
                .filter_map(|&f| body.face(f))
                .flat_map(beside)
                .map(|(_, g)| g)
                .filter(|g| !hole.faces.contains(g))
                .collect()
        };
        let mut near = step(&hole.faces);
        near.extend(step(&near));
        let solid = faces_on(body, own);
        // a face both solids lie on is in both sets, and so tells neither
        let rest = body
            .lumps()
            .filter(|&l| l != own)
            .flat_map(|l| faces_on(body, l))
            .collect();
        let far = body
            .faces()
            .map(Face::id)
            .filter(|f| !near.contains(f) && !hole.faces.contains(f))
            .collect();
        let at = Stood {
            solid,
            rest,
            near,
            far,
        };
        Some(Self { hole, at })
    }
}

/// A body with the holes through the rounds that follow a move filled, and the holes.
pub(crate) struct Filled {
    /// The body without the holes.
    pub(crate) cut: Done<Offset>,
    /// The asked faces on it.
    pub(crate) asks: Vec<(FaceId, Length)>,
    holes: Vec<Placed>,
    past: f64,
}

/// `body` with the holes filled that open on a round which follows the move of `asks` (module
/// docs), or `None` where there is none.
///
/// # Errors
///
/// [`HoleWhy::Fill`] where a hole does not fill; a stop and a spent budget.
pub(crate) fn filled(
    body: &Brep,
    own: &OwnSurfaces,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Filled>, OffsetError> {
    if !matches!(offsetting, Offsetting::Faces) {
        return Ok(None);
    }
    let rounds = rounds(body, asks, cx)?;
    let found = holes(body, asks, &rounds.opened, cx)?;
    cx.stop.check().map_err(|_| OffsetError::Stopped)?;
    // a hole whose walls bound no one solid is none this reads
    let Some(holes) = found
        .into_iter()
        .map(|h| Placed::of(body, h))
        .collect::<Option<Vec<Placed>>>()
        .filter(|h| !h.is_empty())
    else {
        return Ok(None);
    };
    let faces: Vec<FaceId> = holes
        .iter()
        .flat_map(|h| h.hole.faces.iter().copied())
        .collect();
    let cut = match scx_local::delete_picks_alone(body, &faces, cx) {
        Ok(cut) => cut,
        Err(e) => {
            if let Some(e) = unanswered(e.kind()) {
                return Err(e);
            }
            // Read for the refusal's name alone: the first hole that does not close by itself, or
            // all of them where each does and they do not together.
            // perf: one deletion for each of several holes, on a refusal only.
            if let [only] = holes.as_slice() {
                return Err(refused(&only.hole, HoleWhy::Fill));
            }
            for Placed { hole, .. } in &holes {
                let own: Vec<FaceId> = hole.faces.iter().copied().collect();
                if let Err(e) = scx_local::delete_picks_alone(body, &own, cx) {
                    return Err(
                        unanswered(e.kind()).unwrap_or_else(|| refused(hole, HoleWhy::Fill))
                    );
                }
            }
            return Err(refused_all(&holes, HoleWhy::Fill));
        }
    };
    let mut on: Vec<(FaceId, Length)> = Vec::new();
    for &(f, d) in asks {
        for g in cut.changes.faces.kept(f) {
            if on.iter().all(|a| a.0 != g) {
                on.push((g, d));
            }
        }
    }
    let stood: BTreeSet<FaceId> = rounds
        .beside
        .iter()
        .flat_map(|&r| cut.changes.faces.kept(r))
        .collect();
    if !crate::blends::follow_asks(&cut.body, own, &on, offsetting, &stood, cx)? {
        return Ok(None);
    }
    let far = travel(&cut.body, &on, &stood, reads(cx));
    let past = far + holes.iter().map(|h| h.hole.half).fold(0.0, f64::max);
    Ok(Some(Filled {
        cut: cut.kind(),
        asks: on,
        holes,
        past,
    }))
}

impl Filled {
    /// The body without the holes `moved`, with each drilled again.
    ///
    /// # Errors
    ///
    /// [`HoleWhy`]'s, naming the hole; a stop.
    pub(crate) fn drilled(
        self,
        moved: Done<Offset>,
        cx: &mut Cx<'_>,
    ) -> Result<Done<Offset>, OffsetError> {
        let mut done = self.cut.then(moved);
        for Placed { hole, at } in &self.holes {
            done = hole.drilled(done, self.past, at, cx)?;
        }
        Ok(done)
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use super::*;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_brep::{Draft, EdgeGeom, ShellRecord, VertexRecord};
    use scx_curve::{Curve, Line};
    use scx_num::cert::{Basis, Recorded};
    use scx_num::extent1d::Extent1d;

    /// A lean of 8e-7 is under any angle worth reading, and 4e-5 off after 50 mm.
    #[test]
    fn a_leaning_wall_is_held_to_its_distance_over_its_run() {
        let up = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let axis = Axis {
            origin: up.origin(),
            along: up.z().as_vec(),
            unit: up.z(),
            x: up.x().as_vec(),
        };
        let lean = Frame::new(Point3::ORIGIN, Vec3::new(8e-7, 0.0, 1.0), Vec3::X).unwrap();
        let wall =
            Surface::Cylinder(Cylinder::new(lean, Length::from_mm(1.0), Sense::Forward).unwrap());
        assert!(ring(&axis, &wall, [0.0, 50.0], 1e-5).is_none());
        assert!(ring(&axis, &wall, [0.0, 1.0], 1e-5).is_some());
    }

    /// Two blocks part where the tool meets both. With a vertex, a wire or a sheet in space beside
    /// them, which is part of neither, they do not.
    #[test]
    fn a_body_parts_only_where_nothing_is_left_out() {
        let doc = Document::default();
        let settings = Settings::new();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut block = |x: f64, size: f64| {
            let at = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            let size = [Length::from_mm(size); 3];
            scx_make::block(&at, size, &mut cx).unwrap().body
        };
        let (a, b, tool, far, wide, beside) = (
            block(0.0, 1.0),
            block(2.0, 1.0),
            block(0.0, 3.0),
            block(50.0, 1.0),
            block(2.0, 9.0),
            block(3.000_03, 1.0),
        );
        let in_space = |at: f64, ends: &[f64]| {
            let mut d = Draft::new();
            let point = |x: f64| Point3::new(at + x, 0.5, 0.5);
            let vs: Vec<_> = ends
                .iter()
                .map(|&x| d.add_vertex(VertexRecord::new(point(x))).unwrap())
                .collect();
            let mut shell = ShellRecord::new(RegionId::OUTSIDE);
            if let [v, w] = vs[..] {
                let shape = EdgeShape::Curve {
                    curve: Curve::Line(Line::new(point(ends[0]), Vec3::X).unwrap()),
                    interval: Extent1d::new(0.0, ends[1] - ends[0]).unwrap(),
                };
                let e = d.add_edge(EdgeGeom::new(shape, [v, w])).unwrap();
                shell.wires.push(e);
            } else {
                shell.lone_vertices.extend(vs);
            }
            d.add_shell(shell).unwrap();
            d.finish(&doc).unwrap().0
        };
        // the side of a block at its least x, the third of its faces
        let sheet = |b: &Brep| {
            let faces = b.faces().map(Face::id).enumerate();
            let rest: Vec<FaceId> = faces.filter(|f| f.0 != 2).map(|f| f.1).collect();
            b.without_faces(&rest, &doc).unwrap()
        };
        // `b` with its first vertex moved along x and that vertex's edges beside it, with a record
        // on the vertex
        let pull = |b: &Brep, vertex: f64, edges: f64, record: Option<f64>| {
            let v = b.vertices().next().unwrap().id();
            let mut d = b.edit();
            for e in b.edges() {
                let EdgeShape::Curve {
                    curve: Curve::Line(l),
                    interval,
                } = e.shape()
                else {
                    panic!("a block's edges are lines");
                };
                if [e.start().id(), e.end().id()].contains(&v) {
                    let from = l.origin() + Vec3::new(edges, 0.0, 0.0);
                    d.edge_mut(e.id()).unwrap().shape = EdgeShape::Curve {
                        curve: Curve::Line(Line::new(from, l.direction()).unwrap()),
                        interval: *interval,
                    };
                }
            }
            let at = d.vertex_mut(v).unwrap();
            at.point += Vec3::new(vertex, 0.0, 0.0);
            at.accuracy = record.map(|r| {
                Arc::new(Recorded {
                    acc: Accuracy::new(Length::from_mm(r)).unwrap(),
                    basis: Basis::Measured,
                })
            });
            d.finish(&doc).unwrap().0
        };
        let split = |others: &[&Brep]| {
            let bodies = [&[&a], others].concat();
            let (body, _) = scx_brep::compound(&bodies, &doc).unwrap();
            let solid: BTreeSet<FaceId> = a.faces().map(Face::id).collect();
            let rest = body
                .lumps()
                .flat_map(|l| faces_on(&body, l))
                .filter(|f| !solid.contains(f))
                .collect();
            let at = Stood {
                solid,
                rest,
                near: BTreeSet::new(),
                far: BTreeSet::new(),
            };
            apart(&body, &Changes::default(), &at, &tool, doc)
                .map(|p| p.map(|p| (p.own.faces().len(), p.others.map(|o| o.faces().len()))))
        };
        assert_eq!(split(&[&b]), Ok(Some((6, Some(6)))));
        let there = [
            in_space(50.0, &[0.0]),
            in_space(50.0, &[0.0, 2.0]),
            sheet(&far),
        ];
        for loose in &there {
            assert_eq!(split(&[&b, loose]), Err(HoleWhy::OtherSolid));
            // no solid is taken out: what is clear of the tool stays with the rest
            assert_eq!(split(&[loose]), Ok(None));
            assert_eq!(split(&[&far, loose]), Ok(None));
        }
        // in the tool's way, whole or in part
        let here = [
            in_space(1.5, &[0.0]),
            in_space(1.5, &[0.0, 0.2]),
            in_space(1.5, &[0.0, 9.0]),
            sheet(&b),
            sheet(&wide),
        ];
        for loose in &here {
            assert_eq!(split(&[loose]), Err(HoleWhy::OtherSolid));
            assert_eq!(split(&[&far, loose]), Err(HoleWhy::OtherSolid));
        }
        // clear of the tool but for one vertex: a wire's under its record, and a sheet's with its
        // edges and itself each off by less than the resolution
        let (wire, side) = (in_space(3.01, &[0.0, 1.0]), sheet(&beside));
        for (loose, pulled) in [
            (&wire, pull(&wire, -0.02, 0.0, Some(0.021))),
            (&side, pull(&side, -1.9e-5, -9e-6, None)),
        ] {
            assert_eq!(split(&[loose]), Ok(None));
            assert_eq!(split(&[&pulled]), Err(HoleWhy::OtherSolid));
            assert_eq!(split(&[&far, &pulled]), Err(HoleWhy::OtherSolid));
        }
        // a solid that reaches the tool with one vertex alone is set aside like any other
        assert_eq!(split(&[&beside]), Ok(None));
        let pulled = pull(&beside, -1.9e-5, -9e-6, None);
        assert_eq!(split(&[&pulled]), Ok(Some((6, Some(6)))));
    }
}
