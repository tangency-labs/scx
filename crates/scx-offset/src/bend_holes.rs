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
//! none does, the body is moved as it is. No refusal is retried. A hole that breaks out through the
//! round leaves it in two strips, each tangent to one flat, or takes the whole line it ran into a flat
//! along: it is filled as well, and the round is one again while it moves (row `PF10906`; the pin
//! fills the first since #41724 and refuses what does not follow then). One that cuts the round clean
//! across leaves two pieces that each run into both flats: each is a round by itself and follows the
//! move as one, so that hole is not filled (row `PF13677`). A notch, open to the side too and
//! standing on a flat that is not its own, parts a round as well; it is left to the other routes.
//!
//! **What a hole is.** Its walls either turn about one axis (cylinders and cones, with the flat
//! rings of a counterbore between them: a plain hole, a countersink, a stepped hole), or are
//! planes and cylinders along one direction that close round it (a slot, a punched square). It
//! runs through, or ends inside the part on a flat floor square to it or in a cone's point. The
//! material is outside its walls. A NURBS wall is read as the surface it is proved to be
//! ([`scx_surface::recognize_kinds`]). (The pin takes one cylinder.)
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

use scx_bodyq::{BodyqError, ConvexAlong, convex_along};
use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Brep, Changes, Document, Edge, EdgeId, EdgeShape, Entity, EntityChanges, Face, FaceId,
    FaceSide, IdMap, Origin, Origins, RegionId, Tracked, UseGeom, Vertex,
};
use scx_curve::AxialRange;
use scx_local::{Offsetting, TANGENT_ANGLE};
use scx_make::{Made, MakeError, Span, Turn};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::expansion::{Expansion, difference3, dot3, vec3};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Place, Region, Segment};
use scx_surface::{Cylinder, RecognizeKinds, Surface, SurfaceError, recognize_kinds};

use crate::between::read;
use crate::error::{HoleWhy, OffsetDefect, OffsetError, OffsetUnsupported};
use crate::join::{Offset, counted};
use crate::margin::outward_sign;
use crate::read_nets::OwnSurfaces;
use crate::shell::solid_boolean;
use crate::standing::{beside, renamed, tangent_within};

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
/// promotes geometry, the plane, cylinder or cone it is proved to be within the body's resolution, a
/// net read as one of `kinds` alone. The parts its box is read from ([`Face::uv_box_by`]) and its
/// certificate are on `budget`.
///
/// # Errors
///
/// [`recognize_kinds`]'s, stopped or exhausted on the way to the box too.
fn surface_within(
    body: &Brep,
    f: FaceId,
    kinds: RecognizeKinds,
    rd: Reads<'_>,
    budget: &mut Budget,
) -> Result<Option<Surface>, SurfaceError> {
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    match face.surface() {
        s @ (Surface::Nurbs(_) | Surface::Procedural(_)) if rd.promotes => {
            let Some(zone) = Accuracy::new(body.resolution().zone()) else {
                return Ok(None);
            };
            // the box's first read may enclose thousands of parts of a thin face's curves
            let over = face.uv_box_by(|parts| {
                rd.stop.check().map_err(|_| SurfaceError::Stopped)?;
                // a box read before is asked for whole: it ends at the unit a first read ends at
                let parts = parts.min(budget.remaining().saturating_add(1));
                budget.charge(parts).map_err(SurfaceError::Exhausted)
            })?;
            let Some(over) = over else {
                return Ok(None);
            };
            // O(the face's patches): one certificate, a leaf query.
            Ok(recognize_kinds(s, &over, zone, kinds, budget, rd.stop)?.map(|r| r.surface))
        }
        s => Ok(Some(s.clone())),
    }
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

/// Runs `f`, a part of the look, on `budget`, and notes in the scratch what it took: never more than
/// there was, as a charge that did not fit was refused before what it stood for was read.
pub(crate) fn paid<T>(
    cx: &mut Cx<'_>,
    budget: &mut Budget,
    f: impl FnOnce(&mut Budget) -> Result<T, OffsetError>,
) -> Result<T, OffsetError> {
    let left = budget.remaining();
    let made = f(budget);
    cx.scratch.note_charged(left - budget.remaining());
    made
}

/// [`counted`], for a step of the look that is an operation of its own: not begun where nothing is left
/// for it. Within it a charge that does not fit is on the scratch like those that did, as everywhere a
/// step runs out: past the grant by that one charge.
fn begun<T, E, K>(
    budget: &mut Budget,
    cx: &mut Cx<'_>,
    op: impl FnOnce(&mut Cx<'_>) -> Result<T, E>,
    report: impl FnOnce(&T) -> Option<&Report<K>>,
) -> Result<Result<T, E>, OffsetError> {
    if budget.remaining() == 0 {
        return Err(OffsetError::Exhausted);
    }
    counted(budget, cx, op, report)
}

/// The surfaces and planes the look reads and the edges it asks for a tangency, each answer kept, however
/// many walls lead to a face. A net is read on the caller's budget, its boundary and its certificate, and
/// twice at most: a face asked for its plane first, which is none, is read again where its surface is asked
/// for.
pub(crate) struct Look<'a> {
    pub(crate) body: &'a Brep,
    rd: Reads<'a>,
    surfaces: BTreeMap<FaceId, Option<Surface>>,
    flats: BTreeMap<FaceId, Option<(Point3, Vec3)>>,
    tangent: BTreeMap<EdgeId, bool>,
}

impl<'a> Look<'a> {
    const fn new(body: &'a Brep, rd: Reads<'a>) -> Self {
        Self {
            body,
            rd,
            surfaces: BTreeMap::new(),
            flats: BTreeMap::new(),
            tangent: BTreeMap::new(),
        }
    }

    /// A look at `body` that reads nets where the operation `cx` promotes geometry.
    pub(crate) const fn of(body: &'a Brep, cx: &Cx<'a>) -> Self {
        Self::new(body, reads(cx))
    }

    /// A look that reads each net as the surface it is, whether or not the operation promotes geometry.
    pub(crate) const fn of_nets(body: &'a Brep, stop: &'a Stop) -> Self {
        let promotes = true;
        Self::new(body, Reads { stop, promotes })
    }

    /// What ends the look.
    pub(crate) const fn stop(&self) -> &'a Stop {
        self.rd.stop
    }

    /// The surface face `f` lies on ([`surface_within`]), a net read as any kind, on `budget`.
    ///
    /// # Errors
    ///
    /// Stopped or exhausted.
    pub(crate) fn surface(
        &mut self,
        f: FaceId,
        budget: &mut Budget,
    ) -> Result<Option<Surface>, OffsetError> {
        if let Some(known) = self.surfaces.get(&f) {
            return Ok(known.clone());
        }
        let made = self.read_as(f, RecognizeKinds::All, budget)?;
        self.surfaces.insert(f, made.clone());
        Ok(made)
    }

    /// The surface of face `f`, a net read as one of `kinds` alone.
    ///
    /// **Cost.** For a net a unit for each use and for each control point of its pcurve, whether the
    /// face's box is filled by then or not, the parts of curves the box is read from, and the certificate.
    fn read_as(
        &self,
        f: FaceId,
        kinds: RecognizeKinds,
        budget: &mut Budget,
    ) -> Result<Option<Surface>, OffsetError> {
        let net = |s: &Surface| matches!(s, Surface::Nurbs(_) | Surface::Procedural(_));
        if let Some(face) = self.body.face(f)
            && self.rd.promotes
            && net(face.surface())
        {
            // the stored numbers its box over uv is read from: the box itself pays for its parts alone
            for u in face.uses() {
                let points = usize::try_from(u.geom().stored_points()).unwrap_or(usize::MAX);
                read(budget, points.saturating_add(1), self.rd.stop)?;
            }
        }
        match surface_within(self.body, f, kinds, self.rd, budget) {
            Ok(made) => Ok(made),
            Err(SurfaceError::Stopped) => Err(OffsetError::Stopped),
            Err(SurfaceError::Exhausted(_)) => Err(OffsetError::Exhausted),
            Err(_) => Ok(None),
        }
    }

    /// A point of the plane of face `f` and its normal out of the material, where `f` is a plane or
    /// reads as one: the plane's own, whichever edge the face's loops start on.
    ///
    /// **Cost.** Nothing for a plane, and for a net that of [`Look::read_as`] and a unit an edge.
    ///
    /// # Errors
    ///
    /// Stopped or exhausted.
    fn flat(
        &mut self,
        f: FaceId,
        budget: &mut Budget,
    ) -> Result<Option<(Point3, Vec3)>, OffsetError> {
        if let Some(known) = self.flats.get(&f) {
            return Ok(*known);
        }
        // a net is asked for a plane alone, unless it has been read already
        let surface = if let Some(known) = self.surfaces.get(&f) {
            known.clone()
        } else {
            let plane = self.read_as(f, RecognizeKinds::Plane, budget)?;
            // a plane is the first of the kinds: it is the surface too
            if plane.is_some() {
                self.surfaces.insert(f, plane.clone());
            }
            plane
        };
        let plane = match surface {
            Some(Surface::Plane(p)) => Some((p.frame().origin(), p.frame().z().as_vec())),
            _ => None,
        };
        let made = match (plane, self.body.face(f)) {
            (Some((p, z)), Some(face)) if matches!(face.surface(), Surface::Plane(_)) => {
                Some((p, z * outward_sign(face)))
            }
            // the net's own normal says which side of the plane it is proved to be is out
            (Some((p, z)), Some(face)) => {
                for _ in face.uses() {
                    read(budget, 1, self.rd.stop)?;
                }
                outward(face, |_| true).map(|(_, n)| (p, z * 1.0_f64.copysign(z.dot(n))))
            }
            _ => None,
        };
        self.flats.insert(f, made);
        Ok(made)
    }

    /// Whether the faces across `edge` are tangent all along it ([`tangent_within`]), on `budget`.
    ///
    /// # Errors
    ///
    /// Stopped or exhausted.
    pub(crate) fn tangent(
        &mut self,
        edge: EdgeId,
        budget: &mut Budget,
    ) -> Result<bool, OffsetError> {
        if let Some(&known) = self.tangent.get(&edge) {
            return Ok(known);
        }
        let made = tangent_within(self.body, edge, budget, self.rd.stop)?;
        self.tangent.insert(edge, made);
        Ok(made)
    }

    /// A point of face `f`'s rim and the face's normal there ([`outward`]), where `f` is a plane or reads
    /// as one. A net is read as any kind, as the walls and the flats of a hole are told from one another, so
    /// that its surface is known after; one that was asked for its plane and has none is not read again.
    ///
    /// # Errors
    ///
    /// Stopped or exhausted.
    fn rim(
        &mut self,
        f: FaceId,
        budget: &mut Budget,
    ) -> Result<Option<(Point3, Vec3)>, OffsetError> {
        if matches!(self.flats.get(&f), Some(None)) {
            return Ok(None);
        }
        let plane = matches!(self.surface(f, budget)?, Some(Surface::Plane(_)));
        let face = self.body.face(f).filter(|_| plane);
        Ok(face.and_then(|face| outward(face, |_| true)))
    }
}

/// What a look for one thing found. `Err(None)` says that it is not there, `Err(Some(_))` that the look
/// was stopped or ran out, which says nothing of the body.
pub(crate) type Found<T> = Result<T, Option<OffsetError>>;

/// `v`, or the answer that what is looked for is not there.
pub(crate) fn some<T>(v: Option<T>) -> Found<T> {
    v.ok_or(None)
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
///
/// # Errors
///
/// Stopped or exhausted.
fn flat_within(
    look: &mut Look<'_>,
    f: FaceId,
    axis: &Axis,
    walls: &BTreeSet<FaceId>,
    budget: &mut Budget,
) -> Result<bool, OffsetError> {
    let (body, tol) = (look.body, look.body.resolution().zone().mm());
    Ok(look
        .rim(f, budget)?
        .is_some_and(|(_, n)| axis.square(n, size(body, f), tol))
        && body.face(f).is_some_and(|face| {
            face.uses()
                .all(|u| across(u.edge(), f).is_some_and(|g| g == f || walls.contains(&g)))
        }))
}

/// The wall `f` as a ring about `axis` over the heights it reaches ([`ring`]), `None` where it is none.
///
/// # Errors
///
/// Stopped or exhausted.
fn ring_of(
    look: &mut Look<'_>,
    f: FaceId,
    axis: &Axis,
    budget: &mut Budget,
) -> Result<Option<(f64, f64)>, OffsetError> {
    let (body, tol) = (look.body, look.body.resolution().zone().mm());
    Ok(match look.surface(f, budget)? {
        Some(s @ (Surface::Cylinder(_) | Surface::Cone(_))) => {
            rise(body, f, axis, tol).and_then(|over| ring(axis, &s, over, tol))
        }
        _ => None,
    })
}

/// The hole whose walls turn about the axis of the cylinder or cone `start`.
fn turned(look: &mut Look<'_>, start: FaceId, budget: &mut Budget) -> Found<Hole> {
    let body = look.body;
    let tol = body.resolution().zone().mm();
    let first = some(look.surface(start, budget)?)?;
    let frame = match &first {
        Surface::Cylinder(c) => *c.frame(),
        Surface::Cone(c) => *c.frame(),
        _ => return Err(None),
    };
    let axis = Axis {
        origin: frame.origin(),
        along: frame.z().as_vec(),
        unit: frame.z(),
        x: frame.x().as_vec(),
    };
    // the rings, reached from wall to wall and across the flats between them
    let mut walls: BTreeMap<FaceId, (f64, f64)> = BTreeMap::new();
    walls.insert(start, some(ring_of(look, start, &axis, budget)?)?);
    let mut near: BTreeSet<FaceId> = BTreeSet::new();
    let mut todo = vec![start];
    while let Some(f) = todo.pop() {
        for u in some(body.face(f))?.uses() {
            let g = some(across(u.edge(), f))?;
            if walls.contains_key(&g) || !near.insert(g) {
                continue;
            }
            if let Some(r) = ring_of(look, g, &axis, budget)? {
                walls.insert(g, r);
                near.remove(&g);
                todo.push(g);
            } else if look
                .rim(g, budget)?
                .is_some_and(|(_, n)| axis.square(n, size(body, g), tol))
            {
                // a flat ring: every face beside it turns about the axis too
                let round: Option<Vec<(FaceId, (f64, f64))>> = some(body.face(g))?
                    .uses()
                    .map(|u| {
                        let Some(h) = across(u.edge(), g).filter(|&h| h != g) else {
                            return Ok(None);
                        };
                        Ok(ring_of(look, h, &axis, budget)?.map(|r| (h, r)))
                    })
                    .collect::<Result<_, OffsetError>>()?;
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
    let mut flats: Vec<FaceId> = Vec::new();
    for g in near {
        if flat_within(look, g, &axis, &ids, budget)? {
            flats.push(g);
        }
    }
    // the pieces of one surface that touch are one ring
    let mut rings: Vec<(Ring, [f64; 2])> = Vec::new();
    let mut left = ids.clone();
    while let Some(f) = left.pop_first() {
        let (own, mut at) = (*some(walls.get(&f))?, some(rise(body, f, &axis, tol))?);
        let mut faces = vec![f];
        let mut next = 0;
        while let Some(&g) = faces.get(next) {
            next += 1;
            for u in some(body.face(g))?.uses() {
                let h = some(across(u.edge(), g))?;
                if !left.contains(&h) {
                    continue;
                }
                let over = some(rise(body, h, &axis, tol))?;
                if same_ring(own, *some(walls.get(&h))?, over, tol) {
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
        let wall = r.faces.first().and_then(|&f| body.face(f));
        let (p, n) = some(wall.and_then(|f| outward(f, |_| true)))?;
        if n.dot(p - axis.at(axis.height(p))) >= 0.0 {
            return Err(None);
        }
    }
    // where each ring joins the next: at the circle they meet in, or at the flat between them
    let mut joints: Vec<f64> = Vec::new();
    for pair in rings.windows(2) {
        let [(a, _), (b, _)] = pair else {
            return Err(None);
        };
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
            return Err(None);
        }
        joints.push(lo);
    }
    // the one below lies below the joint and the one above it above: no order taken from middles
    let stacked = rings.windows(2).zip(&joints).all(|(pair, j)| {
        matches!(pair, [(_, a), (_, b)] if a[1] <= j + 2.0 * tol && b[0] >= j - 2.0 * tol)
    });
    if !stacked {
        return Err(None);
    }
    if joints.windows(2).any(|w| !matches!(w, [a, b] if b > a)) {
        return Err(None);
    }
    // each end: a floor, which faces up at the low end and down at the high one, a cone's point,
    // or open
    let mut end = |(r, at): &(Ring, [f64; 2]), high: bool, joint: Option<f64>| -> Found<End> {
        for &g in &flats {
            let face = some(body.face(g))?;
            let (p, n) = some(look.rim(g, budget)?)?;
            let level = axis.height(p);
            let on_ring = beside(face).iter().all(|(_, w)| r.faces.contains(w));
            if on_ring
                && (n.dot(axis.along) < 0.0) == high
                && joint.is_none_or(|j| (level - j).abs() > tol)
            {
                return Ok(End::Floor(level, g));
            }
        }
        let narrows = if high { r.slope < 0.0 } else { r.slope > 0.0 };
        let pointed = r.faces.iter().filter_map(|&f| body.face(f)).any(|f| {
            f.uses()
                .any(|u| matches!(u.edge().shape(), EdgeShape::Collapsed))
        });
        Ok(if narrows && pointed {
            End::Point(-r.at / r.slope)
        } else {
            End::Open(if high { at[1] } else { at[0] })
        })
    };
    let (low, high) = (some(rings.first())?, some(rings.last())?);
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
    Ok(Hole {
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
fn straight(look: &mut Look<'_>, start: FaceId, along: Vec3, budget: &mut Budget) -> Found<Hole> {
    let body = look.body;
    let tol = body.resolution().zone().mm();
    let side = if along.x.abs() < 0.9 {
        Vec3::X
    } else {
        Vec3::Y
    };
    let first_wall = some(body.face(start))?;
    let origin = some(outward(first_wall, |_| true))?.0;
    let frame = some(Frame::new(origin, along, side))?;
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
        let own = look.surface(at, budget)?;
        let own = some(own.filter(|s| runs_along(s, &axis, size(body, at), tol)))?;
        let mut faces = vec![at];
        let mut corners: Vec<(Point2, FaceId)> = Vec::new();
        let mut next = 0;
        while let Some(&f) = faces.get(next) {
            next += 1;
            for u in some(body.face(f))?.uses() {
                let g = some(across(u.edge(), f))?;
                if faces.contains(&g) {
                    continue;
                }
                if look
                    .surface(g, budget)?
                    .is_some_and(|s| alike(body, (g, &s), (at, &own), tol))
                {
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
            return Err(None);
        };
        let (from, to) = match entry {
            Some(p) if (other.0 - p).length() <= tol => (other, one),
            Some(p) if (one.0 - p).length() > tol => return Err(None),
            _ => (one, other),
        };
        let on = some(body.face(at))?;
        // a point of the wall between its corners
        let mid = on
            .uses()
            .filter(|u| !ruling(u.edge()))
            .filter_map(|u| u.edge().middle())
            .map(flat)
            .find(|m| (*m - from.0).length() > tol && (*m - to.0).length() > tol);
        let mid = some(mid)?;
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
            return Err(None);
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
    .map_err(|_| None)?;
    // the material is outside: a step from the first wall out of it goes into the section
    let (p, n) = some(outward(first_wall, |e| !ruling(e)))?;
    let into = Point2::new(n.dot(frame.x().as_vec()), n.dot(frame.y().as_vec()));
    let boxed = some(Extent2d::hull(sides.iter().map(|(s, _)| s.start())))?;
    let mut bulge = 0.0_f64;
    for f in sides.iter().filter_map(|(_, f)| f.first()) {
        if let Some(Surface::Cylinder(c)) = look.surface(*f, budget)? {
            bulge = bulge.max(c.radius().mm());
        }
    }
    let half = 0.5 * boxed.size().length().max(tol) + bulge;
    let q = flat(p);
    let step = Point2::new(q.x + 8.0 * tol * into.x, q.y + 8.0 * tol * into.y);
    if !matches!(region.classify(step), Ok(Place::Inside)) {
        return Err(None);
    }
    let mut heights: Vec<f64> = Vec::new();
    for &f in &walls {
        heights.extend(some(rise(body, f, &axis, tol))?);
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
        if flat_within(look, g, &axis, &walls, budget)? {
            // a floor faces into the hole: up at the low end, down at the high one
            let (p, n) = some(look.rim(g, budget)?)?;
            let [bottom, top] = &mut ends;
            *(if n.dot(axis.along) > 0.0 { bottom } else { top }) = End::Floor(axis.height(p), g);
            faces.insert(g);
        }
    }
    Ok(Hole {
        axis,
        profile: Profile::Straight { frame, sides },
        ends,
        faces,
        half,
    })
}

/// The hole that has `start` as a wall, open at one end at least, or `None`.
///
/// # Errors
///
/// Stopped or exhausted.
fn hole_from(
    look: &mut Look<'_>,
    start: FaceId,
    budget: &mut Budget,
) -> Result<Option<Hole>, OffsetError> {
    let mut made = turned(look, start, budget);
    if matches!(made, Err(None)) {
        made = closed_round(look, start, budget);
    }
    match made {
        Ok(hole) => Ok(Some(hole).filter(|h| h.ends.iter().any(|e| matches!(e, End::Open(_))))),
        Err(None) => Ok(None),
        Err(Some(e)) => Err(e),
    }
}

/// The hole whose walls close round a direction that the wall `start` runs along ([`straight`]), the
/// first there is.
fn closed_round(look: &mut Look<'_>, start: FaceId, budget: &mut Budget) -> Found<Hole> {
    let body = look.body;
    let along: Vec<Vec3> = match some(look.surface(start, budget)?)? {
        Surface::Cylinder(c) => vec![c.frame().z().as_vec()],
        Surface::Plane(_) => {
            // along a straight edge of it
            let mut dirs: Vec<Vec3> = Vec::new();
            for (e, _) in beside(some(body.face(start))?) {
                let e = some(body.edge(e))?;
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
        _ => return Err(None),
    };
    for a in along {
        match straight(look, start, a, budget) {
            Err(None) => {}
            made => return made,
        }
    }
    Err(None)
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

/// The faces past the hollow walls beside `face`, which turn: what a hole that breaks out through it
/// parts from it. Each with that wall's edge on `face`; none of the faces that `face` has an edge with.
///
/// **Cost.** A unit an edge of `face` and of each such wall, and the nets among the walls.
///
/// # Errors
///
/// Stopped or exhausted.
fn past_walls(
    look: &mut Look<'_>,
    face: Face<'_>,
    budget: &mut Budget,
) -> Result<BTreeMap<FaceId, EdgeId>, OffsetError> {
    let (body, stop) = (look.body, look.rd.stop);
    let across = |of: Face<'_>, budget: &mut Budget| {
        let mut out = BTreeMap::new();
        for u in of.uses() {
            read(budget, 1, stop)?;
            crate::blends::each_side(u.edge(), budget, stop, |g| {
                out.entry(g).or_insert_with(|| u.edge().id());
            })?;
        }
        out.remove(&of.id());
        Ok::<_, OffsetError>(out)
    };
    let near = across(face, budget)?;
    let mut past = BTreeMap::new();
    for (&g, &e) in &near {
        let Some(wall) = body.face(g) else { continue };
        let sense = match look.surface(g, budget)? {
            Some(Surface::Cylinder(c)) => c.sense(),
            Some(Surface::Cone(c)) => c.sense(),
            _ => continue,
        };
        if sense.sign() * outward_sign(wall) < 0.0 {
            for h in across(wall, budget)?.into_keys() {
                past.entry(h).or_insert(e);
            }
        }
    }
    past.retain(|h, _| *h != face.id() && !near.contains_key(h));
    Ok(past)
}

/// The other pieces of the round `face`, on its own cylinder `own`, among the faces `past` its walls:
/// a hole that breaks out through the round leaves a strip of it on each side, and no face with an
/// opening (the pin's #41724, row `PF10906`).
///
/// **Cost.** A unit a face of `past`, and the nets among them.
///
/// # Errors
///
/// Stopped or exhausted.
fn other_strips(
    look: &mut Look<'_>,
    face: Face<'_>,
    own: &Cylinder,
    past: &BTreeMap<FaceId, EdgeId>,
    budget: &mut Budget,
) -> Result<Vec<FaceId>, OffsetError> {
    let tol = look.body.resolution().zone().mm();
    let own = Surface::Cylinder(*own);
    let mut strips = Vec::new();
    for &h in past.keys() {
        read(budget, 1, look.rd.stop)?;
        if look
            .surface(h, budget)?
            .is_some_and(|s| alike(look.body, (face.id(), &own), (h, &s), tol))
        {
            strips.push(h);
        }
    }
    Ok(strips)
}

/// Whether the round `face` on the cylinder `own` would run into the flat through `p` with the outward
/// normal `n`, as it does where nothing has taken the line they meet in: over all of the face's reach
/// the cylinder's side is within the resolution of the plane ([`touches_over`]).
fn touches(body: &Brep, face: Face<'_>, own: &Cylinder, (p, n): (Point3, Vec3)) -> bool {
    face.bounding_box().is_some_and(|b| {
        touches_over(
            own,
            own.sense().sign() * outward_sign(face),
            b,
            (p, n),
            body.resolution().zone().mm(),
        )
    })
}

/// [`touches`] of the cylinder `own`, whose material lies inside it where `way` is 1, over the box `over`:
/// the gap beside its middle and the lean over the farthest that a point of the box lies from there along
/// the axis are together at most `tol`, proved. The gap is `(p - o) . n - ((m - o) . z) (z . n) - way r` for the axis through `o` along
/// `z` and the middle `m`, exact in the stored numbers: `o` may be anywhere along the axis and `p`
/// anywhere on the plane, and what a rounding there would take off the gap is in it.
fn touches_over(
    own: &Cylinder,
    way: f64,
    over: Extent3d,
    (p, n): (Point3, Vec3),
    tol: f64,
) -> bool {
    let (low, high) = (over.min(), over.max());
    let mid = low + (high - low) * 0.5;
    let (o, along) = (own.frame().origin(), own.frame().z().as_vec());
    let (z, n) = (vec3(along), vec3(n));
    let lean = dot3(&z, &n);
    let gap = dot3(&difference3(p, o), &n)
        .sub(&dot3(&difference3(mid, o), &z).mul(&lean))
        .sub(&Expansion::of(way * own.radius().mm()));
    // the middle is rounded, so on each axis either end may be the farther one from it
    let reach = [
        (along.x, low.x, mid.x, high.x),
        (along.y, low.y, mid.y, high.y),
        (along.z, low.z, mid.z, high.z),
    ]
    .into_iter()
    .fold(Ivl::from(0.0), |sum, (z, low, mid, high)| {
        let far = |end: f64| Ivl::difference(end, mid).mag();
        sum + Ivl::from(z.abs()) * Ivl::from(far(low).max(far(high)))
    });
    let run = Ivl::from(lean.enclosure().mag()) * Ivl::from(reach.hi);
    (Ivl::from(gap.enclosure().mag()) + run).hi <= tol
}

/// Whether the round `face` on the cylinder `own` still runs into two flats, each along a line of its
/// own: nothing has parted it from either. One that a hole cuts clean across is two such pieces. Each
/// is a round by itself, comes off and goes back on its own stretch of the edge, and leaves the
/// hole where it is (row `PF13677`).
///
/// **Cost.** A unit an edge of `face`, and the nets among the faces beside it.
///
/// # Errors
///
/// Stopped or exhausted.
fn whole_across(
    look: &mut Look<'_>,
    face: Face<'_>,
    own: &Cylinder,
    budget: &mut Budget,
) -> Result<bool, OffsetError> {
    let body = look.body;
    let mut first: Option<Vec3> = None;
    for u in face.uses() {
        read(budget, 1, look.rd.stop)?;
        let Some(g) = across(u.edge(), face.id()).filter(|&g| g != face.id()) else {
            continue;
        };
        let Some((p, n)) = look.flat(g, budget)? else {
            continue;
        };
        if !touches(body, face, own, (p, n)) {
            continue;
        }
        match first {
            None => first = Some(n),
            // another piece of the same flat is no second one; the flat across a half round is
            Some(m) if m.cross(n).length() > PARALLEL || m.dot(n) < 0.0 => return Ok(true),
            Some(_) => {}
        }
    }
    Ok(false)
}

/// The faces across one face from `face` that something opens on and that turn about the axis of
/// the round `face`, where it is nearer than the corner `face`'s two flats run on to: the other
/// side of a sheet's bend. The flats meet there while the round is off, past the far side, so
/// both rounds come off and go back together. A far side that the corner stays within is left.
///
/// # Errors
///
/// Stopped or exhausted.
fn other_side(
    look: &mut Look<'_>,
    face: Face<'_>,
    own: &Cylinder,
    budget: &mut Budget,
) -> Result<Vec<FaceId>, OffsetError> {
    let body = look.body;
    let across: BTreeSet<FaceId> = beside(face)
        .into_iter()
        .filter_map(|(_, g)| body.face(g))
        .flat_map(beside)
        .map(|(_, h)| h)
        .filter(|&h| h != face.id() && body.face(h).is_some_and(opened))
        .collect();
    if across.is_empty() {
        return Ok(Vec::new());
    }
    let axis = Axis {
        origin: own.frame().origin(),
        along: own.frame().z().as_vec(),
        unit: own.frame().z(),
        x: own.frame().x().as_vec(),
    };
    let tol = body.resolution().zone().mm();
    let r = own.radius().mm();
    let mut flats: Vec<Vec3> = Vec::new();
    for (_, g) in beside(face) {
        let Some((p, n)) = look.rim(g, budget)? else {
            continue;
        };
        if n.dot(axis.along).abs() * size(body, g) <= tol
            && ((p - axis.origin).dot(n).abs() - r).abs() <= tol
        {
            flats.push(n);
        }
    }
    let corner = flats
        .iter()
        .flat_map(|n| flats.iter().map(|m| 1.0 + n.dot(*m)))
        .filter(|c| *c > PARALLEL)
        .map(|c| r * (2.0 / c).sqrt())
        .fold(r, f64::max);
    let mut out = Vec::new();
    for h in across {
        if let Some(s @ Surface::Cylinder(_)) = look.surface(h, budget)?
            && let Some(over) = rise(body, h, &axis, tol)
            && let Some((far, _)) = ring(&axis, &s, over, tol)
            && far > r
            && far < corner
        {
            out.push(h);
        }
    }
    Ok(out)
}

/// The rounds beside the asked planes that holes may open on.
#[derive(Default)]
struct Rounds {
    /// Cylinders along an asked plane and tangent to it, not asked themselves, where something opens
    /// on them, parts them in strips ([`other_strips`]) or from a flat ([`touches`]), or opens on the
    /// other side of their bend.
    beside: BTreeSet<FaceId>,
    /// Those something opens on, of `beside` and of the other sides ([`other_side`]).
    opened: BTreeSet<FaceId>,
    /// Those of `opened` that are there for a line or a middle a hole took, and no loop or edge of theirs
    /// says more: an open notch parts a round as well ([`stands`]).
    parted: BTreeSet<FaceId>,
}

/// Whether the round `face` and each of the other pieces of it, `strips`, is whole across
/// ([`whole_across`]).
///
/// # Errors
///
/// Stopped or exhausted.
fn all_whole(
    look: &mut Look<'_>,
    (face, strips): (Face<'_>, &[FaceId]),
    own: &Cylinder,
    budget: &mut Budget,
) -> Result<bool, OffsetError> {
    if !whole_across(look, face, own, budget)? {
        return Ok(false);
    }
    for &h in strips {
        read(budget, 1, look.rd.stop)?;
        let Some(piece) = look.body.face(h) else {
            return Ok(false);
        };
        if !whole_across(look, piece, own, budget)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The [`Rounds`] of `asks`, whose faces are `asked`.
///
/// **Cost.** On `budget`: a unit an edge of each asked flat, of the cylinders tangent to it and of the
/// hollow walls beside those, a unit a face past such a wall, before it is read and whatever it is, the
/// nets among all those faces and on the other side of a bend, each once, and the proofs of tangency. What
/// opens on a round or lies on the other side of a bend is otherwise a walk of its neighbours' edges
/// ([`opened`], [`other_side`]).
///
/// # Errors
///
/// Stopped or exhausted.
fn rounds(
    look: &mut Look<'_>,
    asks: &[(FaceId, Length)],
    asked: &BTreeSet<FaceId>,
    budget: &mut Budget,
) -> Result<Rounds, OffsetError> {
    let (body, rd) = (look.body, look.rd);
    let mut out = Rounds::default();
    for &(f, _) in asks {
        let Some(face) = body.face(f) else { continue };
        let Some((p, n)) = look.flat(f, budget)? else {
            continue;
        };
        // a round whose whole line on this flat a hole has taken
        for (g, e) in past_walls(look, face, budget)? {
            read(budget, 1, rd.stop)?;
            if asked.contains(&g) {
                continue;
            }
            let (Some(round), Some(Surface::Cylinder(own))) =
                (body.face(g), look.surface(g, budget)?)
            else {
                continue;
            };
            if touches(body, round, &own, (p, n)) && !look.tangent(e, budget)? {
                let beyond = past_walls(look, round, budget)?;
                let strips = other_strips(look, round, &own, &beyond, budget)?;
                if all_whole(look, (round, &strips), &own, budget)? {
                    continue;
                }
                out.beside.insert(g);
                for h in strips.into_iter().filter(|h| !asked.contains(h)).chain([g]) {
                    out.opened.insert(h);
                    out.parted.insert(h);
                }
            }
        }
        for (e, g) in beside(face) {
            if asked.contains(&g) || out.beside.contains(&g) {
                continue;
            }
            let Some(round) = body.face(g) else { continue };
            // A round along a straight line, its axis along the plane. A rim's round (a ring) comes
            // off with its holes in it (`scx_local`'s mouths) and is left to that; a wall that
            // stands on the plane, as each hole of a plate does, is told here too.
            let own = match look.surface(g, budget)? {
                Some(Surface::Cylinder(c))
                    if n.dot(c.frame().z().as_vec()).abs() * size(body, g)
                        <= body.resolution().zone().mm() =>
                {
                    c
                }
                _ => continue,
            };
            let mut found: BTreeSet<FaceId> =
                other_side(look, round, &own, budget)?.into_iter().collect();
            found.extend(opened(round).then_some(g));
            let past = past_walls(look, round, budget)?;
            let strips = other_strips(look, round, &own, &past, budget)?;
            let mut parted = !strips.is_empty();
            // or the whole line it runs into another flat along is gone
            for &h in past.keys() {
                if parted {
                    break;
                }
                read(budget, 1, rd.stop)?;
                parted = look.flat(h, budget)?.is_some_and(|(p, m)| {
                    m.cross(n).length() > PARALLEL && touches(body, round, &own, (p, m))
                });
            }
            parted = parted && !all_whole(look, (round, &strips), &own, budget)?;
            let mut cut = BTreeSet::new();
            if parted {
                cut.insert(g);
                cut.extend(strips);
                cut.retain(|h| !asked.contains(h) && !found.contains(h));
                found.extend(&cut);
            }
            found.retain(|h| !asked.contains(h));
            if !found.is_empty()
                && body.edge(e).is_some_and(|e| e.fins().count() == 2)
                && look.tangent(e, budget)?
            {
                out.beside.insert(g);
                out.opened.extend(found);
                out.parted.extend(cut);
            }
        }
    }
    Ok(out)
}

/// The holes that open on `rounds`, each once.
///
/// **Cost.** On `budget`: the nets among the faces beside the rounds, and among those a hole is followed
/// over from there, each once and none that `look` has read before. The rest is a walk of their edges.
///
/// # Errors
///
/// Stopped or exhausted.
fn holes(
    look: &mut Look<'_>,
    asked: &BTreeSet<FaceId>,
    rounds: &BTreeSet<FaceId>,
    budget: &mut Budget,
) -> Result<Vec<Hole>, OffsetError> {
    let (body, stop) = (look.body, look.rd.stop);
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
            if g == face.id() || rounds.contains(&g) || asked.contains(&g) || !read.insert(g) {
                continue;
            }
            stop.check().map_err(|_| OffsetError::Stopped)?;
            if let Some(hole) = hole_from(look, g, budget)?
                && hole.faces.is_disjoint(rounds)
                && hole.faces.is_disjoint(asked)
            {
                read.extend(hole.faces.iter().copied());
                out.push(hole);
            }
        }
    }
    Ok(out)
}

/// Whether a hole that breaks out through a round of `parted` stands on a flat that is no floor of its
/// own ([`End::Floor`]), or may: it is a notch, open to the side too, and there is no filling it by its
/// walls.
///
/// Told where the two meet, and by nothing of either farther off. A hole opens on a flat over an edge
/// that is convex, less than half a turn of material between the wall and the flat; a wall rises from
/// what it stands on over a concave one ([`convex_along`], a proof over all of the edge). Every edge has
/// to be convex, somewhere at least and nowhere concave by more than [`TANGENT_ANGLE`]. Where one is within
/// that angle all along, which a shallow concave joint is too, or changes its side, or is not proved, the
/// hole is taken to stand there, and that leaves the move to the other routes.
///
/// **Cost.** A unit an edge of its walls, the nets beside them and the proofs.
///
/// # Errors
///
/// Stopped or exhausted.
fn stands(
    look: &mut Look<'_>,
    hole: &Hole,
    parted: &BTreeSet<FaceId>,
    budget: &mut Budget,
) -> Result<bool, OffsetError> {
    let (body, stop) = (look.body, look.rd.stop);
    let mut mouths: BTreeSet<(FaceId, EdgeId)> = BTreeSet::new();
    let mut cuts = false;
    for u in hole
        .faces
        .iter()
        .filter_map(|&f| body.face(f))
        .flat_map(Face::uses)
    {
        read(budget, 1, stop)?;
        crate::blends::each_side(u.edge(), budget, stop, |g| {
            if !hole.faces.contains(&g) {
                cuts |= parted.contains(&g);
                mouths.insert((g, u.edge().id()));
            }
        })?;
    }
    if !cuts {
        return Ok(false);
    }
    for (g, e) in mouths {
        if look.flat(g, budget)?.is_none() {
            continue;
        }
        match convex_along(body, e, TANGENT_ANGLE, budget, stop) {
            Ok(ConvexAlong::Convex) => {}
            Err(BodyqError::Cancelled) => return Err(OffsetError::Stopped),
            Err(BodyqError::Exhausted { .. }) => return Err(OffsetError::Exhausted),
            Ok(_) | Err(_) => return Ok(true),
        }
    }
    Ok(false)
}

/// The farthest the move takes a point of a round between two planes, each asked by its
/// distance or standing: the travel of their edge.
///
/// **Cost.** On `budget`, the nets beside the rounds.
///
/// # Errors
///
/// Stopped or exhausted.
fn travel(
    look: &mut Look<'_>,
    asks: &[(FaceId, Length)],
    rounds: &BTreeSet<FaceId>,
    budget: &mut Budget,
) -> Result<f64, OffsetError> {
    let by = |f: FaceId| asks.iter().find(|a| a.0 == f).map_or(0.0, |a| a.1.mm());
    let mut far = asks.iter().map(|a| a.1.mm().abs()).fold(0.0, f64::max);
    for face in rounds.iter().filter_map(|&r| look.body.face(r)) {
        let mut flats: Vec<(FaceId, Vec3)> = Vec::new();
        for (_, g) in beside(face) {
            if let Some((_, n)) = look.rim(g, budget)? {
                flats.push((g, n));
            }
        }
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
    Ok(far)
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
        // a tool is made of planes, cylinders and cones: nothing of it is a net to be read
        let plane = |f: &Face<'_>| matches!(f.surface(), Surface::Plane(_));
        let Some((p, _)) = (tool.face(t).filter(plane)).and_then(|f| outward(f, |_| true)) else {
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
    /// The body without the holes, its report without the work, which [`filled`] put on the budget.
    pub(crate) cut: Done<Offset>,
    /// The asked faces on it.
    pub(crate) asks: Vec<(FaceId, Length)>,
    holes: Vec<Placed>,
    past: f64,
}

/// `cut`, `body` with the `walls` of its holes deleted, with the edges run on over the corners of their
/// mouths that the filling leaves between two edges on one curve. Kept, such a corner stands beside
/// the drilled hole's own once the side has moved, as near as it moved. Where the draft refuses, `cut`
/// stands, as sound.
///
/// **Cost.** On `budget`: a unit an edge of the walls and one a corner of theirs. A corner left on two
/// edges is looked up among all of the body's, once for a join of edges and again for one of curves: a
/// unit an edge of the body before each, whatever comes of it.
///
/// # Errors
///
/// Stopped or exhausted.
fn mouths_closed<K>(
    body: &Brep,
    walls: &[FaceId],
    cut: Done<K>,
    budget: &mut Budget,
    (doc, stop): (&Document, &Stop),
) -> Result<Done<K>, OffsetError> {
    let mut corners = BTreeSet::new();
    for u in walls
        .iter()
        .filter_map(|&f| body.face(f))
        .flat_map(Face::uses)
    {
        read(budget, 1, stop)?;
        corners.extend(u.edge().ends());
    }
    let mut bare = Vec::new();
    for v in corners {
        read(budget, 1, stop)?;
        // a third edge says enough
        if (cut.body.vertex(v)).is_some_and(|v| v.edges().take(3).count() == 2) {
            bare.push(v);
        }
    }
    if bare.is_empty() {
        return Ok(cut);
    }
    let all = cut.body.edges().len();
    let mut draft = cut.body.edit();
    let mut joined = false;
    for v in bare {
        read(budget, all, stop)?;
        let mut run_on = draft.join_edges_at(v, &BTreeSet::new(), doc).is_ok();
        if !run_on {
            read(budget, all, stop)?;
            run_on = draft.join_curves_at(v, doc).is_ok();
        }
        joined |= run_on;
    }
    if !joined {
        return Ok(cut);
    }
    Ok(match draft.finish(doc) {
        Ok((whole, changes)) => cut.then(Done::new(whole, changes, Report::empty(0))),
        Err(_) => cut,
    })
}

/// `body` with the holes filled that open on a round which follows the move of `asks` (module
/// docs), or `None` where there is none.
///
/// What `look`, the one at `body`, reads of it is known to it after, for the routes the move is left to. All
/// of it is on `budget`: the look, the filling, the corners and the round's own answer each have
/// what those before them left, and the work of the filling is counted here and not in
/// [`Filled::cut`]'s report.
///
/// # Errors
///
/// [`HoleWhy::Fill`] where a hole does not fill; a stop and a spent budget.
pub(crate) fn filled(
    look: &mut Look<'_>,
    own: &OwnSurfaces,
    asks: &[(FaceId, Length)],
    offsetting: Offsetting<'_>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Filled>, OffsetError> {
    if !matches!(offsetting, Offsetting::Faces) {
        return Ok(None);
    }
    let body = look.body;
    let asked: BTreeSet<FaceId> = asks.iter().map(|a| a.0).collect();
    let rounds = paid(cx, budget, |b| rounds(look, asks, &asked, b))?;
    let mut found = paid(cx, budget, |b| holes(look, &asked, &rounds.opened, b))?;
    cx.stop.check().map_err(|_| OffsetError::Stopped)?;
    if !rounds.parted.is_empty() {
        found = paid(cx, budget, |b| {
            let mut kept = Vec::with_capacity(found.len());
            for h in found {
                if !stands(look, &h, &rounds.parted, b)? {
                    kept.push(h);
                }
            }
            Ok(kept)
        })?;
    }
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
    let mut deleted = |of: &[FaceId], cx: &mut Cx<'_>| {
        let delete = |cx: &mut Cx<'_>| scx_local::delete_picks_alone(body, of, cx);
        begun(budget, cx, delete, |d| Some(&d.report))
    };
    let mut cut = match deleted(&faces, cx)? {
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
                if let Err(e) = deleted(&own, cx)? {
                    return Err(
                        unanswered(e.kind()).unwrap_or_else(|| refused(hole, HoleWhy::Fill))
                    );
                }
            }
            return Err(refused_all(&holes, HoleWhy::Fill));
        }
    };
    // its work is on the balance by now
    cut.report = Report {
        work: 0,
        ..cut.report
    };
    let doc = cx.doc;
    let stop = cx.stop;
    let cut = paid(cx, budget, |b| {
        mouths_closed(body, &faces, cut, b, (doc, stop))
    })?;
    let (mut on, mut there) = (Vec::new(), BTreeSet::new());
    for &(f, d) in asks {
        for g in cut.changes.faces.kept(f) {
            if there.insert(g) {
                on.push((g, d));
            }
        }
    }
    let stood: BTreeSet<FaceId> = rounds
        .beside
        .iter()
        .flat_map(|&r| cut.changes.faces.kept(r))
        .collect();
    let follow =
        |cx: &mut Cx<'_>| crate::blends::follow_asks(&cut.body, own, &on, offsetting, &stood, cx);
    if !begun(budget, cx, follow, |_| None::<&Report<()>>)?? {
        return Ok(None);
    }
    // another body: the faces beside its rounds have lost the mouths they were read with
    let mut look = Look::of(&cut.body, cx);
    let far = paid(cx, budget, |b| travel(&mut look, &on, &stood, b))?;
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
    use scx_brep::op::{NoTrace, PlainCx, Scratch, Settings};
    use scx_brep::{Draft, EdgeGeom, ShellRecord, VertexRecord};
    use scx_curve::{Curve, Line};
    use scx_make::Bound;
    use scx_num::cert::{Basis, Recorded};
    use scx_num::extent1d::Extent1d;
    use scx_surface::Plane;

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

    /// A round of 10 with its cylinder's origin 100 m along an axis that leans by 1e-7: it touches the
    /// plane it touches beside the part, and not the one it touches at its origin.
    #[test]
    fn a_round_touches_a_flat_where_the_part_is() {
        let far = 1e5;
        let at = |lean: f64, up: f64| {
            let z = Vec3::new(0.0, lean, 1.0);
            let o = Point3::ORIGIN + z * up;
            Cylinder::new(
                Frame::new(o, z, Vec3::X).unwrap(),
                Length::from_mm(10.0),
                Sense::Forward,
            )
            .unwrap()
        };
        let plane = |y: f64| (Point3::new(-7.0, y, 3.0), Vec3::Y);
        let touch = |own: &Cylinder, reach: f64, y: f64| {
            let (mid, half) = (Point3::new(8.0, 5.0, 0.0), Vec3::Z * (0.5 * reach));
            let over = Extent3d::from_corners(mid - half, mid + half).unwrap();
            touches_over(own, 1.0, over, plane(y), 1e-5)
        };
        for up in [0.0, far, -far] {
            let own = at(1e-7, up);
            assert!(touch(&own, 40.0, 10.0), "{up}");
            // where the axis is at its origin
            assert_eq!(touch(&own, 40.0, 10.0 + 1e-7 * up), up == 0.0, "{up}");
            assert!(!touch(&own, 40.0, -10.0), "{up}: the other side");
        }
        // 1e-6 off a millimetre is 1e-5 off within 10 to either side
        assert!(touch(&at(1e-6, far), 19.0, 10.0));
        assert!(!touch(&at(1e-6, far), 21.0, 10.0));
    }

    /// A round of 8 along (1, -1, 0) and a plane whose origin slides 2^40 along that way: the gap of 2^-15,
    /// three times the resolution, is there wherever the plane is said to begin, and so is none.
    #[test]
    fn a_gap_is_read_wherever_the_plane_begins() {
        let q = 0.5_f64.sqrt();
        let n = Vec3::new(0.5, 0.5, q);
        let touch = |off: f64, slide: f64| {
            let o = Point3::new(-16.0 + off, 0.0, 0.0);
            let at = Frame::new(o, Vec3::new(q, -q, 0.0), Vec3::Z).unwrap();
            let own = Cylinder::new(at, Length::from_mm(8.0), Sense::Forward).unwrap();
            let half = Vec3::new(8.0, 5.0, 3.0);
            let over = Extent3d::from_corners(o - half, o + half).unwrap();
            let p = Point3::new(slide, -slide, 0.0);
            touches_over(&own, 1.0, over, (p, n), 1e-5)
        };
        let far = fmath::powi(2.0, 40);
        for slide in [0.0, far, -far] {
            assert!(touch(0.0, slide), "{slide}");
            for gap in [fmath::powi(2.0, -14), -fmath::powi(2.0, -14)] {
                assert!(!touch(gap, slide), "{slide} {gap}");
            }
        }
    }

    /// A box 2^40 out, where its middle rounds off towards one side: the farthest point along the axis is
    /// then at a corner beside the two opposite ones, and the lean over it is past the resolution. A lean a
    /// hundredth less is not.
    #[test]
    fn a_lean_is_read_to_the_farthest_corner_from_a_rounded_middle() {
        let (far, u) = (fmath::powi(2.0, 40), fmath::powi(2.0, -12));
        for (lean, touches) in [(9.996_093_75e-6, false), (9.9e-6, true)] {
            for (a, turned) in [(lean, false), (-lean, false), (lean, true), (-lean, true)] {
                // the same with x and y changed over
                let at = |x: f64, y: f64, z: f64| {
                    let (x, y) = if turned { (y, x) } else { (x, y) };
                    Point3::new(x, y, z)
                };
                let low = at(far, far + u, 7.999_99);
                let high = at(far + 1.0 + u, far + 1.0 + 2.0 * u, 8.000_01);
                let over = Extent3d::from_corners(low, high).unwrap();
                let (x, y) = (far + 0.5, far + 0.5 + 2.0 * u);
                let n = at(a, -a, (1.0 - 2.0 * a * a).sqrt()).to_vec();
                let axis = Frame::new(at(x, y, 0.0), Vec3::new(1.0, -1.0, 0.0), Vec3::Z).unwrap();
                let own = Cylinder::new(axis, Length::from_mm(8.0), Sense::Forward).unwrap();
                let p = at(x, y, 8.0 / n.z);
                let got = touches_over(&own, 1.0, over, (p, n), 1e-5);
                assert_eq!(got, touches, "{a} {turned}");
            }
        }
    }

    /// The body of a block 30 x 20 x 10 with a half round notch of 4 through its front at x = 15, and two
    /// bores of 1 out of the notch's wall.
    fn notched(cx: &mut Cx<'_>) -> Brep {
        let mut round = |o: [f64; 3], z: Vec3, x: Vec3, r: f64, h: f64| {
            let at = Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap();
            let (r, h) = (Length::from_mm(r), Length::from_mm(h));
            scx_make::cylinder(&at, r, h, cx).unwrap().body
        };
        let tools = [
            round([15.0, 0.0, -1.0], Vec3::Z, Vec3::X, 4.0, 12.0),
            round([15.0, 0.0, 3.0], Vec3::Y, Vec3::X, 1.0, 10.0),
            round([15.0, 0.0, 7.0], Vec3::Y, Vec3::X, 1.0, 10.0),
        ];
        let size = [30.0, 20.0, 10.0].map(Length::from_mm);
        let plain = scx_make::block(&Frame::WORLD, size, cx).unwrap().body;
        tools.iter().fold(plain, |b, t| {
            scx_boolean::boolean(&b, t, BooleanOp::Subtract, cx)
                .unwrap()
                .body
        })
    }

    /// The front face at the least x of [`notched`].
    fn front(b: &Brep) -> FaceId {
        b.faces()
            .find(|f| {
                f.uses().all(|u| {
                    let p = u.edge().start().point();
                    p.y.abs() < 1e-9 && p.x < 12.0
                })
            })
            .unwrap()
            .id()
    }

    /// Past the notch lie the front's other piece and the two bores, none of them a round of the front's.
    /// Each is paid for before it is read, so any grant short of the last ends the look and nothing past
    /// the grant is noted; a stop ends it before anything is.
    #[test]
    fn a_look_that_finds_nothing_is_paid_for_to_the_last_miss() {
        let doc = Document::default();
        let settings = Settings::new();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let body = notched(&mut cx);
        let asks = [(front(&body), Length::from_mm(1.0))];
        let asked = BTreeSet::from([asks[0].0]);
        let run = |grant: u64, stop: &Stop| {
            let mut own = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut own, stop, &NoTrace);
            let mut look = Look::new(&body, reads(&cx));
            let mut budget = Budget::new(grant);
            let made = paid(&mut cx, &mut budget, |b| {
                rounds(&mut look, &asks, &asked, b)
            });
            (made.map(|r| r.opened.len()), own.charged())
        };
        let (free, whole) = run(u64::MAX, &stop);
        assert_eq!(free, Ok(0));
        let uses = |f: FaceId| body.face(f).unwrap().uses().count() as u64;
        let mut look = Look::new(&body, reads(&cx));
        let past = past_walls(
            &mut look,
            body.face(asks[0].0).unwrap(),
            &mut Budget::unlimited(),
        )
        .unwrap();
        assert_eq!(past.len(), 3);
        assert!(whole >= uses(asks[0].0) + 3, "{whole}");
        for grant in 0..whole {
            assert_eq!(run(grant, &stop), (Err(OffsetError::Exhausted), grant));
        }
        assert_eq!(run(whole, &stop), (Ok(0), whole));
        let stopped = Stop::new();
        stopped.set();
        assert_eq!(run(u64::MAX, &stopped), (Err(OffsetError::Stopped), 0));
    }

    /// The notch's wall and front as nets. The box of such a face is paid for before its first read, whatever
    /// the grant is short by, and an answer is kept: a plane for both asks, whichever comes first. A wall that
    /// is no plane is read again only where its plane was asked for first.
    #[test]
    fn a_net_is_read_on_the_budget_and_its_answer_kept() {
        let doc = Document::default();
        let settings = Settings::new();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let body = notched(&mut cx);
        let wall = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() == 4.0))
            .unwrap()
            .id();
        let flat = front(&body);
        // two faces of the notch as nets, nothing of them read yet: the check of the sides reads their boxes
        let nets = || {
            let twin = scx_bodyq::nurbs_twin_of(&body, &[wall, flat]).unwrap();
            let mut fresh = twin.body.into_draft();
            for f in [wall, flat] {
                fresh.face_mut(f).unwrap();
            }
            fresh
                .finish_unoriented(&doc)
                .map_err(|u| u.cause)
                .unwrap()
                .0
        };
        for f in [wall, flat] {
            let b = nets();
            let seen = || b.face(f).unwrap().uv_box_is_read();
            assert!(!seen(), "read already");
            let boundary: u64 = b
                .face(f)
                .unwrap()
                .uses()
                .map(|u| 1 + u.geom().stored_points())
                .sum();
            for grant in 0..boundary {
                let mut look = Look::new(&b, reads(&cx));
                let short = look.surface(f, &mut Budget::new(grant));
                assert!(matches!(short, Err(OffsetError::Exhausted)) && !seen());
                let short = look.flat(f, &mut Budget::new(grant));
                assert!(matches!(short, Err(OffsetError::Exhausted)) && !seen());
            }
            let mut look = Look::new(&b, reads(&cx));
            assert!(look.surface(f, &mut Budget::unlimited()).is_ok() && seen());
        }
        let b = nets();
        // what each ask takes, the surface first or the plane first, each asked twice
        let asked = |f: FaceId, plane_first: bool| {
            let mut look = Look::new(&b, reads(&cx));
            let mut budget = Budget::unlimited();
            let mut took = Vec::new();
            let mut told = (None, None);
            for k in 0..4 {
                let before = budget.used();
                if (k % 2 == 0) == plane_first {
                    told.1 = look.flat(f, &mut budget).unwrap();
                } else {
                    told.0 = look.surface(f, &mut budget).unwrap();
                }
                took.push(budget.used() - before);
            }
            (told, took)
        };
        let edges = b.face(flat).unwrap().uses().count() as u64;
        let ((plane, side), took) = asked(flat, false);
        assert!(matches!(plane, Some(Surface::Plane(_))) && side.is_some());
        assert!(took[0] > 0 && took[1..] == [edges, 0, 0], "{took:?}");
        let ((_, again), took) = asked(flat, true);
        assert!(
            again.is_some() && took[0] > edges && took[1..] == [0, 0, 0],
            "{took:?}"
        );
        let ((round, none), took) = asked(wall, false);
        assert!(matches!(round, Some(Surface::Cylinder(_))) && none.is_none());
        assert!(took[0] > 0 && took[1..] == [0, 0, 0], "{took:?}");
        let ((round, none), took) = asked(wall, true);
        assert!(matches!(round, Some(Surface::Cylinder(_))) && none.is_none());
        assert!(
            took[0] > 0 && took[1] > 0 && took[2..] == [0, 0],
            "{took:?}"
        );
    }

    /// The two bores out of the notch's wall with their walls and floors as nets. Every net is read once,
    /// however often a hole is followed over it, and not again by a later ask. Each limit short of that is
    /// spent and no fewer holes are found for it; a stop is a stop.
    #[test]
    fn holes_of_nets_are_looked_for_on_the_budget_and_each_net_read_once() {
        let doc = Document::default();
        let settings = Settings::new();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let body = notched(&mut cx);
        let on = |which: &dyn Fn(&Surface) -> bool| -> BTreeSet<FaceId> {
            let on = body.faces().filter(|f| which(f.surface()));
            on.map(Face::id).collect()
        };
        let turns = |r: f64| on(&|s| matches!(s, Surface::Cylinder(c) if c.radius().mm() == r));
        let (wall, mut nets) = (turns(4.0), turns(1.0));
        nets.extend(on(
            &|s| matches!(s, Surface::Plane(p) if (p.frame().origin().y - 10.0).abs() < 1e-9),
        ));
        assert_eq!((wall.len(), nets.len()), (1, 4));
        let of: Vec<FaceId> = nets.iter().copied().collect();
        let b = scx_bodyq::nurbs_twin_of(&body, &of).unwrap().body;
        let run = |look: &mut Look<'_>, grant: u64| {
            let mut budget = Budget::new(grant);
            let made = holes(look, &BTreeSet::new(), &wall, &mut budget);
            (made.map(|h| h.len()), budget.used())
        };
        let mut look = Look::of_nets(&b, &stop);
        let (found, whole) = run(&mut look, u64::MAX);
        assert_eq!(found, Ok(2));
        let alone = of.iter().map(|&f| {
            let mut budget = Budget::unlimited();
            let read = Look::of_nets(&b, &stop).surface(f, &mut budget).unwrap();
            assert!(!matches!(read, None | Some(Surface::Nurbs(_))));
            budget.used()
        });
        assert_eq!(whole, alone.sum::<u64>());
        assert_eq!(run(&mut look, 0), (Ok(2), 0));
        for grant in 0..whole {
            let (short, _) = run(&mut Look::of_nets(&b, &stop), grant);
            assert_eq!(short, Err(OffsetError::Exhausted), "{grant} of {whole}");
        }
        assert_eq!(run(&mut Look::of_nets(&b, &stop), whole), (Ok(2), whole));
        let stopped = Stop::new();
        stopped.set();
        let halted = run(&mut Look::of_nets(&b, &stopped), u64::MAX);
        assert_eq!(halted, (Err(OffsetError::Stopped), 0));
    }

    /// A flat net between a cubic wave and the same wave a hair above it. Its box costs far more than the
    /// outline: the outline's price alone, or a grant that ends in the rounds that halve the curves' parts
    /// further, or a stop, ends the read with nothing kept, and the whole price reads it.
    #[test]
    fn a_thin_net_s_box_is_paid_for_to_its_end() {
        // four boxes a curve, and its parts at each of the eight cuts
        const CUTS: u64 = 2 * 4 * (1 + 1 + 1 + 2 + 4 + 8 + 16 + 32 + 64);
        let doc = Document::default();
        let settings = Settings::new();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let (long, up) = (200.0, 4e-5);
        let p = Point2::new;
        let sides = vec![
            Segment::cubic(
                p(0.0, 0.0),
                p(long, long),
                p(2.0 * long, -long),
                p(3.0 * long, 0.0),
            ),
            Segment::line(p(3.0 * long, 0.0), p(3.0 * long, up)),
            Segment::cubic(
                p(3.0 * long, up),
                p(2.0 * long, up - long),
                p(long, up + long),
                p(0.0, up),
            ),
            Segment::line(p(0.0, up), p(0.0, 0.0)),
        ];
        let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let made = scx_make::face(&plane, &Bound::Region(region), &mut cx).unwrap();
        let f = made.faces;
        let over = made.body.face(f).unwrap().uv_box().unwrap();
        let net = Arc::new(plane.to_nurbs(&over).unwrap());
        let cold = || {
            let mut fresh = made.body.edit();
            fresh.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::clone(&net));
            let done = fresh.finish_unoriented(&doc);
            done.map_err(|u| u.cause).unwrap().0
        };
        let b = cold();
        let face = b.face(f).unwrap();
        let outline: u64 = face.uses().map(|u| 1 + u.geom().stored_points()).sum();
        let mut parts = 0;
        face.uv_box_by(|n| {
            parts += n;
            Ok::<_, ()>(())
        })
        .unwrap();
        assert!(parts > CUTS + 1, "{parts}");
        for past in [0, 1, CUTS + 1, parts - 1] {
            let b = cold();
            let mut budget = Budget::new(outline + past);
            let short = Look::new(&b, reads(&cx)).surface(f, &mut budget);
            assert!(
                matches!(short, Err(OffsetError::Exhausted)),
                "{past}: {short:?}"
            );
            assert!(!b.face(f).unwrap().uv_box_is_read(), "{past}");
            assert!(budget.used() > outline + past);
        }
        let b = cold();
        let stopped = Stop::new();
        stopped.set();
        let halted = Reads {
            stop: &stopped,
            ..reads(&cx)
        };
        let ample = &mut Budget::unlimited();
        let short = surface_within(&b, f, RecognizeKinds::All, halted, ample);
        assert!(matches!(short, Err(SurfaceError::Stopped)), "{short:?}");
        assert!(!b.face(f).unwrap().uv_box_is_read());
        // the box read for the first time, and read before
        let mut whole = [0; 2];
        for used in &mut whole {
            let mut budget = Budget::unlimited();
            let read = Look::new(&b, reads(&cx)).surface(f, &mut budget);
            assert!(matches!(read, Ok(Some(Surface::Plane(_)))), "{read:?}");
            assert!(b.face(f).unwrap().uv_box_is_read());
            *used = budget.used();
        }
        assert!(
            whole[0] > outline + parts && whole[0] == whole[1],
            "{whole:?}"
        );
    }

    /// A block's top bent down or up along its middle, one half of it read as a wall and the other as the
    /// flat beside: over a ridge the wall opens on the flat, in a valley it stands on it. Bent by less than
    /// the smooth angle a valley is not told from a ridge, and neither is taken for an opening.
    #[test]
    fn a_wall_opens_on_a_flat_over_a_ridge_alone() {
        let doc = Document::default();
        let settings = Settings::new();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        // the bend turns by a fifteenth of twice its depth
        for (deep, opens) in [(-1e-2, true), (1e-2, false), (-3e-8, false), (3e-8, false)] {
            let at = [
                [0.0, 0.0],
                [30.0, 0.0],
                [30.0, 20.0],
                [15.0, 20.0 - deep],
                [0.0, 20.0],
            ]
            .map(|[x, y]| Point2::new(x, y));
            let sides = (0..5)
                .map(|k| Segment::line(at[k], at[(k + 1) % 5]))
                .collect();
            let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
            let span = Span::new(Length::ZERO, Length::from_mm(10.0));
            let made = scx_make::extrude(&region, &Frame::WORLD, span, &mut cx).unwrap();
            let b = made.body;
            let [_, _, _, top, side] = made.faces.walls[0][..] else {
                panic!("a wall for each side")
            };
            let hole = Hole {
                axis: Axis {
                    origin: Point3::ORIGIN,
                    along: Vec3::Z,
                    unit: UnitVec3::Z,
                    x: Vec3::X,
                },
                profile: Profile::Turned {
                    rings: Vec::new(),
                    joints: Vec::new(),
                },
                ends: [End::Open(0.0), End::Open(10.0)],
                faces: BTreeSet::from([top]),
                half: 1.0,
            };
            let mut look = Look::new(&b, reads(&cx));
            let parted = BTreeSet::from([side]);
            let stood = stands(&mut look, &hole, &parted, &mut Budget::unlimited());
            assert_eq!(stood, Ok(!opens), "{deep}");
        }
    }

    /// Each corner left on two edges is looked for among all of the body's: a unit for each of those,
    /// and again where the edges do not join as they are. Edges far off count like any other.
    #[test]
    fn a_corner_joined_pays_for_every_edge_it_is_looked_for_among() {
        let doc = Document::default();
        let settings = Settings::new();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let size = [30.0, 20.0, 10.0].map(Length::from_mm);
        let plain = scx_make::block(&Frame::WORLD, size, &mut cx).unwrap().body;
        let far = Frame::new(Point3::new(90.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let far = scx_make::block(&far, size, &mut cx).unwrap().body;
        for others in [0, 1, 4] {
            let bodies: Vec<&Brep> = std::iter::once(&plain)
                .chain(std::iter::repeat_n(&far, others))
                .collect();
            let whole = scx_brep::compound(&bodies, &doc).unwrap().0;
            // an edge of the first block in two, as a filling leaves one
            let face = whole.faces().next().unwrap().id();
            let edge = whole.face(face).unwrap().uses().next().unwrap().edge();
            let EdgeShape::Curve { interval, .. } = edge.shape() else {
                panic!("a block's edges are lines");
            };
            let mut draft = whole.edit();
            draft.split_edge(edge.id(), interval.mid()).unwrap();
            let (split, changes) = draft.finish(&doc).unwrap();
            let edges = split.edges().len() as u64;
            assert_eq!(edges, 12 * (1 + others as u64) + 1);
            let run = |grant: u64| {
                let mut budget = Budget::new(grant);
                let cut = Done::<()>::new(split.clone(), changes.clone(), Report::empty(0));
                let made = mouths_closed(&split, &[face], cut, &mut budget, (&doc, &stop));
                (made.map(|d| d.body.edges().len() as u64), budget.used())
            };
            // the face's five edges, its five corners, and the one lookup
            let work = 5 + 5 + edges;
            assert_eq!(run(u64::MAX), (Ok(edges - 1), work));
            assert_eq!(run(work), (Ok(edges - 1), work));
            for grant in [0, 9, 10, work - 1] {
                assert_eq!(run(grant).0, Err(OffsetError::Exhausted), "{grant}");
            }
        }
    }

    /// The filling of a hole through a corner round, and of one through the round end of a bar, whose
    /// round follows no side, so that the move is made as it is: every grant short of the work is spent and no
    /// more, but for one charge that did not fit where the filling itself runs out; none is begun with
    /// nothing left.
    #[test]
    fn a_filling_and_a_decline_after_it_keep_to_the_grant() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let mut cx = plain.cx(&doc);
        let mut round = |o: [f64; 3], r: f64, h: f64| {
            let at = Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap();
            let (r, h) = (Length::from_mm(r), Length::from_mm(h));
            scx_make::cylinder(&at, r, h, &mut cx).unwrap().body
        };
        let (end, small, far) = (
            round([40.0, 0.0, 0.0], 10.0, 10.0),
            round([49.0, 0.0, -5.0], 3.0, 20.0),
            round([36.0, -6.0, -5.0], 3.0, 20.0),
        );
        let bar = Frame::new(Point3::new(0.0, -10.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let bar = scx_make::block(&bar, [40.0, 20.0, 10.0].map(Length::from_mm), &mut cx)
            .unwrap()
            .body;
        let mut both =
            |a: &Brep, b: &Brep, op| scx_boolean::boolean(a, b, op, &mut cx).unwrap().body;
        let slot = both(&bar, &end, BooleanOp::Union);
        let slot = both(&slot, &small, BooleanOp::Subtract);
        let edge = bar.edges().find(|e| {
            [e.start(), e.end()].iter().all(|v| {
                let p = v.point();
                p.x > 39.0 && p.y < 0.0
            })
        });
        let ask = scx_blend::BlendAsk {
            edges: vec![edge.unwrap().id()],
            size: scx_blend::Size::Radius(Length::from_mm(10.0)),
            section: scx_surface::blend::Section::Circle,
        };
        let corner = scx_blend::blend(&bar, &[ask], &mut PlainCx::new().cx(&doc)).unwrap();
        let corner = scx_boolean::boolean(
            &corner.done.body,
            &far,
            BooleanOp::Subtract,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        for (body, takes) in [(&corner, true), (&slot, false)] {
            let side = body.faces().find(|f| {
                f.uses()
                    .all(|u| (u.edge().start().point().y + 10.0).abs() < 1e-9)
            });
            let asks = [(side.unwrap().id(), Length::from_mm(0.25))];
            let run = |grant: u64| {
                let mut own = PlainCx::with_budget(grant);
                let mut budget = Budget::new(grant);
                let mut own = own.cx(&doc);
                let made = filled(
                    &mut Look::of(body, &own),
                    &OwnSurfaces::new(),
                    &asks,
                    Offsetting::Faces,
                    &mut budget,
                    &mut own,
                );
                let told = made.map(|f| f.map(|f| f.cut.report));
                let told = told.map(|r| r.map(|Report { work, .. }| work));
                (told, budget.used(), own.scratch.charged())
            };
            let (free, whole, noted) = run(1 << 40);
            assert_eq!(free, Ok(takes.then_some(0)));
            assert_eq!(whole, noted);
            let mut past = Vec::new();
            for grant in 0..whole {
                let (told, _, spent) = run(grant);
                assert_eq!(
                    told,
                    Err(OffsetError::Exhausted),
                    "{takes}: {grant} of {whole}"
                );
                if spent > grant {
                    past.push((grant, spent - grant));
                }
            }
            assert!(
                past.iter().all(|p| p.1 <= 2),
                "{takes}: {past:?} of {whole}"
            );
            assert_eq!(run(whole), (Ok(takes.then_some(0)), whole, whole));
        }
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
