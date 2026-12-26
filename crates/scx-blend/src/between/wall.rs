// Written for solidcorex. Apache-2.0.
//! What a side of a round between faces is read as: a straight boss wall (faces of one
//! cylinder with the material inside) or a flat wall (faces of one plane along the other
//! side's axis), and what bounds it across the gap it shares with the other side.

use core::f64::consts::TAU;
use std::collections::BTreeSet;

use scx_brep::{Brep, Edge, EdgeId, EdgeShape, FaceId, FaceSide, RegionId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Surface};

use super::BetweenError;
use super::lid::{self, Ground, Leaves, Lid};
use super::section::Shape;

/// The share of the resolution two walls' axes may stray from parallel over their height, and
/// the faces of one side from one cylinder: below it the walls are exact at the resolution.
const STRAY: f64 = 1e-3;

/// The surface a wall's faces are on, as the first of them has it.
#[derive(Debug, Clone, Copy)]
enum Kind {
    /// A cylinder with the material inside.
    Round(Cylinder),
    /// A plane: a point of it, and the direction out of the material.
    Flat { at: Point3, out: Vec3 },
}

/// One side's wall.
#[derive(Debug, Clone)]
pub(super) struct Wall<'a> {
    /// Its faces, ascending.
    pub(super) faces: &'a [FaceId],
    kind: Kind,
    /// The solid it bounds.
    pub(super) solid: RegionId,
}

/// The plane both walls are read in: its origin on the first wall's axis, or on a flat first
/// wall where the second's axis is nearest, `x` towards the second wall, `z` along the axes.
#[derive(Debug, Clone, Copy)]
pub(super) struct Seat {
    pub(super) origin: Point3,
    pub(super) x: Vec3,
    pub(super) y: Vec3,
    pub(super) z: Vec3,
}

impl Seat {
    /// The point at `p` of the plane, `h` along the axes.
    pub(super) fn at(&self, p: Point2, h: f64) -> Point3 {
        self.origin + self.x * p.x + self.y * p.y + self.z * h
    }

    /// The height of `p` along the axes.
    pub(super) fn height(&self, p: Point3) -> f64 {
        (p - self.origin).dot(self.z)
    }
}

/// The part of a wall between its two contacts, on the side facing the other wall. Along a
/// circle it is measured by the angle about its centre, along a flat wall by `y`.
#[derive(Debug, Clone, Copy)]
pub(super) struct Strip {
    /// The circle's centre in the seat's plane, or the flat wall's point on the x axis.
    pub(super) centre: Point2,
    /// What the wall is.
    pub(super) shape: Shape,
    /// The contacts with the round in front and the one behind.
    pub(super) contacts: [Point2; 2],
    /// `1` where the other wall lies along x, `-1` where it lies against it.
    pub(super) toward: f64,
}

/// What a wall ends on across a strip.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum End {
    /// A plane the wall stands on: the gap is closed there.
    Floor,
    /// The boss's own flat end: the gap is open there.
    Cap,
}

/// A rim of a wall across the strip: an arc or a line square to the axes, or one on a [`Lid`].
#[derive(Debug, Clone)]
pub(super) struct Rim {
    pub(super) edge: EdgeId,
    /// The wall's face it bounds.
    face: FaceId,
    /// The face across it.
    across: FaceId,
    /// The height, a lid's at the ground's middle.
    pub(super) height: f64,
    /// The surface it lies on, where that is no plane square to the axes.
    pub(super) lid: Option<Lid>,
    /// Its span along the wall as a [`Strip`] is measured: where it starts and how far it goes,
    /// round a circle up to `2 pi`.
    span: [f64; 2],
}

/// Another edge of a wall that reaches into the strip's angle, over heights `span`.
#[derive(Debug, Clone, Copy)]
struct Cut {
    edge: EdgeId,
    /// The face across it.
    across: Option<FaceId>,
    kind: CutKind,
    span: [f64; 2],
}

/// What a [`Cut`] is to the wall.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum CutKind {
    /// The wall goes on past it, along its own cylinder.
    Join,
    /// It runs along the axis: something stands on the wall, or is cut into it.
    Along,
    /// It runs along the axis on a flat wall, which stops there or has something on it.
    Side,
    /// The wall ends there otherwise.
    End,
}

/// A wall over its strip: its rims there, lowest first, and what else reaches into it.
#[derive(Debug, Clone)]
pub(super) struct Read {
    rims: Vec<Rim>,
    cuts: Vec<Cut>,
}

/// One end of the filling along the axes.
#[derive(Debug, Clone)]
pub(super) struct Level {
    /// The height, a lid's at the ground's middle.
    pub(super) height: f64,
    /// Whether it is the upper end.
    pub(super) upper: bool,
    /// What closes the gap there.
    pub(super) end: End,
    /// The surface it lies on, where that is no plane square to the axes.
    pub(super) lid: Option<Lid>,
    /// The leaning faces the walls end on that the filling's end lies along.
    pub(super) on: Vec<FaceId>,
    /// The faces that draw in from a rim there, which the filling meets along that rim alone.
    pub(super) drawn_in: Vec<FaceId>,
}

impl Level {
    /// Whether a flat face the filling ends on, or whose plane its end carries on, faces up.
    pub(super) fn faces_up(&self) -> bool {
        self.upper == (self.end == End::Cap)
    }

    /// The least and greatest height along `arc`.
    pub(super) fn along(&self, arc: &lid::Arc) -> [f64; 2] {
        self.lid
            .as_ref()
            .map_or([self.height; 2], |lid| lid.along(arc))
    }
}

/// The ends of the filling along the axes.
#[derive(Debug, Clone)]
pub(super) struct Reach {
    pub(super) lower: Level,
    pub(super) upper: Level,
}

/// Whether `cylinder`'s own normal points away from its axis.
pub(super) fn turned_out(cylinder: &Cylinder) -> bool {
    let at = Point2::new(0.0, 0.0);
    Vec3::from(cylinder.normal(at)).dot(cylinder.point(at) - cylinder.frame().origin()) > 0.0
}

/// Whether `face`'s material is on its surface's front, and the solid it is, or `None` where
/// it bounds no solid or has solids on both sides.
pub(super) fn material(body: &Brep, face: FaceId) -> Option<(bool, RegionId)> {
    let f = body.face(face)?;
    let [front, back] = [FaceSide::Front, FaceSide::Back].map(|side| f.shell(side).region());
    match (front.is_solid(), back.is_solid()) {
        (true, false) => Some((true, front.id())),
        (false, true) => Some((false, back.id())),
        _ => None,
    }
}

/// What `face` is as a wall, and the solid it bounds; or its refusal, [`BetweenError::Wall`] for
/// a bore and for a surface that is neither a cylinder nor a plane.
fn kind(body: &Brep, face: FaceId) -> Result<(Kind, RegionId), BetweenError> {
    let f = body.face(face).ok_or(BetweenError::NoFace { face })?;
    let solid = || material(body, face).ok_or(BetweenError::NotSolid { face });
    match f.surface() {
        Surface::Cylinder(cylinder) => {
            let (front, solid) = solid()?;
            if front == turned_out(cylinder) {
                return Err(BetweenError::Wall { face });
            }
            Ok((Kind::Round(*cylinder), solid))
        }
        Surface::Plane(plane) => {
            let (front, solid) = solid()?;
            let n = Vec3::from(plane.frame().z());
            let kind = Kind::Flat {
                at: plane.frame().origin(),
                out: if front { -n } else { n },
            };
            Ok((kind, solid))
        }
        _ => Err(BetweenError::Wall { face }),
    }
}

impl Kind {
    /// Whether `other`, the kind of `face`, is this one within [`STRAY`] of the resolution, over
    /// the extent of the face.
    fn holds(&self, body: &Brep, face: FaceId, other: &Self) -> bool {
        let tol = body.resolution().zone().mm() * STRAY;
        match (self, other) {
            (Self::Round(wall), Self::Round(c)) => {
                (c.radius().mm() - wall.radius().mm()).abs() <= tol
                    && strays(wall, c, reach_along(body, &[face], c)) <= tol
            }
            (Self::Flat { at, out }, Self::Flat { at: to, out: n }) => {
                let far = extent(body, &[face], *to);
                out.dot(*n) > 0.0
                    && out.cross(*n).length() * far + (*to - *at).dot(*out).abs() <= tol
            }
            _ => false,
        }
    }
}

impl<'a> Wall<'a> {
    /// The wall `faces` (ascending, at least one, in `body`) are.
    pub(super) fn read(body: &Brep, faces: &'a [FaceId]) -> Result<Self, BetweenError> {
        let mut first: Option<(Kind, RegionId)> = None;
        for &face in faces {
            let (kind, solid) = kind(body, face)?;
            match &first {
                None => first = Some((kind, solid)),
                Some((wall, _)) if !wall.holds(body, face, &kind) => {
                    return Err(BetweenError::SeveralWalls { face });
                }
                Some((_, one)) if *one != solid => return Err(BetweenError::TwoSolids),
                Some(_) => {}
            }
        }
        first
            .map(|(kind, solid)| Self { faces, kind, solid })
            .ok_or(BetweenError::NoFaces)
    }

    /// What it is square to the axes.
    pub(super) fn shape(&self) -> Shape {
        match &self.kind {
            Kind::Round(cylinder) => Shape::Round(cylinder.radius().mm()),
            Kind::Flat { .. } => Shape::Flat,
        }
    }

    /// The refusal of its first face as a wall.
    fn refused(&self) -> BetweenError {
        self.faces
            .first()
            .map_or(BetweenError::NoFaces, |&face| BetweenError::Wall { face })
    }

    /// The wall over `strip` ([`Read`]).
    pub(super) fn over(
        &self,
        body: &Brep,
        seat: &Seat,
        (strip, ground): (&Strip, &Ground),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Read, BetweenError> {
        let zone = body.resolution().zone().mm();
        let mut out = Read {
            rims: Vec::new(),
            cuts: Vec::new(),
        };
        let mut seen = BTreeSet::new();
        for &face in self.faces {
            let Some(f) = body.face(face) else { continue };
            for edge in f.uses().map(scx_brep::Use::edge) {
                let two = edge.fins().len() == 2;
                let other = edge
                    .fins()
                    .map(|x| x.face)
                    .find(|x| *x != face)
                    .filter(|_| two);
                // a seam, or an edge between two faces of this side
                let inner = two && other.is_none_or(|g| self.faces.binary_search(&g).is_ok());
                if inner || !seen.insert(edge.id()) {
                    continue;
                }
                let EdgeShape::Curve { curve, interval } = edge.shape() else {
                    continue;
                };
                let (lo, hi) = (interval.min(), interval.max());
                let at = curve.point(interval.mid());
                if let (Some(across), Some((height, span))) =
                    (other, rim(&edge, seat, strip, zone * STRAY))
                {
                    let rim = Rim {
                        edge: edge.id(),
                        face,
                        across,
                        height,
                        // beside a flat wall such a plane is a chamfer, or a top that slants
                        // away from a level edge: the wall ends flat there as a boss does
                        lid: (strip.shape != Shape::Flat && tilted(body, across, seat))
                            .then(|| Lid::read(body, seat, ground, (edge.id(), across), at))
                            .flatten(),
                        span,
                    };
                    if strip.length(rim.within(strip)) > zone {
                        out.rims.push(rim);
                    }
                    continue;
                }
                // the strip is the part of the circle past the chord between its contacts, and of
                // a flat wall the one between them
                let (n, [least, most]) = strip.beyond(zone);
                let n3 = seat.x * n.x + seat.y * n.y;
                let centre = seat.at(strip.centre, 0.0);
                let [from, to] = curve
                    .ends_along_within(lo, hi, n3, budget, stop)
                    .map_err(BetweenError::curve)?
                    .ok_or_else(|| BetweenError::WallCut { edge: edge.id() })?
                    .map(|p| (p - centre).dot(n3));
                let (from, to) = (from.min(to), from.max(to));
                if to < least || from > most {
                    continue;
                }
                let along = curve
                    .ends_along_within(lo, hi, seat.z, budget, stop)
                    .map_err(BetweenError::curve)?
                    .ok_or_else(|| BetweenError::WallCut { edge: edge.id() })?
                    .map(|p| seat.height(p));
                let own =
                    |g: FaceId| kind(body, g).is_ok_and(|(k, _)| self.kind.holds(body, g, &k));
                let [start, end] = [lo, hi].map(|t| strip.along(seat, curve.point(t)));
                // an upright edge bounds the wall to one side; any other is a height over the way
                // along the wall, on a flat one only where it does not turn back
                let (upright, graph) = match strip.shape {
                    Shape::Round(_) => (matches!(curve, Curve::Line(_)), true),
                    Shape::Flat => (
                        to - from <= zone,
                        to - from <= (end - start).abs() + zone * STRAY,
                    ),
                };
                if let Some(across) = other.filter(|&g| !own(g))
                    && !upright
                    && graph
                    && let Some(lid) = Lid::read(body, seat, ground, (edge.id(), across), at)
                {
                    let rim = Rim {
                        edge: edge.id(),
                        face,
                        across,
                        height: lid.height(ground.middle),
                        lid: Some(lid),
                        span: match strip.shape {
                            Shape::Round(_) => turned([start, strip.along(seat, at), end]),
                            Shape::Flat => [start.min(end), (end - start).abs()],
                        },
                    };
                    if strip.length(rim.within(strip)) > zone {
                        out.rims.push(rim);
                    }
                    continue;
                }
                let kind = if other.is_some_and(own) {
                    CutKind::Join
                } else if upright {
                    // a flat wall may just stop there
                    match strip.shape {
                        Shape::Round(_) => CutKind::Along,
                        Shape::Flat => CutKind::Side,
                    }
                } else {
                    CutKind::End
                };
                out.cuts.push(Cut {
                    edge: edge.id(),
                    across: other,
                    kind,
                    span: [along[0].min(along[1]), along[0].max(along[1])],
                });
            }
        }
        out.sort();
        Ok(out)
    }

    /// The face of this wall the contact line at `contact` starts on at the height `from`: the
    /// one of the highest rim at or below it that the line meets.
    pub(super) fn face_at(
        &self,
        read: &Read,
        (seat, strip): (&Seat, &Strip),
        (contact, from): (Point2, f64),
        zone: f64,
    ) -> FaceId {
        let at = strip.along(seat, seat.at(contact, from));
        read.rims
            .iter()
            .rev()
            .find(|r| r.height <= from + zone && r.covers(strip, at))
            .map(|r| r.face)
            .or_else(|| self.faces.first().copied())
            .unwrap_or_else(|| unreachable!("a side has a face"))
    }
}

/// The farthest a vertex of `faces` lies from `at`.
fn extent(body: &Brep, faces: &[FaceId], at: Point3) -> f64 {
    faces
        .iter()
        .filter_map(|&f| body.face(f))
        .flat_map(scx_brep::Face::uses)
        .map(|u| (u.edge().start().point() - at).length())
        .fold(0.0, f64::max)
}

/// The farthest a vertex of `faces` lies along `c`'s axis from its frame's origin.
fn reach_along(body: &Brep, faces: &[FaceId], c: &Cylinder) -> f64 {
    let (o, z) = (c.frame().origin(), Vec3::from(c.frame().z()));
    faces
        .iter()
        .filter_map(|&f| body.face(f))
        .flat_map(|f| {
            f.uses()
                .map(|u| u.edge().start().point())
                .collect::<Vec<_>>()
        })
        .map(|p| (p - o).dot(z).abs())
        .fold(0.0, f64::max)
}

/// The most the axis of `c` leaves the line of `wall`'s over `length` either way of its
/// frame's origin.
fn strays(wall: &Cylinder, c: &Cylinder, length: f64) -> f64 {
    let (o, z) = (wall.frame().origin(), Vec3::from(wall.frame().z()));
    let off = (c.frame().origin() - o).cross(z).length();
    off + z.cross(c.frame().z().into()).length() * length
}

/// Why two walls, one of them flat, leave no ball to roll along an axis: both are flat, or the
/// flat one does not stand along the other's axis.
pub(super) fn faces_an_axis(body: &Brep, walls: [&Wall<'_>; 2]) -> Result<(), BetweenError> {
    let tol = body.resolution().zone().mm() * STRAY;
    let [a, b] = walls;
    for (wall, other) in [(a, b), (b, a)] {
        let Kind::Flat { out, .. } = wall.kind else {
            continue;
        };
        let Kind::Round(c) = &other.kind else {
            return Err(wall.refused());
        };
        let along = [wall, other].map(|w| reach_along(body, w.faces, c));
        if out.dot(c.frame().z().into()).abs() * (along[0] + along[1]) > tol {
            return Err(wall.refused());
        }
    }
    Ok(())
}

/// The seat of two walls and how far apart they are ([`super::section::Pair::apart`]), or why
/// they have none.
pub(super) fn seat(body: &Brep, walls: [&Wall<'_>; 2]) -> Result<(Seat, f64), BetweenError> {
    let zone = body.resolution().zone().mm();
    let seated = |origin: Point3, x: Vec3, z: Vec3, apart: f64| {
        let y = z.cross(x);
        Ok((Seat { origin, x, y, z }, apart))
    };
    // square to the axis, and how far `axis` stands in front of the flat wall
    let before = |(at, out): (Point3, Vec3), axis: &Cylinder| {
        let (origin, z) = (axis.frame().origin(), Vec3::from(axis.frame().z()));
        let (_, out) = (out - z * out.dot(z)).length_and_unit()?;
        let out = Vec3::from(out);
        Some((origin, z, out, (origin - at).dot(out)))
    };
    let (a, b) = match walls.map(|w| &w.kind) {
        [Kind::Round(a), Kind::Round(b)] => (a, b),
        [Kind::Round(a), Kind::Flat { at, out }] => {
            let (origin, z, out, d) = before((*at, *out), a).ok_or_else(|| walls[1].refused())?;
            return seated(origin, -out, z, d);
        }
        [Kind::Flat { at, out }, Kind::Round(b)] => {
            let (origin, z, out, d) = before((*at, *out), b).ok_or_else(|| walls[0].refused())?;
            return seated(origin - out * d, out, z, d);
        }
        [Kind::Flat { .. }, Kind::Flat { .. }] => return Err(walls[0].refused()),
    };
    let [z, other] = [a, b].map(|c| Vec3::from(c.frame().z()));
    let lean = z.cross(other).length();
    let length = reach_along(body, walls[0].faces, a) + reach_along(body, walls[1].faces, b);
    if lean * length > zone * STRAY {
        return Err(BetweenError::AxesLean {
            angle: fmath::asin(lean.min(1.0)),
        });
    }
    let origin = a.frame().origin();
    let to = b.frame().origin() - origin;
    let (apart, x) = (to - z * to.dot(z))
        .length_and_unit()
        .filter(|(d, _)| *d > zone)
        .ok_or(BetweenError::NoBall)?;
    seated(origin, x.into(), z, apart)
}

impl Strip {
    /// A unit direction and the bounds along it, from the centre, between which an edge of the
    /// wall reaches into the strip: past the chord between the contacts of a circle, square to
    /// it and with `zone` to spare, and by `zone` between them along a flat wall.
    fn beyond(&self, zone: f64) -> (Vec2, [f64; 2]) {
        // the contact in front has y above the centres' line, the one behind below it
        let [f, b] = self.contacts;
        match self.shape {
            Shape::Round(_) => {
                let chord = f - b;
                let n = Vec2::new(chord.y, -chord.x) * (self.toward / chord.length());
                (n, [(f - self.centre).dot(n) - zone, f64::INFINITY])
            }
            Shape::Flat => (Vec2::new(0.0, 1.0), [b.y + zone, f.y - zone]),
        }
    }

    /// Where the strip starts, counter-clockwise about a circle's axis and up along `y`, and how
    /// far it goes.
    pub(super) fn span(&self) -> [f64; 2] {
        let [front, behind] = self.contacts.map(|p| self.place(p - self.centre));
        let [start, end] = if self.shape == Shape::Flat || self.toward > 0.0 {
            [behind, front]
        } else {
            [front, behind]
        };
        [start, self.turn(start, end)]
    }

    /// Where the direction `d` from the centre lies along the wall.
    fn place(&self, d: Vec2) -> f64 {
        match self.shape {
            Shape::Round(_) => fmath::atan2(d.y, d.x),
            Shape::Flat => d.y,
        }
    }

    /// Where `p` lies along the wall.
    fn along(&self, seat: &Seat, p: Point3) -> f64 {
        let d = p - seat.at(self.centre, 0.0);
        self.place(Vec2::new(d.dot(seat.x), d.dot(seat.y)))
    }

    /// The way along the wall from `from` to `to`: round a circle counter-clockwise.
    fn turn(&self, from: f64, to: f64) -> f64 {
        match self.shape {
            Shape::Round(_) => turn(from, to),
            Shape::Flat => to - from,
        }
    }

    /// The length of a way along the wall.
    pub(super) fn length(&self, way: f64) -> f64 {
        match self.shape {
            Shape::Round(radius) => way * radius,
            Shape::Flat => way,
        }
    }
}

/// The turn from the angle `from` counter-clockwise to `to`, in `[0, 2 pi)`.
pub(super) fn turn(from: f64, to: f64) -> f64 {
    let t = (to - from) % TAU;
    if t < 0.0 { t + TAU } else { t }
}

/// Where an arc about the axis from the angle `a` over `b` to `c` starts counter-clockwise, and
/// how far it turns, up to `2 pi`.
fn turned([a, b, c]: [f64; 3]) -> [f64; 2] {
    let there = turn(a, b) + turn(b, c);
    if there <= TAU + 1e-9 {
        [a, there.min(TAU)]
    } else {
        [c, turn(c, b) + turn(b, a)]
    }
}

/// Whether `face` is a plane that leans to the axes, over its extent.
fn tilted(body: &Brep, face: FaceId, seat: &Seat) -> bool {
    let plane = body
        .face(face)
        .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)));
    plane && level_face(body, face, seat).is_none()
}

/// `edge` as an arc of the strip's circle, or a line of its flat wall, square to the axes within
/// `tol`: its height, and where it starts along the wall and how far it goes.
fn rim(edge: &Edge<'_>, seat: &Seat, strip: &Strip, tol: f64) -> Option<(f64, [f64; 2])> {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let (circle, wide) = match (curve, strip.shape) {
        (Curve::Circle(circle), Shape::Round(wide)) => (circle, wide),
        (Curve::Line(line), Shape::Flat) => {
            let ends = [interval.min(), interval.max()].map(|t| line.point(t));
            let [low, high] = ends.map(|p| seat.height(p));
            let [from, to] = ends.map(|p| strip.along(seat, p));
            return ((high - low).abs() <= tol)
                .then(|| (f64::midpoint(low, high), [from.min(to), (to - from).abs()]));
        }
        _ => return None,
    };
    let normal = Vec3::from(circle.frame().z());
    let height = seat.height(circle.frame().origin());
    let off = (circle.frame().origin() - seat.at(strip.centre, height)).length();
    let radius = circle.radius().mm();
    if off > tol || (radius - wide).abs() > tol || normal.cross(seat.z).length() * radius > tol {
        return None;
    }
    let forward = normal.dot(seat.z) * circle.sense().sign() > 0.0;
    // counter-clockwise about the axes, from the end that starts that way
    let start = if forward {
        interval.min()
    } else {
        interval.max()
    };
    let from = circle.point(start) - seat.at(strip.centre, height);
    Some((
        height,
        [
            fmath::atan2(from.dot(seat.y), from.dot(seat.x)),
            interval.length().min(TAU),
        ],
    ))
}

impl Rim {
    /// Whether the rim passes `at`, along `strip`'s wall.
    fn covers(&self, strip: &Strip, at: f64) -> bool {
        let (to, over) = (strip.turn(self.span[0], at), self.span[1]);
        // one that ends there may start a rounding past it
        match strip.shape {
            Shape::Round(_) => to <= over + 1e-12 || to >= TAU - 1e-12,
            Shape::Flat => (-1e-9..=over + 1e-9).contains(&to),
        }
    }

    /// How far the rim runs within `strip`.
    pub(super) fn within(&self, strip: &Strip) -> f64 {
        let ([from, over], [start, len]) = (strip.span(), self.span);
        let to = strip.turn(from, start);
        let shared = |lo: f64, hi: f64| (hi.min(over) - lo.max(0.0)).max(0.0);
        match strip.shape {
            // the arc as it starts past the strip's start, and as it comes round to it again
            Shape::Round(_) => shared(to, to + len) + shared(to - TAU, to + len - TAU),
            Shape::Flat => shared(to, to + len),
        }
    }
}

impl Read {
    /// Puts the rims lowest first.
    fn sort(&mut self) {
        self.rims
            .sort_by(|a, b| a.height.total_cmp(&b.height).then(a.edge.cmp(&b.edge)));
    }

    /// The rims, lowest first.
    pub(super) fn rims(&self) -> &[Rim] {
        &self.rims
    }

    /// The stretches of height over which the wall stands across the whole strip, as its rims
    /// pair up from the lowest. Rims of one height within `zone` count once.
    fn stretches(&self, zone: f64) -> Vec<[f64; 2]> {
        let mut heights: Vec<f64> = Vec::new();
        for r in &self.rims {
            if heights.last().is_none_or(|h| r.height - h > zone) {
                heights.push(r.height);
            }
        }
        heights.as_chunks::<2>().0.to_vec()
    }

    /// The first edge that reaches into the strip over `heights`, as the refusal it is.
    fn cut_over(&self, heights: [f64; 2], zone: f64) -> Option<BetweenError> {
        self.cuts
            .iter()
            .filter(|c| c.span[1] >= heights[0] - zone && c.span[0] <= heights[1] + zone)
            .min_by_key(|c| c.edge)
            .map(|c| match (c.across, c.kind) {
                (Some(face), CutKind::Join) => BetweenError::RunsOn { edge: c.edge, face },
                (Some(face), CutKind::Along) => BetweenError::InTheWay { face },
                (Some(face), CutKind::End) => BetweenError::EndNotSquare { edge: c.edge, face },
                (None, _) | (_, CutKind::Side) => BetweenError::WallCut { edge: c.edge },
            })
    }

    /// What the wall ends on at `height`, `None` where it goes on past it.
    fn end(
        &self,
        body: &Brep,
        seat: &Seat,
        (height, upper): (f64, bool),
        zone: f64,
    ) -> Result<Option<End>, BetweenError> {
        let mut out = None;
        let mut floor = None;
        for r in &self.rims {
            if (r.height - height).abs() > zone {
                continue;
            }
            let flat = match &r.lid {
                Some(lid) => Some(lid.faces_up),
                None => level_face(body, r.across, seat),
            };
            // a floor faces into the gap's height, a boss's own end away from it
            let end = match flat {
                Some(up) if up != upper => End::Floor,
                Some(_) => End::Cap,
                // a rounded, chamfered or domed rim of the boss: it ends flat there
                None if draws_in(body, r, seat, upper) => End::Cap,
                None => {
                    return Err(BetweenError::EndNotSquare {
                        edge: r.edge,
                        face: r.across,
                    });
                }
            };
            if end == End::Floor {
                floor = floor.or(Some(r.across));
            }
            // the wall stands on a flat face in part, and past its end
            if let (Some(before), Some(face)) = (out, floor)
                && before != end
            {
                return Err(BetweenError::NoFloor { face });
            }
            out = Some(end);
        }
        Ok(out)
    }
}

/// Whether the face across the square rim `r`, at the `upper` end of its wall or the lower one,
/// draws in from the wall: nothing of it stands beside the gap there.
fn draws_in(body: &Brep, r: &Rim, seat: &Seat, upper: bool) -> bool {
    let leaves = match body.edge(r.edge).map(Edge::shape) {
        Some(EdgeShape::Curve {
            curve: Curve::Circle(circle),
            ..
        }) => lid::leaves(
            body,
            r.across,
            seat,
            (circle.frame().origin(), circle.radius().mm()),
        ),
        Some(EdgeShape::Curve {
            curve: Curve::Line(line),
            interval,
        }) => match kind(body, r.face) {
            Ok((Kind::Flat { out, .. }, _)) => {
                lid::leaves_flat(body, r.across, seat, (line.point(interval.mid()), out))
            }
            _ => None,
        },
        _ => None,
    };
    match leaves {
        Some(Leaves::Faces { up }) => up == upper,
        Some(Leaves::In) => true,
        None => false,
    }
}

/// Whether `face`, a plane square to the axes, faces up along them (away from its material);
/// `None` for any other face.
pub(super) fn level_face(body: &Brep, face: FaceId, seat: &Seat) -> Option<bool> {
    let f = body.face(face)?;
    let Surface::Plane(plane) = f.surface() else {
        return None;
    };
    let n = Vec3::from(plane.frame().z());
    let reach = f
        .uses()
        .map(|u| (u.edge().start().point() - seat.origin).length())
        .fold(1.0, f64::max);
    // it lies along the rim's own circle, so what is left is its lean over its extent
    if n.cross(seat.z).length() * reach > body.resolution().zone().mm() {
        return None;
    }
    let up = n.dot(seat.z) > 0.0;
    Some(up != material(body, face)?.0)
}

/// `reads` with a rim square to the axes read as the other wall's lid where the face across it
/// is on that lid: one ball about the first wall's axis that ends both.
pub(super) fn together(
    body: &Brep,
    seat: &Seat,
    ground: &Ground,
    [mut a, mut b]: [Read; 2],
) -> [Read; 2] {
    let lids = [&b, &a].map(|r| {
        r.rims
            .iter()
            .filter_map(|r| r.lid.clone())
            .collect::<Vec<_>>()
    });
    for (read, lids) in [&mut a, &mut b].into_iter().zip(lids) {
        for rim in read.rims.iter_mut().filter(|r| r.lid.is_none()) {
            let on = |l: &&Lid| l.holds(body, rim.across, seat, ground);
            if let Some(lid) = lids.iter().find(on) {
                rim.height = lid.height(ground.middle);
                rim.lid = Some(lid.at((rim.edge, rim.across)));
            }
        }
        read.sort();
    }
    [a, b]
}

/// The heights both walls stand over, and what closes each end.
pub(super) fn reach(
    body: &Brep,
    seat: &Seat,
    reads: [&Read; 2],
    (strips, ground): (&[Strip; 2], &Ground),
    zone: f64,
) -> Result<Reach, BetweenError> {
    let [a, b] = reads.map(|r| r.stretches(zone));
    // every stretch counts, one too low to fill as well: none is passed over
    let mut common = Vec::new();
    for s in &a {
        for t in &b {
            let both = [s[0].max(t[0]), s[1].min(t[1])];
            if both[1] - both[0] > zone {
                common.push(both);
            }
        }
    }
    let least = crate::between::LEAST_ZONES * zone;
    let fills = |[lo, hi]: &&[f64; 2]| common.len() > 1 || hi - lo > least;
    let Some(&heights) = common.first().filter(fills) else {
        // an edge that parts a wall is named before the walls are called apart
        let all = [f64::NEG_INFINITY, f64::INFINITY];
        return Err(reads
            .iter()
            .find_map(|r| r.cut_over(all, zone))
            .unwrap_or(BetweenError::Apart));
    };
    let window = lid::window(reads, heights, ground, zone);
    for r in reads {
        if let Some(cut) = r.cut_over(window, zone) {
            return Err(cut);
        }
    }
    if common.len() > 1 {
        // the rim that ends the first stretch parts a wall in two
        let edge = reads
            .iter()
            .flat_map(|r| &r.rims)
            .find(|r| (r.height - heights[1]).abs() <= zone)
            .map(|r| r.edge);
        return Err(edge.map_or(BetweenError::Apart, |edge| BetweenError::WallCut { edge }));
    }
    let level = |height: f64, upper: bool| -> Result<Level, BetweenError> {
        let closing = lid::closing(reads, strips, ground, (height, upper), zone)?;
        let height = closing.height;
        let mut end = End::Cap;
        for r in reads {
            if r.end(body, seat, (height, upper), zone)? == Some(End::Floor) {
                end = End::Floor;
            }
        }
        let drawn_in = reads
            .iter()
            .flat_map(|r| &r.rims)
            .filter(|r| r.lid.is_none() && (r.height - height).abs() <= zone)
            .map(|r| r.across)
            .filter(|&f| level_face(body, f, seat).is_none())
            .collect();
        Ok(Level {
            height,
            upper,
            end,
            lid: closing.lid,
            on: closing.on,
            drawn_in,
        })
    };
    let [lower, upper] = heights;
    let reach = Reach {
        lower: level(lower, false)?,
        upper: level(upper, true)?,
    };
    // two ends that close in on each other leave no filling all across the gap
    let ends = [&reach.lower, &reach.upper].map(|l| (l.height, l.lid.as_ref()));
    if let Some(lid) = ends.iter().find_map(|(_, lid)| *lid)
        && !lid::clear(ground, ends, super::LEAST_ZONES * zone)
    {
        return Err(lid.refused());
    }
    Ok(reach)
}
