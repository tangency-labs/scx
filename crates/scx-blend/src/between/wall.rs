// Written for solidcorex. Apache-2.0.
//! What a side of a round between faces is read as: a straight boss wall (faces of one
//! cylinder with the material inside) or a flat wall (faces of one plane along the other
//! side's axis), and what bounds it across the gap it shares with the other side.

use core::f64::consts::TAU;
use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::closest_to_point;
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Entity, Face, FaceId, FaceSide, RegionId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::Segment;
use scx_surface::{Cylinder, Surface};

use super::blocks::{self, blocks, price};
use super::lid::{self, Ground, Leaves, Lid, Work};
use super::section::Shape;
use super::{BetweenError, LEAST_ZONES};
use crate::asked_rail::{ivl_cross, ivl_dot, ivl_length};
use crate::flat_end::plane_of;

/// The share of the resolution two walls' axes may stray from parallel over their height, and
/// the faces of one side from one cylinder: below it the walls are exact at the resolution.
pub(super) const STRAY: f64 = 1e-3;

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

    /// Its directions, enclosed, each a unit and square to the others: `z` as it is stored, and
    /// `x` where it is square to that. So lengths and heights read along them are true ones.
    pub(super) fn axes(&self) -> [[Ivl; 3]; 3] {
        let unit = |v: [Ivl; 3]| {
            let long = ivl_length(&v);
            v.map(|c| c / long)
        };
        let z = unit(enclosed(self.z));
        let [a, b, c] = enclosed(self.x);
        let lean = ivl_dot(&[a, b, c], &z);
        let [i, j, k] = z;
        let x = unit([a - i * lean, b - j * lean, c - k * lean]);
        [x, ivl_cross(&z, &x), z]
    }

    /// The point at `p` of the seat's coordinates.
    pub(super) fn place(&self, p: Vec3) -> Point3 {
        self.at(Point2::new(p.x, p.y), p.z)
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
    /// Where the walls touch: how the filling passes the touch.
    pub(super) through: Option<Through>,
}

/// How a filling passes the line two walls touch in. Beside it the space between the walls
/// narrows to nothing, at no angle; the filling leaves the walls before that and runs straight
/// through the material behind them. It holds the touch inside, and adds the same.
#[derive(Debug, Clone, Copy)]
pub(super) struct Through {
    /// The angle about the wall's axis, either way of the touch, at which it leaves the wall.
    turn: f64,
    /// The least such angle: the filling must still hold the touch and all that belongs to it.
    least_turn: f64,
    /// How far across the touch, either way, an edge may belong to it: there the walls are one to
    /// the resolution, and what edges a union left between them is chance.
    half: f64,
}

/// The material behind a touch the filling may run through.
pub(super) struct Behind {
    /// Its outline, counter-clockwise, the wall's own arc first.
    pub(super) outline: Vec<Segment>,
    /// The deepest it lies under the wall.
    pub(super) depth: f64,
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
    /// The face across it.
    pub(super) across: FaceId,
    /// The height, a lid's at the ground's middle.
    pub(super) height: f64,
    /// The height of an arc square to the axes, enclosed.
    pub(super) level: Ivl,
    /// Points of it, within the strip where any was found, each with how near it is known.
    pub(super) on: Vec<(Point3, f64)>,
    /// The surface it lies on, where that is no plane square to the axes.
    pub(super) lid: Option<Lid>,
    /// Its span along the wall as a [`Strip`] is measured: where it starts and how far it goes,
    /// round a circle up to `2 pi`.
    pub(super) span: [f64; 2],
}

/// Another edge of a wall that reaches into the strip's angle, over heights `span`.
#[derive(Debug, Clone, Copy)]
pub(super) struct Cut {
    pub(super) edge: EdgeId,
    /// The face across it.
    pub(super) across: Option<FaceId>,
    pub(super) kind: CutKind,
    pub(super) span: [f64; 2],
}

/// What a [`Cut`] is to the wall.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum CutKind {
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
    pub(super) rims: Vec<Rim>,
    /// Rims on a lid that lie within a touch: of the end the other wall has there, or of
    /// something else ([`together`]).
    pub(super) beside: Vec<Rim>,
    pub(super) cuts: Vec<Cut>,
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

    /// The least and greatest height along the round in front, or along the one `behind`.
    pub(super) fn along_round(&self, behind: bool) -> [f64; 2] {
        let lid = self.lid.as_ref();
        lid.map_or([self.height; 2], |lid| lid.along_round(behind))
    }

    /// The least and greatest height along the filling's whole outline.
    pub(super) fn over(&self) -> [f64; 2] {
        self.lid.as_ref().map_or([self.height; 2], Lid::over)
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
pub(crate) fn material(body: &Brep, face: FaceId) -> Option<(bool, RegionId)> {
    let f = body.face(face)?;
    let [front, back] = [FaceSide::Front, FaceSide::Back].map(|side| f.shell(side).region());
    match (front.is_solid(), back.is_solid()) {
        (true, false) => Some((true, front.id())),
        (false, true) => Some((false, back.id())),
        _ => None,
    }
}

/// A point and the unit normal of the plane the face `f` lies in, pointing as its surface's own
/// does: a plane, or a net within [`STRAY`] of the resolution of one all over.
pub(super) fn flat_form(
    body: &Brep,
    f: Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Point3, Vec3)>, BetweenError> {
    let mut work = Work { budget, stop };
    work.pay(1)?;
    let Surface::Nurbs(net) = f.surface() else {
        return Ok(plane_of(f.surface(), 0.0));
    };
    work.pay(net.points().points().len() as u64)?;
    let tol = body.resolution().zone().mm() * STRAY;
    let Some((at, n)) = plane_of(f.surface(), tol) else {
        return Ok(None);
    };
    let Some(own) = f.surface().normal(net.domain().mid(), [Approach::Above; 2]) else {
        return Ok(None);
    };
    let n = if Vec3::from(own).dot(n) < 0.0 { -n } else { n };
    Ok(Some((at, n)))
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
                    && out.cross(*n).length() * far + lid::along(*out, *at, *to).mag() <= tol
            }
            _ => false,
        }
    }
}

/// Pays a unit for every edge of `faces`' outlines, a loop at a time, before they are walked.
pub(super) fn outlines_paid(
    body: &Brep,
    faces: &[FaceId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BetweenError> {
    for l in faces
        .iter()
        .filter_map(|&f| body.face(f))
        .flat_map(Face::loops)
    {
        Work { budget, stop }.pay(l.uses().len() as u64)?;
    }
    Ok(())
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

    /// Both `sides` as flat walls, where every face of each is flat: a plane, or a net that lies in
    /// one. A net is a wall as the plane it lies in is. None too where a side's faces lie in
    /// several planes, and for a net unless the call `promotes` one to its plane.
    pub(super) fn read_flat(
        body: &Brep,
        sides: &'a [Vec<FaceId>; 2],
        promotes: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<[Self; 2]>, BetweenError> {
        let mut all = BTreeMap::new();
        for &face in sides.iter().flatten() {
            let f = body.face(face).ok_or(BetweenError::NoFace { face })?;
            if !promotes && matches!(f.surface(), Surface::Nurbs(_)) {
                return Ok(None);
            }
            let Some(at) = flat_form(body, f, budget, stop)? else {
                return Ok(None);
            };
            all.insert(face, at);
        }
        let read = |faces: &'a [FaceId]| -> Result<Option<Self>, BetweenError> {
            let mut first: Option<(Kind, RegionId)> = None;
            for &face in faces {
                let &(at, n) = all.get(&face).ok_or(BetweenError::NoFace { face })?;
                let (front, solid) = material(body, face).ok_or(BetweenError::NotSolid { face })?;
                let out = if front { -n } else { n };
                let kind = Kind::Flat { at, out };
                match &first {
                    None => first = Some((kind, solid)),
                    Some((wall, _)) if !wall.holds(body, face, &kind) => return Ok(None),
                    Some((_, one)) if *one != solid => return Err(BetweenError::TwoSolids),
                    Some(_) => {}
                }
            }
            Ok(first.map(|(kind, solid)| Self { faces, kind, solid }))
        };
        let [a, b] = sides;
        Ok(read(a)?.zip(read(b)?).map(|(a, b)| [a, b]))
    }

    /// What it is square to the axes.
    pub(super) fn shape(&self) -> Shape {
        match &self.kind {
            Kind::Round(cylinder) => Shape::Round(cylinder.radius().mm()),
            Kind::Flat { .. } => Shape::Flat,
        }
    }

    /// A point of a flat wall and the direction out of its material.
    pub(super) const fn flat(&self) -> Option<(Point3, Vec3)> {
        match self.kind {
            Kind::Flat { at, out } => Some((at, out)),
            Kind::Round(_) => None,
        }
    }

    /// Whether `other`, a face of `body`, lies on this wall's own surface.
    pub(super) fn holds(&self, body: &Brep, other: FaceId) -> bool {
        kind(body, other).is_ok_and(|(k, _)| self.kind.holds(body, other, &k))
    }

    /// The refusal of its first face as a wall.
    pub(super) fn refused(&self) -> BetweenError {
        self.faces
            .first()
            .map_or(BetweenError::NoFaces, |&face| BetweenError::Wall { face })
    }

    /// How it stands, as its faces are stored.
    pub(super) fn stands(
        &self,
        body: &Brep,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Stands, BetweenError> {
        if self.shape() != Shape::Flat {
            return axes(body, self.faces, budget, stop).map(Stands::Along);
        }
        let mut seen = BTreeSet::new();
        let outs = self.faces.iter().filter_map(|&f| match kind(body, f) {
            Ok((Kind::Flat { out, .. }, _)) => Some(out),
            _ => None,
        });
        let new = |v: &Vec3| seen.insert([v.x, v.y, v.z].map(f64::to_bits));
        Ok(Stands::Facing(outs.filter(new).collect()))
    }

    /// The wall over `strip` ([`Read`]), without the edges it only shares with the
    /// `other_wall` it touches.
    pub(super) fn over(
        &self,
        floors: &mut Floors<'_>,
        (strip, other_wall): (&Strip, &[FaceId]),
        ground: &Ground,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Read, BetweenError> {
        let (body, seat) = (floors.body, floors.seat);
        let zone = body.resolution().zone().mm();
        let mut out = Read {
            rims: Vec::new(),
            beside: Vec::new(),
            cuts: Vec::new(),
        };
        let mut seen = BTreeSet::new();
        // whether a face across an edge is this wall's own surface, read once for all of them
        let mut told = BTreeMap::new();
        for &face in self.faces {
            let Some(f) = body.face(face) else { continue };
            for edge in f.uses().map(scx_brep::Use::edge) {
                Work { budget, stop }.pay(1)?;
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
                let known = scx_brep::need::reach(edge.accuracy(), body.resolution());
                let on = strip.points(
                    seat,
                    [interval.mid(), lo, hi].map(|t| curve.point(t)),
                    known,
                );
                if let (Some(across), Some((level, span))) =
                    (other, rim(&edge, seat, strip, zone * STRAY))
                {
                    // beside a flat wall such a plane is a chamfer, or a top that slants away
                    // from a level edge: the wall ends flat there as a boss does
                    let lid = if strip.shape != Shape::Flat
                        && floors.tilted(across, &mut Work { budget, stop })?
                    {
                        let mut work = Work { budget, stop };
                        Lid::read(body, seat, ground, (edge.id(), across), &on, &mut work)?
                    } else {
                        None
                    };
                    let rim = Rim {
                        edge: edge.id(),
                        across,
                        height: level.mid(),
                        level,
                        on,
                        lid,
                        span,
                    };
                    if strip.length(rim.within(strip)) > zone {
                        out.rims.push(rim);
                    }
                    continue;
                }
                // what a union left of the touch itself: edges of the two walls and of the level
                // tops and floors they end on. Whatever else is there has a side that stands up,
                // and is in the way as elsewhere
                let mut of_touch = strip.through.is_some();
                for f in edge.fins().map(|x| x.face) {
                    of_touch = of_touch
                        && (self.faces.binary_search(&f).is_ok()
                            || other_wall.binary_search(&f).is_ok()
                            || floors.level(f, &mut Work { budget, stop })?.is_some());
                }
                if let Some(through) = strip.through
                    && of_touch
                {
                    let across = blocks::ends_along(curve, [lo, hi], seat.y, budget, stop)?;
                    let near = (curve.point(lo) - seat.at(strip.centre, 0.0)).dot(seat.x);
                    let within = |p: &Point3| in_touch(seat, through.half, *p);
                    if near * strip.toward > 0.0 && across.is_some_and(|e| e.iter().all(within)) {
                        continue;
                    }
                }
                // the strip is the part of the circle past the chord between its contacts, and of
                // a flat wall the one between them
                let (n, [least, most]) = strip.beyond(zone);
                let n3 = seat.x * n.x + seat.y * n.y;
                let centre = seat.at(strip.centre, 0.0);
                let [from, to] = blocks::ends_along(curve, [lo, hi], n3, budget, stop)?
                    .ok_or_else(|| BetweenError::WallCut { edge: edge.id() })?
                    .map(|p| (p - centre).dot(n3));
                let (from, to) = (from.min(to), from.max(to));
                if to < least || from > most {
                    continue;
                }
                let along = blocks::ends_along(curve, [lo, hi], seat.z, budget, stop)?
                    .ok_or_else(|| BetweenError::WallCut { edge: edge.id() })?
                    .map(|p| seat.height(p));
                if let Some(g) = other
                    && let Entry::Vacant(told) = told.entry(g)
                {
                    outlines_paid(body, &[g], budget, stop)?;
                    told.insert(self.holds(body, g));
                }
                let own = |g: FaceId| told.get(&g) == Some(&true);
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
                // how far it runs across a touch
                let across_touch = if strip.through.is_some() {
                    blocks::ends_along(curve, [lo, hi], seat.y, budget, stop)?
                } else {
                    None
                };
                if let Some(across) = other.filter(|&g| !own(g))
                    && !upright
                    && graph
                    && let Some(lid) = Lid::read(
                        body,
                        seat,
                        ground,
                        (edge.id(), across),
                        &on,
                        &mut Work { budget, stop },
                    )?
                {
                    let rim = Rim {
                        edge: edge.id(),
                        across,
                        height: lid.height(ground.middle),
                        level: Ivl::whole(),
                        on,
                        lid: Some(lid),
                        span: match strip.shape {
                            Shape::Round(_) => {
                                turned([start, strip.along(seat, curve.point(interval.mid())), end])
                            }
                            Shape::Flat => [start.min(end), (end - start).abs()],
                        },
                    };
                    if strip.length(rim.within(strip)) > zone {
                        let in_touch = strip.through.is_some_and(|through| {
                            across_touch.is_some_and(|e: [Point3; 2]| {
                                e.iter().all(|p| in_touch(seat, through.half, *p))
                            })
                        });
                        if in_touch {
                            out.beside.push(rim);
                        } else {
                            out.rims.push(rim);
                        }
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

    /// The face of this wall the contact line at `contact` starts on at the filling's `lower`
    /// end ([`first_face`]), whichever faces the wall is parted into.
    pub(super) fn face_at(
        &self,
        body: &Brep,
        seat: &Seat,
        (contact, lower): (Point2, &Level),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<FaceId, BetweenError> {
        let from = (lower.lid.as_ref()).map_or(lower.height, |lid| lid.height(contact));
        let above = from + body.resolution().zone().mm() * LEAST_ZONES;
        let line = [from, above].map(|h| seat.at(contact, h));
        first_face(body, self.faces, line, budget, stop)
    }

    /// Its first face.
    pub(super) fn first(&self) -> FaceId {
        let first = self.faces.first().copied();
        first.unwrap_or_else(|| unreachable!("a side has a face"))
    }
}

/// The axes the round `faces` of one wall are stored with, each once, the first face's first,
/// with the stretch of each the wall stands over.
pub(super) fn axes(
    body: &Brep,
    faces: &[FaceId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Axis>, BetweenError> {
    let zone = Ivl::from(body.resolution().zone().mm());
    let mut seen = BTreeSet::new();
    let mut out = Vec::new();
    for f in faces.iter().filter_map(|&f| body.face(f)) {
        let frame = match f.surface() {
            Surface::Cylinder(c) => c.frame(),
            Surface::Cone(c) => c.frame(),
            _ => continue,
        };
        let (origin, z) = (frame.origin(), Vec3::from(frame.z()));
        if !seen.insert([origin.x, origin.y, origin.z, z.x, z.y, z.z].map(f64::to_bits)) {
            continue;
        }
        let along = enclosed(z);
        let mut stations = [f64::INFINITY, f64::NEG_INFINITY];
        // the height of a cylinder or a cone has no extreme inside a face, only on its edges
        for p in ends_along(body, faces, z, budget, stop)? {
            let s = ivl_dot(&between(origin, p), &along) / ivl_dot(&along, &along);
            stations = [
                stations[0].min((s - zone).lo),
                stations[1].max((s + zone).hi),
            ];
        }
        out.push(Axis {
            origin,
            z,
            stations,
        });
    }
    Ok(out)
}

/// The points of the edges of `faces` farthest along `z`, both ways.
fn ends_along(
    body: &Brep,
    faces: &[FaceId],
    z: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Point3>, BetweenError> {
    let mut out = Vec::new();
    for f in faces.iter().filter_map(|&f| body.face(f)) {
        for edge in f.uses().map(scx_brep::Use::edge) {
            Work { budget, stop }.pay(1)?;
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                out.push(edge.start().point());
                continue;
            };
            out.extend(
                blocks::ends_along(curve, [interval.min(), interval.max()], z, budget, stop)?
                    .ok_or_else(|| BetweenError::WallCut { edge: edge.id() })?,
            );
        }
    }
    Ok(out)
}

/// The face of `faces`, those of one wall, that a contact line starts on at `start` and runs on
/// along: of the faces that reach the start to a zone, the one nearest to `above`, a point of
/// the line farther up. So an edge at the start itself, which may lie a zone off it, is passed,
/// and a face that starts above the start is not taken, however near it is.
pub(super) fn first_face(
    body: &Brep,
    faces: &[FaceId],
    [start, above]: [Point3; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<FaceId, BetweenError> {
    if let [one] = faces {
        return Ok(*one);
    }
    let mut nearest = |of: &[FaceId], p: Point3| {
        closest_to_point(body, of, &[], p, budget, stop)
            .map_err(|e| match e.kind() {
                ErrorKind::Cancelled => BetweenError::Stopped,
                ErrorKind::Exhausted => BetweenError::Exhausted(Exhausted {
                    limit: budget.limit(),
                }),
                _ => BetweenError::Definition,
            })?
            .ok_or(BetweenError::Definition)
    };
    let start = nearest(faces, start)?.point;
    let mut reach = Vec::with_capacity(faces.len());
    for face in faces {
        if nearest(&[*face], start)?.distance <= body.resolution().zone() {
            reach.push(*face);
        }
    }
    match nearest(&reach, above)?.member {
        Entity::Face(face) => Ok(face),
        _ => Err(BetweenError::Definition),
    }
}

/// No point of `faces` lies farther from `at`: read at the corners of their boxes, since a round
/// edge has one vertex, which may lie at `at` itself.
pub(super) fn extent(body: &Brep, faces: &[FaceId], at: Point3) -> f64 {
    let boxes = faces.iter().map(|&f| body.face(f)?.bounding_box());
    boxes
        .map(|b| {
            let (lo, hi) = b.map(|b| (b.min() - at, b.max() - at))?;
            let far = |a: f64, b: f64| a.abs().max(b.abs());
            Some(Vec3::new(far(lo.x, hi.x), far(lo.y, hi.y), far(lo.z, hi.z)).length())
        })
        .try_fold(0.0, |most: f64, far| far.map(|far| most.max(far)))
        .unwrap_or(f64::INFINITY)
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

/// The most a flat wall leaves the plane along the other's axis that it is read as ([`seat`]),
/// over both walls: it may lean by a rounding. Nothing for two round walls. Or why two walls, one
/// of them flat, leave no ball to roll along an axis: both are flat, or the flat one leans to the
/// other's axis by more than [`STRAY`] of the resolution over the walls.
pub(super) fn faces_an_axis(body: &Brep, walls: [&Wall<'_>; 2]) -> Result<f64, BetweenError> {
    let tol = body.resolution().zone().mm() * STRAY;
    let [a, b] = walls;
    for (wall, other) in [(a, b), (b, a)] {
        let Kind::Flat { out, .. } = wall.kind else {
            continue;
        };
        let Kind::Round(c) = &other.kind else {
            return Err(wall.refused());
        };
        let far = [wall, other].map(|w| extent(body, w.faces, c.frame().origin()));
        let (zero, z) = (Point3::new(0.0, 0.0, 0.0), c.frame().z());
        let lean = lid::along(out, zero, Point3::new(z.x, z.y, z.z)).mag();
        let drift = lean * (far[0] + far[1]);
        if drift > tol {
            return Err(wall.refused());
        }
        return Ok(drift);
    }
    Ok(0.0)
}

/// How far the point `from` stands in front of the plane through `at` with the normal `out`,
/// square to the axis `z`, and the unit way out of the plane there: where the plane cuts the
/// section at `from`. A plane that leans to the axis is met there whichever of its points `at`
/// is. `None` for a plane square to the axis.
pub(super) fn in_section(from: Point3, z: Vec3, (at, out): (Point3, Vec3)) -> Option<(f64, Vec3)> {
    let (_, way) = (out - z * out.dot(z)).length_and_unit()?;
    let across = ivl_cross(&enclosed(z), &enclosed(out));
    let share = ivl_length(&across) / ivl_length(&enclosed(z));
    let off = lid::along(out, at, from) / share;
    off.mid().is_finite().then(|| (off.mid(), way.into()))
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
        let (d, out) = in_section(origin, z, (at, out))?;
        Some((origin, z, out, d))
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

/// Whether `p` lies within `half` across the line two walls touch in.
fn in_touch(seat: &Seat, half: f64, p: Point3) -> bool {
    (p - seat.origin).dot(seat.y).abs() <= half
}

/// `strips` of two walls that touch, `gap` apart, with the filling passing the touch
/// ([`Through`]) as deep behind it as it may ([`Strip::leaves`]), or why it does not: the walls
/// are too flat there for the resolution `zone`, or one of the edges they `share` lies beyond the
/// touch.
pub(super) fn through_touch(
    body: &Brep,
    seat: &Seat,
    mut strips: [Strip; 2],
    (gap, share): (f64, &[EdgeId]),
    zone: f64,
) -> Result<[Strip; 2], BetweenError> {
    let least = LEAST_ZONES * zone;
    // the walls stand `gap + y^2 (1 / R1 + 1 / R2) / 2` apart, `y` across from the touch
    let bend: f64 = strips.iter().map(|s| 0.5 / s.shape.radius()).sum();
    let half = ((least - gap).max(0.0) / bend).sqrt();
    for strip in &mut strips {
        let [least_turn, turn] = strip
            .leaves(least, half + zone)
            .ok_or(BetweenError::WallsCross)?;
        strip.through = Some(Through {
            turn,
            least_turn,
            half,
        });
    }
    let passed = |edge: &Edge<'_>| {
        let ends = [edge.start().point(), edge.end().point()];
        let within = |p: &Point3| in_touch(seat, half, *p);
        let line = matches!(
            edge.shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        );
        line && ends.iter().all(within)
    };
    match share
        .iter()
        .find(|&&e| !body.edge(e).is_some_and(|e| passed(&e)))
    {
        Some(&edge) => Err(BetweenError::SharedEdge { edge }),
        None => Ok(strips),
    }
}

/// How a wall stands, as its faces are stored, to tell the side a point is on.
pub(super) enum Stands {
    /// Round, about these axes ([`Wall::axes`]).
    Along(Vec<Axis>),
    /// Flat, facing these ways out of the material.
    Facing(Vec<Vec3>),
}

/// Whether `near` is in front of the plane through both walls' axes ([`in_front`]), or of the
/// plane through the one axis and square to the flat wall, the side of `z x (B - A)` with `z`
/// that axis; `None` where that is not proved.
pub(super) fn is_in_front(
    walls: &[Stands; 2],
    near: Point3,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, BetweenError> {
    // the way from A to B, against the flat wall's own where that is B
    let (axes, outs, way) = match walls {
        [Stands::Along(a), Stands::Along(b)] => return in_front([a, b], near, zone, budget, stop),
        [Stands::Along(axes), Stands::Facing(outs)] => (axes, outs, -1.0),
        [Stands::Facing(outs), Stands::Along(axes)] => (axes, outs, 1.0),
        [Stands::Facing(_), Stands::Facing(_)] => return Ok(None),
    };
    let mut told = None;
    for axis in axes {
        for &out in outs {
            stop.check()?;
            budget.charge(1).map_err(BetweenError::Exhausted)?;
            let turned = axes.first().is_some_and(|lead| lead.z.dot(axis.z) < 0.0);
            let normal = ivl_cross(&enclosed(axis.z), &enclosed(out * way));
            let off = ivl_dot(&between(axis.origin, near), &normal);
            let bar = Ivl::from(zone) * ivl_length(&normal);
            let here = (off.mig() > bar.hi).then_some((off.lo > 0.0) != turned);
            if here.is_none() || told.is_some_and(|t| Some(t) != here) {
                return Ok(None);
            }
            told = here;
        }
    }
    Ok(told)
}

/// One axis of a wall: a cylinder's or a cone's of its faces, and the stretch of it the wall stands over.
#[derive(Debug, Clone, Copy)]
pub(super) struct Axis {
    origin: Point3,
    z: Vec3,
    /// The wall's lowest and highest station, in lengths of `z` from `origin`, rounded outward
    /// and out by the zone the wall's edges are held to.
    stations: [f64; 2],
}

impl Axis {
    /// The side of the plane along this axis and across to the axis `other` that `near` is on:
    /// whether it is that of `z x (other - self)`; `None` unless it is proved to lie farther
    /// than `zone` from that plane, on one side, at every station of the wall.
    ///
    /// For axes that lean the plane turns with the station it is read at, so it is read where
    /// the wall is, not at the stored origins, which may lie anywhere on their lines. With `D`
    /// the way from the station at `s` square to the other axis, `n = z x D = z x (B - A) -
    /// t (z x w)`, where `t` is the other axis's own station there. `t` is linear in `s`, so
    /// `(near - A) . n` is too, and `zone |n|` is convex: what holds on one side at both ends
    /// holds between them.
    fn side(&self, other: &Self, near: Point3, zone: f64) -> Option<bool> {
        let (z, w) = (enclosed(self.z), enclosed(other.z));
        let across = between(self.origin, other.origin);
        let (level, lean) = (ivl_cross(&z, &across), ivl_cross(&z, &w));
        let to = between(self.origin, near);
        let at = |s: f64| {
            let t = (ivl_dot(&across, &w) - Ivl::from(s) * ivl_dot(&z, &w)) / ivl_dot(&w, &w);
            let ([a, b, c], [i, j, k]) = (level, lean);
            let n = [a - i * t, b - j * t, c - k * t];
            let (off, bar) = (ivl_dot(&to, &n), Ivl::from(zone) * ivl_length(&n));
            (off.mig() > bar.hi).then_some(off.lo > 0.0)
        };
        let [low, high] = self.stations.map(at);
        low.filter(|_| low == high)
    }
}

pub(super) fn enclosed(v: Vec3) -> [Ivl; 3] {
    [v.x, v.y, v.z].map(Ivl::from)
}

/// The way from `p` to `q`, enclosed.
pub(super) fn between(p: Point3, q: Point3) -> [Ivl; 3] {
    [
        Ivl::difference(q.x, p.x),
        Ivl::difference(q.y, p.y),
        Ivl::difference(q.z, p.z),
    ]
}

/// Whether `near` is in front of the plane through the axes of two walls, the side of
/// `z x (B - A)` with `z` the first one's axis; `None` where that is not proved
/// ([`Axis::side`]).
///
/// It is read from each wall and from every axis its faces are stored with, over all its
/// height, and all must tell the same side. So the answer depends neither on which wall is
/// named first, nor on which face of a wall comes first, nor on where along its line an axis
/// is stored, also for axes that lean by the little [`seat`] lets pass.
pub(super) fn in_front(
    [a, b]: [&[Axis]; 2],
    near: Point3,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, BetweenError> {
    let mut told = None;
    for one in a {
        for two in b {
            stop.check()?;
            budget.charge(1).map_err(BetweenError::Exhausted)?;
            let along = one.z.dot(two.z) > 0.0;
            let first = one.side(two, near, zone);
            // from the second wall the first lies the other way: with axes that run alike its
            // front is the first's back
            let second = two.side(one, near, zone).map(|s| s != along);
            // the front is the first axis's: another of its wall may run the other way
            let turned = a.first().is_some_and(|lead| lead.z.dot(one.z) < 0.0);
            let here = first.filter(|_| first == second).map(|s| s != turned);
            if here.is_none() || told.is_some_and(|t| Some(t) != here) {
                return Ok(None);
            }
            told = here;
        }
    }
    Ok(told)
}

impl Strip {
    /// The least and the greatest angle at which the filling may leave this wall beside a touch
    /// ([`Through`]). At the least it runs `least` deep, and leaves the wall `half` across from
    /// the touch or farther. At the greatest it runs a hundredth of the radius into the wall,
    /// but leaves it nearer to the touch than to the contacts; on a flat wall that may be no more
    /// than the least. `None` where the least is over three quarters of the way to the nearer
    /// contact.
    fn leaves(&self, least: f64, half: f64) -> Option<[f64; 2]> {
        let turns = self.contacts.map(|p| {
            let d = p - self.centre;
            fmath::atan2(d.y.abs(), d.x * self.toward)
        });
        let contact = turns[0].min(turns[1]);
        let near = self
            .turn_of(least)
            .max(fmath::asin((half / self.shape.radius()).min(1.0)));
        let far = (contact / 4.0).min(self.turn_of(0.01 * self.shape.radius()));
        (near <= contact * 0.75).then_some([near, far.max(near)])
    }

    /// The angle either way of the touch between whose ends a straight line runs `depth` under
    /// the wall: `2 R sin^2(t / 2) = depth`.
    fn turn_of(&self, depth: f64) -> f64 {
        2.0 * fmath::asin((depth / (2.0 * self.shape.radius())).sqrt().min(1.0))
    }

    /// This strip with the filling no more than `depth` under the wall behind a touch, but as
    /// deep as it must be ([`Through::least_turn`]).
    pub(super) fn no_deeper(mut self, depth: f64) -> Self {
        let turn = self.turn_of(depth);
        if let Some(through) = &mut self.through {
            through.turn = through.turn.min(turn).max(through.least_turn);
        }
        self
    }

    /// Where the filling leaves this wall and meets it again, front to behind on the first wall
    /// and behind to front on the second.
    fn passes(&self, turn: f64) -> [Point2; 2] {
        let off =
            Vec2::new(fmath::cos(turn), fmath::sin(turn)) * (self.shape.radius() * self.toward);
        [self.centre + off, self.centre + Vec2::new(off.x, -off.y)]
    }

    /// The part of the filling under this wall behind a touch, `None` where the walls stand
    /// apart.
    pub(super) fn behind(&self) -> Option<Behind> {
        let turn = self.through?.turn;
        let [leaves, meets] = self.passes(turn);
        let half = fmath::sin(turn / 2.0);
        Some(Behind {
            outline: vec![
                Segment::arc(self.centre, meets, leaves, Sense::Forward),
                Segment::line(leaves, meets),
            ],
            depth: 2.0 * self.shape.radius() * half * half,
        })
    }

    /// The filling's side on this wall, counter-clockwise about the filling: along the circle or
    /// the flat wall, and past a touch straight through the material behind it.
    pub(super) fn outline(&self) -> Vec<Segment> {
        let arc = |s: Point2, e: Point2| match self.shape {
            Shape::Round(_) => Segment::arc(self.centre, s, e, Sense::Reversed),
            Shape::Flat => Segment::line(s, e),
        };
        let [front, behind] = self.contacts;
        let (from, to) = if self.toward > 0.0 {
            (front, behind)
        } else {
            (behind, front)
        };
        let Some(Through { turn, .. }) = self.through else {
            return vec![arc(from, to)];
        };
        let [leaves, meets] = self.passes(turn);
        vec![
            arc(from, leaves),
            Segment::line(leaves, meets),
            arc(meets, to),
        ]
    }

    /// How much of the strip may have no rim: where walls that touch cross by a hair, one has no
    /// end of its own between the lines they cross in.
    pub(super) fn unrimmed(&self, zone: f64) -> f64 {
        self.through.map_or(0.0, |t| 2.0 * (t.half + zone))
    }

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

    /// Those of the three points of an edge that lie within the strip, or the first where none
    /// does, each known to `known`.
    fn points(&self, seat: &Seat, points: [Point3; 3], known: f64) -> Vec<(Point3, f64)> {
        let [from, over] = self.span();
        let within = |p: &Point3| (0.0..=over).contains(&self.turn(from, self.along(seat, *p)));
        let [first, _, _] = points;
        let mut out: Vec<_> = points.into_iter().filter(within).collect();
        if out.is_empty() {
            out.push(first);
        }
        out.into_iter().map(|p| (p, known)).collect()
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

    /// How far `p` of the seat's plane lies out of the wall's material.
    pub(super) fn before(&self, p: Point2) -> f64 {
        match self.shape {
            Shape::Round(radius) => (p - self.centre).length() - radius,
            Shape::Flat => (p.x - self.centre.x) * self.toward,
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

/// `edge` as an arc of the strip's circle, or a line of its flat wall, square to the axes within
/// `tol`: its height, and where it starts along the wall and how far it goes.
pub(super) fn rim(
    edge: &Edge<'_>,
    seat: &Seat,
    strip: &Strip,
    tol: f64,
) -> Option<(Ivl, [f64; 2])> {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let (circle, wide) = match (curve, strip.shape) {
        (Curve::Circle(circle), Shape::Round(wide)) => (circle, wide),
        (Curve::Line(line), Shape::Flat) => {
            let ends = [interval.min(), interval.max()].map(|t| line.point(t));
            let [low, high] = ends.map(|p| seat.height(p));
            let [from, to] = ends.map(|p| strip.along(seat, p));
            let [_, _, up] = seat.axes();
            let [one, two] = ends.map(|p| ivl_dot(&between(seat.origin, p), &up));
            return ((high - low).abs() <= tol)
                .then(|| (one.hull(two), [from.min(to), (to - from).abs()]));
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
    let [_, _, up] = seat.axes();
    Some((
        ivl_dot(&between(seat.origin, circle.frame().origin()), &up),
        [
            fmath::atan2(from.dot(seat.y), from.dot(seat.x)),
            interval.length().min(TAU),
        ],
    ))
}

impl Rim {
    /// Whether the arc passes the angle `at`.
    pub(super) fn covers(&self, at: f64) -> bool {
        let to = turn(self.span[0], at);
        // an arc that ends at the angle may start a rounding past it
        to <= self.span[1] + 1e-12 || to >= TAU - 1e-12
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
    pub(super) fn sort(&mut self) {
        self.rims
            .sort_by(|a, b| a.height.total_cmp(&b.height).then(a.edge.cmp(&b.edge)));
    }

    /// The rims, lowest first.
    pub(super) fn rims(&self) -> &[Rim] {
        &self.rims
    }

    /// The stretches of height over which the wall stands across the whole strip, as its rims
    /// pair up from the lowest. Rims of one height within `zone` count once.
    pub(super) fn stretches(&self, zone: f64) -> Vec<[f64; 2]> {
        let mut heights: Vec<f64> = Vec::new();
        for r in &self.rims {
            if heights.last().is_none_or(|h| r.height - h > zone) {
                heights.push(r.height);
            }
        }
        heights.as_chunks::<2>().0.to_vec()
    }

    /// The first edge that reaches into the strip over `heights`, as the refusal it is.
    pub(super) fn cut_over(&self, heights: [f64; 2], zone: f64) -> Option<BetweenError> {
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
    pub(super) fn end(
        &self,
        floors: &mut Floors<'_>,
        (height, upper): (f64, bool),
        zone: f64,
        work: &mut Work<'_>,
    ) -> Result<Option<End>, BetweenError> {
        let mut out = None;
        let mut floor = None;
        for r in &self.rims {
            work.pay(1)?;
            if (r.height - height).abs() > zone {
                continue;
            }
            let flat = match &r.lid {
                Some(lid) => Some(lid.faces_up),
                None => floors.level(r.across, work)?,
            };
            // a floor faces into the gap's height, a boss's own end away from it
            let end = match flat {
                Some(up) if up != upper => End::Floor,
                Some(_) => End::Cap,
                // a rounded, chamfered or domed rim of the boss: it ends flat there
                None if draws_in(floors.body, r, floors.seat, upper) => End::Cap,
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
    let edge = body.edge(r.edge);
    // the wall's own face there
    let wall = edge.and_then(|e| e.fins().map(|x| x.face).find(|f| *f != r.across));
    let leaves = match edge.map(Edge::shape) {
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
        }) => match wall.and_then(|f| kind(body, f).ok()) {
            Some((Kind::Flat { out, .. }, _)) => {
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

/// Which faces of a body are planes square to the axes of one seat, each read once however many
/// edges and ends ask for it.
pub(super) struct Floors<'a> {
    body: &'a Brep,
    seat: &'a Seat,
    told: BTreeMap<FaceId, Option<bool>>,
}

impl<'a> Floors<'a> {
    pub(super) const fn new(body: &'a Brep, seat: &'a Seat) -> Self {
        Self {
            body,
            seat,
            told: BTreeMap::new(),
        }
    }

    /// The body they are of.
    pub(super) const fn body(&self) -> &'a Brep {
        self.body
    }

    /// Whether `face`, a plane square to the axes, faces up along them (away from its material);
    /// `None` for any other face, and for one that leans by more than the zone over its reach from
    /// the axis: a bound over the boxes of its whole boundary, which a long round edge may be
    /// farthest out on between its ends. The first reading of a plane pays for every edge, and for
    /// the spans of each block of one, before it is walked.
    pub(super) fn level(
        &mut self,
        face: FaceId,
        work: &mut Work<'_>,
    ) -> Result<Option<bool>, BetweenError> {
        if let Some(&told) = self.told.get(&face) {
            return Ok(told);
        }
        let told = self.read(face, work)?;
        self.told.insert(face, told);
        Ok(told)
    }

    /// Whether `face` is a plane that leans to the axes, over its extent.
    fn tilted(&mut self, face: FaceId, work: &mut Work<'_>) -> Result<bool, BetweenError> {
        let plane =
            (self.body.face(face)).is_some_and(|f| matches!(f.surface(), Surface::Plane(_)));
        Ok(plane && self.level(face, work)?.is_none())
    }

    fn read(&self, face: FaceId, work: &mut Work<'_>) -> Result<Option<bool>, BetweenError> {
        let Some(f) = self.body.face(face) else {
            return Ok(None);
        };
        let Surface::Plane(plane) = f.surface() else {
            return Ok(None);
        };
        let n = Vec3::from(plane.frame().z());
        let z = enclosed(self.seat.z);
        let out = |p: Point3<Ivl>| {
            let o = self.seat.origin;
            let from = [p.x - o.x.into(), p.y - o.y.into(), p.z - o.z.into()];
            let far = ivl_length(&ivl_cross(&from, &z)).hi;
            if far.is_nan() { f64::INFINITY } else { far }
        };
        let mut reach = 1.0_f64;
        for edge in f.uses().map(scx_brep::Use::edge) {
            if let EdgeShape::Curve { curve, interval } = edge.shape() {
                for [a, b] in blocks(curve, [interval.min(), interval.max()]) {
                    work.pay(price(curve, [a, b]))?;
                    reach = reach.max(out(curve.enclose_over(a, b)));
                }
            } else {
                work.pay(1)?;
                let p = edge.start().point();
                reach = reach.max(out(Point3::new(p.x.into(), p.y.into(), p.z.into())));
            }
        }
        // it lies along the rim's own circle, so what is left is its lean over its extent about the
        // axis, however far along that the seat's origin is
        let lean = ivl_length(&ivl_cross(&enclosed(n), &z));
        if (lean * Ivl::from(reach)).hi > self.body.resolution().zone().mm() {
            return Ok(None);
        }
        let up = n.dot(self.seat.z) > 0.0;
        Ok(material(self.body, face).map(|(front, _)| up != front))
    }
}

/// `reads` with a rim square to the axes read as the other wall's lid where the face across it
/// is on that lid: one ball about the first wall's axis that ends both.
pub(super) fn together(
    body: &Brep,
    seat: &Seat,
    ground: &Ground,
    [mut a, mut b]: [Read; 2],
) -> [Read; 2] {
    // where walls that touch cross by a hair, the end of the lower one also meets the other
    // wall, within the touch: that is no end of the other wall. Anything else there is
    let across = |r: &Read| r.rims.iter().map(|r| r.across).collect::<Vec<_>>();
    let [of_a, of_b] = [across(&a), across(&b)];
    for (read, other) in [(&mut a, of_b), (&mut b, of_a)] {
        let ends = |r: &Rim| other.contains(&r.across);
        let beside = core::mem::take(&mut read.beside);
        read.rims.extend(beside.into_iter().filter(|r| !ends(r)));
    }
    let lids = [&b, &a].map(|r| {
        r.rims
            .iter()
            .filter_map(|r| r.lid.clone())
            .collect::<Vec<_>>()
    });
    for (read, lids) in [&mut a, &mut b].into_iter().zip(lids) {
        for rim in read.rims.iter_mut().filter(|r| r.lid.is_none()) {
            for lid in &lids {
                if lid.has(seat, &rim.on) && lid.holds(body, rim.across, (seat, ground)) {
                    rim.height = lid.height(ground.middle);
                    rim.lid = Some(lid.at((rim.edge, rim.across)));
                    break;
                }
            }
        }
        read.sort();
    }
    [a, b]
}

/// The faces that draw in from the walls' rims at `height` ([`Level::drawn_in`]).
pub(super) fn drawn_in<const N: usize>(
    floors: &mut Floors<'_>,
    reads: [&Read; N],
    height: f64,
    work: &mut Work<'_>,
) -> Result<Vec<FaceId>, BetweenError> {
    let zone = floors.body.resolution().zone().mm();
    let across: BTreeSet<FaceId> = reads
        .iter()
        .flat_map(|r| &r.rims)
        .filter(|r| r.lid.is_none() && (r.height - height).abs() <= zone)
        .map(|r| r.across)
        .collect();
    let mut out = Vec::new();
    for f in across {
        if floors.level(f, work)?.is_none() {
            out.push(f);
        }
    }
    Ok(out)
}

/// The heights both walls stand over, and what closes each end.
pub(super) fn reach(
    floors: &mut Floors<'_>,
    reads: [&Read; 2],
    (strips, ground): (&[Strip; 2], &Ground),
    zone: f64,
    work: &mut Work<'_>,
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
    let least = LEAST_ZONES * zone;
    let fills = |[lo, hi]: &&[f64; 2]| common.len() > 1 || hi - lo > least;
    let Some(&heights) = common.first().filter(fills) else {
        // an edge that parts a wall is named before the walls are called apart
        let all = [f64::NEG_INFINITY, f64::INFINITY];
        return Err(reads
            .iter()
            .find_map(|r| r.cut_over(all, zone))
            .unwrap_or(BetweenError::Apart));
    };
    let window = lid::window(reads, heights, zone);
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
    let mut level = |height: f64, upper: bool| -> Result<Level, BetweenError> {
        let closing = lid::closing(reads, strips, ground, (height, upper), zone, work)?;
        let height = closing.height;
        let mut end = End::Cap;
        for r in reads {
            if r.end(floors, (height, upper), zone, work)? == Some(End::Floor) {
                end = End::Floor;
            }
        }
        let drawn_in = drawn_in(floors, reads, height, work)?;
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
    Ok(Reach {
        lower: level(lower, false)?,
        upper: level(upper, true)?,
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_boolean::{Tool, split_faces};
    use scx_brep::Document;
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_surface::Plane;

    use super::*;

    /// A wall parted at heights near the start, 10: just above it, a zone and a half, where the
    /// line starts below the edge; at it, or half a zone off, where it starts above; and at it
    /// and again just above, where it starts between the two.
    #[test]
    fn the_first_face_reaches_the_start_and_runs_on_from_it() {
        let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let unit = |x: f64, y: f64, z: f64| Vec3::new(x, y, z).normalized().unwrap();
        for (o, up, x) in [
            ([0.0; 3], unit(0.0, 0.0, 1.0), unit(1.0, 0.0, 0.0)),
            ([1e5, 0.0, 0.0], unit(1.0, 2.0, 2.0), unit(2.0, 1.0, -2.0)),
            ([0.0, -1e5, 0.0], unit(-3.0, 1.0, 0.5), unit(1.0, 3.0, 0.0)),
            ([0.0, 0.0, 1e5], unit(0.0, 1.0, 0.0), unit(1.0, 0.0, 1.0)),
        ] {
            let (up, x) = (Vec3::from(up), Vec3::from(x));
            let o = Point3::new(o[0], o[1], o[2]);
            let level = |z: f64| Frame::new(o + up * z, up, x).unwrap();
            let [r, h] = [15.0, 40.0].map(Length::from_mm);
            let whole = (scx_make::cylinder(&level(0.0), r, h, &mut cx).unwrap()).body;
            let zone = whole.resolution().zone().mm();
            let start = 10.0;
            for (cuts, first) in [
                (vec![1.5], 0),
                (vec![6.0], 0),
                (vec![0.0], 1),
                (vec![0.5], 1),
                (vec![-0.5], 1),
                (vec![0.0, 6.0], 1),
            ] {
                let walls = |b: &Brep| -> Vec<FaceId> {
                    b.faces()
                        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
                        .map(Face::id)
                        .collect()
                };
                let mut b = whole.clone();
                for z in &cuts {
                    let plane = Surface::Plane(Plane::new(level(start + z * zone)));
                    let tools = [Tool::Surface(&plane)];
                    b = split_faces(&b, &walls(&b), &tools, &mut cx).unwrap().body;
                }
                let faces = walls(&b);
                assert_eq!(faces.len(), cuts.len() + 1, "{cuts:?}");
                let line = [start, start + LEAST_ZONES * zone]
                    .map(|z| o + up * z + x * 12.0 + up.cross(x) * 9.0);
                let on = first_face(&b, &faces, line, &mut Budget::unlimited(), &stop).unwrap();
                // how many of the faces lie below it
                let foot = |f: FaceId| {
                    let uses = b.face(f).unwrap().uses();
                    uses.map(|u| (u.edge().start().point() - o).dot(up))
                        .fold(f64::INFINITY, f64::min)
                };
                let below = faces.iter().filter(|f| foot(**f) < foot(on)).count();
                assert_eq!(below, first, "{cuts:?} at {o:?}");
            }
        }
    }

    /// A flat side's second face, a disc whose one vertex lies where its plane is stored, on the
    /// first face's plane: it is of that plane only where it does not lean away from there.
    #[test]
    fn a_disc_is_not_told_flush_by_its_one_vertex() {
        let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        for (lean, one) in [(0.0, true), (1e-3, false), (1e-6, false)] {
            let out = Vec3::from(Vec3::new(-1.0, 0.0, lean).normalized().unwrap());
            let along = Vec3::from(Vec3::new(lean, 0.0, 1.0).normalized().unwrap());
            let vertex = Point3::new(25.0, 0.0, 23.0);
            let centre = vertex - along * 8.0;
            let frame = Frame::new(centre - out * 2.0, out, along).unwrap();
            let [r, h] = [8.0, 2.0].map(Length::from_mm);
            let pin = scx_make::cylinder(&frame, r, h, &mut cx).unwrap().body;
            let cap = |f: &Face<'_>| {
                kind(&pin, f.id()).is_ok_and(|(k, _)| match k {
                    Kind::Flat { out: n, .. } => n.dot(out) > 0.5,
                    Kind::Round(_) => false,
                })
            };
            let face = pin.faces().find(cap).unwrap();
            let start = face.uses().next().unwrap().edge().start().point();
            assert!((start - vertex).length() < 1e-9 && face.uses().count() == 1);
            let wall = Kind::Flat {
                at: Point3::new(25.0, 0.0, 0.0),
                out: Vec3::new(-1.0, 0.0, 0.0),
            };
            let of_cap = Kind::Flat { at: vertex, out };
            assert_eq!(wall.holds(&pin, face.id(), &of_cap), one, "{lean}");
        }
    }

    /// The flat wall `x = d + z 2^-34` before an axis up through the origin, and one that runs
    /// along it: the distance is the one at the axis's own origin, wherever on itself the plane is
    /// stored. The product with the way across alone read `d + h 2^-34`.
    #[test]
    fn where_a_plane_is_stored_on_itself_does_not_move_it() {
        let l = 1.0 / 17_179_869_184.0;
        for lean in [0.0, l, -l] {
            for d in [15.0 + 1.0 / 8192.0, 25.0] {
                for h in [0.0, 30.0, 65_536.0, 2_097_152.0, 1_099_511_627_776.0] {
                    for (h, up) in [(h, 1.0), (-h, 1.0), (h, -1.0), (-h, -1.0)] {
                        let at = Point3::new(d + lean * h, 0.0, h);
                        let out = Vec3::new(-1.0, 0.0, lean);
                        let (from, z) = (Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, up));
                        let (off, way) = in_section(from, z, (at, out)).unwrap();
                        assert!((off - d).abs() < 1e-12, "{off} for {d}, {lean}, {h}, {up}");
                        assert_eq!(way, Vec3::new(-1.0, 0.0, 0.0));
                    }
                }
            }
        }
    }

    /// Two planes with one stored normal, `(-8, -15, 0) / 17` rounded, the second's origin
    /// 17 2^38 along the first: as stored they lie 3.05e-5 apart, which the rounded product read as
    /// nothing. Far along an exact direction they are one.
    #[test]
    fn two_planes_stored_far_apart_are_compared_exactly() {
        let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let one = Length::from_mm(1.0);
        let pin = scx_make::cylinder(&Frame::WORLD, one, one, &mut cx).unwrap();
        let face = pin.body.faces().next().unwrap().id();
        let far = 274_877_906_944.0;
        let zero = Point3::new(0.0, 0.0, 0.0);
        for (out, to, same) in [
            ((-8.0 / 17.0, -15.0 / 17.0), (-15.0, 8.0), false),
            ((-1.0, 0.0), (0.0, 5.0), true),
        ] {
            let out = Vec3::new(out.0, out.1, 0.0);
            let to = Point3::new(to.0 * far, to.1 * far, 0.0);
            assert_eq!(
                (to - zero).dot(out),
                0.0,
                "the rounded product tells them apart"
            );
            let [wall, other] = [zero, to].map(|at| Kind::Flat { at, out });
            assert_eq!(wall.holds(&pin.body, face, &other), same, "{out:?}");
        }
    }

    /// Walls 40 apart from height 0 to 32 whose axes lean by 2^-34, the second's line being
    /// `y = z 2^-34`. Where along its line each origin is stored says nothing: a point the
    /// plane sweeps over between the walls' ends is on neither side, one past both is on its
    /// side, for either wall first and either way an axis runs.
    #[test]
    fn where_an_origin_is_stored_on_its_axis_does_not_pick_the_side() {
        // 2^-34
        let l = 1.0 / 17_179_869_184.0;
        let zone = 1e-5;
        let axis = |x: f64, lean: f64, h: f64, way: f64| {
            let ends = [-h * way, (32.0 - h) * way];
            Axis {
                origin: Point3::new(x, h * lean, h),
                z: Vec3::new(0.0, lean, 1.0) * way,
                stations: [ends[0].min(ends[1]), ends[0].max(ends[1])],
            }
        };
        let told = |a: &[Axis], b: &[Axis], y: f64| {
            let near = Point3::new(1_048_576.0, y, 16.0);
            in_front([a, b], near, zone, &mut Budget::unlimited(), &Stop::new()).unwrap()
        };
        // at the point the plane runs from y = 0 to 2^-34 32 2^20 / 40 = 4.88e-5
        for (y, front) in [
            (1.0 / 65_536.0, None),
            (1.0 / 16_384.0, Some(true)),
            (-1.0 / 65_536.0, Some(false)),
        ] {
            for (h, k) in [(0.0, 0.0), (32.0, 32.0), (0.0, 32.0), (32.0, 0.0)] {
                for (up, vp) in [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)] {
                    let a = [axis(0.0, 0.0, h, up)];
                    let b = [axis(40.0, l, k, vp)];
                    // the front of the pair turns with the first axis and with the order
                    let what = format!("{y}, origins at {h} and {k}, ways {up} and {vp}");
                    let of_a = front.map(|f| f == (up > 0.0));
                    assert_eq!(told(&a, &b, y), of_a, "{what}");
                    let of_b = front.map(|f| f != (vp > 0.0));
                    assert_eq!(told(&b, &a, y), of_b, "{what}");
                    // a wall stored with several axes, whichever comes first
                    let split = [b[0], axis(40.0, l, 16.0, 1.0), axis(40.0, l, 32.0, -1.0)];
                    assert_eq!(told(&a, &split, y), of_a, "{what}");
                    assert_eq!(told(&split, &a, y), of_b, "{what}");
                }
            }
        }
    }
}
