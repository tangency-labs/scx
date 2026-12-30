// Written for solidcorex. Apache-2.0.
//! The flat faces a round of a concave straight edge can be carried on past (row `PT204`,
//! the pin's `blend::carried_face`, #3252): for an application that builds a round wider
//! than the flat face beside its edge (a boss's foot on a plate whose face turns into a
//! rounded corner within the round's width) by rounding the edge on the body with that face
//! carried on as a slab behind its plane, and keeping the material the round adds within the
//! face's outline.
//!
//! [`carried_faces`] decides where that construction gives the round the kernel would build
//! on an unbounded face, and measures the slab: the edge is a straight line between two
//! vertices, concave, a face of it is planar, and at each end of the edge a planar face
//! (other than the edge's own) ends the round: one whose plane holds the carried face's
//! normal and crosses the edge no flatter than [`LEAN`]. The slab is what lies behind the
//! face's plane between those two planes, so each of its ends lies in the plane of the face
//! that ends the round there and adds nothing the round could run into. A face square to the
//! edge is such a face for both faces of the edge, and the slab's outline is then a
//! rectangle; a face that leans (the edge ends on a sloped cut) is one for the face of the
//! edge whose normal its plane holds, and the outline's end follows its trace
//! ([`slab_outline`]). The directions are read at the edge's middle; the squareness is
//! compared at [`SQUARE`]. A face is planar as the pin reads it: a plane, or a NURBS surface
//! proved within the body's tolerance of one (its box's diagonal times 1e-9, at least 1e-9),
//! by [`scx_surface::recognize`]'s certificate (row `PF1058`).
//!
//! The slab behind one face can cut a bore through the edge's other face in two, and the round
//! may then fill the end past the slab as a pocket. A round between two planes adds material in
//! front of both, so an application asks whether what it added reaches into the space behind
//! the other plane ([`CarriedFace::behind_other`], the pin's #37295 and #38410, row `PF8062`),
//! and gives that face up where it does.
//!
//! Two reads serve the application after the round (row `PF1379`, the pin's ops
//! `plane_face_survives` and `rolled_off_other_face`, new at pin 303f928276): whether the
//! carried face survived in the result ([`plane_face_survives`]), and whether the round rolled
//! off the edge's other face onto a sharp edge of it ([`rolled_off_other_face`]). Both read
//! `&Brep` only; the composition (slab, union, round, cut, keep) stays the application's.

use scx_brep::{Brep, EdgeId, EdgeShape, Face, FaceId, FaceSide, VertexId};
use scx_curve::CurveError;
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::SurfaceError;

use crate::flat::{Halt, proved_plane};
use crate::plan::{Bend, Character, character};
use crate::query::outward;
use crate::{PlanError, TraceError};

/// How far from 0 the cosine between two directions may be for them to be square to each
/// other: the edge and the normal of a face it lies in, the carried face's normal and that
/// of a face whose plane holds it.
pub const SQUARE: f64 = 1e-9;

/// The least cosine between the edge and the normal of a face that ends the round: such a
/// face leans at most 60 degrees from square to the edge, so its trace in the carried face's
/// plane runs at most √3 along the edge for each unit across it.
pub const LEAN: f64 = 0.5;

/// Why [`carried_faces`], [`slab_outline`] or [`past_edge_outline`] gave no answer.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum CarryError {
    /// A radius or room not finite and positive, or a length, trace or reach not finite.
    Argument,
    /// The edge is not read: its convexity or its faces' normals at its middle.
    Read(PlanError),
    /// A face asked about is not in its body.
    NoFace(FaceId),
}

impl CarryError {
    /// What kind of failure.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Argument | Self::NoFace(_) => ErrorKind::Refused,
            Self::Read(e) => e.kind(),
        }
    }

    fn read(edge: EdgeId, cause: TraceError) -> Self {
        Self::Read(match cause {
            TraceError::Exhausted(x) => PlanError::Exhausted(x),
            TraceError::Stopped => PlanError::Stopped,
            cause => PlanError::Read { edge, cause },
        })
    }
}

impl core::fmt::Display for CarryError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Argument => write!(f, "a measure of the slab is not finite (or not positive)"),
            Self::Read(e) => write!(f, "the edge is not read: {e}"),
            Self::NoFace(_) => write!(f, "a face asked about is not in its body"),
        }
    }
}

/// A flat face of a concave straight edge and the slab that carries it on.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CarriedFace {
    /// The flat face.
    pub face: FaceId,
    /// The edge's start vertex: the origin of the slab's frame.
    pub origin: Point3,
    /// The unit direction of the edge, from its start to its end.
    pub along: Vec3,
    /// The unit direction in the face's plane square to the edge, with `along` × `across`
    /// the face's outward normal.
    pub across: Vec3,
    /// The slab's outline in (`along`, `across`) from `origin` ([`slab_outline`]): the edge
    /// from the first side to the second, `reach` to either side across it (less on a side
    /// where the ends' traces close on each other), each end along the trace of the face
    /// that ends the round there. A rectangle between square ends.
    pub outline: [[f64; 2]; 4],
    /// The edge's length: how far along it the slab's end lies from its start, on the edge's
    /// line.
    pub length: f64,
    /// How far along the edge the slab's start and its end run for each unit across it: the
    /// traces of the faces that end the round there, 0 for a face square to the edge.
    pub ends: [f64; 2],
    /// The slab's extent along the outward normal: from `-reach` to the face's plane.
    pub depth: [f64; 2],
    /// How far the slab reaches behind the plane and to either side of the edge, and how
    /// far to either side of the plane the face's outline is to be carried: four times the
    /// body's diagonal and the radius together, past everything the round can touch.
    pub reach: f64,
    /// Which way along `across` from the edge's line the other face's material stands, in
    /// the face's plane (`1.0` or `-1.0`): against the other face's outward normal, the edge
    /// being concave.
    pub other_side: f64,
    /// The other face's outward unit normal in the plane square to the edge, along `across`
    /// and along the carried face's normal, where that face is a plane that holds the edge.
    pub other: Option<[f64; 2]>,
    /// Whether the other face, a plane, runs on smoothly into a face that turns back behind its
    /// plane (a round of the wall's top edge), and where.
    pub other_turns: OtherTurns,
}

/// What is known of the faces that the other face of a carried-on edge runs on into smoothly
/// ([`CarriedFace::other_turns`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum OtherTurns {
    /// None of them turns back behind the plane where a round of the edge could reach it.
    No,
    /// One or more do. No part of them that is behind the plane lies nearer the edge's line than
    /// `from` (measured in the plane, away from the edge; at least 0), nor further than `deep`
    /// behind the plane. Both are proved bounds, not samples.
    Back {
        /// Where the first of them starts, at the least.
        from: f64,
        /// How far behind the plane the furthest of them reaches, at the most.
        deep: f64,
    },
    /// One of them could not be read, so where the body stands back is not known.
    Unread,
}

impl CarriedFace {
    /// The outline of the region past the edge's line on the other face's side of it, out
    /// to `room` from the line ([`past_edge_outline`]).
    ///
    /// # Errors
    ///
    /// As [`past_edge_outline`].
    pub fn past_edge(&self, room: f64) -> Result<[[f64; 2]; 4], CarryError> {
        past_edge_outline(self.length, self.ends, &self.outline, self.other_side, room)
    }

    /// The space behind the other face, as far as `room` from the edge's line, where that face
    /// is a plane ([`behind_other`]): a round of the edge adds no material there. It leaves out
    /// the corner that a round of that face's far edge took off. `None` where the other face is
    /// no plane, and where what it runs on into is not known ([`OtherTurns::Unread`]): no space
    /// is shown to be free of the round there.
    ///
    /// # Errors
    ///
    /// As [`behind_other`].
    pub fn behind_other(&self, room: f64) -> Result<Option<BehindOther>, CarryError> {
        let turns = match self.other_turns {
            OtherTurns::No => None,
            OtherTurns::Back { from, deep } => Some([from, deep]),
            OtherTurns::Unread => return Ok(None),
        };
        self.other
            .map(|other| {
                let frame = [self.along, self.across];
                behind_other(frame, self.length, other, turns, room)
            })
            .transpose()
    }
}

/// The space behind the other face of a carried-on edge ([`behind_other`]): `outline` in the
/// frame (`x`, `y`) from the edge's start, extruded along the edge (`x` × `y`) from
/// `along[0]` to `along[1]`.
#[derive(Debug, Clone, PartialEq)]
pub struct BehindOther {
    /// The frame's first unit direction: the carried face's `across`.
    pub x: Vec3,
    /// The frame's second unit direction: the carried face's normal.
    pub y: Vec3,
    /// The region's outline, counter-clockwise.
    pub outline: Vec<[f64; 2]>,
    /// Where the region starts and ends along the edge.
    pub along: [f64; 2],
}

/// How far behind the other face's plane [`behind_other`]'s space starts, per unit of `room`:
/// the pin's constant (`BEHIND`), so that the round's contact with the plane is not in it.
const BEHIND: f64 = 1e-5;

/// The space behind the plane of the edge's other face, a hair behind it and out to `room`:
/// `other` is that plane's outward normal ([`CarriedFace::other`]), `length` the edge's and
/// `[along, across]` the carried face's frame. A round of a concave edge between two planes
/// adds material in front of both, so none of it lies here. (The pin's
/// `carried_face::behind_other`.)
///
/// `turns` ([`OtherTurns::Back`]'s `from` and `deep`): from `turns[0]` off the edge's line on, the
/// body itself stands back from the plane by up to `turns[1]`, and a round that rolls onto the
/// face there rightly adds material behind the plane. From there on the space starts that much
/// deeper.
///
/// # Errors
///
/// [`CarryError::Argument`] for a `room` that is not finite and positive, another argument that
/// is not finite, or a negative one in `turns`.
pub fn behind_other(
    [along, across]: [Vec3; 2],
    length: f64,
    other: [f64; 2],
    turns: Option<[f64; 2]>,
    room: f64,
) -> Result<BehindOther, CarryError> {
    let finite = [length, room, other[0], other[1]]
        .iter()
        .chain(turns.iter().flatten())
        .chain(&[along.x, along.y, along.z, across.x, across.y, across.z])
        .all(|x| x.is_finite());
    if !(finite && room > 0.0 && turns.iter().flatten().all(|x| *x >= 0.0)) {
        return Err(CarryError::Argument);
    }
    let [u, w] = other;
    // the way off the edge along the other face, to the carried face's outward side
    let up = if u < 0.0 { -1.0 } else { 1.0 };
    // `back` behind the plane and `off` the edge's line, up the face
    let at = |back: f64, off: f64| {
        let side = off * up;
        [-back * u - side * w, -back * w + side * u]
    };
    let near = BEHIND * room;
    let far = near + room;
    let mut outline = vec![at(near, -room)];
    match turns.map(|[from, back]| (from - near, back + near)) {
        Some((from, back)) if from < room => {
            outline.push(at(near, from));
            if back < room {
                outline.extend([at(back, from), at(back, room), at(far, room)]);
            } else {
                outline.push(at(far, from));
            }
        }
        _ => outline.extend([at(near, room), at(far, room)]),
    }
    outline.push(at(far, -room));
    if up < 0.0 {
        // listed clockwise where the face runs up the other way
        outline.reverse();
    }
    Ok(BehindOther {
        x: across,
        y: along.cross(across),
        outline,
        along: [-room, length + room],
    })
}

/// The quadrilateral between a slab's two ends from `from` to `to` across the edge, in
/// (`along`, `across`) from the edge's start: the start's corner at `from`, the end's, the
/// end's at `to`, the start's. The start follows the trace `along = start · across` and the
/// end `along = length + end · across`.
fn band(length: f64, [start, end]: [f64; 2], from: f64, to: f64) -> [[f64; 2]; 4] {
    // between square ends (both traces 0) these are exactly 0 and `length`
    let first = |across: f64| 0.0 + start * across;
    let last = |across: f64| length + end * across;
    [
        [first(from), from],
        [last(from), from],
        [last(to), to],
        [first(to), to],
    ]
}

/// The outline of the slab that carries a face on past an edge of length `length`, in the
/// face's plane: (`along`, `across`) from the edge's start, as [`CarriedFace::outline`]
/// lists it (the start's side at `-across`, the end's, the end's at `+across`, the
/// start's). The slab's start follows the trace `along = start · across` of the face that
/// ends the round there and its end `along = length + end · across` (`start` and `end` are 0
/// for faces square to the edge), out to `reach` on either side.
///
/// Where the traces close on each other on a side they cross `length / |end - start|` from
/// the edge's line, and the slab has nothing past there. On that side it reaches half way
/// from `need` (how far from the edge's line the blend touches the face) to the crossing, so
/// it is past the blend's contact line and short of the crossing by as much. `None` where
/// the crossing is no further than `need`: the blend's contact line has no room between the
/// two faces.
///
/// # Errors
///
/// [`CarryError::Argument`] for an argument that is not finite.
pub fn slab_outline(
    length: f64,
    start: f64,
    end: f64,
    need: f64,
    reach: f64,
) -> Result<Option<[[f64; 2]; 4]>, CarryError> {
    if ![length, start, end, need, reach]
        .iter()
        .all(|x| x.is_finite())
    {
        return Err(CarryError::Argument);
    }
    let closing = end - start;
    // how far the slab reaches at -across and at +across
    let mut sides = [reach, reach];
    if closing != 0.0 {
        let crossing = length / closing.abs();
        if crossing <= need {
            return Ok(None);
        }
        let side = usize::from(closing < 0.0);
        if let Some(s) = sides.get_mut(side) {
            *s = reach.min(0.5 * (need + crossing));
        }
    }
    let [low, high] = sides;
    Ok(Some(band(length, [start, end], -low, high)))
}

/// The outline of the region past the edge's line on the other face's side of it, for a
/// slab of outline `outline` ([`slab_outline`]) on an edge of length `length` whose ends run
/// `ends` along the edge for each unit across it: between the slab's two ends, from the
/// edge's line out to `room`, or to where the slab stops if that is nearer, on the side
/// `other_side` (`1.0` or `-1.0` along `across`). In (`along`, `across`) from the edge's
/// start, as [`slab_outline`] lists it. What a blend adds over the other face lies here, not
/// over the carried face's outline.
///
/// # Errors
///
/// [`CarryError::Argument`] for a `room` that is not finite and positive, or another
/// argument that is not finite.
pub fn past_edge_outline(
    length: f64,
    ends: [f64; 2],
    outline: &[[f64; 2]; 4],
    other_side: f64,
    room: f64,
) -> Result<[[f64; 2]; 4], CarryError> {
    let finite = [length, ends[0], ends[1], other_side]
        .iter()
        .chain(outline.iter().flatten())
        .all(|x| x.is_finite());
    if !(finite && room.is_finite() && room > 0.0) {
        return Err(CarryError::Argument);
    }
    // the slab reaches from `low` (negative) to `high` across the edge
    let [[_, low], _, [_, high], _] = *outline;
    let (from, to) = if other_side > 0.0 {
        (0.0, room.min(high))
    } else {
        (-room.min(-low), 0.0)
    };
    Ok(band(length, ends, from, to))
}

/// How far along a trace runs for each unit across, for the planar face at the vertex `v`
/// that ends a round carried on past the face of normal `normal`: a face other than `own`
/// whose plane holds `normal` ([`SQUARE`]) and crosses the edge no flatter than [`LEAN`]; of
/// several, the nearest to square. A face square to the edge ([`SQUARE`]) has the trace 0
/// exactly, not its normal's rounding, so the slab between square ends is the rectangle to
/// the last bit. `None` without one.
fn end_trace(
    body: &Brep,
    v: VertexId,
    own: [FaceId; 2],
    frame: [Vec3; 3],
    (tol, budget, stop): (f64, &mut Budget, &Stop),
) -> Result<Option<f64>, CarryError> {
    let [along, across, normal] = frame;
    let Some(vx) = body.vertex(v) else {
        return Ok(None);
    };
    let mut faces: Vec<FaceId> = vx
        .edges()
        .flat_map(|e| e.fins().map(|fin| fin.face))
        .filter(|f| !own.contains(f))
        .collect();
    faces.sort_unstable();
    faces.dedup();
    let mut best: Option<f64> = None;
    for f in faces {
        let Some(n) = planar(body, f, tol, budget, stop)? else {
            continue;
        };
        let lean = n.dot(along);
        if lean.abs() > 1.0 - SQUARE {
            return Ok(Some(0.0));
        }
        if n.dot(normal).abs() > SQUARE || lean.abs() < LEAN {
            continue;
        }
        let trace = -n.dot(across) / lean;
        if best.is_none_or(|least| trace.abs() < least.abs()) {
            best = Some(trace);
        }
    }
    Ok(best)
}

/// The body's size (its box's diagonal) and its tolerance as the pin reads it: the size times
/// 1e-9, at least 1e-9. `None` for a body with no box or one of no size.
fn size_and_tolerance(body: &Brep) -> Option<(f64, f64)> {
    let size = body
        .bounding_box()
        .map(|b| (b.max() - b.min()).length())
        .filter(|s| *s > 0.0 && s.is_finite())?;
    Some((size, (size * 1e-9).max(1e-9)))
}

/// The unit normal (either way) of `face`'s plane: a plane as it is, or a NURBS surface
/// proved within `tol` of one ([`proved_plane`], the pin's `is_planar` within `tol`). `None`
/// for another surface.
fn planar(
    body: &Brep,
    face: FaceId,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3>, CarryError> {
    let Some(acc) = Accuracy::new(Length::from_mm(tol)) else {
        return Ok(None);
    };
    match proved_plane(body, face, acc, budget, stop) {
        Ok(p) => Ok(p.map(|p| Vec3::from(p.frame().z()))),
        Err(Halt::Exhausted(x)) => Err(CarryError::Read(PlanError::Exhausted(x))),
        Err(Halt::Stopped) => Err(CarryError::Read(PlanError::Stopped)),
    }
}

/// How far from 1 the cosine between two faces' normals may be for one to run on smoothly into
/// the other: half the pin kernel's angle tolerance, 0.25 degrees (the pin's `SMOOTH`).
const SMOOTH: f64 = 1e-5;

/// How many boxes [`least_along`] cuts a face's uv box into at the most.
const CUTS: usize = 256;

/// A lower bound on `dir` · p over the points p of `face`, within `tol` of the least over its
/// uv box where [`CUTS`] boxes are enough: the box with the lowest bound
/// ([`scx_surface::Surface::along`]) is halved until a point of the surface is as low. The bound
/// holds wherever that stops. `None` where the face or a part of it has no enclosure.
///
/// One enclosure of the whole box ([`scx_bodyq::face_range_along`]) depends on how the
/// surface's frame lies to `dir`; this one does so by no more than `tol`.
fn least_along(
    face: Face<'_>,
    dir: Vec3,
    (tol, budget, stop): (f64, &mut Budget, &Stop),
) -> Result<Option<f64>, CarryError> {
    // the box the region reaches; the face's own holds its pcurves' enclosures, which pass it
    let tight = match face.uv_enclosure_within(budget, stop) {
        Ok(tight) => tight,
        Err(CurveError::Exhausted(x)) => return Err(CarryError::Read(PlanError::Exhausted(x))),
        Err(CurveError::Stopped) => return Err(CarryError::Read(PlanError::Stopped)),
        Err(_) => None,
    };
    let surface = face.surface();
    let mut read = |uv: Extent2d| {
        budget
            .charge(1)
            .map_err(|x| CarryError::Read(PlanError::Exhausted(x)))?;
        stop.check()
            .map_err(|_| CarryError::Read(PlanError::Stopped))?;
        Ok(surface
            .along(dir, uv)
            .filter(|a| a.range.lo.is_finite())
            .map(|a| (a, uv)))
    };
    let Some(whole) = tight.or_else(|| face.uv_box()) else {
        return Ok(None);
    };
    let Some(first) = read(whole)? else {
        return Ok(None);
    };
    let mut boxes = vec![first];
    let mut reached = f64::INFINITY;
    loop {
        let lowest = boxes
            .iter()
            .enumerate()
            .min_by(|(_, (a, _)), (_, (b, _))| a.range.lo.total_cmp(&b.range.lo));
        let Some((at, &(bound, uv))) = lowest else {
            return Ok(None);
        };
        let least = bound.range.lo;
        reached = reached.min((surface.point(uv.mid()) - Point3::ORIGIN).dot(dir));
        // halved across the direction it changes more in
        let (x, y) = (uv.x_interval(), uv.y_interval());
        let in_x = bound.du.mag() * x.length() >= bound.dv.mag() * y.length();
        let cut = if in_x { x } else { y };
        let mid = 0.5 * (cut.min() + cut.max());
        if reached - least <= tol || boxes.len() >= CUTS || !(cut.min() < mid && mid < cut.max()) {
            return Ok(Some(least));
        }
        let (low, high) = if in_x {
            (
                Extent2d::from_bounds(x.min(), y.min(), mid, y.max()),
                Extent2d::from_bounds(mid, y.min(), x.max(), y.max()),
            )
        } else {
            (
                Extent2d::from_bounds(x.min(), y.min(), x.max(), mid),
                Extent2d::from_bounds(x.min(), mid, x.max(), y.max()),
            )
        };
        let (Some(low), Some(high)) = (low, high) else {
            return Ok(Some(least));
        };
        // a half that is not read leaves the box's own bound
        let (Some(low), Some(high)) = (read(low)?, read(high)?) else {
            return Ok(Some(least));
        };
        boxes.swap_remove(at);
        boxes.extend([low, high]);
    }
}

/// Where the flat face `face` of the edge `edge` runs on smoothly into faces that turn back
/// behind its plane ([`CarriedFace::other_turns`]; the pin's `carried_face::turns_back`):
/// `normal` is its outward unit normal, `off` the unit direction in it away from the edge and
/// `along` the edge's, of length `length`, from `origin`. Such a face is found by its normal at
/// the middle of the edge it shares with `face`.
///
/// The pin measures nine points of each edge. Here the start and the depth are bounds over the
/// whole turned face ([`least_along`]), so one that comes back below the edge it shares counts
/// from its lowest point. Three answers are kept apart:
/// - The bound on the start is above the edge's line: the space starts deeper from there on.
/// - It is not, and the face is proved to lie past the edge's ends (a round of the wall's upright
///   edge, or a hole beside the edge): it is left out. A round of the edge ends in the planes
///   square to it there (`square`), so it adds nothing where that face is. The pin leaves out
///   each face that starts at or below the line.
/// - It is not, and the face is not proved past the ends: it counts from the line on. A round
///   adds nothing below the line.
///
/// A smooth neighbour that is not read, or has no bound, makes the answer
/// [`OtherTurns::Unread`].
fn turns_back(
    body: &Brep,
    (face, edge): (FaceId, EdgeId),
    (origin, length, square): (Point3, f64, bool),
    [normal, off, along]: [Vec3; 3],
    (tol, budget, stop): (f64, &mut Budget, &Stop),
) -> Result<OtherTurns, CarryError> {
    let Some(wall) = body.face(face) else {
        return Err(CarryError::NoFace(face));
    };
    let from_origin = |d: Vec3| (origin - Point3::ORIGIN).dot(d);
    let mut turns: Option<[f64; 2]> = None;
    for shared in wall
        .loops()
        .flat_map(scx_brep::Loop::uses)
        .map(scx_brep::Use::edge)
    {
        // a seam or a collapsed edge has no other face
        if shared.id() == edge
            || matches!(shared.shape(), EdgeShape::Collapsed)
            || shared.fins().all(|fin| fin.face == face)
        {
            continue;
        }
        let sides = match outward(body, shared.id(), budget, stop) {
            Ok(sides) => sides,
            Err(x @ (TraceError::Exhausted(_) | TraceError::Stopped)) => {
                return Err(CarryError::read(shared.id(), x));
            }
            Err(_) => return Ok(OtherTurns::Unread),
        };
        for (next, turned) in sides {
            if next == face || turned.dot(normal) < 1.0 - SMOOTH {
                continue;
            }
            let Some(next) = body.face(next) else {
                return Err(CarryError::NoFace(next));
            };
            // the least of `d` over the face, from `origin`
            let mut least = |d: Vec3| {
                let least = least_along(next, d, (tol, &mut *budget, stop))?;
                Ok::<_, CarryError>(least.map(|x| x - from_origin(d)))
            };
            let Some(front) = least(normal)? else {
                return Ok(OtherTurns::Unread);
            };
            let deep = -front;
            if deep <= tol {
                continue;
            }
            let Some(from) = least(off)? else {
                return Ok(OtherTurns::Unread);
            };
            if from <= tol && square {
                let before = least(-along)?.is_some_and(|x| x >= -tol);
                let after = least(along)?.is_some_and(|x| x >= length - tol);
                if before || after {
                    continue;
                }
            }
            let from = from.max(0.0);
            turns = Some(turns.map_or([from, deep], |[f, d]| [f.min(from), d.max(deep)]));
        }
    }
    Ok(
        turns.map_or(OtherTurns::No, |[from, deep]| OtherTurns::Back {
            from,
            deep,
        }),
    )
}

/// The flat faces of the straight concave edge `edge` that a round of radius `radius` can be
/// carried on past, each with its slab, in the edge's fin order. None where the construction
/// does not apply: an edge that is not a straight line between two vertices, not between two
/// faces, or not concave; a face of it that is not planar; an end of the edge without a
/// planar face that ends the round for that face ([`LEAN`]); ends whose traces cross within
/// the round's contact line ([`slab_outline`]). `radius` is how far the blend reaches from
/// the edge: the contact line of a round lies `radius` times the tangent of half the angle
/// between the two faces' normals from it, and no blend is taken to touch the face further
/// off than the larger of the two.
///
/// **Look at the body after a round.** This reads the edge and its ends, not how far the faces
/// run. With one face carried on, a round wider than both faces can rest on the slab and roll on
/// the other face's far edge; cut back to the real face, its two ends are not alike, with nothing
/// said. For two straight faces at right angles that run equally far, keep the refusal the round
/// had before if it rolled on the other face's far edge ([`MadeBlend::OnEdge`], of this round and
/// that edge) and the carried face is gone ([`plane_face_survives`]). On such faces of 35,
/// [`rolled_off_other_face`] tells the rolling only past a radius of about 35.15, 0.25 degrees.
///
/// More generally these are warning signs, not a rule, and a right round can show them:
/// - A round that touches the carried face exactly at its real end uses the whole face and is
///   right: faces of 35 and `sqrt(1295)`, radius 36, the longer one carried on.
/// - A face can run on smoothly into the round of its top edge, and the ball can rest there, with
///   both flat faces gone.
///
/// So check where this round's contact lies against the face as it was, along the whole run.
/// [`plane_face_survives`] takes any face of the body in the plane for the one asked about, a
/// ledge elsewhere too. Where the face the round rests on cannot be told, keeping the refusal is
/// the careful answer and may discard a right round.
///
/// [`MadeBlend::OnEdge`]: crate::MadeBlend::OnEdge
///
/// The work is the edge's convexity and two foot inversions at its middle, then the planes
/// of the faces at its two vertices.
///
/// # Errors
///
/// [`CarryError::Argument`] for a radius that is not finite and positive;
/// [`CarryError::Read`] where the edge's convexity or its faces' normals are not read, the
/// budget runs out or the call is stopped.
pub fn carried_faces(
    body: &Brep,
    edge: EdgeId,
    radius: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<CarriedFace>, CarryError> {
    if !(radius.is_finite() && radius > 0.0) {
        return Err(CarryError::Argument);
    }
    let Some(e) = body.edge(edge) else {
        return Err(CarryError::read(edge, TraceError::NoEdge { edge }));
    };
    let [start, end] = e.ends();
    if start == end {
        return Ok(Vec::new());
    }
    let fins: Vec<_> = e.fins().collect();
    if !matches!(fins.as_slice(), [a, b] if a.face != b.face) {
        return Ok(Vec::new());
    }
    let (Some(s), Some(t)) = (body.vertex(start), body.vertex(end)) else {
        return Ok(Vec::new());
    };
    let (origin, tip) = (s.point(), t.point());
    let span = tip - origin;
    let length = span.length();
    if !(length > 0.0 && length.is_finite()) {
        return Ok(Vec::new());
    }
    let along = span / length;
    let Some((size, tol)) = size_and_tolerance(body) else {
        return Ok(Vec::new());
    };
    // a straight line, whatever curve it is kept as (a NURBS line too)
    let straight = match e.shape() {
        EdgeShape::Curve { curve, interval } => curve.line_within(*interval, tol).is_some(),
        EdgeShape::Collapsed => false,
    };
    if !straight {
        return Ok(Vec::new());
    }
    match character(body, edge, radius, budget, stop) {
        Ok(Character::Sharp(Bend::Concave)) => {}
        Ok(_) | Err(PlanError::NoBend { .. }) => return Ok(Vec::new()),
        Err(x) => return Err(CarryError::Read(x)),
    }
    let sides = outward(body, edge, budget, stop).map_err(|x| CarryError::read(edge, x))?;
    let own = sides.map(|(f, _)| f);
    let reach = 4.0 * (size + radius);
    let mut out = Vec::new();
    let [first, second] = sides;
    for ((face, normal), (other_face, other)) in [(first, second), (second, first)] {
        let across = normal.cross(along);
        let other_side = if other.dot(across) < 0.0 { 1.0 } else { -1.0 };
        if planar(body, face, tol, budget, stop)?.is_none() || normal.dot(along).abs() > SQUARE {
            continue;
        }
        // the face that ends the round at each end of the edge, for this face
        let frame = [along, across, normal];
        let at_start = end_trace(body, start, own, frame, (tol, budget, stop))?;
        let at_end = end_trace(body, end, own, frame, (tol, budget, stop))?;
        let (Some(at_start), Some(at_end)) = (at_start, at_end) else {
            continue;
        };
        // the contact line of a round between faces whose normals are an angle apart lies
        // the radius times the tangent of half that angle from the edge
        let cos = normal.dot(other).clamp(-1.0, 1.0);
        let half_tan = ((1.0 - cos) / (1.0 + cos).max(f64::MIN_POSITIVE)).sqrt();
        let need = radius * half_tan.max(1.0);
        let Some(outline) = slab_outline(length, at_start, at_end, need, reach)? else {
            continue;
        };
        let flat = planar(body, other_face, tol, budget, stop)?.is_some()
            && other.dot(along).abs() <= SQUARE;
        let other_turns = if flat {
            // in the other face, square to the edge, to the carried face's outward side
            let off = other.cross(along);
            let off = if off.dot(normal) < 0.0 { -off } else { off };
            let reads = (tol, &mut *budget, stop);
            let span = (origin, length, at_start == 0.0 && at_end == 0.0);
            turns_back(body, (other_face, edge), span, [other, off, along], reads)?
        } else {
            OtherTurns::No
        };
        out.push(CarriedFace {
            face,
            origin,
            along,
            across,
            outline,
            length,
            ends: [at_start, at_end],
            depth: [-reach, 0.0],
            reach,
            other_side,
            other: flat.then(|| [other.dot(across), other.dot(normal)]),
            other_turns,
        });
    }
    Ok(out)
}

/// How near 1 the cosine between a face's outward unit normal and the asked plane's must be
/// for [`plane_face_survives`] to take the face as on that plane's side: the pin's
/// `plane_face_survives` constant (`1 - 1e-6`).
const SURVIVES_COS: f64 = 1.0 - 1e-6;

/// How far from the asked plane a vertex of the face may lie for [`plane_face_survives`]: the
/// pin's `plane_face_survives` constant (`1e-4`).
const SURVIVES_OFF: f64 = 1e-4;

/// How nearly an edge must run along `along` at its middle to be sampled by
/// [`rolled_off_other_face`]: the pin's `rolled_edge_samples` constant (`|dir · along| > 0.99`).
const ALONG_COS: f64 = 0.99;

/// How far a sample may lie from a face's surface for its normal to be read there: the pin's
/// `face_normal_at` acceptance (`1e-2`, in [`rolled_off_other_face`]).
const NORMAL_ACCEPT: f64 = 1e-2;

/// How far a blend face's normal may turn from the other face's before the blend is taken to
/// have rolled off it: half the pin kernel's angle tolerance, 0.25 degrees (the pin's
/// `any_sample_tilted_from_face`). An exact fit is tangent within it; a rollover onto an edge
/// turns by at least 0.5 degrees.
const TILT_DEG: f64 = 0.25;

/// Whether `body` keeps a planar face on the plane through `origin` whose outward normal is
/// `along` × `across` (the pin's `blend::carried_face::plane_face_survives`, ops
/// `plane_face_survives`): an application that carried a face on ([`CarriedFace`]) and
/// rounded the edge asks whether the carried face survived in the result. A face counts
/// where it is planar ([`proved_plane`] within the body's tolerance as [`carried_faces`] reads
/// it), its outward unit normal is within `1 - 1e-6` of the plane's in cosine, and the first
/// vertex of its outer loop lies within `1e-4` of the plane (the pin's constants). The work is
/// one plane read per face.
///
/// # Errors
///
/// [`CarryError::Argument`] for a frame not finite or `along` and `across` that span no
/// plane; [`CarryError::Read`] where the budget runs out or the call is stopped.
pub fn plane_face_survives(
    body: &Brep,
    origin: Point3,
    along: Vec3,
    across: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, CarryError> {
    let finite = |v: [f64; 3]| v.iter().all(|x| x.is_finite());
    if !(finite([origin.x, origin.y, origin.z])
        && finite([along.x, along.y, along.z])
        && finite([across.x, across.y, across.z]))
    {
        return Err(CarryError::Argument);
    }
    let Some((_, n)) = along.cross(across).length_and_unit() else {
        return Err(CarryError::Argument);
    };
    let n = Vec3::from(n);
    let Some((_, tol)) = size_and_tolerance(body) else {
        return Ok(false);
    };
    for face in body.faces() {
        let Some(natural) = planar(body, face.id(), tol, budget, stop)? else {
            continue;
        };
        // the natural normal points out of the material where the material is behind it
        let out = if face.shell(FaceSide::Front).region().is_solid() {
            -natural
        } else {
            natural
        };
        if out.dot(n) <= SURVIVES_COS {
            continue;
        }
        let Some(first) = face.loops().next().and_then(|l| l.uses().next()) else {
            continue;
        };
        let at = first.edge().start().point();
        if (at - origin).dot(n).abs() < SURVIVES_OFF {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether the blend `rounded` rolled off `other` onto a sharp edge of it (the pin's ops
/// `rolled_off_other_face`, from its kernel's `rolled_edge_samples` and
/// `any_sample_tilted_from_face`): of the `candidates` (a face of `rounded` and an edge of it),
/// those whose edge runs along `along` at its middle (`|dir · along| > 0.99`) give a sample,
/// the edge's middle and the face's outward normal there; the blend rolled off where any
/// sample's normal turns from `other`'s outward normal at the same point (on `body`) by more
/// than 0.25 degrees. A sample farther than `1e-2` from either face's surface, or where a
/// normal is degenerate, is not read (the pin's constants). The work is two foot inversions
/// per candidate along `along`.
///
/// # Errors
///
/// [`CarryError::Argument`] for an `along` not finite, or zero with candidates;
/// [`CarryError::NoFace`] for `other` or a candidate's face not in its body;
/// [`CarryError::Read`] for a candidate's edge not in `rounded`, a foot not found, a spent
/// budget or a stop.
pub fn rolled_off_other_face(
    body: &Brep,
    other: FaceId,
    rounded: &Brep,
    candidates: &[(FaceId, EdgeId)],
    along: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, CarryError> {
    if ![along.x, along.y, along.z].iter().all(|x| x.is_finite()) {
        return Err(CarryError::Argument);
    }
    if body.face(other).is_none() {
        return Err(CarryError::NoFace(other));
    }
    if candidates.is_empty() {
        return Ok(false);
    }
    let Some((_, along)) = along.length_and_unit() else {
        return Err(CarryError::Argument);
    };
    let along = Vec3::from(along);
    let cos_bound = scx_num::fmath::cos(TILT_DEG.to_radians());
    for &(face, edge) in candidates {
        let e = rounded
            .edge(edge)
            .ok_or_else(|| CarryError::read(edge, TraceError::NoEdge { edge }))?;
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let jet = curve.jet::<1>(interval.mid(), Approach::Above);
        let Some((_, dir)) = jet.d[0].length_and_unit() else {
            continue;
        };
        let dir = Vec3::from(dir);
        if dir.dot(along).abs() <= ALONG_COS {
            continue;
        }
        let p = jet.point;
        let Some(blend_n) = outward_at(rounded, face, edge, p, budget, stop)? else {
            continue;
        };
        if let Some(on) = outward_at(body, other, edge, p, budget, stop)?
            && blend_n.dot(on) < cos_bound
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The outward unit normal of `face` of `body` at its surface's foot of `p`, or `None` where
/// the foot lies farther than [`NORMAL_ACCEPT`] from `p` or the normal is degenerate (the
/// pin's `carried_face::face_normal_at`). `edge` names the sample a failed foot is reported
/// for.
fn outward_at(
    body: &Brep,
    face: FaceId,
    edge: EdgeId,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3>, CarryError> {
    let f = body.face(face).ok_or(CarryError::NoFace(face))?;
    let s = f.surface();
    budget
        .charge(1)
        .map_err(|x| CarryError::Read(PlanError::Exhausted(x)))?;
    let foot = match s.invert(p, None, None, budget, stop) {
        Ok(i) => i.into_foot(),
        Err(SurfaceError::Exhausted(x)) => return Err(CarryError::Read(PlanError::Exhausted(x))),
        Err(SurfaceError::Stopped) => return Err(CarryError::Read(PlanError::Stopped)),
        Err(_) => return Err(CarryError::read(edge, TraceError::NoFoot { edge, face })),
    };
    if foot.distance > NORMAL_ACCEPT {
        return Ok(None);
    }
    let Some(natural) = s.normal(foot.at, [Approach::Above; 2]) else {
        return Ok(None);
    };
    let natural = Vec3::from(natural);
    Ok(Some(if f.shell(FaceSide::Front).region().is_solid() {
        -natural
    } else {
        natural
    }))
}
