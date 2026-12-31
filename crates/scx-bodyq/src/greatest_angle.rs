// Written for solidcorex. Apache-2.0.
//! [`greatest_angle`]: how far round an axis a body reaches, as one proved angle (PF12526). A
//! feature that is turned about the axis until it meets the body takes the end of its turn from it.
//!
//! **What is counted.** The angle of a point is counted about the axis by the right-hand rule, from
//! the half plane that starts at the axis and holds [`TurnFrom::towards`] (the *start*), from 0 up to a
//! whole turn. The answer is the least upper bound of it over the body: the edges and faces as they
//! are trimmed, of solids and of sheets. A solid reaches no angle that its boundary does not reach.
//!
//! - A point on the axis has no angle: what lies within coincidence of the axis is left out.
//! - A point on the start has the angle 0, and so has one that lies behind it by no more than
//!   coincidence. What comes up to the start from behind reaches the whole turn.
//! - So a curved face, or an edge that is curved or beside a curved face, that crosses the start
//!   reaches the whole turn. **A flat face with straight edges is the exception**: where it crosses the
//!   start it counts by its corners, though the points between them go all the way round.
//! - What cannot be enclosed (a face with no box) reaches the whole turn.
//!
//! **The method.** The angle is the ratio of two heights, so it has no closed form over a trimmed face,
//! and near the axis its rate has no bound. Each piece is therefore put in a sector (`Place`), and the
//! sector is read from heights along directions chosen for the piece, which are what surfaces enclose
//! best ([`Surface::along_form`](scx_surface::Surface::along_form), the enclosures of
//! [`tight_box`](crate::tight_box); a part of one patch of a net by its own control points,
//! `net_heights`):
//!
//! - along its own direction from the axis and square to it: with the first above 0, the angles are
//!   those of a box that the axis does not meet;
//! - along its normal, where the piece may meet the axis: all of it on one side of a half plane, but for a
//!   depth `h`, and no point nearer to the axis than coincidence `c`, leaves half a turn and
//!   `asin(h / c)` at either end. A round wall that touches the axis along a line has its angles from this.
//!
//! The pieces are taken greatest first and halved until none may pass an angle reached by more than
//! [`CLOSE`]. The angle grows along a piece where `x y' - y x'` keeps one sign, so a part of a face
//! with a slope of one sign holds no greatest angle of its own and is dropped: what lies beyond its
//! sides, or the face's edges, reaches further. Straight edges need no search, as the angle runs one way
//! along a line.
//!
//! **Where the kept part of the body ends.** What lies within coincidence of the axis, or behind the start by no
//! more than coincidence, is left out, so the rest also ends at a cylinder about the axis and at a
//! plane just behind the start, and may reach furthest there. A part that may meet either is not dropped
//! by its slope. A straight edge is read at its cuts with both. Coincidence is each entity's own, and what it is
//! read by may be off, so there are two readings of an edge or a vertex ([`Kept`]). What the body reaches at
//! most is read from the least distance at which the entity itself or a face at it keeps a point, less what the
//! reading may be off; where that is not known well enough, everything counts. What it reaches at
//! least is read further off than coincidence by as much.
//!
//! **At the start** the angle falls from a whole turn to 0. A face that comes up to the start from behind
//! has points in the sector of `d` before the start, further behind it than coincidence. The edges are read
//! first, and `d` is taken so that none of them comes into that sector. Then the point of the face in
//! there that is furthest behind the start's plane is either on the half plane at `d` before the start,
//! or a place inside the face where the height square to the start does not change. So a part in that sector is
//! dropped only where this height has a slope of one sign and the part does not meet that half plane; any
//! other is halved until it is shown to be off the face, or a point of the face is found there, and then the
//! answer is the whole turn, which is no more than `d` too much. A half ball that stands on the start is
//! cut into few parts so, where the angle alone would take parts of the size of coincidence all along
//! its rim.

use core::cmp::Ordering;
use core::f64::consts::{FRAC_PI_2, PI, TAU};
use std::collections::{BTreeMap, BinaryHeap};

use scx_brep::{Brep, CellSides, Edge, EdgeShape, Face, FaceId, UseGeom, UvSide, Vertex};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::expansion::{Expansion, cross3, difference3, dot3, vec3};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::trig::Trig;
use scx_num::units::Accuracy;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Surface, net_on_plane_by};

use crate::error::{BodyqDefect, BodyqError, BodyqRefusal};
use crate::geom::{ABOVE, coincidence, recorded};
use crate::range_along::box_along;
use crate::reach::{finite_point, unit3};
use crate::tight::{carried_off, stored_off};

/// How near the bound comes to an angle that is reached, in radians, where rounding and the body's
/// own accuracy allow it.
const CLOSE: f64 = 5e-7;
/// The same for a piece that may meet the axis and has its middle within [`BESIDE_AXIS`] times
/// coincidence of it: there a bend of a surface counts by its share of coincidence.
const CLOSE_AT_AXIS: f64 = 1e-4;
const BESIDE_AXIS: f64 = 1e3;
/// A curved piece that comes within this of the whole turn, in radians, is taken to reach it.
const NEARLY_WHOLE: f64 = 1e-3;
/// The widest sector before the start that is searched for a face with an edge on the start.
const BEFORE_START: f64 = 0.1;
/// The most patches of a net that are counted before a piece is read, and what one of a surface whose
/// patches do not count its reading is charged.
const MANY: usize = 1 << 24;
const UNCOUNTED: usize = 16;
/// The most halvings of one piece: past them its bound stands as it is.
const MAX_DEPTH: u32 = 100;
/// The rounding of a direction and of a height along it, as a share of the largest coordinate. The
/// directions of the frame are within about 10 units of `2^-53` ([`start_frame`]), and a point is at most 3.5
/// times that coordinate from the origin.
const ROUND: f64 = 1.0 / (1_u64 << 47) as f64;
/// How many roundings coincidence must hold for angles to be told beside the axis.
const ROUNDS: f64 = 64.0;
/// How many uses are gone through for one unit, paid before them.
const READ_PER_UNIT: usize = 16;
/// The rounding of an angle put into one turn: a few ulps of a turn.
const ANGLE_ROUND: f64 = 4e-15;

/// The axis of a turn and where the turn starts ([`greatest_angle`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TurnFrom {
    /// A point of the axis.
    pub origin: Point3,
    /// The direction of the axis, of any length above 0. Angles are counted about it by the right-hand
    /// rule: with the thumb along it, the fingers point the way the angle grows.
    pub axis: Vec3,
    /// A point off the axis, on the side the turn starts from: its angle is 0.
    pub towards: Point3,
}

/// How far round an axis a body reaches, in radians from 0 to a whole turn ([`greatest_angle`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AngleReached {
    /// Proved: the body reaches no greater angle. `TAU` for the whole turn. This is the answer to use.
    pub at_most: f64,
    /// An angle the body does reach. `at_most` is within a millionth of a radian of it, but where the
    /// answer is the whole turn, where the body's own accuracy is poorer, and
    /// where a body that comes to the axis reaches furthest right beside it (a ten-thousandth).
    pub at_least: f64,
}

impl AngleReached {
    /// Whether the body reaches the whole turn, as far as is known.
    #[must_use]
    pub fn is_whole_turn(&self) -> bool {
        self.at_most >= TAU
    }
}

/// The greatest angle about an axis that `body` reaches, counted from `turn.towards` by the right-hand rule: a
/// solid or a sheet, its faces as they are trimmed.
///
/// A ball of radius 5 whose centre is 10 from the axis at 90 degrees reaches 120 degrees. The answer is a
/// proved upper bound ([`AngleReached::at_most`]), found by enclosing the exact curves and surfaces and not by
/// samples, and within about a millionth of a radian of the true angle (see [`AngleReached::at_least`]).
///
/// The whole turn (`TAU`) is the answer where the body crosses the half plane the angle is counted from,
/// with a curved face, a curved edge or an edge of a curved face; where a body with such faces or edges
/// ends within a thousandth of a radian before it; and where a face cannot be enclosed. It may be the
/// answer too where a face has an edge on that half plane and itself comes round to within a tenth of a
/// radian of it. Flat faces with straight
/// edges that cross it count by their corners: a block from 315 degrees on, across 0 and up to 20 degrees
/// answers with its greatest corner and not with 360 degrees. One that ends on the half plane, coming up
/// to it from behind, reaches the whole turn. Points on the axis are left out, and a body with no other
/// points answers 0. Left out is what lies within coincidence of the axis: the body's resolution and the
/// recorded accuracy of the vertex, edge or face it lies on. A body so far off or so large that rounding
/// comes near to the resolution answers the whole turn.
///
/// `budget` counts the parts of the body read and the steps of the search: `1 << 22` is ample for a body of
/// some thousand faces. A caller that must have an angle may take the whole turn where it runs out.
///
/// # Errors
///
/// [`BodyqRefusal::NotFinite`] for a point or an axis that is not finite,
/// [`BodyqRefusal::NoDirection`] for an axis of no length, and [`BodyqRefusal::OnAxis`] for a
/// `towards` on the axis; [`BodyqError::Exhausted`] where the budget runs out, and
/// [`BodyqError::Cancelled`] where `stop` is set.
pub fn greatest_angle(
    body: &Brep,
    turn: &TurnFrom,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<AngleReached, BodyqError> {
    let mut pay = |n: usize| {
        stop.check()?;
        budget.charge(n as u64)?;
        Ok::<(), BodyqError>(())
    };
    let parts = Parts::read(body, &mut pay)?;
    let Some(about) = About::new(body, &parts, turn)? else {
        return Ok(AngleReached {
            at_most: TAU,
            at_least: 0.0,
        });
    };
    Search {
        body,
        parts,
        about,
        budget,
        stop,
        least: 0.0,
        floor: 0.0,
        settled: 0.0,
        whole: false,
        heap: BinaryHeap::new(),
        seq: 0,
    }
    .run()
}

/// The turn's frame, and the sizes it is read at.
struct About {
    origin: Point3,
    /// Unit, from the axis to the start.
    x: Vec3,
    /// Unit, a quarter turn on.
    y: Vec3,
    /// How far a height along a direction of the frame may be off by the direction's rounding.
    round: f64,
}

/// What is read of a piece along a direction: its heights, and its slopes along its parameters.
type Heights = (Ivl, [Ivl; 2]);

/// How a piece is read ([`About::place`]).
struct Look<'a> {
    /// The heights of the piece along a direction, from the world's origin; `None` where they cannot be
    /// enclosed.
    along: &'a dyn Fn(Vec3) -> Option<Heights>,
    /// A point of the piece, or near it.
    middle: Point3,
    /// The piece's normal, for one that may meet the axis.
    normal: Option<Vec3>,
    /// Points this near to the axis, or behind the start, are on it.
    near: f64,
    /// How far the piece may be from where it is read.
    off: f64,
}

/// Where a piece lies from the axis, as far as its heights tell.
#[derive(Clone, Copy, PartialEq, Eq)]
enum FromAxis {
    /// All of it is on the axis, within coincidence.
    On,
    /// It may meet the axis.
    Meets,
    /// It does not meet the axis, but may come within coincidence.
    Near,
    /// No point of it is within coincidence of the axis.
    Clear,
}

/// The angles of a piece.
#[derive(Clone, Copy)]
struct Place {
    from_axis: FromAxis,
    /// No point of it is at a greater angle.
    top: f64,
    /// No point of it is at a lesser angle.
    low: f64,
    /// It may lie on both sides of the start.
    across: bool,
    /// The sector it lies in, not taken into one turn.
    sector: [f64; 2],
    /// The sign of the angle's slope along each parameter; the whole line where it is not clear.
    slopes: [Ivl; 2],
    /// How far each parameter moves the piece about the axis, for each unit of it.
    rates: [f64; 2],
    /// How near its bound is to come to an angle that is reached.
    close: f64,
    /// No point of it is nearer to the axis; 0 where that is not known.
    least_r: f64,
    /// Its heights square to the start, and their slopes; `None` for one that has no point close behind the
    /// start.
    start: Option<Heights>,
}

impl Place {
    /// Whether the piece may hold a point at `angle`.
    fn holds(&self, angle: f64) -> bool {
        let [lo, hi] = self.sector;
        let turns = ((lo - angle) / TAU).ceil();
        angle + turns * TAU <= hi
    }

    /// Whether the piece may hold a point within `before` of a whole turn.
    fn holds_before(&self, before: f64) -> bool {
        let [lo, hi] = self.sector;
        let turns = (lo / TAU).floor() + 1.0;
        hi >= turns * TAU - before
    }

    /// Whether it may hold points further behind the start than `near`.
    fn behind(&self, near: f64) -> bool {
        self.start.is_some_and(|(y, _)| -y.lo >= near)
    }

    /// Whether it may hold points at `near` behind the start, where the points left out begin.
    fn at_slab(&self, near: f64) -> bool {
        self.start
            .is_some_and(|(y, _)| -y.lo >= near && -y.hi <= near)
    }
}

/// What the scans of a body found.
struct Parts<'a> {
    vertices: Vec<Vertex<'a>>,
    edges: Vec<Edge<'a>>,
    faces: Vec<Face<'a>>,
    /// How near to the axis, or behind the start, the points of each face are left out.
    near: BTreeMap<FaceId, f64>,
}

/// The directions of the start and of a quarter turn on, both unit and square to the axis `z` (unit)
/// of the direction `axis`, each within a few units in the last place. The part of `towards` across the
/// axis is formed exactly, so that how far along the axis it lies does not matter. `None` for one within
/// `least` of the axis.
fn start_frame(turn: &TurnFrom, z: Vec3, least: f64) -> Result<Option<[Vec3; 2]>, BodyqError> {
    let axis = vec3(turn.axis);
    let across = cross3(&axis, &difference3(turn.towards, turn.origin));
    let square = dot3(&across, &across);
    // The squares compared, not their rounded quotient.
    let least = Expansion::of(least);
    if square
        .sub(&least.mul(&least).mul(&dot3(&axis, &axis)))
        .sign()
        <= 0
    {
        return Ok(None);
    }
    let part = |c: &Expansion| f64::from(c.sign()) * c.mul(c).quotient(&square).sqrt();
    let [a, b, c] = &across;
    let y = unit3(Vec3::new(part(a), part(b), part(c)))?;
    Ok(Some([unit3(y.cross(z))?, y]))
}

impl<'a> Parts<'a> {
    /// Pays for the body's boxes and builds them, and lists its live parts, so that the walks after it pass no
    /// freed slot.
    fn read(
        body: &'a Brep,
        pay: &mut impl FnMut(usize) -> Result<(), BodyqError>,
    ) -> Result<Self, BodyqError> {
        body.read_boxes_by(&mut *pay)?;
        let vertices = body.vertices_by(&mut *pay)?;
        let edges = body.edges_by(&mut *pay)?;
        let faces = body.faces_by(&mut *pay)?;
        let mut near = BTreeMap::new();
        for f in &faces {
            pay(1)?;
            near.insert(f.id(), coincidence(body, face_record(*f, pay)?));
        }
        Ok(Self {
            vertices,
            edges,
            faces,
            near,
        })
    }
}

/// [`Face::accuracy`], paid for as it is read.
fn face_record(
    face: Face<'_>,
    pay: &mut impl FnMut(usize) -> Result<(), BodyqError>,
) -> Result<Option<Accuracy>, BodyqError> {
    let mut worst: Option<Accuracy> = None;
    for (i, u) in face.uses().enumerate() {
        if i % READ_PER_UNIT == 0 {
            pay(1)?;
        }
        let Some(own) = recorded(u.bound()) else {
            continue;
        };
        // What the edge's own record holds is not the face's.
        if recorded(u.edge().accuracy()).is_none_or(|e| e < own) && worst.is_none_or(|w| w < own) {
            worst = Some(own);
        }
    }
    Ok(worst)
}

/// Pays from `budget`, with a look at `stop` first.
fn charge<'b>(
    stop: &'b Stop,
    budget: &'b mut Budget,
) -> impl FnMut(u64) -> Result<(), BodyqError> + 'b {
    move |n| {
        stop.check()?;
        budget.charge(n)?;
        Ok(())
    }
}

impl About {
    /// `None` for a body with a face that has no box, or so large that coincidence is lost in rounding.
    fn new(body: &Brep, parts: &Parts<'_>, turn: &TurnFrom) -> Result<Option<Self>, BodyqError> {
        let origin = finite_point(turn.origin)?;
        finite_point(turn.towards)?;
        let z = unit3(turn.axis)?;
        let zone = body.resolution().zone().mm();
        let Some([x, y]) = start_frame(turn, z, zone)? else {
            return Err(BodyqError::Refused(BodyqRefusal::OnAxis));
        };
        let mut size = largest(origin);
        for v in &parts.vertices {
            size = size.max(largest(v.point()));
        }
        let boxes = parts.faces.iter().map(|f| f.surface_box());
        for b in boxes.chain(parts.edges.iter().map(|e| e.bounding_box())) {
            let Some(b) = b else {
                return Ok(None);
            };
            size = size.max(largest(b.min())).max(largest(b.max()));
        }
        let round = size * ROUND;
        if !(round.is_finite() && round * ROUNDS <= zone) {
            return Ok(None);
        }
        Ok(Some(Self {
            origin,
            x,
            y,
            round,
        }))
    }

    /// The reading that bounds an entity whose points count from `least` on, by a curve or a point it is within
    /// `off` of: a point further than `least` from the axis is read further than `least - off`.
    fn bounding(&self, least: f64, off: f64) -> Kept {
        let near = least - off;
        Kept {
            near: if near > off + 2.0 * CUT_ROUNDS * self.round {
                near
            } else {
                0.0
            },
            off,
            shows: false,
        }
    }

    /// The direction across the axis at `(x, y)` of the turn's frame.
    fn across(&self, [x, y]: [f64; 2]) -> Vec3 {
        self.x * x + self.y * y
    }

    /// `v` in the turn's frame, across the axis.
    fn flat(&self, v: Vec3) -> [f64; 2] {
        [v.dot(self.x), v.dot(self.y)]
    }

    /// The sector of a piece, `None` where it cannot be enclosed.
    fn place(&self, look: &Look<'_>) -> Option<Place> {
        let off = look.off + self.round;
        let read = |d: [f64; 2]| {
            let w = self.across(d);
            let (r, slopes) = (look.along)(w)?;
            let [ox, oy, oz] = [self.origin.x, self.origin.y, self.origin.z].map(Ivl::from);
            let o = ox * Ivl::from(w.x) + oy * Ivl::from(w.y) + oz * Ivl::from(w.z);
            let r = r - o + Ivl::new(-off, off);
            r.is_finite().then_some((r, slopes))
        };
        let whole = [Ivl::whole(); 2];
        let mut sectors: Vec<[f64; 2]> = Vec::with_capacity(4);
        let mut slopes = whole;
        let mut rates = [f64::INFINITY; 2];
        let mut from_axis = FromAxis::Meets;
        let mut least_r = 0.0;
        let middle = self.flat(look.middle - self.origin);
        if let Some(d) = unit2(middle) {
            let (x, dx) = read(d)?;
            let (y, dy) = read([-d[1], d[0]])?;
            if fmath::hypot(x.mag(), y.mag()) <= look.near {
                return Some(Place {
                    from_axis: FromAxis::On,
                    top: 0.0,
                    low: 0.0,
                    across: false,
                    sector: [0.0; 2],
                    slopes,
                    rates,
                    close: CLOSE,
                    least_r: 0.0,
                    start: None,
                });
            }
            let base = Ivl::atan2(Ivl::from(d[1]), Ivl::from(d[0]));
            if x.lo > 0.0 {
                least_r = x.lo;
                from_axis = if x.lo > look.near {
                    FromAxis::Clear
                } else {
                    FromAxis::Near
                };
                let a = base + Ivl::atan2(y, x);
                sectors.push([a.lo, a.hi]);
                let [(xu, yu), (xv, yv)] = [(dx[0], dy[0]), (dx[1], dy[1])];
                slopes = [x * yu - y * xu, x * yv - y * xv];
                rates = slopes.map(Ivl::mag);
            } else {
                sectors.extend(half_turn(d, x, y.mig().max(look.near)));
                rates = [0, 1].map(|k| {
                    let of = |s: &[Ivl; 2]| s.get(k).map_or(f64::INFINITY, |v| v.mag());
                    of(&dx) + of(&dy)
                });
            }
        }
        let meets = from_axis == FromAxis::Meets;
        let beside = fmath::hypot(middle[0], middle[1]) <= BESIDE_AXIS * look.near;
        let close = if meets && beside {
            CLOSE_AT_AXIS
        } else {
            CLOSE
        };
        if meets && let Some(n) = look.normal.and_then(|n| unit2(self.flat(n))) {
            for d in [n, [-n[0], -n[1]]] {
                sectors.extend(half_turn(d, read(d)?.0, look.near));
            }
        }
        // The piece against the start's plane, read where that matters.
        let mut start: Option<Heights> = None;
        let mut best: Option<Place> = None;
        if sectors.is_empty() {
            sectors.push([0.0, TAU]);
        }
        for sector in sectors {
            let mut turned = in_one_turn(sector);
            // A piece on the start, but for rounding, has its angles just under a whole turn too.
            if meets || turned.is_none_or(|[_, hi]| hi > 1.5 * PI) {
                let heights = match start {
                    Some(h) => h,
                    None => read([0.0, 1.0])?,
                };
                start = Some(heights);
                let depth = (-heights.0.lo).max(0.0);
                if depth <= look.near {
                    let past = ahead(sector, depth, look.near);
                    turned = Some(turned.map_or(
                        past,
                        |t: [f64; 2]| {
                            if past[1] < t[1] { past } else { t }
                        },
                    ));
                }
            }
            let (low, top, across) = turned.map_or((0.0, TAU, true), |[l, h]| (l, h, false));
            let p = Place {
                from_axis,
                top,
                low,
                across,
                sector,
                slopes,
                rates,
                close,
                least_r,
                start: None,
            };
            // The narrower of two sectors that both hold it: a piece not across in one is not.
            best = Some(best.map_or(p, |b: Place| {
                if (p.across, p.top) < (b.across, b.top) {
                    p
                } else {
                    b
                }
            }));
        }
        best.map(|p| Place { start, ..p })
    }

    /// The point `at`, known within `off`.
    fn point(&self, at: Point3<Ivl>, near: f64, off: f64) -> Option<Place> {
        let still = [Ivl::from(0.0); 2];
        self.place(&Look {
            along: &|w| Some((along_point(at, w), still)),
            middle: Point3::new(at.x.mid(), at.y.mid(), at.z.mid()),
            normal: None,
            near,
            off,
        })
    }

    /// The place of a point along the start's direction and square to it.
    fn plan(&self, p: Point3) -> [f64; 2] {
        self.flat(p - self.origin)
    }
}

/// The largest coordinate of `p`, without its sign.
fn largest(p: Point3) -> f64 {
    p.x.abs().max(p.y.abs()).max(p.z.abs())
}

/// `v` at length 1.
fn unit2([x, y]: [f64; 2]) -> Option<[f64; 2]> {
    let l = fmath::hypot(x, y);
    (l > 0.0 && l.is_finite()).then(|| [x / l, y / l])
}

/// `p . w`.
fn along_point(p: Point3<Ivl>, w: Vec3) -> Ivl {
    p.x * Ivl::from(w.x) + p.y * Ivl::from(w.y) + p.z * Ivl::from(w.z)
}

/// An angle whose sine is at most `depth / far`, rounded up.
fn dip(depth: f64, far: f64) -> f64 {
    let s = depth / far;
    if s < 1.0 {
        fmath::asin(s) + ANGLE_ROUND
    } else {
        FRAC_PI_2
    }
}

/// The sector of points no nearer to the axis than `far` whose heights along `d` are `h`; `None` where that
/// is the whole turn.
fn half_turn(d: [f64; 2], h: Ivl, far: f64) -> Option<[f64; 2]> {
    let depth = (-h.lo).max(0.0);
    (depth < far).then(|| {
        let base = fmath::atan2(d[1], d[0]);
        let half = FRAC_PI_2 + dip(depth, far) + ANGLE_ROUND;
        [base - half, base + half]
    })
}

/// `sector` in one turn from the start, `None` where it holds the start and goes behind it.
fn in_one_turn([lo, hi]: [f64; 2]) -> Option<[f64; 2]> {
    let turns = (lo / TAU).floor() * TAU;
    let (lo, hi) = (lo - turns, hi - turns);
    (hi + ANGLE_ROUND < TAU).then(|| [(lo - ANGLE_ROUND).max(0.0), hi + ANGLE_ROUND])
}

/// `sector` of a piece that goes behind the plane of the start by no more than `depth`, which on the
/// start's own side counts as on it: the angles are 0 to half a turn and what `depth` adds at `near` from the axis.
fn ahead([lo, hi]: [f64; 2], depth: f64, near: f64) -> [f64; 2] {
    let most = PI + dip(depth, near) + ANGLE_ROUND;
    let turns = (lo / TAU).floor() * TAU;
    let (lo, hi) = (lo - turns, hi - turns + ANGLE_ROUND);
    if lo > most {
        // All of it is on the start, but for what is past it.
        [0.0, (hi - TAU).clamp(0.0, most)]
    } else if hi < TAU {
        [(lo - ANGLE_ROUND).max(0.0), hi.min(most)]
    } else {
        [0.0, most]
    }
}

/// A piece still to be looked at.
struct Held {
    top: f64,
    depth: u32,
    seq: u64,
    piece: Piece,
}

/// A part of an edge or of a face, by its place in the search's list and its parameters.
#[derive(Clone, Copy)]
enum Piece {
    Edge(usize, [f64; 2]),
    Face(usize, Option<Extent2d>),
}

impl PartialEq for Held {
    fn eq(&self, o: &Self) -> bool {
        self.cmp(o) == Ordering::Equal
    }
}

impl Eq for Held {}

impl PartialOrd for Held {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}

impl Ord for Held {
    /// The greatest angle first; of equal ones the smallest piece, then the first made.
    fn cmp(&self, o: &Self) -> Ordering {
        self.top
            .total_cmp(&o.top)
            .then_with(|| self.depth.cmp(&o.depth))
            .then_with(|| o.seq.cmp(&self.seq))
    }
}

/// An edge that is searched.
struct Arc<'a> {
    curve: &'a Curve,
    kept: Kept,
}

/// One reading of an edge or a vertex: which of its points count. There are two of each entity. The bounding one
/// ([`About::bounding`]) starts at the least distance from the axis at which the entity or one of its faces keeps a
/// point, so that none is missed. The showing one ([`Kept::showing`]) starts so far off that
/// every point read is one the body reaches; what the entity may be off by its own record it adds to the
/// bound.
#[derive(Clone, Copy)]
struct Kept {
    /// Points this near to the axis, or behind the start, are left out. 0 where the reading cannot tell which
    /// are: then all count.
    near: f64,
    /// How far the entity may be from where it is read.
    off: f64,
    /// A point read that is clear of `near` is one the body reaches.
    shows: bool,
}

impl Kept {
    /// Of an entity that keeps its points from `from` on.
    const fn showing(from: f64, off: f64) -> Self {
        Self {
            near: from + off,
            off,
            shows: true,
        }
    }

    /// This one and the bounding one, or this one alone where they are the same.
    fn with(self, bounding: Self) -> impl Iterator<Item = Self> {
        let same = self.near.to_bits() == bounding.near.to_bits()
            && self.off.to_bits() == bounding.off.to_bits();
        [Some(self), (!same).then_some(bounding)]
            .into_iter()
            .flatten()
    }
}

/// A straight edge.
struct Leg {
    ends: [Point3; 2],
    kept: Kept,
}

impl Leg {
    fn at(&self, f: f64) -> Point3 {
        let [a, b] = self.ends;
        if f <= 0.5 {
            a + (b - a) * f
        } else {
            b + (a - b) * (1.0 - f)
        }
    }

    /// A distance from the axis, or behind the start, just past `near`, at which a point read is kept for
    /// sure.
    fn clear_of(&self, slack: f64) -> f64 {
        self.kept.near * (1.0 + 1e-6) + 2.0 * (slack + self.kept.off)
    }
}

/// How many roundings the place of a cut of a straight edge is widened by.
const CUT_ROUNDS: f64 = 4.0;

/// A face that is searched.
struct Patch<'a> {
    face: Face<'a>,
    near: f64,
    off: f64,
    /// The rest, read when a piece of it comes up.
    open: Option<Open<'a>>,
}

/// What the search of a face keeps.
struct Open<'a> {
    uv: Extent2d,
    sides: CellSides<'a>,
    /// The sector before the start that is searched for points of the face that come up from behind. No
    /// edge comes into it.
    before: f64,
}

/// One call.
struct Search<'a> {
    body: &'a Brep,
    parts: Parts<'a>,
    about: About,
    budget: &'a mut Budget,
    stop: &'a Stop,
    /// The greatest angle a point was found at.
    least: f64,
    /// The same, rounded up and with the accuracy of what it lies on.
    floor: f64,
    /// The greatest bound of the pieces that are not halved further: close enough, or too small.
    settled: f64,
    /// Something reaches the whole turn.
    whole: bool,
    heap: BinaryHeap<Held>,
    seq: u64,
}

impl<'a> Search<'a> {
    fn run(mut self) -> Result<AngleReached, BodyqError> {
        for i in 0..self.parts.vertices.len() {
            self.pay(1)?;
            let Some(v) = self.parts.vertices.get(i) else {
                continue;
            };
            let acc = recorded(v.accuracy());
            let from = coincidence(self.body, acc);
            let at = v.point().map(Ivl::from);
            let showing = Kept::showing(from, acc.map_or(0.0, mm));
            for kept in showing.with(self.about.bounding(from, 0.0)) {
                self.reached(at, kept);
            }
        }
        let arcs = self.edges()?;
        self.search(&arcs, &mut [])?;
        if self.whole {
            return Ok(self.answer(TAU));
        }
        let mut patches = self.faces()?;
        if self.heap.is_empty() {
            let top = self.floor.max(self.settled);
            return Ok(self.answer(top));
        }
        // The rule at the start needs a sector before it that no edge comes into.
        if TAU - self.floor.max(self.settled) < NEARLY_WHOLE {
            return Ok(self.answer(TAU));
        }
        self.search(&[], &mut patches)?;
        let top = if self.whole {
            TAU
        } else {
            self.floor.max(self.settled)
        };
        Ok(self.answer(top))
    }

    fn answer(&self, top: f64) -> AngleReached {
        let at_most = if self.whole { TAU } else { top.min(TAU) };
        AngleReached {
            at_most,
            at_least: self.least.min(at_most),
        }
    }

    fn pay(&mut self, n: usize) -> Result<(), BodyqError> {
        self.stop.check()?;
        self.budget.charge(n as u64)?;
        Ok(())
    }

    /// Counts a point of the body.
    fn reached(&mut self, at: Point3<Ivl>, kept: Kept) -> Option<Place> {
        let Kept { near, off, shows } = kept;
        let p = self.about.point(at, near, off)?;
        if p.from_axis != FromAxis::On {
            self.floor = self.floor.max(p.top);
            // One that may be left out shows nothing.
            if shows && p.from_axis == FromAxis::Clear && !p.at_slab(near) {
                self.least = self.least.max(p.low);
            }
        }
        Some(p)
    }

    /// Keeps a piece to be looked at, or takes its bound as it is where that is close enough.
    fn hold(&mut self, top: f64, depth: u32, piece: Piece) {
        self.hold_to(top, depth, piece, CLOSE);
    }

    fn hold_to(&mut self, top: f64, depth: u32, piece: Piece, close: f64) {
        if top <= self.floor + close {
            self.settled = self.settled.max(top);
        } else {
            self.heap.push(Held {
                top,
                depth,
                seq: self.seq,
                piece,
            });
            self.seq += 1;
        }
    }

    /// Takes the straight edges, and lists the others for the search.
    fn edges(&mut self) -> Result<Vec<Arc<'a>>, BodyqError> {
        let mut arcs = Vec::new();
        for e in core::mem::take(&mut self.parts.edges) {
            self.pay(1)?;
            let acc = recorded(e.accuracy());
            let from = coincidence(self.body, acc);
            // The face's own image of the edge is its true side, so an edge stands off by both records.
            let mut on_faces = 0.0_f64;
            let mut least = from;
            for (i, u) in e.uses().enumerate() {
                if i % READ_PER_UNIT == 0 {
                    self.pay(1)?;
                }
                let bound = recorded(u.bound()).map_or(0.0, mm);
                on_faces = on_faces.max(bound);
                // A face not listed has no known record: nothing is left out.
                let of_face = self.parts.near.get(&u.face().id()).copied();
                least = least.min(of_face.unwrap_or(0.0));
                if let UseGeom::Point(uv) = u.geom() {
                    // A pole or the tip of a cone: where the face's surface has it.
                    let s = u.face().surface();
                    let Some(off) = carried_off(s) else {
                        self.settled = TAU;
                        continue;
                    };
                    let from = from.min(of_face.unwrap_or(0.0));
                    let kept = self
                        .about
                        .bounding(from, bound + 2.0 * off + self.about.round);
                    self.reached(s.point(*uv).map(Ivl::from), kept);
                }
            }
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                // The edge itself is its vertex.
                continue;
            };
            self.pay(curve.spans_over(interval.min(), interval.max()))?;
            let stored = stored_off(curve, *interval);
            let off = acc.map_or(0.0, mm).max(on_faces) + stored;
            let showing = Kept::showing(from.max(on_faces), off);
            let bounding = self.about.bounding(least, on_faces + stored);
            let ends = [interval.min(), interval.max()];
            let round = self.about.round;
            let line = curve.line_within_paid(*interval, round, || self.pay(1))?;
            for kept in showing.with(bounding) {
                for t in ends {
                    self.pay(1)?;
                    self.reached(curve.point_over(Ivl::from(t)), kept);
                }
                if line.is_some() {
                    self.straight(e, ends.map(|t| curve.point(t)), kept)?;
                    continue;
                }
                let top = e.bounding_box().map_or(TAU, |b| {
                    self.about
                        .place(&Look {
                            along: &|w| Some((box_along(b, w), [Ivl::whole(); 2])),
                            middle: b.mid(),
                            normal: None,
                            near: kept.near,
                            off: kept.off,
                        })
                        .map_or(TAU, |p| p.top)
                });
                self.hold(top, 0, Piece::Edge(arcs.len(), ends));
                arcs.push(Arc { curve, kept });
            }
        }
        Ok(arcs)
    }

    /// A straight edge from `ends[0]` to `ends[1]`: the angle runs one way along it, so what is kept of it
    /// reaches furthest at an end, at a cut with the cylinder about the axis or with the plane just
    /// behind the start, or it crosses the start.
    fn straight(&mut self, e: Edge<'_>, ends: [Point3; 2], kept: Kept) -> Result<(), BodyqError> {
        let near = kept.near;
        let leg = Leg { ends, kept };
        self.cuts_at_axis(&leg)?;
        let [p, q] = ends.map(|p| self.about.plan(p));
        let (behind, front, turned) = match (p[1] < -near, q[1] < -near) {
            (true, false) => (p, q, false),
            (false, true) => (q, p, true),
            _ => return Ok(()),
        };
        let rise = front[1] - behind[1];
        if front[1] <= near {
            // It ends in the plane of the start: on the start, on the axis or on the far side.
            if front[0] > near {
                self.whole = true;
                return Ok(());
            }
        } else {
            let at = behind[0] + (front[0] - behind[0]) * (-behind[1] / rise);
            // Past the axis on the far side the angle runs through half a turn.
            if at > near {
                for u in e.uses() {
                    self.pay(1)?;
                    if !self.is_flat(u.face())? {
                        self.whole = true;
                        break;
                    }
                }
                return Ok(());
            }
        }
        // Where it comes within coincidence of the start's plane from behind, not on the start.
        let slack = CUT_ROUNDS * self.about.round;
        let share = |depth: f64| {
            let f = (-depth - behind[1]) / rise;
            if turned { 1.0 - f } else { f }
        };
        let (a, b) = (share(near + slack), share(near - slack));
        self.cut(&leg, [a.min(b), a.max(b)])?;
        self.shown(&leg, share(leg.clear_of(slack)))
    }

    /// The cuts of a straight edge with the cylinder within which points have no angle.
    fn cuts_at_axis(&mut self, leg: &Leg) -> Result<(), BodyqError> {
        let Kept { near, off, .. } = leg.kept;
        let [p, q] = leg.ends.map(|p| self.about.plan(p));
        let slack = CUT_ROUNDS * self.about.round;
        let d = [q[0] - p[0], q[1] - p[1]];
        let len = fmath::hypot(d[0], d[1]);
        let Some(u) = unit2(d).filter(|_| len > near) else {
            // It hardly moves across the axis: its place as it is.
            if fmath::hypot(p[0], p[1]) <= near + len + slack {
                self.cut(leg, [0.0, 1.0])?;
            }
            return Ok(());
        };
        let foot = -(p[0] * u[0] + p[1] * u[1]);
        let height = (p[0] * u[1] - p[1] * u[0]).abs();
        if near <= 0.0 {
            // What is left out here is not known: where the edge may meet the axis it may have any angle.
            let past = foot - foot.clamp(0.0, len);
            if fmath::hypot(height, past) <= off + slack {
                self.settled = TAU;
            }
            return Ok(());
        }
        let half = |r: f64, h: f64| ((r - h) * (r + h)).max(0.0).sqrt();
        let (least, most) = ((height - slack).max(0.0), height + slack);
        if least > near + slack {
            return Ok(());
        }
        let (from, to) = (half(near - slack, most), half(near + slack, least));
        let clear = leg.clear_of(slack);
        for way in [-1.0, 1.0] {
            let (a, b) = (foot + way * from, foot + way * to);
            let over = [(a.min(b) - slack) / len, (a.max(b) + slack) / len];
            self.cut(leg, over)?;
            if clear > height {
                self.shown(leg, (foot + way * half(clear, height)) / len)?;
            }
            if least <= off {
                // Moved by what it may be off, the line may pass the axis on either side, and the angle run
                // either way: all of it past the cut.
                let [from, to] = over;
                let past = if way > 0.0 { [from, 1.0] } else { [0.0, to] };
                if past[0] < past[1] {
                    self.cut(leg, past)?;
                }
            }
        }
        Ok(())
    }

    /// Bounds what the stretch `over` of a straight edge reaches, as far as it lies on it.
    fn cut(&mut self, leg: &Leg, over: [f64; 2]) -> Result<(), BodyqError> {
        let [a, b] = over.map(|f| f.clamp(0.0, 1.0));
        // One past an end misses the edge; `a` and `b` are the same end then.
        if over[1] < 0.0 || over[0] > 1.0 {
            return Ok(());
        }
        self.pay(1)?;
        let [from, to] = [a, b].map(|f| leg.at(f).map(Ivl::from));
        let place = self.about.place(&Look {
            along: &|w| {
                Some((
                    along_point(from, w).hull(along_point(to, w)),
                    [Ivl::whole(); 2],
                ))
            },
            middle: leg.at(0.5 * (a + b)),
            normal: None,
            near: leg.kept.near,
            off: leg.kept.off + self.about.round,
        });
        let top = match place {
            Some(p) if p.from_axis == FromAxis::On => 0.0,
            Some(p) => p.top,
            None => TAU,
        };
        self.settled = self.settled.max(top);
        Ok(())
    }

    /// Reads the point at `f` of a straight edge, if it is on it: one beside a cut shows what is reached there.
    fn shown(&mut self, leg: &Leg, f: f64) -> Result<(), BodyqError> {
        if (0.0..=1.0).contains(&f) {
            self.pay(1)?;
            let off = leg.kept.off + self.about.round;
            self.reached(leg.at(f).map(Ivl::from), Kept { off, ..leg.kept });
        }
        Ok(())
    }

    /// Whether the face lies in one plane, to rounding.
    fn is_flat(&mut self, face: Face<'_>) -> Result<bool, BodyqError> {
        let s = face.surface();
        match s {
            Surface::Plane(_) => Ok(true),
            Surface::Nurbs(_) => {
                self.read_region(face)?;
                let Some(uv) = face.uv_box() else {
                    return Ok(false);
                };
                let (lo, hi, mid) = (uv.min(), uv.max(), uv.mid());
                let Some(n) = s.normal(mid, ABOVE) else {
                    return Ok(false);
                };
                let over = [Ivl::new(lo.x, hi.x), Ivl::new(lo.y, hi.y)];
                let tol = 16.0 * self.about.round;
                let plane = (s.point(mid), n.as_vec());
                net_on_plane_by(s, over, plane, tol, |k| {
                    self.pay(usize::try_from(k).unwrap_or(usize::MAX))
                })
            }
            _ => Ok(false),
        }
    }

    /// Reads the region of a face, paid for.
    fn read_region(&mut self, face: Face<'_>) -> Result<(), BodyqError> {
        face.read_region_within(self.budget, self.stop)
            .map_err(|e| match e {
                CurveError::Exhausted(x) => BodyqError::of_budget(x),
                CurveError::Stopped => BodyqError::Cancelled,
                _ => BodyqError::Defect(BodyqDefect::NoUvBox { face: face.id() }),
            })
    }

    /// The faces that may reach further than the edges.
    fn faces(&mut self) -> Result<Vec<Patch<'a>>, BodyqError> {
        let mut patches = Vec::new();
        for face in core::mem::take(&mut self.parts.faces) {
            self.pay(1)?;
            // On a plane the angle has no greatest value inside.
            if matches!(face.surface(), Surface::Plane(_)) {
                continue;
            }
            let near = self.parts.near.get(&face.id()).copied().unwrap_or(0.0);
            let look = |b, off| {
                self.about.place(&Look {
                    along: &|w| Some((box_along(b, w), [Ivl::whole(); 2])),
                    middle: b.mid(),
                    normal: None,
                    near,
                    off,
                })
            };
            // Its edges are read for themselves.
            let top = face
                .surface_box()
                .and_then(|b| look(b, 0.0))
                .map_or(TAU, |p| p.top);
            if top <= self.floor || self.is_flat(face)? {
                continue;
            }
            let Some(off) = carried_off(face.surface()) else {
                // How far its enclosures may be off is not known: its box stands for it.
                self.settled = self.settled.max(top);
                continue;
            };
            self.hold(top, 0, Piece::Face(patches.len(), None));
            let off = 2.0 * off;
            patches.push(Patch {
                face,
                near: self.about.bounding(near, off).near,
                off,
                open: None,
            });
        }
        Ok(patches)
    }

    /// Halves the pieces held until none may pass what is reached by more than [`CLOSE`].
    fn search(&mut self, arcs: &[Arc<'a>], patches: &mut [Patch<'a>]) -> Result<(), BodyqError> {
        let before = (0.5 * (TAU - self.floor.max(self.settled))).min(BEFORE_START);
        while !self.whole
            && let Some(h) = self.heap.pop()
        {
            if h.top <= (self.floor + CLOSE).max(self.settled) {
                self.settled = self.settled.max(h.top);
                break;
            }
            match h.piece {
                Piece::Edge(k, over) => {
                    if let Some(arc) = arcs.get(k) {
                        self.edge_piece(arc, k, over, &h)?;
                    }
                }
                Piece::Face(k, cell) => {
                    if let Some(p) = patches.get_mut(k) {
                        self.face_piece(p, k, cell, &h, before)?;
                    }
                }
            }
            if self.least > TAU - NEARLY_WHOLE {
                self.whole = true;
            }
        }
        self.heap.clear();
        Ok(())
    }

    /// Whether points of one connected piece, none of it behind the axis, lie on both sides of the start:
    /// one behind it, another on it or in front.
    fn crosses(&self, along: &dyn Fn(Vec3) -> Option<Heights>, near: f64, at: &[Point3]) -> bool {
        let x = self.about.x;
        let clear = along(x).is_some_and(|(r, _)| {
            let o = along_point(self.about.origin.map(Ivl::from), x);
            (r - o).lo > near + self.about.round
        });
        let behind = |p: &Point3| self.about.plan(*p)[1] < -near;
        clear && at.iter().any(behind) && !at.iter().all(behind)
    }

    fn edge_piece(
        &mut self,
        arc: &Arc<'_>,
        k: usize,
        [a, b]: [f64; 2],
        h: &Held,
    ) -> Result<(), BodyqError> {
        let mid = 0.5 * (a + b);
        let c = arc.curve;
        self.pay(c.spans_over(a, b))?;
        let form = CurveForm::new(c, [a, b]);
        let along = |w: Vec3| Some(form.along(w));
        let tangent = form.d;
        let flat = self
            .about
            .flat(Vec3::new(tangent.x.mid(), tangent.y.mid(), tangent.z.mid()));
        let place = self.about.place(&Look {
            along: &along,
            middle: c.point(mid),
            normal: Some(self.about.across([-flat[1], flat[0]])),
            near: arc.kept.near,
            off: arc.kept.off,
        });
        let mut top = h.top;
        let mut close = CLOSE;
        if let Some(p) = place {
            if p.from_axis == FromAxis::On {
                return Ok(());
            }
            top = top.min(p.top);
            close = p.close;
            if p.across && self.crosses(&along, arc.kept.near, &[a, mid, b].map(|t| c.point(t))) {
                self.whole = true;
                return Ok(());
            }
            // The ends of every piece were read where it was cut. Across the start, or where the points left
            // out behind it begin, they do not say all.
            let one_way = p.slopes.first().is_some_and(|s| excludes_zero(*s));
            if one_way && p.from_axis == FromAxis::Clear && !p.across && !p.at_slab(arc.kept.near) {
                return Ok(());
            }
        }
        if top <= self.floor {
            return Ok(());
        }
        self.reached(c.point_over(Ivl::from(mid)), arc.kept);
        if h.depth >= MAX_DEPTH || mid <= a || mid >= b {
            self.settled = self.settled.max(top);
            return Ok(());
        }
        self.hold_to(top, h.depth + 1, Piece::Edge(k, [a, mid]), close);
        self.hold_to(top, h.depth + 1, Piece::Edge(k, [mid, b]), close);
        Ok(())
    }

    /// Reads the region of a face, and whether an edge of it comes near the start.
    fn open(&mut self, face: Face<'a>, near: f64, before: f64) -> Result<Open<'a>, BodyqError> {
        self.read_region(face)?;
        let uv = face
            .uv_box()
            .ok_or_else(|| BodyqError::Defect(BodyqDefect::NoUvBox { face: face.id() }))?;
        // This only chooses how wide the sector is: any width up to `before` holds, but a narrow one is
        // costly along an edge on the start. So samples do.
        let mut at_start = false;
        for u in face.uses() {
            self.pay(1)?;
            if let EdgeShape::Curve { curve, interval } = u.edge().shape() {
                at_start |= (0..=8).any(|i| {
                    let t = interval.min() + interval.length() * f64::from(i) / 8.0;
                    let [x, y] = self.about.plan(curve.point(t));
                    x > near && y >= -near && y <= x * before
                });
            }
        }
        Ok(Open {
            uv,
            sides: face.cell_sides(),
            before: if at_start {
                before
            } else {
                before.min(NEARLY_WHOLE)
            },
        })
    }

    fn face_piece(
        &mut self,
        patch: &mut Patch<'a>,
        k: usize,
        cell: Option<Extent2d>,
        h: &Held,
        before: f64,
    ) -> Result<(), BodyqError> {
        let (near, off, face) = (patch.near, patch.off, patch.face);
        let showing = Kept::showing(near + off, off);
        let open = match patch.open.as_mut() {
            Some(o) => o,
            None => patch.open.insert(self.open(face, near, before)?),
        };
        let cell = cell.unwrap_or(open.uv);
        let s = face.surface();
        // Read past a line where the slope may step, as `tight_box` does (PF10912).
        let read = s.past_steps(cell, open.uv);
        self.pay(s.along_patches(read.uv, MANY).unwrap_or(UNCOUNTED))?;
        let on_one = one_patch(s, read.uv);
        let form = if on_one.is_some() {
            None
        } else {
            s.along_form(read.uv)
        };
        let along = |w: Vec3| {
            if let Some((n, spans)) = on_one {
                return net_heights(n, spans, read.uv, w);
            }
            let a = form.as_ref()?.along(w)?;
            Some((a.range, [a.du, a.dv]))
        };
        let mid = cell.mid();
        let place = self.about.place(&Look {
            along: &along,
            middle: s.point(mid),
            normal: s.normal(mid, ABOVE).map(UnitVec3::as_vec),
            near,
            off,
        });
        let mut top = h.top;
        let mut rates = [f64::INFINITY; 2];
        let mut across = true;
        let mut flat = false;
        let mut close = CLOSE;
        if let Some(p) = place {
            if p.from_axis == FromAxis::On {
                return Ok(());
            }
            top = top.min(p.top);
            close = p.close;
            let told = [
                read.told(ParamAxis::U, p.slopes[0]),
                read.told(ParamAxis::V, p.slopes[1]),
            ];
            let one_way = p.from_axis == FromAxis::Clear && told.into_iter().any(excludes_zero);
            // It may hold a point that comes up to the start from behind.
            let mut open_end = false;
            if p.behind(near)
                && let Some((_, rise)) = p.start
            {
                let far = near / fmath::sin(open.before);
                if p.holds_before(open.before) {
                    let rises = [
                        read.told(ParamAxis::U, rise[0]),
                        read.told(ParamAxis::V, rise[1]),
                    ];
                    let searched =
                        p.holds(TAU - open.before) || !rises.into_iter().any(excludes_zero);
                    open_end = searched;
                    if searched {
                        // Asked whatever other faces reach.
                        top = TAU;
                    }
                }
                // This near to the axis the points left out behind the start begin before that sector.
                open_end |= p.least_r <= far;
            }
            if one_way && !open_end {
                return Ok(());
            }
            if top <= self.floor {
                return Ok(());
            }
            rates = p.rates;
            across = p.across;
            flat = p.sector[1] - p.sector[0] <= CLOSE;
        } else {
            top = TAU;
        }
        let side = open
            .sides
            .side_of_by(cell, charge(self.stop, self.budget))?;
        if side == Some(UvSide::Outside) {
            return Ok(());
        }
        let inside = side == Some(UvSide::Inside);
        let (lo, hi) = (cell.min(), cell.max());
        if inside && across {
            let corners = [
                lo,
                hi,
                Point2::new(lo.x, hi.y),
                Point2::new(hi.x, lo.y),
                mid,
            ];
            if self.crosses(&along, near, &corners.map(|c| s.point(c))) {
                self.whole = true;
                return Ok(());
            }
        }
        if inside
            || open
                .sides
                .side_of_point_by(mid, charge(self.stop, self.budget))?
                == Some(UvSide::Inside)
        {
            let at = s
                .along_form(Extent2d::from_corners(mid, mid).unwrap_or(cell))
                .and_then(|f| {
                    let [x, y, z] = [
                        Vec3::new(1.0, 0.0, 0.0),
                        Vec3::new(0.0, 1.0, 0.0),
                        Vec3::new(0.0, 0.0, 1.0),
                    ]
                    .map(|w| f.range_along(w));
                    Some(Point3::new(x?, y?, z?))
                });
            if let Some(p) = at.and_then(|at| self.reached(at, showing))
                && p.from_axis == FromAxis::Clear
                && !p.at_slab(showing.near)
                && p.low >= TAU - open.before
            {
                // A point in the sector no edge comes into.
                self.whole = true;
                return Ok(());
            }
        }
        let (w, d) = (hi.x - lo.x, hi.y - lo.y);
        let moved = [rates[0] * w, rates[1] * d];
        let all = (
            open.uv.max().x - open.uv.min().x,
            open.uv.max().y - open.uv.min().y,
        );
        // The side that moves the angle most; for a piece at the edge that hardly moves it, the longer
        // one, so that its side of the edge shows.
        let by_u = if moved.into_iter().all(f64::is_finite) && (inside || !flat) {
            moved[0] >= moved[1]
        } else {
            w * all.1 >= d * all.0
        };
        let halves = if by_u {
            [
                Extent2d::from_bounds(lo.x, lo.y, mid.x, hi.y),
                Extent2d::from_bounds(mid.x, lo.y, hi.x, hi.y),
            ]
        } else {
            [
                Extent2d::from_bounds(lo.x, lo.y, hi.x, mid.y),
                Extent2d::from_bounds(lo.x, mid.y, hi.x, hi.y),
            ]
        };
        let cut = if by_u {
            lo.x < mid.x && mid.x < hi.x
        } else {
            lo.y < mid.y && mid.y < hi.y
        };
        match halves {
            [Some(a), Some(b)] if cut && h.depth < MAX_DEPTH => {
                self.hold_to(top, h.depth + 1, Piece::Face(k, Some(a)), close);
                self.hold_to(top, h.depth + 1, Piece::Face(k, Some(b)), close);
            }
            _ => self.settled = self.settled.max(top),
        }
        Ok(())
    }
}

/// The net a surface is, and the patch of it that all of `uv` lies on; `None` where there is no such patch.
fn one_patch(s: &Surface, uv: Extent2d) -> Option<(&NurbsSurface<3>, [usize; 2])> {
    let n: &NurbsSurface<3> = match s {
        Surface::Nurbs(n) => n,
        Surface::Procedural(p) => p.exact_net()?,
        _ => return None,
    };
    let (lo, hi) = (uv.min(), uv.max());
    let span = |axis, a: f64, b: f64| {
        let k = n.knot_vector(axis);
        let first = k.span(a, Approach::Above).ok()?;
        (first == k.span(b, Approach::Below).ok()?).then_some(first)
    };
    let spans = [
        span(ParamAxis::U, lo.x, hi.x)?,
        span(ParamAxis::V, lo.y, hi.y)?,
    ];
    // Its own weights alone: this is asked for every piece.
    let [first_u, first_v] = [(ParamAxis::U, spans[0]), (ParamAxis::V, spans[1])]
        .map(|(axis, s)| s.checked_sub(n.knot_vector(axis).degree()));
    let (first_u, first_v) = (first_u?, first_v?);
    let positive = n.weights().is_none_or(|w| {
        let across = n.knot_vector(ParamAxis::V).point_count();
        (first_u..=spans[0]).all(|i| {
            w.points()
                .get(i * across + first_v..=i * across + spans[1])
                .is_some_and(|row| row.iter().all(|w| *w > 0.0))
        })
    });
    (positive && lo.x < hi.x && lo.y < hi.y).then_some((n, spans))
}

/// The heights along `w` of a part of a net on one patch, and their slopes, by the control points of the
/// part itself put along `w`. Boxes of the part's slopes along the world's axes are off by the
/// product of its sides where the part lies aslant, and beside the axis a height that is off turns the
/// sector far: a slanted spline rod that touches the axis was cut into millions of pieces by them.
fn net_heights(n: &NurbsSurface<3>, spans: [usize; 2], uv: Extent2d, w: Vec3) -> Option<Heights> {
    let over = [
        Ivl::new(uv.min().x, uv.max().x),
        Ivl::new(uv.min().y, uv.max().y),
    ];
    let onto = [[w.x, w.y, w.z], [0.0; 3], [0.0; 3]];
    let jet = n.partials_over_piece_mapped::<1>(spans, over, &onto)?;
    let [h, _, _] = jet.point();
    let ([du, _, _], [dv, _, _]) = (jet.get(1, 0)?, jet.get(0, 1)?);
    h.is_finite().then_some((h, [du, dv]))
}

/// An accuracy in mm.
fn mm(a: Accuracy) -> f64 {
    a.length().mm()
}

/// Whether `v` keeps one sign.
fn excludes_zero(v: Ivl) -> bool {
    v.lo > 0.0 || v.hi < 0.0
}

/// A part of a curve, read along any direction.
struct CurveForm<'a> {
    curve: &'a Curve,
    over: [f64; 2],
    mid: Point3<Ivl>,
    d: Vec3<Ivl>,
    all: Point3<Ivl>,
}

impl<'a> CurveForm<'a> {
    fn new(curve: &'a Curve, over: [f64; 2]) -> Self {
        let [a, b] = over;
        let cell = Ivl::new(a, b);
        Self {
            curve,
            over,
            mid: curve.point_over(Ivl::from(0.5 * (a + b))),
            d: curve.jet_over::<Ivl, 1>(cell, Approach::Above).d[0],
            all: curve.point_over(cell),
        }
    }

    /// The heights along `w`, and their slope: about the middle by the slope, met with the curve's
    /// own form, which has no width along a direction the curve does not move in.
    fn along(&self, w: Vec3) -> Heights {
        let [a, b] = self.over;
        let dot = |v: Vec3<Ivl>| v.x * Ivl::from(w.x) + v.y * Ivl::from(w.y) + v.z * Ivl::from(w.z);
        let half = Ivl::from(b) - Ivl::from(a);
        let slope = dot(self.d);
        let met = |r: Ivl, s: Ivl| {
            if r.is_finite() && s.is_finite() {
                r.meet(s).unwrap_or(r)
            } else if r.is_finite() {
                r
            } else {
                s
            }
        };
        // Half the length and a little for the middle's rounding.
        let reach = half.hi * (0.5 + 1e-15);
        let mean = along_point(self.mid, w) + slope * Ivl::new(-reach, reach);
        let range = met(along_point(self.all, w), mean);
        let (own, slope) = self.own(w, slope);
        (
            own.map_or(range, |o| met(range, o)),
            [slope, Ivl::from(0.0)],
        )
    }

    /// The heights along `w` by the curve's own form: a conic's three terms, or a spline's
    /// control points; and the slope, which a conic's terms give too.
    fn own(&self, w: Vec3, slope: Ivl) -> (Option<Ivl>, Ivl) {
        let [a, b] = self.over;
        let (frame, rx, ry, turn) = match self.curve {
            Curve::Circle(c) => {
                let r = c.radius().mm();
                (c.frame(), r, r, c.sense().sign())
            }
            Curve::Ellipse(e) => (
                e.frame(),
                e.semi_x().mm(),
                e.semi_y().mm(),
                e.sense().sign(),
            ),
            Curve::Nurbs(n) => return (hull_along(n, a, b, w), slope),
            _ => return (None, slope),
        };
        let exact = |v: Vec3| {
            Ivl::from(v.x) * Ivl::from(w.x)
                + Ivl::from(v.y) * Ivl::from(w.y)
                + Ivl::from(v.z) * Ivl::from(w.z)
        };
        let p = Ivl::from(rx) * exact(frame.x().as_vec());
        let q = Ivl::from(turn * ry) * exact(frame.y().as_vec());
        let (sin, cos) = Trig::sin_cos(Ivl::new(a, b));
        let c = exact(frame.origin().to_vec());
        let turned = q * cos - p * sin;
        (
            Some(c + p * cos + q * sin),
            slope.meet(turned).unwrap_or(slope),
        )
    }
}

/// The heights along `w` of the control points that `[a, b]` of the curve is a mean of; `None` where a weight is not
/// above zero.
fn hull_along(n: &scx_nurbs::NurbsCurve<3>, a: f64, b: f64, w: Vec3) -> Option<Ivl> {
    let kv = n.knot_vector();
    let first = kv.span(a, Approach::Above).ok()?;
    let last = kv.span(b, Approach::Below).ok()?.max(first);
    let from = first.checked_sub(n.degree())?;
    if let Some(ws) = n.weights()
        && ws.get(from..=last)?.iter().any(|x| x.is_nan() || *x <= 0.0)
    {
        return None;
    }
    n.points()
        .get(from..=last)?
        .iter()
        .map(|&[x, y, z]| {
            Ivl::from(x) * Ivl::from(w.x)
                + Ivl::from(y) * Ivl::from(w.y)
                + Ivl::from(z) * Ivl::from(w.z)
        })
        .reduce(Ivl::hull)
        // The points of a rational curve are its rounded quotients.
        .map(|r| Ivl::new(widen(r.lo, false), widen(r.hi, true)))
}

/// `x` moved out by a few ulps.
fn widen(x: f64, up: bool) -> f64 {
    let by = x.abs() * 4.0 * f64::EPSILON;
    if up { x + by } else { x - by }
}
