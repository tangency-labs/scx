// Written for solidcorex. Apache-2.0.
//! The exact wrap of profiles round a cylindrical wall, outside or in a bore (research 88
//! `PT38b`; the pin's `emboss_cylinder`, `emboss_cylinder_at`, `infer_cylinder_emboss`,
//! `has_cylinder_emboss_wall`, `emboss_impl`).
//!
//! The sketch plane touches the wall along a line. Each profile is laid on the wall by arc
//! length from that line and keeps an exact radial depth: the prism of the profile in the
//! sketch plane, from the wall's radius to the raised or sunk one, is bent round the axis
//! ([`VolumeMap::Bend`] at the wall's radius, research 86 FE5a/FE5b), and the bent prisms are
//! joined to or cut from the body in one Boolean. The pin builds the same faces by editing
//! the record (the wall face loses the footprints, each profile adds its walls and cap); here
//! the bend makes every face and the Boolean puts them in (research 88, "`PT38b` as built").
//!
//! Lines along the wall's arc length or its axis, arcs and circles build; a slanted or
//! free-form edge bends to a helicoid wall, a NURBS face the Boolean does not take yet, and is
//! refused by the Boolean's cause (Open).
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `emboss_cylinder`, `emboss_cylinder_at` | [`emboss_cylinder`] with [`CylinderEmboss::at`] `None` or `Some` |
//! | `infer_cylinder_emboss` | [`infer_cylinder_emboss`] |
//! | `has_cylinder_emboss_wall` | [`has_cylinder_emboss_wall`] |
//! | `emboss_impl`: the wall's choice, its bounds, the depth and pick checks, the profiles' clearance | private `chosen_wall`, `place` (whole) |
//! | `emboss_impl`: the record edit (`Wrap::wrapped_loop`, `OnForm`, the cap's form, `swept`, `reversed`, the patches) | the bend of an extruded prism ([`scx_deform::deform`]) and one Boolean |
//! | `complete_wall`, `rectangular_wall`, `face_axial_bounds`, `wall_angles` | private `complete_wall`, `rectangular_wall`, the module's `axial_bounds`, `wall_angles` |
//! | `wall_outline`, `WallEdge`, `WallLoop`, `on_face`, `holds` (PF114, #24713: a wall a slanted flat, a slot or a notch bounds) | private `outline`: the boundary read exactly (lines, circles, and a plane's cut as its cosine), each profile segment clear of every edge, each profile on the face |
//! | `wall_sector` and `meets` (the broad check, then each profile's `swept` solid) | one check of the bent tools on a partial wall (`meets`) |
//! | `on_wall`, `seg_box`, `clear_within`, `profile_interval_overlaps` | private `Laid` and `reach` (a segment's exact extent along a direction) |
//! | `crossings`, `bernstein_roots`, `derivative_bounds`, `across_bounds`, `polynomial_bounds`, `fit_spans`, `param_rate`, `newell`, `split_single`, `segs_meet` | not needed: the bend's fits (FE5b) replace the pin's fitted edges, and the extrude takes a loop of one circle |
//! | `validate_profiles` | the profile's own checks are `Region::new`'s; profiles that overlap are joined by the Boolean, not refused (decision 3) |
//! | a profile drawn round a window of a partial wall: refused sunk, built over the window raised | the window stays open (Brett, D105): raised, the profile is cut from the slab over the wall (`slab`, as [`emboss`](super::emboss) cuts it) |
//! | `emboss/{chain, flat, strip}`: the developable strip across a plane tangent to a partial outside wall | not ported: a profile past the wall's side is [`EmbossCause::CrossesEdge`] (Open: the piecewise map) |

use core::f64::consts::{PI, TAU};
use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, closest_to_point};
use scx_boolean::{BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Mm, Report, Warning, WarningKind};
use scx_brep::{Brep, Carry, EdgeId, EdgeShape, Entity, FaceId, FaceSide, carry};
use scx_check::Contacts;
use scx_deform::{DeformError, deform};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::{Bend, Surface, VolumeMap};

use super::{
    EmbossCause, EmbossError, MAX_COORD, Miss, Missed, axial_bounds, fail, finite, slab,
    wall_angles,
};

mod outline;
mod within;

use crate::error::Feature;
use crate::error::Stage;
use crate::exit::{Featured, exit_since};
use outline::{Held, Lies, WallLoop};
use within::Within;

/// The most profiles one wrap takes (the pin's).
pub const MAX_WRAP_PROFILES: usize = 64;
/// The most segments over every loop of every profile (the pin's).
const MAX_SEGMENTS: usize = 4096;
/// The most faces and edges of a body searched for its wall (the pin's).
const MAX_FACES: usize = 50_000;
/// The most faces of a body taken as a complete cylinder or sleeve (the pin's).
const WHOLE_FACES: usize = 16;

/// A wrap of profiles round a cylindrical wall the sketch plane touches.
#[derive(Debug, Clone, Copy)]
pub struct CylinderEmboss<'a> {
    /// The profiles, each a region in `plane`'s x, y plane.
    pub regions: &'a [Region],
    /// The sketch plane, touching the wall along a line; outside, its normal points away
    /// from the axis.
    pub plane: Frame,
    /// A saved pick on the wall, which names it where several walls touch the plane.
    pub at: Option<Point3>,
    /// Raised (`> 0`: away from the axis outside, towards it in a bore) or sunk, in mm.
    pub depth: f64,
}

/// A cylindrical wall the sketch touches: its axis, radius and side, the direction from the
/// axis to the line of contact and the angles its face spans about it.
#[derive(Debug, Clone, Copy)]
struct Wall {
    face: FaceId,
    o: Point3,
    axis: Vec3,
    r: f64,
    outside: bool,
    radial: Vec3,
    /// `axis x radial`: the way arc length runs round the wall.
    round: Vec3,
    /// The face's angles about `radial`, towards `round`.
    angles: (f64, f64),
}

/// What a complete cylinder or coaxial sleeve gives the wrap: the heights of its endcaps and,
/// across the material, the largest bore radius (outside) or the smallest outside radius (in
/// a bore).
#[derive(Debug, Clone, Copy)]
struct Whole {
    lo: f64,
    hi: f64,
    inner: f64,
    outer: f64,
}

/// The coaxial cylinder of a face, and whether its material is inside it (an outside wall).
pub(super) fn cylinder_of(body: &Brep, face: FaceId) -> Option<(Point3, Vec3, f64, bool)> {
    let f = body.face(face)?;
    let Surface::Cylinder(c) = f.surface() else {
        return None;
    };
    let (front, back) = (
        f.shell(FaceSide::Front).region().is_solid(),
        f.shell(FaceSide::Back).region().is_solid(),
    );
    if front == back {
        return None;
    }
    // The natural normal points into the front side, away from the axis when forward.
    let outward = c.sense() == Sense::Forward;
    Some((
        c.frame().origin(),
        Vec3::from(c.frame().z()),
        c.radius().mm(),
        outward == back,
    ))
}

/// The plane through the sketch's points: the sketch frame's x and y.
#[derive(Debug, Clone, Copy)]
struct Laid {
    /// The sketch's x and y read round the wall (arc length) and along the axis.
    x: Vec2,
    y: Vec2,
    /// The sketch origin's arc length and height.
    at: Vec2,
}

impl Laid {
    fn new(plane: &Frame, o: Point3, round: Vec3, axis: Vec3) -> Self {
        let (px, py) = (Vec3::from(plane.x()), Vec3::from(plane.y()));
        let rel = plane.origin() - o;
        Self {
            x: Vec2::new(px.dot(round), px.dot(axis)),
            y: Vec2::new(py.dot(round), py.dot(axis)),
            at: Vec2::new(rel.dot(round), rel.dot(axis)),
        }
    }

    /// A sketch point's arc length and height on the wall.
    fn point(&self, p: Point2) -> Vec2 {
        self.at + self.x * p.x + self.y * p.y
    }

    /// The sketch point that [`Laid::point`] lays at `q`: the sketch touches the wall, so its axes keep
    /// their lengths and stay square to one another.
    fn back(&self, q: Vec2) -> Point2 {
        Point2::ORIGIN + self.pull(q - self.at)
    }

    /// The sketch direction that reads as `d` (arc length, height) on the wall.
    fn pull(&self, d: Vec2) -> Vec2 {
        Vec2::new(self.x.dot(d), self.y.dot(d))
    }

    /// The sketch laid `dx` of arc length further round the wall.
    fn moved(&self, dx: f64) -> Self {
        Self {
            at: self.at + Vec2::new(dx, 0.0),
            ..*self
        }
    }

    /// The extent of `region`'s outer loop, as [`Laid::extent`].
    fn region_extent(&self, region: &Region, which: usize) -> (f64, f64) {
        region
            .outer()
            .segments()
            .iter()
            .map(|s| self.extent(s, which))
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), (a, b)| {
                (l.min(a), h.max(b))
            })
    }

    /// The extent of `seg` along the wall's arc length (`which = 0`) or height (`1`).
    fn extent(&self, seg: &Segment, which: usize) -> (f64, f64) {
        let d = if which == 0 {
            Vec2::new(1.0, 0.0)
        } else {
            Vec2::new(0.0, 1.0)
        };
        let base = if which == 0 { self.at.x } else { self.at.y };
        let (lo, hi) = reach(seg, self.pull(d));
        (base + lo, base + hi)
    }
}

/// The least and greatest of `p . d` over a segment: exact for lines, arcs and circles, the
/// control polygon's for a cubic, a hyperbola arc and a Bezier, and the major circle's for an
/// ellipse (each holds the curve).
pub(super) fn reach(seg: &Segment, d: Vec2) -> (f64, f64) {
    let along = |p: Point2| p.x * d.x + p.y * d.y;
    let span = |pts: &[Point2]| {
        pts.iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), p| {
                (l.min(along(*p)), h.max(along(*p)))
            })
    };
    match *seg {
        Segment::Line { start, end } => span(&[start, end]),
        Segment::Cubic { start, c1, c2, end } => span(&[start, c1, c2, end]),
        // a hyperbola arc (positive weight) and a Bezier lie in their control hulls
        Segment::Conic {
            start, apex, end, ..
        } => span(&[start, apex, end]),
        Segment::Bezier(b) => span(b.controls()),
        Segment::Circle { centre, radius, .. } => {
            let (c, k) = (along(centre), radius * d.length());
            (c - k, c + k)
        }
        Segment::Ellipse { centre, major, .. } => {
            let (c, k) = (along(centre), major.length() * d.length());
            (c - k, c + k)
        }
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let (mut lo, mut hi) = span(&[start, end]);
            let r = (start - centre).length();
            let angle = |p: Point2| fmath::atan2(p.y - centre.y, p.x - centre.x);
            let (a0, a1) = (angle(start), angle(end));
            // the sweep from start to end in the arc's sense
            let sweep = match sense {
                Sense::Forward => (a1 - a0).rem_euclid(TAU),
                Sense::Reversed => (a0 - a1).rem_euclid(TAU),
            };
            let dir = fmath::atan2(d.y, d.x);
            for extreme in [dir, dir + PI] {
                let from = match sense {
                    Sense::Forward => (extreme - a0).rem_euclid(TAU),
                    Sense::Reversed => (a0 - extreme).rem_euclid(TAU),
                };
                if from <= sweep {
                    let (s, c) = fmath::sin_cos(extreme);
                    let v = along(centre + Vec2::new(c, s) * r);
                    lo = lo.min(v);
                    hi = hi.max(v);
                }
            }
            (lo, hi)
        }
        _ => (f64::NEG_INFINITY, f64::INFINITY),
    }
}

/// Every segment of every loop of a region.
pub(super) fn segments(r: &Region) -> impl Iterator<Item = &Segment> {
    r.outer()
        .segments()
        .iter()
        .chain(r.holes().iter().flat_map(scx_planar::Loop::segments))
}

/// The body as a complete cylinder or coaxial sleeve round the wall: one shell of at most 16
/// faces, each the wall, a coaxial wall across the material, or one of two planar endcaps
/// square to the axis. `None` for any other body (a partial wall).
fn complete_wall(body: &Brep, w: &Wall, tol: f64) -> Option<Whole> {
    if body.shells().len() != 1 || body.faces().len() > WHOLE_FACES {
        return None;
    }
    let mut caps = Vec::new();
    let (mut inner, mut outer) = (0.0_f64, f64::INFINITY);
    for f in body.faces() {
        match f.surface() {
            Surface::Plane(pl) => {
                let n = Vec3::from(pl.frame().z());
                if n.dot(w.axis).abs() <= 1.0 - 1e-8 {
                    return None;
                }
                caps.push((pl.frame().origin() - w.o).dot(w.axis));
            }
            Surface::Cylinder(_) => {
                let (co, ca, cr, outside) = cylinder_of(body, f.id())?;
                let off = (co - w.o) - w.axis * (co - w.o).dot(w.axis);
                if ca.dot(w.axis).abs() <= 1.0 - 1e-8 || off.length() >= tol * 10.0 {
                    return None;
                }
                if outside == w.outside {
                    if (cr - w.r).abs() > tol * 10.0 {
                        return None;
                    }
                } else if w.outside {
                    inner = inner.max(cr);
                } else {
                    outer = outer.min(cr);
                }
            }
            _ => return None,
        }
    }
    let [a, b] = caps.as_slice() else {
        return None;
    };
    Some(Whole {
        lo: a.min(*b),
        hi: a.max(*b),
        inner,
        outer,
    })
}

/// Whether the wall face is a rectangle in angle and height: one loop of four uses, two
/// circles about the axis and two lines (or a whole turn's two circles and its seam twice). How many uses a
/// loop has is known without a walk, so no more than four are read.
fn rectangular_wall(body: &Brep, face: FaceId, axis: Vec3) -> bool {
    let Some(f) = body.face(face) else {
        return false;
    };
    let mut loops = f.loops();
    if loops.len() != 1 || loops.next().is_none_or(|l| l.uses().len() != 4) {
        return false;
    }
    let mut arcs = 0;
    for u in f.uses() {
        let Some(e) = body.edge(u.record().edge) else {
            return false;
        };
        match e.shape() {
            EdgeShape::Curve {
                curve: scx_curve::Curve::Line(_),
                ..
            } => {}
            EdgeShape::Curve {
                curve: scx_curve::Curve::Circle(c),
                ..
            } => {
                if Vec3::from(c.frame().z()).dot(axis).abs() < 1.0 - 1e-9 {
                    return false;
                }
                arcs += 1;
            }
            _ => return false,
        }
    }
    arcs == 2
}

/// Whether the plane touches the cylindrical face `face`, and the wall there: the face spans
/// the line of contact, clear of its seam. With it, whether it is a rectangle in angle and height. `pay` is
/// asked before the face is read, and before each use of it.
fn touching(
    body: &Brep,
    face: FaceId,
    plane: &Frame,
    near: &scx_bodyq::Near,
    pay: &mut Pay<'_>,
) -> Result<Option<(Wall, bool)>, BodyqError> {
    pay(1)?;
    let Some((o, axis, r, outside)) = cylinder_of(body, face) else {
        return Ok(None);
    };
    let Ok(scx_bodyq::Wrap::Frame(wf)) = scx_bodyq::wall_frame(
        Vec3::from(plane.z()),
        plane.origin() - o,
        axis,
        Length::from_mm(r),
        outside,
        near,
    ) else {
        return Ok(None);
    };
    let radial = wf.radial;
    let round = axis.cross(radial);
    let tol = near.coincidence().mm();
    pay(4)?;
    let rectangular = rectangular_wall(body, face, axis);
    let Some(angles) = wall_angles(body, face, o, axis, radial, round, pay)? else {
        return Ok(None);
    };
    let angles = if rectangular {
        if angles.0 >= -tol / r || angles.1 <= tol / r {
            return Ok(None);
        }
        angles
    } else {
        // Any other partial wall's extent is its boundary's, read when it is chosen
        // (`outline`): the line of contact need not cross it, and its angles here are the
        // whole turn either side.
        (-PI, PI)
    };
    let wall = Wall {
        face,
        o,
        axis,
        r,
        outside,
        radial,
        round,
        angles,
    };
    Ok(Some((wall, rectangular)))
}

/// A partial wall's boundary, how each profile lies to it, and where the pick is, if there is one.
struct Read {
    loops: Vec<WallLoop>,
    lies: Vec<Lies>,
    held: Held,
}

/// Why a cylinder emboss cannot go on, or what its search found.
enum Found {
    /// The wall, the profiles' heights (the wall's or the sleeve's ends), the sleeve, and the boundary of a
    /// partial wall that is not a rectangle in angle and height.
    Wall(Box<Wall>, (f64, f64), Option<Whole>, Option<Read>),
    /// No wall the profiles reach (the qualifying search's `None`).
    NoMatch,
}

/// What takes the pay for the next steps of the walks over the walls: the caller's balance, and a look at
/// its stop.
pub(super) type Pay<'p> = dyn FnMut(u64) -> Result<(), BodyqError> + 'p;

/// `budget` charged, then a look at `stop`.
fn paying<'p>(
    budget: &'p mut Budget,
    stop: &'p Stop,
) -> impl FnMut(u64) -> Result<(), BodyqError> + 'p {
    move |units| {
        budget.charge(units)?;
        stop.check()?;
        Ok(())
    }
}

/// The whole turns, `turn` long, that the stretch `own` of arc length is moved back by to lie nearest
/// `wall`, one no longer than a turn: on no other can it lie inside, or reach in where it does not on this
/// one. None for a stretch with no end.
fn turns_back(own: (f64, f64), wall: (f64, f64), turn: f64) -> f64 {
    let k = (0.5 * ((own.0 + own.1) - (wall.0 + wall.1)) / turn).round();
    if k.is_finite() { k } else { 0.0 }
}

/// The turns of a wall on which profiles are looked for.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Turns {
    /// The one they are drawn on.
    Drawn,
    /// That of a profile near as it is drawn ([`reaches_round`]).
    Near,
    /// Every one.
    Every,
}

/// Whether some profile's outer loop, laid by `laid`, reaches on any turn into the angles `wall` round a wall
/// of radius `r`. With `near`, only one that comes near as it is drawn does, as an inferred wall is looked
/// for: within half a turn of the line of contact, or as far as the wall's angles go from there.
// perf: a unit a segment
fn reaches_round(
    laid: &Laid,
    regions: &[Region],
    wall: (f64, f64),
    r: f64,
    near: bool,
    pay: &mut Pay<'_>,
) -> Result<bool, BodyqError> {
    let (turn, (lo, hi)) = (TAU * r, (wall.0 * r, wall.1 * r));
    for region in regions {
        pay(region.outer().segments().len() as u64)?;
        let (a, b) = laid.region_extent(region, 0);
        if near && (a >= hi.max(PI * r) || b <= lo.min(-PI * r)) {
            continue;
        }
        let back = turns_back((a, b), (lo, hi), turn) * turn;
        if a - back < hi && b - back > lo {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether some profile's outer loop, laid by `laid`, reaches into `(lo, hi)` along the arc length
/// (`which = 0`) or height.
// perf: a unit a segment
fn reaches(
    laid: &Laid,
    regions: &[Region],
    which: usize,
    (lo, hi): (f64, f64),
    pay: &mut Pay<'_>,
) -> Result<bool, BodyqError> {
    for r in regions {
        pay(r.outer().segments().len() as u64)?;
        let (a, b) = laid.region_extent(r, which);
        if a < hi && b > lo {
            return Ok(true);
        }
    }
    Ok(false)
}

/// What the walls are searched for.
#[derive(Clone, Copy)]
struct Search<'a> {
    body: &'a Brep,
    e: &'a CylinderEmboss<'a>,
    tol: f64,
    near: &'a scx_bodyq::Near,
    /// Whether a wall is inferred: only one that a profile comes near as it is drawn is one
    /// ([`reaches_round`]).
    near_only: bool,
}

/// What is known of a wall's outline.
enum Outline {
    /// Nothing: it was not asked for.
    Unasked,
    /// The wall is of a shape whose outline is not read.
    NoShape,
    /// Its loops.
    Loops(Vec<WallLoop>),
}

/// A wall the sketch touches, with what was read of it: its outline and how each profile lies to it are
/// read once, whichever of the search, the pick and the wrap asks first.
struct Candidate {
    wall: Wall,
    laid: Laid,
    /// Whether it is a rectangle in angle and height, so that its outline is not asked for.
    rectangular: bool,
    outline: Outline,
    /// How the first profiles lie to its outline, as far as they were asked for.
    lies: Vec<Lies>,
    /// Where the pick is to it.
    held: Option<Held>,
}

impl Candidate {
    fn new(s: &Search<'_>, wall: Wall, rectangular: bool) -> Self {
        Self {
            wall,
            laid: Laid::new(&s.e.plane, wall.o, wall.round, wall.axis),
            rectangular,
            outline: Outline::Unasked,
            lies: Vec::new(),
            held: None,
        }
    }

    /// Its heights, as [`axial_bounds`].
    fn heights(&self, s: &Search<'_>, pay: &mut Pay<'_>) -> Result<Option<(f64, f64)>, BodyqError> {
        let w = &self.wall;
        axial_bounds(s.body, w.face, w.o, w.axis, pay)
    }

    /// Reads its outline, where that was not asked for before: whether it has one.
    fn read(&mut self, s: &Search<'_>, pay: &mut Pay<'_>) -> Result<bool, BodyqError> {
        if matches!(self.outline, Outline::Unasked) {
            let w = &self.wall;
            self.outline = outline::read(s.body, w.face, w, s.near, pay)?
                .map_or(Outline::NoShape, Outline::Loops);
        }
        Ok(matches!(self.outline, Outline::Loops(_)))
    }

    /// How the profile `i` lies to its outline, those before it asked for already; `None` for a wall with
    /// no outline.
    fn lie(
        &mut self,
        s: &Search<'_>,
        (i, region): (usize, &Region),
        pay: &mut Pay<'_>,
    ) -> Result<Option<&Lies>, BodyqError> {
        let Outline::Loops(loops) = &self.outline else {
            return Ok(None);
        };
        if self.lies.len() == i {
            let lies = outline::lies(loops, region, &self.laid, s.tol, self.wall.r, pay)?;
            self.lies.push(lies);
        }
        Ok(self.lies.get(i))
    }

    /// Whether some profile reaches the wall, as far as is known: one whose outline is not read is not
    /// known to be missed. The wall's angles are held to the profiles on the turns `on`.
    fn reached(
        &mut self,
        s: &Search<'_>,
        on: Turns,
        pay: &mut Pay<'_>,
    ) -> Result<bool, BodyqError> {
        let w = self.wall;
        let there = if on == Turns::Drawn {
            let around = (w.angles.0 * w.r, w.angles.1 * w.r);
            reaches(&self.laid, s.e.regions, 0, around, pay)?
        } else {
            let near = on == Turns::Near;
            reaches_round(&self.laid, s.e.regions, w.angles, w.r, near, pay)?
        };
        if !there {
            return Ok(false);
        }
        if let Some(up) = self.heights(s, pay)?
            && !reaches(&self.laid, s.e.regions, 1, up, pay)?
        {
            return Ok(false);
        }
        // Walls round one axis at one height differ in angle alone, which only the outline of one
        // that is no rectangle tells: a profile known to be clear of it on every turn is off it.
        if self.rectangular || !self.read(s, pay)? {
            return Ok(true);
        }
        for region in s.e.regions.iter().enumerate() {
            if self.lie(s, region, pay)? != Some(&Lies::Off) {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Where the pick `at` is to the wall: at its radius, between its heights by the tolerance, and inside the
    /// outer loop of its outline (its angles where that is a rectangle) by the tolerance. An outline that is not
    /// read rules no wall out: the pick is then held to the wall's heights alone.
    fn held(&mut self, s: &Search<'_>, at: Point3, pay: &mut Pay<'_>) -> Result<Held, BodyqError> {
        if let Some(known) = self.held {
            return Ok(known);
        }
        let (w, tol) = (self.wall, s.tol);
        let h = (at - w.o).dot(w.axis);
        let held = if ((at - w.o - w.axis * h).length() - w.r).abs() > tol * 10.0 {
            Held::Off
        } else if self.rectangular {
            let (from, to) = w.angles;
            let a = from + (outline::angle(&w, at) - from).rem_euclid(TAU);
            let on = a > from + tol / w.r
                && a < to - tol / w.r
                && self
                    .heights(s, pay)?
                    .is_some_and(|(lo, hi)| h > lo + tol && h < hi - tol);
            if on { Held::Face } else { Held::Off }
        } else if self.read(s, pay)?
            && let Outline::Loops(loops) = &self.outline
        {
            outline::held(loops, &w, at, tol, pay)?
        } else if self
            .heights(s, pay)?
            .is_some_and(|(lo, hi)| h > lo + tol && h < hi - tol)
        {
            Held::Unread
        } else {
            Held::Off
        };
        self.held = Some(held);
        Ok(held)
    }
}

/// Whether the walls lie round one axis by `tol`: a profile then lies as far round each of them.
fn coaxial(walls: &[Candidate], tol: f64) -> bool {
    walls.windows(2).all(|pair| {
        let [a, b] = pair else { return true };
        let ([a, b], tol) = ([a.wall, b.wall], tol * 10.0);
        a.axis.cross(b.o - a.o).length() <= tol && a.axis.cross(b.axis).length() * a.r <= tol
    })
}

/// Every wall the sketch touches.
///
/// # Errors
///
/// `pay`'s, asked before each face and each use of one that is read.
fn candidates(s: &Search<'_>, pay: &mut Pay<'_>) -> Result<Vec<Candidate>, BodyqError> {
    let mut out = Vec::new();
    for f in s.body.faces() {
        if let Some((wall, rectangular)) = touching(s.body, f.id(), &s.e.plane, s.near, pay)? {
            out.push(Candidate::new(s, wall, rectangular));
        }
    }
    Ok(out)
}

/// Of `candidates`, the wall the profiles reach, named by the pick where several do. Of several, those reached
/// where the profiles are drawn come first. Else walls round one axis are looked at on every turn, and others
/// within half a turn alone, as a profile is not taken farther round to another part.
///
/// A pick strictly inside the outline of a wall that is read settles for that one over a wall at the same radius
/// whose outline is not read. That is a preference, not a proof that the pick is on no other: it is held to a
/// wall's radius by ten times the tolerance alone. On the edge of an outline, a band's own cut too, a pick is on
/// neither side.
///
/// # Errors
///
/// [`EmbossCause::Fit`] with what ended `pay`; [`EmbossCause::NoWall`], [`EmbossCause::AmbiguousWall`] and
/// [`EmbossCause::WallShape`] of walls that were looked at in full.
fn chosen_wall(
    s: &Search<'_>,
    mut candidates: Vec<Candidate>,
    pay: &mut Pay<'_>,
) -> Result<Found, EmbossError> {
    let halted = |why| fail(Stage::Params, EmbossCause::Fit(why));
    let wall = || fail(Stage::Params, EmbossCause::NoWall);
    // Several walls of one radius can touch the plane (a turned part's walls either side of a
    // groove): those the profiles cannot reach are not candidates.
    if candidates.len() > 1 {
        let further = if !s.near_only && coaxial(&candidates, s.tol) {
            Turns::Every
        } else {
            Turns::Near
        };
        for on in [Turns::Drawn, further] {
            let mut reached = Vec::new();
            for c in &mut candidates {
                reached.push(c.reached(s, on, pay).map_err(halted)?);
            }
            if on != Turns::Drawn || reached.contains(&true) {
                let mut reached = reached.into_iter();
                candidates.retain(|_| reached.next() == Some(true));
                break;
            }
        }
    } else if s.near_only
        && let Some(c) = candidates.first_mut()
        && !c.reached(s, Turns::Near, pay).map_err(halted)?
    {
        return Ok(Found::NoMatch);
    }
    if candidates.len() > 1
        && let Some(at) = s.e.at
    {
        let mut on = false;
        for c in &mut candidates {
            on |= c.held(s, at, pay).map_err(halted)? == Held::Face;
        }
        // A wall whose outline is not read is not known to be missed by the pick, unless that is on another.
        candidates.retain(|c| match c.held {
            Some(Held::Face | Held::Window) => true,
            Some(Held::Off) => false,
            Some(Held::Unread) | None => !on,
        });
    }
    let last = candidates.pop().ok_or_else(wall)?;
    if !candidates.is_empty() {
        return Err(fail(Stage::Params, EmbossCause::AmbiguousWall));
    }
    let mut c = last;
    let w = c.wall;
    pay(s.body.faces().len().min(WHOLE_FACES) as u64).map_err(halted)?;
    let whole = complete_wall(s.body, &w, s.tol);
    let shape = || fail(Stage::Params, EmbossCause::WallShape);
    let (lo, hi, read) = if let Some(s) = whole {
        (s.lo, s.hi, None)
    } else if c.rectangular {
        let (lo, hi) = c.heights(s, pay).map_err(halted)?.ok_or_else(shape)?;
        (lo, hi, None)
    } else {
        // Any other partial wall (a slanted flat, a slot or a notch across it): its boundary
        // read exactly, and each profile looked for on every turn of the wall that comes to it.
        if !c.read(s, pay).map_err(halted)? {
            return Err(shape());
        }
        for region in s.e.regions.iter().enumerate() {
            c.lie(s, region, pay).map_err(halted)?;
        }
        let held = match s.e.at {
            Some(at) => c.held(s, at, pay).map_err(halted)?,
            None => Held::Face,
        };
        let Outline::Loops(loops) = c.outline else {
            return Err(shape());
        };
        let (_, (lo, hi)) = outline::extent(&loops);
        let lies = c.lies;
        (lo, hi, Some(Read { loops, lies, held }))
    };
    Ok(Found::Wall(Box::new(w), (lo, hi), whole, read))
}

/// A profile known to be clear of the wall `w`: of its segments' ends and middles as they are laid on it,
/// the one nearest the face.
///
/// # Errors
///
/// [`EmbossCause::Interrupted`] where the search ran out of work or was stopped, with the nearest so far;
/// [`EmbossCause::Fit`] for a face it does not take.
fn off_wall(
    body: &Brep,
    w: &Wall,
    laid: &Laid,
    profile: usize,
    region: &Region,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Missed, EmbossError> {
    let mut best: Option<(Point3, f64)> = None;
    for s in region.outer().segments() {
        for p in [s.start(), s.point_at(0.5)] {
            let q = laid.point(p);
            let (st, ct) = fmath::sin_cos(q.x / w.r);
            let q = w.o + w.axis * q.y + (w.radial * ct + w.round * st) * w.r;
            let foot =
                closest_to_point(body, &[w.face], &[], q, budget, stop).map_err(
                    |why| match why {
                        BodyqError::Exhausted { .. } | BodyqError::Cancelled => {
                            let at = best.map(|(q, _)| q);
                            fail(Stage::Params, EmbossCause::Interrupted { profile, at, why })
                        }
                        e => fail(Stage::Params, EmbossCause::Fit(e)),
                    },
                )?;
            if let Some(foot) = foot
                && best.is_none_or(|(_, d)| foot.distance.mm() < d)
            {
                best = Some((q, foot.distance.mm()));
            }
        }
    }
    Ok(Missed {
        profile,
        at: best.map(|(q, _)| q),
        why: Miss::Off,
    })
}

/// The wall, its heights and the raised radius, checked against the depth and the pick, and
/// each profile clear of the wall's seam and ends.
struct Placed {
    wall: Wall,
    whole: bool,
    rr: f64,
    laid: Laid,
    /// The profiles' arc length span, for centring the bend.
    span: (f64, f64),
    /// For each profile, what of the body lies inside it.
    within: Vec<Within>,
}

#[allow(clippy::too_many_arguments)]
fn place(
    body: &Brep,
    e: &CylinderEmboss<'_>,
    w: Wall,
    (lo, hi): (f64, f64),
    whole: Option<Whole>,
    read: Option<&Read>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Placed, EmbossError> {
    let past = || fail(Stage::Params, EmbossCause::DepthPastRadius);
    let rr = if w.outside {
        w.r + e.depth
    } else {
        w.r - e.depth
    };
    if rr <= tol * 10.0 {
        return Err(past());
    }
    if let Some(s) = whole {
        if w.outside && rr <= s.inner + tol * 10.0 {
            return Err(past());
        }
        if !w.outside && (!s.outer.is_finite() || rr >= s.outer - tol * 10.0) {
            return Err(past());
        }
    }
    if let Some(at) = e.at {
        // On a complete wall the pick is anywhere on it between the ends; on a partial one,
        // within its angles, or inside its outer loop where it is no rectangle, by `tol`.
        let h = (at - w.o).dot(w.axis);
        let v = at - w.o - w.axis * h;
        let (alo, ahi) = w.angles;
        let off_face = match read {
            _ if whole.is_some() => false,
            Some(r) => !matches!(r.held, Held::Face | Held::Window),
            None => {
                let a = alo + (outline::angle(&w, at) - alo).rem_euclid(TAU);
                a <= alo + tol / w.r || a >= ahi - tol / w.r
            }
        };
        if (v.length() - w.r).abs() > tol * 10.0 || h <= lo + tol || h >= hi - tol || off_face {
            return Err(fail(Stage::Params, EmbossCause::Pick));
        }
    }
    let laid = Laid::new(&e.plane, w.o, w.round, w.axis);
    let (xlo, xhi) = (w.angles.0 * w.r + tol, w.angles.1 * w.r - tol);
    let mut span = (f64::INFINITY, f64::NEG_INFINITY);
    let mut off = Vec::new();
    let mut within = Vec::new();
    // The turn of the wall the first profile is on, and whether another is on a different one. One bend takes
    // them all, of what lies within one turn.
    let (mut turn, mut turns) = (None, false);
    let goes_round = read.is_none() && w.angles.1 - w.angles.0 >= TAU - tol / w.r;
    for (i, reg) in e.regions.iter().enumerate() {
        let profile = i + 1;
        let no = |cause| Err(fail(Stage::Params, cause));
        // A wall that is a rectangle in angle and height is looked at on the one turn the profile can be on.
        let mut back = 0.0;
        if read.is_none() {
            let own = [0, 1].map(|which| laid.region_extent(reg, which));
            back = turns_back(own[0], (xlo, xhi), TAU * w.r);
            if back != 0.0 && !outline::readable(own, &laid, tol) {
                return no(EmbossCause::Unsettled { profile, at: None });
            }
        }
        let moved = back * TAU * w.r;
        for s in segments(reg) {
            let (s0, s1) = laid.extent(s, 0);
            let (z0, z1) = laid.extent(s, 1);
            // The whole curve, not only its ends, stays clear of the seam and the ends.
            if read.is_none()
                && (s0 - moved <= xlo || s1 - moved >= xhi || z0 <= lo + tol || z1 >= hi - tol)
            {
                return no(EmbossCause::CrossesEdge { profile });
            }
            span = (span.0.min(s0), span.1.max(s1));
        }
        // Or of every edge of a partial wall's boundary (a cut's as well).
        let lies = read.and_then(|r| Some((r, r.lies.get(i)?)));
        let on = match lies {
            None => Some(back),
            Some((_, Lies::On { turn, .. })) => Some(*turn),
            Some(_) => None,
        };
        turns |= on.is_some_and(|k| *turn.get_or_insert(k) != k);
        // Either side of the seam of a wall that goes all the way round they lie side by side, whichever turn
        // each is on.
        if turns && !(goes_round && span.1 - span.0 < TAU * w.r - tol) {
            return no(EmbossCause::OtherTurn { profile });
        }
        match lies {
            None => within.push(Within::default()),
            Some((read, Lies::On { round, .. })) => {
                within.push(
                    within::read(
                        body,
                        &w,
                        (&read.loops, round),
                        profile,
                        e.depth > 0.0,
                        tol,
                        budget,
                        stop,
                    )
                    .map_err(|cause| fail(Stage::Params, cause))?,
                );
            }
            Some((_, Lies::Crosses)) => return no(EmbossCause::CrossesEdge { profile }),
            Some((_, Lies::Unknown)) => return no(EmbossCause::Unsettled { profile, at: None }),
            Some((_, Lies::Off)) => {
                off.push(off_wall(body, &w, &laid, profile, reg, budget, stop)?);
            }
        }
    }
    if !off.is_empty() {
        return Err(fail(
            Stage::Params,
            EmbossCause::NotFitting { profiles: off },
        ));
    }
    Ok(Placed {
        wall: w,
        whole: whole.is_some(),
        rr,
        laid,
        span,
        within,
    })
}

/// The common checks of the cylinder emboss's parameters.
fn check_params(e: &CylinderEmboss<'_>) -> Result<(), EmbossError> {
    if !(e.depth.is_finite() && super::DEPTH.contains(&e.depth.abs()))
        || e.regions.is_empty()
        || e.regions.len() > MAX_WRAP_PROFILES
        || e.regions
            .iter()
            .flat_map(segments)
            .nth(MAX_SEGMENTS)
            .is_some()
    {
        return Err(fail(Stage::Params, EmbossCause::Params));
    }
    let at_ok =
        e.at.is_none_or(|a| finite(a) && a.to_vec().length() <= MAX_COORD);
    if !(at_ok && finite(e.plane.origin())) {
        return Err(fail(Stage::Params, EmbossCause::Frame));
    }
    Ok(())
}

/// Pays for the box of `body` before it is asked for: for all that a first reading of it reads
/// ([`Brep::read_boxes_by`]), read before or not.
fn pay_box(body: &Brep, pay: &mut Pay<'_>) -> Result<(), BodyqError> {
    // a look at the stop before anything is read of the body, and a body of nothing is not free
    pay(1)?;
    body.read_boxes_by(|units| pay(units as u64))
}

/// The coincidence and its reach for `body`, whose box is paid for first.
fn tolerance(
    body: &Brep,
    cx: &Cx<'_>,
    pay: &mut Pay<'_>,
) -> Result<(f64, scx_bodyq::Near), EmbossError> {
    pay_box(body, pay).map_err(|why| fail(Stage::Params, EmbossCause::Fit(why)))?;
    let size = body
        .bounding_box()
        .map_or(1.0, |b| (b.max() - b.min()).length());
    let tol = cx.doc.resolution().zone().mm();
    let near = scx_bodyq::Near::new(Length::from_mm(tol), Length::from_mm(size.max(tol)))
        .map_err(|_| fail(Stage::Params, EmbossCause::Frame))?;
    Ok((tol, near))
}

fn deformed(e: DeformError) -> EmbossError {
    fail(Stage::Make, EmbossCause::Deform(e))
}

/// The kind of a deform's failure.
pub(super) const fn deform_kind(e: &DeformError) -> ErrorKind {
    match e {
        DeformError::Refused(_) => ErrorKind::Refused,
        DeformError::Exhausted { .. } => ErrorKind::Exhausted,
        DeformError::Cancelled => ErrorKind::Cancelled,
        DeformError::Defect(_) => ErrorKind::Defect,
        _ => ErrorKind::Unsupported,
    }
}

/// The bent prism of one profile between the radii `from` and `to`: the profile laid in the
/// plane `u = r` of the bend's frame (centred on the profiles' middle angle, so the bend's
/// domain `|v| <= pi r` holds them), extruded along `u` and bent at the neutral radius `r`.
fn bent_prism(
    p: &Placed,
    reg: &Region,
    (from, to): (f64, f64),
    cx: &mut Cx<'_>,
) -> Result<Brep, EmbossError> {
    let w = &p.wall;
    let frame_err = || fail(Stage::Make, EmbossCause::Frame);
    let mid = 0.5 * (p.span.0 + p.span.1);
    let (st, ct) = fmath::sin_cos(mid / w.r);
    let x = w.radial * ct + w.round * st;
    let y = w.axis.cross(x);
    let bend_frame = Frame::new(w.o, w.axis, x).ok_or_else(frame_err)?;
    // The sketch's x and y in the bend's (v, w) plane, and its origin there.
    let ex = y * p.laid.x.x + w.axis * p.laid.x.y;
    let ey = y * p.laid.y.x + w.axis * p.laid.y.y;
    let origin = w.o + x * w.r + y * (p.laid.at.x - mid) + w.axis * p.laid.at.y;
    let ez = ex.cross(ey);
    let flat = Frame::new(origin, ez, ex).ok_or_else(frame_err)?;
    // `u = r + h (ez . x)`: the heights that run from `from` to `to`.
    let k = Vec3::from(flat.z()).dot(x).signum();
    let (h0, h1) = ((from - w.r) * k, (to - w.r) * k);
    let prism = scx_make::extrude(
        reg,
        &flat,
        scx_make::Span::new(Length::from_mm(h0.min(h1)), Length::from_mm(h0.max(h1))),
        cx,
    )
    .map_err(|e| fail(Stage::Make, EmbossCause::Make(e)))?
    .body;
    let bend = Bend::new(bend_frame, Length::from_mm(w.r)).map_err(|_| frame_err())?;
    Ok(deform(&prism, &VolumeMap::Bend(bend), cx)
        .map_err(deformed)?
        .body)
}

/// The profiles wrapped round the cylindrical wall the sketch plane touches, raised or sunk
/// by `depth` with an exact radial depth, joined to or cut from `body` in one Boolean.
///
/// Where the plane touches one cylinder only, a profile's distance from the line of contact is a length
/// round the wall, however far beside the cylinder it is drawn: 100 mm at a radius of 10 mm is 10 radians,
/// which is the same place as 10 radians less one whole turn. Between several walls, and where the wall is
/// found by the sketch alone ([`infer_cylinder_emboss`]), only a wall the profiles come near as they are
/// drawn counts, within half a turn of its line of contact.
///
/// A window of a partial wall that a profile is drawn round stays open (Brett, D105), and each face at its
/// sides is named by a [`WarningKind::ProfileClipped`]. Raised, the opening goes on through the added height
/// square to the wall. Sunk, the window's own sides go on down to the floor.
///
/// What stands on the wall inside a sunk profile, a boss, keeps the material under its foot, square to the
/// wall down to the floor, and its sides are named in the same way. Raised round it is
/// [`EmbossCause::Meets`].
///
/// # Errors
///
/// [`FeatureError::Op`](crate::FeatureError::Op) with an [`EmbossCause`]: the parameters
/// ([`EmbossCause::Params`], [`EmbossCause::Frame`]); no wall the plane touches clear of its
/// seam ([`EmbossCause::NoWall`]), several ([`EmbossCause::AmbiguousWall`]), a partial wall
/// whose boundary is not read ([`EmbossCause::WallShape`]: an edge neither along the axis,
/// round it, nor a plane's cut across it); a depth through
/// the axis or the sleeve's other wall ([`EmbossCause::DepthPastRadius`]); a pick off the
/// wall ([`EmbossCause::Pick`]); a profile past the wall's seam or ends
/// ([`EmbossCause::CrossesEdge`]), on another turn of the wall than the first
/// ([`EmbossCause::OtherTurn`]) or not known to be on it ([`EmbossCause::Unsettled`]); on a
/// partial wall, a profile clear of it ([`EmbossCause::NotFitting`]), raised
/// material that runs into the body or sunk material that breaks out of it
/// ([`EmbossCause::Meets`]); the bend's, the extrude's and the Boolean's refusals.
/// [`EmbossCause::Fit`] where the work ran out or was stopped while the walls were read, and
/// [`EmbossCause::Interrupted`] where that was at a profile.
pub fn emboss_cylinder(
    body: &Brep,
    e: &CylinderEmboss<'_>,
    cx: &mut Cx<'_>,
) -> Result<Featured<NoItems>, EmbossError> {
    let mark = cx.scratch.owed_mark();
    check_params(e)?;
    // One balance for all that is read of the body before anything is made.
    let (p, work) = cx.own_budget(|budget, cx| {
        let mut pay = paying(budget, cx.stop);
        let (tol, near) = tolerance(body, cx, &mut pay)?;
        let s = Search {
            body,
            e,
            tol,
            near: &near,
            near_only: false,
        };
        let walls =
            candidates(&s, &mut pay).map_err(|why| fail(Stage::Params, EmbossCause::Fit(why)))?;
        let found = chosen_wall(&s, walls, &mut pay)?;
        drop(pay);
        let Found::Wall(w, bounds, whole, read) = found else {
            return Err(fail(Stage::Params, EmbossCause::NoWall));
        };
        let p = place(
            body,
            e,
            *w,
            bounds,
            whole,
            read.as_ref(),
            tol,
            budget,
            cx.stop,
        )?;
        Ok((p, budget.used()))
    })?;
    let w = p.wall;
    let raised = e.depth > 0.0;
    let exact = (w.r, p.rr);
    // Past both ends of the slab, so that a profile cut from it crosses them and lies on neither.
    let (inner, outer) = (w.r.min(p.rr), w.r.max(p.rr));
    let past = 0.5 * e.depth.abs().min(inner);
    // The wall raised as a whole, its windows open, or sunk as a whole, its windows closed and what stands on it
    // left out; made for the first profile that is not all wall.
    let land: Vec<FaceId> = core::iter::once(w.face)
        .chain(p.within.iter().flat_map(|i| i.land.iter().copied()))
        .collect();
    let shut: BTreeSet<EdgeId> = if raised {
        BTreeSet::new()
    } else {
        p.within.iter().flat_map(|i| &i.rims).copied().collect()
    };
    let mut over = None;
    let mut warnings = Vec::new();
    let mut tool: Option<Brep> = None;
    for (i, (reg, within)) in e.regions.iter().zip(&p.within).enumerate() {
        for (&by, at) in within.windows.iter().chain(&within.standing) {
            warnings.push(Warning {
                entity: Entity::Face(by),
                kind: WarningKind::ProfileClipped {
                    profile: i + 1,
                    at: [at.x, at.y, at.z].map(Mm::new),
                },
            });
        }
        let clipped = if raised {
            &within.windows
        } else {
            &within.standing
        };
        let piece = if clipped.is_empty() {
            bent_prism(&p, reg, exact, cx)?
        } else {
            let through = bent_prism(&p, reg, (inner - past, outer + past), cx)?;
            let slab = match &over {
                Some(slab) => slab,
                None => over.insert(slab::slab(body, &land, None, Some(&shut), e.depth, cx)?),
            };
            boolean(&through, &slab.body, BooleanOp::Intersect, cx)
                .map_err(|e| fail(Stage::Boolean, EmbossCause::Boolean(e)))?
                .body
        };
        tool = Some(match tool {
            None => piece,
            Some(t) => {
                boolean(&t, &piece, BooleanOp::Union, cx)
                    .map_err(|e| fail(Stage::Boolean, EmbossCause::Boolean(e)))?
                    .body
            }
        });
    }
    let tool = tool.ok_or_else(|| fail(Stage::Params, EmbossCause::Params))?;
    // On a partial wall the rest of the body is anything: raised material must not run into
    // it, sunk material must not break out of it but into a window. Touching along the wall is neither.
    let open = p.within.iter().flat_map(|i| i.windows.keys());
    let open: BTreeSet<FaceId> = open.copied().chain(land).collect();
    if !p.whole && meets(body, &tool, raised, &open, cx)? {
        return Err(fail(Stage::Boolean, EmbossCause::Meets { raised }));
    }
    let op = if raised {
        BooleanOp::Union
    } else {
        BooleanOp::Subtract
    };
    let mut done =
        boolean(body, &tool, op, cx).map_err(|e| fail(Stage::Boolean, EmbossCause::Boolean(e)))?;
    if done.changes.is_empty() {
        return Err(fail(Stage::Boolean, EmbossCause::Misses));
    }
    // the reading of where the tool meets the body is the result's too (row PF3476)
    done.settle(cx.scratch, mark);
    done.report
        .extend(Report::new(warnings, Vec::new(), Vec::new(), work));
    exit_since(Feature::Emboss, body, done, cx, Contacts::Refused)
}

/// Whether every face that a face comes from may bound what a sunk profile holds outside the body.
struct Open;

impl Carry<bool> for Open {
    fn split(&self, from: &bool) -> Option<bool> {
        Some(*from)
    }

    fn merge(&self, values: &[&bool]) -> Option<bool> {
        Some(values.iter().all(|v| **v))
    }

    fn coincident(&self, onto: Option<&bool>, from: &bool) -> Option<bool> {
        Some(*from && onto.copied().unwrap_or(true))
    }

    fn offset(&self, from: &bool) -> Option<bool> {
        Some(*from)
    }
}

/// Whether the raised `tool` shares volume with `body`, or the sunk one has volume outside it that a face of
/// `body` bounds other than those of `open`: the wall itself, and the sides of the windows the profiles are
/// drawn round.
fn meets(
    body: &Brep,
    tool: &Brep,
    raised: bool,
    open: &BTreeSet<FaceId>,
    cx: &mut Cx<'_>,
) -> Result<bool, EmbossError> {
    let (a, b, op) = if raised {
        (body, tool, BooleanOp::Intersect)
    } else {
        (tool, body, BooleanOp::Subtract)
    };
    let out = boolean(a, b, op, cx).map_err(|e| fail(Stage::Boolean, EmbossCause::Boolean(e)))?;
    let some = out.body.regions().any(scx_brep::Region::is_solid);
    if raised || !some {
        return Ok(some);
    }
    let own: BTreeMap<FaceId, bool> = tool.faces().map(|f| (f.id(), true)).collect();
    let of_body = body.faces().map(|f| (f.id(), open.contains(&f.id())));
    // The edited body, the tool, is the first operand.
    let from = carry(&out.changes.faces, &own, &[&own, &of_body.collect()], &Open);
    Ok(out
        .body
        .faces()
        .any(|f| from.get(&f.id()).copied() != Some(true)))
}

/// Whether the sketch plane touches an outside wall from inside, its normal into the material, the wrong way
/// round for a wrap of profiles that reach the wall: on which turns, the one they are drawn on before others.
fn faces_wall(
    body: &Brep,
    e: &CylinderEmboss<'_>,
    near: &scx_bodyq::Near,
    pay: &mut Pay<'_>,
) -> Result<Option<Turns>, EmbossError> {
    let halted = |why| fail(Stage::Params, EmbossCause::Fit(why));
    let mut found = None;
    let n = Vec3::from(e.plane.z());
    for f in body.faces() {
        pay(1).map_err(halted)?;
        let Some((o, axis, r, true)) = cylinder_of(body, f.id()) else {
            continue;
        };
        let Ok(scx_bodyq::Wrap::Frame(wf)) = scx_bodyq::wall_frame(
            n,
            e.plane.origin() - o,
            axis,
            Length::from_mm(r),
            false,
            near,
        ) else {
            continue;
        };
        if wf.radial.dot(n) >= 0.0 {
            continue;
        }
        let radial = wf.radial;
        let round = axis.cross(radial);
        // the wall's angles seen from there
        let seen = wall_angles(body, f.id(), o, axis, radial, round, pay).map_err(halted)?;
        if let Some((from, to)) = seen {
            let laid = Laid::new(&e.plane, o, round, axis);
            let around = (from * r, to * r);
            let on = if reaches(&laid, e.regions, 0, around, pay).map_err(halted)? {
                Turns::Drawn
            } else if found.is_none()
                && reaches_round(&laid, e.regions, (from, to), r, true, pay).map_err(halted)?
            {
                Turns::Near
            } else {
                continue;
            };
            let up = axial_bounds(body, f.id(), o, axis, pay).map_err(halted)?;
            if up
                .map_or(Ok(true), |up| reaches(&laid, e.regions, 1, up, pay))
                .map_err(halted)?
            {
                found = Some(on);
                if on == Turns::Drawn {
                    break;
                }
            }
        }
    }
    Ok(found)
}

/// Whether the sketch qualifies a cylindrical wall for [`emboss_cylinder`], without building
/// it: `Some((face, at))` with a point `at` of the first profile's outline as it is laid on the
/// wall face, which names the wall when saved as the pick; `None`
/// when no wall the sketch touches is reached by the profiles within half a turn of where it does, or farther
/// on where the wall goes on from there without its seam. Where it touches several walls and none is reached,
/// the answer is [`EmbossCause::NoWall`].
///
/// # Errors
///
/// The parameter, wall, depth and clearance refusals of [`emboss_cylinder`], and
/// [`EmbossCause::Facing`] when the sketch's normal points into an outside wall it reaches.
pub fn infer_cylinder_emboss(
    body: &Brep,
    e: &CylinderEmboss<'_>,
    cx: &Cx<'_>,
) -> Result<Option<(FaceId, Point3)>, EmbossError> {
    check_params(e)?;
    if body.faces().len() > MAX_FACES {
        return Err(fail(Stage::Params, EmbossCause::Params));
    }
    // One balance for all it reads of the body.
    let mut budget = cx.budget();
    let mut pay = paying(&mut budget, cx.stop);
    let (tol, near) = tolerance(body, cx, &mut pay)?;
    let halted = |why| fail(Stage::Params, EmbossCause::Fit(why));
    let facing = faces_wall(body, e, &near, &mut pay)?;
    if facing == Some(Turns::Drawn) {
        return Err(fail(Stage::Params, EmbossCause::Facing));
    }
    let s = Search {
        body,
        e,
        tol,
        near: &near,
        near_only: true,
    };
    let walls = candidates(&s, &mut pay).map_err(halted)?;
    let found = if walls.is_empty() {
        Found::NoMatch
    } else {
        chosen_wall(&s, walls, &mut pay)?
    };
    let Found::Wall(w, bounds, whole, read) = found else {
        // Nothing to wrap on: the profiles may reach a wall the wrong way round on another turn.
        return if facing.is_some() {
            Err(fail(Stage::Params, EmbossCause::Facing))
        } else {
            Ok(None)
        };
    };
    drop(pay);
    let w = *w;
    let p = place(
        body,
        e,
        w,
        bounds,
        whole,
        read.as_ref(),
        tol,
        &mut budget,
        cx.stop,
    )?;
    let first = e
        .regions
        .first()
        .and_then(|r| r.outer().segments().first())
        .ok_or_else(|| fail(Stage::Params, EmbossCause::Params))?;
    // On the wall as it is: `place` has every profile clear of the wall's edges, on whichever turn
    // that is, and a turn further is the same point.
    let q = p.laid.point(first.point_at(0.5));
    let (st, ct) = fmath::sin_cos(q.x / w.r);
    Ok(Some((
        w.face,
        w.o + w.axis * q.y + (w.radial * ct + w.round * st) * w.r,
    )))
}

/// Whether the body has a cylindrical face at all: the cheap check before the search for a
/// wall the sketch touches.
#[must_use]
pub fn has_cylinder_emboss_wall(body: &Brep) -> bool {
    body.faces()
        .any(|f| matches!(f.surface(), Surface::Cylinder(_)))
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use super::*;
    use scx_brep::op::PlainCx;
    use scx_brep::{Document, UseGeom};
    use scx_curve::Curve2;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_testkit::bodies::made;

    const R: f64 = 10.0;
    /// The walls of [`fluted`].
    const WALLS: u32 = 8;

    fn frame(o: Point3, z: Vec3, x: Vec3) -> Frame {
        Frame::new(o, z, x).unwrap()
    }

    /// A rod about z cut off by a leaning plane, with eight flutes down it: eight walls round one axis, one
    /// about `+y`, each with a slice of an ellipse for its top, so that none is a rectangle.
    fn fluted() -> Brep {
        let doc = Document::default();
        let mm = Length::from_mm;
        let less = |a: &Brep, b: &Brep| {
            boolean(a, b, BooleanOp::Subtract, &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body
        };
        let up = frame(Point3::ORIGIN, Vec3::Z, Vec3::X);
        let mut rod = made::cylinder(&up, mm(R), mm(20.0), &doc).unwrap().body;
        let lean = frame(
            Point3::new(-30.0, -30.0, 11.0),
            Vec3::new(-0.2, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.2),
        );
        let top = made::block(&lean, [mm(70.0), mm(60.0), mm(30.0)], &doc).unwrap();
        rod = less(&rod, &top.body);
        for k in 0..WALLS {
            let (s, c) = fmath::sin_cos(TAU * (f64::from(k) + 0.5) / f64::from(WALLS));
            let (out, side) = (Vec3::new(c, s, 0.0), Vec3::new(-s, c, 0.0));
            let corner = Point3::new(0.0, 0.0, -1.0) + out * 8.0 - side;
            let at = frame(corner, Vec3::Z, out);
            let tool = made::block(&at, [mm(5.0), mm(2.0), mm(30.0)], &doc).unwrap();
            rod = less(&rod, &tool.body);
        }
        rod
    }

    /// Squares 0.8 wide in four rows of three, `x` round the wall from its line of contact.
    fn squares(x: f64) -> Vec<Region> {
        let square = |k: u32| {
            let (x, y) = (
                x + 1.5 * f64::from(k % 3) - 1.9,
                1.0 + 1.5 * f64::from(k / 3),
            );
            let c = [(x, y), (x + 0.8, y), (x + 0.8, y + 0.8), (x, y + 0.8)];
            let at = |i: usize| Point2::new(c[i % 4].0, c[i % 4].1);
            let sides = (0..4).map(|i| Segment::line(at(i), at(i + 1))).collect();
            Region::new(sides, Vec::new(), Document::default().resolution()).unwrap()
        };
        (0..12).map(square).collect()
    }

    fn emboss(regions: &[Region], at: Option<Point3>) -> CylinderEmboss<'_> {
        CylinderEmboss {
            regions,
            plane: frame(Point3::new(0.0, R, 0.0), Vec3::Y, -Vec3::X),
            at,
            depth: 1.0,
        }
    }

    /// A search on a balance of `limit`, its stop set once it paid `stop_after` times.
    struct Ran {
        found: Result<Found, EmbossCause>,
        used: u64,
        asked: usize,
        most: u64,
    }

    fn ran(body: &Brep, e: &CylinderEmboss<'_>, qualify: bool, limit: u64, after: usize) -> Ran {
        let doc = Document::default();
        let free = &mut |_| Ok(());
        let (tol, near) = tolerance(body, &PlainCx::new().cx(&doc), free).unwrap();
        let s = Search {
            body,
            e,
            tol,
            near: &near,
            near_only: qualify,
        };
        let (mut budget, stop) = (Budget::new(limit), Stop::new());
        let (mut asked, mut most) = (0, 0);
        let mut paid = paying(&mut budget, &stop);
        let mut pay = |units| {
            asked += 1;
            most = most.max(units);
            paid(units)?;
            if asked == after {
                stop.set();
            }
            Ok(())
        };
        let found = candidates(&s, &mut pay)
            .map_err(|why| fail(Stage::Params, EmbossCause::Fit(why)))
            .and_then(|walls| chosen_wall(&s, walls, &mut pay));
        drop(paid);
        let found = found.map_err(|e| match e {
            crate::FeatureError::Op { cause, .. } => cause,
            other => panic!("{other:?}"),
        });
        Ran {
            found,
            used: budget.used(),
            asked,
            most,
        }
    }

    /// Whether it is a wall with every one of the twelve profiles on it.
    fn is_near(found: &Found) -> bool {
        matches!(found, Found::Wall(w, _, None, Some(read))
            if w.outside && read.lies.len() == 12
                && read.lies.iter().all(|l| matches!(l, Lies::On { .. })))
    }

    /// Eight walls, each asked of every profile before it is known to be missed: the caller's balance pays
    /// for the walk before it is made, on the way to a wrap and on the search for a wall alone. A short grant
    /// and a stop part of the way through it end it as such, never as a wall that is missed; and what was
    /// read of the wall for the search is not read again for the pick or the wrap.
    #[test]
    fn many_walls_are_paid_for_and_can_be_stopped_while_they_are_read() {
        let body = fluted();
        let doc = Document::default();
        let free = &mut |_| Ok(());
        let (_, near) = tolerance(&body, &PlainCx::new().cx(&doc), free).unwrap();
        // on the wall about the line of contact; in the flute beside it, off every wall
        let (on, off) = (squares(0.0), squares(TAU * R / f64::from(2 * WALLS)));
        let off: Vec<Region> = off.into_iter().skip(1).step_by(3).collect();
        let plane = emboss(&on, None).plane;
        let walls = body
            .faces()
            .filter_map(|f| touching(&body, f.id(), &plane, &near, free).unwrap());
        assert_eq!(walls.count(), WALLS as usize);
        let pick = Some(Point3::new(0.0, R, 5.0));
        for (e, hit) in [
            (emboss(&on, None), true),
            (emboss(&on, pick), true),
            (emboss(&off, None), false),
        ] {
            let mut spent = Vec::new();
            for qualify in [false, true] {
                let what = format!("hit {hit}, picked {}, {qualify}", e.at.is_some());
                let whole = ran(&body, &e, qualify, u64::MAX, usize::MAX);
                let done = |r: &Result<Found, EmbossCause>| match r {
                    Ok(found) => hit && is_near(found),
                    Err(why) => !hit && *why == EmbossCause::NoWall,
                };
                assert!(done(&whole.found), "{what}: {:?}", whole.found.err());
                // at least a unit for each profile on each wall
                let least = u64::from(WALLS) * e.regions.len() as u64;
                assert!(whole.used > least, "{what}: {}", whole.used);
                let used = whole.used;
                for limit in [0, 1, used / 4, used / 2, used - 1] {
                    let short = ran(&body, &e, qualify, limit, usize::MAX);
                    let want = EmbossCause::Fit(BodyqError::Exhausted { limit });
                    assert_eq!(short.found.err(), Some(want), "{what}");
                    assert!(short.used <= limit + whole.most, "{what}: {}", short.used);
                }
                assert!(done(&ran(&body, &e, qualify, used, usize::MAX).found));
                for after in [1, 2, whole.asked / 4, whole.asked / 2, whole.asked - 1] {
                    let stopped = ran(&body, &e, qualify, u64::MAX, after);
                    let want = EmbossCause::Fit(BodyqError::Cancelled);
                    assert_eq!(stopped.found.err(), Some(want), "{what} {after}");
                    assert_eq!(stopped.asked, after + 1, "{what}");
                }
                spent.push(used);
            }
            // both ways read the same, and nothing twice
            assert_eq!(spent[0], spent[1], "hit {hit}");
        }
        let used = |at| ran(&body, &emboss(&on, at), false, u64::MAX, usize::MAX).used;
        let (without, with) = (used(None), used(pick));
        // the pick's own walks over the one outline left: no second reading of it, nor of a profile
        assert!(with - without < 40, "{without} {with}");
    }

    /// A block with no round wall, one of its straight edges trimmed on one side by a line of `spans` pieces. Its
    /// edges, its surfaces and its box are those of the block, whatever the pieces.
    fn finely_trimmed(spans: u32) -> Brep {
        let doc = Document::default();
        let side = Length::from_mm(20.0);
        let block = made::block(&Frame::WORLD, [side; 3], &doc).unwrap().body;
        let face = block.faces().next().unwrap().id();
        let mut draft = block.edit();
        let geom = &mut draft.face_mut(face).unwrap().loops[0].uses[0].geom;
        let UseGeom::Pcurve { curve, interval } = geom else {
            panic!("no trim");
        };
        let at = |k: u32| match k {
            0 => interval.min(),
            k if k == spans => interval.max(),
            k => interval.min() + interval.length() * f64::from(k) / f64::from(spans),
        };
        let points = (0..=spans).map(|k| curve.point(at(k))).map(|p| [p.x, p.y]);
        let mut knots = vec![at(0)];
        knots.extend((0..=spans).map(at));
        knots.push(at(spans));
        let line = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points.collect(), None);
        *curve = Curve2::Nurbs(Arc::new(line.unwrap()));
        draft.finish(&doc).map_err(|u| u.cause).unwrap().0
    }

    /// The body's box is the first thing either call reads, and it reads each trim: a trim of many pieces costs
    /// more, the same on a body whose box was never read as on one read before. A grant that is enough for few
    /// pieces is too small for many, and a stop set on the way through is heard at the next step.
    #[test]
    fn the_box_of_a_finely_trimmed_body_is_paid_for_before_it_is_read() {
        const FEW: u32 = 64;
        const MANY: u32 = 10_000;
        let doc = Document::default();
        let on = squares(0.0);
        let e = emboss(&on, None);
        // whether it says that there is no wall; else it has to say that the grant was too small
        let answers = |body: &Brep, infer: bool, limit: u64| {
            let mut plain = PlainCx::with_budget(limit);
            let mut cx = plain.cx(&doc);
            let got = if infer {
                infer_cylinder_emboss(body, &e, &cx).map(|at| assert_eq!(at, None))
            } else {
                emboss_cylinder(body, &e, &mut cx).map(|_| panic!("a wall"))
            };
            let why = got.err().map(|e| match e {
                crate::FeatureError::Op { cause, .. } => cause,
                other => panic!("{other:?}"),
            });
            if why == Some(EmbossCause::Fit(BodyqError::Exhausted { limit })) {
                return false;
            }
            assert_eq!(why, (!infer).then_some(EmbossCause::NoWall), "{limit}");
            true
        };
        for infer in [false, true] {
            // the least grant that is enough, on a body read before
            let price = |spans| {
                let body = finely_trimmed(spans);
                let (mut short, mut enough) = (0, 1 << 20);
                assert!(answers(&body, infer, enough) && !answers(&body, infer, short));
                while enough - short > 1 {
                    let mid = u64::midpoint(short, enough);
                    if answers(&body, infer, mid) {
                        enough = mid;
                    } else {
                        short = mid;
                    }
                }
                enough
            };
            let (few, many) = (price(FEW), price(MANY));
            // the points and knots stored, at sixteen a unit
            assert!(many - few > u64::from(MANY - FEW) / 8, "{few} {many}");
            // a body never read before costs the same
            for (spans, least) in [(FEW, few), (MANY, many)] {
                assert!(answers(&finely_trimmed(spans), infer, least));
                assert!(!answers(&finely_trimmed(spans), infer, least - 1));
            }
            assert!(!answers(&finely_trimmed(MANY), infer, few));
        }
        // the first step of both calls, its stop set once it paid `after` times
        let paid = |after: usize| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let mut paid = paying(&mut budget, &stop);
            let mut asked = 0;
            let got = tolerance(
                &finely_trimmed(MANY),
                &PlainCx::new().cx(&doc),
                &mut |units| {
                    asked += 1;
                    paid(units)?;
                    if asked == after {
                        stop.set();
                    }
                    Ok(())
                },
            );
            let why = got.err().map(|e| match e {
                crate::FeatureError::Op { cause, .. } => cause,
                other => panic!("{other:?}"),
            });
            (why, asked)
        };
        let (None, whole) = paid(usize::MAX) else {
            panic!("not read");
        };
        for after in [1, whole / 4, whole / 2, whole - 1] {
            let cancelled = EmbossCause::Fit(BodyqError::Cancelled);
            assert_eq!(paid(after), (Some(cancelled), after + 1), "of {whole}");
        }
    }

    /// Out of work or stopped while it looks for where a profile off the wall lies, the wrap says which
    /// profile it was at, and does not call it off the wall.
    #[test]
    fn a_halt_at_a_profile_off_the_wall_names_it() {
        let body = fluted();
        let mut regions = squares(0.0);
        regions.truncate(1);
        regions.push(squares(TAU * R / f64::from(2 * WALLS)).swap_remove(1));
        let e = emboss(&regions, None);
        let set = Stop::new();
        set.set();
        for (limit, stop, want) in [
            (0, Stop::new(), BodyqError::Exhausted { limit: 0 }),
            (u64::MAX, set, BodyqError::Cancelled),
        ] {
            let whole = ran(&body, &e, false, u64::MAX, usize::MAX).found;
            let Ok(Found::Wall(w, bounds, None, read)) = whole else {
                panic!("no wall");
            };
            let mut budget = Budget::new(limit);
            let tol = Document::default().resolution().zone().mm();
            let read = read.as_ref();
            let got = place(&body, &e, *w, bounds, None, read, tol, &mut budget, &stop);
            assert!(
                matches!(
                    got.as_ref().err(),
                    Some(crate::FeatureError::Op {
                        cause: EmbossCause::Interrupted { profile: 2, why, .. },
                        ..
                    }) if *why == want
                ),
                "{:?}",
                got.err()
            );
        }
    }
}
