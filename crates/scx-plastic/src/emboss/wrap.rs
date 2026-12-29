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
use outline::{Lies, WallLoop};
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

/// The extent of the profiles' outer loops along the arc length (`which = 0`) or height.
fn profiles_extent(laid: &Laid, regions: &[Region], which: usize) -> Vec<(f64, f64)> {
    regions
        .iter()
        .map(|r| laid.region_extent(r, which))
        .collect()
}

/// Whether some profile reaches into `(lo, hi)`.
fn overlaps(extents: &[(f64, f64)], lo: f64, hi: f64) -> bool {
    extents.iter().any(|&(a, b)| a < hi && b > lo)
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
/// circles about the axis and two lines (or a whole turn's two circles and its seam twice).
fn rectangular_wall(body: &Brep, face: FaceId, axis: Vec3) -> bool {
    let Some(f) = body.face(face) else {
        return false;
    };
    if f.loops().len() != 1 || f.uses().count() != 4 {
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
/// the line of contact, clear of its seam.
fn touching(body: &Brep, face: FaceId, plane: &Frame, near: &scx_bodyq::Near) -> Option<Wall> {
    let (o, axis, r, outside) = cylinder_of(body, face)?;
    let frame = scx_bodyq::wall_frame(
        Vec3::from(plane.z()),
        plane.origin() - o,
        axis,
        Length::from_mm(r),
        outside,
        near,
    )
    .ok()?;
    let scx_bodyq::Wrap::Frame(wf) = frame else {
        return None;
    };
    let radial = wf.radial;
    let round = axis.cross(radial);
    let tol = near.coincidence().mm();
    let angles = if rectangular_wall(body, face, axis) {
        let angles = wall_angles(body, face, o, axis, radial, round)?;
        if angles.0 >= -tol / r || angles.1 <= tol / r {
            return None;
        }
        angles
    } else {
        // Any other partial wall's extent is its boundary's, read when it is chosen
        // (`outline`): the line of contact need not cross it, and its angles here are the
        // whole turn either side.
        wall_angles(body, face, o, axis, radial, round)?;
        (-PI, PI)
    };
    Some(Wall {
        face,
        o,
        axis,
        r,
        outside,
        radial,
        round,
        angles,
    })
}

/// A partial wall's boundary, and how each profile lies to it.
struct Read {
    loops: Vec<WallLoop>,
    lies: Vec<Lies>,
}

/// Why a cylinder emboss cannot go on, or what its search found.
enum Found {
    /// The wall, the profiles' heights (the wall's or the sleeve's ends), the sleeve, and the boundary of a
    /// partial wall that is not a rectangle in angle and height.
    Wall(Box<Wall>, (f64, f64), Option<Whole>, Option<Read>),
    /// No wall the profiles reach (the qualifying search's `None`).
    NoMatch,
}

/// Whether the pick `at` is on the wall `w`, or in a window of it: at its radius, and inside the outer
/// loop of its outline (its box of angle and height where that is a rectangle, by `tol`).
/// `false` where the outline is not read.
fn holds(body: &Brep, w: &Wall, at: Point3, tol: f64, near: &scx_bodyq::Near) -> bool {
    let h = (at - w.o).dot(w.axis);
    if ((at - w.o - w.axis * h).length() - w.r).abs() > tol * 10.0 {
        return false;
    }
    if !rectangular_wall(body, w.face, w.axis) {
        return outline::read(body, w.face, w, near)
            .is_some_and(|loops| outline::within_outer(&loops, w, at));
    }
    let (from, to) = w.angles;
    let a = from + (outline::angle(w, at) - from).rem_euclid(TAU);
    a > from + tol / w.r
        && a < to - tol / w.r
        && axial_bounds(body, w.face, w.o, w.axis)
            .is_some_and(|(lo, hi)| h > lo + tol && h < hi - tol)
}

/// The wall the sketch touches and the profiles reach, named by the pick where several do.
fn chosen_wall(
    body: &Brep,
    e: &CylinderEmboss<'_>,
    tol: f64,
    near: &scx_bodyq::Near,
    qualify: bool,
) -> Result<Found, EmbossError> {
    let wall = || fail(Stage::Params, EmbossCause::NoWall);
    let mut candidates: Vec<Wall> = body
        .faces()
        .filter_map(|f| touching(body, f.id(), &e.plane, near))
        .collect();
    let reached = |w: &Wall| {
        let laid = Laid::new(&e.plane, w.o, w.round, w.axis);
        let along = overlaps(
            &profiles_extent(&laid, e.regions, 0),
            w.angles.0 * w.r,
            w.angles.1 * w.r,
        );
        let up = axial_bounds(body, w.face, w.o, w.axis)
            .is_none_or(|(lo, hi)| overlaps(&profiles_extent(&laid, e.regions, 1), lo, hi));
        // Walls round one axis at one height differ in angle alone, which only the outline of one
        // that is no rectangle tells: a profile known to be clear of it on every turn is off it.
        let off = || {
            !rectangular_wall(body, w.face, w.axis)
                && outline::read(body, w.face, w, near).is_some_and(|loops| {
                    e.regions
                        .iter()
                        .all(|r| outline::lies(&loops, r, &laid, tol, w.r) == Lies::Off)
                })
        };
        along && up && !off()
    };
    // Several walls of one radius can touch the plane (a turned part's walls either side of a
    // groove): those the profiles cannot reach are not candidates.
    if candidates.len() > 1 {
        candidates.retain(reached);
    }
    if candidates.len() > 1
        && let Some(at) = e.at
    {
        candidates.retain(|w| holds(body, w, at, tol, near));
    }
    let w = match candidates.as_slice() {
        [] => return Err(wall()),
        [one] => *one,
        _ => return Err(fail(Stage::Params, EmbossCause::AmbiguousWall)),
    };
    if qualify && !reached(&w) {
        return Ok(Found::NoMatch);
    }
    let whole = complete_wall(body, &w, tol);
    let shape = || fail(Stage::Params, EmbossCause::WallShape);
    let (lo, hi, read) = if let Some(s) = whole {
        (s.lo, s.hi, None)
    } else if rectangular_wall(body, w.face, w.axis) {
        let (lo, hi) = axial_bounds(body, w.face, w.o, w.axis).ok_or_else(shape)?;
        (lo, hi, None)
    } else {
        // Any other partial wall (a slanted flat, a slot or a notch across it): its boundary
        // read exactly, and each profile looked for on every turn of the wall that comes to it.
        let loops = outline::read(body, w.face, &w, near).ok_or_else(shape)?;
        let laid = Laid::new(&e.plane, w.o, w.round, w.axis);
        let lies: Vec<Lies> = e
            .regions
            .iter()
            .map(|r| outline::lies(&loops, r, &laid, tol, w.r))
            .collect();
        if qualify && lies.iter().all(|l| *l == Lies::Off) {
            return Ok(Found::NoMatch);
        }
        let (_, (lo, hi)) = outline::extent(&loops);
        (lo, hi, Some(Read { loops, lies }))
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
    cx: &Cx<'_>,
) -> Result<Missed, EmbossError> {
    let mut budget = cx.budget();
    let mut best: Option<(Point3, f64)> = None;
    for s in region.outer().segments() {
        for p in [s.start(), s.point_at(0.5)] {
            let q = laid.point(p);
            let (st, ct) = fmath::sin_cos(q.x / w.r);
            let q = w.o + w.axis * q.y + (w.radial * ct + w.round * st) * w.r;
            let foot =
                closest_to_point(body, &[w.face], &[], q, &mut budget, cx.stop).map_err(|why| {
                    match why {
                        BodyqError::Exhausted { .. } | BodyqError::Cancelled => {
                            let at = best.map(|(q, _)| q);
                            fail(Stage::Params, EmbossCause::Interrupted { profile, at, why })
                        }
                        e => fail(Stage::Params, EmbossCause::Fit(e)),
                    }
                })?;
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
    cx: &Cx<'_>,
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
        // within its angles, or inside its outer loop where it is no rectangle.
        let h = (at - w.o).dot(w.axis);
        let v = at - w.o - w.axis * h;
        let (alo, ahi) = w.angles;
        let off_face = match read {
            _ if whole.is_some() => false,
            Some(r) => !outline::within_outer(&r.loops, &w, at),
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
    // The turn of a partial wall the profiles are on: one bend takes them all.
    let mut turn = None;
    for (i, reg) in e.regions.iter().enumerate() {
        let profile = i + 1;
        let no = |cause| Err(fail(Stage::Params, cause));
        for s in segments(reg) {
            let (s0, s1) = laid.extent(s, 0);
            let (z0, z1) = laid.extent(s, 1);
            // The whole curve, not only its ends, stays clear of the seam and the ends.
            if read.is_none() && (s0 <= xlo || s1 >= xhi || z0 <= lo + tol || z1 >= hi - tol) {
                return no(EmbossCause::CrossesEdge { profile });
            }
            span = (span.0.min(s0), span.1.max(s1));
        }
        // Or of every edge of a partial wall's boundary (a cut's as well).
        match read.and_then(|r| Some((r, r.lies.get(i)?))) {
            None => within.push(Within::default()),
            Some((read, Lies::On { turn: k, round })) if *turn.get_or_insert(*k) == *k => {
                within.push(
                    within::read(
                        body,
                        &w,
                        (&read.loops, round),
                        profile,
                        e.depth > 0.0,
                        tol,
                        cx,
                    )
                    .map_err(|cause| fail(Stage::Params, cause))?,
                );
            }
            Some((_, Lies::On { .. })) => return no(EmbossCause::OtherTurn { profile }),
            Some((_, Lies::Crosses)) => return no(EmbossCause::CrossesEdge { profile }),
            Some((_, Lies::Unknown)) => return no(EmbossCause::Unsettled { profile, at: None }),
            Some((_, Lies::Off)) => off.push(off_wall(body, &w, &laid, profile, reg, cx)?),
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
        || e.regions.iter().flat_map(segments).count() > MAX_SEGMENTS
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

/// The coincidence and its reach for `body`.
fn tolerance(body: &Brep, cx: &Cx<'_>) -> Result<(f64, scx_bodyq::Near), EmbossError> {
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
/// ([`EmbossCause::CrossesEdge`]); on a partial wall, a profile clear of it
/// ([`EmbossCause::NotFitting`]), on another turn of it than the first
/// ([`EmbossCause::OtherTurn`]) or not known to be either ([`EmbossCause::Unsettled`]), raised
/// material that runs into the body or sunk material that breaks out of it
/// ([`EmbossCause::Meets`]); the bend's, the extrude's and the Boolean's refusals.
pub fn emboss_cylinder(
    body: &Brep,
    e: &CylinderEmboss<'_>,
    cx: &mut Cx<'_>,
) -> Result<Featured<NoItems>, EmbossError> {
    let mark = cx.scratch.owed_mark();
    check_params(e)?;
    let (tol, near) = tolerance(body, cx)?;
    let Found::Wall(w, bounds, whole, read) = chosen_wall(body, e, tol, &near, false)? else {
        return Err(fail(Stage::Params, EmbossCause::NoWall));
    };
    let w = *w;
    let p = place(body, e, w, bounds, whole, read.as_ref(), tol, cx)?;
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
        .extend(Report::new(warnings, Vec::new(), Vec::new(), 0));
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

/// Whether the sketch qualifies a cylindrical wall for [`emboss_cylinder`], without building
/// it: `Some((face, at))` with a point `at` on the wall face inside the first profile's
/// footprint (or moved into the face), which names the wall when saved as the pick; `None`
/// when no wall the sketch touches is reached by the profiles within half a turn of where it does.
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
    let (tol, near) = tolerance(body, cx)?;
    if body.faces().len() > MAX_FACES {
        return Err(fail(Stage::Params, EmbossCause::Params));
    }
    // The plane touching an outside wall from inside (its normal into the material) is the
    // wrong way round for a wrap the profiles reach.
    let n = Vec3::from(e.plane.z());
    for f in body.faces() {
        let Some((o, axis, r, true)) = cylinder_of(body, f.id()) else {
            continue;
        };
        let Ok(scx_bodyq::Wrap::Frame(wf)) = scx_bodyq::wall_frame(
            n,
            e.plane.origin() - o,
            axis,
            Length::from_mm(r),
            false,
            &near,
        ) else {
            continue;
        };
        if wf.radial.dot(n) < 0.0
            && let Some(w) = seen_from(body, f.id(), o, axis, wf.radial)
        {
            let laid = Laid::new(&e.plane, o, w.1, axis);
            let along = overlaps(&profiles_extent(&laid, e.regions, 0), w.0.0 * r, w.0.1 * r);
            let up = axial_bounds(body, f.id(), o, axis)
                .is_none_or(|(lo, hi)| overlaps(&profiles_extent(&laid, e.regions, 1), lo, hi));
            if along && up {
                return Err(fail(Stage::Params, EmbossCause::Facing));
            }
        }
    }
    if !body
        .faces()
        .any(|f| touching(body, f.id(), &e.plane, &near).is_some())
    {
        return Ok(None);
    }
    let (w, bounds, whole, read) = match chosen_wall(body, e, tol, &near, true)? {
        Found::Wall(w, b, s, o) => (w, b, s, o),
        Found::NoMatch => return Ok(None),
    };
    let w = *w;
    let p = place(body, e, w, bounds, whole, read.as_ref(), tol, cx)?;
    let first = e
        .regions
        .first()
        .and_then(|r| r.outer().segments().first())
        .ok_or_else(|| fail(Stage::Params, EmbossCause::Params))?;
    let q = p.laid.point(first.point_at(0.5));
    // On the wall face itself, between its angles and heights.
    let inside = |v: f64, a: f64, b: f64| {
        if v > a && v < b {
            v
        } else {
            v.clamp(a + 0.25 * (b - a), b - 0.25 * (b - a))
        }
    };
    let (lo, hi) = bounds;
    let s = inside(q.x, w.angles.0 * w.r, w.angles.1 * w.r);
    let z = inside(q.y, lo, hi);
    let (st, ct) = fmath::sin_cos(s / w.r);
    Ok(Some((
        w.face,
        w.o + w.axis * z + (w.radial * ct + w.round * st) * w.r,
    )))
}

/// The angles of an outside wall seen from `radial`, and its round direction.
fn seen_from(
    body: &Brep,
    face: FaceId,
    o: Point3,
    axis: Vec3,
    radial: Vec3,
) -> Option<((f64, f64), Vec3)> {
    let round = axis.cross(radial);
    let a = wall_angles(body, face, o, axis, radial, round)?;
    Some((a, round))
}

/// Whether the body has a cylindrical face at all: the cheap check before the search for a
/// wall the sketch touches.
#[must_use]
pub fn has_cylinder_emboss_wall(body: &Brep) -> bool {
    body.faces()
        .any(|f| matches!(f.surface(), Surface::Cylinder(_)))
}
