// Written for solidcorex. Apache-2.0.
//! A face on an analytic surface, bounded by a box of its parameters or by a planar region
//! in its uv (research 75 MK15; the pin's `face_on` and `sheet_on`).
//!
//! The result is a sheet of one face. Every edge is an iso-line of the surface and so an
//! exact line or circle: a `u` line of a cylinder or cone is a ruling, of a sphere a
//! meridian circle, of a torus a tube circle; a `v` line of any of the four turned kinds
//! is a circle about the axis. A plane's iso-lines are lines.
//!
//! - **A box** may span a whole period (the seam is one edge used twice), reach a pole (a
//!   sphere's `v = 0` or `1`, a cone's apex: a collapsed edge) and wrap both ways (a torus
//!   is one face on its box `[0, 1] x [0, 1]`), so the kinds' whole faces are boxes too.
//! - **A region** is exact where its segments are iso-lines. On a plane every line and arc
//!   of the region is exact (the plane's uv is metric), so it is the sheet of the region. On
//!   the other kinds only the lines along `u` or `v` are, so the region must be made of them
//!   (an L, a notched rectangle, a frame with a rectangular hole), lie within one period
//!   and touch no pole; anything else is [`Unsupported::Segment`].
//!
//! A procedural surface with an exact NURBS image (an extrusion, a revolution, ...) is written
//! on that image over the bound's hull, in the same uv, and the face carries the image (as
//! the pin's swept split strip is its rational Bezier patch); a kind whose net is a fit is
//! [`Unsupported::FittedSurface`].
//!
//! A NURBS surface goes to `face_nurbs`: the same boxes and regions of iso-lines, every edge
//! an exact iso-curve and every pcurve a line in uv; a straight segment along neither `u` nor
//! `v` is an oblique trim, its edge the surface restricted to the line exactly.
//!
//! The face's front is the side of the surface's normal: its outer loop runs
//! counter-clockwise in uv.

use core::f64::consts::TAU;
use scx_brep::op::{Cx, Removal, Removed};
use std::sync::Arc;

use scx_brep::{Document, EdgeId, FaceId, VertexId};
use scx_curve::arcs::Arcs;
use scx_curve::{Circle, Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

use crate::Made;
use crate::assembly::Assembly;
use crate::error::{Defect, MakeError, Refusal, Unsupported};
use crate::extrude::{given, loops_of};
use crate::face_nurbs::{face_surface, nurbs_face, procedural_face};
use crate::prism::check;
use crate::sheet::sheet;

/// What bounds a [`face`]'s outer loop, in the surface's uv.
#[derive(Debug, Clone)]
pub enum Bound {
    /// The box `[u0, u1] x [v0, v1]`.
    Box(Extent2d),
    /// A planar region in `(u, v)`: its outer loop counter-clockwise, its holes clockwise.
    Region(Region),
}

/// The face of `surface` inside `bound`, as a sheet.
///
/// # Errors
///
/// - [`Refusal::UvBox`] for a box that is empty, longer than a period of the surface or past
///   its domain (a sphere's `v` outside `[0, 1]`, a cone's beyond its apex), and likewise a
///   region whose extent in `u` or `v` is.
/// - [`Unsupported::NurbsFace`] for a NURBS surface whose boundary meets itself (a seam) or has
///   an end no knot insertion reaches (unclamped). A side the surface collapses to a point (a
///   pole) is made: its two ends are one vertex and the edge between them is collapsed. A
///   procedural surface is made on its exact image over the bound's hull, as a NURBS
///   surface is; [`Unsupported::FittedSurface`] for a kind whose net is a fit.
/// - [`Unsupported::Segment`] for a region's segment that is not an iso-line of the surface
///   (anything but a line along `u` or `v`, off a plane; on a NURBS surface any straight
///   segment, an arc only), or that lies on a pole; [`Unsupported::ObliqueTrim`] for a NURBS
///   surface's oblique segment whose restriction cannot be formed.
/// - [`Refusal::SideTooShort`] for a box or region on a plane, cylinder, cone, sphere or
///   torus thinner than the resolution across (PF2810): fewer than two of a loop's sides
///   longer than the zone, two whose middles lie within it, or a run of short sides whose
///   ends spread past it; and for a box at a seam or a pole with a side no longer than the
///   zone. A side of a region, or of a box clear of seams and poles, no longer than the zone
///   among longer ones is left out, its ends made one vertex, and the body records it
///   ([`Removal::Collapsed`], warned as `FeatureRemoved`; PF4835).
/// - [`Refusal::Resolution`] and the region's other refusals, as for [`sheet`].
/// - A [`Defect`] when the body does not finish, or [`MakeError::Full`].
pub fn face(surface: &Surface, bound: &Bound, cx: &mut Cx<'_>) -> Result<Made<FaceId>, MakeError> {
    let doc = cx.doc;
    cx.stop.check()?;
    if let Surface::Nurbs(n) = surface {
        return nurbs_face(
            &face_surface(Arc::clone(n)),
            n,
            bound,
            &mut cx.budget(),
            *doc,
        );
    }
    if let Surface::Procedural(_) = surface {
        return procedural_face(surface, bound, &mut cx.budget(), *doc);
    }
    let shape = Shape::of(surface)?;
    match bound {
        Bound::Box(b) => in_box(surface, &shape, b, *doc),
        Bound::Region(r) => {
            if let Surface::Plane(p) = surface {
                let made = sheet(core::slice::from_ref(r), p.frame(), cx)?;
                let face = made
                    .faces
                    .faces
                    .first()
                    .copied()
                    .ok_or(MakeError::Defect(Defect::Interval))?;
                return Ok(Made {
                    body: made.body,
                    faces: face,
                });
            }
            r.stands_unrounded()?;
            in_region(surface, &shape, r, *doc)
        }
    }
}

/// Where a `v` stands against the surface's domain.
#[derive(Clone, Copy, PartialEq)]
enum Reach {
    /// On the surface, away from a pole.
    Inside,
    /// On a pole's line (within rounding).
    Pole,
    /// Past the surface's domain.
    Outside,
}

#[derive(Clone, Copy)]
enum Kind {
    Plane,
    Cylinder { radius: f64 },
    Cone { radius: f64, slope: f64 },
    Sphere { radius: f64 },
    Torus { major: f64, minor: f64 },
}

/// The kinds' common placement: the frame and its z axis times the sense.
struct Shape {
    frame: Frame,
    z: Vec3,
    kind: Kind,
}

/// Relative slack for a parameter at a period or a pole.
const SNAP: f64 = 1e-12;

impl Shape {
    fn of(surface: &Surface) -> Result<Self, MakeError> {
        let (frame, sense, kind) = match surface {
            Surface::Plane(p) => (*p.frame(), Sense::Forward, Kind::Plane),
            Surface::Cylinder(c) => (
                *c.frame(),
                c.sense(),
                Kind::Cylinder {
                    radius: c.radius().mm(),
                },
            ),
            Surface::Cone(c) => (
                *c.frame(),
                c.sense(),
                Kind::Cone {
                    radius: c.radius().mm(),
                    slope: fmath::tan(c.half_angle()),
                },
            ),
            Surface::Sphere(s) => (
                *s.frame(),
                s.sense(),
                Kind::Sphere {
                    radius: s.radius().mm(),
                },
            ),
            Surface::Torus(t) => (
                *t.frame(),
                t.sense(),
                Kind::Torus {
                    major: t.major().mm(),
                    minor: t.minor().mm(),
                },
            ),
            _ => return Err(MakeError::Unsupported(Unsupported::NurbsFace)),
        };
        Ok(Self {
            frame,
            z: *frame.z() * sense.sign(),
            kind,
        })
    }

    /// The period of `u`, if it has one.
    fn period_u(&self) -> Option<f64> {
        match self.kind {
            Kind::Plane => None,
            Kind::Cylinder { radius } => Some(TAU * radius),
            _ => Some(1.0),
        }
    }

    /// The angle of `u` about the axis: the surface's parameter is the pin's, a rational
    /// quadratic arc to each quarter turn, so it is not proportional to the angle.
    fn angle_u(&self, u: f64) -> f64 {
        self.period_u().map_or(0.0, |p| Arcs::turn(p).angle(u))
    }

    /// The angle of `v` round a tube or up a sphere (from the south pole, `-pi/2` at 0).
    fn angle_v(&self, v: f64) -> f64 {
        match self.kind {
            Kind::Sphere { .. } => Arcs::half().angle(v),
            Kind::Torus { .. } => Arcs::turn(1.0).angle(v),
            _ => 0.0,
        }
    }

    /// The period of `v`, if it has one.
    fn period_v(&self) -> Option<f64> {
        matches!(self.kind, Kind::Torus { .. }).then_some(1.0)
    }

    /// The apex of a cone, `-r / k`.
    fn apex(&self) -> Option<f64> {
        match self.kind {
            Kind::Cone { radius, slope } => Some(-radius / slope),
            _ => None,
        }
    }

    fn reach(&self, v: f64) -> Reach {
        match self.kind {
            Kind::Sphere { .. } => {
                if v < -SNAP || v > 1.0 + SNAP {
                    Reach::Outside
                } else if v <= SNAP || v >= 1.0 - SNAP {
                    Reach::Pole
                } else {
                    Reach::Inside
                }
            }
            Kind::Cone { slope, .. } => {
                let apex = self.apex().unwrap_or(0.0);
                let tol = SNAP * (1.0 + apex.abs());
                // Past the apex is the other nappe: `v` on the far side of it.
                let past = if slope > 0.0 { apex - v } else { v - apex };
                if past > tol {
                    Reach::Outside
                } else if past >= -tol {
                    Reach::Pole
                } else {
                    Reach::Inside
                }
            }
            _ => Reach::Inside,
        }
    }

    /// `v` made the pole's exactly where it is within rounding of it.
    fn snapped(&self, v: f64) -> f64 {
        match (self.kind, self.reach(v)) {
            (Kind::Sphere { .. }, Reach::Pole) => {
                if v < 0.5 {
                    0.0
                } else {
                    1.0
                }
            }
            (Kind::Cone { .. }, Reach::Pole) => self.apex().unwrap_or(v),
            _ => v,
        }
    }

    /// The point of the pole at `v` (snapped), the surface's own formula giving only
    /// roundings of it.
    fn pole_point(&self, v: f64) -> Point3 {
        let o = self.frame.origin();
        match self.kind {
            Kind::Sphere { radius } => o + self.z * (if v < 0.5 { -radius } else { radius }),
            _ => o + self.z * v,
        }
    }

    /// The direction `D(u)` in the frame's `x, y` plane.
    fn dir(&self, u: f64) -> Vec3 {
        let (s, c) = fmath::sin_cos(self.angle_u(u));
        *self.frame.x() * c + *self.frame.y() * s
    }

    /// The circle of the `v` line at `v`: its centre's height along the axis and its
    /// radius.
    fn ring(&self, v: f64) -> Option<(f64, f64)> {
        match self.kind {
            Kind::Plane => None,
            Kind::Cylinder { radius } => Some((v, radius)),
            Kind::Cone { radius, slope } => Some((v, radius + slope * v)),
            Kind::Sphere { radius } => {
                let (s, c) = fmath::sin_cos(self.angle_v(v));
                Some((radius * s, radius * c))
            }
            Kind::Torus { major, minor } => {
                let (s, c) = fmath::sin_cos(self.angle_v(v));
                Some((minor * s, major + minor * c))
            }
        }
    }

    /// The edge along `v = v` over `u` from `u[0]` to `u[1]`, from `ends[0]` to `ends[1]`
    /// ([`Self::v_curve`]).
    fn v_line(
        &self,
        surface: &Surface,
        asm: &mut Assembly<'_>,
        v: f64,
        u: [f64; 2],
        ends: [VertexId; 2],
    ) -> Result<EdgeId, MakeError> {
        let (curve, interval) = self.v_curve(surface, v, u)?;
        side(asm, curve, interval, ends)
    }

    /// The edge along `u = u` over `v` from `v[0]` to `v[1]`, from `ends[0]` to `ends[1]`
    /// ([`Self::u_curve`]).
    fn u_line(
        &self,
        surface: &Surface,
        asm: &mut Assembly<'_>,
        u: f64,
        v: [f64; 2],
        ends: [VertexId; 2],
    ) -> Result<EdgeId, MakeError> {
        let (curve, interval) = self.u_curve(surface, u, v)?;
        side(asm, curve, interval, ends)
    }

    /// The curve along `v = v` over `u` from `u[0]` to `u[1]`, and its interval: a line on a
    /// plane, a circle about the axis elsewhere.
    fn v_curve(
        &self,
        surface: &Surface,
        v: f64,
        u: [f64; 2],
    ) -> Result<(Curve, Extent1d), MakeError> {
        let Some((height, radius)) = self.ring(v) else {
            return straight(surface, [Point2::new(u[0], v), Point2::new(u[1], v)]);
        };
        let centre = self.frame.origin() + self.z * height;
        let frame = Frame::new(centre, *self.frame.z(), self.dir(u[0]))
            .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
        let circle = Circle::new(frame, Length::from_mm(radius), Sense::Forward)?;
        let sweep = self.angle_u(u[1]) - self.angle_u(u[0]);
        let interval = Extent1d::new(0.0, sweep).ok_or(MakeError::Defect(Defect::Interval))?;
        Ok((Curve::Circle(circle), interval))
    }

    /// The curve along `u = u` over `v` from `v[0]` to `v[1]`, and its interval: a line on a
    /// plane, cylinder or cone, a circle through the poles' axis on a sphere or about the
    /// tube's centre on a torus.
    fn u_curve(
        &self,
        surface: &Surface,
        u: f64,
        v: [f64; 2],
    ) -> Result<(Curve, Extent1d), MakeError> {
        let (centre, radius, angle) = match self.kind {
            Kind::Sphere { radius } => (
                self.frame.origin(),
                radius,
                [self.angle_v(v[0]), self.angle_v(v[1])],
            ),
            Kind::Torus { major, minor } => (
                self.frame.origin() + self.dir(u) * major,
                minor,
                [self.angle_v(v[0]), self.angle_v(v[1])],
            ),
            _ => return straight(surface, [Point2::new(u, v[0]), Point2::new(u, v[1])]),
        };
        let d = self.dir(u);
        let (s, c) = fmath::sin_cos(angle[0]);
        // Counter-clockwise from `D` toward the axis: `v` runs up the sphere and round
        // the tube.
        let frame = Frame::new(centre, d.cross(self.z), d * c + self.z * s)
            .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
        let circle = Circle::new(frame, Length::from_mm(radius), Sense::Forward)?;
        let interval =
            Extent1d::new(0.0, angle[1] - angle[0]).ok_or(MakeError::Defect(Defect::Interval))?;
        Ok((Curve::Circle(circle), interval))
    }
}

/// The straight curve between the surface's points at `uv`, over `[0, 1]`.
fn straight(surface: &Surface, uv: [Point2; 2]) -> Result<(Curve, Extent1d), MakeError> {
    let (p, q) = (surface.point(uv[0]), surface.point(uv[1]));
    let line = Line::new(p, q - p)?;
    let unit = Extent1d::new(0.0, 1.0).ok_or(MakeError::Defect(Defect::Interval))?;
    Ok((Curve::Line(line), unit))
}

/// The face's side along `curve` over `interval`, from `ends[0]` to `ends[1]`, refused
/// [`Refusal::SideTooShort`] where the check would find it too short (PF2810): a box at a
/// seam or a pole thinner than the resolution there, which no face of the document can have.
fn side(
    asm: &mut Assembly<'_>,
    curve: Curve,
    interval: Extent1d,
    ends: [VertexId; 2],
) -> Result<EdgeId, MakeError> {
    let res = asm.doc().resolution();
    if let Some(length) = scx_brep::edge_too_short(&curve, interval, res) {
        return Err(MakeError::Refused(Refusal::SideTooShort {
            length,
            floor: res.zone(),
        }));
    }
    asm.edge(curve, interval, ends)
}

fn uv_box(u: [f64; 2], v: [f64; 2]) -> MakeError {
    MakeError::Refused(Refusal::UvBox { u, v })
}

/// How a parameter range sits against its direction's period: `Some(true)` when it is a
/// whole period, `Some(false)` when it is less, `None` when it is longer.
fn wraps(length: f64, period: Option<f64>) -> Option<bool> {
    match period {
        None => Some(false),
        Some(p) if length > p * (1.0 + SNAP) => None,
        Some(p) => Some(length >= p * (1.0 - SNAP)),
    }
}

/// Whether the box `bx` on `surface` has an edge of some length at both ends of its `v`: neither
/// is a pole, or near enough to one for the writer to close it there.
pub(crate) fn keeps_both_rims(surface: &Surface, bx: &Extent2d) -> bool {
    let v = bx.y_interval();
    Shape::of(surface)
        .is_ok_and(|s| [v.min(), v.max()].map(|v| s.reach(v)) == [Reach::Inside, Reach::Inside])
}

fn in_box(
    surface: &Surface,
    shape: &Shape,
    bx: &Extent2d,
    doc: Document,
) -> Result<Made<FaceId>, MakeError> {
    let (ui, vi) = (bx.x_interval(), bx.y_interval());
    let (u0, v0, v1) = (ui.min(), vi.min(), vi.max());
    let refused = || uv_box([ui.min(), ui.max()], [vi.min(), vi.max()]);
    let (du, dv) = (ui.length(), vi.length());
    if !(du > 0.0 && dv > 0.0 && du.is_finite() && dv.is_finite()) {
        return Err(refused());
    }
    let full_u = wraps(du, shape.period_u()).ok_or_else(refused)?;
    let full_v = wraps(dv, shape.period_v()).ok_or_else(refused)?;
    let (r0, r1) = (shape.reach(v0), shape.reach(v1));
    if r0 == Reach::Outside || r1 == Reach::Outside {
        return Err(refused());
    }
    let (pole0, pole1) = (r0 == Reach::Pole, r1 == Reach::Pole);
    // A whole period is exactly one, so the seam is one parameter.
    let u1 = match (full_u, shape.period_u()) {
        (true, Some(p)) => u0 + p,
        _ => ui.max(),
    };
    let (v0, v1) = match (full_v, shape.period_v()) {
        (true, Some(p)) => (v0, v0 + p),
        _ => (shape.snapped(v0), shape.snapped(v1)),
    };
    // A box of four sides, none at a pole or a seam: its sides measured once, up front. A side
    // thinner than the resolution is left out as a region's is (PF4835; the pin's `face_on`
    // merges its ends too); else the sides measured are the edges.
    let mut plain: Vec<LoopSide> = Vec::new();
    if !(full_u || full_v || pole0 || pole1) {
        let p = |u: f64, v: f64| Point2::new(u, v);
        let corners = [p(u0, v0), p(u1, v0), p(u1, v1), p(u0, v1)];
        let sides: Vec<Segment> = (0..4)
            .filter_map(|i| {
                let start = *corners.get(i)?;
                let end = *corners.get((i + 1) % 4)?;
                Some(Segment::Line { start, end })
            })
            .collect();
        plain = loop_sides(surface, shape, &sides, doc.resolution())?;
        if plain.iter().any(|s| s.short.is_some()) {
            return sheet_of_loops(surface, shape, &[&sides], doc);
        }
    }
    let place = |u: f64, v: f64, pole: bool| {
        if pole {
            shape.pole_point(v)
        } else {
            surface.point(Point2::new(u, v))
        }
    };
    let mut asm = Assembly::sheets(&doc);
    // The corners, with the ones a period, a seam or a pole makes one made once.
    let c00 = asm.vertex(place(u0, v0, pole0))?;
    let c10 = if full_u || pole0 {
        c00
    } else {
        asm.vertex(place(u1, v0, false))?
    };
    let c01 = if full_v {
        c00
    } else {
        asm.vertex(place(u0, v1, pole1))?
    };
    let c11 = if full_v {
        c10
    } else if full_u || pole1 {
        c01
    } else {
        asm.vertex(place(u1, v1, false))?
    };
    let bottom = if pole0 {
        asm.collapsed(c00)?
    } else if let Some(s) = plain.first() {
        asm.edge(s.curve.clone(), s.interval, [c00, c10])?
    } else {
        shape.v_line(surface, &mut asm, v0, [u0, u1], [c00, c10])?
    };
    let top = if full_v {
        bottom
    } else if pole1 {
        asm.collapsed(c01)?
    } else if let Some(s) = plain.get(2) {
        asm.edge(s.curve.clone(), s.interval, [c01, c11])?
    } else {
        shape.v_line(surface, &mut asm, v1, [u0, u1], [c01, c11])?
    };
    let left = if let Some(s) = plain.get(3) {
        asm.edge(s.curve.clone(), s.interval, [c00, c01])?
    } else {
        shape.u_line(surface, &mut asm, u0, [v0, v1], [c00, c01])?
    };
    let right = if full_u {
        left
    } else if let Some(s) = plain.get(1) {
        asm.edge(s.curve.clone(), s.interval, [c10, c11])?
    } else {
        shape.u_line(surface, &mut asm, u1, [v0, v1], [c10, c11])?
    };
    // Counter-clockwise in uv: along the bottom, up the right, back along the top, down
    // the left. A collapsed edge is used as it is.
    let top_sense = if pole1 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    let face = asm.sheet_face(
        surface.clone(),
        &[vec![
            (bottom, Sense::Forward),
            (right, Sense::Forward),
            (top, top_sense),
            (left, Sense::Reversed),
        ]],
    )?;
    Ok(Made {
        body: asm.finish()?,
        faces: face,
    })
}

fn in_region(
    surface: &Surface,
    shape: &Shape,
    region: &Region,
    doc: Document,
) -> Result<Made<FaceId>, MakeError> {
    check(core::slice::from_ref(region), doc.resolution())?;
    // The ends of every segment, to check the region against the surface before building.
    let mut ends = Vec::new();
    for (l, turned, in_loop) in loops_of(region) {
        let n = l.segments().len();
        for (i, s) in l.segments().iter().enumerate() {
            let at = given(in_loop, turned, n, i);
            let Segment::Line { start, end } = *s else {
                return Err(MakeError::Unsupported(Unsupported::Segment(at)));
            };
            if start.x != end.x && start.y != end.y {
                return Err(MakeError::Unsupported(Unsupported::Segment(at)));
            }
            ends.push(start);
            if shape.reach(start.y) == Reach::Pole || shape.reach(end.y) == Reach::Pole {
                return Err(MakeError::Unsupported(Unsupported::Segment(at)));
            }
        }
    }
    let bx = Extent2d::hull(ends).ok_or(MakeError::Defect(Defect::Interval))?;
    let (ui, vi) = (bx.x_interval(), bx.y_interval());
    let refused = || uv_box([ui.min(), ui.max()], [vi.min(), vi.max()]);
    let within = |length: f64, period: Option<f64>| period.is_none_or(|p| length < p);
    if !(within(ui.length(), shape.period_u())
        && within(vi.length(), shape.period_v())
        && shape.reach(vi.min()) != Reach::Outside
        && shape.reach(vi.max()) != Reach::Outside)
    {
        return Err(refused());
    }
    let loops: Vec<&[Segment]> = loops_of(region).map(|(l, _, _)| l.segments()).collect();
    sheet_of_loops(surface, shape, &loops, doc)
}

/// The sheet of one face on `surface` bounded by `loops` of iso-line segments in uv (the
/// first the outer one, counter-clockwise; checked before), every side thinner than the
/// resolution left out as [`loop_vertices`] says.
fn sheet_of_loops(
    surface: &Surface,
    shape: &Shape,
    segment_loops: &[&[Segment]],
    doc: Document,
) -> Result<Made<FaceId>, MakeError> {
    let res = doc.resolution();
    let mut asm = Assembly::sheets(&doc);
    let mut loops = Vec::with_capacity(segment_loops.len());
    for l in segment_loops {
        let sides = loop_sides(surface, shape, l, res)?;
        let vertices = loop_vertices(surface, &sides, res, &mut asm)?;
        let mut uses = Vec::with_capacity(sides.len());
        for (i, s) in sides.iter().enumerate() {
            if s.short.is_some() {
                continue;
            }
            let (from, to) = (
                vertices.get(i).copied(),
                vertices.get((i + 1) % sides.len()).copied(),
            );
            let (Some(from), Some(to)) = (from, to) else {
                return Err(MakeError::Defect(Defect::Interval));
            };
            // The edge runs up the parameter; the use runs the segment's way.
            let (sense, ends) = if s.up {
                (Sense::Forward, [from, to])
            } else {
                (Sense::Reversed, [to, from])
            };
            uses.push((asm.edge(s.curve.clone(), s.interval, ends)?, sense));
        }
        loops.push(uses);
    }
    let face = asm.sheet_face(surface.clone(), &loops)?;
    Ok(Made {
        body: asm.finish()?,
        faces: face,
    })
}

/// A side of a region's loop on the surface, in the order the region runs it.
struct LoopSide {
    /// Where the segment starts, in uv.
    start: Point2,
    /// The iso-line it lies on, running up the parameter, and its interval.
    curve: Curve,
    interval: Extent1d,
    /// Whether the segment runs up the parameter (the edge's own way).
    up: bool,
    /// Its length by the check's measure, where that is no more than the zone
    /// (`scx_brep::edge_too_short`): a side thinner than the resolution.
    short: Option<Length>,
}

/// The sides of the loop `segments` on the surface: lines along `u` or `v` (checked
/// before).
fn loop_sides(
    surface: &Surface,
    shape: &Shape,
    segments: &[Segment],
    res: Resolution,
) -> Result<Vec<LoopSide>, MakeError> {
    let mut sides = Vec::with_capacity(segments.len());
    for s in segments {
        let Segment::Line { start, end } = *s else {
            return Err(MakeError::Defect(Defect::Interval));
        };
        let up = start.x < end.x || start.y < end.y;
        let (lo, hi) = if up { (start, end) } else { (end, start) };
        let (curve, interval) = if start.y == end.y {
            shape.v_curve(surface, start.y, [lo.x, hi.x])?
        } else {
            shape.u_curve(surface, start.x, [lo.y, hi.y])?
        };
        let short = scx_brep::edge_too_short(&curve, interval, res);
        sides.push(LoopSide {
            start,
            curve,
            interval,
            up,
            short,
        });
    }
    Ok(sides)
}

/// The vertex at the start of each of `sides`. A run of sides thinner than the resolution
/// (PF4835, the sub-resolution rule: such geometry is removed with a warning, never refused)
/// is left out, its ends made one vertex: on the surface at the middle of the run's ends in
/// uv, which every end of the run must lie within the zone of, recorded on the body as
/// [`Removal::Collapsed`]. A loop left with fewer than two sides, or with two whose middles
/// lie within the zone of each other, is thinner than the resolution across
/// ([`Refusal::SideTooShort`]): a face cannot be made of it, and a maker cannot return
/// nothing.
fn loop_vertices(
    surface: &Surface,
    sides: &[LoopSide],
    res: Resolution,
    asm: &mut Assembly<'_>,
) -> Result<Vec<VertexId>, MakeError> {
    let n = sides.len();
    let too_short = |length: Length| {
        MakeError::Refused(Refusal::SideTooShort {
            length,
            floor: res.zone(),
        })
    };
    let first_short = sides.iter().find_map(|s| s.short);
    let Some(first_short) = first_short else {
        return sides
            .iter()
            .map(|s| asm.vertex(surface.point(s.start)))
            .collect();
    };
    let long: Vec<&LoopSide> = sides.iter().filter(|s| s.short.is_none()).collect();
    let thin = match long.as_slice() {
        [a, b] => {
            // two sides left meet at both ends: a lens, thinner than the resolution where
            // their middles are within the zone
            let middle = |s: &LoopSide| s.curve.point(s.interval.mid());
            middle(a).distance(middle(b)) <= res.zone().mm()
        }
        [_, _, _, ..] => false,
        _ => true,
    };
    if thin {
        return Err(too_short(first_short));
    }
    let is_short = |i: usize| sides.get(i % n).is_some_and(|s| s.short.is_some());
    let mut vertices: Vec<Option<VertexId>> = vec![None; n];
    // each run starts at a short side after a long one (there is a long one)
    for first in (0..n).filter(|&i| is_short(i) && !is_short(i + n - 1)) {
        let count = (first..first + n).take_while(|&i| is_short(i)).count();
        // the run's vertices: the start of each of its sides and the end of its last
        let at = |k: usize| sides.get((first + k) % n).map(|s| s.start);
        let ends: Vec<Point2> = (0..=count).filter_map(at).collect();
        let (Some(&a), Some(&b)) = (ends.first(), ends.last()) else {
            return Err(MakeError::Defect(Defect::Interval));
        };
        let middle = Point2::new(0.5 * (a.x + b.x), 0.5 * (a.y + b.y));
        let point = surface.point(middle);
        let mut reach = 0.0_f64;
        for &e in &ends {
            reach = reach.max(surface.point(e).distance(point));
        }
        let length: f64 = (first..first + count)
            .filter_map(|i| sides.get(i % n).and_then(|s| s.short))
            .map(Length::mm)
            .sum();
        if reach.is_nan() || reach > res.zone().mm() {
            return Err(too_short(Length::from_mm(length)));
        }
        let v = asm.vertex(point)?;
        for k in 0..=count {
            if let Some(slot) = vertices.get_mut((first + k) % n) {
                *slot = Some(v);
            }
        }
        // what is gone lies within `reach` of the vertex: a disc's area, at most
        // `reach` across
        let area = core::f64::consts::PI * reach * reach;
        asm.note_removed(Removed {
            how: Removal::Collapsed,
            area,
            bound: area * reach,
            owed: None,
        });
    }
    vertices
        .into_iter()
        .zip(sides)
        .map(|(v, s)| v.map_or_else(|| asm.vertex(surface.point(s.start)), Ok))
        .collect()
}
