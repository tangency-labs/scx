// Written for solidcorex. Apache-2.0.
//! The exact rounds (research 80 row BL4): which blends are an analytic surface, decided from
//! the definition before anything is built.
//!
//! A ball of radius `r` touching two supports has its centre where the supports' offsets by
//! `s_i r` meet. Where both supports are invariant along a common line or about a common
//! axis, that meeting is a 2-D problem, and the round is the 2-D answer swept:
//!
//! - **The line class.** Two non-parallel planes, a plane and a cylinder whose axis is
//!   parallel to it, or two cylinders with parallel axes: each support's section square to
//!   the line is a line or a circle, the centre is a point of that section, and the round is
//!   swept along the line. A circular section gives a [`Cylinder`] of radius `r` about the
//!   centre's line; a chord gives the [`Plane`] through the feet's lines.
//! - **The circle class.** Supports of revolution about one axis (a plane square to it, a
//!   cylinder, cone or torus on it, a sphere centred on it): each one's meridian, in the
//!   half-plane of `(rho, h)` (distance from the axis, height along it), is a line or a
//!   circle, and the round is the meridian answer revolved. A circular section gives a
//!   [`Torus`] (a horn torus where the centre's distance from the axis is `r`) or, with the
//!   centre on the axis, a [`Sphere`]; a chord gives the [`Plane`], [`Cylinder`] or [`Cone`]
//!   the chord between the feet sweeps.
//!   A wall revolved from an arc whose circle reaches past the axis is a band of a spindle
//!   torus, read as its circle where the caller asks for it ([`Support::on_spindle`]).
//! - **A ball that does not move.** A cylinder or torus of radius `r` with the ball inside
//!   offsets to its axis or its core circle; where that curve crosses the other support's
//!   offset at one point (an oblique plane, a sphere, a cylinder or a cone, or another such
//!   axis), the ball's centre is fixed and a circular round is the [`Sphere`] about it
//!   ([`Blend::still`], row `PF896`; the pin's `classify_ball_on_collapsed_offset`). The
//!   plane square to the axis is the circle class's centre on the axis (the corner of three
//!   planes, rounded edge then corner).
//!
//! - **A rolling ball whose radius grows linearly between two planes** (research 80 row
//!   `BL56c`). A [`super::Law`] of [`super::LawRound::RollingBall`] whose values lie on a
//!   line, between two planes along their line: the ball's centre `c` runs along a line at
//!   the rate `c'` and its radius at the rate `r'`, and the envelope of the balls is the
//!   [`Cone`] about the centres' line through each ball's characteristic circle, centred at
//!   `c - (r r' / |c'|^2) c'` with radius `r cos φ` (`sin φ = r' / |c'|`), its half-angle
//!   `φ` ([`law_cone`]). Its rails are the cone's rulings where the planes touch it. One
//!   whose values are all one (a constant piece of a law with a corner, row `PT200`) is the
//!   round of that radius.
//!
//! Every other blend is `None`: a Gⁿ or conic section, a chord width or a cross-section
//! round where the radius varies along the round, a NURBS or procedural support (but for a
//! stand-in and a spindle torus above), and the
//! classes a ball sweeps that are not one of these kinds (the pin's rational and nodal
//! classes, a spindle torus).
//!
//! The decision reads each support at its rail's point at one spine parameter (the domain's
//! middle), which seeds which of the meeting points is the centre, as the rails seed the
//! station. Sizes and directions are compared to rounding (`ROUNDING` of the scale, or of
//! one): a blend is classed when its data says it is one, not when it is near one.
//!
//! The round's orientation continues support `0`'s: its normal agrees with support `0`'s at
//! the foot, so it points away from the ball's centre exactly when the ball is on the back of
//! support `0` ([`Side::Back`]).

use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use std::sync::Arc;

use scx_curve::{Curve, Curve2};

use super::{Blend, Law, LawRound, Measure, RolledOff, Section, Side, Size, Support};
use crate::invert::Closest;
use crate::{
    Cone, Cylinder, Definition, Generator, Plane, Procedural, Sphere, SpindlePart, SpindleView,
    StandInError, Surface, Torus, TorusPart,
};
use scx_num::invert::Foot;

/// How close to zero, relative to the problem's scale (lengths) or to one (directions), a
/// difference is taken as rounding: `1e-12`, some four thousand roundings of a unit.
const ROUNDING: f64 = 1e-12;

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

/// An exact round (module docs): the analytic surface a blend is, decided from its
/// definition ([`Blend::exact`]).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum ExactRound {
    /// A chord across the line class's wedge, or swept about an axis at one height.
    Plane(Plane),
    /// A circular round along a line, or a chord swept about an axis at one distance.
    Cylinder(Cylinder),
    /// A chord swept about an axis, its feet at different distances and heights.
    Cone(Cone),
    /// A circular round whose ball's centre does not move, or sweeps a circle of radius zero.
    Sphere(Sphere),
    /// A circular round about an axis.
    Torus(Torus),
    /// A circular round about an axis whose centre circle is nearer the axis than the ball: a
    /// band of a spindle torus's apple (row `PF1080b`).
    Spindle(SpindleRound),
}

impl ExactRound {
    /// The round as a surface.
    #[must_use]
    pub fn surface(&self) -> Surface {
        match self {
            Self::Plane(s) => Surface::Plane(*s),
            Self::Cylinder(s) => Surface::Cylinder(*s),
            Self::Cone(s) => Surface::Cone(*s),
            Self::Sphere(s) => Surface::Sphere(*s),
            Self::Torus(s) => Surface::Torus(*s),
            Self::Spindle(s) => s.surface(),
        }
    }
}

impl Blend {
    /// The analytic surface this blend is, or `None` where it is no such surface (module
    /// docs): the decision on the definition that replaces the pin's try-then-check
    /// (`c3_try_analytic`) and its exact-class flag. A function of the definition alone.
    #[must_use]
    pub fn exact(&self) -> Option<ExactRound> {
        self.exact_as(Held::Net)
    }

    /// The closed form a held chamfer's net keeps as its definition (row `PF5146`, the pin's
    /// `fillet_exact::keep_circle_chord` and its surface's `set_exact_round`): setbacks held
    /// at every station ([`Size::Setbacks`]) on two supports whose sections are lines, where the feet's wedge is the lines' own at every station, so the offsets
    /// are fixed and the chamfer is the class's plane, cylinder or cone. `None` for every
    /// other blend, an exact one included ([`Blend::exact`]).
    ///
    /// The blend is built, met and cut as its net, as the pin's is: the closed form is only
    /// the definition the made face's net keeps ([`crate::BlendSurface::kept`]), never a
    /// surface its intersections run on (an exact cone met by a neighbour's fitted net nearly tangent leaves the net's fit
    /// ripple as large as the crossing angle).
    #[must_use]
    pub fn kept(&self) -> Option<ExactRound> {
        match self.size {
            Size::Setbacks(_) => self.exact_as(Held::Kept),
            _ => None,
        }
    }

    /// [`Blend::exact`], held setbacks read as `held` says.
    fn exact_as(&self, held: Held) -> Option<ExactRound> {
        if !self.two_sided() {
            return None;
        }
        match self.section {
            Section::Circle | Section::Chord => {}
            _ => return None,
        }
        if let Size::Law(law) = &self.size
            && law.round() == LawRound::RollingBall
            && law.varies()
        {
            return law_cone(&self.supports, self.spine.single()?, law, self.section);
        }
        // chords held over a face rolled off start on that face: the two supports read here meet
        // elsewhere than at the spine, and the distances from there are others (row PF11236)
        if matches!(self.size, Size::Chords(_))
            && (self.supports.iter()).any(|s| s.leads().iter().any(RolledOff::throughout))
        {
            return None;
        }
        let a = analyse_as(self, held)?;
        match (a.class, self.section) {
            (Class::Line(m), Section::Circle) => line_round(&m, &a),
            (Class::Line(m), _) => line_chord(&m, &a),
            (Class::Circle(m), Section::Circle) => circle_round(&m, &a),
            (Class::Circle(m), _) => circle_chord(&m, &a),
            (Class::Fixed(c), Section::Circle) => sphere(c, a.radius, a.sides[0]),
            (Class::Fixed(_), _) => None,
        }
    }

    /// The length within which this blend's class takes two lengths of its section as one
    /// ([`Blend::exact`]): rounding at the scale of its supports' points, radii and its size,
    /// so it goes with how far from the origin they are. `None` where a support is of no
    /// analytic kind, and there is no class.
    #[must_use]
    pub fn rounding(&self) -> Option<Length> {
        reads(self).map(|(_, tol)| Length::from_mm(tol))
    }

    /// The still ball of a circular section of constant radius where one support is a
    /// cylinder or torus as wide as the ball, to `slack` or rounding, and its axis or core
    /// circle crosses the other support's offset (module docs, "A ball that does not move").
    #[must_use]
    pub fn still(&self, slack: Length) -> Option<Still> {
        let (Section::Circle, &Size::Constant(r)) = (self.section, &self.size) else {
            return None;
        };
        if on_spindle(self) || !self.two_sided() {
            return None;
        }
        let (reads, tol) = reads(self)?;
        let sides = self.supports.each_ref().map(Support::side);
        still(&reads, r.mm(), tol, slack.mm().max(tol), sides)
    }
}

// ---------------------------------------------------------------- the 2-D problem

/// A ball whose centre stands still on one support's collapsed offset ([`Blend::still`]):
/// every ball that touches both supports is this one.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Still {
    centre: Point3,
    collapsed: usize,
    core: Core,
    sine: f64,
    reach: f64,
    sense: Sense,
}

impl Still {
    /// The ball's centre.
    #[must_use]
    pub fn centre(&self) -> Point3 {
        self.centre
    }

    /// Which support is as wide as the ball: `0` or `1`.
    #[must_use]
    pub fn collapsed(&self) -> usize {
        self.collapsed
    }

    /// The unit tangent at the centre of that support's axis or core circle: the ball
    /// touches the support along its great circle square to this.
    #[must_use]
    pub fn along(&self) -> Vec3 {
        self.core.at(self.centre).1
    }

    /// How far that support's radius is from the ball's.
    #[must_use]
    pub fn gap(&self) -> f64 {
        self.core.gap
    }

    /// The sine of the angle the axis or core circle crosses the other support's offset at.
    #[must_use]
    pub fn sine(&self) -> f64 {
        self.sine
    }

    /// The largest of the ball's radius and the centre's distance from the point each
    /// support but a plane is placed at: an angle of `d` over it moves a point there by `d`.
    #[must_use]
    pub fn reach(&self) -> f64 {
        self.reach
    }

    /// The sense of the round, a sphere about [`Still::centre`].
    #[must_use]
    pub fn sense(&self) -> Sense {
        self.sense
    }

    /// The direction from the centre to the great circle's point where `p`, a point of the
    /// collapsed support, is turned to along that support: along the cylinder's axis, or
    /// about the torus's. `None` for a point with no such direction.
    #[must_use]
    pub fn towards(&self, p: Point3) -> Option<Vec3> {
        let Core { o, a, major, .. } = self.core;
        let d = p - o;
        let h = d.dot(a);
        let across = d - a * h;
        let way = if major == 0.0 {
            across
        } else {
            let w = self.centre - o;
            let out = (w - a * w.dot(a)).normalized()?;
            *out * (across.length() - major) + a * h
        };
        way.normalized().map(|u| *u)
    }
}

/// The axis of a cylinder as wide as the ball (`major` zero), or the core circle of a torus
/// whose tube is.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Core {
    o: Point3,
    a: Vec3,
    major: f64,
    gap: f64,
}

impl Core {
    /// The collapsed offset of `x` for a ball of radius `r`, to `slack`.
    fn of(x: &Read, r: f64, slack: f64) -> Option<Self> {
        let Kind::Axial { o, a, shape } = x.kind else {
            return None;
        };
        let (major, minor, away) = match shape {
            Axial::Cylinder { radius, away } => (0.0, radius, away),
            Axial::Torus { major, minor, away } => (major, minor, away),
            Axial::Cone => return None,
        };
        let gap = (minor + away * x.side * r).abs();
        (gap <= slack).then_some(Self { o, a, major, gap })
    }

    /// The point of the core nearest `p`, and the unit tangent there.
    fn at(&self, p: Point3) -> (Point3, Vec3) {
        let d = p - self.o;
        let h = d.dot(self.a);
        if self.major == 0.0 {
            return (self.o + self.a * h, self.a);
        }
        match (d - self.a * h).normalized() {
            Some(u) => (self.o + *u * self.major, self.a.cross(*u)),
            None => (self.o, Vec3::ZERO),
        }
    }

    /// The core's point `s` further on from its point `p` along its tangent `t`.
    fn on(&self, p: Point3, t: Vec3, s: f64) -> Point3 {
        if self.major == 0.0 {
            return p + t * s;
        }
        let (w, q) = (p - self.o, s / self.major);
        self.o + w * fmath::cos(q) + t * (self.major * fmath::sin(q))
    }
}

/// How far `x` stands off the support `read`, along its normal, and that normal there:
/// closed form on a plane, sphere, cylinder or cone, `None` on a torus and where the
/// support's offset by `r` has no size left.
fn off(read: &Read, x: Point3, r: f64, tol: f64) -> Option<(f64, Vec3)> {
    let left = |radius: f64, away: f64| radius + away * read.side * r > tol;
    match read.kind {
        Kind::Plane { n } => Some((n.dot(x - read.p), n)),
        Kind::Sphere { c, radius, away } => {
            let (d, u) = (x - c).length_and_unit()?;
            left(radius, away).then_some((away * (d - radius), *u * away))
        }
        Kind::Axial { o, a, shape } => {
            let d = x - o;
            let (rho, u) = (d - a * d.dot(a)).length_and_unit()?;
            match shape {
                Axial::Cylinder { radius, away } => {
                    left(radius, away).then_some((away * (rho - radius), *u * away))
                }
                Axial::Cone => {
                    let m = Meridian { o, a };
                    let n = m.dir2(read.p, read.n).normalized()?;
                    let w = m.to2(x) - m.to2(read.p);
                    Some((n.dot(w), *u * n.x + a * n.y))
                }
                Axial::Torus { .. } => None,
            }
        }
    }
}

/// Newton steps at most to a still ball's centre (the pin's).
const STILL_STEPS: usize = 50;

/// The ball of radius `r` whose centre is where one support's collapsed offset (to `slack`)
/// crosses the other's, from the crossing nearest the rails' own (module docs).
fn still(reads: &[Read; 2], r: f64, tol: f64, slack: f64, sides: [Side; 2]) -> Option<Still> {
    let [a, b] = reads;
    let (collapsed, core, other) = match (Core::of(a, r, slack), Core::of(b, r, slack)) {
        (Some(c), None) => (0, c, b),
        (None, Some(c)) => (1, c, a),
        _ => return None,
    };
    let (mut x, mut t) = core.at(seed_centre(reads, [r; 2]));
    for _ in 0..STILL_STEPS {
        let (d, n) = off(other, x, r, tol)?;
        let slope = n.dot(t);
        if slope.abs() <= ROUNDING {
            return None;
        }
        let step = (other.side * r - d) / slope;
        (x, t) = core.at(core.on(x, t, step));
        if step.abs() <= tol {
            let (d, n) = off(other, x, r, tol)?;
            return ((d - other.side * r).abs() <= tol).then(|| Still {
                centre: x,
                collapsed,
                core,
                sine: n.dot(t).abs(),
                reach: reads
                    .iter()
                    .filter_map(|s| match s.kind {
                        Kind::Plane { .. } => None,
                        Kind::Axial { o, .. } => Some(o),
                        Kind::Sphere { c, .. } => Some(c),
                    })
                    .fold(r, |m, o| m.max((x - o).length())),
                sense: round_sense(sides[0]),
            });
        }
    }
    None
}

/// A support's section: a line through `p` with the support's normal `n`, or a circle about
/// `c` of radius `radius` whose support's normal points away from `c` for `away = 1`.
#[derive(Debug, Clone, Copy)]
pub(super) enum Trace {
    Line { p: Point2, n: Vec2 },
    Circle { c: Point2, radius: f64, away: f64 },
}

impl Trace {
    /// The section of the support's offset by `by` along its normal, `None` where a circle's
    /// radius reaches zero (to `tol`) or below.
    fn offset(self, by: f64, tol: f64) -> Option<Self> {
        match self {
            Self::Line { p, n } => Some(Self::Line { p: p + n * by, n }),
            Self::Circle { c, radius, away } => {
                let radius = radius + away * by;
                (radius > tol).then_some(Self::Circle { c, radius, away })
            }
        }
    }

    /// The foot of the ball centred at `x` on this section, along its normal.
    fn foot(self, x: Point2) -> Option<Point2> {
        match self {
            Self::Line { p, n } => Some(x - n * n.dot(x - p)),
            Self::Circle { c, radius, .. } => {
                let u = (x - c).normalized()?;
                Some(c + *u * radius)
            }
        }
    }
}

/// `(x, y)` turned a quarter counter-clockwise.
fn perp(v: Vec2) -> Vec2 {
    Vec2::new(-v.y, v.x)
}

/// The points where two offset sections meet (up to two), to `tol`.
fn meet(a: Trace, b: Trace, tol: f64) -> Vec<Point2> {
    match (a, b) {
        (Trace::Line { p, n }, Trace::Line { p: q, n: m }) => {
            let det = n.x * m.y - n.y * m.x;
            if det.abs() <= ROUNDING {
                return Vec::new();
            }
            let (c0, c1) = (n.dot(p.to_vec()), m.dot(q.to_vec()));
            vec![Point2::new(
                (c0 * m.y - c1 * n.y) / det,
                (n.x * c1 - m.x * c0) / det,
            )]
        }
        (Trace::Line { p, n }, Trace::Circle { c, radius, .. })
        | (Trace::Circle { c, radius, .. }, Trace::Line { p, n }) => {
            let off = n.dot(p - c);
            let h2 = radius * radius - off * off;
            if h2 < -2.0 * tol * radius {
                return Vec::new();
            }
            let base = c + n * off;
            let h = h2.max(0.0).sqrt();
            let t = perp(n);
            vec![base + t * h, base - t * h]
        }
        (
            Trace::Circle {
                c: c0, radius: r0, ..
            },
            Trace::Circle {
                c: c1, radius: r1, ..
            },
        ) => {
            let d = (c1 - c0).length();
            if d <= tol {
                return Vec::new();
            }
            let u = (c1 - c0) / d;
            let a = (d * d + r0 * r0 - r1 * r1) / (2.0 * d);
            let h2 = r0 * r0 - a * a;
            if h2 < -2.0 * tol * r0 {
                return Vec::new();
            }
            let h = h2.max(0.0).sqrt();
            let base = c0 + u * a;
            vec![base + perp(u) * h, base - perp(u) * h]
        }
    }
}

// ---------------------------------------------------------------- classes

/// The plane square to the line class's direction, through `o`, with axes `x`, `y`.
#[derive(Debug, Clone, Copy)]
pub(super) struct Section2 {
    o: Point3,
    x: Vec3,
    y: Vec3,
    e: Vec3,
}

impl Section2 {
    fn new(o: Point3, e: Vec3) -> Option<Self> {
        let f = frame(o, e)?;
        Some(Self {
            o,
            x: *f.x(),
            y: *f.y(),
            e: *f.z(),
        })
    }

    fn to2(&self, p: Point3) -> Point2 {
        let d = p - self.o;
        Point2::new(d.dot(self.x), d.dot(self.y))
    }

    fn dir2(&self, v: Vec3) -> Vec2 {
        Vec2::new(v.dot(self.x), v.dot(self.y))
    }

    fn to3(&self, q: Point2) -> Point3 {
        self.o + self.x * q.x + self.y * q.y
    }

    fn dir3(&self, v: Vec2) -> Vec3 {
        self.x * v.x + self.y * v.y
    }
}

/// The circle class's axis through `o` along the unit `a`; a point's meridian coordinates
/// are `(rho, h)`.
#[derive(Debug, Clone, Copy)]
pub(super) struct Meridian {
    o: Point3,
    a: Vec3,
}

impl Meridian {
    fn to2(&self, p: Point3) -> Point2 {
        let d = p - self.o;
        let h = d.dot(self.a);
        Point2::new((d - self.a * h).length(), h)
    }

    /// The meridian components of `v`, a normal at `p` of a surface about the axis: `v` lies in
    /// the half-plane of `p`, so its part square to the axis is all radial, and `p` tells only
    /// which way that part points. The way from the axis to `p` is no direction to measure along
    /// where `p` is on the axis to rounding, as the foot of a ball as wide as the post it rounds
    /// is: there it is the rounding of `p`, and leans along the axis by as much as `p`'s own
    /// rounding is of it. 1e5 from the origin that leant a plane's normal by 1.4e-4, and moved the
    /// ball's centre 5e-8 (row `PF9844`).
    fn dir2(&self, p: Point3, v: Vec3) -> Vec2 {
        let d = p - self.o;
        let along = v.dot(self.a);
        let out = v - self.a * along;
        let radial = d - self.a * d.dot(self.a);
        Vec2::new(out.length().copysign(out.dot(radial)), along)
    }

    fn at(&self, h: f64) -> Point3 {
        self.o + self.a * h
    }
}

#[derive(Debug, Clone, Copy)]
pub(super) enum Class {
    Line(Section2),
    Circle(Meridian),
    /// The ball's centre, fixed.
    Fixed(Point3),
}

/// A blend reduced to its class: the sections of its two supports, their sides, the radius
/// and the centre (in the class's 2-D coordinates; the origin for [`Class::Fixed`]).
#[derive(Debug, Clone, Copy)]
pub(super) struct Analysis {
    pub(super) class: Class,
    pub(super) traces: [Trace; 2],
    pub(super) sides: [Side; 2],
    pub(super) radius: f64,
    pub(super) centre: Point2,
    pub(super) tol: f64,
    /// A chord of signed offsets (row `PF1864`): one at or below zero, so the centre lies
    /// on the chord or past it and the chord is oriented by the wedge's corner instead.
    pub(super) signed: bool,
}

impl Analysis {
    /// The feet, in the class's coordinates.
    fn feet(&self) -> Option<[Point2; 2]> {
        let [a, b] = self.traces;
        Some([a.foot(self.centre)?, b.foot(self.centre)?])
    }

    /// The apex where both sections are lines (a wedge, where the round's sizes scale with
    /// its distance from the apex), else `None`.
    pub(super) fn wedge(&self) -> Option<Point2> {
        let [a @ Trace::Line { .. }, b @ Trace::Line { .. }] = self.traces else {
            return None;
        };
        meet(a, b, self.tol).first().copied()
    }

    /// The corner the edge makes in the class's coordinates: the wedge's apex where both
    /// sections are lines, else the sections' meeting nearest `near` (the chord's middle,
    /// beside the edge whose feet it joins; a sphere's meridian meets a bore's line twice, at
    /// the bore's two rims).
    fn corner(&self, near: Point2) -> Option<Point2> {
        if let Some(apex) = self.wedge() {
            return Some(apex);
        }
        let [a, b] = self.traces;
        meet(a, b, self.tol)
            .into_iter()
            .min_by(|p, q| p.distance(near).total_cmp(&q.distance(near)))
    }

    /// The chord's line: a point on it and its normal, oriented as the round's (module docs),
    /// `None` where the feet coincide or the centre lies on the chord.
    pub(super) fn chord(&self) -> Option<(Point2, Vec2)> {
        let [f0, f1] = self.feet()?;
        let along = (f1 - f0).normalized()?;
        let mut n = perp(*along);
        // the corner (a wedge's apex, or the edge where a circle meets the other section) lies
        // on the chord's other side from a centre that stands off both supports; past a
        // support the centre is no witness, the corner is (the pin's #33253 bored ball)
        let off = if self.signed {
            -n.dot(f0 - self.corner(f0.midpoint(f1))?)
        } else {
            n.dot(f0 - self.centre)
        };
        if off.abs() <= self.tol {
            return None;
        }
        // Away from the centre for a ball behind support 0, towards it otherwise.
        if (off > 0.0) != (self.sides[0] == Side::Back) {
            n = -n;
        }
        Some((f0.midpoint(f1), n))
    }
}

/// The geometry of an analytic support that a class reads.
#[derive(Debug, Clone, Copy)]
enum Kind {
    Plane {
        n: Vec3,
    },
    /// Of revolution about the line through `o` along the unit `a`.
    Axial {
        o: Point3,
        a: Vec3,
        shape: Axial,
    },
    Sphere {
        c: Point3,
        radius: f64,
        away: f64,
    },
}

#[derive(Debug, Clone, Copy)]
enum Axial {
    Cylinder {
        radius: f64,
        away: f64,
    },
    Cone,
    /// `major` is below zero on the lemon of a spindle torus ([`spindle_kind`]).
    Torus {
        major: f64,
        minor: f64,
        away: f64,
    },
}

impl Kind {
    /// The same surface with its normal the other way (a plane's `n` is its frame's axis,
    /// read without its sense, so it stays).
    fn turned(self) -> Self {
        match self {
            Self::Plane { n } => Self::Plane { n },
            Self::Axial { o, a, shape } => Self::Axial {
                o,
                a,
                shape: match shape {
                    Axial::Cylinder { radius, away } => Axial::Cylinder {
                        radius,
                        away: -away,
                    },
                    Axial::Cone => Axial::Cone,
                    Axial::Torus { major, minor, away } => Axial::Torus {
                        major,
                        minor,
                        away: -away,
                    },
                },
            },
            Self::Sphere { c, radius, away } => Self::Sphere {
                c,
                radius,
                away: -away,
            },
        }
    }
}

/// A support read at its rail's point: the kind, the point, the normal there and the side.
#[derive(Debug, Clone, Copy)]
struct Read {
    kind: Kind,
    p: Point3,
    n: Vec3,
    side: f64,
    size: f64,
}

fn kind(s: &Surface) -> Option<(Kind, f64)> {
    Some(match s {
        Surface::Plane(k) => (Kind::Plane { n: *k.frame().z() }, 0.0),
        Surface::Cylinder(k) => {
            let r = k.radius().mm();
            (
                Kind::Axial {
                    o: k.frame().origin(),
                    a: *k.frame().z(),
                    shape: Axial::Cylinder {
                        radius: r,
                        away: k.sense().sign(),
                    },
                },
                r,
            )
        }
        Surface::Cone(k) => (
            Kind::Axial {
                o: k.frame().origin(),
                a: *k.frame().z(),
                shape: Axial::Cone,
            },
            k.radius().mm(),
        ),
        Surface::Sphere(k) => {
            let r = k.radius().mm();
            (
                Kind::Sphere {
                    c: k.frame().origin(),
                    radius: r,
                    away: k.sense().sign(),
                },
                r,
            )
        }
        Surface::Torus(k) => {
            let (major, minor) = (k.major().mm(), k.minor().mm());
            (
                Kind::Axial {
                    o: k.frame().origin(),
                    a: *k.frame().z(),
                    shape: Axial::Torus {
                        major,
                        minor,
                        away: k.sense().sign(),
                    },
                },
                major + minor,
            )
        }
        Surface::Nurbs(_) | Surface::Procedural(_) => return None,
    })
}

/// The spine parameter the supports are read at: the spine's own middle, or its one end, where
/// both rails run there and each claim ([`Support::standing_for`]) was proved there; else a
/// station that is so ([`common_station`]).
fn seed_param(blend: &Blend) -> f64 {
    // a joined spine (row `PF2406`): the middle of its run from end to end
    let seed = match (blend.spine.single(), blend.spine.ends()) {
        (Some(own), _) => spine_seed(own),
        (None, [Some(a), Some(b)]) => (a + b) / 2.0,
        (None, _) => spine_seed(blend.spine.own()),
    };
    // a line's or a circle's own middle may be far from the run traced along it. Two supports
    // are near their class only where their own rail runs: one standing for another surface
    // ([`Support::standing_for`], row `PF6347`), and a wall read as a spindle torus
    // ([`Support::on_spindle`]), whose rail may leave the wall's arc past its run, where the
    // centre nearest is the circles' other crossing (row `PF7124`)
    let near = |s: &&Support| s.stand_in().is_some() || s.spindle().is_some();
    let own = match shared_run(blend.supports.iter().filter(near)) {
        Some((a, b)) if !(a <= seed && seed <= b) => f64::midpoint(a, b),
        _ => seed,
    };
    // past its ends any rail is its end span continued, which may lie anywhere: on a cone's other
    // sheet, or far along a cylinder. The class is read where both rails run, if anywhere
    shared_run(blend.supports.iter()).map_or(own, |run| common_station(blend, own, run))
}

/// The station of the `run` both rails share that the class is read at: `own` if it lies there,
/// else the run's middle, else its quarters and so on to its 64ths and its ends: the first of
/// these where every claim holds. Where none does, `own` if every claim
/// holds there, though a rail does not run there (row `PF9288`: a record made with it reads
/// on); else, no claim being proved at any of them, the first (a net's claims are then proved
/// again to hold it, [`Blend::stood_over`]).
fn common_station(blend: &Blend, own: f64, (a, b): (f64, f64)) -> f64 {
    let first = if a <= own && own <= b {
        own
    } else {
        f64::midpoint(a, b)
    };
    let parts = (1..=6).flat_map(|k| {
        let n = f64::from(1_u32 << k);
        (1..1_u32 << k)
            .step_by(2)
            .map(move |i| a + (b - a) * (f64::from(i) / n))
    });
    std::iter::once(first)
        .chain(parts)
        .chain([a, b, own])
        .find(|&t| claims_hold_over(blend, [t; 2]))
        .unwrap_or(first)
}

/// Whether each support's claim was proved over all of its rail over the spine range `r`.
fn claims_hold_over(blend: &Blend, r: [f64; 2]) -> bool {
    blend.supports.iter().all(|s| {
        s.stand_in().is_none_or(|claim| {
            let slack = claim_rounding(s);
            rail_box(s, r, slack).is_some_and(|e| claim.holds(s.surface(), &e, slack))
        })
    })
}

/// The run the rails of `supports` share; `None` where they share none or no rail ends.
fn shared_run<'a>(supports: impl Iterator<Item = &'a Support>) -> Option<(f64, f64)> {
    supports
        .filter_map(|s| match s.rail().domain() {
            ParamDomain::Bounded(e) => Some((e.min(), e.max())),
            _ => None,
        })
        .reduce(|(a, b), (c, d)| (a.max(c), b.min(d)))
        .filter(|(a, b)| a <= b)
}

impl Blend {
    /// This blend with each support's claim ([`Support::standing_for`]) proved over all its
    /// rail uses over `range` ([`Blend::stand_ins_hold`]): a rail runs on past the face the
    /// claim was read over where the ball rolls past the face's end, and past a NURBS surface's own
    /// end, where its end piece is continued, so a claim that does not reach there is proved
    /// again over its box joined with the rail's ([`StandIn::over_too`]).
    /// One not proved there stays as it was, and does not hold (row `PF6347`).
    /// The blend a net keeps: a spindle reading ([`Support::on_spindle`]) and the mark of a
    /// blend's own net ([`Support::of_blend_net`], asked by the trace alone) are dropped.
    ///
    /// [`StandIn::over_too`]: crate::StandIn::over_too
    pub(crate) fn stood_over(&self, range: Extent1d) -> Self {
        let mut out = self.clone();
        // a net keeps no spindle reading ([`Support::on_spindle`]) and no mark: its record holds
        // neither, and the face has to answer a later operation as it does read back
        for s in &mut out.supports {
            s.spindle = None;
            s.blend_net = false;
        }
        if self.stand_ins_hold(Some(range)).is_ok() {
            return out;
        }
        let seed = seed_param(self);
        for s in &mut out.supports {
            let Some(claim) = s.stand_in() else { continue };
            let tol = claim_rounding(s);
            let used = [[seed; 2], [range.min(), range.max()]].map(|r| rail_box(s, r, tol));
            let [Some(a), Some(b)] = used else { continue };
            if let Ok(wider) = claim.over_too(s.surface(), &[a, b], tol) {
                s.stand_in = Some(Arc::new(wider));
            }
        }
        out
    }

    /// Whether each support standing for an analytic surface ([`Support::standing_for`]) is
    /// used only where that was proved ([`StandIn::over`]): its rail's point at the station the
    /// class is read at ([`Blend::exact`]), and its rail over `range` (a face's own spine
    /// range) where one is given. A closed direction of the support is read modulo its period,
    /// with the rounding of that ([`StandIn::holds`]), and the rail as a box that holds all of it
    /// ([`rail_box`]).
    ///
    /// [`StandIn::over`]: crate::StandIn::over
    ///
    /// # Errors
    ///
    /// [`StandInError::OffScope`].
    pub fn stand_ins_hold(&self, range: Option<Extent1d>) -> Result<(), StandInError> {
        let over = range.map(|r| [r.min(), r.max()]);
        let used = [Some([seed_param(self); 2]), over];
        if used
            .into_iter()
            .flatten()
            .any(|r| !claims_hold_over(self, r))
        {
            return Err(StandInError::OffScope);
        }
        Ok(())
    }
}

/// A box that holds `s`'s rail over the spine range `[lo, hi]`, no more than `tol` larger than its
/// extent on any side. A line's coordinates are monotone, so its ends as evaluated bound every
/// point evaluated between them, and one station is its own point; any other curve's extent may
/// fall short of an extreme between the ends by what it is read to
/// ([`Curve2::extent_over`]) and by a rounding, and is grown by more than both.
fn rail_box(s: &Support, [lo, hi]: [f64; 2], tol: f64) -> Option<Extent2d> {
    let e = s.rail().extent_over(lo, hi, 0.25 * tol)?;
    if lo >= hi || matches!(s.rail(), Curve2::Line(_)) {
        return Some(e);
    }
    let (a, b, by) = (e.min(), e.max(), 0.5 * tol);
    Extent2d::from_bounds(a.x - by, a.y - by, b.x + by, b.y + by)
}

/// The accuracy the extent of `s`'s rail is read to against its claim's scope: rounding of the
/// rail's size at its ends. Of the rail alone, so a scope grown to the extent is met by the same
/// extent read again.
fn claim_rounding(s: &Support) -> f64 {
    let size = match s.rail().domain() {
        ParamDomain::Bounded(e) => [e.min(), e.max()]
            .map(|t| s.rail().point(t))
            .iter()
            .fold(1.0_f64, |m, p| m.max(p.x.abs()).max(p.y.abs())),
        _ => 1.0,
    };
    ROUNDING * size
}

fn spine_seed(spine: &Curve) -> f64 {
    match spine.domain() {
        ParamDomain::Periodic { period, base, .. } => base + period / 2.0,
        ParamDomain::Bounded(e) => e.mid(),
        ParamDomain::AtLeast { from, .. } => from,
        ParamDomain::AtMost { to, .. } => to,
        ParamDomain::Unbounded => 0.0,
    }
}

/// The support at spine parameter `t`, read on its surface; or, for one standing for an
/// analytic surface ([`Support::standing_for`]), read on that surface at the foot of its
/// surface's point, the analytic surface turned where its normal is against the surface's
/// there (the pin's `quadric_of_surface` orients its quadric by the surface's normal).
fn read(support: &Support, t: f64) -> Option<Read> {
    let s = support.surface();
    let uv = support.rail().point(t);
    let p = s.point(uv);
    let n = Vec3::from(s.normal(uv, ABOVE)?);
    let side = support.side().sign();
    let Some(a) = support.analytic() else {
        let (kind, size) = match support.spindle() {
            Some(view) => spindle_kind(view, p, n)?,
            None => kind(s)?,
        };
        return Some(Read {
            kind,
            p,
            n,
            side,
            size,
        });
    };
    let (kind, size) = kind(a)?;
    let foot = analytic_foot(a, p)?;
    let m = Vec3::from(a.normal(foot.at, ABOVE)?);
    let (kind, m) = if m.dot(n) < 0.0 {
        (kind.turned(), -m)
    } else {
        (kind, m)
    };
    Some(Read {
        kind,
        p: foot.point,
        n: m,
        side,
        size,
    })
}

/// Whether a support of `blend` is read as a spindle torus ([`Support::on_spindle`]).
fn on_spindle(blend: &Blend) -> bool {
    blend.supports.iter().any(|s| s.spindle().is_some())
}

/// The spindle torus `view` at its surface's point `p` with the normal `n` there, as the circle
/// class reads a torus: its section in the half-plane of `p` is the tube's circle about
/// `(R, 0)` on a band of the apple and about `(-R, 0)` on one of the lemon, whose tube is
/// centred across the axis. `None` where `p` is not on that circle to rounding: on the wall's
/// continuation past the axis, which is the other part.
fn spindle_kind(view: &SpindleView, p: Point3, n: Vec3) -> Option<(Kind, f64)> {
    let (o, a) = (view.frame().origin(), *view.frame().z());
    let (r, minor) = (view.major().mm(), view.minor().mm());
    let major = match view.generator_part()? {
        TorusPart::Apple => r,
        TorusPart::Lemon => -r,
    };
    let w = p - o;
    let out = *(w - a * w.dot(a)).normalized()?;
    let from = w - out * major;
    let size = r + minor;
    if (from.length() - minor).abs() > ROUNDING * size.max(p.max_dimension()) {
        return None;
    }
    let shape = Axial::Torus {
        major,
        minor,
        away: from.dot(n).signum(),
    };
    Some((Kind::Axial { o, a, shape }, size))
}

/// Whether two supports' sections square to their common edge are exactly lines or circles,
/// the same all along the edge: the supports, each `surfaces` read near `points` (a NURBS
/// support's analytic stand-in in its place, as [`Blend::exact`] reads it), are of the line
/// or the circle class (module docs), a band of a spindle torus swept from a circle among them
/// (row `PF11237`). The pin's `exact_section`
/// (`fillet_executive/session/two_offsets.rs`, #25592), which decides from the same kinds
/// whether a chamfer's sizes may be measured on the faces' own curves
/// (scx-blend's `chamfer_section`, row `PF2094`). Compared to rounding, as the classes are.
#[must_use]
pub fn sections_exact(surfaces: [&Surface; 2], points: [Point3; 2]) -> bool {
    class_reads(surfaces, points).is_some_and(|(reads, tol)| {
        line_class(&reads, tol).is_some() || circle_class(&reads, tol).is_some()
    })
}

/// The two surfaces read near `points`, and the rounding at their scale.
fn class_reads(surfaces: [&Surface; 2], points: [Point3; 2]) -> Option<([Read; 2], f64)> {
    let read = |s: &Surface, p: Point3| -> Option<Read> {
        let Some((kind, size)) = kind(s) else {
            return swept_spindle(s, p);
        };
        let foot = analytic_foot(s, p)?;
        Some(Read {
            kind,
            p: foot.point,
            n: Vec3::from(s.normal(foot.at, ABOVE)?),
            side: 1.0,
            size,
        })
    };
    let [s0, s1] = surfaces;
    let [p0, p1] = points;
    let (r0, r1) = (read(s0, p0)?, read(s1, p1)?);
    let scale = [r0.p, r1.p]
        .iter()
        .map(|p| p.max_dimension())
        .fold(r0.size + r1.size, f64::max);
    Some(([r0, r1], ROUNDING * scale))
}

/// A band of a spindle torus read at its point nearest `p`: a round about a hole narrower than twice
/// its ball is one, and its section through the axis is the ball's circle (row `PF11237`). `None` for
/// any other surface, one that crosses the axis, and a `p` on the axis or at the tube's centre. A
/// circle read off a NURBS arc is not taken: that promotes geometry, which only an operation asks for
/// ([`Support::on_spindle`]). The normal is the torus formula's, which may be the band's turned round:
/// nothing the classes compare here depends on its sign.
fn swept_spindle(s: &Surface, p: Point3) -> Option<Read> {
    if let Surface::Procedural(s) = s
        && let Definition::Revolution(r) = s.definition()
        && !matches!(r.generator(), Generator::Conic { .. })
    {
        return None;
    }
    let view = SpindleView::of(s)?;
    let part = view.generator_part()?;
    let out = view.formula_normal(part, p)?;
    let n = *out.normalized()?;
    // from the tube's centre on the apple, towards it on the lemon
    let past = match part {
        TorusPart::Apple => view.minor().mm() - out.length(),
        TorusPart::Lemon => out.length() - view.minor().mm(),
    };
    let p = p + n * past;
    let (kind, size) = spindle_kind(&view, p, n)?;
    Some(Read {
        kind,
        p,
        n,
        side: 1.0,
        size,
    })
}

/// The motion a pair of supports' sections are the same under ([`sections_exact`]): both surfaces are
/// taken onto themselves by it, so every plane it carries cuts them in the same lines and circles.
/// A third surface belongs to that section only where the *same* motion takes it onto itself too:
/// exact with either of the two alone, it may be so under another ([`Self::holds`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum SectionMotion {
    /// Sliding along the unit direction.
    Along(Vec3),
    /// Turning about the line through a point along the unit direction.
    About(Point3, Vec3),
}

impl SectionMotion {
    /// The motion of the sections of `surfaces` read near `points`; `None` where they are not known
    /// to be exact ([`sections_exact`] is `false`).
    #[must_use]
    pub fn of(surfaces: [&Surface; 2], points: [Point3; 2]) -> Option<Self> {
        let (reads, tol) = class_reads(surfaces, points)?;
        line_class(&reads, tol)
            .map(|(m, _)| Self::Along(m.e))
            .or_else(|| {
                let (m, _) = circle_class(&reads, tol)?;
                let about = Self::About(m.o, m.a);
                let held = surfaces.iter().zip(points).all(|(s, p)| about.holds(s, p));
                held.then_some(about)
            })
    }

    /// Whether the motion takes `surface` onto itself by `near`, a point by it, to rounding at the
    /// scale of what turns there: the surface's size and how far `near` is from the axis, wherever in
    /// space both are. `false` where that is not told.
    #[must_use]
    pub fn holds(&self, surface: &Surface, near: Point3) -> bool {
        let turned = || swept_spindle(surface, near).map(|r| (r.kind, r.size));
        let Some((kind, size)) = kind(surface).or_else(turned) else {
            return false;
        };
        match (*self, kind) {
            (Self::Along(e), Kind::Plane { n }) => n.dot(e).abs() <= ROUNDING,
            (
                Self::Along(e),
                Kind::Axial {
                    a,
                    shape: Axial::Cylinder { .. },
                    ..
                },
            ) => parallel(a, e),
            (Self::Along(_), _) => false,
            (Self::About(_, a), Kind::Plane { n }) => parallel(n, a),
            (Self::About(o, a), Kind::Sphere { c, .. }) => {
                turn_holds(o, a, c - o, (c - o).length(), size, near)
            }
            // its axis where it passes `near`, not at its own origin, which may be far along it
            (Self::About(o, a), Kind::Axial { o: o1, a: a1, .. }) => {
                let along = a1 * (near - o1).dot(a1);
                let run = (o1 - o).length().max((near - o1).length());
                parallel(a1, a) && turn_holds(o, a, (o1 - o) + along, run, size, near)
            }
        }
    }

    /// The direction it moves `p`; `None` on its axis.
    #[must_use]
    pub fn direction(&self, p: Point3) -> Option<Vec3> {
        match *self {
            Self::Along(e) => Some(e),
            Self::About(o, a) => a.cross(p - o).normalized().map(|u| *u),
        }
    }
}

/// The one nearest point of `p` on an analytic surface, in closed form; `None` for a NURBS or
/// procedural surface, or where the nearest point is not one (on an axis, at a centre).
fn analytic_foot(s: &Surface, p: Point3) -> Option<Foot<Point2>> {
    let closest = match s {
        Surface::Plane(k) => k.closest(p),
        Surface::Cylinder(k) => k.closest(p),
        Surface::Cone(k) => k.closest(p),
        Surface::Sphere(k) => k.closest(p),
        Surface::Torus(k) => k.closest(p),
        Surface::Nurbs(_) | Surface::Procedural(_) => return None,
    };
    match closest {
        Closest::One(f) => Some(f),
        _ => None,
    }
}

/// Whether the turn about the line through `o` along the unit `a` takes a surface of `size` onto itself by
/// `near`, its centre there `d` from `o`: half a turn, the most, moves that by twice its distance
/// from the line, and this with what is not known of it is within rounding of the surface's size and of how
/// far `near` is from the axis. Only differences of points come in, each good to the last bit of itself,
/// so where the points lie does not matter. `run` is the longest of the differences `d` was made of; what its
/// arithmetic rounds is under sixteen last bits of that.
fn turn_holds(o: Point3, a: Vec3, d: Vec3, run: f64, size: f64, near: Point3) -> bool {
    let off = |d: Vec3| (d - a * d.dot(a)).length();
    let unknown = 16.0 * f64::EPSILON * run;
    2.0 * off(d) + unknown <= ROUNDING * (size + off(near - o))
}

fn parallel(a: Vec3, b: Vec3) -> bool {
    a.cross(b).length() <= ROUNDING
}

/// The distance of `p` from the line through `o` along the unit `a`.
fn off_line(p: Point3, o: Point3, a: Vec3) -> f64 {
    let d = p - o;
    (d - a * d.dot(a)).length()
}

/// The blend's supports as read, and the rounding at their scale.
fn reads(blend: &Blend) -> Option<([Read; 2], f64)> {
    let t = seed_param(blend);
    let [s0, s1] = &blend.supports;
    let reads = [read(s0, t)?, read(s1, t)?];
    let [r0, r1] = reads;
    let scale = [r0.p, r1.p]
        .iter()
        .map(|p| p.max_dimension())
        .fold(blend.size.length().mm() + r0.size + r1.size, f64::max);
    Some((reads, ROUNDING * scale))
}

/// How a chamfer's setbacks held at every station are read ([`Blend::kept`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Held {
    /// As no class: the blend is its net.
    Net,
    /// On two lines, as the chamfer of the lines' own wedge: the net's kept definition.
    Kept,
}

/// The blend's class, the supports' sections and the centre (module docs), or `None`.
pub(super) fn analyse(blend: &Blend) -> Option<Analysis> {
    analyse_as(blend, Held::Net)
}

/// [`analyse`], held setbacks read as `held` says.
fn analyse_as(blend: &Blend, held: Held) -> Option<Analysis> {
    let (reads, tol) = reads(blend)?;
    let [r0, r1] = reads;
    let [s0, s1] = &blend.supports;
    let sides = [s0.side(), s1.side()];

    if let Some((class, traces)) = line_class(&reads, tol)
        .map(|(m, tr)| (Class::Line(m), tr))
        .or_else(|| circle_class(&reads, tol).map(|(m, tr)| (Class::Circle(m), tr)))
    {
        let radii = radii(&blend.size, traces, sides, held)?;
        let [radius, _] = radii;
        let seed = seed_centre(&reads, radii);
        let seed = match class {
            Class::Line(m) => m.to2(seed),
            Class::Circle(m) => m.to2(seed),
            Class::Fixed(_) => return None,
        };
        let [a, b] = traces;
        let centre = meet(
            a.offset(r0.side * radii[0], tol)?,
            b.offset(r1.side * radii[1], tol)?,
            tol,
        )
        .into_iter()
        .min_by(|p, q| p.distance(seed).total_cmp(&q.distance(seed)))?;
        if matches!(class, Class::Circle(_)) && centre.x < -tol {
            return None;
        }
        return Some(Analysis {
            class,
            traces,
            sides,
            radius,
            centre,
            tol,
            signed: radii.iter().any(|r| *r <= 0.0),
        });
    }
    // the ball that does not move is not read on a spindle torus: its core circle is no torus's
    // where the wall is a band of the lemon
    if on_spindle(blend) {
        return None;
    }
    let Size::Constant(r) = blend.size else {
        return None;
    };
    let radius = r.mm();
    let c = fixed_centre(&reads, radius, tol, sides)?;
    // The traces are not read for a fixed ball; its round is the sphere alone.
    let none = Trace::Line {
        p: Point2::ORIGIN,
        n: Vec2::new(0.0, 1.0),
    };
    Some(Analysis {
        class: Class::Fixed(c),
        traces: [none, none],
        sides,
        radius,
        centre: Point2::ORIGIN,
        tol,
        signed: false,
    })
}

/// How far the centre stands off each support: the constant radius twice, a chord width's
/// where both sections are lines (`w / |m_0 - m_1|`, the same at every station), the two
/// offsets, chords' on two lines, or held setbacks' there read as their kept definition
/// (`held`); `None` for a law and for held setbacks read as the net.
fn radii(size: &Size, traces: [Trace; 2], sides: [Side; 2], held: Held) -> Option<[f64; 2]> {
    match *size {
        Size::Constant(r) => Some([r.mm(); 2]),
        Size::Offsets([a, b]) => Some([a.mm(), b.mm()]),
        // a rolling ball's constant law is its one radius (a constant piece of a cornered
        // law, row PT200); another law's round is no analytic surface: the net's
        Size::Law(ref l)
            if l.measure() == Measure::Radius
                && l.round() == LawRound::RollingBall
                && !l.varies() =>
        {
            l.values().first().map(|&r| [r; 2])
        }
        // Held setbacks (research 80 BL17c) take their offsets from the angle between the
        // normals at the feet; a chamfer held by its feet's distances from the spine (row
        // PF4992) is, on two lines, the chamfer whose sections meet at the spine. Where both
        // sections are lines those normals are the lines' own at every station, so the offsets
        // are fixed and the class's surface is the chamfer (row PF4993: a hole's rim on a
        // plane is the exact cone). As the pin's `fillet_exact::keep_circle_chord` does, that
        // chamfer is only the net's kept definition (row PF5146, [`Blend::kept`]): held
        // setbacks are built on their net, no class here. Chords stay built as the class.
        Size::Setbacks(d) if held == Held::Kept => held_on_lines(d, traces, sides),
        Size::Chords(d) => held_on_lines(d, traces, sides),
        // held where its sections vary: a link of one section all along takes constant offsets
        Size::Law(_) | Size::Setbacks(_) | Size::Angled { .. } => None,
        Size::ChordWidth(w) => {
            let [Trace::Line { n, .. }, Trace::Line { n: m, .. }] = traces else {
                return None;
            };
            let [s0, s1] = sides;
            let gap = (n * s0.sign() - m * s1.sign()).length();
            (gap > ROUNDING).then(|| [w.mm() / gap; 2])
        }
    }
}

/// The radii of a chamfer whose setbacks `d` are held on two supports whose sections are
/// lines ([`radii`]): the offsets at the lines' own wedge; `None` off two lines.
fn held_on_lines(d: [Length; 2], traces: [Trace; 2], sides: [Side; 2]) -> Option<[f64; 2]> {
    let [d0, d1] = d;
    let [Trace::Line { n, .. }, Trace::Line { n: m, .. }] = traces else {
        return None;
    };
    let [s0, s1] = sides;
    // each normal towards the ball, as the station's `q = m_1 . m_2`
    let q = (n * s0.sign()).dot(m * s1.sign());
    let s = (1.0 - q * q).sqrt();
    let (d0, d1) = (d0.mm(), d1.mm());
    let r = [(d1 + d0 * q) / s, (d0 + d1 * q) / s];
    (s > ROUNDING && r.iter().all(|x| x.is_finite() && *x > 0.0)).then_some(r)
}

/// The mean of the supports' points moved `r` towards the ball: near the centre the rails
/// seed.
fn seed_centre(reads: &[Read; 2], r: [f64; 2]) -> Point3 {
    let [a, b] = reads;
    let pa = a.p + a.n * (a.side * r[0]);
    let pb = b.p + b.n * (b.side * r[1]);
    pa + (pb - pa) * 0.5
}

fn line_class(reads: &[Read; 2], tol: f64) -> Option<(Section2, [Trace; 2])> {
    let [a, b] = reads;
    let e = match (a.kind, b.kind) {
        (Kind::Plane { n }, Kind::Plane { n: m }) => {
            let e = n.cross(m);
            if e.length() <= ROUNDING {
                return None;
            }
            e
        }
        (Kind::Plane { n }, Kind::Axial { a: ax, shape, .. })
        | (Kind::Axial { a: ax, shape, .. }, Kind::Plane { n }) => {
            if !matches!(shape, Axial::Cylinder { .. }) || n.dot(ax).abs() > ROUNDING {
                return None;
            }
            ax
        }
        (
            Kind::Axial {
                o,
                a: ax,
                shape: Axial::Cylinder { .. },
            },
            Kind::Axial {
                o: o1,
                a: ax1,
                shape: Axial::Cylinder { .. },
            },
        ) => {
            if !parallel(ax, ax1) || off_line(o1, o, ax) <= tol {
                return None;
            }
            ax
        }
        _ => return None,
    };
    let m = Section2::new(a.p, e)?;
    let trace = |r: &Read| -> Option<Trace> {
        Some(match r.kind {
            Kind::Plane { .. } => Trace::Line {
                p: m.to2(r.p),
                n: *m.dir2(r.n).normalized()?,
            },
            Kind::Axial {
                o,
                shape: Axial::Cylinder { radius, away },
                ..
            } => Trace::Circle {
                c: m.to2(o),
                radius,
                away,
            },
            _ => return None,
        })
    };
    Some((m, [trace(a)?, trace(b)?]))
}

fn circle_class(reads: &[Read; 2], tol: f64) -> Option<(Meridian, [Trace; 2])> {
    let [a, b] = reads;
    let axis = |r: &Read| match r.kind {
        Kind::Axial { o, a, .. } => Some((o, a)),
        _ => None,
    };
    let (o, ax) = match (axis(a), axis(b), a.kind, b.kind) {
        (Some(l), _, _, _) | (None, Some(l), _, _) => l,
        (None, None, Kind::Plane { n }, Kind::Sphere { c, .. })
        | (None, None, Kind::Sphere { c, .. }, Kind::Plane { n }) => (c, n),
        (None, None, Kind::Sphere { c, .. }, Kind::Sphere { c: c1, .. }) => {
            let (d, u) = (c1 - c).length_and_unit()?;
            if d <= tol {
                return None;
            }
            (c, *u)
        }
        _ => return None,
    };
    let m = Meridian { o, a: ax };
    let on_axis = |r: &Read| match r.kind {
        Kind::Plane { n } => parallel(n, ax),
        Kind::Sphere { c, .. } => off_line(c, o, ax) <= tol,
        Kind::Axial { o: o1, a: a1, .. } => parallel(a1, ax) && off_line(o1, o, ax) <= tol,
    };
    if !(on_axis(a) && on_axis(b)) {
        return None;
    }
    let trace = |r: &Read| -> Option<Trace> {
        Some(match r.kind {
            Kind::Sphere { c, radius, away } => Trace::Circle {
                c: m.to2(c),
                radius,
                away,
            },
            Kind::Axial {
                o: o1,
                shape: Axial::Torus { major, minor, away },
                ..
            } => Trace::Circle {
                c: Point2::new(major, (o1 - o).dot(ax)),
                radius: minor,
                away,
            },
            // A plane, cylinder or cone: its meridian is the tangent line at the point.
            _ => Trace::Line {
                p: m.to2(r.p),
                n: *m.dir2(r.p, r.n).normalized()?,
            },
        })
    };
    Some((m, [trace(a)?, trace(b)?]))
}

/// The fixed centre of a ball inside a cylinder or torus of its own radius, where the axis or
/// core circle meets the other support's offset at one point: in closed form for an axis and a
/// plane or two axes, and [`still`]'s for the pin's other pairs.
fn fixed_centre(reads: &[Read; 2], r: f64, tol: f64, sides: [Side; 2]) -> Option<Point3> {
    let collapsed = |x: &Read| match x.kind {
        Kind::Axial {
            o,
            a,
            shape: Axial::Cylinder { radius, away },
        } if (radius + away * x.side * r).abs() <= tol => Some((o, a)),
        _ => None,
    };
    let newton = || still(reads, r, tol, tol, sides).map(|s| s.centre);
    let [a, b] = reads;
    match (collapsed(a), collapsed(b)) {
        (Some((o, ax)), Some((o1, ax1))) => {
            // The axes' common point: the closest points of two lines that meet.
            let w = ax.cross(ax1);
            let ww = w.dot(w);
            if ww <= ROUNDING * ROUNDING {
                return None;
            }
            let d = o1 - o;
            let s = d.cross(ax1).dot(w) / ww;
            let q = d.cross(ax).dot(w) / ww;
            let (p, p1) = (o + ax * s, o1 + ax1 * q);
            (p.distance(p1) <= tol).then(|| p + (p1 - p) * 0.5)
        }
        (Some((o, ax)), None) | (None, Some((o, ax))) => {
            let other = if collapsed(a).is_some() { b } else { a };
            let Kind::Plane { n } = other.kind else {
                return newton();
            };
            let along = n.dot(ax);
            if along.abs() <= ROUNDING {
                return None;
            }
            // The offset plane: points x with n . (x - p) = side r.
            let s = (n.dot(other.p - o) + other.side * r) / along;
            Some(o + ax * s)
        }
        (None, None) => newton(),
    }
}

// ---------------------------------------------------------------- the rounds

/// The sense whose normal points away from the ball's centre for a ball behind support 0.
fn round_sense(side0: Side) -> Sense {
    match side0 {
        Side::Back => Sense::Forward,
        Side::Front => Sense::Reversed,
    }
}

/// A frame at `o` with z along `z`, its x axis the world axis least along `z` made square.
fn frame(o: Point3, z: Vec3) -> Option<Frame> {
    let (x, y, w) = (z.x.abs(), z.y.abs(), z.z.abs());
    let hint = if x <= y && x <= w {
        Vec3::new(1.0, 0.0, 0.0)
    } else if y <= w {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    Frame::new(o, z, hint)
}

fn sphere(c: Point3, r: f64, side0: Side) -> Option<ExactRound> {
    Sphere::new(
        frame(c, Vec3::new(0.0, 0.0, 1.0))?,
        Length::from_mm(r),
        round_sense(side0),
    )
    .ok()
    .map(ExactRound::Sphere)
}

fn line_round(m: &Section2, a: &Analysis) -> Option<ExactRound> {
    let f = frame(m.to3(a.centre), m.e)?;
    Cylinder::new(f, Length::from_mm(a.radius), round_sense(a.sides[0]))
        .ok()
        .map(ExactRound::Cylinder)
}

fn line_chord(m: &Section2, a: &Analysis) -> Option<ExactRound> {
    let (p, n) = a.chord()?;
    let f = Frame::new(m.to3(p), m.dir3(n), m.e)?;
    Some(ExactRound::Plane(Plane::new(f)))
}

fn circle_round(m: &Meridian, a: &Analysis) -> Option<ExactRound> {
    let Point2 { x: rho, y: h } = a.centre;
    let (r, tol) = (a.radius, a.tol);
    if rho.abs() <= tol {
        return sphere(m.at(h), r, a.sides[0]);
    }
    let f = frame(m.at(h), m.a)?;
    let sense = round_sense(a.sides[0]);
    let torus = if (rho - r).abs() <= tol {
        Torus::horn(f, Length::from_mm(r), sense)
    } else if rho > r {
        Torus::new(f, Length::from_mm(rho), Length::from_mm(r), sense)
    } else {
        // A spindle torus: a band of its apple, where its arc stays off the axis.
        return spindle_round(m, a).map(ExactRound::Spindle);
    };
    torus.ok().map(ExactRound::Torus)
}

/// A circular round about an axis whose ball's centre circles the axis nearer than the
/// ball's radius (row `PF1080b`, [`ExactRound::Spindle`]): its balls sweep the spindle torus
/// `O + (R + r cos v) (cos u X + sin u Y) + r sin v Z` with `R < r`, and the round is a band
/// of its apple ([`TorusPart::Apple`]), the part on the centre circle's side of the axis. The
/// pin's circle class with its major radius under its minor (`class_surface`).
///
/// Its surface ([`SpindleRound::surface`]) is the apple as a [`Revolution`](crate::Revolution)
/// of its tube's arc ([`SpindlePart`]), exact; its sense is a [`Torus`]'s: forward, the
/// normal points away from the tube's centre.
///
/// Two are equal where their frames, radii and senses are (the surface follows from them).
#[derive(Debug, Clone)]
pub struct SpindleRound {
    frame: Frame,
    major: f64,
    minor: f64,
    sense: Sense,
    surface: Arc<Procedural>,
}

impl PartialEq for SpindleRound {
    fn eq(&self, other: &Self) -> bool {
        (self.frame, self.major, self.minor, self.sense)
            == (other.frame, other.major, other.minor, other.sense)
    }
}

impl SpindleRound {
    /// The frame: its origin the centre circle's centre, its z the axis.
    #[must_use]
    pub const fn frame(&self) -> &Frame {
        &self.frame
    }

    /// The centre circle's radius `R`, under [`SpindleRound::minor`] and above zero.
    #[must_use]
    pub fn major(&self) -> Length {
        Length::from_mm(self.major)
    }

    /// The ball's radius `r`.
    #[must_use]
    pub fn minor(&self) -> Length {
        Length::from_mm(self.minor)
    }

    /// The sense, as a [`Torus`]'s.
    #[must_use]
    pub const fn sense(&self) -> Sense {
        self.sense
    }

    /// The round as a surface: the apple's revolution ([`SpindlePart`]), turned the other
    /// way about the axis where the round's sense is reversed (so its normal points into the
    /// tube).
    #[must_use]
    pub fn surface(&self) -> Surface {
        Surface::Procedural(Arc::clone(&self.surface))
    }

    /// The band of the apple of the spindle torus about `frame`'s z axis whose centre circle
    /// has radius `major` and whose ball has radius `minor`, its normal away from the tube's
    /// centre where `sense` is forward (row `PF5959`: a region's turned round read back as
    /// this round). `None` unless `0 < major < minor`, or where its apple cannot be built.
    #[must_use]
    pub fn new(frame: Frame, major: Length, minor: Length, sense: Sense) -> Option<Self> {
        let (major, minor) = (major.mm(), minor.mm());
        if !(major > 0.0 && major < minor) {
            return None;
        }
        Self::built(frame, major, minor, sense)
    }

    /// The round with its surface built, `None` where its apple cannot be.
    fn built(frame: Frame, major: f64, minor: f64, sense: Sense) -> Option<Self> {
        let part = SpindlePart::new(
            &frame,
            Length::from_mm(major),
            Length::from_mm(minor),
            TorusPart::Apple,
        )
        .ok()?;
        let s = match sense {
            Sense::Forward => part.surface().clone(),
            Sense::Reversed => part.surface().reversed(ParamAxis::U).0,
        };
        Some(Self {
            frame,
            major,
            minor,
            sense,
            surface: Arc::new(s),
        })
    }

    /// The distance from `p` to the tube circle in `p`'s meridian half-plane (the one
    /// centred `R` out towards `p`): `p`'s distance from the apple wherever its nearest
    /// point there is on the apple, as for every point of a band whose arc stays off the axis.
    #[must_use]
    pub fn distance(&self, p: Point3) -> f64 {
        let m = Meridian {
            o: self.frame.origin(),
            a: self.frame.z().as_vec(),
        };
        let q = m.to2(p);
        (fmath::hypot(q.x - self.major, q.y) - self.minor).abs()
    }
}

/// [`SpindleRound`] from the circle class's analysis: the centre's meridian distance in
/// `(tol, r - tol)` (nearer the axis, a sphere; nearer `r`, a horn torus, both
/// [`circle_round`]'s), and the round's arc between the feet (the shorter, the ball's side
/// toward the supports' corner) off the axis: every point of it at least `tol` from the axis.
fn spindle_round(m: &Meridian, a: &Analysis) -> Option<SpindleRound> {
    let Point2 { x: rho, y: h } = a.centre;
    let (r, tol) = (a.radius, a.tol);
    if !(rho > tol && rho < r - tol) {
        return None;
    }
    let [f0, f1] = a.feet()?;
    let (u0, u1) = ((f0 - a.centre) / r, (f1 - a.centre) / r);
    // The shorter arc from `u0` to `u1` passes the direction `-x` (toward the axis) where
    // `-x` lies strictly between them: the turns from `u0` to `-x` and from `-x` to `u1`
    // both have the sign of the turn from `u0` to `u1`. Off it, the arc's nearest point to
    // the axis is an end.
    let cross = |p: Vec2, q: Vec2| p.x * q.y - p.y * q.x;
    let toward = Vec2::new(-1.0, 0.0);
    let between =
        cross(u0, toward) * cross(toward, u1) > 0.0 && cross(u0, u1) * cross(u0, toward) > 0.0;
    let near = rho + r * u0.x.min(u1.x);
    // (a NaN refuses too)
    if between || near.partial_cmp(&tol) != Some(core::cmp::Ordering::Greater) {
        return None;
    }
    SpindleRound::built(frame(m.at(h), m.a)?, rho, r, round_sense(a.sides[0]))
}

fn circle_chord(m: &Meridian, a: &Analysis) -> Option<ExactRound> {
    let [f0, f1] = a.feet()?;
    let (_, n) = a.chord()?;
    let tol = a.tol;
    if (f1.y - f0.y).abs() <= tol {
        // Swept at one height: the plane square to the axis there.
        let z = if n.y > 0.0 { m.a } else { -m.a };
        return Some(ExactRound::Plane(Plane::new(frame(m.at(f0.y), z)?)));
    }
    if (f1.x - f0.x).abs() <= tol {
        let sense = if n.x > 0.0 {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        return Cylinder::new(frame(m.o, m.a)?, Length::from_mm(f0.x), sense)
            .ok()
            .map(ExactRound::Cylinder);
    }
    // The cone through the foot further from the axis, its radius growing by `k` per unit
    // of height; its forward normal is along `(1, -k)` in the meridian.
    let (p, q) = if f0.x >= f1.x { (f0, f1) } else { (f1, f0) };
    let k = (q.x - p.x) / (q.y - p.y);
    let half = fmath::atan(k);
    let (half, sense) = if n.dot(Vec2::new(1.0, -k)) > 0.0 {
        (half, Sense::Forward)
    } else {
        (-half, Sense::Reversed)
    };
    Cone::new(frame(m.at(p.y), m.a)?, Length::from_mm(p.x), half, sense)
        .ok()
        .map(ExactRound::Cone)
}

// ---------------------------------------------------------------- a rolling ball's law

/// The rolling-ball round of a varying radius law where it is an analytic surface (module
/// docs, research 80 row `BL56c`): the [`Cone`] through the balls' characteristic circles,
/// for a [`Section::Circle`] between two planes along a [`Curve::Line`] spine on their line,
/// of a [`Measure::Radius`] law of [`LawRound::RollingBall`] whose Bernstein values lie on a
/// line. `None` for any other such blend, and where the centres stand still or the radius
/// grows as fast as they move (`|r'| >= |c'|`, no envelope).
///
/// The pin's law round (`NetForm::station_rows`) moves the arc's centre from `m` to
/// `m + k m'` with `k = (rho_1 - m)·m' / m'·m'`; on a straight spine between planes `m` is
/// affine in the spine parameter, so every station's circle lies on one cone, built here
/// from two stations (the seed and one unit on; for a law zero at an end, two inside its
/// run, as the seed may be where there is no ball).
pub(super) fn law_cone(
    supports: &[Support; 2],
    spine: &Curve,
    law: &Law,
    section: Section,
) -> Option<ExactRound> {
    if section != Section::Circle
        || law.measure() != Measure::Radius
        || law.round() != LawRound::RollingBall
        || !linear(law.values())
        // a law read along a curve's arc length (row PF5833) is not affine in the spine's
        // parameter (a line takes no map, so none reaches here)
        || law.arc_length().is_some()
    {
        return None;
    }
    let Curve::Line(line) = spine else {
        return None;
    };
    let t0 = spine_seed(spine);
    let [s0, s1] = supports;
    let [a, b] = [read(s0, t0)?, read(s1, t0)?];
    let (Kind::Plane { n: n0 }, Kind::Plane { n: n1 }) = (a.kind, b.kind) else {
        return None;
    };
    let dir = line.direction();
    let (Some(e), Some(along)) = (dir.normalized(), n0.cross(n1).normalized()) else {
        return None;
    };
    if !parallel(e.as_vec(), along.as_vec()) {
        return None;
    }
    // the centre in the station plane at `t`: each plane's offset by its side times `r`
    let det = n0.dot(n1.cross(dir));
    let centre = |t: f64| -> Option<(Point3, f64)> {
        let r = law.at(t);
        let q = line.point(t);
        let d0 = n0.dot(a.p - q) + a.side * r;
        let d1 = n1.dot(b.p - q) + b.side * r;
        let y = (n1.cross(dir) * d0 + dir.cross(n0) * d1) * (1.0 / det);
        (det != 0.0 && y.is_finite() && r > 0.0).then(|| (q + y, r))
    };
    // two stations inside the law's own piece, where its radius is above zero (a law that
    // runs to zero at an end is above zero from its middle to its other end; a piece of a
    // cornered law may run to zero not far past its ends, short of the spine's seed)
    let (mid, width) = (law.origin() + 0.5 / law.scale(), 0.25 / law.scale().abs());
    let [ta, tb] = [mid - width, mid + width];
    let (c0, r0) = centre(ta)?;
    let (c1, r1) = centre(tb)?;
    let dc = c1 - c0;
    let w = dc.length();
    let sin = (r1 - r0) / w;
    if !(w > 0.0 && sin != 0.0 && sin.abs() < 1.0) {
        return None;
    }
    let cos = ((1.0 - sin) * (1.0 + sin)).sqrt();
    let o = c0 - dc * (r0 * (r1 - r0) / (w * w));
    let z = dc * (1.0 / w);
    // the seam (`u = 0`) opposite the feet, so a rail (a ruling) is never on it: each
    // foot is `-side n` from its centre
    let away = n0 * a.side + n1 * b.side;
    // `Reversed` runs `v` down the frame's z, so the frame takes `z` times the sense to keep
    // the radius growing along `dc`
    let sense = round_sense(s0.side());
    Cone::new(
        Frame::new(o, z * sense.sign(), away)?,
        Length::from_mm(r0 * cos),
        fmath::asin(sin),
        sense,
    )
    .ok()
    .map(ExactRound::Cone)
}

/// Whether Bernstein values lie on a line: the polynomial is of degree one at most. A
/// varying rolling-ball law off a line has no closed form: a net of its touch circles
/// (row `PF1092`).
#[must_use]
pub fn linear(values: &[f64]) -> bool {
    let (Some(&first), Some(&last)) = (values.first(), values.last()) else {
        return false;
    };
    let n = values.len().saturating_sub(1).max(1) as f64;
    let scale = values.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    values.iter().enumerate().all(|(i, &v)| {
        let on = first + (last - first) * (i as f64 / n);
        (v - on).abs() <= ROUNDING * scale
    })
}

// ---------------------------------------------------------------- the revolution net

/// Whether the sections of both supports in every station's plane are straight lines, to rounding: two
/// planes, or planes, cylinders and cones about the axis of a circle spine, which every station's
/// plane holds. `false` where it is not told.
///
/// What the feet's jets of second order and more then have along a support is the rounding of the
/// frames, far under the least a smooth section keeps of it (`section::RESTS`).
pub(super) fn straight_across(blend: &Blend) -> bool {
    let surfaces = blend.supports.each_ref().map(Support::surface);
    if surfaces.iter().all(|s| matches!(s, Surface::Plane(_))) {
        return true;
    }
    let Some(Curve::Circle(spine)) = blend.spine.single() else {
        return false;
    };
    let (o, a) = (spine.frame().origin(), *spine.frame().z());
    let about = |f: &Frame, size: f64| {
        let scale = o.max_dimension() + f.origin().max_dimension() + size;
        parallel(*f.z(), a) && off_line(f.origin(), o, a) <= ROUNDING * scale
    };
    surfaces.iter().all(|s| match s {
        Surface::Plane(p) => parallel(*p.frame().z(), a),
        Surface::Cylinder(k) => about(k.frame(), k.radius().mm()),
        Surface::Cone(k) => about(k.frame(), k.radius().mm()),
        _ => false,
    })
}

/// A circular round of constant radius in the circle class, on a circle spine about the
/// class's axis (ruled 12-06, "exact rational rounds, amended"; the pin's exact round of class
/// `Circle` whose net is a revolution, `surface::procedural_blend::exact`): every station's
/// section is the one at the spine's angle `0` turned about the axis by the station's angle,
/// so the round is that section revolved, whatever kind the revolution is (a ring, horn or
/// spindle torus, a sphere). A spine coaxial with the supports has the meridian plane at its
/// angle `t` as its normal plane there, so the station at `t` is the ball in that plane,
/// whatever the spine's own radius and height.
///
/// The meridian coordinates `(rho, h)` are about the axis point `o` along `a`; the point of
/// the meridian `(rho, h)` at the spine's angle `t` is
/// `o + h a + rho (cos t x + sin t y)`, `x` and `y` the spine's radial directions at the
/// angles `0` and `pi/2` (its frame's `x`, and its `y` times its sense). `rho` may be below
/// zero there: a spindle's section crosses the axis.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Revolved {
    pub(super) o: Point3,
    pub(super) a: Vec3,
    pub(super) x: Vec3,
    pub(super) y: Vec3,
    /// The ball's centre in the meridian.
    pub(super) centre: Point2,
    pub(super) radius: f64,
    /// The feet, support 0's first, in the meridian.
    pub(super) feet: [Point2; 2],
    /// The rounding at the problem's scale ([`analyse`]).
    pub(super) tol: f64,
    /// A conic section's middle weight and whether its offsets differ; `None` for the
    /// ball's arc.
    pub(super) conic: Option<Conic>,
}

/// A conic section of a [`Revolved`] blend: its middle weight `k = rho / (1 - rho)`, the
/// section generator's, and whether its apex is where the feet's tangents meet for two
/// unequal offsets (`apart`, the net's `Layout::Conic`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Conic {
    pub(super) k: f64,
    pub(super) apart: bool,
}

/// The blend as a revolved section ([`Revolved`]), decided from its definition: a circular
/// section of constant radius, or a conic section (row `SD32`, the pin's exact conic class
/// on a circle spine) of constant radius or two constant offsets, a [`Curve::Circle`] spine
/// whose plane is square to the circle class's axis and whose centre is on it (to
/// rounding), and the class's centre off the axis. `None` for every other blend, whose net
/// is the Hermite net.
pub(super) fn revolved(blend: &Blend) -> Option<Revolved> {
    // a record holds no spindle reading ([`Support::on_spindle`]), so a net made from one would
    // not be the net its record is read back as
    if on_spindle(blend) || !blend.two_sided() {
        return None;
    }
    let conic = match (blend.section, &blend.size) {
        (Section::Circle, Size::Constant(_)) => None,
        (Section::Conic(rho), Size::Constant(_)) => Some(Conic {
            k: rho.get() / (1.0 - rho.get()),
            apart: false,
        }),
        (Section::Conic(rho), &Size::Offsets([a, b])) => Some(Conic {
            k: rho.get() / (1.0 - rho.get()),
            apart: a != b,
        }),
        _ => return None,
    };
    let Some(Curve::Circle(spine)) = blend.spine.single() else {
        return None;
    };
    let a = analyse(blend)?;
    let Class::Circle(m) = a.class else {
        return None;
    };
    let f = spine.frame();
    if !parallel(*f.z(), m.a) || off_line(f.origin(), m.o, m.a) > a.tol || a.centre.x <= a.tol {
        return None;
    }
    Some(Revolved {
        o: m.o,
        a: m.a,
        x: *f.x(),
        y: *f.y() * spine.sense().sign(),
        centre: a.centre,
        radius: a.radius,
        feet: a.feet()?,
        tol: a.tol,
        conic,
    })
}

impl Revolved {
    /// The point of the meridian `(rho, h)` turned to the unit circle's point `(c, s)` (not
    /// necessarily on the circle: a control point of an arc of it).
    pub(super) fn turned(&self, q: Point2, c: f64, s: f64) -> Point3 {
        self.o + self.a * q.y + (self.x * c + self.y * s) * q.x
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use scx_num::frame::{Frame, Sense};

    /// A turn is held by how far it takes a surface off itself, wherever in space: a ball of 5 with its
    /// centre 1/1024 off the axis is taken 1/512 off itself, at the origin and `2^40` out.
    #[test]
    fn a_turn_off_a_ball_s_centre_is_not_its_own_however_far_out() {
        for h in [0.0, 1024.0, fmath::powi(2.0, 30), fmath::powi(2.0, 40)] {
            let turn = SectionMotion::About(Point3::new(h, 0.0, 0.0), Vec3::Z);
            let ball = |x: f64| {
                let frame = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
                Surface::Sphere(Sphere::new(frame, Length::from_mm(5.0), Sense::Forward).unwrap())
            };
            let off = 1.0 / 1024.0;
            assert!(
                !turn.holds(&ball(h + off), Point3::new(h + 5.0, 0.0, 0.0)),
                "{h}"
            );
            assert!(turn.holds(&ball(h), Point3::new(h + 5.0, 0.0, 0.0)), "{h}");
        }
    }
}
