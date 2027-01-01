// Written for solidcorex. Apache-2.0.
//! The exact pcurve of a curve lying on a surface (research 63 D10, §4.11): the 2-D curve in
//! the surface's uv (D13) whose image is the curve, at the curve's own parameter.
//!
//! [`pcurve_of`] gives a closed form where one exists and refuses with a typed
//! [`PcurveError`] otherwise; it never fits or approximates (that is the writer's, BR9).
//! Every answer is checked by lifting: at sample parameters across the interval, the
//! surface's point at the pcurve's point lies within the tolerance of the curve's point. A
//! NURBS curve on a NURBS surface that is no iso line of it is held instead by a bound over the
//! whole interval (`on_net`, row PF6562).
//!
//! | curve on surface | pcurve |
//! |---|---|
//! | line, circle, ellipse, parabola, hyperbola, NURBS curve on a plane | [`Line2`], [`Circle2`], [`Ellipse2`], [`Parabola2`], [`Hyperbola2`], the NURBS curve through the plane's affine uv |
//! | line along a cylinder's or cone's ruling | [`Line2`]: `u` fixed, `v` the height, affine in `t` |
//! | circle about the axis of a cylinder, cone, sphere or torus (a parallel) | [`AngleLine2`] in `u`, `v` fixed |
//! | ellipse on a cylinder (a plane's oblique section, centre on the axis) | [`AngleWave2`]: `u` the azimuth's arc parameter, `v` a sinusoid in `t` |
//! | sphere's great circle through the poles (a meridian), on one side of them | [`AngleLine2`] in `v`, `u` fixed |
//! | torus's tube circle (a meridian) | [`AngleLine2`] in `v`, `u` fixed |
//! | meridian over an interval that crosses a pole | [`PcurveError::CrossesPole`]: split it there |
//! | any other curve on a cylinder, cone, sphere or torus (a tilted circle on a sphere, a cone's conic section) | [`OnChart`]: the curve through the surface's chart inverse, at its own parameter (73 SM1) |
//! | such a curve through a pole or a cone's apex inside the interval | [`PcurveError::CrossesPole`]: split it there |
//! | such a curve whose certified axis or band check (interval subdivision) can neither pass nor fail, the band check only where the angle spans less than three quarters of a period about the line below | [`PcurveError::Undecided`] |
//! | such a curve meeting the axis at an end, or whose angle spans a band a period wide or more about the straight line between its ends'. A narrower band is eligible for the proof and no more: from three quarters of a period on, one the bounded band check does not clear has no closed form either | [`PcurveError::NoClosedForm`] |
//! | a curve within the tolerance of a NURBS surface's iso curve at every parameter (certified: a side row, or an iso inside the domain) on that surface | [`Line2`]: `t -> (f, t)` or `(t, f)`, at the surface's own parameter |
//! | a line within the tolerance of a NURBS surface's straight iso curve, at a parameter affine in the surface's (certified the same way, PF1794) | [`Line2`]: `t -> (f, a + s t)` or `(a + s t, f)` |
//! | a NURBS curve within the tolerance of a NURBS surface over the whole interval, by the bound of `on_net` (nets close to linear in `(u, v)`) | the NURBS curve of its control points carried into `uv` |
//! | any other curve on a NURBS surface | [`PcurveError::NoClosedForm`] |
//! | a NURBS curve within the tolerance of a procedural surface's net iso curve (a screw wall's row), as it runs or reversed, lifting onto it through the definition | [`Line2`] on the net's uv, which is the surface's: `t -> (t, f)`, or `(-t, f)` reversed |
//! | circle about a procedural revolution's axis at a generator parameter that turns to it (a rim: the range's ends, a line generator's exact root, or the nearest point of a spline generator in a half-plane of the axis) | [`AngleLine2`] in `u`, the turn parameter's arc map, `v` fixed (row PF1135) |
//! | line on a procedural revolution of a line (the generator turned: a hyperboloid's or cone's ruling) | [`Line2`]: `u` fixed, `v` affine in `t` (row PF1135) |
//! | line on a ruling of a screw wall of a line (an end ruling, or the one between the ends it can lie on) | [`Line2`]: `u` fixed at the net's parameter of the ruling's angle, `v` affine in `t` (row PF1684) |
//!
//! A circle is tried as a parallel or a meridian when its axis and centre are within
//! `1e-6` (relative) of that configuration (on a cylinder, a circle whose plane leans off
//! square by more than its points' rounding is tried as a section instead, PF2776), an
//! ellipse on a cylinder as a section when its centre is within `1e-6` of the axis; the
//! lifting check then decides, so a curve near
//! one but not in it is [`PcurveError::Inexact`] and one far from all is
//! [`PcurveError::NoClosedForm`].
//!
//! The period window (07 §3 rule 5): where a direction is periodic, the pcurve's coordinate
//! at the interval's start lies in the surface's base window `[base, base + period)`. A face
//! whose trims use another window shifts the pcurve by whole periods.
//!
//! The pin (`eval/pcurve.rs`, `On::exact`) builds the same forms as degree-1 splines
//! between the interval's end points, in a uv whose angle directions are radians; there a
//! parallel or a meridian is affine in the circle's angle. Here the kinds are kept (a line
//! stays a [`Line2`], a circle a [`Circle2`]) in the NURBS uv, whose angle directions are
//! arc parameters (63 D13), so a parallel or a meridian is an [`AngleLine2`] at the
//! circle's own parameter. The pin also lets a sphere's meridian run past a pole (latitude
//! beyond `pi/2`); here that is [`PcurveError::CrossesPole`] (63 §4.11).
//!
//! The pin refuses an ellipse on a cylinder in `eval/pcurve.rs`; its drop of the curve
//! onto the surface (WR-680, `cylinder_section.rs`) builds a rational spline in the
//! azimuth, not in the ellipse's parameter. Here the pcurve keeps the edge's parameter,
//! which needs the sinusoid in `v`: an [`AngleWave2`] (63 §4.14).

use core::fmt;
use std::sync::Arc;

use core::f64::consts::{FRAC_PI_2, FRAC_PI_3, FRAC_PI_4, PI, TAU};

use scx_curve::arcs::Arcs;
use scx_curve::{
    AngleAxis, AngleLine2, AngleWave2, BoostLine2, Boosts, Chart, Circle, Circle2, Curve, Curve2,
    Ellipse, Ellipse2, Hyperbola, Hyperbola2, Line2, OnChart, Parabola2, ParamShift,
};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::domain::ParamDomain;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Frame2, Sense};
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::math::Affine;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use crate::chart_check::{Most, Verdict, certify};
use crate::common::Axes;
use crate::fit_pcurve::PcurveStart;
use crate::invert::Closest;
use crate::part_foot::Parts;
use crate::procedural::TURN;
use crate::{Cone, Definition, Generator, Motion, Plane, Pole, Procedural, Revolution, Surface};

/// The parameters the lifting check samples, ends included.
const SAMPLES: usize = 9;

/// How near (relative: an angle in radians, an offset over the circle's radius) a circle's
/// axis and centre must be to a parallel's or a meridian's for that closed form to be
/// tried. It only picks the candidate; the lifting check at the tolerance decides.
const NEAR: f64 = 1e-6;

/// The samples [`on_chart`] unwraps the angle across, ends included.
pub(crate) const DENSE: usize = 64;

/// The band, in parts of a period, from which [`on_chart`] does not try a curve's sampled lift: half a
/// period each side of the line, where no line serves. A narrower band is eligible for proof, no
/// more: that the lift stays strictly inside half a period of the line between the samples too is for
/// [`certify`] to prove, over the whole span.
const BAND: f64 = 1.0;

/// The band, in parts of a period, from which the proof is an attempt with the fit to fall back on
/// (`PF11013`): its boxes are bounded in all ([`Most::whole`]) and a band it does not clear is no
/// closed form. Under it a band that cannot be decided is [`PcurveError::Undecided`]. A large bar's
/// section with a bar a hair off it goes round the wall but for 4e-5 of a turn beside a seam it
/// does not cross: fitted, the pair took 14 times the work.
const WIDE: f64 = 0.75;

/// How many times [`on_chart`] may halve a step that turns too fast (near the axis).
const MAX_HALVINGS: usize = 40;

/// Golden-section steps for the nearest approach to the axis: `0.618^120` of the bracket.
const GOLDEN_STEPS: usize = 120;

/// Slack, in radians, for a meridian's end at a pole: the end's latitude is a rounded
/// `atan2`, so a half meridian from pole to pole may reach a few ulps past `pi/2`.
const POLE_SLACK: f64 = 1e-14;

/// How far, in radians of the circle's angle, a meridian's end parameter may sit from the
/// pole it was read at: [`POLE_SLACK`] for the `atan2`, and the angle a rounding of the
/// circle's points subtends. An end parameter is the inverse of a point (a vertex, an end
/// of a cut) stored to `eps` of its coordinates, so it carries `eps (|o| + r) / r` radians
/// whatever was done to it (research 74 §83): a sphere a million millimetres out reads its seam's
/// ends ~1e-11 past its poles, where the same sphere at the origin reads them within ulps.
/// The factor 4 covers the point's and the centre's rounding on each axis.
fn pole_rounding(c: &Circle) -> f64 {
    let r = c.radius().mm();
    let far = c.frame().origin().to_vec().length() + r;
    POLE_SLACK + 4.0 * f64::EPSILON * far / r
}

/// A curve kind, as an error names it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum CurveKind {
    /// A line.
    Line,
    /// A circle.
    Circle,
    /// An ellipse.
    Ellipse,
    /// A parabola.
    Parabola,
    /// A hyperbola's branch.
    Hyperbola,
    /// A NURBS curve.
    Nurbs,
    /// A kind `scx-curve` gained after this crate was written (its `Curve` is
    /// non-exhaustive).
    Other,
}

impl CurveKind {
    /// The kind of `c`.
    #[must_use]
    pub const fn of(c: &Curve) -> Self {
        match c {
            Curve::Line(_) => Self::Line,
            Curve::Circle(_) => Self::Circle,
            Curve::Ellipse(_) => Self::Ellipse,
            Curve::Parabola(_) => Self::Parabola,
            Curve::Hyperbola(_) => Self::Hyperbola,
            Curve::Nurbs(_) => Self::Nurbs,
            _ => Self::Other,
        }
    }
}

/// A surface kind, as an error names it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum SurfaceKind {
    /// A plane.
    Plane,
    /// A cylinder.
    Cylinder,
    /// A cone.
    Cone,
    /// A sphere.
    Sphere,
    /// A torus.
    Torus,
    /// A NURBS surface.
    Nurbs,
    /// A procedural surface (a revolution or an extrusion).
    Procedural,
}

impl SurfaceKind {
    /// The kind of `s`.
    #[must_use]
    pub const fn of(s: &Surface) -> Self {
        match s {
            Surface::Plane(_) => Self::Plane,
            Surface::Cylinder(_) => Self::Cylinder,
            Surface::Cone(_) => Self::Cone,
            Surface::Sphere(_) => Self::Sphere,
            Surface::Torus(_) => Self::Torus,
            Surface::Nurbs(_) => Self::Nurbs,
            Surface::Procedural(_) => Self::Procedural,
        }
    }
}

/// Why a curve has no exact pcurve here.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum PcurveError {
    /// The interval is a single parameter: no pcurve has an empty domain.
    EmptyInterval {
        /// The parameter.
        at: f64,
    },
    /// The curve leaves the surface: at `at` it is `miss` from it, more than the tolerance.
    NotOnSurface {
        /// The curve's parameter.
        at: f64,
        /// The distance from the surface, in mm.
        miss: f64,
    },
    /// The curve lies on the surface, but the pair has no closed-form pcurve here (a circle
    /// on a cylinder that is not about its axis, any curve on a NURBS surface): the writer
    /// fits one (63 D10, BR9).
    NoClosedForm {
        /// The curve's kind.
        curve: CurveKind,
        /// The surface's kind.
        surface: SurfaceKind,
    },
    /// The curve lies on the surface near a configuration with a closed form, but not in
    /// it: the closed form misses the curve at `at` by `miss`, more than the tolerance
    /// (a circle tilted off a plane by less than the tolerance over its radius).
    Inexact {
        /// The curve's parameter.
        at: f64,
        /// The distance between the curve and the lifted closed form, in mm.
        miss: f64,
    },
    /// The curve passes the surface's axis at `at`, inside the interval (a sphere's pole,
    /// a cone's apex: a meridian, or any curve through the chart): there `u` jumps, so no one
    /// pcurve covers the interval. The caller splits the edge at `at`.
    CrossesPole {
        /// The curve's parameter at the pole.
        at: f64,
    },
    /// A curve through the chart ([`OnChart`]) whose sampled checks passed, but whose
    /// certified [`Check`], by interval subdivision, could neither prove nor refute near `at`: it runs within
    /// rounding of the tolerance from the axis, or of half a period from the reference
    /// line, or the walk's box budget ran out. Never a pass (73 §21).
    Undecided {
        /// The parameter where the walk stood.
        at: f64,
        /// Which check was undecided.
        check: Check,
    },
}

/// A certified check on a curve through the chart (73 §21).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Check {
    /// The curve stays farther than the tolerance from the surface's axis (its poles, its
    /// apex).
    Axis,
    /// Each periodic coordinate's continuous lift stays under half a period from the
    /// reference line `OnChart` lifts by.
    Band,
}

impl PcurveError {
    /// The error's kind: [`ErrorKind::Refused`] for the interval, the tolerance, a curve
    /// off the surface and a meridian across a pole, [`ErrorKind::Unsupported`] for a pair
    /// with no closed form.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::EmptyInterval { .. } | Self::NotOnSurface { .. } | Self::CrossesPole { .. } => {
                ErrorKind::Refused
            }
            Self::NoClosedForm { .. } | Self::Inexact { .. } | Self::Undecided { .. } => {
                ErrorKind::Unsupported
            }
        }
    }

    /// The cause's stable name (62 D6).
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::EmptyInterval { .. } => "pcurve_interval_empty",
            Self::NotOnSurface { .. } => "pcurve_not_on_surface",
            Self::NoClosedForm { .. } => "pcurve_no_closed_form",
            Self::Inexact { .. } => "pcurve_inexact",
            Self::CrossesPole { .. } => "pcurve_crosses_pole",
            Self::Undecided { .. } => "pcurve_undecided",
        }
    }
}

impl fmt::Display for CurveKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Line => "line",
            Self::Circle => "circle",
            Self::Ellipse => "ellipse",
            Self::Parabola => "parabola",
            Self::Hyperbola => "hyperbola",
            Self::Nurbs => "NURBS curve",
            Self::Other => "curve",
        })
    }
}

impl fmt::Display for SurfaceKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Plane => "plane",
            Self::Cylinder => "cylinder",
            Self::Cone => "cone",
            Self::Sphere => "sphere",
            Self::Torus => "torus",
            Self::Nurbs => "NURBS surface",
            Self::Procedural => "procedural surface",
        })
    }
}

impl fmt::Display for PcurveError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::EmptyInterval { at } => write!(f, "the interval is the single parameter {at}"),
            Self::NotOnSurface { at, miss } => {
                write!(f, "the curve leaves the surface: {miss} from it at {at}")
            }
            Self::NoClosedForm { curve, surface } => {
                write!(f, "no exact pcurve of this {curve} on a {surface}")
            }
            Self::Inexact { at, miss } => write!(
                f,
                "the closed form misses the curve by {miss} at {at}: the curve is near a \
                 configuration with an exact pcurve but not in it"
            ),
            Self::CrossesPole { at } => {
                write!(
                    f,
                    "the meridian crosses a pole at {at}: split the curve there"
                )
            }
            Self::Undecided { at, check } => write!(
                f,
                "the curve's {} check could not be decided near {at}",
                match check {
                    Check::Axis => "axis",
                    Check::Band => "lift band",
                }
            ),
        }
    }
}

impl std::error::Error for PcurveError {}

/// The exact pcurve of `curve` on `surface` over `over`: the 2-D curve `p` in the
/// surface's uv with `surface.point(p.point(t))` on `curve.point(t)` for every `t` in
/// `over` (the same parameter), within `res.approx()`, the distance a fitted entity may
/// stand from the one it stands for. A `Resolution` is above zero and finite, so the
/// tolerance needs no refusal.
///
/// # Errors
///
/// [`PcurveError::EmptyInterval`] for the interval;
/// [`PcurveError::NotOnSurface`] when a sample of the curve is more than `res.approx()` from the
/// surface, at the sample farthest from it; [`PcurveError::NoClosedForm`] for a pair with no closed form here (see the
/// module's table); [`PcurveError::CrossesPole`] for a meridian across a pole;
/// [`PcurveError::Inexact`] when the closed form fails the lifting check;
/// [`PcurveError::Undecided`] when a curve through the chart passes the sampled checks but
/// not their certified forms (the band's only where the samples span less than three quarters of a
/// period; a wider one not proved is [`PcurveError::NoClosedForm`]).
pub fn pcurve_of(
    curve: &Curve,
    surface: &Surface,
    over: Extent1d,
    res: Resolution,
) -> Result<Curve2, PcurveError> {
    pcurve_standing(curve, surface, over, res).map(|(pc, _)| pc)
}

/// A row of one screw wall written on another wall of the same helix ([`phased_row`]).
#[derive(Clone, Debug)]
pub struct PhasedRow {
    /// The pcurve on the second wall, on the row's parameter.
    pub pcurve: Curve2,
    /// How far the two definitions' helices stand apart (the rounding of their profiles):
    /// the pcurve lifts to the second's helix, which is the first's within this.
    pub apart: f64,
}

/// A sweep of a line by a screw: its screw, the line's point and direction, and its range.
fn line_sweep(p: &Procedural) -> Option<(&crate::Screw, Point3, Vec3, Extent1d)> {
    let Definition::Sweep(w) = p.definition() else {
        return None;
    };
    let Motion::Screw(m) = w.motion() else {
        return None;
    };
    let Generator::Line { origin, direction } = w.generator() else {
        return None;
    };
    Some((m, origin, direction, w.range()))
}

/// An iso line of a net at fixed `v` (a screw wall's row): its origin and its `u` speed.
fn iso_row(c: &Curve2) -> Option<(Point2, f64)> {
    match c {
        Curve2::Line(l) if l.direction().y == 0.0 && l.direction().x != 0.0 => {
            Some((l.origin(), l.direction().x))
        }
        _ => None,
    }
}

/// The exact pcurve on the screw wall `onto` of an edge that is a row of the screw wall
/// `from` (PF1684, the screw wall's own writer for a helix it shares with another sweep of
/// the same screw up to a phase): `row` is the edge's pcurve on `from` (an iso line of the
/// net, `u` affine in the edge's parameter, `v` fixed), and `at` any pcurve on `onto` of the
/// same helix (an iso line, its `v` read).
///
/// Both walls sweep a line by one screw (one axis line and pitch, no law), so the helix
/// through the first's profile point `q` is the second's through `q'` up to the phase `phi`
/// that lifts `q` to `q'` (`phi = (q' - q).k / lambda`): at the first's angle `theta` the
/// helix point is the second's at `theta - phi`. The pcurve is `u' = param_at'(turn_at(u) -
/// phi)` at the fixed `v'`, exact to the rounding: a rational line between the two nets'
/// stations ([`crate::Screw`]'s map), no sampling. Its lift is the second's definition at the
/// first's angle, which stands from the edge by the edge's own gap from its definition (the
/// net's), plus [`PhasedRow::apart`] (the caller bounds it). `None` where the walls or
/// pcurves are not of that kind, the axes are not one line to the rounding, or the angles
/// leave the second's turn by more than `reach` (mm, the edge's ends' bound) along the
/// helix's circle.
#[must_use]
pub fn phased_row(
    from: &Procedural,
    row: &Curve2,
    onto: &Procedural,
    at: &Curve2,
    over: Extent1d,
    reach: f64,
) -> Option<PhasedRow> {
    // A screw with a law is refused by `phased_helix`.
    let ((ma, ao, ad, _), (mb, bo, bd, _)) = (line_sweep(from)?, line_sweep(onto)?);
    let ((ra, sa), (rb, _)) = (iso_row(row)?, iso_row(at)?);
    let (qa, qb) = (ao + ad * ra.y, bo + bd * rb.y);
    phased_helix(ma, qa, mb, (qb, rb.y), (ra.x, sa), over, reach)
}

/// How far apart the definition's points of the screw wall `wall`'s row at `v` stand between
/// the net's `u0` and `u1` at most (PF1730): the helix's length between them, `sqrt(rho^2 +
/// lambda^2) |theta(u1) - theta(u0)|` for the profile point's distance `rho` from the axis
/// and the lift `lambda` per radian, the angles read exactly from the net's `u`
/// ([`crate::Screw::turn_at`], the end spans past the turn as the definition reads them),
/// with its rounding. `None` where the wall is no sweep of a line by a screw without a law,
/// or the length is not finite.
#[must_use]
pub fn row_path(wall: &Procedural, v: f64, u0: f64, u1: f64) -> Option<f64> {
    let (m, o, d, _) = line_sweep(wall)?;
    if !m.law().is_none_or(crate::RadialLaw::is_nought) {
        return None;
    }
    let k = m.axis().as_vec();
    let w = o + d * v - m.origin();
    let rho = (w - k * w.dot(k)).length();
    let lambda = m.pitch() / TAU;
    // the angles' rounding, as `Screw::phased_map` allows it
    let (t0, t1) = (m.turn_at(u0), m.turn_at(u1));
    let turn = (t1 - t0).abs() + 64.0 * f64::EPSILON * (t0.abs() + t1.abs());
    let length = (rho * rho + lambda * lambda).sqrt() * turn * (1.0 + gamma(8));
    length.is_finite().then_some(length)
}

/// The exact pcurve on the screw wall `onto` of an edge that is a row of the screw wall
/// `from` and lies on `onto` where no pcurve of `onto`'s names its row ([`phased_row`]
/// reads the `v` from one): BB2's fine thread, a corner path of one prism lying inside a
/// wall of the next, the Boolean's lying piece. Both walls sweep a line by one screw, and
/// the screw is an isometry, so the helix of `from`'s profile point `qa` lies on `onto` only
/// along a row: where it passes through `onto`'s generator (module docs of the helix-wall
/// intersector). The `v` is read in closed form from the generator's lay: one square to the
/// axis is met at the one relative angle that brings `qa` to its height; one along the axis
/// at `qa`'s angle onto it, a whole number of turns on, each at its own height. The pcurve is
/// then [`phased_helix`]'s through that point. `None` where the walls or `row` are not of
/// that kind, or not exactly one such `v` in `onto`'s range (stretched to the clamp) has the
/// carried point within `zone` (mm) of the generator; [`PhasedRow::apart`] states how far.
#[must_use]
pub fn row_on_wall(
    from: &Procedural,
    row: &Curve2,
    onto: &Procedural,
    over: Extent1d,
    reach: f64,
    zone: f64,
) -> Option<PhasedRow> {
    let ((ma, ao, ad, _), (mb, bo, bd, br)) = (line_sweep(from)?, line_sweep(onto)?);
    let (ra, sa) = iso_row(row)?;
    let qa = ao + ad * ra.y;
    let (o, k) = (mb.origin(), mb.axis().as_vec());
    let lambda = mb.pitch() / TAU;
    if !(lambda != 0.0 && lambda.is_finite()) {
        return None;
    }
    let (p, g) = (qa - o, bo - o);
    let (hp, hg) = (p.dot(k), g.dot(k));
    let (pf, gf) = (p - k * hp, g - k * hg);
    let rise = bd.dot(k);
    let flat = bd - k * rise;
    let turned = |w: Vec3, psi: f64| {
        let (s, c) = fmath::sin_cos(psi);
        w * c + k.cross(w) * s
    };
    // How far `qa`, screwed by the relative angle that brings it to `G(v)`'s height, stands
    // from `G(v)`: `phased_helix`'s `apart`, read here to choose the row.
    let off = |v: f64| {
        let q = g + bd * v;
        let psi = (q.dot(k) - hp) / lambda;
        (turned(pf, psi) + k * (hp + lambda * psi) - q).length()
    };
    let (lo, hi) = (br.min(), br.max());
    let mut rows: Vec<f64> = Vec::new();
    if rise.abs() > flat.length() {
        // Along the axis: `qa`'s angle onto the generator's, `psi0 + 2 pi n`, at the height
        // `hp + lambda psi = hg + rise v`.
        let psi0 = fmath::atan2(pf.cross(gf).dot(k), pf.dot(gf));
        let n_at = |v: f64| ((hg + rise * v - hp) / lambda - psi0) / TAU;
        let (a, b) = (n_at(lo), n_at(hi));
        let (first, last) = (a.min(b).floor(), a.max(b).ceil());
        // Four or more whole turns between the bounds hold two exact rows inside the range,
        // which no single row answers.
        if !(first.is_finite() && last.is_finite() && last - first <= 3.0) {
            return None;
        }
        let mut n = first;
        while n <= last {
            let v = (hp + lambda * (psi0 + TAU * n) - hg) / rise;
            rows.push(v.clamp(lo, hi));
            n += 1.0;
        }
    } else {
        // Square to it: the one relative angle that brings `qa` to the generator's height.
        let dd = flat.dot(flat);
        let psi = (hg - hp) / lambda;
        let v = (turned(pf, psi) - gf).dot(flat) / dd;
        rows.push(v.clamp(lo, hi));
    }
    rows.retain(|&v| off(v) <= zone);
    rows.dedup_by(|x, y| (*x - *y).abs() * bd.length() <= zone);
    let &[vb] = rows.as_slice() else {
        return None;
    };
    phased_helix(ma, qa, mb, (bo + bd * vb, vb), (ra.x, sa), over, reach)
}

/// The exact pcurve on a wall swept by the screw `mb` of the helix that the screw `ma` gives
/// the profile point `qa`, where that helix passes through `onto`'s profile point `qb` at the
/// generator's `vb` ([`phased_row`] for any profile, not only lines): the edge's parameter
/// `t` reads the first's net `u` as `u0 + su t` (`su` not zero). The pcurve is `u' =
/// param_at'(turn_at(u) - phi)` at `v' = vb`, `phi = (qb - qa).k / lambda`, exact to the
/// rounding, over `over` (BB2: the corner paths of one screw's walls).
/// [`PhasedRow::apart`] is how far `qa` so carried stands from `qb`. `None` where a screw has a
/// law, the axes are not one line to the rounding, the pitches differ or are zero, or the
/// angles leave the second's turn by more than `reach` (mm) along the helix's circle.
#[must_use]
pub fn phased_helix(
    ma: &crate::Screw,
    qa: Point3,
    mb: &crate::Screw,
    (qb, vb): (Point3, f64),
    (u0, su): (f64, f64),
    over: Extent1d,
    reach: f64,
) -> Option<PhasedRow> {
    let lawless = |m: &crate::Screw| m.law().is_none_or(crate::RadialLaw::is_nought);
    if !(lawless(ma) && lawless(mb)) || su == 0.0 || !su.is_finite() {
        return None;
    }
    if ma.axis() != mb.axis() || ma.pitch() != mb.pitch() {
        return None;
    }
    let (k, o) = (ma.axis().as_vec(), ma.origin());
    let lambda = ma.pitch() / TAU;
    let size = |p: Point3| (p - Point3::ORIGIN).length();
    let eps = 32.0 * f64::EPSILON * (size(o) + size(mb.origin()) + size(qa) + size(qb));
    if (mb.origin() - o).cross(k).length() > eps || lambda == 0.0 || !lambda.is_finite() {
        return None;
    }
    let phi = (qb - qa).dot(k) / lambda;
    let w = qa - o;
    let along = k * w.dot(k);
    let (s, c) = fmath::sin_cos(phi);
    let turned = along + (w - along) * c + k.cross(w - along) * s;
    let apart = (o + turned + k * (lambda * phi) - qb).length();
    if !apart.is_finite() {
        return None;
    }
    // The first's net `u` at the edge's parameter `t`: `u0 + su t`.
    let ua = |t: f64| u0 + su * t;
    let (lo, hi) = (
        ua(over.min()).min(ua(over.max())),
        ua(over.min()).max(ua(over.max())),
    );
    // The edge's ends are its vertices, placed within `reach` of the helix: their angles may
    // stand past the second's turn by up to `reach` over the helix's radius (the end spans
    // reach past the turn, exactly as the definition does). A point on the axis is its own
    // path at every angle, so no angle stands past it (the limit of `reach / radius`).
    let radius = (w - along).length();
    let past = if radius > 0.0 {
        reach / radius
    } else if radius == 0.0 {
        f64::INFINITY
    } else {
        f64::NAN
    };
    let mut map = mb.phased_map(ma, phi, lo, hi, past)?;
    if su < 0.0 {
        map.reverse();
    }
    let n = map.len();
    let mut knots = Vec::with_capacity(n + 2);
    knots.push(over.min());
    for (i, &(u, _, _)) in map.iter().enumerate() {
        knots.push(if i == 0 {
            over.min()
        } else if i + 1 == n {
            over.max()
        } else {
            (u - u0) / su
        });
    }
    knots.push(over.max());
    let knots = KnotVector::new(1, knots).ok()?;
    let points = map.iter().map(|&(_, u, _)| [u, vb]).collect();
    let weights = map.iter().map(|&(_, _, w)| w).collect();
    let pcurve = Curve2::Nurbs(Arc::new(
        NurbsCurve::new(knots, points, Some(weights)).ok()?,
    ));
    Some(PhasedRow { pcurve, apart })
}

/// A pcurve `pc` on the screw sweep `from` of a line written on the sweep `onto` of the same
/// line by the same screw (equal records, so one net `u`; BB2: the walls two prisms of a fine
/// thread stand on one split edge, a twin pair): `onto`'s `v` is affine in `from`'s along the
/// shared carrier, `v_from = shift + s v_onto`, so the pcurve is `pc` with its `v` mapped,
/// exact (a line stays a line; a NURBS curve's control points move, its weights and knots
/// stay). Both nets are rows of the screw ([`crate::Screw::path`]), linear in the profile
/// point, so `onto`'s net at the mapped point is `from`'s at `pc`'s to the rounding, and
/// [`PhasedRow::apart`] is how far `onto`'s generator's ends stand off `from`'s line (the
/// caller bounds it). `None` where the walls are not of that kind, the screws differ, or `pc`
/// is neither a line nor a NURBS curve.
#[must_use]
pub fn twin_pcurve(from: &Procedural, pc: &Curve2, onto: &Procedural) -> Option<PhasedRow> {
    let ((ma, ao, ad, _), (mb, bo, bd, br)) = (line_sweep(from)?, line_sweep(onto)?);
    if ma != mb {
        return None;
    }
    let dd = ad.dot(ad);
    if !(dd > 0.0 && dd.is_finite()) {
        return None;
    }
    let off = |p: Point3| {
        let w = p - ao;
        (w - ad * (w.dot(ad) / dd)).length()
    };
    let apart = off(bo + bd * br.min()).max(off(bo + bd * br.max()));
    let (shift, scale) = ((bo - ao).dot(ad) / dd, bd.dot(ad) / dd);
    if !(apart.is_finite() && shift.is_finite() && scale.is_finite() && scale != 0.0) {
        return None;
    }
    let v_of = |v: f64| (v - shift) / scale;
    let pcurve = match pc {
        Curve2::Line(l) => {
            let (o, d) = (l.origin(), l.direction());
            Curve2::Line(Line2::new(Point2::new(o.x, v_of(o.y)), Vec2::new(d.x, d.y / scale)).ok()?)
        }
        Curve2::Nurbs(n) => {
            let pts = n.points().iter().map(|p| [p[0], v_of(p[1])]).collect();
            let w = n.weights().map(<[f64]>::to_vec);
            Curve2::Nurbs(Arc::new(
                NurbsCurve::new(n.knot_vector().clone(), pts, w).ok()?,
            ))
        }
        _ => return None,
    };
    Some(PhasedRow { pcurve, apart })
}

/// The exact pcurve over `over` of a circle that is the iso curve of the NURBS `surface`
/// through `at`, as [`pcurve_of`]'s of one at a side of the domain: the caller has a point of
/// the circle's, and no other is sought. `None` where the circle is no such iso curve within
/// `res.approx()`, and for another curve or surface.
///
/// The iso may run over several quadratic spans (row `PF995`: a round's B-spline image over a
/// face box a fitted end curve widens by a sliver past the quarter, a sliver span at each
/// side): the span of the iso that holds `at` is read as the one arc, and the circle's
/// interval must lie on that span's arc.
#[must_use]
pub fn pcurve_through(
    curve: &Curve,
    surface: &Surface,
    at: Point2,
    over: Extent1d,
    res: Resolution,
) -> Option<Curve2> {
    let (Curve::Circle(c), Surface::Nurbs(s)) = (curve, surface) else {
        return None;
    };
    let tol = res.approx().mm();
    let ts = samples(over);
    let points = ts.map(|t| curve.point(t));
    [(ParamAxis::U, at.x, at.y), (ParamAxis::V, at.y, at.x)]
        .into_iter()
        .filter(|&(axis, _, _)| s.knot_vector(other(axis)).degree() == 2)
        .find_map(|(axis, f, along)| {
            let iso = span_at(&s.iso(axis, f).ok()?, along)?;
            let (&[p0, p1, p2], &[w0, w1, w2]) = (iso.points(), iso.weights()?) else {
                return None;
            };
            let net = (&[p0, p1, p2], &[w0, w1, w2]);
            let pc = arc_pcurve(c, net, iso.knot_vector(), (axis, f), over, tol)?.pcurve;
            lifted(&pc, curve, surface, &ts, &points, tol).ok()?;
            Some(pc)
        })
}

/// The span of `iso` that holds the parameter `at`, on the same parameter
/// ([`NurbsCurve::trimmed`] to its breakpoints, which inserts nothing where they are full
/// knots): the last span for `at` at or past the domain's end, the first before its start.
fn span_at(iso: &NurbsCurve<3>, at: f64) -> Option<NurbsCurve<3>> {
    let breaks: Vec<f64> = iso.knot_vector().breakpoints().map(|(k, _)| k).collect();
    let i = breaks
        .partition_point(|&k| k <= at)
        .clamp(1, breaks.len().checked_sub(1)?);
    let (&lo, &hi) = (breaks.get(i - 1)?, breaks.get(i)?);
    iso.trimmed(Extent1d::new(lo, hi)?).ok()
}

/// How a pcurve [`pcurve_standing`] gives stands to its curve.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Standing {
    /// On it to rounding. Which of three things says so depends on the form (row PF6835):
    ///
    /// - On a NURBS surface's iso curve, a bound over the whole interval on the distance of the
    ///   curve from the net's own iso curve ([`scx_nurbs::deviation`]); of a spline that is no iso
    ///   curve of it, on the distance from its image under the net (`on_net`).
    /// - For a line or conic on an analytic surface, or along a procedural one's ruling or rim,
    ///   the samples, where the miss is of a form they hold between them to a few times their
    ///   longest: affine in `t`, `P + A cos t + B sin t` ([`samples_bound_a_turn`]), or, through the
    ///   chart of a quadric, of the second degree in those. Where they do not (more than a turn and
    ///   a third, a torus's chart, a conic past half of a cone's radius nearer its apex at one place
    ///   than at another) it is [`Standing::Near`].
    /// - For a spline on any other surface the samples alone, which say nothing between them:
    ///   the caller searches there (`scx_brep::between_samples`).
    ///
    /// [`standing_of`] says it by the samples alone, whatever the form: of a caller's own pcurve
    /// they are evidence only where it [`lifts_in_kind`].
    Exact,
    /// Not shown to be on it: off it at a sample by more than rounding, or proved no closer
    /// than that to a net's iso curve, within `res.approx()`: the form is of a curve near this
    /// one. How far off it is everywhere is the caller's to certify
    /// ([`pcurve_edge_gap`](crate::pcurve_edge_gap)).
    Near,
}

/// [`pcurve_of`]'s pcurve, and whether its lifting check found it on the curve to rounding.
///
/// # Errors
///
/// As [`pcurve_of`].
pub fn pcurve_standing(
    curve: &Curve,
    surface: &Surface,
    over: Extent1d,
    res: Resolution,
) -> Result<(Curve2, Standing), PcurveError> {
    pcurve_standing_from(curve, surface, over, None, res)
}

/// [`pcurve_standing`] for a curve known to run on `surface` at `start`: on a net that passes
/// the curve twice, the row there and not the other one.
///
/// # Errors
///
/// As [`pcurve_standing`].
pub fn pcurve_standing_from(
    curve: &Curve,
    surface: &Surface,
    over: Extent1d,
    start: Option<PcurveStart>,
    res: Resolution,
) -> Result<(Curve2, Standing), PcurveError> {
    let made = standing_from(curve, surface, over, start, res)?;
    let net = match surface {
        Surface::Nurbs(n) => Some(&**n),
        Surface::Procedural(p) => p.exact_net(),
        _ => None,
    };
    let (Some(start), Some(n)) = (start, net) else {
        return Ok(made);
    };
    // The form's place where the curve is known is on the known place's part, and the form turns
    // back nowhere on its way to both ends: a line of the net may run over a turn of it and back, its two
    // ends facing as the known place does. The fit follows the curve otherwise.
    let form = &made.0;
    let uv = form.point(start.at.clamp(over.min(), over.max()));
    let tol = res.approx().mm();
    let (mut budget, stop) = (Budget::new(ISO_BUDGET), Stop::new());
    let no_form = PcurveError::NoClosedForm {
        curve: CurveKind::of(curve),
        surface: SurfaceKind::of(surface),
    };
    // a net whose poles are not worked out in that work is followed by the fit, on the caller's budget
    let Ok(parts) = Parts::with_poles(surface, n, &mut budget, &stop) else {
        return Err(no_form);
    };
    // On a pole the place comes back on another line: the same point, the way it faces to be alike.
    let there = matches!(
        parts.same_part((start.uv, uv), tol, &mut budget, &stop),
        Ok(Some(at)) if at == uv || parts.alike(at, uv)
    );
    let ends = (over.min(), over.max());
    if there && parts.unturned(form, ends, &mut budget, &stop) == Ok(true) {
        return Ok(made);
    }
    Err(no_form)
}

/// [`pcurve_standing_from`] before its form is held to the known place's part.
fn standing_from(
    curve: &Curve,
    surface: &Surface,
    over: Extent1d,
    start: Option<PcurveStart>,
    res: Resolution,
) -> Result<(Curve2, Standing), PcurveError> {
    let tol = res.approx().mm();
    if over.min() >= over.max() {
        return Err(PcurveError::EmptyInterval { at: over.min() });
    }
    let no_form = PcurveError::NoClosedForm {
        curve: CurveKind::of(curve),
        surface: SurfaceKind::of(surface),
    };
    let known = match surface {
        Surface::Nurbs(n) => start.and_then(|s| known_foot(n, curve.point(s.at), s.uv, tol)),
        _ => None,
    };
    let ts = samples(over);
    let points = ts.map(|t| curve.point(t));
    let held = |iso: Iso| -> Result<(Curve2, Standing), PcurveError> {
        let fit = lifted(&iso.pc, curve, surface, &ts, &points, tol)?;
        // the net's iso curve has as many freedoms as control points: it is on the curve
        // where the two are proved together, not where nine samples of it are (row PF6835).
        // The proof counts each curve's own rounding: twice what it leaves for the iso curve
        // and itself, and the lifted points' own, is no gap
        let near = iso.apart > 2.0 * iso.rounding + lift_rounding(curve, surface, &points);
        Ok((iso.pc, if near { Standing::Near } else { fit }))
    };
    if let (Curve::Nurbs(c), Surface::Nurbs(s)) = (curve, surface) {
        let periodic = |a: ParamAxis| seamed(s, a);
        // the iso line is told first, for its simpler form; any other curve's form holds by its
        // bound over the whole interval, not by the samples
        let Some(iso) = iso_line(c, s, periodic, (points[0], known), over, tol) else {
            let (pc, off) = on_net(c, s, over, tol).ok_or(no_form)?;
            let exact = off <= lift_rounding(curve, surface, &points);
            let standing = if exact {
                Standing::Exact
            } else {
                Standing::Near
            };
            return Ok((pc, standing));
        };
        return held(iso);
    }
    // A line that is a straight iso curve of a NURBS face, in the face's own parameter (the
    // side of an extrusion's net, `C(u) + v d` at a fixed `u`, a slid edge's end path): the
    // iso line its degree-1 form is, when it lifts onto the line; otherwise as before.
    if let (Curve::Line(_), Surface::Nurbs(s)) = (curve, surface)
        && let Ok(form) = curve.nurbs_over(over)
        && let Some(iso) = iso_line(
            &form,
            s,
            |a: ParamAxis| seamed(s, a),
            (points[0], known),
            over,
            tol,
        )
        && let Ok(fit) = held(iso)
    {
        return Ok(fit);
    }
    // The same row run at another pace: the line's parameter affine in the row's but not
    // equal to it (PF1794: a sheet's side line over `t in [0, 1]` on a row of `v in [0, 10]`).
    if let (Curve::Line(l), Surface::Nurbs(s)) = (curve, surface)
        && let Some(iso) = affine_iso(l, s, known, over, tol)
        && let Ok(fit) = held(iso)
    {
        return Ok(fit);
    }
    // A circle that is a NURBS face's iso curve, a single rational quadratic arc of the
    // face's own (the sweep of a conic): the exact angle line through that arc's map, in
    // the circle's own angle (row `PF500`). Where it does not hold, the fit takes it, as
    // before.
    if let (Curve::Circle(c), Surface::Nurbs(s)) = (curve, surface)
        && let Some(iso) = conic_iso(c, s, over, tol).and_then(|row| row.held(c.radius()))
        && let Ok(fit) = held(iso)
    {
        return Ok(fit);
    }
    // A circle that is a control row of a NURBS face laid out as quarter arcs from parameter
    // 0 (a quadric's own net in its uv, 63 D13: a whole torus's parallel or equator, SD13):
    // the exact angle line on those arcs. The layouts are told apart by their knots, so at
    // most one of the two forms is made for a face.
    if let (Curve::Circle(c), Surface::Nurbs(s)) = (curve, surface)
        && let Some(iso) = turn_iso(c, s, over, tol).and_then(|row| row.held(c.radius()))
        && let Ok(fit) = held(iso)
    {
        return Ok(fit);
    }
    // A NURBS curve on a procedural surface's net iso curve (a screw wall's row, which the
    // closed form of a wall and a coaxial cylinder gives; a revolution's generator, the row at
    // `u = 0` and `u = 1` of its turn): that line, when it lifts onto the curve through the
    // definition; otherwise no closed form, as before. The periods are the surface's: its net
    // is clamped over one turn and has none of its own (row PF1135).
    if let (Curve::Nurbs(c), Surface::Procedural(s)) = (curve, surface)
        && let Some(Iso { pc, .. }) = iso_line(
            c,
            s.net(),
            |a| match a {
                ParamAxis::U => s.domain().u.period().is_some(),
                ParamAxis::V => s.domain().v.period().is_some(),
            },
            (points[0], None),
            over,
            tol,
        )
        && let Ok(fit) = lifted(&pc, curve, surface, &ts, &points, tol)
    {
        return Ok((pc, fit));
    }
    // A line on a ruling of a screw wall (PF1684: the end face of one thread inside the
    // wall of another on the same helix): `u` fixed at the ruling's angle, `v` affine, when
    // it lifts onto the line; otherwise as before.
    if let Surface::Procedural(s) = surface
        && let Some(pc) = crate::intersect::ruling_pcurve(curve, &over, s)
        && let Ok(fit) = lifted(&pc, curve, surface, &ts, &points, tol)
    {
        return Ok((pc, fit));
    }
    // A rim or a turned generator line on a procedural revolution (row PF1135): the closed
    // forms of [`on_revolution`], when they lift onto the curve; otherwise no closed form, as
    // before.
    if let Surface::Procedural(s) = surface
        && let Some(pc) = on_revolution(curve, s, &points, over, tol)
        && let Ok(fit) = lifted(&pc, curve, surface, &ts, &points, tol)
    {
        return Ok((pc, fit));
    }
    // A copy of the revolution's own generator, turned to a fixed angle (its seam at the
    // period's end among them): `u` fixed, `v` the generator's parameter (row PF1135).
    if let Surface::Procedural(s) = surface
        && let Some((pc, fit)) = meridians(curve, s, over, false)
            .into_iter()
            .flatten()
            .find_map(|pc| {
                lifted(&pc, curve, surface, &ts, &points, tol)
                    .ok()
                    .map(|fit| (pc, fit))
            })
    {
        return Ok((pc, fit));
    }
    // A line along an extrusion of a conic (a ruling): `u` fixed, `v` affine.
    if let Surface::Procedural(s) = surface
        && let Some(pc) = extrusion_ruling(curve, s, over)
        && let Ok(fit) = lifted(&pc, curve, surface, &ts, &points, tol)
    {
        return Ok((pc, fit));
    }
    // A circle or an ellipse on an extrusion's end rim (its conic generator at either end
    // of the extrusion: a conic edge slid out of its plane, `scx_make::sweep_selected`): `v`
    // fixed, `u` the generator's turn parameter of the curve's angle.
    if let Surface::Procedural(s) = surface
        && let Some((pc, fit)) = extrusion_rims(curve, s, over)
            .into_iter()
            .flatten()
            .find_map(|pc| {
                lifted(&pc, curve, surface, &ts, &points, tol)
                    .ok()
                    .map(|fit| (pc, fit))
            })
    {
        return Ok((pc, fit));
    }
    // A circle or an ellipse on a sweep's end rim (its conic generator where the motion
    // starts or stops: a round thread's start face meets its screw wall there): `u` fixed,
    // `v` the generator's turn parameter of the curve's angle (PF1685).
    if let Surface::Procedural(s) = surface
        && let Some((pc, fit)) = sweep_rims(curve, s, over)
            .into_iter()
            .flatten()
            .find_map(|pc| {
                lifted(&pc, curve, surface, &ts, &points, tol)
                    .ok()
                    .map(|fit| (pc, fit))
            })
    {
        return Ok((pc, fit));
    }
    stands_within(curve, surface, over, (&ts, &points), tol)?;
    // A circle beside a sphere's meridian and not proved within the tolerance of it (cut
    // 9.9e-6 beside the pole of a ball of radius 10, within `NEAR` of the meridian's centre)
    // is not that meridian: it goes past the pole, and its form is the chart's (PF6288).
    let form = if beside_meridian(curve, surface, &ts, tol) {
        None
    } else {
        closed_form(curve, surface, &points, over)?
    };
    let pc = match form {
        Some(pc) => pc,
        None => on_chart(curve, surface, over, tol)?.ok_or(no_form)?,
    };
    let fit = lifted(&pc, curve, surface, &ts, &points, tol)?;
    Ok((pc, fit))
}

/// That `curve` over `over` stands within `tol` of `surface` at the samples `ts` (`points` the
/// curve's there), and a circle or an ellipse over a plane also at the computed crests between
/// them ([`conic_crest`]), allowing the rounding of reading them there. A pass is no gap
/// certificate.
///
/// # Errors
///
/// [`PcurveError::NotOnSurface`] at the farthest place read, and [`PcurveError::NoClosedForm`]
/// for a point with no distance.
fn stands_within(
    curve: &Curve,
    surface: &Surface,
    over: Extent1d,
    (ts, points): (&[f64; SAMPLES], &[Point3; SAMPLES]),
    tol: f64,
) -> Result<(), PcurveError> {
    let crest = match surface {
        Surface::Plane(plane) => conic_crest(curve, plane, over),
        _ => None,
    };
    for (i, (&t, &p)) in ts.iter().zip(points).enumerate() {
        let miss = distance(surface, p).ok_or_else(|| PcurveError::NoClosedForm {
            curve: CurveKind::of(curve),
            surface: SurfaceKind::of(surface),
        })?;
        // NaN refuses (07 §6 rule 5).
        if miss.is_nan() || miss > tol {
            return Err(match (crest, worst_miss(surface, ts, points, i, t, miss)) {
                (Some((at, most)), PcurveError::NotOnSurface { miss, .. }) if most > miss => {
                    PcurveError::NotOnSurface { at, miss: most }
                }
                (_, e) => e,
            });
        }
    }
    match crest {
        // past the rounding of the reading: a gap recorded at its crest reads within it
        Some((at, miss)) if miss > tol + lift_rounding(curve, surface, points) => {
            Err(PcurveError::NotOnSurface { at, miss })
        }
        _ => Ok(()),
    }
}

/// Where, inside `over`, the circle or the ellipse `curve` stands farthest from `plane`, and how
/// far; `None` for another curve, or where its height over the plane has no turning point in `over`
/// (it is then farthest at an end, which the samples hold).
///
/// The height is `h + A cos t + B sin t`, which turns at `atan2(B, A)` and every half turn from it.
/// Read only at even samples, a rod's rim leaning over another's end passed at the resolution where
/// it stood `1.004` of it off between two of them, and nothing recorded the distance (PF8346).
fn conic_crest(curve: &Curve, plane: &Plane, over: Extent1d) -> Option<(f64, f64)> {
    let centre = match curve {
        Curve::Circle(c) => c.frame().origin(),
        Curve::Ellipse(c) => c.frame().origin(),
        _ => return None,
    };
    let (o, z) = (plane.frame().origin(), *plane.frame().z());
    let rise = |t: f64| (curve.point(t) - centre).dot(z);
    let turn = fmath::atan2(rise(FRAC_PI_2), rise(0.0));
    let first = ((over.min() - turn) / PI).ceil();
    // an interval of one turn holds two of them, or three with both its ends
    (0..3)
        .map(|k| turn + PI * (first + f64::from(k)))
        .filter(|&t| over.min() < t && t < over.max())
        .map(|t| (t, (curve.point(t) - o).dot(z).abs()))
        .max_by(|p, q| p.1.total_cmp(&q.1))
}

/// Whether `curve` is a circle [`closed_form`] would take for a meridian of the sphere
/// `surface` ([`sphere_meridian`], within `NEAR`) but which is not proved within `tol` of
/// that meridian all along the interval of the parameters `ts` (increasing, its ends
/// included).
///
/// The circle less the meridian is `f(t) = e + a cos t + b sin t`: `e` the centres' offset,
/// `a` and `b` what the tilt and the radii leave, each taken as a difference near the
/// sphere's centre, never of points far from it. Between two parameters `h` apart, `f` is
/// within `h^2 / 8 sup |f''|` of its chord, `|f''| <= |(a, b)|`, and the chord is no longer
/// than its longer end; so `|f|` is at most its largest value at `ts` plus that, with the
/// widest `h`. Every step is rounded, the meridian is written at rounded angles, and
/// [`sphere_meridian`] may move it by [`pole_rounding`] to end on a pole: all of that is
/// added. A circle about the sphere's own centre with its radius, its plane through the axis to
/// the rounding of the two frames, is a meridian by what it is, wherever the sphere stands: a
/// sphere's own seam, where the coordinates round by more than `tol`.
/// The gap a use records is certified apart from this
/// ([`pcurve_edge_gap`](crate::pcurve_edge_gap)); here only the form is chosen.
fn beside_meridian(curve: &Curve, surface: &Surface, ts: &[f64; SAMPLES], tol: f64) -> bool {
    let (Curve::Circle(c), Surface::Sphere(s)) = (curve, surface) else {
        return false;
    };
    let axes = Axes::new(s.frame(), s.sense());
    let (rho, r) = (c.radius().mm(), s.radius().mm());
    let Some(d) = meridian_plane(c, &axes, NEAR) else {
        return false;
    };
    let unit = gamma(32);
    let same_ball = c.frame().origin() == axes.o && c.radius() == s.radius();
    if same_ball && c.frame().z().dot(axes.z).abs() <= unit {
        return false;
    }
    // The meridian's point at `t` is `o + r (cos(alpha + s t) d + sin(alpha + s t) z)`.
    let (alpha, turn) = in_plane(c, d, axes.z);
    let (sin, cos) = fmath::sin_cos(alpha);
    let (x, y) = (*c.frame().x(), c.frame().y().as_vec() * c.sense().sign());
    let e = c.frame().origin() - axes.o;
    let a = x * rho - (d * cos + axes.z * sin) * r;
    let b = y * rho - (axes.z * cos - d * sin) * (r * turn.sign());
    let (mut at, mut h, mut far) = (0.0_f64, 0.0_f64, 0.0_f64);
    for (i, &t) in ts.iter().enumerate() {
        let (sin, cos) = fmath::sin_cos(t);
        at = at.max((e + a * cos + b * sin).length());
        far = far.max(t.abs());
        if let Some(&next) = ts.get(i + 1) {
            h = h.max(next - t);
        }
    }
    // Under 32 roundings in any one value: `a` and `b` carry theirs over the radii, the
    // written angles over the parameter and a turn, the sum over itself.
    let ab = unit * (rho + r);
    let bend = fmath::hypot(a.length() + ab, b.length() + ab);
    let written = r * (unit * (far + TAU)) + r * pole_rounding(c);
    let most = (at + 2.0 * ab + h * h / 8.0 * bend) * (1.0 + unit) + written;
    // NaN proves nothing: the chart's.
    most.is_nan() || most > tol
}

/// The direction, square to the axis, of the plane through the axis that circle `c` lies in
/// to within `near`: `None` where its plane leans off the axis, or its centre stands off the
/// sphere's, by more (as an angle, and over its radius).
fn meridian_plane(c: &Circle, axes: &Axes, near: f64) -> Option<Vec3> {
    let fz = *c.frame().z();
    let off_centre = (c.frame().origin() - axes.o).length();
    if fz.dot(axes.z).abs() > near || off_centre > near * c.radius().mm() {
        return None;
    }
    axes.z.cross(fz).normalized().map(|d| *d)
}

/// The lifting check of `pc`, a form [`pcurve_standing`] made, against `curve`'s `points` at `ts`:
/// [`by_samples`], and on a procedural surface [`Standing::Near`] where the definition does not say
/// that a line's or conic's form is of its kind ([`lifts_in_kind`]): a revolved or extruded spline's
/// row is any curve, and the samples show nothing of it between them. A revolved conic's own spline
/// is held by a bound instead ([`own_row`]).
fn lifted(
    pc: &Curve2,
    curve: &Curve,
    surface: &Surface,
    ts: &[f64; SAMPLES],
    points: &[Point3; SAMPLES],
    tol: f64,
) -> Result<Standing, PcurveError> {
    let found = by_samples(pc, curve, surface, ts, points, tol)?;
    let free = matches!(surface, Surface::Procedural(_))
        && !matches!(curve, Curve::Nurbs(_))
        && !lifts_in_kind(pc, curve, surface);
    let held = || {
        own_row(pc, curve, surface, [ts[0], ts[SAMPLES - 1]]).is_some_and(|row| {
            row.apart <= 2.0 * row.rounding + lift_rounding(curve, surface, points)
        })
    };
    Ok(if free && !held() {
        Standing::Near
    } else {
        found
    })
}

/// How far a conic is from the row `pc` ([`meridians`]) of a revolved spline that is a conic's own
/// ([`Curve::nurbs_form`], a hyperbola's [`Boosts::spline`]), over all of `[t0, t1]` (row PF6835).
///
/// Such a `pc` runs along the generator at one `u`, its `v` the parameter at `t` of the conic's own
/// spline. So the row is the generator turned rigidly by `u`'s angle, the conic is that spline, and
/// the two are read at one parameter: their distance is that of two splines, proved over every span
/// ([`scx_nurbs::deviation`]), and what an end past their domains adds ([`past_end`]). `None` for any other pcurve or surface, or where no bound is found.
// perf: two span comparisons a conic's seam on a revolved spline; a search of the gap costs up to a
// million times that, and does not close on a hyperbola's
fn own_row(pc: &Curve2, curve: &Curve, surface: &Surface, [t0, t1]: [f64; 2]) -> Option<Iso> {
    let Surface::Procedural(s) = surface else {
        return None;
    };
    let Definition::Revolution(r) = s.definition() else {
        return None;
    };
    let Generator::Nurbs(g) = r.generator() else {
        return None;
    };
    let own = match (curve, pc) {
        (Curve::Parabola(_), Curve2::Line(l)) if l.direction().x == 0.0 => {
            let form = curve.nurbs_form(Extent1d::new(t0, t1)?).ok()?.curve;
            let mut points = form.points().to_vec();
            let (mut lo, mut hi) = (l.point(t0).y, l.point(t1).y);
            if lo > hi {
                points.reverse();
                (lo, hi) = (hi, lo);
            }
            let knots = KnotVector::new(2, vec![lo, lo, lo, hi, hi, hi]).ok()?;
            Arc::new(NurbsCurve::new(knots, points, None).ok()?)
        }
        (Curve::Circle(_) | Curve::Ellipse(_), Curve2::AngleLine(l))
            if l.axis() == AngleAxis::V && l.rate() == 0.0 && l.sense() == Sense::Forward =>
        {
            // the form in the arcs `pc` runs on, at the turn it starts from
            let over = Extent1d::new(l.start() + t0, l.start() + t1)?;
            let form = curve.nurbs_form(over).ok()?;
            match form.map {
                scx_curve::nurbs_form::FormMap::Arcs(arcs) if arcs == l.arcs() => form.curve,
                _ => return None,
            }
        }
        (Curve::Hyperbola(h), Curve2::BoostLine(l))
            if l.axis() == AngleAxis::V && l.rate() == 0.0 && l.start() == 0.0 =>
        {
            // run backwards it is the branch with its `y` the other way
            let sense = match l.sense() {
                Sense::Forward => h.sense(),
                Sense::Reversed => h.sense().reversed(),
            };
            let run = Hyperbola::new(*h.frame(), h.semi_x(), h.semi_y(), sense).ok()?;
            Arc::new(l.boosts().spline(&run).ok()?)
        }
        _ => return None,
    };
    let (a, b) = (pc.point(t0), pc.point(t1));
    let turn = Affine::rotation(r.origin(), r.axis().as_vec(), TURN.angle(a.x)).ok()?;
    let points = (g.points().iter())
        .map(|&p| {
            let q = turn.apply(Point3::from(p));
            [q.x, q.y, q.z]
        })
        .collect();
    let row = NurbsCurve::new(
        g.knot_vector().clone(),
        points,
        g.weights().map(<[f64]>::to_vec),
    )
    .ok()?;
    // the splines are compared where both are; [`meridians`] lets an end past that, and there the
    // row runs on along its end span
    let [(g0, g1), (c0, c1)] = [row.domain(), own.domain()].map(|d| (d.min(), d.max()));
    let both = [g0.max(c0), g1.min(c1)];
    let within = [a.y.min(b.y).max(both[0]), a.y.max(b.y).min(both[1])];
    let apart = scx_nurbs::deviation::distance_within(&row, &own, within).ok()?;
    let row = Curve::Nurbs(Arc::new(row));
    let past =
        past_end(pc, curve, &row, both, [t0, t1])?.max(past_end(pc, curve, &row, both, [t1, t0])?);
    let Curve::Nurbs(row) = &row else {
        return None;
    };
    Iso::new(pc.clone(), apart + past, row, within)
}

/// How much farther than inside the parameters `both` the conic `curve` may be from the `row` that
/// `pc` runs along, on the part of the interval at its end `t` where `pc` is past them; `far` is the
/// interval's other end. Zero for an end inside, `None` where no bound is found (row PF6835).
///
/// Between a place `at` inside and the end, neither curve is farther from its own point at `at` than
/// its highest speed there times the way run, the row's over the end span it goes on along included.
/// A few roundings past, that is a few roundings of the points. A row that leaves the conic past its
/// last knot is fast there, so what it does before it is back at the end is in the bound.
fn past_end(
    pc: &Curve2,
    curve: &Curve,
    row: &Curve,
    both: [f64; 2],
    [t, far]: [f64; 2],
) -> Option<f64> {
    /// Tries at a place inside, each twice as far in as the one before: the first is twice the
    /// overrun at `pc`'s mean rate, which an arc's or a boost's own rate at an end is under.
    const TRIES: i32 = 8;
    let v = pc.point(t).y;
    let over = (both[0] - v).max(v - both[1]);
    if over <= 0.0 {
        return Some(0.0);
    }
    let rate = ((pc.point(far).y - v) / (far - t)).abs();
    let first = 2.0 * (over / rate).max(f64::EPSILON * t.abs());
    let (at, inside) = (0..TRIES).find_map(|k| {
        let at = t + (first * f64::from(1 << k)).copysign(far - t);
        let v = pc.point(at).y;
        let between = (at - t).abs() < (far - t).abs();
        (between && both[0] <= v && v <= both[1]).then_some((at, v))
    })?;
    let run = |c: &Curve, a: f64, b: f64| {
        let [d] = c.enclose_jet_over(a.min(b), a.max(b)).d;
        norm3_upper([d.x.mag(), d.y.mag(), d.z.mag()]) * (b - a).abs()
    };
    let most = (run(row, inside, v) + run(curve, at, t)) * (1.0 + gamma(8));
    most.is_finite().then_some(most)
}

/// How `pc` stands to `curve` at the samples `ts`, `points` the curve's there:
/// [`PcurveError::Inexact`] at the first off by more than `tol`.
fn by_samples(
    pc: &Curve2,
    curve: &Curve,
    surface: &Surface,
    ts: &[f64; SAMPLES],
    points: &[Point3; SAMPLES],
    tol: f64,
) -> Result<Standing, PcurveError> {
    let mut worst = 0.0_f64;
    for (&t, &p) in ts.iter().zip(points) {
        let miss = (surface.point(pc.point(t)) - p).length();
        if miss.is_nan() || miss > tol {
            return Err(PcurveError::Inexact { at: t, miss });
        }
        worst = worst.max(miss);
    }
    Ok(
        if worst <= lift_rounding(curve, surface, points)
            && samples_hold(pc, curve, surface, ts, points)
        {
            Standing::Exact
        } else {
            Standing::Near
        },
    )
}

/// Whether samples of `pc`'s image on `curve` hold the image to a few times their longest miss
/// between them, by the form of the miss (row PF6835). Where they do not they show nothing there.
///
/// It takes the image to be of the curve's own kind, as [`pcurve_of`]'s forms are made to be on an
/// analytic surface. [`lifted`] asks that of a form on a procedural one, and a caller's own pcurve is
/// asked by its reader ([`lifts_in_kind`]).
///
/// A line's miss from any closed form but the chart's is affine in `t`, and a circle's or an
/// ellipse's `P + A cos t + B sin t` ([`samples_bound_a_turn`]). A parabola's from its own form is
/// quadratic in `t`, and a hyperbola's `P + A cosh t + B sinh t` ([`samples_bound_degree_two`]).
/// Through a chart see [`samples_hold_chart`]. A spline has as many freedoms as control points: the
/// samples hold nothing of it, and it is let through for its caller to search.
fn samples_hold(
    pc: &Curve2,
    curve: &Curve,
    surface: &Surface,
    ts: &[f64; SAMPLES],
    points: &[Point3; SAMPLES],
) -> bool {
    match (curve, pc) {
        (Curve::Nurbs(_), _) => true,
        (_, Curve2::OnChart(_)) => samples_hold_chart(pc, curve, surface, ts, points),
        (Curve::Circle(_) | Curve::Ellipse(_), _) => {
            Extent1d::new(ts[0], ts[SAMPLES - 1]).is_some_and(samples_bound_a_turn)
        }
        (Curve::Parabola(_) | Curve::Hyperbola(_), _) => samples_bound_degree_two(curve, ts),
        _ => true,
    }
}

/// Whether the image of `pc` on `surface` is, by what the two are, a curve of the kind the line or
/// conic `curve` is, at its pace: affine in `t` for a line, `P + A cos t + B sin t` for a circle or
/// an ellipse, and `P + A t + B t^2` or `P + A cosh t + B sinh t` for a parabola's or a hyperbola's
/// own form on a plane. It is what [`standing_of`]'s samples need to say anything between them, of a
/// pcurve its caller holds: any other may leave the curve there as far as it likes, a line of the uv
/// wound eight turns between two samples of a cylinder's ruling as well as an extruded spline's row
/// with a bump between them.
///
/// A line's: any line on a plane; on a cylinder or a cone a ruling, `u` fixed; on an extrusion the
/// same, whatever its generator, and any line where that is a line; on a revolution or a sweep the
/// generator at a fixed `u`, where that is a line and the motion bends no copy of it. A conic's: a
/// circle or an ellipse of the angle `t` on a plane, and a row at the angle `start + t` or
/// `start - t` with the other coordinate fixed, in the surface's own angle parameter: a parallel, a
/// tube circle, a sphere's meridian, a rim of a revolution, or a conic generator carried whole; or a
/// cylinder's plane section, its height a sinusoid of the same angle ([`AngleWave2`]).
/// A curve through the chart is its own case ([`is_chart_image`]). `false` for a NURBS surface or
/// pcurve, whose image is as free as its control points, and for every pair not named here.
#[must_use]
pub fn lifts_in_kind(pc: &Curve2, curve: &Curve, surface: &Surface) -> bool {
    match (curve, pc) {
        (Curve::Line(_), Curve2::Line(l)) => {
            let ruling = l.direction().x == 0.0;
            match surface {
                Surface::Plane(_) => true,
                Surface::Cylinder(_) | Surface::Cone(_) => ruling,
                Surface::Procedural(s) => match s.definition() {
                    Definition::Extrusion(e) => {
                        ruling || matches!(e.generator(), Generator::Line { .. })
                    }
                    Definition::Revolution(r) => {
                        ruling && matches!(r.generator(), Generator::Line { .. })
                    }
                    Definition::Sweep(w) => {
                        ruling
                            && matches!(w.generator(), Generator::Line { .. })
                            && carries_whole(w.motion())
                    }
                    _ => false,
                },
                _ => false,
            }
        }
        (Curve::Circle(_) | Curve::Ellipse(_), Curve2::Circle(_) | Curve2::Ellipse(_))
        | (Curve::Parabola(_), Curve2::Parabola(_))
        | (Curve::Hyperbola(_), Curve2::Hyperbola(_)) => matches!(surface, Surface::Plane(_)),
        (Curve::Circle(_) | Curve::Ellipse(_), Curve2::AngleLine(l)) => {
            l.rate() == 0.0
                && match (surface, l.axis()) {
                    (Surface::Cylinder(s), AngleAxis::U) => l.arcs() == s.arcs(),
                    (Surface::Cone(_) | Surface::Sphere(_), AngleAxis::U)
                    | (Surface::Torus(_), _) => l.arcs() == TURN,
                    (Surface::Sphere(_), AngleAxis::V) => l.arcs() == Arcs::half(),
                    (Surface::Procedural(s), axis) => {
                        l.arcs() == TURN
                            && match (s.definition(), axis) {
                                (Definition::Revolution(_), AngleAxis::U) => true,
                                (Definition::Revolution(r), AngleAxis::V) => {
                                    matches!(r.generator(), Generator::Conic { .. })
                                }
                                (Definition::Extrusion(e), AngleAxis::U) => {
                                    matches!(e.generator(), Generator::Conic { .. })
                                }
                                (Definition::Sweep(w), AngleAxis::V) => {
                                    matches!(w.generator(), Generator::Conic { .. })
                                        && carries_whole(w.motion())
                                }
                                _ => false,
                            }
                    }
                    _ => false,
                }
        }
        (Curve::Circle(_) | Curve::Ellipse(_), Curve2::AngleWave(w)) => {
            matches!(surface, Surface::Cylinder(s) if w.arcs() == s.arcs())
        }
        (_, Curve2::OnChart(_)) => is_chart_image(curve, pc, surface),
        _ => false,
    }
}

/// Whether a motion moves the generator by one affine map at each `u`, so a line stays a line and a
/// conic a conic: a path's does, and a screw's with no radial law.
fn carries_whole(motion: &Motion) -> bool {
    match motion {
        Motion::Path(_) => true,
        Motion::Screw(m) => m.law().is_none_or(crate::RadialLaw::is_nought),
    }
}

/// The widest mean gap between samples of a hyperbola [`samples_bound_degree_two`] takes. One gap of
/// the nine may be past it by what [`EVEN`] allows, which the bound covers.
const HYPERBOLIC_GAP: f64 = 1.0;

/// How far, of the gap between them, samples may stand off an even grid for
/// [`samples_bound_degree_two`].
const EVEN: f64 = 1.0 / 65536.0;

/// Whether the samples `ts` lie so that a combination of the products of two of `curve`'s
/// coordinates is nowhere on them past 7/4 of its largest at a sample: a trigonometric polynomial
/// of the second degree for a circle or an ellipse, one of `cosh` and `sinh` for a hyperbola, a
/// polynomial of the fourth degree for a line or a parabola.
///
/// Each is a space of five dimensions in which the value at `t` is the sum over five nodes `t_j` of
/// the value there times the product over the other nodes of `f((t - t_k)/2) / f((t_j - t_k)/2)`,
/// `f` the sine, the hyperbolic sine or the identity. So it is at most the largest at the nodes
/// times the sum of the products' sizes, whichever five are taken. That is under 7/4
///
/// - in the first cell of the nine on the nodes 0, 1, 2, 4 and 5, for gaps to `pi / 3` and for a
///   polynomial; for a hyperbola, whose gaps go to 1, those give 2.18 and the nodes 0, 1, 4, 7 and
///   8 are taken;
/// - in the others on five neighbours in a row, the cell one of the middle two between them;
/// - in the last as in the first, read backwards.
///
/// The test `five_samples_bound_a_miss_of_the_second_degree` proves each by bounds over boxes
/// that cover every gap and place, nodes off an even grid by [`EVEN`] of a gap included.
fn samples_bound_degree_two(curve: &Curve, ts: &[f64; SAMPLES]) -> bool {
    let gap = (ts[SAMPLES - 1] - ts[0]) / (SAMPLES - 1) as f64;
    let widest = match curve {
        Curve::Line(_) | Curve::Parabola(_) => f64::INFINITY,
        Curve::Circle(_) | Curve::Ellipse(_) => FRAC_PI_3,
        Curve::Hyperbola(_) => HYPERBOLIC_GAP,
        _ => return false,
    };
    // the differences round by a unit of themselves, far inside what `EVEN` leaves over
    gap > 0.0
        && gap <= widest
        && ts
            .iter()
            .enumerate()
            .all(|(i, t)| (t - ts[0] - i as f64 * gap).abs() <= 0.5 * EVEN * gap)
}

/// Whether samples of a line or conic on its image through `surface`'s chart, read there within
/// their rounding, hold the two within eight of it everywhere between them. A torus's do not: its distance is of
/// the fourth degree in the angle, and `sin 4t` is zero at every sample of a whole turn.
///
/// With `rho` the curve's vector from the axis (from a sphere's centre) and `q` the surface's
/// radius at its height, the image is the curve's point moved along `rho` to the length `q`, and
/// the miss is `m = | |rho| - q |`. So `F = |rho|^2 - q^2` is of the second degree in the curve's
/// coordinates, as [`samples_bound_degree_two`] needs, and `m (|rho| + q) = |F|`. With `M` the
/// longest at a sample, `Q` and `q0` the largest and least `q`, `|F| <= 7/4 M (2 Q + M)`, and
/// `|rho| + q >= q0`, and near twice it: `rho^2 >= q0^2 - |F|`. For `Q <= 2 q0` and `M` under a
/// five-hundredth of `q0`, `m` is under `3.52 M`. A sample is read within its rounding, and that
/// rounding may hide as much again, so `M` is under two of them and `m` under `7.04`: eight at the
/// most.
///
/// A cylinder's and a sphere's `q` is fixed. A cone's is affine in the height, so between two
/// samples a gap `h` apart it is under the lesser of its values there by at most `h^2 / 8` of its
/// largest second derivative: the slope times the curve's own. `h` is the widest gap there is, not
/// their mean.
fn samples_hold_chart(
    pc: &Curve2,
    curve: &Curve,
    surface: &Surface,
    ts: &[f64; SAMPLES],
    points: &[Point3; SAMPLES],
) -> bool {
    if !is_chart_image(curve, pc, surface) || !samples_bound_degree_two(curve, ts) {
        return false;
    }
    let rounding = lift_rounding(curve, surface, points);
    let [least, most] = match surface {
        // the miss is the height
        Surface::Plane(_) => return true,
        Surface::Cylinder(s) => [s.radius().mm(); 2],
        Surface::Sphere(s) => [s.radius().mm(); 2],
        Surface::Cone(s) => {
            if !rounding_covers_radius(surface, rounding) {
                return false;
            }
            let axes = Axes::new(s.frame(), s.sense());
            let (mut least, mut most) = (f64::INFINITY, f64::NEG_INFINITY);
            for &p in points {
                let q = s.radius().mm() + s.slope() * axes.local(p).2;
                (least, most) = (least.min(q), most.max(q));
            }
            let from = |o: Point3| points.iter().fold(0.0_f64, |m, &p| m.max((p - o).length()));
            // the second derivative of a circle, an ellipse or a hyperbola is its step from its
            // centre, up to sign; a hyperbola's grows to an end, an ellipse's is within its axes
            let bend = match curve {
                Curve::Line(_) => 0.0,
                Curve::Circle(c) => c.radius().mm(),
                Curve::Ellipse(c) => c.semi_x().mm().max(c.semi_y().mm()),
                Curve::Hyperbola(c) => from(c.frame().origin()),
                Curve::Parabola(c) => 2.0 * c.focal().mm(),
                _ => return false,
            };
            let gap = (ts.windows(2)).fold(0.0_f64, |m, w| match w {
                &[a, b] => m.max(b - a),
                _ => m,
            });
            let sagitta = s.slope().abs() * bend * gap * gap / 8.0;
            [least - sagitta, most + sagitta]
        }
        Surface::Torus(_) | Surface::Nurbs(_) | Surface::Procedural(_) => return false,
    };
    // NaN holds nothing
    least > 0.0 && most <= 2.0 * least && 1024.0 * rounding <= least
}

/// Whether `pc` is `curve`'s own projection onto `plane`, bit for bit as [`pcurve_of`] makes it.
#[must_use]
pub fn is_projection(curve: &Curve, pc: &Curve2, plane: &Plane) -> bool {
    on_plane(curve, plane).as_ref() == Some(pc)
}

/// Whether `pc` sends each of `curve`'s points to its place in `surface`'s own chart, by its
/// construction and not by a look at samples: a plane's orthogonal projection of a line or a
/// spline (its affine uv, [`is_projection`]), or a curve through an analytic surface's chart
/// ([`OnChart`]). Its image is then the curve's nearest point on a plane, cylinder, sphere or
/// torus, and on a cone the point at its azimuth and height.
///
/// `false` for every other form [`pcurve_of`] gives, though its image meets the curve at the
/// samples to rounding: a ruling is at one azimuth and a parallel at one height, whatever the
/// line's or the circle's, and a conic's image on a plane keeps its size where its plane leans.
/// Far from the origin that rounding is wide, and the curve's distance from the surface says
/// nothing of a move along it.
#[must_use]
pub fn is_chart_image(curve: &Curve, pc: &Curve2, surface: &Surface) -> bool {
    match (surface, pc) {
        (Surface::Plane(p), Curve2::Line(_) | Curve2::Nurbs(_)) => {
            matches!(curve, Curve::Line(_) | Curve::Nurbs(_)) && is_projection(curve, pc, p)
        }
        (_, Curve2::OnChart(o)) => {
            o.shift() == ParamShift::NONE
                && o.curve() == curve
                && surface.chart().is_some_and(|c| c == *o.chart())
        }
        _ => false,
    }
}

/// How far a spline `curve` stands from `pc`'s image on `plane` over `over`, at most, where
/// `pc` is the curve's own projection as [`pcurve_of`] makes it; `None` for any other pcurve,
/// or a curve that is no spline with positive weights. The gap is then the curve's height
/// over the plane, and each span lies in the hull of its own control points.
#[must_use]
pub fn spline_off_plane(
    curve: &Curve,
    pc: &Curve2,
    plane: &Plane,
    over: Extent1d,
) -> Option<Length> {
    let Curve::Nurbs(c) = curve else {
        return None;
    };
    if !is_projection(curve, pc, plane) || c.weights().is_some_and(|w| !w.iter().all(|w| *w > 0.0))
    {
        return None;
    }
    let (o, z) = (plane.frame().origin(), *plane.frame().z());
    let (knots, p) = (c.knots(), c.degree());
    let (mut far, mut size) = (0.0_f64, o.x.abs().max(o.y.abs()).max(o.z.abs()));
    let mut seen = false;
    for (k, w) in knots.windows(2).enumerate() {
        let &[a, b] = w else {
            continue;
        };
        if !(a < b && b > over.min() && a < over.max()) {
            continue;
        }
        for q in c.points().get(k.checked_sub(p)?..=k)? {
            seen = true;
            far = far.max((Point3::new(q[0], q[1], q[2]) - o).dot(z).abs());
            size = q.iter().fold(size, |m, x| m.max(x.abs()));
        }
    }
    // The height's own rounding and that of the plane's axes.
    let upper = far + gamma(64) * size;
    (seen && upper.is_finite()).then(|| Length::from_mm(upper))
}

/// How a pcurve its caller already holds stands to `curve` over `over`, by the samples
/// [`pcurve_standing`] takes and by those alone. They say nothing between them of a line or conic
/// whose pcurve is not one that [`lifts_in_kind`]: its caller searches there. A miss that is not a
/// number is [`Standing::Near`].
#[must_use]
pub fn standing_of(pc: &Curve2, curve: &Curve, surface: &Surface, over: Extent1d) -> Standing {
    let ts = samples(over);
    let points = ts.map(|t| curve.point(t));
    by_samples(pc, curve, surface, &ts, &points, f64::INFINITY).unwrap_or(Standing::Near)
}

/// The rounding [`pcurve_standing`]'s samples of `curve` over `over` carry when they read
/// its distance from `surface` (its lifting check's, [`Standing::Exact`]'s bar): a gap proved
/// of the exact curve and surface may read past its bound by up to this at a sample.
#[must_use]
pub fn standing_rounding(curve: &Curve, surface: &Surface, over: Extent1d) -> f64 {
    let ts = samples(over);
    lift_rounding(curve, surface, &ts.map(|t| curve.point(t)))
}

/// Whether [`pcurve_standing`]'s samples over `over` lie so that a vector `P + A cos t + B sin t`
/// is nowhere on it longer than twice its longest at a sample.
///
/// They do where each gap between neighbours is above zero, at most `pi / 3`, and within a factor
/// of two of the next. Take a cell and its neighbour (the last cell with the one before it, read
/// backwards) as the parameters `0`, `h` and `h + k`. The vector is the sum of its values there
/// times the weights that interpolate `1`, `cos` and `sin`. On `[0, h]` the first two weights are
/// not negative, all three sum to one, and the last is
///
/// `sin(t/2) sin((t - h)/2) / (sin((h + k)/2) sin(k/2))`,
///
/// not positive. Its size is at most `sin^2(h/4)` (at `t = h/2`) over that denominator, which
/// grows with `k` and so is least at `k = h/2`: at most `sin(h/4) / sin(3h/4) = 1 / (3 - 4
/// sin^2(h/4))`, under 0.367 for `h <= pi/3`. The sizes of the three then sum to under 1.74. What
/// that leaves of two is far more than the rounding of the gaps, which are taken between the
/// parameters the samples were read at.
///
/// `false` proves nothing: samples `pi` apart miss all of a `sin t`, and far from zero they fall
/// together.
#[must_use]
pub fn samples_bound_a_turn(over: Extent1d) -> bool {
    let near = |a: f64, b: f64| a <= 2.0 * b && b <= 2.0 * a;
    let mut last = None;
    samples(over).windows(2).all(|w| {
        let &[a, b] = w else {
            return false;
        };
        let gap = b - a;
        gap > 0.0 && gap <= FRAC_PI_3 && last.replace(gap).is_none_or(|l| near(l, gap))
    })
}

/// Whether `rounding`, a [`standing_rounding`] on `surface`, covers the sum that makes the
/// surface's radius at a point: that rounding is of the points and their distances from the frames'
/// origins, and a cone's `r + k v` or a torus's `R + r cos v` may be a small difference of numbers
/// far larger than those.
///
/// With `S` the largest number it is of and `u` a unit of rounding, a cone's sum is rounded by
/// `u |k v| + u S`, and the height of a ruling, `v0 + t dv`, by `2 u S`, which the slope carries
/// into the radius. `|v|` is at most `S`, so for `|k| <= 2` that is 7 `u S` in all. A torus's sum
/// and height are rounded as the cosine and sine of its tube are, under 10 `u r`, so 20 `u S` for
/// `r <= 2 S` (a tube circle's own radius is `r`; a parallel round the inside of a thick ring may
/// be far shorter). Either fits with an evaluation and a difference in the 64 of `gamma_64`: what
/// the frames' construction and the pcurve's put the image off by is no rounding of the reading,
/// which sees it. The other surfaces' radii are stored, and are distances of their points.
#[must_use]
pub fn rounding_covers_radius(surface: &Surface, rounding: f64) -> bool {
    match surface {
        Surface::Cone(c) => c.slope().abs() <= 2.0,
        Surface::Torus(t) => gamma(64) * t.minor().mm() <= 2.0 * rounding,
        Surface::Plane(_) | Surface::Cylinder(_) | Surface::Sphere(_) => true,
        Surface::Nurbs(_) | Surface::Procedural(_) => false,
    }
}

/// The rounding of a lifted point less the curve's: `gamma_64` of the largest number either
/// is summed from, the points themselves, the two frames' origins and the steps from them.
/// An evaluation, an inversion and a difference take under 32 steps on those; as many again
/// are for the frames' own construction.
fn lift_rounding(curve: &Curve, surface: &Surface, points: &[Point3; SAMPLES]) -> f64 {
    let big = |p: Point3| p.x.abs().max(p.y.abs()).max(p.z.abs());
    let from = |o: Option<Point3>| {
        o.map_or(0.0, |o| {
            points.iter().fold(big(o), |m, &p| m.max((p - o).length()))
        })
    };
    let on_curve = match curve {
        Curve::Line(l) => Some(l.origin()),
        Curve::Circle(c) => Some(c.frame().origin()),
        Curve::Ellipse(c) => Some(c.frame().origin()),
        Curve::Parabola(c) => Some(c.frame().origin()),
        Curve::Hyperbola(c) => Some(c.frame().origin()),
        _ => None,
    };
    let on_surface = match surface {
        Surface::Plane(s) => Some(s.frame().origin()),
        Surface::Cylinder(s) => Some(s.frame().origin()),
        Surface::Cone(s) => Some(s.frame().origin()),
        Surface::Sphere(s) => Some(s.frame().origin()),
        Surface::Torus(s) => Some(s.frame().origin()),
        Surface::Nurbs(_) | Surface::Procedural(_) => None,
    };
    let size = points.iter().fold(0.0_f64, |m, &p| m.max(big(p)));
    gamma(64) * size.max(from(on_curve)).max(from(on_surface))
}

/// How far `curve`, a circle, stands from `pc`'s image on the NURBS `surface` over all of
/// `over`, at most, where `pc` is the form [`pcurve_of`] makes along a control row of the
/// surface; `None` for any other. That form's row is within `res.approx()` of the circle, not
/// the circle itself, and the two share a parameter. No search.
///
/// The row's points are read from the circle's centre, in radii, against the circle's own arcs
/// made there ([`scx_nurbs::deviation::distance`]), so the bound does not grow with where the two
/// lie: a coordinate less the centre's rounds by a unit of the difference. Added to it are the
/// length of the interval past the row's ends and what the making is rounded by. It is an upper
/// bound, never zero: a row that is the circle's own reads as rounding.
///
/// The making: the stored centre and axes are the circle, whatever their own rounding, and its
/// arcs are their affine image of a unit circle's, so only the arcs' angles, sines and weights
/// and the form's own numbers round, under 64 units together of a radian, of the interval's ends
/// and of the row's knots against their span.
#[must_use]
pub fn circle_row_gap(
    curve: &Curve,
    pc: &Curve2,
    surface: &Surface,
    over: Extent1d,
    res: Resolution,
) -> Option<Length> {
    let (Curve::Circle(c), Surface::Nurbs(s)) = (curve, surface) else {
        return None;
    };
    let tol = res.approx().mm();
    let row = [conic_iso, turn_iso]
        .into_iter()
        .filter_map(|form| form(c, s, over, tol))
        .find(|row| row.pcurve == *pc)?;
    row.gap(c, over)
}

/// The pcurve of `curve`, a circle, over `over` along the row of the NURBS `surface` at `u`, in the
/// circle's own angle, and how far the two stand apart at most, as [`circle_row_gap`]. The forms are
/// [`pcurve_of`]'s along a control row: one rational quadratic arc at a side of the domain, or up to
/// four quarter arcs from parameter 0. `None` where the surface has no such row there, or it is not
/// told for the circle's within `res.approx()`. That is the tolerance of telling the row; the gap
/// given back also counts the travel of the ends and the rounding, and may be more: the caller holds
/// it against its own allowance.
///
/// For a caller that knows the row: it is found from its knot, and no other is read.
///
/// perf: a binary search of the knots in `u`, and one row of at most nine points.
#[must_use]
pub fn circle_on_row(
    curve: &Curve,
    surface: &Surface,
    u: f64,
    over: Extent1d,
    res: Resolution,
) -> Option<(Curve2, Length)> {
    let (Curve::Circle(c), Surface::Nurbs(s)) = (curve, surface) else {
        return None;
    };
    let (axis, tol) = (ParamAxis::U, res.approx().mm());
    let along = s.knot_vector(other(axis));
    let turn = turn_layout(along);
    let count = match turn {
        Some((_, n)) => 2 * n + 1,
        None if one_arc(s, axis) => 3,
        None => return None,
    };
    let i = passed_row(s.knot_vector(axis), u)?;
    let (net, w) = (s.points(), s.weights()?);
    let row = (0..count)
        .map(|k| net.get(i, k).copied().zip(w.get(i, k).copied()))
        .collect::<Option<Vec<_>>>()?;
    // as `pcurve_of` asks them: at a side the one arc first, whose turn need not be a quarter
    let side = i == 0 || i + 1 == s.knot_vector(axis).point_count();
    let arc = match row.as_slice() {
        &[(p0, w0), (p1, w1), (p2, w2)] if side => arc_pcurve(
            c,
            (&[p0, p1, p2], &[w0, w1, w2]),
            along,
            (axis, u),
            over,
            tol,
        ),
        _ => None,
    };
    let row = arc.or_else(|| turn_pcurve(c, &row, along, turn?, (axis, u), over, tol))?;
    let gap = row.gap(c, over)?;
    Some((row.pcurve, gap))
}

/// The pcurve of `curve`'s closest-point projection onto `surface` over `over`, for a curve
/// that stands off the surface by at most `within`: the 2-D curve `p` with
/// `surface.point(p.point(t))` on the surface's nearest point to `curve.point(t)` for every
/// `t` in `over`, within `res.approx()`. On a curve within `res.approx()` of the surface it
/// is the curve's own pcurve to that tolerance, as [`pcurve_of`] gives it (which a caller
/// tries first: that one is exact). The forms are [`pcurve_of`]'s, which for a curve off
/// the surface are each the projection or miss it: a plane's affine uv is the orthogonal
/// projection, a cylinder's, sphere's or torus's parallel and chart the radial one, while a
/// cone's ruling and chart keep the height and so miss its nearest point by `d tan` of the
/// half-angle at a distance `d` ([`PcurveError::Inexact`] past the tolerance). A circle about a
/// cone's axis is given its parallel at the height of its feet ([`near_form`]), which is the
/// projection. A closed form that misses the projection gives way to the chart's.
///
/// What it does not bound is the gap `|S(p(t)) - C(t)|` itself, up to `within` plus the
/// tolerance: the caller certifies and records it (`scx_surface::pcurve_edge_gap`).
///
/// # Errors
///
/// As [`pcurve_of`], with [`PcurveError::NotOnSurface`] for a sample farther than
/// `within` (or `res.approx()` where that is larger) from the surface, and
/// [`PcurveError::NoClosedForm`] for a sample whose nearest point is not one (a query on a
/// cylinder's axis, a sphere's centre), where the projection has no value.
pub fn pcurve_of_projection(
    curve: &Curve,
    surface: &Surface,
    over: Extent1d,
    res: Resolution,
    within: Length,
) -> Result<Curve2, PcurveError> {
    projection(curve, surface, over, res, within, Forms::Any)
}

/// [`pcurve_of_projection`] in a closed form, or the chart's form only where the chart is
/// an isometry (a plane's, the affine uv; a cylinder's, unrolled at its radius): never the
/// chart's [`OnChart`] on a sphere, cone or torus, whose charts are not. For a caller whose
/// alternative to the projection is a spline fit the curve already lies within reach of
/// (scx-brep's fitting writer on a curve read within the tolerance at every sample, PF3558).
/// Through a chart that is not an isometry, every later reader's series of the pcurve (the
/// volume's, the check's) runs far longer than on the fit's spline, and certifying its gap
/// costs more than the fit: a ball's circle cut `1.3e-5` beside its pole, the op 1.9-4.6x the
/// fit's route (crevice-far-review-2's F1); a line beside a cone's ruling, 1.4-2.8% more
/// over its test. Through a plane's or a cylinder's, the form was the cheaper of the two (a
/// tilted bore's line, a rod's circle under a block's top).
///
/// # Errors
///
/// As [`pcurve_of_projection`], with the error the closed form met where a chart that is
/// not an isometry would have been tried.
pub fn flat_projection(
    curve: &Curve,
    surface: &Surface,
    over: Extent1d,
    res: Resolution,
    within: Length,
) -> Result<Curve2, PcurveError> {
    projection(curve, surface, over, res, within, Forms::Flat)
}

/// Which forms [`projection`] may give.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Forms {
    /// The closed forms, then the chart's.
    Any,
    /// The closed forms, then the chart's only where it is an isometry (a plane, a
    /// cylinder).
    Flat,
}

/// [`pcurve_of_projection`] and [`flat_projection`]: the projection in `forms`.
fn projection(
    curve: &Curve,
    surface: &Surface,
    over: Extent1d,
    res: Resolution,
    within: Length,
    forms: Forms,
) -> Result<Curve2, PcurveError> {
    let tol = res.approx().mm();
    let reach = within.mm().max(tol);
    if over.min() >= over.max() {
        return Err(PcurveError::EmptyInterval { at: over.min() });
    }
    let no_form = PcurveError::NoClosedForm {
        curve: CurveKind::of(curve),
        surface: SurfaceKind::of(surface),
    };
    let ts = samples(over);
    let points = ts.map(|t| curve.point(t));
    // `within` NaN gives `reach` the tolerance.
    stands_within(curve, surface, over, (&ts, &points), reach)?;
    let mut feet = [Point3::ORIGIN; SAMPLES];
    for (f, &p) in feet.iter_mut().zip(&points) {
        *f = nearest(surface, p).ok_or(no_form)?;
    }
    // A circle's image all at or past a cone's apex lies on no part of it, however near its points are.
    let past_apex = |pc: &Curve2| match (curve, surface) {
        (Curve::Circle(c), Surface::Cone(s)) => ts.iter().all(|&t| !on_nappe(s, c, pc.point(t).y)),
        _ => false,
    };
    let onto = |pc: &Curve2| {
        if past_apex(pc) {
            return Err(no_form);
        }
        for (&t, &f) in ts.iter().zip(&feet) {
            let miss = (surface.point(pc.point(t)) - f).length();
            if miss.is_nan() || miss > tol {
                return Err(PcurveError::Inexact { at: t, miss });
            }
        }
        Ok(())
    };
    let near = || near_form(curve, surface, over, Length::from_mm(reach));
    let form = match closed_form(curve, surface, &points, over) {
        // A meridian past a pole of a sphere the curve stands off: the one ending on it.
        Err(e @ PcurveError::CrossesPole { .. }) => Some(near().ok_or(e)?),
        form => form?,
    };
    let missed = match form {
        Some(pc) => match onto(&pc) {
            Ok(()) => return Ok(pc),
            Err(e) => e,
        },
        None => no_form,
    };
    // A cone's own form keeps the circle's height, which is not that of its feet.
    if matches!(surface, Surface::Cone(_))
        && let Some(pc) = near()
        && onto(&pc).is_ok()
    {
        return Ok(pc);
    }
    let flat = matches!(surface, Surface::Plane(_) | Surface::Cylinder(_));
    let chart = match forms {
        Forms::Flat if !flat => None,
        Forms::Any | Forms::Flat => on_chart(curve, surface, over, tol)?,
    };
    match chart {
        Some(pc) => onto(&pc).map(|()| pc),
        // Last, a circle off its exact form by more than `NEAR` that the chart cannot
        // carry (a sphere's meridian, which ends on the poles), or not asked for: the near
        // one.
        None => near().ok_or(missed).and_then(|pc| onto(&pc).map(|()| pc)),
    }
}

/// The pcurve of a line along a ruling of the cone `surface` that runs past the apex inside
/// `over`, as the pin writes it (row PF2928): `u` fixed at the ruling, `v` affine in `t` from
/// the height of the end on the cone's nappe to the apex at the other end, the degree-1 line
/// between the ends' feet. The pin gets it as `along`'s candidate on the NURBS patch (`u`
/// fixed at the middle, `v` from the ends' feet, `eval/pcurve.rs` ~803), not from
/// `On::exact`, whose Cone x Line arm has no clamp and runs on past the apex onto the other
/// nappe. Its lift is off the line by at most the line's overrun past the apex: on the
/// nappe the two are one ruling at heights apart by the overrun's share, and at the far end
/// the apex stands off the line's end by the overrun. The caller certifies that gap (it is
/// not the curve's own pcurve; a line off the ruling the farthest sample names fails it).
/// `None` for any other surface or curve, and a line that does not pass the apex strictly
/// inside `over`.
///
/// **Why not the projection.** Past the apex the line is on the cone's other nappe, whose
/// points' nearest point on this one is the apex (a half-angle up to 45 degrees): the
/// projection stands still there, and a trim that stops while its edge runs on is refused by
/// the check (its pace). The line between the feet keeps its pace and has the same largest
/// gap, at the end.
#[must_use]
pub fn ruling_past_apex(curve: &Curve, surface: &Surface, over: Extent1d) -> Option<Curve2> {
    let Surface::Cone(c) = surface else {
        return None;
    };
    let (t0, t1) = (over.min(), over.max());
    let axes = Axes::new(c.frame(), c.sense());
    let points = samples(over).map(|t| curve.point(t));
    let from_step = |phi: f64| c.from_step(Point2::new(phi, 0.0)).x;
    let Some(Curve2::Line(l)) = ruling(curve, &axes, &points, from_step, c.domain().u) else {
        return None;
    };
    let (o, d) = (l.origin(), l.direction());
    let apex = c.pole().v;
    // Where the ruling meets the apex, strictly inside (a NaN is not).
    let ta = (apex - o.y) / d.y;
    let inside = t0 < ta && ta < t1;
    if !inside {
        return None;
    }
    // The end on the nappe keeps its height; the other is the apex.
    let at = |t: f64| o.y + d.y * t;
    let up = c.slope() > 0.0;
    let on = |v: f64| if up { v > apex } else { v < apex };
    let (v0, v1) = match (on(at(t0)), on(at(t1))) {
        (true, false) => (at(t0), apex),
        (false, true) => (apex, at(t1)),
        _ => return None,
    };
    let rate = (v1 - v0) / (t1 - t0);
    Line2::new(Point2::new(o.x, v0 - rate * t0), Vec2::new(0.0, rate))
        .ok()
        .map(Curve2::Line)
}

/// The closed form of a circle standing within `within` (mm) of a surface of revolution
/// but off the circle its fit takes it for by more than `NEAR` allows: a parallel, a
/// sphere's meridian or a torus's tube circle whose axis and centre are within
/// `within / rho` (`rho` the circle's radius) of the surface's, as the exact forms are
/// within `NEAR`. It keeps the circle's parameter, so its image is a circle of the surface
/// near the curve; how near is the caller's to certify (scx-brep's writer gives it to a
/// wrapping face's seam and the uses along it, 75 §13.81b). `None` for other curves and
/// surfaces, and where no such circle is near; a meridian past a pole by at most `near`
/// (radians of latitude) is moved back to end on it, as [`sphere_meridian`] says.
///
/// On a procedural revolution (row PF8463), a copy of its generator, of any kind, that stands
/// within `within` of the generator turned to one angle, read at nine points: the line at that
/// angle, as [`meridians`] gives a copy on the surface (a spindle's seam beside its twin's, slid
/// along the axis by less than the zone). How near it is between them the caller certifies too.
#[must_use]
pub fn near_form(
    curve: &Curve,
    surface: &Surface,
    over: Extent1d,
    within: Length,
) -> Option<Curve2> {
    if let Surface::Procedural(s) = surface {
        if over.min() >= over.max() {
            return None;
        }
        let ts = samples(over);
        let points = ts.map(|t| curve.point(t));
        return meridians(curve, s, over, true)
            .into_iter()
            .flatten()
            .find(|pc| by_samples(pc, curve, surface, &ts, &points, within.mm()).is_ok());
    }
    let Curve::Circle(c) = curve else {
        return None;
    };
    let near = (within.mm() / c.radius().mm()).max(NEAR);
    if !near.is_finite() || over.min() >= over.max() {
        return None;
    }
    let turn = |d: ParamDomain| d.period().map(Arcs::turn);
    match surface {
        Surface::Cylinder(s) => {
            let (axes, u) = (Axes::new(s.frame(), s.sense()), s.domain().u);
            turn(u).and_then(|a| parallel(c, &axes, over, a, u, |h, _| h, near))
        }
        Surface::Cone(s) => {
            let (axes, u) = (Axes::new(s.frame(), s.sense()), s.domain().u);
            // The height of the circle's foot, as `Cone::closest` has it: at the circle's own the
            // image is the farther off the more the cone opens.
            let (r, k) = (s.radius().mm(), s.slope());
            let foot = |h: f64, rho: f64| ((rho - r) * k + h) / (k * k + 1.0);
            turn(u)
                .and_then(|a| parallel(c, &axes, over, a, u, foot, near))
                .filter(|pc| on_nappe(s, c, pc.point(over.min()).y))
        }
        Surface::Sphere(s) => {
            let (axes, u) = (Axes::new(s.frame(), s.sense()), s.domain().u);
            let ua = turn(u)?;
            let lat = |h: f64, rho: f64| s.from_step(Point2::new(0.0, fmath::atan2(h, rho))).y;
            parallel(c, &axes, over, ua, u, lat, near)
                .or_else(|| sphere_meridian(c, &axes, over, (ua, u), near, near).ok()?)
        }
        Surface::Torus(s) => {
            let (u, v) = (s.domain().u, s.domain().v);
            let (ua, va) = (turn(u)?, turn(v)?);
            let axes = Axes::new(s.frame(), s.sense());
            let major = s.major().mm();
            let tube = |h: f64, rho: f64| {
                in_window(
                    s.from_step(Point2::new(0.0, fmath::atan2(h, rho - major)))
                        .y,
                    v,
                )
            };
            parallel(c, &axes, over, ua, u, tube, near)
                .or_else(|| tube_circle(c, &axes, major, over, (ua, u), (va, v), near))
        }
        Surface::Plane(_) | Surface::Nurbs(_) | Surface::Procedural(_) => None,
    }
}

/// The surface's one nearest point to `p`, in closed form; `None` for a NURBS surface and
/// where the nearest points are a set (63 §4.2); a pole, where the feet are every `u` at
/// one point, is that point.
fn nearest(surface: &Surface, p: Point3) -> Option<Point3> {
    let closest = match surface {
        Surface::Plane(s) => s.closest(p),
        Surface::Cylinder(s) => s.closest(p),
        Surface::Cone(s) => s.closest(p),
        Surface::Sphere(s) => s.closest(p),
        Surface::Torus(s) => s.closest(p),
        Surface::Nurbs(_) | Surface::Procedural(_) => return None,
    };
    match closest {
        Closest::One(f) => Some(f.point),
        // A pole (a sphere's, a cone's apex, a horn torus's touch) is one point at every
        // `u`; a circle of feet (a cylinder's or a torus's axis) is not.
        Closest::AlongU { v, .. } => {
            let poles = match surface {
                Surface::Sphere(s) => s.poles().map(Some),
                Surface::Cone(c) => [Some(c.pole()), None],
                Surface::Torus(t) => [t.pole(), None],
                _ => [None, None],
            };
            let at = |p: &Pole| (p.v - v).abs() <= 4.0 * f64::EPSILON * (1.0 + v.abs());
            poles.into_iter().flatten().find(at).map(|p| p.point)
        }
        Closest::AlongV { .. } | Closest::Every { .. } => None,
    }
}

/// [`PcurveError::NotOnSurface`] at the largest miss over the samples from `first` on, the
/// first sample off the surface (`t`, `miss`): a caller that tells a near miss from a far
/// one (BR5's writer, `NeedsFit` against `OffSurface`) must see the far one. A NaN miss is
/// the largest. Only the failure path pays for the rest of the samples.
fn worst_miss(
    surface: &Surface,
    ts: &[f64; SAMPLES],
    points: &[Point3; SAMPLES],
    first: usize,
    t: f64,
    miss: f64,
) -> PcurveError {
    let (mut at, mut worst) = (t, miss);
    for (&t, &p) in ts.iter().zip(points).skip(first + 1) {
        if worst.is_nan() {
            break;
        }
        let miss = distance(surface, p).unwrap_or(f64::NAN);
        if miss.is_nan() || miss > worst {
            (at, worst) = (t, miss);
        }
    }
    PcurveError::NotOnSurface { at, miss: worst }
}

/// `SAMPLES` parameters evenly across `over`, its ends exact.
fn samples(over: Extent1d) -> [f64; SAMPLES] {
    let (lo, hi) = (over.min(), over.max());
    let last = (SAMPLES - 1) as f64;
    core::array::from_fn(|i| match i {
        0 => lo,
        i if i == SAMPLES - 1 => hi,
        i => lo + (hi - lo) * (i as f64 / last),
    })
}

/// Whether the iso lines of the NURBS `surface` at the two ends of its domain across `axis`
/// are copies of one line on it: it repeats there ([`NurbsSurface::period`]), or it is proved
/// closed there with no period ([`NurbsSurface::closes`]: a net creased across its cut), where
/// a face's pcurve writer takes the copy its loop stands at (row PF2718).
fn seamed(surface: &NurbsSurface<3>, axis: ParamAxis) -> bool {
    surface.period(axis).is_some() || surface.closes(axis)
}

/// The pcurve of a curve that is a net's iso curve, and how far apart the two are proved to be
/// at any one parameter ([`scx_nurbs::deviation`], its rounding included).
#[derive(Debug, Clone)]
struct Iso {
    pc: Curve2,
    apart: f64,
    /// What the same proof leaves for the iso curve and itself: rounding alone.
    rounding: f64,
}

impl Iso {
    /// `pc` with the net's `iso` proved `apart` from the curve over `over`.
    // perf: one more span comparison a form found, none where none is (row PF6835)
    fn new(pc: Curve2, apart: f64, iso: &NurbsCurve<3>, over: [f64; 2]) -> Option<Self> {
        let rounding = scx_nurbs::deviation::distance_within(iso, iso, over).ok()?;
        Some(Self {
            pc,
            apart,
            rounding,
        })
    }
}

/// The iso line of the NURBS `surface` that `curve`, starting
/// at `start`, is over `over`: `t -> (f, t)` where `curve` is the surface's iso curve at
/// `u = f` ([`NurbsSurface::iso`] along [`ParamAxis::U`]), `t -> (t, f)` at `v = f`;
/// `None` for a curve that is not one.
///
/// The pin's `SmSurface::DropIsoCurve` with its exact ends (#18325, `exact_iso_ends`): a
/// curve that is the surface's iso curve at a side of the domain drops to the exact line on
/// that side. The iso curve keeps the surface's parameter along it, so its point at `t` is
/// the surface point at `(f, t)`. The pin takes the curve for the iso curve when they are
/// equal knot for knot; here, when the certified bound of their distance at every parameter
/// of `over` ([`scx_nurbs::deviation::distance_within`], which reads curves of other knots or
/// degrees exactly) is within `tol`: so a side row of other knots (a straight row of a linear
/// neighbour) is the line too, and so is a curve on a part of the iso's domain (one arc of a
/// loft's section, row `N1c`; the pin trims the iso curve to the interval it compares). Only
/// `over` is read, which both domains must hold: the part the
/// pcurve serves (PF34: an edge on a piece of a long curve read the whole curve, each of a
/// thread's edges the whole helix). A side is tried first; then the
/// `f` of the surface point nearest the curve's start (an iso inside the domain, a
/// trimmed sheet's edge), where the pin's drop takes the start's point inversion too. The
/// inversion is on `surface` itself: for a procedural surface's net that
/// is the net, whose row the curve is, not the definition, which stands off the row by up to
/// the net's bound and so would move `f` off it (row `PF104`).
fn nurbs_iso(
    curve: &NurbsCurve<3>,
    surface: &NurbsSurface<3>,
    periodic: impl Fn(ParamAxis) -> bool,
    (start, known): (Point3, Option<Point2>),
    over: Extent1d,
    tol: f64,
) -> Option<Iso> {
    let line = |axis: ParamAxis, f: f64| {
        let (origin, dir) = match axis {
            ParamAxis::U => (Point2::new(f, 0.0), Vec2::new(0.0, 1.0)),
            ParamAxis::V => (Point2::new(0.0, f), Vec2::new(1.0, 0.0)),
        };
        Line2::new(origin, dir).ok().map(Curve2::Line)
    };
    // The axes whose iso curve is defined over the whole interval (the other direction's
    // domain holds it), as the curve is.
    let axes: Vec<ParamAxis> = [ParamAxis::U, ParamAxis::V]
        .into_iter()
        .filter(|&axis| {
            let d = surface.knot_vector(other(axis)).domain();
            [d, curve.domain()]
                .iter()
                .all(|d| d.min() <= over.min() && over.max() <= d.max())
        })
        .collect();
    let on = |axis: ParamAxis, f: f64| {
        let iso = surface.iso(axis, f).ok()?;
        let d =
            scx_nurbs::deviation::distance_within(&iso, curve, [over.min(), over.max()]).ok()?;
        (d <= tol)
            .then(|| line(axis, f))
            .flatten()
            .and_then(|pc| Iso::new(pc, d, &iso, [over.min(), over.max()]))
    };
    if let Some(known) = known {
        return axes
            .into_iter()
            .find_map(|axis| on(axis, fixed(axis, known)));
    }
    for &axis in &axes {
        let sides = surface.knot_vector(axis).domain();
        match (on(axis, sides.min()), on(axis, sides.max())) {
            // On both sides: the cut of a closed surface. With its period the two are copies of
            // one line, as a cylinder's, and the loop's writer moves a use by whole periods; on
            // a net proved closed there with no period (one creased across its cut, PF2718) the
            // writer takes the copy the loop stands at, inside the domain.
            (Some(pc), Some(_)) if periodic(axis) => return Some(pc),
            // Otherwise (the sides within the tolerance, not proved one curve), the face's loop
            // decides the side, not the curve: left to the fit.
            (Some(_), Some(_)) => return None,
            (Some(pc), None) | (None, Some(pc)) => return Some(pc),
            (None, None) => {}
        }
    }
    if axes.is_empty() {
        return None;
    }
    let foot = crate::nurbs_invert::invert(
        surface,
        start,
        None,
        None,
        &mut Budget::new(ISO_BUDGET),
        &Stop::new(),
    )
    .ok()?
    .into_foot();
    axes.into_iter()
        .find_map(|axis| on(axis, fixed(axis, foot.at)))
}

/// The coordinate of `at` that is constant along the iso lines of `axis`.
fn fixed(axis: ParamAxis, at: Point2) -> f64 {
    match axis {
        ParamAxis::U => at.x,
        ParamAxis::V => at.y,
    }
}

/// [`Surface::known_foot`] on a net under a budget of its own; `None` where it runs out.
fn known_foot(n: &Arc<NurbsSurface<3>>, p: Point3, uv: Point2, tol: f64) -> Option<Point2> {
    let mut budget = Budget::new(ISO_BUDGET);
    Surface::Nurbs(n.clone())
        .known_foot(p, (uv, Length::from_mm(tol)), &mut budget, &Stop::new())
        .ok()
        .flatten()
}

/// A line on a straight iso curve of a NURBS surface whose parameter is affine in the
/// iso's (PF1794): the pcurve `t -> (f, a + (b - a) (t - t0) / (t1 - t0))`, or with `u` and
/// `v` swapped, over `over = [t0, t1]`. The row `f` is a side of the domain where the side's
/// iso holds the line, else the line's start's foot; each end `a`, `b` is an end of the
/// iso's domain where the iso's point there is the line's end within `tol`, else the end's
/// foot. Certified as [`nurbs_iso`] is: the iso stands within `tol` of the line read on the
/// iso's parameter (the degree-1 form between the line's ends over `[a, b]`, which is the
/// line under the affine map exactly to the rounding of its ends), by
/// [`scx_nurbs::deviation::distance_within`]. A row on both sides of an open surface is left
/// to the fit, as [`nurbs_iso`] leaves it. `None` where no row holds the line.
fn affine_iso(
    line: &scx_curve::Line,
    surface: &Arc<NurbsSurface<3>>,
    known: Option<Point2>,
    over: Extent1d,
    tol: f64,
) -> Option<Iso> {
    let (t0, t1) = (over.min(), over.max());
    let ends = [line.point(t0), line.point(t1)];
    let foot = |p: Point3| {
        if let Some(known) = known {
            return known_foot(surface, p, known, tol);
        }
        crate::nurbs_invert::invert(
            surface,
            p,
            None,
            None,
            &mut Budget::new(ISO_BUDGET),
            &Stop::new(),
        )
        .ok()
        .map(|i| i.into_foot().at)
    };
    let feet = [foot(ends[0])?, foot(ends[1])?];
    // The pcurve on the row `f` of `axis`, when that row holds the line.
    let on = |axis: ParamAxis, f: f64| -> Option<Iso> {
        let iso = surface.iso(axis, f).ok()?;
        let d = surface.knot_vector(other(axis)).domain();
        let at = |p: Point3, foot: Point2| {
            [d.min(), d.max()]
                .into_iter()
                .filter(|_| known.is_none())
                .find(|&e| {
                    let side = if e == d.max() {
                        Approach::Below
                    } else {
                        Approach::Above
                    };
                    iso.point(e, side)
                        .is_ok_and(|q| Point3::new(q[0], q[1], q[2]).distance(p) <= tol)
                })
                .unwrap_or_else(|| fixed(other(axis), foot))
        };
        let (a, b) = (at(ends[0], feet[0]), at(ends[1], feet[1]));
        let (lo, hi, pts) = if a < b {
            (a, b, [ends[0], ends[1]])
        } else if b < a {
            (b, a, [ends[1], ends[0]])
        } else {
            return None;
        };
        let k = KnotVector::new(1, vec![lo, lo, hi, hi]).ok()?;
        let form = NurbsCurve::new(k, pts.map(Point3::to_array).to_vec(), None).ok()?;
        let dist = scx_nurbs::deviation::distance_within(&iso, &form, [lo, hi]).ok()?;
        if dist > tol {
            return None;
        }
        let pace = (b - a) / (t1 - t0);
        let (origin, dir) = match axis {
            ParamAxis::U => (Point2::new(f, a - pace * t0), Vec2::new(0.0, pace)),
            ParamAxis::V => (Point2::new(a - pace * t0, f), Vec2::new(pace, 0.0)),
        };
        Line2::new(origin, dir)
            .ok()
            .and_then(|l| Iso::new(Curve2::Line(l), dist, &iso, [lo, hi]))
    };
    let sided = if known.is_none() {
        [ParamAxis::U, ParamAxis::V].as_slice()
    } else {
        &[]
    };
    for &axis in sided {
        let sides = surface.knot_vector(axis).domain();
        match (on(axis, sides.min()), on(axis, sides.max())) {
            (Some(pc), Some(_)) if surface.period(axis).is_some() => return Some(pc),
            (Some(_), Some(_)) => return None,
            (Some(pc), None) | (None, Some(pc)) => return Some(pc),
            (None, None) => {}
        }
    }
    [ParamAxis::U, ParamAxis::V]
        .into_iter()
        .find_map(|axis| on(axis, fixed(axis, feet[0])))
}

/// A circle on a NURBS surface's iso curve that is one standard-form rational quadratic arc
/// (weights `(1, cos(E/2), 1)` in a clamped single span, the conic a sweep gives): the exact
/// pcurve in the circle's own angle `t`, an [`AngleLine2`] on [`Arcs::mobius`] (row `PF500`),
/// else `None`.
///
/// The arc's parameter is not affine in the angle: with `psi` the angle from its middle,
/// `tan(psi / 2) = (2 u - 1) tan(E / 4)` at `u = (s - s0) / (s1 - s0)`, so
/// `s = centre + scale tan(psi / 2)` with `centre = (s0 + s1) / 2` and `scale = (s1 - s0) /
/// (2 tan(E / 4))` (held as [`Arcs::mobius`]'s `span`). That is the line's map, and the other coordinate is the iso's fixed
/// parameter.
///
/// The certificate is by construction and checked: the form is the standard-form arc of
/// the circle itself over the angles of the iso's ends (so its map is exact), and the iso
/// stands within `tol` of that arc at every common parameter, certified by
/// [`scx_nurbs::deviation::distance`] (as [`nurbs_iso`]'s test is); the iso is then the
/// circle with the surface's own parameter, within `tol`, and the line is its pcurve
/// there. The interval has to lie on the arc.
fn conic_iso(
    circle: &Circle,
    surface: &NurbsSurface<3>,
    over: Extent1d,
    tol: f64,
) -> Option<RowArc> {
    let axes: Vec<ParamAxis> = [ParamAxis::U, ParamAxis::V]
        .into_iter()
        .filter(|&a| one_arc(surface, a))
        .collect();
    if axes.is_empty() {
        return None;
    }
    // The row of the net at a side of the domain (the iso curve there, a clamped end), its
    // three points and weights.
    let row = |axis: ParamAxis, hi: bool| -> Option<([[f64; 3]; 3], [f64; 3])> {
        let kv = surface.knot_vector(axis);
        if !kv.is_clamped() {
            return None;
        }
        let i = if hi { kv.point_count() - 1 } else { 0 };
        let (net, w) = (surface.points(), surface.weights()?);
        let at = |k: usize| match axis {
            ParamAxis::U => net.get(i, k).copied().zip(w.get(i, k).copied()),
            ParamAxis::V => net.get(k, i).copied().zip(w.get(k, i).copied()),
        };
        let [(p0, w0), (p1, w1), (p2, w2)] = [at(0)?, at(1)?, at(2)?];
        Some(([p0, p1, p2], [w0, w1, w2]))
    };
    let on = |axis: ParamAxis, hi: bool| {
        let (pts, w) = row(axis, hi)?;
        let kv = surface.knot_vector(other(axis));
        let sides = surface.knot_vector(axis).domain();
        let f = if hi { sides.max() } else { sides.min() };
        arc_pcurve(circle, (&pts, &w), kv, (axis, f), over, tol)
    };
    for &axis in &axes {
        match (on(axis, false), on(axis, true)) {
            // A seam, as in `nurbs_iso`.
            (Some(pc), Some(_)) if surface.period(axis).is_some() => return Some(pc),
            (Some(_), Some(_)) => return None,
            (Some(pc), None) | (None, Some(pc)) => return Some(pc),
            (None, None) => {}
        }
    }
    // Only a side of the domain, where the iso is a row of the net: an inner iso would
    // need the inversion of a point, which every circle on every other quadratic net would
    // pay to be refused; [`pcurve_through`] takes one from a caller who has it.
    None
}

/// A circle on a control row of a NURBS surface laid out as standard quarter arcs from
/// parameter 0 ([`Arcs::turn`]'s layout, up to a whole turn: the net a quadric's
/// `to_nurbs` writes in the same uv, 63 D13): the exact pcurve in the circle's own angle `t`,
/// an [`AngleLine2`] on those arcs, the other coordinate the row's parameter; else `None`.
///
/// A row is one the surface passes through: a side of a clamped direction, or a knot of
/// multiplicity at least the degree inside it (a whole torus's inner equator, `v = 1/2`), so
/// no point is inverted. The arcs run along the other direction, whose knots must be
/// `0, 0, 0, L, L, 2L, 2L, .., nL, nL, nL` exactly (`n` at most 4), so the map is the turn's
/// own, absolute from 0.
///
/// The certificate is [`conic_iso`]'s: the form is the circle's own standard-form quarter arcs
/// from the angle of the row's first point, the way the row runs, on the row's knots, so its
/// map is exact; and the row stands within `tol` of it at every common parameter, certified
/// by [`scx_nurbs::deviation::distance`]. The interval has to lie on the row's arcs, to
/// [`ON_ROW`] radians. A circle on two rows is a seam's (both sides of a periodic direction,
/// the first taken); on any other two, none.
fn turn_iso(
    circle: &Circle,
    surface: &NurbsSurface<3>,
    over: Extent1d,
    tol: f64,
) -> Option<RowArc> {
    let mut found: Vec<(ParamAxis, usize, RowArc)> = Vec::new();
    for axis in [ParamAxis::U, ParamAxis::V] {
        let along = surface.knot_vector(other(axis));
        let Some((arcs, n)) = turn_layout(along) else {
            continue;
        };
        let (net, w) = (surface.points(), surface.weights()?);
        let kv = surface.knot_vector(axis);
        for (i, f) in passed_rows(kv) {
            let at = |k: usize| match axis {
                ParamAxis::U => net.get(i, k).copied().zip(w.get(i, k).copied()),
                ParamAxis::V => net.get(k, i).copied().zip(w.get(k, i).copied()),
            };
            let Some(row) = (0..=2 * n).map(at).collect::<Option<Vec<_>>>() else {
                continue;
            };
            if let Some(pc) = turn_pcurve(circle, &row, along, (arcs, n), (axis, f), over, tol) {
                found.push((axis, i, pc));
            }
        }
    }
    let one = match found.as_slice() {
        [_] => true,
        [(a, 0, _), (b, j, _)] => {
            a == b
                && surface.period(*a).is_some()
                && *j + 1 == surface.knot_vector(*a).point_count()
        }
        _ => false,
    };
    found
        .into_iter()
        .next()
        .filter(|_| one)
        .map(|(_, _, arc)| arc)
}

/// How far, in radians, a circle's interval may run past the ends of the row's arcs in
/// [`turn_iso`]: [`conic_iso`]'s slack, the rounding of the `atan2` of the row's first point.
const ON_ROW: f64 = 1e-9;

/// The quarter arcs of [`turn_iso`] and their count, where `kv` is that layout to the bit.
fn turn_layout(kv: &KnotVector) -> Option<(Arcs, usize)> {
    let k = kv.knots();
    if kv.degree() != 2 || k.len() < 6 || !k.len().is_multiple_of(2) {
        return None;
    }
    let n = (k.len() - 4) / 2;
    let span = *k.get(3)?;
    let at = |j: usize| span * j as f64;
    let laid = n <= 4
        && span > 0.0
        && k.get(..3)? == [0.0; 3]
        && (1..n).all(|j| k.get(2 * j + 1) == Some(&at(j)) && k.get(2 * j + 2) == Some(&at(j)))
        && k.get(2 * n + 1..)? == [at(n); 3];
    if !laid {
        return None;
    }
    Some((Arcs::try_turn(4.0 * span).ok()?, n))
}

/// The control rows a B-spline surface passes through along a direction with knots `kv`:
/// row `i` where knots `i + 1 ..= i + p` are one value `f` (`p` the degree), with `f`.
fn passed_rows(kv: &KnotVector) -> impl Iterator<Item = (usize, f64)> + '_ {
    let (k, p) = (kv.knots(), kv.degree());
    (0..kv.point_count()).filter_map(move |i| {
        let run = k.get(i + 1..=i + p)?;
        let f = *run.first()?;
        run.iter().all(|&x| x == f).then_some((i, f))
    })
}

/// The one of [`passed_rows`] at the knot `f`, found by its place; `None` where there is none. A net
/// has at most one: no knot inside it is repeated more than the degree.
fn passed_row(kv: &KnotVector, f: f64) -> Option<usize> {
    let (k, p) = (kv.knots(), kv.degree());
    // a clamped start has one knot more before the row's own
    let first = k.partition_point(|&x| x < f).max(1);
    let run = k.get(first..first + p)?;
    if p == 0 || first > kv.point_count() || run.iter().any(|&x| x != f) {
        return None;
    }
    Some(first - 1)
}

/// [`turn_iso`] for one control row `row` (points and weights) on the knots `kv`, laid out as
/// the `n` quarter arcs `arcs`, at `f` along `axis`.
fn turn_pcurve(
    circle: &Circle,
    row: &[([f64; 3], f64)],
    kv: &KnotVector,
    (arcs, n): (Arcs, usize),
    (axis, f): (ParamAxis, f64),
    over: Extent1d,
    tol: f64,
) -> Option<RowArc> {
    let (o, fx, sy) = (
        circle.frame().origin(),
        *circle.frame().x(),
        *circle.frame().y() * circle.sense().sign(),
    );
    let r = circle.radius().mm();
    let off = |p: [f64; 3]| {
        let d = Point3::new(p[0], p[1], p[2]) - o;
        ((d.length() - r).abs()).max(d.dot(*circle.frame().z()).abs())
    };
    let (&(p0, w0), &(p2, _)) = (row.first()?, row.get(2)?);
    // The row's first arc's ends stand on the circle: the cheap refusal for the rest.
    if !(off(p0) <= tol && off(p2) <= tol && w0 > 0.0) {
        return None;
    }
    let at = |p: [f64; 3]| {
        let d = Point3::new(p[0], p[1], p[2]) - o;
        fmath::atan2(d.dot(sy), d.dot(fx))
    };
    let t0 = at(p0);
    let first = fmath::atan2(fmath::sin(at(p2) - t0), fmath::cos(at(p2) - t0));
    let s = if first > 0.0 { 1.0 } else { -1.0 };
    let c = core::f64::consts::FRAC_1_SQRT_2;
    let (pts, ws): (Vec<[f64; 3]>, Vec<f64>) = (0..=2 * n)
        .map(|k| {
            let odd = k % 2 == 1;
            let t = t0 + s * FRAC_PI_4 * k as f64;
            let m = if odd { r / c } else { r };
            let p = o + (fx * fmath::cos(t) + sy * fmath::sin(t)) * m;
            ([p.x, p.y, p.z], if odd { w0 * c } else { w0 })
        })
        .unzip();
    let reference = NurbsCurve::new(kv.clone(), pts, Some(ws)).ok()?;
    let (rp, rw): (Vec<[f64; 3]>, Vec<f64>) = row.iter().copied().unzip();
    let iso = NurbsCurve::new(kv.clone(), rp, Some(rw)).ok()?;
    let off = scx_nurbs::deviation::distance(&iso, &reference).ok()?;
    if off > tol {
        return None;
    }
    // The angle along the row, `s (t - t0)`, from 0 to `n pi/2`: `t0` moved by whole turns so
    // that the interval's middle reads in the first turn, and both ends on the row.
    let phi = |t: f64, t0: f64| s * (t - t0);
    let mid = 0.5 * (over.min() + over.max());
    let t0 = t0 + s * TAU * (phi(mid, t0) / TAU).floor();
    let reach = FRAC_PI_2 * n as f64 + ON_ROW;
    if ![over.min(), over.max()]
        .iter()
        .all(|&t| (-ON_ROW..=reach).contains(&phi(t, t0)))
    {
        return None;
    }
    let past = [over.min(), over.max()]
        .iter()
        .map(|&t| (-phi(t, t0)).max(phi(t, t0) - FRAC_PI_2 * n as f64))
        .fold(0.0, f64::max);
    let (start, sense) = if s > 0.0 {
        (-t0, Sense::Forward)
    } else {
        (t0, Sense::Reversed)
    };
    let along = match axis {
        ParamAxis::U => AngleAxis::V,
        ParamAxis::V => AngleAxis::U,
    };
    let line = AngleLine2::new(arcs, along, start, sense, f, 0.0).ok()?;
    Some(RowArc {
        pcurve: Curve2::AngleLine(line),
        iso,
        angles: [t0, s * FRAC_PI_4],
        past,
        off,
    })
}

/// A circle's pcurve along a control row of a NURBS surface ([`conic_iso`], [`turn_iso`]), and
/// what its certificate read.
struct RowArc {
    pcurve: Curve2,
    /// The row.
    iso: NurbsCurve<3>,
    /// The angle of the row's first point on the circle, and from each of its points to the next
    /// (half an arc), the way the row runs.
    angles: [f64; 2],
    /// How far, in radians, the interval runs past the row's arcs (at most the slack the form
    /// allows).
    past: f64,
    /// How far, at most, the row stands from the circle's arcs at a common parameter
    /// ([`scx_nurbs::deviation::distance`]), read where the two lie.
    off: f64,
}

impl RowArc {
    /// How far the row stands from `circle` over `over` at most ([`circle_row_gap`]).
    fn gap(&self, circle: &Circle, over: Extent1d) -> Option<Length> {
        let off = self.off_circle(circle)?;
        let knots = self.iso.domain();
        let (s0, s1) = (knots.min(), knots.max());
        let made = gamma(64)
            * (1.0 + over.min().abs().max(over.max().abs()) + (s0.abs() + s1.abs()) / (s1 - s0));
        // the image and the circle each leave the arcs' end by at most the angle past it
        let radii = (off + 2.0 * self.past + made) * (1.0 + gamma(8));
        Some(Length::from_mm(circle.radius().mm() * radii))
    }

    /// The form as an iso curve's, and how far it stands from the circle of radius `r`: past the
    /// row's ends the image and the circle each go on by at most the angle past them.
    fn held(self, r: Length) -> Option<Iso> {
        let d = self.iso.domain();
        let apart = self.off + 2.0 * r.mm() * self.past;
        Iso::new(self.pcurve, apart, &self.iso, [d.min(), d.max()])
    }

    /// At most how far, in `circle`'s radii, the row stands from the circle's own standard-form
    /// arcs at a common parameter, but for the rounding of those arcs ([`circle_row_gap`]): both
    /// are read from the circle's centre and at weights whose first is one.
    fn off_circle(&self, circle: &Circle) -> Option<f64> {
        let frame = circle.frame();
        let (o, r) = (frame.origin(), circle.radius().mm());
        let (fx, sy) = (*frame.x(), *frame.y() * circle.sense().sign());
        let w0 = *self.iso.weights()?.first()?;
        let row = self.iso.points().iter();
        let row = row.map(|&p| ((Point3::from(p) - o) / r).to_array());
        let weights = self.iso.weights()?.iter().map(|w| w / w0);
        let [t0, step] = self.angles;
        let half = fmath::cos(step);
        let (own, own_weights) = (0..self.iso.points().len())
            .map(|k| {
                let t = t0 + step * k as f64;
                let w = if k % 2 == 1 { half } else { 1.0 };
                let p = (fx * fmath::cos(t) + sy * fmath::sin(t)) / w;
                (p.to_array(), w)
            })
            .unzip();
        let on = |points, weights| {
            NurbsCurve::new(self.iso.knot_vector().clone(), points, Some(weights)).ok()
        };
        let row = on(row.collect(), weights.collect())?;
        scx_nurbs::deviation::distance(&row, &on(own, own_weights)?).ok()
    }
}

/// Whether the iso curves at a fixed parameter along `axis` are one rational quadratic span
/// each, of three control points.
fn one_arc(surface: &NurbsSurface<3>, axis: ParamAxis) -> bool {
    let kv = surface.knot_vector(other(axis));
    kv.degree() == 2 && kv.point_count() == 3
}

/// [`conic_iso`] for the iso curve of the control row `(points, weights)` on the knots
/// `kv`, at `f` along `axis`.
fn arc_pcurve(
    circle: &Circle,
    (pts, w): (&[[f64; 3]; 3], &[f64; 3]),
    kv: &KnotVector,
    (axis, f): (ParamAxis, f64),
    over: Extent1d,
    tol: f64,
) -> Option<RowArc> {
    let [p0, _, p2] = *pts;
    let [w0, _, w2] = *w;
    let (s0, s1) = (kv.knots().first().copied()?, kv.knots().last().copied()?);
    if s0 >= s1 || kv.knots().len() != 6 || kv.degree() != 2 || (w2 / w0 - 1.0).abs() > 1e-9 {
        return None;
    }
    let (o, fx, sy) = (
        circle.frame().origin(),
        *circle.frame().x(),
        *circle.frame().y() * circle.sense().sign(),
    );
    // The arc's ends stand on the circle: the cheap refusal for the rest.
    let radius = circle.radius().mm();
    let off = |p: [f64; 3]| {
        let d = Point3::new(p[0], p[1], p[2]) - o;
        ((d.length() - radius).abs()).max(d.dot(*circle.frame().z()).abs())
    };
    if !(off(p0) <= tol && off(p2) <= tol) {
        return None;
    }
    let at = |p: [f64; 3]| {
        let d = Point3::new(p[0], p[1], p[2]) - o;
        fmath::atan2(d.dot(sy), d.dot(fx))
    };
    let (t0, t2) = (at(p0), at(p2));
    // The signed angle swept from the first end to the last, `(-pi, pi]`.
    let sweep = fmath::atan2(fmath::sin(t2 - t0), fmath::cos(t2 - t0));
    let extent = sweep.abs();
    if !(1e-6..PI - 1e-3).contains(&extent) {
        return None;
    }
    let mid = t0 + 0.5 * sweep;
    let half = fmath::cos(0.5 * extent);
    let r = circle.radius().mm();
    let on_circle = |t: f64, k: f64| -> [f64; 3] {
        let p = o + (fx * fmath::cos(t) + sy * fmath::sin(t)) * (r * k);
        [p.x, p.y, p.z]
    };
    // The circle's own standard-form arc over the iso's parameters, at the iso's weights.
    let iso = NurbsCurve::new(kv.clone(), pts.to_vec(), Some(w.to_vec())).ok()?;
    let reference = NurbsCurve::new(
        kv.clone(),
        vec![
            on_circle(t0, 1.0),
            on_circle(mid, 1.0 / half),
            on_circle(t2, 1.0),
        ],
        Some(vec![w0, w0 * half, w0]),
    )
    .ok()?;
    let off = scx_nurbs::deviation::distance(&iso, &reference).ok()?;
    if off > tol {
        return None;
    }
    // The angle's start: whole turns so the interval's middle is nearest the arc's.
    let at_mid = 0.5 * (over.min() + over.max());
    let mid = mid + TAU * ((at_mid - mid) / TAU).round();
    let slack = 1e-9;
    let half_extent = 0.5 * extent + slack;
    if (over.min() - mid).abs() > half_extent || (over.max() - mid).abs() > half_extent {
        return None;
    }
    // The quarter arc's span the same rate would give ([`Arcs::mobius`]).
    let past = [over.min(), over.max()]
        .iter()
        .map(|&t| (t - mid).abs() - 0.5 * extent)
        .fold(0.0, f64::max);
    let span = (s1 - s0) * fmath::tan(0.125 * PI) / fmath::tan(0.25 * extent);
    let arcs = Arcs::mobius(span).ok()?;
    // `psi = t - mid` running along the iso, or `mid - t` against it.
    let (start, sense) = if sweep > 0.0 {
        (-mid, Sense::Forward)
    } else {
        (mid, Sense::Reversed)
    };
    let along = match axis {
        ParamAxis::U => AngleAxis::V,
        ParamAxis::V => AngleAxis::U,
    };
    let line = AngleLine2::on_arc(arcs, 0.5 * (s0 + s1), along, start, sense, f).ok()?;
    Some(RowArc {
        pcurve: Curve2::AngleLine(line),
        iso,
        angles: [t0, 0.5 * sweep],
        past,
        off,
    })
}

/// The other parameter direction.
const fn other(axis: ParamAxis) -> ParamAxis {
    match axis {
        ParamAxis::U => ParamAxis::V,
        ParamAxis::V => ParamAxis::U,
    }
}

/// The work [`nurbs_iso`] may spend on finding an inner iso's parameter.
const ISO_BUDGET: u64 = 1_000_000;

/// [`nurbs_iso`] for the curve as it runs or reversed ([`NurbsCurve::reversed`], on the
/// negated parameter: an edge run against the row, a closed form turned to run along
/// `n_a x n_b`), the reversed curve's line run backwards.
fn iso_line(
    curve: &NurbsCurve<3>,
    surface: &NurbsSurface<3>,
    periodic: impl Fn(ParamAxis) -> bool + Copy,
    (start, known): (Point3, Option<Point2>),
    over: Extent1d,
    tol: f64,
) -> Option<Iso> {
    if let Some(pc) = nurbs_iso(curve, surface, periodic, (start, known), over, tol) {
        return Some(pc);
    }
    let back = Extent1d::new(-over.max(), -over.min())?;
    let held = [ParamAxis::U, ParamAxis::V].iter().any(|&a| {
        let d = surface.knot_vector(a).domain();
        d.min() <= back.min() && back.max() <= d.max()
    });
    if !held {
        return None;
    }
    let iso = nurbs_iso(
        &curve.reversed(),
        surface,
        periodic,
        (start, known),
        back,
        tol,
    )?;
    match iso.pc {
        Curve2::Line(l) => {
            let v = l.direction();
            Line2::new(l.origin(), Vec2::new(-v.x, -v.y))
                .ok()
                .map(|l| Iso {
                    pc: Curve2::Line(l),
                    apart: iso.apart,
                    rounding: iso.rounding,
                })
        }
        _ => None,
    }
}

/// The distance from `p` to the surface, in closed form; `None` for a NURBS surface.
fn distance(surface: &Surface, p: Point3) -> Option<f64> {
    let local = |a: Axes| {
        let d = p - a.o;
        let (x, y, h) = (d.dot(a.x), d.dot(a.y), d.dot(a.z));
        (fmath::hypot(x, y), h)
    };
    Some(match surface {
        Surface::Plane(s) => (p - s.frame().origin()).dot(*s.frame().z()).abs(),
        Surface::Cylinder(s) => {
            let (rho, _) = local(Axes::new(s.frame(), s.sense()));
            (rho - s.radius().mm()).abs()
        }
        Surface::Cone(s) => {
            let (rho, h) = local(Axes::new(s.frame(), s.sense()));
            cone_distance(s, rho, h)
        }
        Surface::Sphere(s) => ((p - s.frame().origin()).length() - s.radius().mm()).abs(),
        Surface::Torus(s) => {
            let (rho, h) = local(Axes::new(s.frame(), s.sense()));
            (fmath::hypot(rho - s.major().mm(), h) - s.minor().mm()).abs()
        }
        Surface::Nurbs(_) | Surface::Procedural(_) => return None,
    })
}

/// The distance from the point at radius `rho` and height `h` to the cone's nappe: in the
/// half-plane of `(rho, h)`, the nappe is the ray from the apex through `(r, 0)`.
fn cone_distance(c: &Cone, rho: f64, h: f64) -> f64 {
    let (r, k) = (c.radius().mm(), c.slope());
    let apex_h = -r / k;
    let (dr, dh) = (rho, h - apex_h);
    // The ray's direction, from the apex toward `(r, 0)`: `(k, 1)` when the apex is below
    // (`k > 0`), `(-k, -1)` when above.
    let n = fmath::hypot(k, 1.0);
    let (gr, gh) = (k.abs() / n, k.signum() / n);
    let along = dr * gr + dh * gh;
    if along > 0.0 {
        (dr * gh - dh * gr).abs()
    } else {
        fmath::hypot(dr, dh)
    }
}

/// The closed form for the pair, from the curve's sample points; `Ok(None)` where the pair
/// has none here.
fn closed_form(
    curve: &Curve,
    surface: &Surface,
    points: &[Point3; SAMPLES],
    over: Extent1d,
) -> Result<Option<Curve2>, PcurveError> {
    // Every angle direction here is a turn whose period is the domain's (the cylinder's
    // `2 pi r`, the others' 1) or the sphere's half turn (63 D13).
    let turn = |d: ParamDomain| d.period().map(Arcs::turn);
    Ok(match surface {
        Surface::Plane(s) => on_plane(curve, s),
        Surface::Cylinder(s) => {
            let axes = Axes::new(s.frame(), s.sense());
            let from_step = |phi: f64| s.from_step(Point2::new(phi, 0.0)).x;
            let u = s.domain().u;
            match curve {
                // A circle whose plane leans off square to the axis by more than its points'
                // rounding is no parallel: of radius `rho`, written in a plane leaning by the
                // angle `lean` (scx-ssi's plane section, PF2776), it stands within
                // `rho (1 - cos lean)` of a cylinder of its radius, but `rho sin lean` off the
                // parallel. Its pcurve is the plane's section of the cylinder, phased at the
                // circle's level point, whose lift is within `max(|r - rho|, |r - rho cos
                // lean|)` of the circle (`r` the cylinder's radius; see `section`); the
                // lifting check holds it to the gap it records.
                Curve::Circle(c) if leans(c, &axes, lift_rounding(curve, surface, points)) => {
                    let conic = Oblique::Circle(c);
                    turn(u).and_then(|a| section(conic, &axes, s.radius().mm(), over, a, u))
                }
                Curve::Circle(c) => {
                    turn(u).and_then(|a| parallel(c, &axes, over, a, u, |h, _| h, NEAR))
                }
                Curve::Ellipse(e) => {
                    let conic = Oblique::Ellipse(e);
                    turn(u).and_then(|a| section(conic, &axes, s.radius().mm(), over, a, u))
                }
                _ => ruling(curve, &axes, points, from_step, u),
            }
        }
        Surface::Cone(s) => {
            let axes = Axes::new(s.frame(), s.sense());
            let from_step = |phi: f64| s.from_step(Point2::new(phi, 0.0)).x;
            let u = s.domain().u;
            match curve {
                Curve::Circle(c) => {
                    turn(u).and_then(|a| parallel(c, &axes, over, a, u, |h, _| h, NEAR))
                }
                _ => ruling(curve, &axes, points, from_step, u),
            }
        }
        Surface::Sphere(s) => {
            let (Curve::Circle(c), Some(ua)) = (curve, turn(s.domain().u)) else {
                return Ok(None);
            };
            let axes = Axes::new(s.frame(), s.sense());
            let u = s.domain().u;
            let lat = |h: f64, rho: f64| s.from_step(Point2::new(0.0, fmath::atan2(h, rho))).y;
            match parallel(c, &axes, over, ua, u, lat, NEAR) {
                Some(pc) => Some(pc),
                None => sphere_meridian(c, &axes, over, (ua, u), NEAR, POLE_SLACK)?,
            }
        }
        Surface::Torus(s) => {
            let (u, v) = (s.domain().u, s.domain().v);
            let (Curve::Circle(c), Some(ua), Some(va)) = (curve, turn(u), turn(v)) else {
                return Ok(None);
            };
            let axes = Axes::new(s.frame(), s.sense());
            let major = s.major().mm();
            let tube = |h: f64, rho: f64| {
                in_window(
                    s.from_step(Point2::new(0.0, fmath::atan2(h, rho - major)))
                        .y,
                    v,
                )
            };
            parallel(c, &axes, over, ua, u, tube, NEAR)
                .or_else(|| tube_circle(c, &axes, major, over, (ua, u), (va, v), NEAR))
        }
        Surface::Nurbs(_) | Surface::Procedural(_) => None,
    })
}

/// The curve through the surface's chart ([`OnChart`]), for a curve on an analytic surface
/// with no other closed form: `Ok(None)` for a NURBS surface, and where the curve's angle
/// spans a band of [`BAND`] periods or more about the straight line between its ends' (the
/// branch rule `OnChart` lifts by, nearest to the band's centre line, is not sure there);
/// [`PcurveError::CrossesPole`] where the curve meets the axis (a pole, an apex) inside the
/// interval; [`PcurveError::NoClosedForm`] (as `None`) where it meets it at an end, where
/// the angle has no value. From [`WIDE`] periods on the band is certified within a bounded walk, and
/// `Ok(None)` too where that does not clear it.
///
/// The angle is unwrapped across `DENSE` samples, each step halved until it turns less than
/// an eighth of the period; the axis is found from the samples' distances to it, each local
/// least one near enough to reach the axis refined by golden section.
fn on_chart(
    curve: &Curve,
    surface: &Surface,
    over: Extent1d,
    tol: f64,
) -> Result<Option<Curve2>, PcurveError> {
    let Some(chart) = surface.chart() else {
        return Ok(None);
    };
    let axes = Axes::new(chart.frame(), chart.sense());
    let off_axis = |t: f64| {
        let (x, y, _) = axes.local(curve.point(t));
        fmath::hypot(x, y)
    };
    let (lo, hi) = (over.min(), over.max());
    let ts: [f64; DENSE] = core::array::from_fn(|i| match i {
        0 => lo,
        i if i == DENSE - 1 => hi,
        i => lo + (hi - lo) * (i as f64 / (DENSE - 1) as f64),
    });
    let points = ts.map(|t| curve.point(t));
    let axis = !matches!(surface, Surface::Plane(_) | Surface::Cylinder(_));
    if axis {
        if off_axis(lo) <= tol || off_axis(hi) <= tol {
            return Ok(None);
        }
        if let Some(at) = axis_crossing(&ts, &points, &axes, off_axis, tol) {
            return Err(PcurveError::CrossesPole { at });
        }
    }
    let periods = chart.periods();
    let windows = [surface.domain().u, surface.domain().v];
    let first = chart.inverse(points[0]);
    let mut start = [first.x, first.y];
    for ((s, w), p) in start.iter_mut().zip(windows).zip(periods) {
        if p.is_some() {
            *s = in_window(*s, w);
        }
    }
    let walk = walk_samples(
        &chart,
        curve,
        periods,
        (lo, start),
        ts.iter().copied().zip(points).skip(1),
    );
    let end = walk.last().map_or(start, |w| w.1);
    // The reference line: the chord between the lifted ends, moved to the middle of the
    // band the curve's lifted values span about it. The nearest lift is the curve's own
    // while the band's half-width is under half a period, which `certify` proves: a curve that
    // goes half way round and back, as two equal bars' section does, has its exact pcurve.
    let mut reference = [start, end];
    let mut wide = false;
    for (k, p) in periods.iter().enumerate() {
        let Some(p) = *p else { continue };
        let (a, b) = (coord(start, k), coord(end, k));
        let (low, high) = walk
            .iter()
            .fold((0.0_f64, 0.0_f64), |(low, high), &(t, at)| {
                let d = coord(at, k) - (a + (b - a) * ((t - lo) / (hi - lo)));
                (low.min(d), high.max(d))
            });
        if high - low >= BAND * p {
            return Ok(None);
        }
        wide |= high - low >= WIDE * p;
        let mid = 0.5 * (low + high);
        for r in &mut reference {
            if let Some(c) = r.get_mut(k) {
                *c += mid;
            }
        }
    }
    let [r0, r1] = reference.map(|r| Point2::new(r[0], r[1]));
    let Ok(pc) = OnChart::new(curve.clone(), chart, over, [r0, r1]) else {
        return Ok(None);
    };
    // perf: a wide band's walk, uncharged, is bounded before it starts.
    // perf: where the fit is short the exact form costs more: bars of radius 5 take twice the work,
    // two unlike cylinders under Sample 1.14 to 1.28 times (under Prove a quarter to a thirteenth).
    let most = if wide {
        let Some(most) = Most::whole(curve, over) else {
            return Ok(None);
        };
        most
    } else {
        Most::EachSpan
    };
    match certify(curve, &pc, &axes, over, tol, axis, periods, most) {
        Ok(Verdict::Clear) => Ok(Some(Curve2::from(pc))),
        Ok(Verdict::Band | Verdict::Spent) => Ok(None),
        // A wide band not proved gives no exact form, as one proved too wide.
        Err(PcurveError::Undecided {
            check: Check::Band, ..
        }) if wide => Ok(None),
        Err(e) => Err(e),
    }
}

pub(crate) fn coord(at: [f64; 2], k: usize) -> f64 {
    at.get(k).copied().unwrap_or(f64::NAN)
}

/// Every coordinate (unwrapped where periodic) at each parameter the walk visits: from
/// `first`, through each of `samples` (a parameter and its point, in order) by [`step`]. A
/// spline's knots inside the span are visited too (PF1732): a step of many knot spans may
/// turn by nearly a whole period and look like a short step back (a helix of 220 turns over
/// 64 samples: steps of 7/8 of a turn read as -1/8), where its knot spans each turn as little
/// as the spline's own pieces do.
pub(crate) fn walk_samples(
    chart: &Chart,
    curve: &Curve,
    periods: [Option<f64>; 2],
    first: (f64, [f64; 2]),
    samples: impl Iterator<Item = (f64, Point3)>,
) -> Vec<(f64, [f64; 2])> {
    let (lo, start) = first;
    let mut walk: Vec<(f64, [f64; 2])> = vec![first];
    let knots = match curve {
        Curve::Nurbs(n) if periods.iter().any(Option::is_some) => n.knots(),
        _ => &[],
    };
    let mut inner = knots.iter().copied().filter(|&k| lo < k).peekable();
    for (t, p) in samples {
        while let Some(k) = inner.next_if(|&k| k < t) {
            let (t0, at0) = walk.last().copied().unwrap_or((lo, start));
            if k > t0 {
                step(
                    chart,
                    curve,
                    periods,
                    (t0, at0),
                    (k, curve.point(k)),
                    0,
                    &mut walk,
                );
            }
        }
        let (t0, at0) = walk.last().copied().unwrap_or((lo, start));
        step(chart, curve, periods, (t0, at0), (t, p), 0, &mut walk);
    }
    walk
}

/// Walk from `(t0, at0)` to the parameter `t1` (its point `p1`): push `t1`'s coordinates,
/// each periodic one the period's copy nearest the previous, halving the step (to a depth of
/// `MAX_HALVINGS`) while a periodic one turns by an eighth of its period or more.
pub(crate) fn step(
    chart: &Chart,
    curve: &Curve,
    periods: [Option<f64>; 2],
    (t0, at0): (f64, [f64; 2]),
    (t1, p1): (f64, Point3),
    depth: usize,
    walk: &mut Vec<(f64, [f64; 2])>,
) {
    let raw = chart.inverse(p1);
    let mut at1 = [raw.x, raw.y];
    let mut fast = false;
    for ((a1, &a0), p) in at1.iter_mut().zip(&at0).zip(periods) {
        let Some(p) = p else { continue };
        let d = *a1 - a0;
        let d = d - p * (d / p).round();
        *a1 = a0 + d;
        fast |= d.abs() >= 0.125 * p;
    }
    let mid = 0.5 * (t0 + t1);
    if fast && depth < MAX_HALVINGS && t0 < mid && mid < t1 {
        step(
            chart,
            curve,
            periods,
            (t0, at0),
            (mid, curve.point(mid)),
            depth + 1,
            walk,
        );
        let m = walk.last().copied().unwrap_or((t0, at0));
        step(chart, curve, periods, m, (t1, p1), depth + 1, walk);
        return;
    }
    walk.push((t1, at1));
}

/// The parameter inside the interval where the curve meets the surface's axis, within
/// `tol`: each sample nearer the axis than both its neighbours and than the chord between
/// them (so the curve might reach the axis between them) is refined by golden section.
pub(crate) fn axis_crossing(
    ts: &[f64; DENSE],
    points: &[Point3; DENSE],
    axes: &Axes,
    off_axis: impl Fn(f64) -> f64,
    tol: f64,
) -> Option<f64> {
    let rho = points.map(|p| {
        let (x, y, _) = axes.local(p);
        fmath::hypot(x, y)
    });
    for i in 1..DENSE - 1 {
        let (Some(&[r0, r1, r2]), Some(&[t0, _, t2]), Some(&[p0, _, p2])) = (
            rho.get(i - 1..=i + 1)
                .and_then(|s| <&[f64; 3]>::try_from(s).ok()),
            ts.get(i - 1..=i + 1)
                .and_then(|s| <&[f64; 3]>::try_from(s).ok()),
            points
                .get(i - 1..=i + 1)
                .and_then(|s| <&[Point3; 3]>::try_from(s).ok()),
        ) else {
            continue;
        };
        if r1 > r0 || r1 > r2 || r1 > (p2 - p0).length() {
            continue;
        }
        let (at, r) = golden_min(&off_axis, t0, t2);
        if r <= tol {
            return Some(at);
        }
    }
    None
}

/// The least of `f` over `[a, b]` by golden section, `(t, f(t))`, for `f` with one local
/// least there.
pub(crate) fn golden_min(f: &impl Fn(f64) -> f64, mut a: f64, mut b: f64) -> (f64, f64) {
    const G: f64 = 0.618_033_988_749_894_8;
    let mut c = b - G * (b - a);
    let mut d = a + G * (b - a);
    let (mut fc, mut fd) = (f(c), f(d));
    for _ in 0..GOLDEN_STEPS {
        if !(a < c && c < d && d < b) {
            break;
        }
        if fc <= fd {
            (b, d, fd) = (d, c, fc);
            c = b - G * (b - a);
            fc = f(c);
        } else {
            (a, c, fc) = (c, d, fd);
            d = a + G * (b - a);
            fd = f(d);
        }
    }
    if fc <= fd { (c, fc) } else { (d, fd) }
}

/// The circle's angle in the plane of the orthonormal `e1` and `e2`: `(alpha, s)` with the
/// circle's radial direction at `t` equal to `cos(alpha + s t) e1 + sin(alpha + s t) e2`
/// (for a circle in that plane), `s` [`Sense::Forward`] for `+1`.
///
/// The circle runs `cos t Fx + sigma sin t Fy` with `Fy = Fz x Fx`; with `Fz = ±(e1 x e2)`,
/// `Fy` is `Fx` turned a quarter forward or back in the plane, so `s` is the sign of
/// `sigma (Fz . (e1 x e2))`.
fn in_plane(c: &Circle, e1: Vec3, e2: Vec3) -> (f64, Sense) {
    let fx = *c.frame().x();
    let alpha = fmath::atan2(fx.dot(e2), fx.dot(e1));
    let with = c.frame().z().dot(e1.cross(e2)) >= 0.0;
    let s = match (with, c.sense()) {
        (true, Sense::Forward) | (false, Sense::Reversed) => Sense::Forward,
        _ => Sense::Reversed,
    };
    (alpha, s)
}

/// Whether circle `c`'s plane leans off square to the axis by more than `rounding` over its
/// radius: its far side then stands more than `rounding` off the parallel through its centre.
fn leans(c: &Circle, axes: &Axes, rounding: f64) -> bool {
    c.frame().z().cross(axes.z).length() * c.radius().mm() > rounding
}

/// `start` moved by whole turns so the coordinate `arcs.parameter(start + s t0)` at the
/// interval's start lies in the window (07 §3 rule 5); unchanged for a direction that is
/// not periodic.
fn place(start: f64, s: Sense, t0: f64, arcs: Arcs, window: ParamDomain) -> f64 {
    let ParamDomain::Periodic { period, base, .. } = window else {
        return start;
    };
    let at = |a: f64| arcs.parameter(a + s.sign() * t0);
    let u0 = at(start);
    let a = start + ((in_window(u0, window) - u0) / period).round() * TAU;
    // How far the coordinate at `t0` is outside the half-open window (the top itself a
    // least step outside). At the seam the rounded parameter can be just outside on either
    // side; the turn nearest the window is kept.
    let outside = |a: f64| {
        let u = at(a);
        if (base..base + period).contains(&u) {
            0.0
        } else {
            (base - u).max(u - (base + period)).max(f64::MIN_POSITIVE)
        }
    };
    [a, a + TAU, a - TAU]
        .into_iter()
        .min_by(|x, y| outside(*x).total_cmp(&outside(*y)))
        .unwrap_or(a)
}

/// Whether the parallel of the cone `s` at `v`, read of the circle `c`, is a circle of its one nappe: its
/// radius is above what it rounds by, from its own two terms and from the circle's radius and place.
/// At the apex and past it the nearest point of the cone is the apex, not that parallel
/// ([`crate::Cone::closest`]).
fn on_nappe(s: &Cone, c: &Circle, v: f64) -> bool {
    let (r, along) = (s.radius().mm(), s.slope() * v);
    let size = c.radius().mm() + (c.frame().origin() - s.frame().origin()).length();
    r + along > gamma(64) * (r.abs() + along.abs() + size)
}

/// A circle about the axis (a parallel): `u` the arc parameter of the azimuth, `v` fixed at
/// `v_of(h, rho)` for the circle's height `h` along the axis and its radius `rho`. `None`
/// when the circle's axis or centre is not within `near` of the surface's axis (`NEAR`, or
/// a reach as [`near_form`] gives it).
fn parallel(
    c: &Circle,
    axes: &Axes,
    over: Extent1d,
    arcs: Arcs,
    window: ParamDomain,
    v_of: impl Fn(f64, f64) -> f64,
    near: f64,
) -> Option<Curve2> {
    let rho = c.radius().mm();
    let d = c.frame().origin() - axes.o;
    let h = d.dot(axes.z);
    let off_axis = (d - axes.z * h).length();
    if c.frame().z().cross(axes.z).length() > near || off_axis > near * rho {
        return None;
    }
    let (alpha, s) = in_plane(c, axes.x, axes.y);
    let start = place(alpha, s, over.min(), arcs, window);
    let line = AngleLine2::new(arcs, AngleAxis::U, start, s, v_of(h, rho), 0.0).ok()?;
    Some(Curve2::AngleLine(line))
}

/// A circle or line on a procedural revolution in closed form (row PF1135); `None` for
/// any other curve or surface, and where the curve is not of these. The caller's lifting
/// check decides.
///
/// - A circle about the axis (a rim) is a [`parallel`] at the generator's `v` that turns to
///   it: an [`AngleLine2`] in `u`, whose arc map is the revolution's turn parameter, so one
///   pcurve covers any part of the turn (no quarter-arc pieces). The angle is measured from
///   the radial direction of the generator's point at that `v`, where `u` is 0 (a skew
///   generator's points start at different azimuths).
/// - A line on a revolution of a line (a hyperboloid's or cone's ruling, the generator
///   turned) is a [`Line2`] at fixed `u`, `v` affine in `t`: [`turned_generator`].
fn on_revolution(
    curve: &Curve,
    s: &Procedural,
    points: &[Point3; SAMPLES],
    over: Extent1d,
    tol: f64,
) -> Option<Curve2> {
    let Definition::Revolution(r) = s.definition() else {
        return None;
    };
    let window = s.domain().u;
    match curve {
        Curve::Circle(c) => {
            let (o, z) = (r.origin(), r.axis().as_vec());
            let h = (c.frame().origin() - o).dot(z);
            let rho = c.radius().mm();
            let held = |v: f64| {
                // The generator's point at `v` is the surface's at `u = 0`.
                let w = s.point(Point2::new(0.0, v)) - o;
                let rg = w - z * w.dot(z);
                if (w.dot(z) - h).abs() > tol || (rg.length() - rho).abs() > tol {
                    return None;
                }
                let x = rg.normalized()?.as_vec();
                let axes = Axes {
                    o,
                    x,
                    y: z.cross(x),
                    z,
                };
                parallel(c, &axes, over, TURN, window, |_, _| v, NEAR)
            };
            let ends = [r.range().min(), r.range().max()];
            ends.into_iter()
                .find_map(held)
                .or_else(|| rim_params(r, h, rho).into_iter().find_map(held))
        }
        Curve::Line(l) => turned_generator(l, r, points, window),
        _ => None,
    }
}

/// The pcurves a copy of a revolution's own generator may have (row PF1135): the generator
/// turned to the fixed `u` of the angle that takes it onto the curve, `v` the generator's
/// parameter. The caller's lifting check decides among them.
///
/// - A NURBS curve on a NURBS generator: `v` affine in `t`, the curve's own parameter, or
///   the curve's interval run over the generator's range either way (a seam written over
///   its own domain). The angle is the azimuth from the generator's point to the curve's
///   at the middle of the interval.
/// - A circle or ellipse on a conic generator: `v` the turn parameter of the generator's
///   angle `start + s t` (an [`AngleLine2`] along `v`), the angle that turns the
///   generator's plane onto the curve's (or the half turn more), and `start` and `s` read
///   from the curve's points turned back onto the generator. Of the angle's turns the one
///   whose `v` lies in the generator's range is kept, so a copy past the range is not
///   taken for one inside it.
/// - A hyperbola on its revolved spline of rational quadratic pieces ([`Boosts`]): `v` the
///   spline's parameter of the hyperbola's own `t` (a [`BoostLine2`]), either sense.
///
/// `own` reads a circle's or an ellipse's angle about its own centre, the generator's turned onto
/// its plane: the same line for a copy on the surface, and for one moved off it by a hair (a copy
/// slid along the axis, PF8463) the row at one angle with it, no point farther from it than the
/// centres are apart. About the generator's centre such a copy's angle is out by up to the move.
fn meridians(curve: &Curve, s: &Procedural, over: Extent1d, own: bool) -> [Option<Curve2>; 3] {
    let mut out = [None, None, None];
    let Definition::Revolution(r) = s.definition() else {
        return out;
    };
    let (o, z) = (r.origin(), r.axis().as_vec());
    let radial = |w: Vec3| w - z * w.dot(z);
    let azimuth = |a: Vec3, b: Vec3| fmath::atan2(z.dot(a.cross(b)), a.dot(b));
    let window = s.domain();
    let range = r.range();
    let (t0, t1) = (over.min(), over.max());
    // A `v` in the generator's range (to rounding): past it the closed form runs on, and a
    // point there may be the turned copy of one inside.
    let reach = 1e-9 * (range.max() - range.min());
    let inside = |v: f64| (range.min() - reach..=range.max() + reach).contains(&v);
    match (curve, r.generator()) {
        (Curve::Nurbs(_) | Curve::Parabola(_), Generator::Nurbs(_)) => {
            let tm = 0.5 * (t0 + t1);
            let maps = [
                (t0, t1),
                (range.min(), range.max()),
                (range.max(), range.min()),
            ];
            for (slot, (v0, v1)) in out.iter_mut().zip(maps) {
                let rate = (v1 - v0) / (t1 - t0);
                if !(inside(v0) && inside(v1)) {
                    continue;
                }
                let g = radial(s.point(Point2::new(0.0, v0 + rate * (tm - t0))) - o);
                let p = radial(curve.point(tm) - o);
                if g.normalized().is_none() || p.normalized().is_none() {
                    continue;
                }
                let u = in_window(TURN.parameter(azimuth(g, p)), window.u);
                *slot = Line2::new(Point2::new(u, v0 - rate * t0), Vec2::new(0.0, rate))
                    .ok()
                    .map(Curve2::Line);
            }
        }
        // A hyperbola on its own revolved spline (`Boosts::spline`, the pin's
        // `hyperbola_spline`): `v` the spline's parameter of the hyperbola's own `t`, either
        // way (a copy written with its `y` the other way runs `t` backwards), a
        // [`BoostLine2`] at the `u` that turns the spline's point onto the curve's.
        (Curve::Hyperbola(_), Generator::Nurbs(n)) => {
            let Some(boosts) = Boosts::of_spline(&n) else {
                return out;
            };
            let tm = 0.5 * (t0 + t1);
            for (slot, sense) in out.iter_mut().zip([Sense::Forward, Sense::Reversed]) {
                let tau = |t: f64| sense.sign() * t;
                let (v0, v1) = (boosts.parameter(tau(t0)), boosts.parameter(tau(t1)));
                if !(inside(v0) && inside(v1)) {
                    continue;
                }
                let g = radial(s.point(Point2::new(0.0, boosts.parameter(tau(tm)))) - o);
                let p = radial(curve.point(tm) - o);
                if g.normalized().is_none() || p.normalized().is_none() {
                    continue;
                }
                let u = in_window(TURN.parameter(azimuth(g, p)), window.u);
                *slot = BoostLine2::new(boosts, AngleAxis::V, 0.0, sense, u, 0.0)
                    .ok()
                    .map(Curve2::BoostLine);
            }
        }
        // A circle or an ellipse on the revolution of its own NURBS form (row PF1180:
        // `Curve::nurbs_form`, the quarter arcs of a turn at the form's arc parameter, as
        // `scx_make`'s turned spindle arc is built): `v` the form's parameter of the
        // curve's own angle (an [`AngleLine2`] along `v` on the form's arcs, the turn whose
        // `v` at the interval's middle is nearest the range), at the `u` that turns the
        // generator's point onto the curve's. A form at another parameter (rescaled, or of
        // a curve with another frame) fails the caller's lifting check.
        (Curve::Circle(_) | Curve::Ellipse(_), Generator::Nurbs(n)) => {
            if n.degree() != 2 || n.weights().is_none() {
                return out;
            }
            let Ok(form) = curve.nurbs_form(over) else {
                return out;
            };
            let scx_curve::nurbs_form::FormMap::Arcs(arcs) = form.map else {
                return out;
            };
            let tm = 0.5 * (t0 + t1);
            let mid = 0.5 * (range.min() + range.max());
            let start = -TAU * ((arcs.parameter(tm) - mid) / arcs.length()).round();
            let v = |t: f64| arcs.parameter(start + t);
            if !(inside(v(t0)) && inside(v(t1))) {
                return out;
            }
            let g = radial(s.point(Point2::new(0.0, v(tm))) - o);
            let p = radial(curve.point(tm) - o);
            if g.normalized().is_none() || p.normalized().is_none() {
                return out;
            }
            let u = in_window(TURN.parameter(azimuth(g, p)), window.u);
            out[0] = AngleLine2::new(arcs, AngleAxis::V, start, Sense::Forward, u, 0.0)
                .ok()
                .map(Curve2::AngleLine);
        }
        (Curve::Circle(_) | Curve::Ellipse(_), Generator::Conic { origin, a, b }) => {
            let (oe, ae, be) = match curve {
                Curve::Circle(c) => {
                    let (f, rr) = (c.frame(), c.radius().mm());
                    (
                        f.origin(),
                        f.x().as_vec() * rr,
                        f.y().as_vec() * (rr * c.sense().sign()),
                    )
                }
                Curve::Ellipse(e) => {
                    let f = e.frame();
                    (
                        f.origin(),
                        f.x().as_vec() * e.semi_x().mm(),
                        f.y().as_vec() * (e.semi_y().mm() * e.sense().sign()),
                    )
                }
                _ => return out,
            };
            let (ng, ne) = (radial(a.cross(b)), radial(ae.cross(be)));
            if ng.normalized().is_none() || ne.normalized().is_none() {
                return out;
            }
            // The generator's angle of a point: `q - origin = a cos + b sin`, by the normal
            // equations (`a` and `b` need not be square).
            let (aa, ab, bb) = (a.dot(a), a.dot(b), b.dot(b));
            let det = aa * bb - ab * ab;
            if det.abs() <= f64::EPSILON * aa * bb {
                return out;
            }
            let angle = |q: Point3, about: Point3| {
                let w = q - about;
                let (wa, wb) = (w.dot(a), w.dot(b));
                fmath::atan2((aa * wb - ab * wa) / det, (bb * wa - ab * wb) / det)
            };
            let edge = |t: f64| oe + ae * fmath::cos(t) + be * fmath::sin(t);
            let phi = azimuth(ng, ne);
            // A quarter of the interval at most (a whole turn's middle is ambiguous).
            let tq = t0 + 0.25 * (t1 - t0).min(PI);
            for (slot, phi) in out.iter_mut().zip([phi, phi + PI]) {
                let u = in_window(TURN.parameter(phi), window.u);
                let (c, sn) = TURN.trig::<0>(u, Approach::Above).value;
                let back = |p: Point3| {
                    let w = p - o;
                    let rw = radial(w);
                    o + w + rw * (c - 1.0) - z.cross(rw) * sn
                };
                let about = if own { back(oe) } else { origin };
                let [th0, thq] = [t0, tq].map(|t| angle(back(edge(t)), about));
                let d = (thq - th0 + PI).rem_euclid(TAU) - PI;
                let sense = if d >= 0.0 {
                    Sense::Forward
                } else {
                    Sense::Reversed
                };
                let start = th0 - sense.sign() * t0;
                // The turn of the angle whose `v` at the interval's middle is nearest the
                // range (the turn parameter grows by one a turn).
                let vm = TURN.parameter(start + sense.sign() * 0.5 * (t0 + t1));
                let mid = 0.5 * (range.min() + range.max());
                let start = start - (vm - mid).round() * TAU;
                let v = |t: f64| TURN.parameter(start + sense.sign() * t);
                if !(inside(v(t0)) && inside(v(t1))) {
                    continue;
                }
                *slot = AngleLine2::new(TURN, AngleAxis::V, start, sense, u, 0.0)
                    .ok()
                    .map(Curve2::AngleLine);
            }
        }
        _ => {}
    }
    out
}

/// The pcurves a circle or an ellipse may have on a sweep's end rims (row PF1685): the rim
/// at each end `u` of the motion is the conic generator carried there, `S(u, v) = M(u)(o +
/// a cos + b sin)` at the generator's turn parameter `v`. Read back from the surface's own
/// points at the angles `0`, `pi / 2` and `pi` (exact for the rigid motion of a screw), its
/// angle of a curve point gives `v` as an [`AngleLine2`] along `v` at that `u`, as
/// [`meridians`] gives a revolution's conic generator. Of the angle's turns the one whose
/// `v` at the interval's middle is nearest the range is kept. The caller's lifting check
/// decides; a motion with a law that bends the rim off a conic fails it.
fn sweep_rims(curve: &Curve, s: &Procedural, over: Extent1d) -> [Option<Curve2>; 2] {
    let mut out = [None, None];
    let Definition::Sweep(w) = s.definition() else {
        return out;
    };
    if !matches!(curve, Curve::Circle(_) | Curve::Ellipse(_))
        || !matches!(w.generator(), Generator::Conic { .. })
    {
        return out;
    }
    let ParamDomain::Bounded(window) = s.domain().u else {
        return out;
    };
    for (slot, u) in out.iter_mut().zip([window.min(), window.max()]) {
        let at = |phi: f64| s.point(Point2::new(u, TURN.parameter(phi)));
        *slot = conic_copy(curve, over, w.range(), at, AngleAxis::V, u);
    }
    out
}

/// The pcurves a circle or an ellipse may have on an extrusion's end rims: the conic
/// generator at each end `v` of the extrusion, `S(u, v) = o + a cos + b sin + v along` at the
/// generator's turn parameter `u`. As [`sweep_rims`], with the roles of `u` and `v` swapped:
/// an [`AngleLine2`] along `u` at that `v`. The caller's lifting check decides.
fn extrusion_rims(curve: &Curve, s: &Procedural, over: Extent1d) -> [Option<Curve2>; 2] {
    let mut out = [None, None];
    let Definition::Extrusion(e) = s.definition() else {
        return out;
    };
    if !matches!(curve, Curve::Circle(_) | Curve::Ellipse(_))
        || !matches!(e.generator(), Generator::Conic { .. })
    {
        return out;
    }
    let window = e.v_range();
    for (slot, v) in out.iter_mut().zip([window.min(), window.max()]) {
        let at = |phi: f64| s.point(Point2::new(TURN.parameter(phi), v));
        *slot = conic_copy(curve, over, e.range(), at, AngleAxis::U, v);
    }
    out
}

/// The pcurve of a line along an extrusion of a conic generator (a ruling: a vertex's path
/// beside a conic edge slid out of its plane, `scx_make::sweep_selected`): `u` fixed at the
/// generator's turn parameter of the line's foot on the conic's plane (taken along the
/// extrusion), `v` affine in the line's parameter. Of the angle's turns in the generator's
/// range the one fewest whole turns from `atan2`'s is kept. `None` for any other pair, a line not along the extrusion, or
/// a foot outside the range; the caller's lifting check decides.
fn extrusion_ruling(curve: &Curve, s: &Procedural, over: Extent1d) -> Option<Curve2> {
    let (Curve::Line(l), Definition::Extrusion(e)) = (curve, s.definition()) else {
        return None;
    };
    let Generator::Conic { origin, a, b } = e.generator() else {
        return None;
    };
    let along = e.along();
    let n = a.cross(b);
    let rate = n.dot(along);
    if !(rate.is_finite() && rate != 0.0) {
        return None;
    }
    let (t0, t1) = (over.min(), over.max());
    let v_at = |t: f64| n.dot(l.point(t) - origin) / rate;
    let slope = (v_at(t1) - v_at(t0)) / (t1 - t0);
    if !(slope.is_finite() && slope != 0.0) {
        return None;
    }
    // The foot on the conic's plane, and its angle on the conic.
    let tm = 0.5 * (t0 + t1);
    let d = l.point(tm) - along * v_at(tm) - origin;
    let (aa, ab, bb) = (a.dot(a), a.dot(b), b.dot(b));
    let det = aa * bb - ab * ab;
    if det.is_nan() || det.abs() <= f64::EPSILON * aa * bb {
        return None;
    }
    let (da, db) = (d.dot(a), d.dot(b));
    let phi = fmath::atan2((aa * db - ab * da) / det, (bb * da - ab * db) / det);
    let range = e.range();
    let reach = 1e-9 * (range.max() - range.min());
    // The turn copy `u0 + j` in the range nearest the angle's own (`j = 0`, else the
    // fewest whole turns, `-1` before `+1`): a range may lie any number of turns from
    // `atan2`'s (an ellipse edge's interval past `2 pi`, row PF2974).
    let u0 = TURN.parameter(phi);
    let lo = (range.min() - reach - u0).ceil();
    let hi = (range.max() + reach - u0).floor();
    if !lo.partial_cmp(&hi).is_some_and(core::cmp::Ordering::is_le) {
        return None;
    }
    let u = u0 + if hi < 0.0 { hi } else { lo.max(0.0) };
    Line2::new(Point2::new(u, v_at(t0) - slope * t0), Vec2::new(0.0, slope))
        .ok()
        .map(Curve2::Line)
}

/// The [`AngleLine2`] along `axis`, at `other` across it, of a circle or an ellipse over
/// `over` that is a copy of a conic generator whose point at the angle `phi` is `at(phi)`,
/// its turn parameter in `range`: the conic is read back from its points at the angles `0`,
/// `pi / 2` and `pi`, and a curve point's angle on it gives the turn parameter. A circle's
/// or an ellipse's points are read carried by the offset of the conic's centre from the
/// curve's: one map for the whole curve, so pieces of it split at a vertex end at one uv
/// there, as the pin's pieces of one trim curve do (PF4544); a circle's image then stands
/// off it by at most the centres' offset plus the radii's difference. Of the angle's turns the one whose parameter at the interval's middle is nearest the range is
/// kept; `None` where the conic is degenerate or the curve's ends fall outside the range.
fn conic_copy(
    curve: &Curve,
    over: Extent1d,
    range: Extent1d,
    at: impl Fn(f64) -> Point3,
    axis: AngleAxis,
    other: f64,
) -> Option<Curve2> {
    let reach = 1e-9 * (range.max() - range.min());
    let inside = |v: f64| (range.min() - reach..=range.max() + reach).contains(&v);
    let (t0, t1) = (over.min(), over.max());
    let tm = 0.5 * (t0 + t1);
    // A quarter of the interval at most (a whole turn's middle is ambiguous).
    let tq = t0 + 0.25 * (t1 - t0).min(PI);
    let (p0, p1, p2) = (at(0.0), at(FRAC_PI_2), at(PI));
    let origin = p0 + (p2 - p0) * 0.5;
    let (a, b) = (p0 - origin, p1 - origin);
    let (aa, ab, bb) = (a.dot(a), a.dot(b), b.dot(b));
    let det = aa * bb - ab * ab;
    if det.is_nan() || det.abs() <= f64::EPSILON * aa * bb {
        return None;
    }
    let angle = |q: Point3| {
        let d = q - origin;
        let (da, db) = (d.dot(a), d.dot(b));
        fmath::atan2((aa * db - ab * da) / det, (bb * da - ab * db) / det)
    };
    // A curve with no centre is read where its points stand.
    let shift = match curve {
        Curve::Circle(c) => origin - c.frame().origin(),
        Curve::Ellipse(e) => origin - e.frame().origin(),
        _ => Vec3::ZERO,
    };
    let read = |t: f64| angle(curve.point(t) + shift);
    let (th0, thq) = (read(t0), read(tq));
    let d = (thq - th0 + PI).rem_euclid(TAU) - PI;
    let sense = if d >= 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    let start = th0 - sense.sign() * t0;
    let vm = TURN.parameter(start + sense.sign() * tm);
    let mid = 0.5 * (range.min() + range.max());
    let start = start - (vm - mid).round() * TAU;
    let v = |t: f64| TURN.parameter(start + sense.sign() * t);
    if !(inside(v(t0)) && inside(v(t1))) {
        return None;
    }
    AngleLine2::new(TURN, axis, start, sense, other, 0.0)
        .ok()
        .map(Curve2::AngleLine)
}

/// The generator parameters inside its range that a rim at height `h` and radius `rho` about the
/// axis may be at (a rim cut across the face; the range's own ends, a revolved sheet's rims, are
/// the caller's). For a line generator the exact roots: the height's root for a generator steeper
/// than it is wide, else the radius's two roots. For a NURBS generator of any degree the nearest
/// point to the rim's place in the generator's half-plane ([`half_plane_foot`], row PF12005): the
/// height's root is lost or loose where the rim is at the top or bottom of a section, as where the
/// tips of an elliptic groove stand on the bar's wall. A generator in no half-plane of the axis (a
/// skew one) has the height's roots instead, in closed form for degree 2 at most, span by span
/// ([`span_heights`]). For a conic generator `g + a cos t + b sin
/// t` (its `v` the turn parameter of `t`) the height's roots, `A cos t + B sin t = C`, each
/// at the turns that fall in the range (row PF4749: a spindle torus's apple, its rim at the
/// top of its tube, where the two roots meet). The caller checks each candidate's point.
fn rim_params(r: &Revolution, h: f64, rho: f64) -> Vec<f64> {
    let range = r.range();
    let mut out = Vec::new();
    let (o, z) = (r.origin(), r.axis().as_vec());
    let (g, d) = match r.generator() {
        Generator::Line {
            origin: g,
            direction: d,
        } => (g, d),
        Generator::Nurbs(n) => {
            match half_plane_foot(r, &n, [rho, h]) {
                Some(v) => out.push(v),
                None => out.extend(span_heights(&n, h + o.to_vec().dot(z), z)),
            }
            return out;
        }
        Generator::Conic { origin, a, b } => {
            out.extend(conic_heights(range, (origin - o, a, b), h, z));
            return out;
        }
        Generator::Meridian { .. } => return out,
    };
    let w0 = g - o;
    let (dz, dr) = (d.dot(z), d - z * d.dot(z));
    if dr.length() <= dz.abs() {
        out.push((h - w0.dot(z)) / dz);
    } else {
        // |r0 + dr v|^2 = rho^2.
        let r0 = w0 - z * w0.dot(z);
        let (a, b, c) = (
            dr.length_squared(),
            r0.dot(dr),
            r0.length_squared() - rho * rho,
        );
        let disc = b * b - a * c;
        if disc >= 0.0 {
            let q = disc.sqrt();
            out.extend([(-b - q) / a, (-b + q) / a]);
        }
    }
    out
}

/// The parameter in `r`'s range where its generator `n` comes nearest the place at radius `rho` and
/// height `h` in its own half-plane of the axis; `None` for a generator that leaves that half-plane
/// by more than its rounding, and where the search ends without a foot.
// perf: one certified foot on a curve per rim inside the range, a few microseconds, in place of a
// fitted pcurve and its gap search.
fn half_plane_foot(r: &Revolution, n: &Arc<NurbsCurve<3>>, [rho, h]: [f64; 2]) -> Option<f64> {
    let (o, z) = (r.origin(), r.axis().as_vec());
    // A stored point rounds by its coordinates' size.
    let most = |m: f64, x: &f64| m.max(x.abs());
    let far = n.points().iter().flatten().fold(0.0_f64, most);
    let g = r.half_plane(n, 64.0 * f64::EPSILON * (far + o.to_vec().length()))?;
    let (mut budget, stop) = (Budget::new(ISO_BUDGET), Stop::new());
    Curve::Nurbs(Arc::clone(n))
        .invert_within(o + z * h + g * rho, Some(&r.range()), &mut budget, &stop)
        .ok()
        .map(|found| found.foot().at)
}

/// The turn parameters in `range` where the conic `w + a cos t + b sin t` (`w` from the
/// axis's origin) is at height `h` along `z`: `t = atan2(B, A) +- acos(C / R)` for `A = a.z`,
/// `B = b.z`, `C = h - w.z`, `R = hypot(A, B)`, each moved by whole turns into the range. A
/// height past the conic's top or bottom by its rounding (`1e-12` of `R`) is taken at it.
fn conic_heights(range: Extent1d, (w, a, b): (Vec3, Vec3, Vec3), h: f64, z: Vec3) -> Vec<f64> {
    let (ca, cb, cc) = (a.dot(z), b.dot(z), h - w.dot(z));
    let big = fmath::hypot(ca, cb);
    if !(big.is_finite() && big > 0.0) {
        return Vec::new();
    }
    let q = cc / big;
    if q.is_nan() || q.abs() > 1.0 + 1e-12 {
        return Vec::new();
    }
    let (mid, half) = (fmath::atan2(cb, ca), fmath::acos(q.clamp(-1.0, 1.0)));
    let reach = 1e-9 * (range.max() - range.min());
    let mut out = Vec::new();
    for t in [mid - half, mid + half] {
        for k in -2..=2 {
            let v = TURN.parameter(t + f64::from(k) * TAU);
            if (range.min() - reach..=range.max() + reach).contains(&v) {
                out.push(v);
            }
        }
    }
    out
}

/// The parameters where a NURBS curve of degree 1 or 2 is at height `h` along `z` (the
/// height of a point `p` being `p.z`), in closed form on each Bezier span: the weighted
/// heights less `h` times the weights are a polynomial in Bernstein form, of degree 2 at
/// most, whose roots in the span are mapped onto the span's knots. A span level at `h`
/// gives none; a higher degree gives none.
fn span_heights(n: &NurbsCurve<3>, h: f64, z: Vec3) -> Vec<f64> {
    let mut out = Vec::new();
    if n.degree() > 2 {
        return out;
    }
    let Some(spans) = scx_nurbs::bezier::bezier_spans(n) else {
        return out;
    };
    let knots = n
        .knot_vector()
        .breakpoints()
        .map(|(k, _)| k)
        .collect::<Vec<_>>();
    for (span, ends) in spans.iter().zip(knots.windows(2)) {
        let &[k0, k1] = ends else { continue };
        // The Bernstein coefficients of `w (height - h)`.
        let c: Vec<f64> = span
            .iter()
            .map(|&(p, w)| p[0] * z.x + p[1] * z.y + p[2] * z.z - h * w)
            .collect();
        // In power form in `s` on [0, 1].
        let (a, b, c0) = match c.as_slice() {
            [c0, c1] => (0.0, c1 - c0, *c0),
            [c0, c1, c2] => (c0 - 2.0 * c1 + c2, 2.0 * (c1 - c0), *c0),
            _ => continue,
        };
        let scale = c.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
        let roots: [Option<f64>; 2] = if a.abs() <= f64::EPSILON * scale {
            [(b.abs() > f64::EPSILON * scale).then(|| -c0 / b), None]
        } else {
            let disc = b * b - 4.0 * a * c0;
            if disc < 0.0 {
                [None, None]
            } else {
                // The root of larger size first, the other from the product (no cancelling).
                let q = -0.5 * (b + b.signum() * disc.sqrt());
                [Some(q / a), (q != 0.0).then(|| c0 / q)]
            }
        };
        // A root in the span to rounding, as `meridians` reads a range (its `reach`).
        let near = 1e-9;
        out.extend(
            roots
                .into_iter()
                .flatten()
                .filter(|s| (-near..=1.0 + near).contains(s))
                .map(|s| k0 + s.clamp(0.0, 1.0) * (k1 - k0)),
        );
    }
    out
}

/// A line on a revolution of a line, at fixed `u`: the generator `G + D v` turned by the
/// angle that takes it onto the line, `v` affine in `t`. The angle is the azimuth from
/// `D`'s part square to the axis to the line direction's (or half a turn more, where the
/// line runs against the generator), or, for a generator steeper than it is wide, the
/// azimuth from the generator's point to the line's at the same height, at the sample
/// farthest from the axis (as [`ruling`] reads a cone's). Of the candidates, the one whose
/// line turned back lies nearest the generator is kept; the lifting check decides.
fn turned_generator(
    l: &scx_curve::Line,
    r: &Revolution,
    points: &[Point3; SAMPLES],
    window: ParamDomain,
) -> Option<Curve2> {
    let Generator::Line {
        origin: g,
        direction: d,
    } = r.generator()
    else {
        return None;
    };
    let (o, z) = (r.origin(), r.axis().as_vec());
    let radial = |w: Vec3| w - z * w.dot(z);
    let azimuth = |a: Vec3, b: Vec3| fmath::atan2(z.dot(a.cross(b)), a.dot(b));
    let (dz, dr) = (d.dot(z), radial(d));
    let e = l.direction();
    let phis = if dr.length() >= dz.abs() {
        let phi = azimuth(dr, radial(e));
        [phi, phi + PI]
    } else {
        let p = points
            .iter()
            .copied()
            .max_by(|a, b| radial(*a - o).length().total_cmp(&radial(*b - o).length()))?;
        let v = (p - g).dot(z) / dz;
        let phi = azimuth(radial(g + d * v - o), radial(p - o));
        [phi, phi]
    };
    let dd = d.length_squared();
    phis.into_iter()
        .map(|phi| {
            let u = in_window(TURN.parameter(phi), window);
            // Turned back by `u`, as the surface turns forward (`TURN`'s cosine and sine).
            let (c, s) = TURN.trig::<0>(u, Approach::Above).value;
            let back = |w: Vec3| {
                let rw = radial(w);
                w + rw * (c - 1.0) - z.cross(rw) * s
            };
            let q = o + back(l.origin() - o);
            let v0 = (q - g).dot(d) / dd;
            let rate = back(e).dot(d) / dd;
            let miss = (q - (g + d * v0)).length() + (back(e) - d * rate).length();
            (u, v0, rate, miss)
        })
        .min_by(|a, b| a.3.total_cmp(&b.3))
        .and_then(|(u, v0, rate, _)| Line2::new(Point2::new(u, v0), Vec2::new(0.0, rate)).ok())
        .map(Curve2::Line)
}

/// A plane's oblique section of a cylinder (an ellipse whose centre is on the axis): `u` the
/// arc parameter of the azimuth `alpha + s t`, `v = h + p cos t + q sin t` (63 §4.14).
/// `None` when the centre is not within `NEAR` of the axis.
///
/// The ellipse runs `O + a cos t X + sigma b sin t Y`. Along the axis it projects onto the
/// cylinder's circle, so `A = a X_h` and `B = sigma b Y_h` (the parts across the axis) are
/// conjugate semi-diameters of a circle of radius `r`: perpendicular and of length `r`.
/// Then the projection is `r (cos(alpha + s t), sin(alpha + s t))` with `alpha` the azimuth
/// of `A` and `s` the turn from `A` to `B`, and the height is `(O - o).z + (A_z) cos t +
/// (B_z) sin t` for the axial parts. Both hold for every `t`, so the pcurve keeps the
/// ellipse's parameter; the lifting check catches an ellipse near this but not in it.
///
/// A circle of radius `rho` in a plane leaning by the angle `lean` (PF2776) is near this,
/// not in it: across the axis it projects to an ellipse of semi-axes `rho` (along its level
/// line, the plane's horizontal) and `rho cos lean`, which the azimuth of `A` does not phase
/// right (`A` off the level line lands up to about `1.2 rho (1 - cos lean)` from the
/// circle). Its phase is set at its level point instead (the point along the level line
/// from the centre), so the lift and the circle differ only across the axis, by
/// `(r - rho) cos tau` along the level line and `(r - rho cos lean) sin tau` across it
/// (`tau` the turn from the level point): within `max(|r - rho|, |r - rho cos lean|)`, that
/// is `r (1 - cos lean) <= r lean^2 / 2` for a circle of the cylinder's radius.
fn section(
    conic: Oblique<'_>,
    axes: &Axes,
    r: f64,
    over: Extent1d,
    arcs: Arcs,
    window: ParamDomain,
) -> Option<Curve2> {
    let (frame, semi_x, semi_y, sense) = match conic {
        Oblique::Ellipse(e) => (e.frame(), e.semi_x().mm(), e.semi_y().mm(), e.sense()),
        Oblique::Circle(c) => (c.frame(), c.radius().mm(), c.radius().mm(), c.sense()),
    };
    let d = frame.origin() - axes.o;
    let h = d.dot(axes.z);
    if (d - axes.z * h).length() > NEAR * r {
        return None;
    }
    let a = *frame.x() * semi_x;
    let b = *frame.y() * (semi_y * sense.sign());
    let (ax, ay) = (a.dot(axes.x), a.dot(axes.y));
    let (bx, by) = (b.dot(axes.x), b.dot(axes.y));
    let s = if ax * by - ay * bx >= 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    // A circle's level line: the line of its plane square to the axis, along the plane's
    // normal crossed with the axis. A plane square to the axis has none, and there `A` is
    // across the axis, so its azimuth is the phase; an ellipse's `A` is phased right by its
    // azimuth (its projection is the cylinder's circle).
    let level = match conic {
        Oblique::Circle(_) => frame.z().cross(axes.z).normalized().map(|l| *l),
        Oblique::Ellipse(_) => None,
    };
    let alpha = match level {
        // The circle is at its level point where `(cos t, sin t)` runs along `(l . a, l . b)`
        // (`a`, `b` perpendicular, both of length `rho`); the pcurve's azimuth there is the
        // level line's.
        Some(l) => {
            let t = fmath::atan2(l.dot(b), l.dot(a));
            fmath::atan2(l.dot(axes.y), l.dot(axes.x)) - s.sign() * t
        }
        None => fmath::atan2(ay, ax),
    };
    let start = place(alpha, s, over.min(), arcs, window);
    let wave = AngleWave2::new(arcs, start, s, h, a.dot(axes.z), b.dot(axes.z)).ok()?;
    Some(Curve2::AngleWave(wave))
}

/// A conic a plane's section of a cylinder is tried for: an ellipse (the section itself) or a
/// circle in a plane a hair off square (near it, PF2776).
#[derive(Clone, Copy)]
enum Oblique<'a> {
    Ellipse(&'a Ellipse),
    Circle(&'a Circle),
}

/// `u` of the azimuth of the horizontal unit vector `d`, in the window.
fn azimuth(axes: &Axes, d: Vec3, arcs: Arcs, window: ParamDomain) -> f64 {
    in_window(
        arcs.parameter(fmath::atan2(d.dot(axes.y), d.dot(axes.x))),
        window,
    )
}

/// One half-plane of a sphere's meridian: the horizontal direction `d` of the half-plane,
/// the latitude `start + s t`, the latitude at the interval's start (in `(-pi, pi]`), and
/// whether the interval stays in `[-pi/2, pi/2]`.
struct Half {
    d: Vec3,
    start: f64,
    s: Sense,
    lat0: f64,
    fits: bool,
}

/// A sphere's great circle through the poles (a meridian): `v` the latitude's arc
/// parameter, `u` fixed at the azimuth of the half of the circle the interval runs on.
/// `Ok(None)` when the circle is not within `near` of a meridian;
/// [`PcurveError::CrossesPole`] when the interval passes a pole by more than `slack`
/// (radians of latitude), or by more than the circle's own [`pole_rounding`] where that is
/// larger. A half that passes a pole by more than `POLE_SLACK` but at most that (a sphere
/// fitted with its pole a little off the meridian's end, or a far circle whose end
/// parameters carry its points' rounding) has its latitude moved back by that much, to end
/// on the pole: it is then not the circle's pcurve but one within `slack` times the radius
/// of it. Under `slack` = `POLE_SLACK` that is the rounding of the circle's points, so the
/// curve's own pcurve is moved only by what its ends could not resolve. An interval that
/// passes both poles is longer than a half: refused, unless it is a half within the
/// rounding (both excesses together within [`pole_rounding`]), which is then centred so
/// each end passes its pole by half the excess.
fn sphere_meridian(
    c: &Circle,
    axes: &Axes,
    over: Extent1d,
    (ua, u): (Arcs, ParamDomain),
    near: f64,
    slack: f64,
) -> Result<Option<Curve2>, PcurveError> {
    let Some(d) = meridian_plane(c, axes, near) else {
        return Ok(None);
    };
    let (t0, t1) = (over.min(), over.max());
    let rounding = pole_rounding(c);
    let slack = slack.max(rounding);
    let half = |d: Vec3| {
        let (alpha, s) = in_plane(c, d, axes.z);
        let sign = s.sign();
        // The latitude at `t0`, reduced by whole turns into `(-pi, pi]`.
        let raw = alpha + sign * t0;
        let lat0 = raw - TAU * ((raw - PI) / TAU).ceil();
        let start = lat0 - sign * t0;
        let lat1 = start + sign * t1;
        let fits = lat0.min(lat1) >= -FRAC_PI_2 - slack && lat0.max(lat1) <= FRAC_PI_2 + slack;
        Half {
            d,
            start,
            s,
            lat0,
            fits,
        }
    };
    let halves = [half(d), half(-d)];
    if let Some(h) = halves.iter().find(|h| h.fits) {
        let other = azimuth(axes, h.d, ua, u);
        // Past a pole by more than `POLE_SLACK` (only under a `slack` beyond it): moved
        // back onto it. Past both is longer than a half and refused.
        let lat1 = h.start + h.s.sign() * t1;
        let (lo, hi) = (h.lat0.min(lat1), h.lat0.max(lat1));
        let (under, over) = (-FRAC_PI_2 - lo, hi - FRAC_PI_2);
        let start = match (under > POLE_SLACK, over > POLE_SLACK) {
            (false, false) => h.start,
            (true, false) => h.start + under,
            (false, true) => h.start - over,
            (true, true) if under + over <= rounding => h.start + 0.5 * (under - over),
            (true, true) => {
                return Err(PcurveError::CrossesPole {
                    at: (FRAC_PI_2 * h.s.sign() - h.start) * h.s.sign(),
                });
            }
        };
        let line = AngleLine2::new(Arcs::half(), AngleAxis::V, start, h.s, other, 0.0);
        return Ok(line.ok().map(Curve2::AngleLine));
    }
    // The interval starts on one half and leaves it through the pole it moves toward.
    let h = halves
        .iter()
        .find(|h| h.lat0.abs() <= FRAC_PI_2 + rounding)
        .unwrap_or(&halves[0]);
    let sign = h.s.sign();
    Err(PcurveError::CrossesPole {
        at: (FRAC_PI_2 * sign - h.start) * sign,
    })
}

/// A torus's tube circle (a meridian): `v` the tube angle's arc parameter, `u` fixed at the
/// azimuth of the tube's centre. `None` when the circle is not within `near` of one.
fn tube_circle(
    c: &Circle,
    axes: &Axes,
    major: f64,
    over: Extent1d,
    (ua, u): (Arcs, ParamDomain),
    (va, v): (Arcs, ParamDomain),
    near: f64,
) -> Option<Curve2> {
    let rho = c.radius().mm();
    let to_centre = c.frame().origin() - axes.o;
    let h = to_centre.dot(axes.z);
    let (dist, d) = (to_centre - axes.z * h).length_and_unit()?;
    let d = *d;
    let fz = *c.frame().z();
    let fits = h.abs() <= near * rho
        && (dist - major).abs() <= near * major
        && fz.dot(d).abs() <= near
        && fz.dot(axes.z).abs() <= near;
    if !fits {
        return None;
    }
    let (alpha, s) = in_plane(c, d, axes.z);
    let start = place(alpha, s, over.min(), va, v);
    let line = AngleLine2::new(va, AngleAxis::V, start, s, azimuth(axes, d, ua, u), 0.0).ok()?;
    Some(Curve2::AngleLine(line))
}

/// How often [`covers`] halves the interval at most: a piece this short has not closed.
const COVER_HALVINGS: u32 = 40;

/// How many pieces [`covers`] reads at most for each knot span of the curve in the interval;
/// a curve that needs more has no closed form. A piece's hull stands off its curve by the
/// square of the piece's length, and so does a curve from a side it touches, so a touch leaves
/// a few pieces open at each halving and no more. Read (`a_curve_touching_its_box_is_covered_in_few_pieces`):
/// at most 250 for one span of degree up to 9, and 45 a span for 1001 spans that touch a side each.
const COVER_PIECES_A_SPAN: usize = 1024;

/// The pcurve of a NURBS curve `C` on the net `S` as it is stored, and a bound on
/// `|S(p(t)) - C(t)|` over all of `over`, at most `tol`; `None` where the bound does not close
/// (row PF6562).
///
/// `p` is the curve of `C`'s control points `C_k` carried into `uv` by the inverse of a linear
/// map `A(u, v) = O + u X + v Y` through three corners of the net, on `C`'s own knots and
/// weights. `A` only proposes `p`; no surface is read as a plane. What is accepted is `S`'s own
/// distance, in two parts, every step of both in interval arithmetic:
///
/// - `|A(p(t)) - C(t)| <= max_k |A(p_k) - C_k|` over the controls of the spans that meet
///   `over`: both are the same convex combination of their controls, the weights positive;
/// - `|S - A| <= d = max_ij |S_ij - A(g_i, h_j)|` on the net's domain, `g`, `h` its Greville
///   parameters: `A` is the B-spline with those controls (linear precision), and the difference
///   lies in its controls' hull. This is the net's departure from linear, which a curved or
///   unevenly paced net has too large to pass.
///
/// The second part holds only where `p` stays on the net's domain. [`covers`] proves that over
/// `over`, to an allowance `e` past each side (`tol` in space, for a curve that runs along a
/// side to rounding). The box's ends are rounded towards the domain ([`allowed`]), so no point it
/// takes is farther out than the `e` paid for. There the end piece runs on, and de Boor's
/// algorithm takes at each of its `n` steps a combination whose coefficients sum in size to at
/// most `1 + 2 e / h`, `h` the shortest span: the part is `d (1 + 2 e / h)^n` for each direction.
fn on_net(
    c: &NurbsCurve<3>,
    s: &NurbsSurface<3>,
    over: Extent1d,
    tol: f64,
) -> Option<(Curve2, f64)> {
    let all = c.knot_vector().domain();
    if over.min() < all.min() || over.max() > all.max() {
        return None;
    }
    if c.weights().is_some_and(|w| !w.iter().all(|w| *w > 0.0)) {
        return None;
    }
    let map = near_linear(s, tol)?;
    // the dual basis of (x, y) in their plane
    let (x, y) = (map.x, map.y);
    let (xx, xy, yy) = (x.dot(x), x.dot(y), y.dot(y));
    let det = xx * yy - xy * xy;
    if det.is_nan() || det <= 0.0 {
        return None;
    }
    let (dx, dy) = ((x * yy - y * xy) / det, (y * xx - x * xy) / det);
    let uv: Vec<[f64; 2]> = c
        .points()
        .iter()
        .map(|&p| {
            let d = Point3::from_array(p) - map.o;
            [d.dot(dx), d.dot(dy)]
        })
        .collect();
    let (mut off, mut pieces) = (0.0_f64, 0_usize);
    for (k, w) in c.knots().windows(2).enumerate() {
        let &[a, b] = w else { continue };
        if !(a < b && b > over.min() && a < over.max()) {
            continue;
        }
        pieces = pieces.saturating_add(COVER_PIECES_A_SPAN);
        let held = k.checked_sub(c.degree())?..=k;
        for (&[u, v], &p) in uv.get(held.clone())?.iter().zip(c.points().get(held)?) {
            off = off.max(map.miss([Ivl::from(u), Ivl::from(v)], p));
        }
    }
    let weights = c.weights().map(<[f64]>::to_vec);
    let pc = Curve2::Nurbs(Arc::new(
        NurbsCurve::new(c.knot_vector().clone(), uv, weights).ok()?,
    ));
    let mut net = Ivl::from(map.off);
    let mut chart = [Ivl::whole(); 2];
    for ((axis, along), side) in [(ParamAxis::U, x), (ParamAxis::V, y)]
        .into_iter()
        .zip(&mut chart)
    {
        let knots = s.knot_vector(axis);
        let past = 0.5 * tol / along.length();
        let breaks: Vec<f64> = knots.breakpoints().map(|(k, _)| k).collect();
        let least = breaks
            .windows(2)
            .filter_map(|w| Some((Ivl::from(*w.get(1)?) - Ivl::from(*w.first()?)).lo))
            .fold(f64::INFINITY, f64::min);
        if !(past > 0.0 && least > 0.0 && least.is_finite()) {
            return None;
        }
        let grown = Ivl::from(1.0) + Ivl::from(2.0) * Ivl::from(past) / Ivl::from(least);
        for _ in 0..knots.degree() {
            net = net * grown;
        }
        let d = knots.domain();
        *side = allowed(d, past);
    }
    let bound = (Ivl::from(off) + net).hi;
    // a bound that is not a number does not pass either
    (bound <= tol && covers(&pc, over, chart, &mut pieces)).then_some((pc, bound))
}

/// `d` and at most `past` beyond each end of it: the ends are rounded towards `d`, never
/// farther out than `past` (to nearest, `10 - 2.5e-6` stands 2.5000000008e-6 from 10), and
/// never inside `d`.
fn allowed(d: Extent1d, past: f64) -> Ivl {
    let past = Ivl::from(past);
    let lo = Ivl::from(d.min()).sub_ulp(past).hi.min(d.min());
    let hi = Ivl::from(d.max()).add_ulp(past).lo.max(d.max());
    Ivl::new(lo, hi)
}

/// Whether `pc`'s points over `over` are proved to lie in the box `chart`: the interval is
/// halved until each piece's enclosure does. Not proved where a piece does not close within
/// [`COVER_HALVINGS`], or once `left`, the pieces it may still read, has run out.
fn covers(pc: &Curve2, over: Extent1d, chart: [Ivl; 2], left: &mut usize) -> bool {
    let within = |x: Ivl, side: Ivl| x.is_finite() && side.lo <= x.lo && x.hi <= side.hi;
    let apart = |x: Ivl, side: Ivl| x.is_finite() && (x.hi < side.lo || side.hi < x.lo);
    let mut pieces = vec![(over.min(), over.max(), COVER_HALVINGS)];
    while let Some((a, b, halvings)) = pieces.pop() {
        let Some(rest) = left.checked_sub(1) else {
            return false;
        };
        *left = rest;
        let p = pc.enclose_jet_over(a, b).point;
        let at = [(p.x, chart[0]), (p.y, chart[1])];
        if at.iter().all(|&(x, side)| within(x, side)) {
            continue;
        }
        let m = 0.5 * (a + b);
        if halvings == 0 || !(m > a && m < b) || at.iter().any(|&(x, side)| apart(x, side)) {
            return false;
        }
        pieces.extend([(a, m, halvings - 1), (m, b, halvings - 1)]);
    }
    true
}

/// The map `o + u x + v y`, its numbers exact as they stand, and how far a net stands from it
/// on the net's domain, at most ([`near_linear`]).
struct NearLinear {
    o: Point3,
    x: Vec3,
    y: Vec3,
    off: f64,
}

impl NearLinear {
    /// At least the distance from the map's point at `uv` to `p`; infinite where the
    /// arithmetic does not stay finite.
    fn miss(&self, [u, v]: [Ivl; 2], p: [f64; 3]) -> f64 {
        let part = |o: f64, x: f64, y: f64, p: f64| {
            (Ivl::from(o) + u.times_point(x) + v.times_point(y) - Ivl::from(p)).mag()
        };
        let [px, py, pz] = p;
        norm3_upper([
            part(self.o.x, self.x.x, self.y.x, px),
            part(self.o.y, self.x.y, self.y.y, py),
            part(self.o.z, self.x.z, self.y.z, pz),
        ])
    }
}

/// The linear map through three corners of the unweighted net `s`, with the most any control
/// point stands off it at its Greville parameters ([`on_net`]); `None` as soon as one stands
/// off by more than `tol`, which a curved net's first few do.
fn near_linear(s: &NurbsSurface<3>, tol: f64) -> Option<NearLinear> {
    if s.weights().is_some() {
        return None;
    }
    let greville = |axis: ParamAxis| {
        let k = s.knot_vector(axis);
        let p = k.degree();
        (0..k.point_count())
            .map(|i| {
                let held = k.knots().get(i + 1..=i + p)?;
                let sum = held.iter().fold(Ivl::from(0.0), |m, &t| m + Ivl::from(t));
                Some(sum / Ivl::from(p as f64))
            })
            .collect::<Option<Vec<Ivl>>>()
    };
    let (us, vs) = (greville(ParamAxis::U)?, greville(ParamAxis::V)?);
    let net = s.points();
    let (iu, jv) = (us.len().checked_sub(1)?, vs.len().checked_sub(1)?);
    let corner = |i: usize, j: usize| net.get(i, j).map(|&p| Point3::from_array(p));
    let (u0, u1) = (us.first()?.mid(), us.last()?.mid());
    let (v0, v1) = (vs.first()?.mid(), vs.last()?.mid());
    let p00 = corner(0, 0)?;
    let x = (corner(iu, 0)? - p00) / (u1 - u0);
    let y = (corner(0, jv)? - p00) / (v1 - v0);
    let mut map = NearLinear {
        o: p00 - x * u0 - y * v0,
        x,
        y,
        off: 0.0,
    };
    // perf: the corner the map was not made from is asked first. A net flat almost to its end
    // is told by it, not by a pass over every control before the last few.
    if map.miss([*us.last()?, *vs.last()?], *net.get(iu, jv)?) > tol {
        return None;
    }
    for (i, &u) in us.iter().enumerate() {
        for (j, &v) in vs.iter().enumerate() {
            let miss = map.miss([u, v], *net.get(i, j)?);
            if miss.is_nan() || miss > tol {
                return None;
            }
            map.off = map.off.max(miss);
        }
    }
    Some(map)
}

/// A curve on a plane through the plane's affine uv, `((p - O) . X, (p - O) . Y)`: exact
/// for every kind, the frame orthonormal.
fn on_plane(curve: &Curve, plane: &Plane) -> Option<Curve2> {
    let f = plane.frame();
    let (o, x, y, z) = (f.origin(), *f.x(), *f.y(), *f.z());
    let at = |p: Point3| {
        let d = p - o;
        Point2::new(d.dot(x), d.dot(y))
    };
    let along = |v: Vec3| Vec2::new(v.dot(x), v.dot(y));
    Some(match curve {
        Curve::Line(l) => Curve2::Line(Line2::new(at(l.origin()), along(l.direction())).ok()?),
        Curve::Circle(c) => {
            let (frame, sense) = conic_frame(c.frame(), c.sense(), at, along, z)?;
            Curve2::Circle(Circle2::new(frame, c.radius(), sense).ok()?)
        }
        Curve::Ellipse(e) => {
            let (frame, sense) = conic_frame(e.frame(), e.sense(), at, along, z)?;
            Curve2::Ellipse(Ellipse2::new(frame, e.semi_x(), e.semi_y(), sense).ok()?)
        }
        Curve::Parabola(c) => {
            let (frame, sense) = conic_frame(c.frame(), c.sense(), at, along, z)?;
            Curve2::Parabola(Parabola2::new(frame, c.focal(), sense).ok()?)
        }
        Curve::Hyperbola(h) => {
            let (frame, sense) = conic_frame(h.frame(), h.sense(), at, along, z)?;
            Curve2::Hyperbola(Hyperbola2::new(frame, h.semi_x(), h.semi_y(), sense).ok()?)
        }
        Curve::Nurbs(n) => {
            let points = n.points().iter().map(|p| {
                let q = at(Point3::new(p[0], p[1], p[2]));
                [q.x, q.y]
            });
            let weights = n.weights().map(<[f64]>::to_vec);
            let n2 = NurbsCurve::new(n.knot_vector().clone(), points.collect(), weights).ok()?;
            Curve2::Nurbs(Arc::new(n2))
        }
        _ => return None,
    })
}

/// A conic's frame in the plane's uv: its centre and x axis mapped, run the other way when
/// its z is against the plane's.
fn conic_frame(
    frame: &Frame,
    sense: Sense,
    at: impl Fn(Point3) -> Point2,
    along: impl Fn(Vec3) -> Vec2,
    z: Vec3,
) -> Option<(Frame2, Sense)> {
    let frame2 = Frame2::new(at(frame.origin()), along(*frame.x()))?;
    let flip = frame.z().dot(z) < 0.0;
    Some((frame2, if flip { sense.reversed() } else { sense }))
}

/// A line along a ruling of a cylinder or cone: `u` fixed where the line is, `v` its height
/// along the effective axis, `v0 + t (D . Z)`. `from_step` maps an angle to `u`.
fn ruling(
    curve: &Curve,
    axes: &Axes,
    points: &[Point3; SAMPLES],
    from_step: impl Fn(f64) -> f64,
    window: ParamDomain,
) -> Option<Curve2> {
    let Curve::Line(l) = curve else {
        return None;
    };
    // The azimuth from the sample farthest from the axis (a cone's ruling may reach the apex).
    let radial = |p: Point3| {
        let d = p - axes.o;
        (d.dot(axes.x), d.dot(axes.y))
    };
    let (x, y) = points
        .iter()
        .map(|&p| radial(p))
        .max_by(|a, b| fmath::hypot(a.0, a.1).total_cmp(&fmath::hypot(b.0, b.1)))?;
    let u = in_window(from_step(fmath::atan2(y, x)), window);
    let rate = l.direction().dot(axes.z);
    let v0 = (l.origin() - axes.o).dot(axes.z);
    Line2::new(Point2::new(u, v0), Vec2::new(0.0, rate))
        .ok()
        .map(Curve2::Line)
}

/// `u` moved by whole periods into the window `[base, base + period)` of a periodic
/// direction; unchanged otherwise.
pub(crate) fn in_window(u: f64, window: ParamDomain) -> f64 {
    let ParamDomain::Periodic { period, base, .. } = window else {
        return u;
    };
    let k = ((u - base) / period).floor();
    let mut w = u - k * period;
    if w >= base + period {
        w -= period;
    }
    if w < base {
        w += period;
    }
    w
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Cylinder, Sphere, Torus};
    use core::f64::consts::FRAC_PI_2;
    use scx_base::hash::Rng;
    use scx_curve::{Circle, Ellipse, Hyperbola, Line, Parabola};
    use scx_num::frame::Frame;
    use scx_num::math::PI;
    use scx_num::units::Length;
    use scx_nurbs::Approach;
    use scx_nurbs::KnotVector;
    use scx_testkit::sample;

    fn frame(rng: &mut Rng, scale: f64) -> Frame {
        let f = sample::frame(rng, scale);
        Frame::new(Point3::from(f.origin), Vec3::from(f.z), Vec3::from(f.x)).unwrap()
    }

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    /// The resolution whose approximation tolerance is `approx`, which `pcurve_of` reads
    /// (twice it is exact).
    fn res(approx: f64) -> Resolution {
        Resolution::new(mm(approx * 2.0)).unwrap()
    }

    fn span(lo: f64, hi: f64) -> Extent1d {
        Extent1d::new(lo, hi).unwrap()
    }

    const TOL: f64 = 1e-9;

    /// Row PF6562 (review 1222hH): the box `on_net` holds a pcurve to stands no farther past a
    /// net's domain than the allowance its bound pays for, at knots off zero too. Each
    /// difference below is exact (its operands are within a factor 2 of each other); rounded to
    /// nearest, the side at 10 stands `2.500000000793534e-6` out.
    #[test]
    fn the_room_past_a_domain_is_no_more_than_the_bound_pays_for() {
        let past = 2.5e-6;
        assert!(10.0 - (10.0 - past) > past, "to nearest it is farther out");
        assert!((13.0 + past) - 13.0 > past, "and so at the other end");
        let mut rng = Rng::new(6562);
        let mut sides = vec![(10.0, 13.0, past), (-3.0, 1.0, past), (1e6, 2e6, past)];
        // an allowance under the rounding of the knots, which leaves the domain itself
        sides.push((1e12, 2e12, past));
        for _ in 0..1000 {
            let lo = 2000.0 * rng.next_signed_unit();
            sides.push((
                lo,
                lo + 1.0 + 50.0 * rng.next_f64(),
                1e-7 + 1e-5 * rng.next_f64(),
            ));
        }
        for (lo, hi, past) in sides {
            let room = allowed(span(lo, hi), past);
            assert!(
                room.lo <= lo && lo - room.lo <= past,
                "{lo} {past}: {room:?}"
            );
            assert!(
                room.hi >= hi && room.hi - hi <= past,
                "{hi} {past}: {room:?}"
            );
            // and gives up no more than the rounding
            let ulps = 4.0 * f64::EPSILON * (lo.abs().max(hi.abs()));
            assert!(lo - room.lo >= past - ulps && room.hi - hi >= past - ulps);
        }
    }

    /// Row PF6562 (review 1222hH): the pieces [`covers`] reads on curves that touch the box's
    /// sides, or stop short of them or pass them by down to rounding: the Chebyshev polynomial
    /// `T_p`, which touches `+-1` at `p - 1` places inside, and a quadratic spline that touches
    /// `+-1/2` in the middle of each of its spans, which no halving of the whole falls on.
    #[test]
    fn a_curve_touching_its_box_is_covered_in_few_pieces() {
        let choose =
            |n: usize, k: usize| (0..k).fold(1.0, |c, i| c * (n - i) as f64 / (i + 1) as f64);
        let mut cases = Vec::new();
        for p in 2..=9_usize {
            let c = (0..=p)
                .map(|j| {
                    let s = if (p - j) % 2 == 0 { 1.0 } else { -1.0 };
                    [s * choose(2 * p, 2 * j) / choose(p, j), 0.0]
                })
                .collect();
            let k = [vec![0.0; p + 1], vec![1.0; p + 1]].concat();
            cases.push((p, k, c, 1.0));
        }
        for spans in [1_usize, 37, 1001] {
            let c = (0..spans + 2)
                .map(|i| [if i % 2 == 0 { 1.0 } else { -1.0 }, 0.0])
                .collect();
            let k = (0..spans + 5).map(|i| i as f64 - 2.0).collect();
            cases.push((2, k, c, 0.5));
        }
        for (p, k, c, side) in cases {
            let knots = KnotVector::new(p, k).unwrap();
            let (over, spans) = (knots.domain(), knots.breakpoints().count() - 1);
            let pc = Curve2::Nurbs(Arc::new(NurbsCurve::new(knots, c, None).unwrap()));
            let most = spans * COVER_PIECES_A_SPAN;
            // the count is what the bound allows, and a cover cut short is not a proof
            assert!(!covers(&pc, over, [Ivl::whole(); 2], &mut 0));
            for e in 2..=17 {
                let g = fmath::powi(10.0, -e);
                for gap in [g, 0.0, -g] {
                    let edge = side + gap;
                    let mut left = most;
                    let chart = [Ivl::new(-edge, edge), Ivl::new(-1.0, 1.0)];
                    let held = covers(&pc, over, chart, &mut left);
                    let read = most - left;
                    let few = 60 * spans.max(2) + 10 * p * usize::try_from(e).unwrap();
                    assert!(read <= few, "{p} {spans} {gap:e}: {read} pieces");
                    // clear of the sides by more than rounding it closes, past them it does not
                    if gap >= 1e-12 {
                        assert!(held, "{p} {spans} {gap:e}: {read} pieces");
                    }
                    if gap <= -1e-12 {
                        assert!(!held, "{p} {spans} {gap:e}: {read} pieces");
                    }
                }
            }
        }
    }

    /// The truth check: a fine sampling of `over` mapped through the pcurve and then the
    /// surface lands back on the curve at the same parameter, to rounding of the sizes.
    fn lifts(curve: &Curve, surface: &Surface, pc: &Curve2, over: Extent1d, size: f64) {
        for i in 0..=100 {
            let t = over.min() + (over.max() - over.min()) * (f64::from(i) / 100.0);
            let got = surface.point(pc.point(t));
            let want = curve.point(t);
            let miss = (got - want).length();
            assert!(
                miss <= 1e-12 * size,
                "{curve:?} on {surface:?} at {t}: {miss}"
            );
        }
    }

    fn exact(curve: &Curve, surface: &Surface, over: Extent1d, size: f64) -> Curve2 {
        let pc = pcurve_of(curve, surface, over, res(TOL * size))
            .unwrap_or_else(|e| panic!("{curve:?} on {surface:?}: {e}"));
        lifts(curve, surface, &pc, over, size);
        pc
    }

    /// The grids whose samples bound `P + A cos t + B sin t`: up to a turn and a third, wherever
    /// it starts, and not one whose samples are `pi` apart, or fall together far from zero.
    /// Where they do, no such miss read at 1000 parameters passes twice its largest sample.
    #[test]
    fn samples_bound_a_conics_miss_on_close_and_even_grids_only() {
        let far = fmath::powi(2.0, 52);
        for (lo, hi) in [
            (0.0, 8.0 * PI),
            (0.0, 4.0 * PI),
            (0.0, 2.7 * PI),
            (far, far + 1.0),
            (far, far + 4.0),
        ] {
            assert!(!samples_bound_a_turn(span(lo, hi)), "[{lo}, {hi}]");
        }
        for (lo, hi) in [
            (0.0, 0.01),
            (0.0, 1.0),
            (-1.0, 2.0 * PI - 1.0),
            (100.0, 100.0 + 2.0 * PI),
            (0.0, 2.6 * PI),
        ] {
            let over = span(lo, hi);
            assert!(samples_bound_a_turn(over), "[{lo}, {hi}]");
            let ts = samples(over);
            // A miss that peaks midway between two neighbours and is zero either side of it, at
            // the two themselves (the worst there is) or nearer or farther.
            for (w, k) in ts.windows(2).flat_map(|w| (5..=15).map(move |k| (w, k))) {
                let (m, half) = (0.5 * (w[0] + w[1]), 0.5 * (w[1] - w[0]));
                let zero = fmath::cos(half * f64::from(k) / 10.0);
                let miss = |t: f64| (fmath::cos(t - m) - zero).abs();
                let seen = ts.into_iter().map(miss).fold(0.0, f64::max);
                for j in 0..=1000 {
                    let t = lo + (hi - lo) * f64::from(j) / 1000.0;
                    assert!(miss(t) <= 2.0 * seen + 1e-15, "[{lo}, {hi}] at {t}");
                }
            }
        }
    }

    /// The cones and tori whose radius is summed from numbers their points' rounding is of: a
    /// drill's tip and a round's rings, not a cone all but flat or a thick ring's inside.
    #[test]
    fn a_radius_that_cancels_is_not_covered_by_its_points_rounding() {
        let circle = |r: f64, z: f64| {
            let at = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
            Curve::Circle(Circle::new(at, Length::from_mm(r), Sense::Forward).unwrap())
        };
        let covers = |s: &Surface, c: &Curve| {
            rounding_covers_radius(s, standing_rounding(c, s, span(0.0, 1.0)))
        };
        for (degrees, want) in [
            (45.0_f64, true),
            (-59.0, true),
            (64.0, false),
            (-89.9, false),
        ] {
            let half = degrees.to_radians();
            let cone = Cone::new(Frame::WORLD, Length::from_mm(10.0), half, Sense::Forward);
            let cone = Surface::Cone(cone.unwrap());
            assert_eq!(covers(&cone, &circle(10.0, 0.0)), want, "{degrees}");
        }
        for (big, small, want) in [(8.0, 2.0, true), (8.0, 7.0, false)] {
            let (major, minor) = (Length::from_mm(big), Length::from_mm(small));
            let torus = Torus::new(Frame::WORLD, major, minor, Sense::Forward).unwrap();
            let torus = Surface::Torus(torus);
            assert_eq!(covers(&torus, &circle(big - small, 0.0)), want, "{small}");
            assert!(covers(&torus, &circle(big, small)), "{small}");
        }
    }

    /// A circle on the iso curve of a NURBS patch that is one conic arc of a non-quarter
    /// extent gets the exact angle line (`PF500`), whichever way the arc and the circle run
    /// and wherever the parameter starts, and it lifts onto the circle to rounding.
    #[test]
    fn a_circle_on_a_conic_iso_is_an_exact_angle_line() {
        use scx_nurbs_surface::Net;
        let (r, z) = (10.0, 5.0);
        for (t0, extent, rev_arc) in [
            (0.4_f64, 1.9_f64, false),
            (0.4, 1.9, true),
            (-1.0, 0.7, false),
        ] {
            for rev_circle in [false, true] {
                let half = fmath::cos(0.5 * extent);
                let tm = t0 + 0.5 * extent;
                let arc = |k: f64, h: f64| {
                    let at = |t: f64, m: f64| [k * m * fmath::cos(t), k * m * fmath::sin(t), h];
                    let mut row = [at(t0, 1.0), at(tm, 1.0 / half), at(t0 + extent, 1.0)];
                    if rev_arc {
                        row.reverse();
                    }
                    row
                };
                let (a, b) = (arc(r, 0.0), arc(0.7 * r, z));
                let pts: Vec<[f64; 3]> = a.into_iter().chain(b).collect();
                let w = vec![1.0, half, 1.0, 1.0, half, 1.0];
                let ku = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
                let kv = KnotVector::new(2, vec![3.0, 3.0, 3.0, 5.0, 5.0, 5.0]).unwrap();
                let net = Net::new(2, 3, pts).unwrap();
                let wn = Net::new(2, 3, w).unwrap();
                let surface =
                    Surface::Nurbs(Arc::new(NurbsSurface::new(ku, kv, net, Some(wn)).unwrap()));
                let mut circle = Circle::new(Frame::WORLD, mm(r), Sense::Forward).unwrap();
                // The circle's angle `t` is the arc's own, or its negation reversed.
                let (lo, hi) = (t0 + 0.05, t0 + extent - 0.1);
                let over = if rev_circle {
                    circle = circle.reversed();
                    span(-hi, -lo)
                } else {
                    span(lo, hi)
                };
                let curve = Curve::Circle(circle);
                let pc = exact(&curve, &surface, over, r);
                assert!(matches!(pc, Curve2::AngleLine(_)), "{pc:?}");
                // The whole arc, to its ends.
                let whole = if rev_circle {
                    span(-(t0 + extent), -t0)
                } else {
                    span(t0, t0 + extent)
                };
                let pc = exact(&curve, &surface, whole, r);
                assert!(matches!(pc, Curve2::AngleLine(_)), "{pc:?}");
                // Past the arc's ends there is no form here: the interval is refused or fitted.
                let past = if rev_circle {
                    span(-(t0 + extent) - 0.3, -t0)
                } else {
                    span(t0, t0 + extent + 0.3)
                };
                let e = pcurve_of(&curve, &surface, past, res(TOL * r));
                assert!(!matches!(e, Ok(Curve2::AngleLine(_))), "{e:?}");
            }
        }
    }

    /// A circle on a control row of a whole torus's net (the torus's own `to_nurbs`, quarter
    /// arcs in both directions, SD13) gets the exact angle line on the turn's arcs: the inner
    /// equator and the top and bottom parallels, run either way, whole or in part, the torus tilted and moved; it lifts onto
    /// the circle to rounding at the circle's own parameter. A whole circle starting off the
    /// row's start crosses the net's seam and gets none here, nor does a parallel between
    /// the rows (no inversion is made).
    #[test]
    fn a_circle_on_a_turn_row_is_an_exact_angle_line() {
        let (big, small) = (6.0, 2.0);
        for f in [
            Frame::WORLD,
            Frame::new(
                Point3::new(3.0, -1.0, 2.0),
                Vec3::new(0.3, -0.4, 1.0),
                Vec3::new(1.0, 0.0, -0.3),
            )
            .unwrap(),
        ] {
            let torus = Torus::new(f, mm(big), mm(small), Sense::Forward).unwrap();
            let whole = scx_num::extent2d::Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
            let net = Surface::Nurbs(Arc::new(torus.to_nurbs(&whole).unwrap()));
            let (z, x) = (*f.z(), *f.x());
            let ring = |h: f64, r: f64, turn: f64| {
                let x = x * fmath::cos(turn) + z.cross(x) * fmath::sin(turn);
                Circle::new(
                    Frame::new(f.origin() + z * h, z, x).unwrap(),
                    mm(r),
                    Sense::Forward,
                )
                .unwrap()
            };
            let size = big + small + 4.0;
            for c in [
                ring(0.0, big - small, 0.0),
                ring(small, big, 0.0),
                ring(-small, big, 0.0),
            ] {
                for circle in [c, c.reversed()] {
                    let curve = Curve::Circle(circle);
                    for over in [span(0.0, TAU), span(0.4, 2.9), span(-1.0, -0.2)] {
                        let at = |t: f64| t.rem_euclid(TAU);
                        // A part across the start of the row crosses the seam.
                        if at(over.min()) > at(over.max()) {
                            continue;
                        }
                        let pc = exact(&curve, &net, over, size);
                        assert!(matches!(pc, Curve2::AngleLine(_)), "{pc:?}");
                    }
                }
            }
            // Off the row's start: whole, across the seam; in part, on the row.
            let turned = Curve::Circle(ring(0.0, big - small, 0.3));
            let e = pcurve_of(&turned, &net, span(0.0, TAU), res(TOL * size));
            assert!(!matches!(e, Ok(Curve2::AngleLine(_))), "{e:?}");
            let pc = exact(&turned, &net, span(0.1, 5.5), size);
            assert!(matches!(pc, Curve2::AngleLine(_)), "{pc:?}");
            // The outer equator lies on both seam rows, `v = 0` and `v = 1`, of a net its
            // record does not mark periodic: which copy a use wants is not known here.
            let outer = Curve::Circle(ring(0.0, big + small, 0.0));
            let e = pcurve_of(&outer, &net, span(0.0, TAU), res(TOL * size));
            assert!(!matches!(e, Ok(Curve2::AngleLine(_))), "{e:?}");
            // A parallel between the rows.
            let h = 1.0;
            let between = Curve::Circle(ring(h, big + (small * small - h * h).sqrt(), 0.0));
            let e = pcurve_of(&between, &net, span(0.0, TAU), res(TOL * size));
            assert!(!matches!(e, Ok(Curve2::AngleLine(_))), "{e:?}");
        }
    }

    /// A curve off the surface is reported at its farthest sample, not its first one past
    /// the tolerance (FU1): a line leaving a plane at its end, a tilted circle at its middle.
    #[test]
    fn not_on_surface_reports_the_largest_miss() {
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let line = Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 1e-3)).unwrap();
        let got = pcurve_of(&Curve::Line(line), &plane, span(0.0, 1.0), res(1e-4));
        let Err(PcurveError::NotOnSurface { at, miss }) = got else {
            panic!("{got:?}")
        };
        assert_eq!(at, 1.0);
        let end = line.point(1.0).z;
        assert!((miss - end).abs() <= 1e-15, "{miss} against {end}");
        let tilted = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -0.01, 1.0), Vec3::X).unwrap();
        let c = Circle::new(tilted, mm(2.0), Sense::Forward).unwrap();
        let got = pcurve_of(&Curve::Circle(c), &plane, span(0.0, PI), res(1e-3));
        let Err(PcurveError::NotOnSurface { at, miss }) = got else {
            panic!("{got:?}")
        };
        assert!((at - FRAC_PI_2).abs() <= 1e-15, "{at}");
        let top = c.point(FRAC_PI_2).z.abs();
        assert!((miss - top).abs() <= 1e-15, "{miss} against {top}");
    }

    /// PF8346: a rim leaning over a plane by `lean`, its crest midway between two samples
    /// `PI / 8` apart, stands `lean` times its radius off there and `cos(PI / 16)` of that at the
    /// samples. A tolerance between the two refuses it, at the crest and by its height; one
    /// past the crest takes it, and so does any that holds a stretch without the crest.
    #[test]
    fn a_conic_over_a_plane_is_read_at_its_crest() {
        let (r, lean) = (3.0, 1e-5);
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let tilted = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -lean, 1.0), Vec3::X).unwrap();
        let circle = Curve::Circle(Circle::new(tilted, mm(r), Sense::Forward).unwrap());
        let oval = Curve::Ellipse(Ellipse::new(tilted, mm(5.0), mm(r), Sense::Forward).unwrap());
        // samples at odd sixteenths of pi: the crest, at pi / 2, halfway between two
        let round = span(PI / 16.0, PI / 16.0 + PI);
        for c in [&circle, &oval] {
            let read = |over, tol| pcurve_of(c, &plane, over, res(tol));
            for tol in [0.985 * r * lean, 0.999 * r * lean] {
                let got = read(round, tol);
                let Err(PcurveError::NotOnSurface { at, miss }) = got else {
                    panic!("{got:?}")
                };
                assert!((at - FRAC_PI_2).abs() <= 1e-9, "{at}");
                assert!((miss - r * lean).abs() <= 1e-9 * r * lean, "{miss}");
                let near = pcurve_of_projection(c, &plane, round, res(1e-7), mm(tol));
                assert!(
                    matches!(near, Err(PcurveError::NotOnSurface { .. })),
                    "{near:?}"
                );
            }
            assert!(read(round, 1.001 * r * lean).is_ok());
            // to pi / 3 it climbs to `sin(pi / 3)` of the crest, at its end
            assert!(read(span(0.0, PI / 3.0), 0.87 * r * lean).is_ok());
        }
    }

    /// Lines, circles, ellipses and a rational NURBS curve in a plane give the same kinds.
    #[test]
    fn plane_curves_keep_their_kinds() {
        let mut rng = Rng::new(0x9c_0001);
        for scale in [1.0, 1e3, 1e-3] {
            for _ in 0..20 {
                let f = frame(&mut rng, scale);
                let plane = Surface::Plane(Plane::new(f));
                let (o, x, y, z) = (f.origin(), *f.x(), *f.y(), *f.z());
                let size = 1.0 + 4.0 * scale;
                let at = |u: f64, v: f64| o + x * (u * scale) + y * (v * scale);
                let line = Line::through(at(0.3, -0.2), at(1.1, 0.7)).unwrap();
                let pc = exact(&Curve::Line(line), &plane, span(-2.0, 3.0), size);
                assert!(matches!(pc, Curve2::Line(_)));
                // Circles and ellipses with their z with and against the plane's.
                for (zc, sense) in [
                    (z, Sense::Forward),
                    (-z, Sense::Reversed),
                    (-z, Sense::Forward),
                ] {
                    let fc = Frame::new(at(0.5, 0.25), zc, x * 0.6 + y * 0.8).unwrap();
                    let c = Circle::new(fc, mm(0.7 * scale), sense).unwrap();
                    let pc = exact(&Curve::Circle(c), &plane, span(-1.0, 7.0), size);
                    assert!(matches!(pc, Curve2::Circle(_)));
                    let e = Ellipse::new(fc, mm(0.9 * scale), mm(0.4 * scale), sense).unwrap();
                    let pc = exact(&Curve::Ellipse(e), &plane, span(0.5, 2.0), size);
                    assert!(matches!(pc, Curve2::Ellipse(_)));
                    let p = Parabola::new(fc, mm(0.3 * scale), sense).unwrap();
                    let pc = exact(&Curve::Parabola(p), &plane, span(-2.0, 1.5), size * 4.0);
                    assert!(matches!(pc, Curve2::Parabola(_)));
                    let h = Hyperbola::new(fc, mm(0.5 * scale), mm(0.2 * scale), sense).unwrap();
                    let pc = exact(&Curve::Hyperbola(h), &plane, span(-1.5, 2.0), size * 4.0);
                    assert!(matches!(pc, Curve2::Hyperbola(_)));
                }
                // A rational quarter circle.
                let w = core::f64::consts::FRAC_1_SQRT_2;
                let pts = [at(1.0, 0.0), at(1.0, 1.0), at(0.0, 1.0)].map(|p| [p.x, p.y, p.z]);
                let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
                let n = NurbsCurve::new(knots, pts.to_vec(), Some(vec![1.0, w, 1.0])).unwrap();
                let pc = exact(&Curve::Nurbs(Arc::new(n)), &plane, span(0.0, 1.0), size);
                assert!(matches!(pc, Curve2::Nurbs(_)));
            }
        }
    }

    /// A ruling of a cylinder or cone is a line of fixed `u` in the window, `v` affine,
    /// including the rulings at and just below the seam, and a cone's that reaches its apex.
    #[test]
    fn rulings_are_lines_of_fixed_u() {
        let mut rng = Rng::new(0x9c_0002);
        let phis = [0.0, 1.0, PI, -0.3, 2.0 * PI - 1e-14, -1e-15];
        for scale in [1.0, 1e3, 1e-3] {
            for _ in 0..10 {
                let f = frame(&mut rng, scale);
                let r = 0.8 * scale;
                for sense in [Sense::Forward, Sense::Reversed] {
                    let cyl = Cylinder::new(f, mm(r), sense).unwrap();
                    let cone = Cone::new(f, mm(r), 0.4, sense).unwrap();
                    let narrowing = Cone::new(f, mm(r), -0.3, sense).unwrap();
                    let axes = |s: Sense| Axes::new(&f, s);
                    let a = axes(sense);
                    for phi in phis {
                        let d = a.x * fmath::cos(phi) + a.y * fmath::sin(phi);
                        let foot = a.o + d * r;
                        let size = 1.0 + 4.0 * scale;
                        let s = Surface::Cylinder(cyl);
                        let line = Line::new(foot + a.z * (0.2 * scale), a.z * scale).unwrap();
                        let pc = exact(&Curve::Line(line), &s, span(-1.0, 2.0), size);
                        check_window(&pc, &s);
                        for c in [cone, narrowing] {
                            let k = c.slope();
                            let dir = d * k + a.z;
                            let line = Line::new(foot, dir * scale).unwrap();
                            let s = Surface::Cone(c);
                            let apex = -0.8 / k;
                            let over = if k > 0.0 {
                                span(apex, 1.0)
                            } else {
                                span(-1.0, apex)
                            };
                            let pc = exact(&Curve::Line(line), &s, over, size);
                            check_window(&pc, &s);
                        }
                    }
                }
            }
        }
    }

    /// Row PF2928: a cone's ruling run past the apex has the pin's pcurve, the line from
    /// the height of its end on the nappe to the apex at its other end, off the line by at
    /// most the overrun; a ruling that stops at the apex, or another surface, has none.
    #[test]
    fn a_ruling_past_the_apex_ends_at_the_apex() {
        let mut rng = Rng::new(0x9c_0028);
        for _ in 0..10 {
            let f = frame(&mut rng, 1.0);
            for sense in [Sense::Forward, Sense::Reversed] {
                for angle in [0.4, -0.3] {
                    let c = Cone::new(f, mm(0.8), angle, sense).unwrap();
                    let k = c.slope();
                    let a = Axes::new(&f, sense);
                    let d = a.x * fmath::cos(1.0) + a.y * fmath::sin(1.0);
                    let dir = d * k + a.z;
                    let line = Curve::Line(Line::new(a.o + d * 0.8, dir).unwrap());
                    let s = Surface::Cone(c);
                    let apex = -0.8 / k;
                    let past = 0.01 * k.signum();
                    let (over, far) = if k > 0.0 {
                        (span(apex - past, 1.0), 1.0)
                    } else {
                        (span(-1.0, apex - past), -1.0)
                    };
                    let pc = ruling_past_apex(&line, &s, over).unwrap();
                    let Curve2::Line(l) = &pc else {
                        panic!("{pc:?}")
                    };
                    assert_eq!(l.direction().x, 0.0);
                    let pole = c.pole();
                    let [lo, hi] = [pc.point(over.min()).y, pc.point(over.max()).y];
                    let (at_apex, at_far) = if k > 0.0 { (lo, hi) } else { (hi, lo) };
                    assert!((at_apex - pole.v).abs() <= 1e-12, "{at_apex} {}", pole.v);
                    assert!((at_far - far).abs() <= 1e-12, "{at_far}");
                    let overrun = (dir * past).length();
                    for i in 0..=16 {
                        let t = over.min() + (over.max() - over.min()) * f64::from(i) / 16.0;
                        let miss = (s.point(pc.point(t)) - line.point(t)).length();
                        assert!(miss <= overrun * (1.0 + 1e-9), "{miss} {overrun}");
                    }
                    // Short of the apex: the ruling's own pcurve, not this.
                    let to = if k > 0.0 {
                        span(0.5 * apex, 1.0)
                    } else {
                        span(-1.0, 0.5 * apex)
                    };
                    assert!(ruling_past_apex(&line, &s, to).is_none());
                    let plane = Surface::Plane(Plane::new(f));
                    assert!(ruling_past_apex(&line, &plane, over).is_none());
                }
            }
        }
    }

    fn check_window(pc: &Curve2, s: &Surface) {
        let Curve2::Line(l) = pc else {
            panic!("{pc:?}");
        };
        let p = s.domain().u.period().unwrap();
        assert!((0.0..p).contains(&l.origin().x), "{pc:?}");
        assert_eq!(l.direction().x, 0.0);
    }

    /// The refusals, each typed.
    #[test]
    fn refusals_are_typed() {
        let mut rng = Rng::new(0x9c_0003);
        let f = frame(&mut rng, 1.0);
        let (o, x, z) = (f.origin(), *f.x(), *f.z());
        let tol = res(TOL);
        let plane = Surface::Plane(Plane::new(f));
        let off = Line::new(o, x + z * 1e-3).unwrap();
        let e = pcurve_of(&Curve::Line(off), &plane, span(0.0, 1.0), tol).unwrap_err();
        assert_eq!(e.name(), "pcurve_not_on_surface");
        assert_eq!(e.kind(), ErrorKind::Refused);
        let on = Curve::Line(Line::new(o, x).unwrap());
        let e = pcurve_of(&on, &plane, span(1.0, 1.0), tol).unwrap_err();
        assert_eq!(e.name(), "pcurve_interval_empty");
        // A line skew to a cylinder's axis by 1e-3 stays within 1e-6 of it over `[-1, 1]`,
        // but it is not a ruling: the ruling's closed form misses it.
        let cyl = Surface::Cylinder(Cylinder::new(f, mm(1.0), Sense::Forward).unwrap());
        let skew = Line::new(o + x, z + *f.y() * 1e-3).unwrap();
        let e = pcurve_of(&Curve::Line(skew), &cyl, span(-1.0, 1.0), res(1e-6)).unwrap_err();
        assert_eq!(e.name(), "pcurve_inexact", "{e}");
        assert_eq!(e.kind(), ErrorKind::Unsupported);
        // Through the chart (no other closed form here): a plane's section of a cone (an
        // ellipse), one of its hyperbolas, a small circle of a sphere tilted off its axis.
        // A curve on a NURBS surface has none, but for a row of the net's own (a line that
        // is a straight iso curve is that iso line).
        let y = *f.y();
        let (r, m) = (1.0, 0.5);
        let cone = Cone::new(f, mm(r), 0.4, Sense::Forward).unwrap();
        let c = cone.slope() * m;
        let y0 = r * c / (1.0 - c * c);
        let up = (y + z * m) * (1.0 / fmath::hypot(1.0, m));
        let fe = Frame::new(o + (y + z * m) * y0, x.cross(up), x).unwrap();
        let (sa, sb) = (
            r / (1.0 - c * c).sqrt(),
            r / (1.0 - c * c) * fmath::hypot(1.0, m),
        );
        let on_cone = Ellipse::new(fe, mm(sa), mm(sb), Sense::Forward).unwrap();
        let e = pcurve_of(
            &Curve::Ellipse(on_cone),
            &Surface::Cone(cone),
            span(0.0, 6.0),
            tol,
        );
        assert!(matches!(e, Ok(Curve2::OnChart(_))), "{e:?}");
        // A hyperbola on a cone (its section by a plane along the axis), named as one.
        let k = fmath::tan(0.5);
        let cone = Surface::Cone(Cone::new(f, mm(0.0), 0.5, Sense::Forward).unwrap());
        let fh = Frame::new(o + y, y, z).unwrap();
        let h = Hyperbola::new(fh, mm(1.0 / k), mm(1.0), Sense::Forward).unwrap();
        let e = pcurve_of(&Curve::Hyperbola(h), &cone, span(-1.0, 1.0), res(1e-9));
        assert!(matches!(e, Ok(Curve2::OnChart(_))), "{e:?}");
        let sphere = Surface::Sphere(Sphere::new(f, mm(1.0), Sense::Forward).unwrap());
        let n = (z + x).normalized().map(Vec3::from).unwrap();
        let small = Frame::new(o + n * 0.6, n, y).unwrap();
        let small = Curve::Circle(Circle::new(small, mm(0.8), Sense::Forward).unwrap());
        let e = pcurve_of(&small, &sphere, span(0.0, 1.0), tol);
        assert!(matches!(e, Ok(Curve2::OnChart(_))), "{e:?}");
        let nurbs = Surface::Nurbs(Arc::new(
            Plane::new(f)
                .to_nurbs(&scx_num::extent2d::Extent2d::from_bounds(-2.0, -2.0, 2.0, 2.0).unwrap())
                .unwrap(),
        ));
        let iso = pcurve_of(&on, &nurbs, span(0.0, 1.0), tol);
        assert!(matches!(iso, Ok(Curve2::Line(_))), "{iso:?}");
        let across = Curve::Line(Line::new(o, x + y).unwrap());
        let e = pcurve_of(&across, &nurbs, span(0.0, 1.0), tol).unwrap_err();
        assert_eq!(
            e,
            PcurveError::NoClosedForm {
                curve: CurveKind::Line,
                surface: SurfaceKind::Nurbs
            }
        );
        assert!(e.to_string().contains("NURBS surface"), "{e}");
        assert_eq!(e.kind(), ErrorKind::Unsupported);
        // A line on a sphere or torus leaves it; a line across a cylinder too.
        let torus = Surface::Torus(Torus::new(f, mm(3.0), mm(1.0), Sense::Forward).unwrap());
        for s in [&sphere, &torus, &cyl] {
            let e = pcurve_of(&on, s, span(-0.5, 0.5), tol).unwrap_err();
            assert_eq!(e.name(), "pcurve_not_on_surface", "{s:?}");
        }
        // A cone's ruling continued past the apex onto the other nappe leaves the domain.
        let cone = Cone::new(f, mm(1.0), 0.4, Sense::Forward).unwrap();
        let k = cone.slope();
        let line = Line::new(o + x, x * k + z).unwrap();
        let e = pcurve_of(
            &Curve::Line(line),
            &Surface::Cone(cone),
            span(-5.0, 1.0),
            tol,
        );
        assert_eq!(e.unwrap_err().name(), "pcurve_not_on_surface");
    }

    /// The pcurve is an angle line in `axis` with the other coordinate fixed, and at `t0`
    /// each periodic coordinate lies in the surface's window.
    fn check_angle_line(pc: &Curve2, axis: AngleAxis, s: &Surface, t0: f64) {
        let Curve2::AngleLine(a) = pc else {
            panic!("{pc:?}");
        };
        assert_eq!(a.axis(), axis);
        assert_eq!(a.rate(), 0.0);
        let p = pc.point(t0);
        for (c, window) in [(p.x, s.domain().u), (p.y, s.domain().v)] {
            // At the seam the rounded parameter may sit a rounding outside.
            if let ParamDomain::Periodic { period, base, .. } = window {
                let slack = 1e-15 * period;
                assert!(
                    c >= base - slack && c <= base + period + slack,
                    "{pc:?} {c} at {t0}"
                );
            }
        }
    }

    /// Intervals across the seam, past a turn, negative and short.
    const SPANS: [(f64, f64); 5] = [
        (0.0, 6.0),
        (-1.0, 2.0),
        (5.5, 13.0),
        (-20.0, -19.5),
        (3.0, 3.1),
    ];

    /// A plane's section of a cylinder through each tilt and turn about the axis, each sense
    /// of ellipse and cylinder, the ellipse's z with and against the plane's normal and its
    /// x the major or the minor axis, over intervals across the seam: an angle wave at the
    /// ellipse's own parameter, `u` in the window at the interval's start.
    #[test]
    fn cylinder_sections_are_angle_waves() {
        let mut rng = Rng::new(0x9c_0007);
        let mut n = 0;
        for scale in [1.0, 1e3, 1e-3] {
            for _ in 0..4 {
                let f = frame(&mut rng, scale);
                let r = 0.8 * scale;
                for sense in [Sense::Forward, Sense::Reversed] {
                    let a = Axes::new(&f, sense);
                    let cyl = Surface::Cylinder(Cylinder::new(f, mm(r), sense).unwrap());
                    for (tilt, psi) in [(0.4, 0.0), (1.2, 2.5), (0.05, -1.0), (1e-9, 0.3)] {
                        let (st, ct) = (fmath::sin(tilt), fmath::cos(tilt));
                        let (sp, cp) = (fmath::sin(psi), fmath::cos(psi));
                        let normal = (a.x * cp + a.y * sp) * st + a.z * ct;
                        let w = a.z.cross(normal).normalized().map(Vec3::from).unwrap();
                        let steep = normal.cross(w);
                        let centre = a.o + a.z * (0.3 * scale);
                        let size = 1.0 + 4.0 * scale / ct;
                        for (zc, xc, sx, sy) in [
                            (normal, w, r, r / ct),
                            (-normal, w, r, r / ct),
                            (normal, steep, r / ct, r),
                            (-normal, -steep, r / ct, r),
                        ] {
                            for es in [Sense::Forward, Sense::Reversed] {
                                let fe = Frame::new(centre, zc, xc).unwrap();
                                let e = Ellipse::new(fe, mm(sx), mm(sy), es).unwrap();
                                for (lo, hi) in SPANS {
                                    let over = span(lo, hi);
                                    let pc = exact(&Curve::Ellipse(e), &cyl, over, size);
                                    let Curve2::AngleWave(wave) = pc else {
                                        panic!("{pc:?}");
                                    };
                                    let u0 = wave.point(lo).x;
                                    let period = cyl.domain().u.period().unwrap();
                                    let slack = 1e-15 * period;
                                    assert!(u0 >= -slack && u0 <= period + slack, "{wave:?}");
                                    n += 1;
                                }
                            }
                        }
                    }
                }
            }
        }
        assert_eq!(n, 3 * 4 * 2 * 4 * 4 * 2 * SPANS.len());
    }

    /// A circle of the cylinder's radius `r` about a point of the axis, in a plane leaning by
    /// `lean` with `r (1 - cos lean)` up to 0.99 of the approximation tolerance, its `x` at
    /// several angles from the plane's level line, each sense, over a whole turn and an arc
    /// across the seam (PF2776, pc-review-1): the plane's section, an angle wave whose lift
    /// stays within `r (1 - cos lean)` of the circle. Phased from the azimuth of the circle's
    /// `x` instead, it missed by up to about `1.2 r (1 - cos lean)` and refused 84 of these as
    /// `Inexact` (`x` at 45 degrees, `r` 1, `lean` 3.146e-3 among them).
    #[test]
    fn leaning_circles_take_the_section_within_their_lean() {
        let res = Resolution::DEFAULT;
        let approx = res.approx().mm();
        let f = Frame::new(Point3::new(1.0, 2.0, 3.0), Vec3::Z, Vec3::X).unwrap();
        let mut n = 0;
        for r in [0.1, 1.0, 10.0, 100.0] {
            let cyl = Surface::Cylinder(Cylinder::new(f, mm(r), Sense::Forward).unwrap());
            let a = Axes::new(&f, Sense::Forward);
            for share in [0.1, 0.5, 0.7, 0.8, 0.85, 0.9, 0.95, 0.99] {
                let lean = fmath::acos(1.0 - share * approx / r);
                let normal = a.z * fmath::cos(lean) + a.x * fmath::sin(lean);
                let steep = normal.cross(a.y);
                let bound = r * (1.0 - fmath::cos(lean));
                for beta in [0.0, FRAC_PI_4, FRAC_PI_2, 1.0] {
                    let x = a.y * fmath::cos(beta) + steep * fmath::sin(beta);
                    let fc = Frame::new(a.o, normal, x).unwrap();
                    for sense in [Sense::Forward, Sense::Reversed] {
                        let c = Curve::Circle(Circle::new(fc, mm(r), sense).unwrap());
                        for (lo, hi) in [(0.0, TAU), (-0.6, 0.9)] {
                            let over = span(lo, hi);
                            let (pc, _) = pcurve_standing(&c, &cyl, over, res)
                                .unwrap_or_else(|e| panic!("r {r} share {share} beta {beta}: {e}"));
                            assert!(matches!(pc, Curve2::AngleWave(_)), "{pc:?}");
                            for i in 0..=400 {
                                let t = lo + (hi - lo) * (f64::from(i) / 400.0);
                                let miss = (cyl.point(pc.point(t)) - c.point(t)).length();
                                assert!(
                                    miss <= bound + 1e-14 * (10.0 + r),
                                    "r {r} share {share} beta {beta} {sense:?} t {t}: {miss} > {bound}"
                                );
                            }
                            n += 1;
                        }
                    }
                }
            }
        }
        assert_eq!(n, 512);
    }

    /// Row PF4749: the rim at the top of a spindle torus's apple (major 2, minor 3: the
    /// circle of radius 2 at height 3, where the tube's two height roots meet) and a rim
    /// below it (two roots) have closed-form pcurves on the apple's revolution of a conic,
    /// and each lifts onto its circle.
    #[test]
    fn a_spindle_apples_rims_have_closed_form_pcurves() {
        let f = Frame::new(
            Point3::new(1.0, -2.0, 0.5),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::X,
        )
        .unwrap();
        let part = crate::SpindlePart::new(&f, mm(2.0), mm(3.0), crate::TorusPart::Apple).unwrap();
        let surface = Surface::Procedural(Arc::new(part.surface().clone()));
        for (h, sense) in [
            (3.0, Sense::Forward),
            (3.0, Sense::Reversed),
            (1.5, Sense::Forward),
        ] {
            let rho = 2.0 + (9.0_f64 - h * h).sqrt();
            let at = Frame::new(f.origin() + Vec3::Z * h, Vec3::Z, Vec3::X).unwrap();
            let c = Curve::Circle(Circle::new(at, mm(rho), sense).unwrap());
            let over = Extent1d::new(0.2, 1.3).unwrap();
            let pc = pcurve_of(&c, &surface, over, res(1e-9)).unwrap();
            for t in [0.2, 0.7, 1.3] {
                let gap = surface.point(pc.point(t)).distance(c.point(t));
                assert!(gap < 1e-9, "h {h} t {t}: gap {gap}");
            }
        }
    }

    /// A circle about the axis of each surface of revolution, each sense of circle and
    /// surface, its z with and against the axis, is an angle line in `u` with `v` fixed.
    #[test]
    fn parallels_are_angle_lines_in_u() {
        let mut rng = Rng::new(0x9c_0004);
        for scale in [1.0, 1e3, 1e-3] {
            for _ in 0..6 {
                let f = frame(&mut rng, scale);
                let size = 1.0 + 8.0 * scale;
                for sense in [Sense::Forward, Sense::Reversed] {
                    let a = Axes::new(&f, sense);
                    let r = 0.8 * scale;
                    let cone = Cone::new(f, mm(r), 0.4, sense).unwrap();
                    let cases: [(Surface, f64, f64); 6] = [
                        (
                            Surface::Cylinder(Cylinder::new(f, mm(r), sense).unwrap()),
                            0.3,
                            r,
                        ),
                        (Surface::Cone(cone), 0.5, r + cone.slope() * 0.5 * scale),
                        (
                            Surface::Sphere(Sphere::new(f, mm(r), sense).unwrap()),
                            0.3,
                            (0.64_f64 - 0.09).sqrt() * scale,
                        ),
                        (
                            Surface::Sphere(Sphere::new(f, mm(r), sense).unwrap()),
                            0.0,
                            r,
                        ),
                        (
                            Surface::Torus(Torus::new(f, mm(3.0 * scale), mm(r), sense).unwrap()),
                            0.5,
                            (3.0 + (0.64_f64 - 0.25).sqrt()) * scale,
                        ),
                        (
                            Surface::Torus(Torus::new(f, mm(3.0 * scale), mm(r), sense).unwrap()),
                            -0.5,
                            (3.0 - (0.64_f64 - 0.25).sqrt()) * scale,
                        ),
                    ];
                    for (s, h, rho) in cases {
                        let centre = a.o + a.z * (h * scale);
                        for zc in [a.z, -a.z] {
                            for phase in [0.0, 1.0, -2.5, PI] {
                                let xc = a.x * fmath::cos(phase) + a.y * fmath::sin(phase);
                                for cs in [Sense::Forward, Sense::Reversed] {
                                    let fc = Frame::new(centre, zc, xc).unwrap();
                                    let c = Curve::Circle(Circle::new(fc, mm(rho), cs).unwrap());
                                    for (lo, hi) in SPANS {
                                        let pc = exact(&c, &s, span(lo, hi), size);
                                        check_angle_line(&pc, AngleAxis::U, &s, lo);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    /// A sphere's great circle through the poles is an angle line in `v` with `u` fixed on
    /// the half it runs on, pole to pole included; across a pole it is refused at the pole.
    #[test]
    fn sphere_meridians_are_angle_lines_in_v() {
        let mut rng = Rng::new(0x9c_0005);
        for scale in [1.0, 1e3, 1e-3] {
            for _ in 0..6 {
                let f = frame(&mut rng, scale);
                let size = 1.0 + 2.0 * scale;
                for sense in [Sense::Forward, Sense::Reversed] {
                    let a = Axes::new(&f, sense);
                    let r = 0.8 * scale;
                    let s = Surface::Sphere(Sphere::new(f, mm(r), sense).unwrap());
                    for az in [0.0, 1.0, PI, -0.3, 2.0 * PI - 1e-13] {
                        let d = a.x * fmath::cos(az) + a.y * fmath::sin(az);
                        // `x = d`: latitude `+t` (forward, z = d x Z) on `d`'s half.
                        for (zc, cs) in [
                            (d.cross(a.z), Sense::Forward),
                            (-d.cross(a.z), Sense::Reversed),
                        ] {
                            let fc = Frame::new(a.o, zc, d).unwrap();
                            let c = Curve::Circle(Circle::new(fc, mm(r), cs).unwrap());
                            for (lo, hi) in [
                                (-FRAC_PI_2, FRAC_PI_2),
                                (-1.0, 0.5),
                                (2.0, 4.0),
                                (0.0, FRAC_PI_2),
                            ] {
                                let pc = exact(&c, &s, span(lo, hi), size);
                                check_angle_line(&pc, AngleAxis::V, &s, lo);
                            }
                            for (lo, hi, pole) in [
                                (0.3, 2.0, FRAC_PI_2),
                                (-2.0, 0.0, -FRAC_PI_2),
                                (1.0, 5.0, FRAC_PI_2),
                            ] {
                                let e =
                                    pcurve_of(&c, &s, span(lo, hi), res(TOL * size)).unwrap_err();
                                let PcurveError::CrossesPole { at } = e else {
                                    panic!("{e}");
                                };
                                assert!((at - pole).abs() < 1e-12, "{at} {pole}");
                                assert_eq!(e.kind(), ErrorKind::Refused);
                            }
                            // Run the other way, the latitude falls: a different sense in v.
                            let pc = exact(&c, &s, span(-0.5, 0.5), size);
                            let Curve2::AngleLine(l) = pc else { panic!() };
                            assert_eq!(l.sense(), Sense::Forward);
                        }
                    }
                }
            }
        }
    }

    /// Research 74 §83: a meridian's ends read from points a million out carry the points'
    /// rounding (`eps |o| / r`, about 1e-10 rad here), so a pole-to-pole interval may pass
    /// a pole, or both, by that much. It is the circle's pcurve, its ends moved onto the
    /// poles; past a pole by more than the rounding it is still refused, and at the origin
    /// the slack is the `atan2`'s alone, as before.
    #[test]
    fn a_far_meridian_ends_on_its_poles_within_its_points_rounding() {
        let r = 4.0;
        for (o, pass, builds) in [
            // Far out: the rounding is 4 eps (|o| + r) / r ~ 3.8e-10 rad.
            (Point3::new(1e6, -1e6, 1e6), 5e-11, true),
            (Point3::new(1e6, -1e6, 1e6), 1.5e-10, true),
            (Point3::new(1e6, -1e6, 1e6), 1e-8, false),
            // At the origin the same pass is past the slack.
            (Point3::new(1.0, -2.0, 0.5), 5e-11, false),
        ] {
            let f = Frame::new(o, Vec3::new(0.2, -0.3, 1.0), Vec3::new(1.0, 0.4, 0.1)).unwrap();
            let a = Axes::new(&f, Sense::Forward);
            let sph = Sphere::new(f, mm(r), Sense::Forward).unwrap();
            let s = Surface::Sphere(sph);
            let fc = Frame::new(a.o, a.x.cross(a.z), a.x).unwrap();
            let c = Curve::Circle(Circle::new(fc, mm(r), Sense::Forward).unwrap());
            let size = r + o.to_vec().length();
            // A half shifted past one pole, then the other, then both (an interval a hair
            // longer than a half).
            for (lo, hi) in [
                (-FRAC_PI_2 - pass, FRAC_PI_2 - pass),
                (-FRAC_PI_2 + pass, FRAC_PI_2 + pass),
                (-FRAC_PI_2 - 0.5 * pass, FRAC_PI_2 + 0.5 * pass),
            ] {
                let got = pcurve_of(&c, &s, span(lo, hi), res(TOL * size));
                if !builds {
                    assert!(
                        matches!(got, Err(PcurveError::CrossesPole { .. })),
                        "{o:?} {pass}: {got:?}"
                    );
                    continue;
                }
                let pc = got.unwrap_or_else(|e| panic!("{o:?} {pass}: {e}"));
                let Curve2::AngleLine(_) = pc else {
                    panic!("{pc:?}")
                };
                // Each end on (or within the rounding of) its pole, the curve on the circle.
                let ends =
                    [pc.point(lo).y, pc.point(hi).y].map(|v| sph.to_step(Point2::new(0.0, v)).y);
                for (lat, pole) in ends.into_iter().zip([-FRAC_PI_2, FRAC_PI_2]) {
                    assert!((lat - pole).abs() <= pass, "{lat} {pole}");
                }
                for i in 0..=20 {
                    let t = lo + (hi - lo) * f64::from(i) / 20.0;
                    let miss = (s.point(pc.point(t)) - c.point(t)).length();
                    assert!(miss <= r * pass + 1e-9, "{t}: {miss}");
                }
            }
        }
    }

    /// A torus's tube circle is an angle line in `v` with `u` fixed, over any interval.
    #[test]
    fn tube_circles_are_angle_lines_in_v() {
        let mut rng = Rng::new(0x9c_0006);
        for scale in [1.0, 1e3, 1e-3] {
            for _ in 0..6 {
                let f = frame(&mut rng, scale);
                let size = 1.0 + 8.0 * scale;
                for sense in [Sense::Forward, Sense::Reversed] {
                    let a = Axes::new(&f, sense);
                    let (big, r) = (3.0 * scale, 0.8 * scale);
                    let s = Surface::Torus(Torus::new(f, mm(big), mm(r), sense).unwrap());
                    for az in [0.0, 1.0, PI, -0.3] {
                        let d = a.x * fmath::cos(az) + a.y * fmath::sin(az);
                        for zc in [d.cross(a.z), -d.cross(a.z)] {
                            for phase in [0.0, 2.0, -1.0] {
                                let xc = d * fmath::cos(phase) + a.z * fmath::sin(phase);
                                for cs in [Sense::Forward, Sense::Reversed] {
                                    let fc = Frame::new(a.o + d * big, zc, xc).unwrap();
                                    let c = Curve::Circle(Circle::new(fc, mm(r), cs).unwrap());
                                    for (lo, hi) in SPANS {
                                        let pc = exact(&c, &s, span(lo, hi), size);
                                        check_angle_line(&pc, AngleAxis::V, &s, lo);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn window_moves_by_whole_periods() {
        let w = ParamDomain::periodic(1.0, 0.0).unwrap();
        assert_eq!(in_window(0.25, w), 0.25);
        assert_eq!(in_window(1.25, w), 0.25);
        assert_eq!(in_window(-0.75, w), 0.25);
        // Just below a whole period rounds onto the window's top: it wraps to its base.
        assert_eq!(in_window(-1e-17, w), 0.0);
        assert!((0.0..1.0).contains(&in_window(-1e-300, w)));
        assert_eq!(in_window(3.0, ParamDomain::Unbounded), 3.0);
    }

    /// Curves with no other closed form go through the chart: small circles of a sphere at
    /// many tilts, senses and spans (long ones cross the seam). Each lifts back onto the curve at fine samples, starts in the base window,
    /// and its derivative is the chain rule's.
    /// The polyline of chords through `at(t)`, a place in `surface`'s uv, at `n` even steps of
    /// `t` over `[0, 1]`.
    fn chords(surface: &Surface, n: u32, at: impl Fn(f64) -> Point2) -> Curve {
        let ts = || (0..=n).map(|i| f64::from(i) / f64::from(n));
        let points = ts().map(|t| surface.point(at(t)).to_array()).collect();
        let knots = core::iter::once(0.0).chain(ts()).chain([1.0]).collect();
        let knots = KnotVector::new(1, knots).unwrap();
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
    }

    /// Rows `PF10324` and `PF11013`: a curve that goes round a wall and back has its exact pcurve
    /// where its certificate proves the lift, here at every swing under a whole turn, half of it and
    /// either side of that included; one that goes farther is not eligible and has none. A cylinder, a cone down to 1e-3 of its tip and a ball up to 1e-3 of
    /// its pole; either way round; from beside the seam, and with the seam amid the way. The
    /// pcurve is the curve's own place at every knot, on one lift all along.
    #[test]
    fn a_curve_there_and_back_past_half_a_turn_has_its_exact_pcurve() {
        let mut rng = Rng::new(0x9c_00c2);
        let f = frame(&mut rng, 1.0);
        let ball = Surface::Sphere(Sphere::new(f, mm(1.0), Sense::Forward).unwrap());
        let pole = ball.domain().v.working(scx_num::domain::Clamp::Sample);
        let slope = 0.4;
        let tip = -1.0 / fmath::tan(slope);
        // each wall with its height at the way's ends and at the farthest
        let walls = [
            (
                Surface::Cylinder(Cylinder::new(f, mm(1.0), Sense::Forward).unwrap()),
                [0.0, 1.0],
            ),
            (
                Surface::Cone(Cone::new(f, mm(1.0), slope, Sense::Forward).unwrap()),
                [0.0, tip + 1e-3],
            ),
            (
                ball,
                [pole.mid(), pole.max() - 1e-3 * (pole.max() - pole.min())],
            ),
        ];
        for (wall, [low, high]) in &walls {
            let turn = wall.domain().u.period().unwrap();
            for (swing, kept) in [
                (0.49, true),
                (0.5, true),
                (0.51, true),
                (0.74, true),
                (0.76, true),
                (0.999, true),
                (1.001, false),
            ] {
                for way in [1.0, -1.0] {
                    for start in [0.05, -0.5 * swing * way] {
                        let at = |t: f64| {
                            let part = 2.0 * t.min(1.0 - t);
                            let v = low + (high - low) * part;
                            Point2::new(turn * (start + way * swing * part), v)
                        };
                        let c = chords(wall, 2048, at);
                        let what = format!("{wall:?}: {swing} by {way} from {start}");
                        let got = pcurve_of(&c, wall, span(0.0, 1.0), res(1e-5));
                        if !kept {
                            let none = matches!(got, Err(PcurveError::NoClosedForm { .. }));
                            assert!(none, "{what}: {got:?}");
                            continue;
                        }
                        let pc = got.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                        assert!(matches!(pc, Curve2::OnChart(_)), "{what}: {pc:?}");
                        let lift = ((pc.point(0.0).x - at(0.0).x) / turn).round() * turn;
                        for i in 0..=2048 {
                            let t = f64::from(i) / 2048.0;
                            let (p, q) = (pc.point(t), at(t));
                            let off = (p.x - lift - q.x).abs().max((p.y - q.y).abs());
                            assert!(off < 1e-6 * turn, "{what} at {t}: {p:?} {q:?}");
                        }
                    }
                }
            }
        }
        // through the pole or the tip there is no angle, however little the curve goes round
        for (wall, end) in [(&walls[1].0, tip), (&walls[2].0, pole.max())] {
            let low = if end < 0.0 { 0.0 } else { pole.mid() };
            let at = |t: f64| Point2::new(0.05, low + (end - low) * 2.0 * t.min(1.0 - t));
            let got = pcurve_of(&chords(wall, 2048, at), wall, span(0.0, 1.0), res(1e-5));
            let crosses = matches!(got, Err(PcurveError::CrossesPole { .. }));
            assert!(crosses, "{wall:?}: {got:?}");
        }
    }

    /// Row `PF10324`: the certificate alone holds a lift to its line, whatever the samples say. A
    /// curve that goes round a cylinder and back between two of [`on_chart`]'s samples is clear
    /// about a level line while it goes under half a turn from it, and past the band beyond, more
    /// than once round included; and such a curve gets no pcurve by its samples.
    #[test]
    fn a_turn_between_the_samples_is_seen_by_the_certificate() {
        let f = frame(&mut Rng::new(0x9c_00c3), 1.0);
        let wall = Surface::Cylinder(Cylinder::new(f, mm(1.0), Sense::Forward).unwrap());
        let turn = wall.domain().u.period().unwrap();
        let (chart, axes) = (wall.chart().unwrap(), Axes::new(&f, Sense::Forward));
        // within the step after the 31st sample
        let (from, long) = (31.25 / 63.0, 0.5 / 63.0);
        for (swing, want) in [
            (0.49, Verdict::Clear),
            (0.51, Verdict::Band),
            (1.0, Verdict::Band),
            (1.3, Verdict::Band),
            (2.0, Verdict::Band),
        ] {
            for way in [1.0, -1.0] {
                let at = |t: f64| {
                    let part = (1.0 - (2.0 * (t - from) / long - 1.0).abs()).max(0.0);
                    Point2::new(turn * (0.05 + way * swing * part), t)
                };
                let c = chords(&wall, 1 << 16, at);
                let over = span(0.0, 1.0);
                let level = Point2::new(turn * 0.05, 0.0);
                let pc = OnChart::new(c.clone(), chart, over, [level; 2]).unwrap();
                let got = certify(
                    &c,
                    &pc,
                    &axes,
                    over,
                    1e-5,
                    false,
                    chart.periods(),
                    Most::EachSpan,
                );
                assert_eq!(got.unwrap(), want, "{swing} by {way}");
                let got = pcurve_of(&c, &wall, over, res(1e-5));
                assert_eq!(got.is_ok(), swing < BAND, "{swing} by {way}: {got:?}");
            }
        }
    }

    /// A curve round the cylinder of radius 1 about z that goes up to `swing` of a turn and back
    /// over `[0, 1]`, in cubics, its plateau at the middle held from 0.4 to 0.95, and out by `past`
    /// of a turn more and back within one cubic near the end of that, between two of [`on_chart`]'s
    /// samples: of what it visits only the plateau is seen.
    fn past_the_plateau(swing: f64, past: f64) -> Curve {
        let place = |part: f64, t: f64| {
            let (y, x) = fmath::sin_cos(TAU * part);
            Point3::new(x, y, t)
        };
        let line = |a: Point3, b: Point3| [a, a + (b - a) / 3.0, a + (b - a) * (2.0 / 3.0)];
        let mut ts = vec![0.0];
        let mut points = Vec::new();
        let mut at = place(0.0, 0.0);
        let mut to = |t: f64, part: f64, bulge: Option<f64>| {
            let next = place(part, t);
            let [p0, p1, p2] = line(at, next);
            // the middle of a cubic with both inner points at `q` is `(p0 + p3) / 8 + 3 q / 4`
            let q = bulge.map(|b| {
                let tip = place(part + b, t).to_vec();
                Point3::ORIGIN + (tip - (at.to_vec() + next.to_vec()) / 8.0) * (4.0 / 3.0)
            });
            points.extend([p0, q.unwrap_or(p1), q.unwrap_or(p2)].map(Point3::to_array));
            ts.push(t);
            at = next;
        };
        let (n, m) = (400_u32, 63.0);
        for i in 1..=n {
            let part = f64::from(i) / f64::from(n);
            to(0.4 * part, swing * part, None);
        }
        to(58.25 / m, swing, None);
        to(58.75 / m, swing, Some(past));
        to(0.95, swing, None);
        for i in 1..=n {
            let part = f64::from(i) / f64::from(n);
            to(0.95 + 0.05 * part, swing * (1.0 - part), None);
        }
        points.push(at.to_array());
        let (first, last) = (ts.first().copied().unwrap(), ts.last().copied().unwrap());
        let inner = ts.iter().flat_map(|&t| [t; 3]);
        let knots = core::iter::once(first).chain(inner).chain([last]).collect();
        let knots = KnotVector::new(3, knots).unwrap();
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
    }

    /// Row `PF11013`: a band the certificate can neither pass nor fail, late on the curve. Under
    /// three quarters of a period it stays [`PcurveError::Undecided`], as it was; from there on the
    /// proof was an attempt, and the curve has no closed form, as where the band is proved too wide.
    #[test]
    fn a_late_band_not_decided_is_an_error_only_where_it_was_one() {
        let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let wall = Surface::Cylinder(Cylinder::new(f, mm(1.0), Sense::Forward).unwrap());
        let (chart, axes) = (wall.chart().unwrap(), Axes::new(&f, Sense::Forward));
        let over = span(0.0, 1.0);
        for (swing, wide) in [(0.7, false), (0.9, true)] {
            // the middle of what the samples see: the arc parameter is not the angle's own
            let (y, x) = fmath::sin_cos(TAU * swing);
            let seen = in_window(chart.inverse(Point3::new(x, y, 0.0)).x, wall.domain().u);
            let walked = |past: f64, most: Most| {
                let c = past_the_plateau(swing, past);
                let level = Point2::new(0.5 * seen, 0.0);
                let pc = OnChart::new(c.clone(), chart, over, [level; 2]).unwrap();
                certify(&c, &pc, &axes, over, 1.0, false, chart.periods(), most)
            };
            // The lift is clear while it stays under half a turn from the middle and past the band
            // beyond; the halving comes on the hair between, which is neither.
            let (mut low, mut high) = (0.4 - 0.5 * swing, 0.6 - 0.5 * swing);
            assert_eq!(walked(low.max(0.01), Most::EachSpan), Ok(Verdict::Clear));
            assert_eq!(walked(high, Most::EachSpan), Ok(Verdict::Band));
            let hair = (0..60).find_map(|_| {
                let mid = 0.5 * (low + high);
                match walked(mid, Most::EachSpan) {
                    Ok(Verdict::Clear) => low = mid,
                    Ok(_) => high = mid,
                    Err(e) => return Some((mid, e)),
                }
                None
            });
            let (past, e) = hair.unwrap();
            let PcurveError::Undecided { at, check } = e else {
                panic!("{swing}: {e:?}");
            };
            assert_eq!(check, Check::Band);
            assert!((58.25 / 63.0..58.75 / 63.0).contains(&at), "{swing}: {at}");
            // the walk of all is bounded, and one that runs out says so and nothing else
            let c = past_the_plateau(swing, past);
            assert_eq!(walked(past, Most::whole(&c, over).unwrap()), Err(e));
            assert_eq!(walked(past, Most::Whole(100)), Ok(Verdict::Spent));
            let got = pcurve_of(&c, &wall, over, res(1.0));
            if wide {
                let none = matches!(got, Err(PcurveError::NoClosedForm { .. }));
                assert!(none, "{swing}: {got:?}");
            } else {
                assert_eq!(got.unwrap_err(), e, "{swing}");
            }
            let got = pcurve_of(&past_the_plateau(swing, 0.04), &wall, over, res(1.0));
            assert!(matches!(got, Ok(Curve2::OnChart(_))), "{swing}: {got:?}");
        }
    }

    /// Row `PF11013`: a wide band's walk is bounded by the spans it covers and not by the curve's.
    /// Of a polyline of 65536 chords a part of 4096 that goes 0.9 of a turn and back has its exact
    /// pcurve, within a box or so a span; the same way over all of them is not tried, and fitted.
    #[test]
    fn a_wide_band_is_tried_for_the_spans_it_covers() {
        let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let wall = Surface::Cylinder(Cylinder::new(f, mm(1.0), Sense::Forward).unwrap());
        let (chart, axes) = (wall.chart().unwrap(), Axes::new(&f, Sense::Forward));
        let turn = wall.domain().u.period().unwrap();
        let there_and_back = |from: f64, to: f64| {
            let at = move |t: f64| {
                let part = ((t - from) / (to - from)).clamp(0.0, 1.0);
                Point2::new(turn * (0.02 + 1.8 * part.min(1.0 - part)), t)
            };
            chords(&wall, 1 << 16, at)
        };
        let part = span(0.5, 0.5 + 1.0 / 16.0);
        let c = there_and_back(part.min(), part.max());
        assert!(Most::whole(&c, part).is_some() && Most::whole(&c, span(0.0, 1.0)).is_none());
        let got = pcurve_of(&c, &wall, part, res(1e-5));
        assert!(matches!(got, Ok(Curve2::OnChart(_))), "{got:?}");
        let level = Point2::new(turn * 0.47, 0.0);
        let pc = OnChart::new(c.clone(), chart, part, [level; 2]).unwrap();
        let walked = |most| certify(&c, &pc, &axes, part, 1e-5, false, chart.periods(), most);
        assert_eq!(walked(Most::Whole(4095)), Ok(Verdict::Spent));
        assert_eq!(walked(Most::Whole(4096 + 64)), Ok(Verdict::Clear));

        let all = there_and_back(0.0, 1.0);
        let got = pcurve_of(&all, &wall, span(0.0, 1.0), res(1e-5));
        let none = matches!(got, Err(PcurveError::NoClosedForm { .. }));
        assert!(none, "{got:?}");
        // a span more than the boxes allowed, and as many
        let step = 1.0 / 65536.0;
        for (spans, tried) in [(16384.0, true), (16385.0, false)] {
            let over = span(0.25, 0.25 + spans * step);
            assert_eq!(Most::whole(&c, over).is_some(), tried, "{spans}");
        }
    }

    #[test]
    fn other_curves_go_through_the_chart() {
        let mut rng = Rng::new(0x9c_00c1);
        for _ in 0..40 {
            let f = frame(&mut rng, 1.0);
            let (o, x, y, z) = (f.origin(), *f.x(), *f.y(), *f.z());
            let r = 0.5 + 2.0 * rng.next_f64();
            let sphere = Surface::Sphere(Sphere::new(f, mm(r), Sense::Forward).unwrap());
            // The circle's axis, tilted 0.3 to 1.2 off the sphere's; its centre's height
            // keeps it clear of both poles (the pole is `tilt` from the axis, the circle's
            // angular radius is acos(h)).
            let tilt = 0.3 + 0.9 * rng.next_f64();
            let n = (z * fmath::cos(tilt) + x * fmath::sin(tilt))
                .normalized()
                .unwrap();
            let n = Vec3::from(n);
            let h = fmath::cos(tilt + 0.2 + 0.3 * rng.next_f64());
            let frame = Frame::new(o + n * (r * h), n, y).unwrap();
            let rho = r * (1.0 - h * h).sqrt();
            let sense = if rng.next_u64() & 1 == 0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            let c = Curve::Circle(Circle::new(frame, mm(rho), sense).unwrap());
            let lo = 6.0 * rng.next_f64() - 3.0;
            let over = span(lo, lo + 0.5 + 5.5 * rng.next_f64());
            let pc = exact(&c, &sphere, over, r);
            let Curve2::OnChart(o) = &pc else {
                panic!("{pc:?}");
            };
            let u0 = pc.point(over.min()).x;
            assert!((0.0..1.0).contains(&u0), "{u0} {:?}", o.reference());
            for i in 0..=20 {
                let t = over.min() + (over.max() - over.min()) * (f64::from(i) / 20.0);
                let j = pc.jet::<1>(t, Approach::Above);
                let sj = sphere.jet::<1>(j.point, [Approach::Above; 2]);
                let [d] = j.d;
                let chain = sj.get(1, 0).unwrap() * d.x + sj.get(0, 1).unwrap() * d.y;
                let [want] = c.jet::<1>(t, Approach::Above).d;
                assert!(
                    (chain - want).length() <= 1e-11 * r,
                    "{t}: {chain:?} {want:?}"
                );
            }
        }
    }

    /// A small circle through a sphere's pole: across it, the edge is split there; ending
    /// at it, `u` has no value at the end; the same circle clear of the pole goes through.
    #[test]
    fn a_curve_through_a_pole_is_split_there() {
        let f = Frame::WORLD;
        let (o, x, z) = (f.origin(), *f.x(), *f.z());
        let sphere = Surface::Sphere(Sphere::new(f, mm(1.0), Sense::Forward).unwrap());
        // Axis `alpha` off z, angular radius `alpha`: the circle meets the north pole at
        // `t = 0`, where its radial direction `w` points at the pole.
        let alpha: f64 = 0.7;
        let n = Vec3::from(
            (z * fmath::cos(alpha) + x * fmath::sin(alpha))
                .normalized()
                .unwrap(),
        );
        let w = Vec3::from(
            (z * fmath::sin(alpha) - x * fmath::cos(alpha))
                .normalized()
                .unwrap(),
        );
        let frame = Frame::new(o + n * fmath::cos(alpha), n, w).unwrap();
        let c = Curve::Circle(Circle::new(frame, mm(fmath::sin(alpha)), Sense::Forward).unwrap());
        assert!((c.point(0.0) - (o + z)).length() < 1e-15);
        let e = pcurve_of(&c, &sphere, span(-1.0, 1.5), res(TOL)).unwrap_err();
        let PcurveError::CrossesPole { at } = e else {
            panic!("{e:?}");
        };
        assert!(at.abs() < 1e-7, "{at}");
        let e = pcurve_of(&c, &sphere, span(0.0, 1.5), res(TOL)).unwrap_err();
        assert_eq!(e.name(), "pcurve_no_closed_form", "{e}");
        let pc = exact(&c, &sphere, span(0.5, 5.5), 1.0);
        assert!(matches!(pc, Curve2::OnChart(_)), "{pc:?}");
    }

    /// The circle on the unit sphere about the axis `alpha` off z with angular radius
    /// `beta`: it comes within angle `|alpha - beta|` of the north pole at `t = 0`.
    fn about(alpha: f64, beta: f64) -> Curve {
        let f = Frame::WORLD;
        let (o, x, z) = (f.origin(), *f.x(), *f.z());
        let n = Vec3::from(
            (z * fmath::cos(alpha) + x * fmath::sin(alpha))
                .normalized()
                .unwrap(),
        );
        let w = Vec3::from(
            (z * fmath::sin(alpha) - x * fmath::cos(alpha))
                .normalized()
                .unwrap(),
        );
        let frame = Frame::new(o + n * fmath::cos(beta), n, w).unwrap();
        Curve::Circle(Circle::new(frame, mm(fmath::sin(beta)), Sense::Forward).unwrap())
    }

    fn unit_sphere() -> Surface {
        Surface::Sphere(Sphere::new(Frame::WORLD, mm(1.0), Sense::Forward).unwrap())
    }

    /// A circle passing within `d` of the unit sphere's pole: refused as crossing it while
    /// `d` is within the tolerance (`5e-6`), accepted and lifting past it. Over a whole turn
    /// the nearest approach is at the span's ends, which is no closed form while within the
    /// tolerance. Both sides of the pole: the circle about it (`beta > alpha`, winding once)
    /// and beside it.
    #[test]
    fn near_pole_circles_are_refused_or_accepted_by_their_distance() {
        let sphere = unit_sphere();
        let tol = 5e-6;
        for d in [1e-9, 1e-8, 1e-7, 1e-6, 4e-6, 6e-6, 1e-5, 1e-4, 1e-3] {
            for sgn in [1.0, -1.0] {
                let c = about(0.7, 0.7 - sgn * d);
                for (lo, hi) in [(-1.0, 1.5), (-0.3, 0.2), (0.0, TAU)] {
                    let over = span(lo, hi);
                    let got = pcurve_of(&c, &sphere, over, res(tol));
                    if d < tol {
                        match got {
                            Err(PcurveError::CrossesPole { at }) if lo < 0.0 => {
                                assert!(at.abs() < 1e-9, "{d} {lo}: {at}");
                            }
                            Err(PcurveError::NoClosedForm { .. }) if lo == 0.0 => {}
                            other => panic!("{d} {sgn} [{lo}, {hi}]: {other:?}"),
                        }
                    } else {
                        let pc = got.unwrap_or_else(|e| panic!("{d} {sgn} [{lo}, {hi}]: {e}"));
                        assert!(matches!(pc, Curve2::OnChart(_)), "{pc:?}");
                        lifts(&c, &sphere, &pc, over, 1.0);
                        // The lift is continuous through the near approach, where the
                        // azimuth turns fastest.
                        for i in 0..=2000 {
                            let t = -1e-3 + 2e-3 * f64::from(i) / 2000.0;
                            if lo < t && t < hi {
                                let got = sphere.point(pc.point(t));
                                assert!((got - c.point(t)).length() <= 1e-12, "{d}: {t}");
                            }
                        }
                    }
                }
            }
        }
    }

    /// PF6288: on a sphere of radius 10, a circle whose plane passes the poles 9.9e-6 to one
    /// side is within `NEAR` of the meridian there, and leaves it by that all along. Past the
    /// tolerance (`5e-6`) it takes the chart's form, chosen before any is built, whichever way
    /// the circle is off: beside the centre, or leaning past it. Within the tolerance it is
    /// the meridian: refused where it crosses a pole, and taken from pole to pole. A true
    /// meridian is one as before.
    #[test]
    fn a_circle_beside_a_meridian_takes_the_chart_past_the_tolerance() {
        let (r, zone) = (10.0, 1e-5);
        let sphere = Surface::Sphere(Sphere::new(Frame::WORLD, mm(r), Sense::Forward).unwrap());
        let section = |off: f64, lean: f64| {
            let n = Vec3::new(fmath::cos(lean), 0.0, fmath::sin(lean));
            let at = Frame::new(Point3::ORIGIN + n * off, n, Vec3::Y).unwrap();
            let rho = (r * r - off * off).sqrt();
            Curve::Circle(Circle::new(at, mm(rho), Sense::Forward).unwrap())
        };
        // Parameter 0 is at `y = r`, on the equator: the poles stand a quarter turn each side.
        let whole = span(-0.3, TAU - 0.3);
        let half = span(FRAC_PI_2, 3.0 * FRAC_PI_2);
        let tol = res(0.5 * zone);
        for (off, lean) in [
            (0.51 * zone, 0.0),
            (0.99 * zone, 0.0),
            (-0.99 * zone, 0.0),
            (zone, 0.0),
            (0.0, 0.99 * zone / r),
            (0.7 * zone, 0.1 * zone / r),
            (0.0, 0.52 * zone / r),
            (0.0, -0.52 * zone / r),
        ] {
            let c = section(off, lean);
            let pc =
                pcurve_of(&c, &sphere, whole, tol).unwrap_or_else(|e| panic!("{off} {lean}: {e}"));
            assert!(matches!(pc, Curve2::OnChart(_)), "{off} {lean}: {pc:?}");
            lifts(&c, &sphere, &pc, whole, r);
        }
        for (off, lean) in [
            (0.0, 0.0),
            (1e-12, 0.0),
            (0.3 * zone, 0.0),
            (0.49 * zone, 0.0),
            (0.0, 0.46 * zone / r),
            (0.0, -0.46 * zone / r),
            (0.3 * zone, 0.1 * zone / r),
        ] {
            let c = section(off, lean);
            let e = pcurve_of(&c, &sphere, whole, tol).unwrap_err();
            assert!(
                matches!(e, PcurveError::CrossesPole { .. }),
                "{off} {lean}: {e}"
            );
            let (pc, _) = pcurve_standing(&c, &sphere, half, tol).unwrap();
            assert!(matches!(pc, Curve2::AngleLine(_)), "{off} {lean}: {pc:?}");
        }
        // Beside the pole by more than the tolerance and ending there: neither the meridian
        // nor, its angle having no value at the pole, the chart's.
        let e = pcurve_of(&section(0.51 * zone, 0.0), &sphere, half, tol);
        assert!(!matches!(e, Ok(Curve2::AngleLine(_))), "{e:?}");
    }

    /// PF6288: what [`beside_meridian`] bounds. A great circle leaning by `lean` leaves the
    /// meridian by `r lean |sin t|`, most at the poles; sampled from an eighth of a half turn,
    /// the poles stand midway between samples, each of which reads only `cos(pi / 8)` of it.
    /// At 0.52 of the zone every sample is within half the zone and the circle is not; at 0.46
    /// the whole of it is. The same beside the centre, both ways, and all of it with the
    /// sphere far from the origin.
    #[test]
    fn a_circle_off_a_meridian_between_its_samples_is_not_taken_for_it() {
        let (r, zone) = (10.0, 1e-5);
        for o in [Point3::ORIGIN, Point3::new(3e5, -2e5, 1e5)] {
            let at = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
            let sphere = Surface::Sphere(Sphere::new(at, mm(r), Sense::Forward).unwrap());
            let beside = |off: f64, lean: f64, sense: Sense, tol: f64| {
                let n = Vec3::new(fmath::cos(lean), 0.0, fmath::sin(lean));
                let at = Frame::new(o + n * off, n, Vec3::Y).unwrap();
                let c = Circle::new(at, mm((r * r - off * off).sqrt()), sense).unwrap();
                let ts = samples(span(FRAC_PI_4 / 2.0, FRAC_PI_4 / 2.0 + TAU));
                beside_meridian(&Curve::Circle(c), &sphere, &ts, tol)
            };
            for sense in [Sense::Forward, Sense::Reversed] {
                for way in [1.0, -1.0] {
                    let lean = |k: f64| way * k * zone / r;
                    let half = 0.5 * zone;
                    // The samples alone would pass this one.
                    assert!(0.52 * zone * fmath::cos(FRAC_PI_4 / 2.0) < half);
                    assert!(beside(0.0, lean(0.52), sense, half), "{o:?} {way}");
                    assert!(!beside(0.0, lean(0.46), sense, half), "{o:?} {way}");
                    assert!(beside(way * 0.501 * zone, 0.0, sense, half), "{o:?} {way}");
                    assert!(!beside(way * 0.499 * zone, 0.0, sense, half), "{o:?} {way}");
                }
                // A true meridian is one down to the rounding, never below it.
                assert!(!beside(0.0, 0.0, sense, 1e-8), "{o:?}");
                assert!(!beside(0.0, 0.0, sense, 0.0), "{o:?}");
            }
        }
        // A sphere whose coordinates round by more than the tolerance: its own seam is still
        // its meridian (`scx-lab`'s spheres at 2^511).
        for d in [1e10, 1e12, fmath::powi(2.0, 511)] {
            let o = Point3::new(d, 0.0, 0.0);
            let sphere = Sphere::new(
                Frame::new(o, Vec3::Z, Vec3::Y).unwrap(),
                mm(r),
                Sense::Forward,
            );
            let c = Circle::new(
                Frame::new(o, Vec3::X, -Vec3::Z).unwrap(),
                mm(r),
                Sense::Forward,
            );
            let beside = beside_meridian(
                &Curve::Circle(c.unwrap()),
                &Surface::Sphere(sphere.unwrap()),
                &samples(span(0.0, PI)),
                0.5 * zone,
            );
            assert!(!beside, "{d:e}");
        }
    }

    /// The same far from the origin, where the coordinates round by more than the tolerance
    /// along the axis and not at all across it: a whole turn 6e-6 beside the axis is no
    /// meridian under 5e-6, and takes the chart's form; nor is a circle leaning by 0.52 of
    /// the zone, which only its samples would pass.
    #[test]
    fn far_along_the_axis_a_circle_beside_it_is_still_no_meridian() {
        let (r, off, tol) = (10.0_f64, 6e-6, 5e-6);
        let o = Point3::new(0.0, 0.0, 1e10);
        let sphere = Surface::Sphere(
            Sphere::new(
                Frame::new(o, Vec3::Z, Vec3::X).unwrap(),
                mm(r),
                Sense::Forward,
            )
            .unwrap(),
        );
        let circle = |at: Point3, n: Vec3, radius: f64| {
            let at = Frame::new(at, n, Vec3::Y).unwrap();
            Curve::Circle(Circle::new(at, mm(radius), Sense::Forward).unwrap())
        };
        let over = span(-0.3, TAU - 0.3);
        let c = circle(
            Point3::new(off, 0.0, 1e10),
            Vec3::X,
            (r * r - off * off).sqrt(),
        );
        assert!(beside_meridian(&c, &sphere, &samples(over), tol));
        let pc = pcurve_of(&c, &sphere, over, res(tol)).unwrap();
        assert!(matches!(pc, Curve2::OnChart(_)), "{pc:?}");
        let lean = 0.52 * 2.0 * tol / r;
        let c = circle(o, Vec3::new(fmath::cos(lean), 0.0, fmath::sin(lean)), r);
        let ts = samples(span(FRAC_PI_4 / 2.0, FRAC_PI_4 / 2.0 + TAU));
        assert!(beside_meridian(&c, &sphere, &ts, tol));
    }

    /// A circle that stays off the pole by less than rounding can resolve: the walk gives
    /// up with [`PcurveError::Undecided`] (an axis check), not a pass. Just past it, it is
    /// accepted.
    #[test]
    fn an_approach_within_rounding_of_the_tolerance_is_undecided() {
        let sphere = unit_sphere();
        let c = about(0.7, 0.7 - 1e-3);
        let p = c.point(0.0);
        let rho = fmath::hypot(p.x, p.y);
        let e = pcurve_of(&c, &sphere, span(-1.0, 1.5), res(rho * (1.0 - 1e-15))).unwrap_err();
        let PcurveError::Undecided { at, check } = e else {
            panic!("{e:?}");
        };
        assert_eq!(check, Check::Axis);
        assert!(at.abs() < 1e-6, "{at}");
        assert_eq!(e.kind(), ErrorKind::Unsupported);
        assert_eq!(e.name(), "pcurve_undecided");
        assert!(e.to_string().contains("axis"), "{e}");
        let pc = pcurve_of(&c, &sphere, span(-1.0, 1.5), res(rho * (1.0 - 1e-6))).unwrap();
        lifts(&c, &sphere, &pc, span(-1.0, 1.5), 1.0);
    }

    /// The walk's band rule, given straight to `certify`: the parallel at height 0.6 with a
    /// constant reference (its start), so its lifted azimuth runs from the line by the
    /// fraction of a turn swept. Just under half a turn is clear, just over is the band's
    /// refusal; a circle through the pole is a crossing.
    #[test]
    fn the_band_and_the_axis_are_certified() {
        let sphere = unit_sphere();
        let chart = sphere.chart().unwrap();
        let axes = Axes::new(chart.frame(), chart.sense());
        let periods = chart.periods();
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.6), Vec3::Z, Vec3::X).unwrap();
        let c = Curve::Circle(Circle::new(frame, mm(0.8), Sense::Forward).unwrap());
        let start = chart.inverse(c.point(0.0));
        for (half, want) in [(0.5 - 1e-6, Verdict::Clear), (0.5 + 1e-6, Verdict::Band)] {
            let over = span(0.0, TAU * half);
            let pc = OnChart::new(c.clone(), chart, over, [start, start]).unwrap();
            let got = certify(&c, &pc, &axes, over, 1e-9, true, periods, Most::EachSpan).unwrap();
            assert_eq!(got, want, "{half}");
        }
        let c = about(0.7, 0.7);
        let over = span(-1.0, 1.5);
        let r = chart.inverse(c.point(-1.0));
        let pc = OnChart::new(c.clone(), chart, over, [r, r]).unwrap();
        let e = certify(&c, &pc, &axes, over, 1e-9, true, periods, Most::EachSpan).unwrap_err();
        let PcurveError::CrossesPole { at } = e else {
            panic!("{e:?}");
        };
        assert!(at.abs() < 1e-7, "{at}");
    }

    /// The same pair gives the same pcurve, to the bit, every time.
    #[test]
    fn certified_pcurves_are_deterministic() {
        let sphere = unit_sphere();
        for d in [1e-5, 1e-3] {
            let c = about(0.7, 0.7 - d);
            let over = span(-1.0, 1.5);
            let a = pcurve_of(&c, &sphere, over, res(5e-6)).unwrap();
            let b = pcurve_of(&c, &sphere, over, res(5e-6)).unwrap();
            for i in 0..=50 {
                let t = -1.0 + 2.5 * f64::from(i) / 50.0;
                let (p, q) = (a.point(t), b.point(t));
                assert_eq!(
                    (p.x.to_bits(), p.y.to_bits()),
                    (q.x.to_bits(), q.y.to_bits())
                );
            }
        }
    }

    /// The image of `pc` lands on the surface's nearest point to the curve over a fine
    /// sampling, within `tol`.
    fn projects(curve: &Curve, surface: &Surface, pc: &Curve2, over: Extent1d, tol: f64) {
        for i in 0..=100 {
            let t = over.min() + (over.max() - over.min()) * (f64::from(i) / 100.0);
            let p = curve.point(t);
            let foot = nearest(surface, p).unwrap();
            let miss = (surface.point(pc.point(t)) - foot).length();
            assert!(miss <= tol, "{curve:?} on {surface:?} at {t}: {miss}");
        }
    }

    /// A curve off a surface by `d`, within the reach, gets its closest-point projection: a
    /// line over a plane (the affine uv), a circle round a cylinder's axis (its parallel), a
    /// circle off a cylinder's axis in a plane across it (the chart), and a great circle of
    /// a sphere of radius `r + d` (its meridian). Each is the projection to rounding, and on
    /// the surface the two functions agree.
    #[test]
    fn a_curve_off_the_surface_is_given_its_projection() {
        let d = 9e-6;
        let r = res(5e-6);
        let within = mm(1e-5);
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let line =
            Curve::Line(Line::new(Point3::new(0.0, 0.0, d), Vec3::new(1.0, 2.0, 0.0)).unwrap());
        assert_eq!(
            pcurve_of(&line, &plane, span(0.0, 1.0), r)
                .unwrap_err()
                .name(),
            "pcurve_not_on_surface"
        );
        let pc = pcurve_of_projection(&line, &plane, span(0.0, 1.0), r, within).unwrap();
        projects(&line, &plane, &pc, span(0.0, 1.0), 1e-15);
        let on = Curve::Line(Line::new(Point3::ORIGIN, Vec3::new(1.0, 2.0, 0.0)).unwrap());
        assert_eq!(
            pcurve_of_projection(&on, &plane, span(0.0, 1.0), r, within),
            pcurve_of(&on, &plane, span(0.0, 1.0), r)
        );
        let cyl = Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(1.0), Sense::Forward).unwrap());
        let round = |o: Point3, rho: f64| {
            Curve::Circle(
                Circle::new(
                    Frame::new(o, Vec3::Z, Vec3::X).unwrap(),
                    mm(rho),
                    Sense::Forward,
                )
                .unwrap(),
            )
        };
        let wide = round(Point3::new(0.0, 0.0, 0.5), 1.0 + d);
        let pc = pcurve_of_projection(&wide, &cyl, span(0.0, PI), r, within).unwrap();
        assert!(matches!(pc, Curve2::AngleLine(_)), "{pc:?}");
        projects(&wide, &cyl, &pc, span(0.0, PI), 1e-14);
        let shifted = round(Point3::new(d, 0.0, 0.5), 1.0);
        let pc = pcurve_of_projection(&shifted, &cyl, span(0.0, PI), r, within).unwrap();
        assert!(matches!(pc, Curve2::OnChart(_)), "{pc:?}");
        projects(&shifted, &cyl, &pc, span(0.0, PI), 1e-14);
        let sphere = Surface::Sphere(Sphere::new(Frame::WORLD, mm(1.0), Sense::Forward).unwrap());
        let meridian = Curve::Circle(
            Circle::new(
                Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::Z).unwrap(),
                mm(1.0 + d),
                Sense::Forward,
            )
            .unwrap(),
        );
        let over = span(0.1, PI - 0.1);
        let pc = pcurve_of_projection(&meridian, &sphere, over, r, within).unwrap();
        projects(&meridian, &sphere, &pc, over, 1e-14);
        // Pole to pole: at each pole every `u` is the one nearest point.
        let over = span(0.0, PI);
        let pc = pcurve_of_projection(&meridian, &sphere, over, r, within).unwrap();
        projects(&meridian, &sphere, &pc, over, 1e-14);
    }

    /// The flat projection (PF3558): the projection's closed forms, and the chart's on a
    /// cylinder (an isometry), as [`pcurve_of_projection`] gives them; on a sphere, where that
    /// one takes the chart's form, the closed form's miss instead: a ball's circle cut by a
    /// plane `e` beside its pole (a block's face, the F1 scene of crevice-far-review-2), whose
    /// meridian misses it by `e`.
    #[test]
    fn a_flat_projection_takes_the_chart_form_only_on_a_flat_chart() {
        let r = res(5e-6);
        let within = mm(2e-5);
        let d = 8e-6;
        let cyl = Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(1.0), Sense::Forward).unwrap());
        let round = |o: Point3, n: Vec3, x: Vec3, rho: f64| {
            Curve::Circle(
                Circle::new(Frame::new(o, n, x).unwrap(), mm(rho), Sense::Forward).unwrap(),
            )
        };
        let wide = round(Point3::new(0.0, 0.0, 0.5), Vec3::Z, Vec3::X, 1.0 + d);
        let over = span(0.0, PI);
        assert_eq!(
            flat_projection(&wide, &cyl, over, r, within),
            pcurve_of_projection(&wide, &cyl, over, r, within)
        );
        let shifted = round(Point3::new(d, 0.0, 0.5), Vec3::Z, Vec3::X, 1.0);
        let any = pcurve_of_projection(&shifted, &cyl, over, r, within).unwrap();
        assert!(matches!(any, Curve2::OnChart(_)), "{any:?}");
        assert_eq!(flat_projection(&shifted, &cyl, over, r, within), Ok(any));
        let rr = 20.0;
        let ball = Surface::Sphere(Sphere::new(Frame::WORLD, mm(rr), Sense::Forward).unwrap());
        let e_off = 1.3e-5;
        let cut = round(
            Point3::new(e_off, 0.0, 0.0),
            Vec3::X,
            Vec3::Z,
            (rr * rr - e_off * e_off).sqrt(),
        );
        let over = span(0.1, PI - 0.1);
        let any = pcurve_of_projection(&cut, &ball, over, r, within).unwrap();
        assert!(matches!(any, Curve2::OnChart(_)), "{any:?}");
        let e = flat_projection(&cut, &ball, over, r, within).unwrap_err();
        assert_eq!(e.name(), "pcurve_inexact", "{e}");
    }

    /// What it refuses: a sample past the reach, a cone's ruling stood off it (its closed
    /// form and chart keep the height, missing the nearest point by `d tan` of the
    /// half-angle), and a circle round a cylinder's axis on the axis (no one nearest point).
    #[test]
    fn a_projection_it_cannot_give_is_typed() {
        let r = res(5e-6);
        let within = mm(1e-5);
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let far = Curve::Line(Line::new(Point3::new(0.0, 0.0, 2e-5), Vec3::X).unwrap());
        let e = pcurve_of_projection(&far, &plane, span(0.0, 1.0), r, within).unwrap_err();
        assert_eq!(e.name(), "pcurve_not_on_surface");
        // A half-angle of 45 degrees, so a ruling 9e-6 off misses by 9e-6.
        let cone =
            Surface::Cone(Cone::new(Frame::WORLD, mm(1.0), FRAC_PI_4, Sense::Forward).unwrap());
        let n = Vec3::new(1.0, 0.0, -1.0) * (1.0 / 2.0_f64.sqrt());
        let ruling = Curve::Line(
            Line::new(
                Point3::new(1.0, 0.0, 0.0) + n * 9e-6,
                Vec3::new(1.0, 0.0, 1.0),
            )
            .unwrap(),
        );
        let e = pcurve_of_projection(&ruling, &cone, span(0.0, 1.0), r, within).unwrap_err();
        assert_eq!(e.name(), "pcurve_inexact", "{e}");
        // Past the tolerance (a radius of 5e-6 is within it, and its seam is exact) but
        // within reach: every point of the axis has a circle of feet.
        let tiny =
            Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(8e-6), Sense::Forward).unwrap());
        let axis = Curve::Line(Line::new(Point3::ORIGIN, Vec3::Z).unwrap());
        let e = pcurve_of_projection(&axis, &tiny, span(0.0, 1.0), r, within).unwrap_err();
        assert_eq!(e.name(), "pcurve_no_closed_form", "{e}");
    }

    // ---- row PF1135: rims and turned generator lines on a procedural revolution

    /// A skew line about a tilted axis (a hyperboloid of one sheet), as procedural's tests.
    fn hyperboloid() -> Surface {
        let r = Revolution::new(
            &Curve::Line(
                Line::through(Point3::new(1.0, 2.0, 3.0), Point3::new(-1.0, 5.0, 4.0)).unwrap(),
            ),
            span(-0.5, 2.0),
            Point3::new(0.5, 0.25, -1.0),
            Vec3::new(1.0, 1.0, 1.0),
        )
        .unwrap();
        Surface::Procedural(Procedural::new(r).unwrap().into())
    }

    fn revolution(s: &Surface) -> &Revolution {
        let Surface::Procedural(p) = s else {
            unreachable!()
        };
        let Definition::Revolution(r) = p.definition() else {
            unreachable!()
        };
        r
    }

    /// The rim of `s` through its point at `(0, v)`, its frame's `x` at angle `start` from
    /// the generator's radial direction and its turn `sense` about the axis.
    fn rim(s: &Surface, v: f64, start: f64, sense: Sense) -> Curve {
        let r = revolution(s);
        let (o, z) = (r.origin(), r.axis().as_vec());
        let w = s.point(Point2::new(0.0, v)) - o;
        let h = w.dot(z);
        let rg = w - z * h;
        let x0 = rg.normalized().unwrap().as_vec();
        let y0 = z.cross(x0);
        let x = x0 * fmath::cos(start) + y0 * fmath::sin(start);
        let fz = match sense {
            Sense::Forward => z,
            Sense::Reversed => -z,
        };
        let f = Frame::new(o + z * h, fz, x).unwrap();
        Curve::Circle(Circle::new(f, mm(rg.length()), Sense::Forward).unwrap())
    }

    #[test]
    fn a_rim_of_a_revolution_is_an_angle_line_over_any_part_of_the_turn() {
        let s = hyperboloid();
        // The range's ends (a revolved sheet's rims) and a rim cut inside it.
        for v in [-0.5, 2.0, 0.7] {
            for sense in [Sense::Forward, Sense::Reversed] {
                for start in [0.0, 1.1, -2.5] {
                    let c = rim(&s, v, start, sense);
                    for over in [
                        span(0.0, TAU),
                        span(0.3, 2.0),
                        span(-1.0, 4.0),
                        span(5.0, 7.5),
                    ] {
                        let pc = exact(&c, &s, over, 10.0);
                        assert!(matches!(pc, Curve2::AngleLine(_)), "{pc:?}");
                        let u0 = pc.point(over.min()).x;
                        // In the window, to the seam's rounding (as a cylinder's parallel).
                        assert!((-1e-12..=1.0).contains(&u0), "window: {u0}");
                    }
                }
            }
        }
    }

    #[test]
    fn a_turned_generator_line_of_a_revolution_is_a_line_at_fixed_u() {
        let s = hyperboloid();
        for u in [0.0, 0.13, 0.5, 0.97] {
            for (v0, v1) in [(-0.5, 2.0), (1.5, 0.1), (0.2, 0.25)] {
                let (a, b) = (s.point(Point2::new(u, v0)), s.point(Point2::new(u, v1)));
                let l = Curve::Line(Line::through(a, b).unwrap());
                let pc = exact(&l, &s, span(0.0, 1.0), 10.0);
                let Curve2::Line(pl) = pc else {
                    panic!("{pc:?}")
                };
                assert_eq!(pl.direction().x, 0.0);
                // At u, or a whole turn aside at the seam's rounding.
                let off = pl.origin().x - u;
                assert!((off - off.round()).abs() <= 1e-12, "{u}: {pl:?}");
            }
        }
    }

    #[test]
    fn a_steep_generator_turned_reads_its_angle_from_the_height() {
        // A line much steeper than it is wide about z (a narrow cone's ruling, apex off the
        // range), and a generator square to the axis (a flat ring).
        let gens = [
            (Point3::new(1.0, 0.0, 0.0), Point3::new(1.2, 0.3, 5.0)),
            (Point3::new(1.0, 0.5, 0.0), Point3::new(3.0, 0.5, 0.0)),
        ];
        for (p, q) in gens {
            let g = Curve::Line(Line::through(p, q).unwrap());
            let r = Revolution::new(&g, span(0.0, 1.0), Point3::ORIGIN, Vec3::Z).unwrap();
            let s = Surface::Procedural(Procedural::new(r).unwrap().into());
            for u in [0.2, 0.75] {
                let (a, b) = (s.point(Point2::new(u, 0.9)), s.point(Point2::new(u, 0.1)));
                let l = Curve::Line(Line::through(a, b).unwrap());
                assert!(matches!(
                    exact(&l, &s, span(0.0, 1.0), 5.0),
                    Curve2::Line(_)
                ));
            }
            for v in [0.0, 1.0, 0.4] {
                let c = rim(&s, v, 0.4, Sense::Forward);
                let pc = exact(&c, &s, span(0.0, TAU), 5.0);
                assert!(matches!(pc, Curve2::AngleLine(_)), "{pc:?}");
            }
        }
    }

    #[test]
    fn pieces_of_one_circle_off_a_rim_meet_in_uv_read_about_its_centre() {
        // PF4544: a unit circle about z standing `3e-6` off a unit rim, split at `t = 2`:
        // the two pieces' rim pcurves meet there, and each stands within the offset.
        let at = |phi: f64| Point3::new(fmath::cos(phi), fmath::sin(phi), 0.0);
        let f = Frame::new(Point3::new(0.0, 3e-6, 0.0), Vec3::Z, Vec3::X).unwrap();
        let c = Curve::Circle(Circle::new(f, mm(1.0), Sense::Forward).unwrap());
        let range = span(0.0, TAU);
        let piece = |over: Extent1d| conic_copy(&c, over, range, at, AngleAxis::V, 0.0).unwrap();
        let (a, b) = (piece(span(0.5, 2.0)), piece(span(2.0, 3.5)));
        let gap = (a.point(2.0) - b.point(2.0)).length();
        assert!(gap <= 1e-12, "{gap}");
        for (pc, t) in [(&a, 0.5), (&a, 2.0), (&b, 3.5)] {
            let q = pc.point(t);
            let off = (at(TURN.angle(q.y)) - c.point(t)).length();
            assert!(off <= 3.1e-6, "{t}: {off}");
        }
    }

    #[test]
    fn an_ellipse_generators_rims_are_angle_lines_at_its_ends() {
        // A quarter ellipse in the xz half-plane about z: rims at its two ends.
        let f = Frame::new(Point3::new(3.0, 0.0, 0.0), Vec3::Y, Vec3::X).unwrap();
        let e = Curve::Ellipse(Ellipse::new(f, mm(1.0), mm(2.0), Sense::Forward).unwrap());
        let r = Revolution::new(&e, span(0.0, FRAC_PI_2), Point3::ORIGIN, Vec3::Z).unwrap();
        let s = Surface::Procedural(Procedural::new(r).unwrap().into());
        for v in [0.0, 0.25] {
            let c = rim(&s, v, 0.0, Sense::Forward);
            let pc = exact(&c, &s, span(0.5, 6.0), 5.0);
            assert!(matches!(pc, Curve2::AngleLine(_)), "{pc:?}");
        }
    }

    #[test]
    fn a_quadratic_spline_generators_rims_inside_its_range_are_angle_lines() {
        // Two spans: a parabola's spline (polynomial) and a rational span after it, about a
        // tilted axis; rims cut at heights inside each span and at a knot, and a circle at a
        // height the generator reaches but at another radius (none).
        let pts = vec![
            [1.0, 0.0, 0.0],
            [2.0, 0.0, 1.0],
            [3.0, 0.0, 4.0],
            [3.5, 0.0, 6.0],
            [3.0, 0.5, 7.0],
        ];
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
        for weights in [None, Some(vec![1.0, 1.0, 1.0, 0.7, 1.0])] {
            let n = NurbsCurve::new(knots.clone(), pts.clone(), weights).unwrap();
            let g = Curve::Nurbs(Arc::new(n));
            let axis = Vec3::new(0.1, -0.2, 1.0);
            let r = Revolution::new(&g, span(0.0, 2.0), Point3::new(-0.5, 0.2, 0.0), axis).unwrap();
            let s = Surface::Procedural(Procedural::new(r).unwrap().into());
            for v in [0.3, 0.77, 1.0, 1.45] {
                let c = rim(&s, v, 0.6, Sense::Forward);
                let pc = exact(&c, &s, span(0.0, TAU), 5.0);
                let Curve2::AngleLine(_) = pc else {
                    panic!("{v}: {pc:?}")
                };
                // At the rim's `v`, to rounding.
                let at = pc.point(1.0).y;
                assert!((at - v).abs() <= 1e-9, "{v}: {at}");
            }
            let c = rim(&s, 0.5, 0.0, Sense::Forward);
            let Curve::Circle(k) = &c else { unreachable!() };
            let wide = Circle::new(*k.frame(), mm(k.radius().mm() + 0.3), Sense::Forward).unwrap();
            assert!(pcurve_of(&Curve::Circle(wide), &s, span(0.0, 1.0), res(1e-9)).is_err());
        }
    }

    #[test]
    fn curves_off_a_revolution_have_no_closed_form() {
        let s = hyperboloid();
        // A circle about the axis off the surface, and a line through two surface points
        // at different u (a chord, not a ruling).
        let r = revolution(&s);
        let (o, z) = (r.origin(), r.axis().as_vec());
        let f = Frame::new(o + z * 3.0, z, z.cross(Vec3::X)).unwrap();
        let off = Curve::Circle(Circle::new(f, mm(0.5), Sense::Forward).unwrap());
        let chord = Curve::Line(
            Line::through(
                s.point(Point2::new(0.1, 0.0)),
                s.point(Point2::new(0.4, 1.0)),
            )
            .unwrap(),
        );
        for c in [off, chord] {
            assert!(pcurve_of(&c, &s, span(0.0, 1.0), res(1e-9)).is_err());
        }
    }

    /// A NURBS generator's own edge on its revolution (row PF1135): the net's rows at `u = 0`
    /// and `u = 1` are both the generator; the net is clamped over the turn, so the period is
    /// the surface's, and the edge is the line `u = 0`. The turned copy is the row at a
    /// quarter.
    #[test]
    fn a_nurbs_generator_on_its_revolution_is_the_line_at_u_zero() {
        let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let pts = vec![
            [3.0, 0.0, 4.0],
            [3.0, 2.0, 4.0],
            [0.0, 2.0, 4.0],
            [-3.0, 2.0, 4.0],
            [-3.0, 0.0, 4.0],
        ];
        let c = NurbsCurve::new(k, pts, Some(vec![1.0, w, 1.0, w, 1.0])).unwrap();
        let g = Curve::Nurbs(Arc::new(c));
        let r = Revolution::new(&g, span(0.0, 2.0), Point3::new(0.0, -1.0, 4.0), Vec3::X).unwrap();
        let s = Surface::Procedural(Procedural::new(r).unwrap().into());
        let pc = exact(&g, &s, span(0.0, 2.0), 10.0);
        let Curve2::Line(l) = pc else {
            panic!("{pc:?}")
        };
        assert_eq!((l.origin().x, l.direction().x), (0.0, 0.0));
        let Surface::Procedural(p) = &s else {
            unreachable!()
        };
        let turned = Curve::Nurbs(Arc::new(p.net().iso(ParamAxis::U, 0.25).unwrap()));
        let pc = exact(&turned, &s, span(0.0, 2.0), 10.0);
        assert!(
            matches!(pc, Curve2::Line(l) if l.origin().x == 0.25),
            "{pc:?}"
        );
    }

    /// The generator's seam written over a domain of its own (a STEP B-spline over `[0, 1]`
    /// on a generator over `[0, 2]`): the line `u = 0` with `v` running twice as fast
    /// (row PF1135).
    #[test]
    fn a_generator_seam_over_its_own_domain_is_a_line_at_u_zero() {
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let pts = vec![
            [3.0, 0.0, 4.0],
            [3.0, 2.0, 4.0],
            [0.0, 2.0, 4.0],
            [-3.0, 2.0, 4.0],
            [-3.0, 0.0, 4.0],
        ];
        let wts = Some(vec![1.0, w, 1.0, w, 1.0]);
        let net = |k: Vec<f64>| {
            let k = KnotVector::new(2, k).unwrap();
            Curve::Nurbs(Arc::new(
                NurbsCurve::new(k, pts.clone(), wts.clone()).unwrap(),
            ))
        };
        let g = net(vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]);
        let r = Revolution::new(&g, span(0.0, 2.0), Point3::new(0.0, -1.0, 4.0), Vec3::X).unwrap();
        let s = Surface::Procedural(Procedural::new(r).unwrap().into());
        let seam = net(vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]);
        let pc = exact(&seam, &s, span(0.0, 1.0), 10.0);
        let Curve2::Line(l) = pc else {
            panic!("{pc:?}")
        };
        assert_eq!(l.origin().x, 0.0);
        assert!((l.direction().y - 2.0).abs() < 1e-12, "{l:?}");
    }

    /// An ellipse generator's copies on its revolution (row PF1135): the generator itself
    /// and its quarter-turned copy over part of its range are angle lines along `v` at
    /// `u = 0` and `u = 1/4`; the copy run past the generator's range is not on the face's
    /// surface and has no closed form.
    #[test]
    fn an_ellipse_generators_copies_are_angle_lines_along_v() {
        let f = Frame::new(Point3::new(3.0, 0.0, 0.0), Vec3::Y, Vec3::X).unwrap();
        let e = Curve::Ellipse(Ellipse::new(f, mm(1.0), mm(2.0), Sense::Forward).unwrap());
        let r = Revolution::new(&e, span(0.0, FRAC_PI_2), Point3::ORIGIN, Vec3::Z).unwrap();
        let s = Surface::Procedural(Procedural::new(r).unwrap().into());
        let u_of = |pc: &Curve2| match pc {
            Curve2::AngleLine(l) => l.point(0.7).x,
            _ => panic!("{pc:?}"),
        };
        let pc = exact(&e, &s, span(0.0, FRAC_PI_2), 5.0);
        assert!(u_of(&pc).abs() < 1e-12, "{pc:?}");
        let fq = Frame::new(Point3::new(0.0, 3.0, 0.0), -Vec3::X, Vec3::Y).unwrap();
        let q = Curve::Ellipse(Ellipse::new(fq, mm(1.0), mm(2.0), Sense::Forward).unwrap());
        let pc = exact(&q, &s, span(0.2, 1.0), 5.0);
        assert!((u_of(&pc) - 0.25).abs() < 1e-12, "{pc:?}");
        assert!(pcurve_of(&q, &s, span(FRAC_PI_2 + 0.2, 3.0), res(1e-9)).is_err());
    }

    /// Row PF1180: a circle on the revolution of its own NURBS form (`Curve::nurbs_form`,
    /// the form's arc parameter, not the angle) is the exact angle line along `v` at the
    /// form's parameter, for the generator itself, a copy turned a third of the way round
    /// (its `u` the turn's arc parameter of that angle) and a part of either, with the arc
    /// reaching past a half turn; the same form moved onto the circle's interval
    /// (`nurbs_over`, a rescaled parameter) has no closed form.
    #[test]
    fn a_circle_on_the_revolution_of_its_own_form_is_an_angle_line_along_v() {
        // In the xz plane about z: the circle of radius 2 about (0.5, 0, 0), a spindle's
        // outer arc from below the x axis round past the top.
        let f = Frame::new(Point3::new(0.5, 0.0, 0.0), -Vec3::Y, Vec3::X).unwrap();
        let c = Curve::Circle(Circle::new(f, mm(2.0), Sense::Forward).unwrap());
        let over = span(-1.2, 1.9);
        let form = c.nurbs_form(over).unwrap().curve;
        let domain = form.domain();
        let r = Revolution::new(&Curve::Nurbs(form), domain, Point3::ORIGIN, Vec3::Z).unwrap();
        let s = Surface::Procedural(Procedural::new(r).unwrap().into());
        let u_of = |pc: &Curve2| match pc {
            Curve2::AngleLine(l) => l.point(0.3).x,
            _ => panic!("{pc:?}"),
        };
        for part in [over, span(-0.5, 1.0)] {
            let pc = exact(&c, &s, part, 5.0);
            assert!(u_of(&pc).abs() < 1e-12, "{pc:?}");
        }
        let third = TAU / 3.0;
        let (sn, cs) = fmath::sin_cos(third);
        let turned = Frame::new(
            Point3::new(0.5 * cs, 0.5 * sn, 0.0),
            Vec3::new(sn, -cs, 0.0),
            Vec3::new(cs, sn, 0.0),
        )
        .unwrap();
        let q = Curve::Circle(Circle::new(turned, mm(2.0), Sense::Forward).unwrap());
        for part in [over, span(0.0, 1.5)] {
            let pc = exact(&q, &s, part, 5.0);
            assert!((u_of(&pc) - TURN.parameter(third)).abs() < 1e-12, "{pc:?}");
        }
        let moved = c.nurbs_over(over).unwrap();
        let r = Revolution::new(
            &Curve::Nurbs(Arc::new(moved)),
            over,
            Point3::ORIGIN,
            Vec3::Z,
        )
        .unwrap();
        let s = Surface::Procedural(Procedural::new(r).unwrap().into());
        assert!(pcurve_of(&c, &s, span(-0.5, 1.0), res(1e-9)).is_err());
    }

    /// PF13126: a circle beside a cone, 0.2 off it square to its wall, has its image at the feet of its
    /// points, whichever way the cone opens or faces. At the circle's own height it was 0.2 over the
    /// cosine of the half angle off.
    #[test]
    fn a_circle_beside_a_cone_has_its_image_at_its_feet() {
        for (half, sense) in [
            (0.1, Sense::Forward),
            (0.9, Sense::Forward),
            (-0.9, Sense::Forward),
            (0.9, Sense::Reversed),
        ] {
            let cone = Cone::new(Frame::WORLD, mm(5.0), half, sense).unwrap();
            let s = Surface::Cone(cone);
            for by in [0.2, -0.2] {
                let on = s.point(Point2::new(0.0, 0.7));
                let p = on + *cone.normal(Point2::new(0.0, 0.7)).unwrap() * by;
                let f = Frame::new(Point3::new(0.0, 0.0, p.z), Vec3::Z, Vec3::X).unwrap();
                let q = Curve::Circle(Circle::new(f, mm(p.x), Sense::Forward).unwrap());
                let over = span(0.0, 6.0);
                let near = near_form(&q, &s, over, mm(0.21)).unwrap();
                let foot = pcurve_of_projection(&q, &s, over, res(1e-5), mm(0.21)).unwrap();
                for (pc, t) in [&near, &foot]
                    .into_iter()
                    .flat_map(|pc| samples(over).map(|t| (pc, t)))
                {
                    let off = s.point(pc.point(t)).distance(q.point(t));
                    assert!((off - 0.2).abs() < 1e-12, "{half} {sense:?} {by}: {off}");
                }
                assert!(matches!(foot, Curve2::AngleLine(_)), "{foot:?}");
            }
        }
    }

    /// PF13126: a circle about a cone's axis whose foot is at the apex or past it has no parallel, in
    /// either function, whichever way the cone opens and whatever its radius at its frame; nor has a tiny
    /// one whose own height is past the apex. One with its foot on the nappe has.
    #[test]
    fn a_circle_whose_foot_is_past_a_cones_apex_has_no_parallel() {
        let k = 10.0;
        for radius in [0.0, 1.0] {
            for up in [1.0, -1.0] {
                let half = fmath::atan(k) * up;
                let cone = Cone::new(Frame::WORLD, mm(radius), half, Sense::Forward).unwrap();
                let s = Surface::Cone(cone);
                let apex = cone.pole().v;
                // from the apex along the nappe, and the circle's radius
                for (h, rho, laid) in [
                    (-0.000_24, 2e-5, false),
                    (-0.000_35, 2e-5, false),
                    (-0.000_2, 2e-5, false),
                    (-1e-7, 1e-7, true),
                    (-3e-7, 2e-8, false),
                    (0.000_1, 2e-5, true),
                    (0.1, 1.001, true),
                ] {
                    let f = Frame::new(Point3::new(0.0, 0.0, apex + up * h), Vec3::Z, Vec3::X);
                    let c = Circle::new(f.unwrap(), mm(rho), Sense::Forward).unwrap();
                    let (c, over) = (Curve::Circle(c), span(0.0, 6.0));
                    let near = near_form(&c, &s, over, mm(0.002));
                    let foot = pcurve_of_projection(&c, &s, over, res(1e-5), mm(0.002));
                    let what = format!("{radius} {up} {h} {rho}: {near:?} {foot:?}");
                    assert_eq!(near.is_some(), laid, "{what}");
                    let past = |pc: &Curve2| cone.radius().mm() + cone.slope() * pc.point(1.0).y;
                    if laid {
                        assert!(past(&near.unwrap()) > 0.0 && past(&foot.unwrap()) > 0.0);
                    } else {
                        assert!(foot.is_err(), "{what}");
                    }
                }
            }
        }
    }

    /// Row PF8463: a spindle's seam, turned and slid 5e-6 and 9e-6 along the axis, beside the
    /// spindle's own (its arc as a circle and as its spline): the generator's line at the seam's
    /// angle, the slide off at every point, and none within less than the slide.
    #[test]
    fn a_generator_slid_along_its_axis_takes_the_line_beside_it() {
        let seam = |angle: f64, by: f64| {
            let (sn, cs) = fmath::sin_cos(angle);
            let (at, out) = (
                Point3::new(-0.5 * cs, -0.5 * sn, by),
                Vec3::new(cs, sn, 0.0),
            );
            let f = Frame::new(at, Vec3::new(sn, -cs, 0.0), out).unwrap();
            Curve::Circle(Circle::new(f, mm(2.0), Sense::Forward).unwrap())
        };
        // from one pole to the other
        let half = fmath::acos(0.25);
        let over = span(-half, half);
        let c = seam(0.0, 0.0);
        let form = Curve::Nurbs(c.nurbs_form(over).unwrap().curve);
        let domain = match &form {
            Curve::Nurbs(n) => n.domain(),
            _ => unreachable!(),
        };
        for (g, range) in [(&c, over), (&form, domain)] {
            let r = Revolution::new(g, range, Point3::ORIGIN, Vec3::Z).unwrap();
            let s = Surface::Procedural(Procedural::new(r).unwrap().into());
            for (angle, by) in [(0.7, 5e-6), (2.0, -9e-6), (4.0, 9e-6)] {
                let q = seam(angle, by);
                let pc = near_form(&q, &s, over, mm(1e-5)).unwrap();
                for t in samples(over) {
                    let (uv, p) = (pc.point(t), q.point(t));
                    assert!((uv.x - TURN.parameter(angle)).abs() < 1e-12, "{pc:?}");
                    let off = (s.point(uv) - p).length();
                    assert!((off - f64::abs(by)).abs() < 1e-12, "{angle} {by}: {off}");
                }
                assert_eq!(near_form(&q, &s, over, mm(0.9 * f64::abs(by))), None);
            }
        }
    }

    /// Row PF6835: a conic on the revolution of its own spline, as the spline stands or turned a third
    /// of the way round, over all of it or a part, either way along it: exact, by a bound over the
    /// whole interval. The same spline with a bump of 1e-6 between two of the samples, or beside the
    /// conic by that much, is not.
    #[test]
    fn a_conic_is_on_the_revolution_of_its_own_spline_by_a_bound() {
        type Made<'a> = &'a dyn Fn(Frame, Sense) -> Curve;
        let f = Frame::new(Point3::new(5.0, 0.0, 0.0), -Vec3::Y, Vec3::X).unwrap();
        let (sn, cs) = fmath::sin_cos(TAU / 3.0);
        let g = Frame::new(
            Point3::new(5.0 * cs, 5.0 * sn, 0.0),
            Vec3::new(sn, -cs, 0.0),
            Vec3::new(cs, sn, 0.0),
        )
        .unwrap();
        let circle = |f, s| Curve::Circle(Circle::new(f, mm(2.0), s).unwrap());
        let ellipse = |f, s| Curve::Ellipse(Ellipse::new(f, mm(2.0), mm(1.0), s).unwrap());
        let parabola = |f, s| Curve::Parabola(Parabola::new(f, mm(1.0), s).unwrap());
        let hyperbola = |f, s| Curve::Hyperbola(Hyperbola::new(f, mm(1.0), mm(1.5), s).unwrap());
        let kinds: [(&str, Made<'_>); 4] = [
            ("circle", &circle),
            ("ellipse", &ellipse),
            ("parabola", &parabola),
            ("hyperbola", &hyperbola),
        ];
        let over = span(-0.9, 1.1);
        let standing = |c: &Curve, n: NurbsCurve<3>, over| {
            let domain = n.domain();
            let g = Curve::Nurbs(Arc::new(n));
            let r = Revolution::new(&g, domain, Point3::ORIGIN, Vec3::Z).unwrap();
            let s = Surface::Procedural(Procedural::new(r).unwrap().into());
            pcurve_standing(c, &s, over, Resolution::default())
                .unwrap()
                .1
        };
        for (name, kind) in kinds {
            let c = kind(f, Sense::Forward);
            let own = match &c {
                Curve::Hyperbola(h) => Boosts::new(-0.9, 1.1, 3).unwrap().spline(h).unwrap(),
                _ => NurbsCurve::clone(&c.nurbs_form(over).unwrap().curve),
            };
            assert_eq!(standing(&c, own.clone(), over), Standing::Exact, "{name}");
            let turned = kind(g, Sense::Forward);
            assert_eq!(
                standing(&turned, own.clone(), over),
                Standing::Exact,
                "{name}"
            );
            let part = span(-0.4, 0.7);
            if name != "parabola" {
                assert_eq!(
                    standing(&turned, own.clone(), part),
                    Standing::Exact,
                    "{name}"
                );
            }
            if name == "hyperbola" || name == "parabola" {
                let back = kind(g, Sense::Reversed);
                let over = span(-1.1, 0.9);
                assert_eq!(
                    standing(&back, own.clone(), over),
                    Standing::Exact,
                    "{name}"
                );
            }
            // moved whole, seen at the samples
            let mut beside = own.points().to_vec();
            for p in &mut beside {
                p[2] += 1e-6;
            }
            let w = own.weights().map(<[f64]>::to_vec);
            let beside = NurbsCurve::new(own.knot_vector().clone(), beside, w).unwrap();
            assert_eq!(standing(&c, beside, over), Standing::Near, "{name}");
            // a bump on three knots inside one of the eight cells: the conic at every sample. (A
            // hyperbola's spline is told by its knots, so one with more is no form at all.)
            if name == "hyperbola" {
                continue;
            }
            let d = own.domain();
            let mut bumped = own.clone();
            for k in [17.0, 18.0, 19.0, 20.0] {
                let at = d.min() + (d.max() - d.min()) * k / 64.0;
                bumped = bumped.insert_knot(at, 1).unwrap();
            }
            let first = d.min() + (d.max() - d.min()) * 17.0 / 64.0;
            let k = bumped.knots().iter().position(|&x| x == first).unwrap();
            let mut pts = bumped.points().to_vec();
            pts[k][2] += 1e-6;
            let w = bumped.weights().map(<[f64]>::to_vec);
            let bumped = NurbsCurve::new(bumped.knot_vector().clone(), pts, w).unwrap();
            assert_eq!(standing(&c, bumped, over), Standing::Near, "{name}");
        }
    }

    /// Row PF6835 (t2 1222sV): a parabola whose end is past its generator's, where the row runs on
    /// along its end span. By 5e-10, and a first span of 2.3e-13 with `K v^3 (v + 5e-10)` added: zero
    /// at the samples and at the knot, a micrometre between them. At the other end too, run
    /// backwards. The generator without it is no proof either, by that much past its end; by a
    /// few roundings past it is one.
    #[test]
    fn a_row_run_on_past_its_generators_end_is_bounded_there_too() {
        const PAST: f64 = 5e-10;
        const FIRST: f64 = 2.3e-13;
        let f = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
        let curve = |s| Curve::Parabola(Parabola::new(f, mm(1.0), s).unwrap());
        // the parabola `(t^2, 0, 2 t)` as quartic Bezier points on [p, q], by its blossom
        let quartic = |p: f64, q: f64| -> Vec<[f64; 3]> {
            (0..=4)
                .map(|i| {
                    let args = [0, 1, 2, 3].map(|k| if k < i { q } else { p });
                    let sum: f64 = args.iter().sum();
                    let mut pairs = 0.0;
                    for (i, a) in args.iter().enumerate() {
                        for b in &args[i + 1..] {
                            pairs += a * b;
                        }
                    }
                    [pairs / 6.0, 0.0, 2.0 * sum / 4.0]
                })
                .collect()
        };
        let generator = |k: f64| {
            let mut points = quartic(0.0, FIRST);
            points[3][0] += k * fmath::powi(FIRST, 3) * PAST / 4.0;
            points[4][0] += k * fmath::powi(FIRST, 3) * (FIRST + PAST);
            points.extend_from_slice(&quartic(FIRST, 1.0)[1..]);
            let mut knots = vec![0.0; 5];
            knots.extend([FIRST; 4]);
            knots.extend([1.0; 5]);
            NurbsCurve::new(KnotVector::new(4, knots).unwrap(), points, None).unwrap()
        };
        let revolved = |n: &NurbsCurve<3>| {
            let g = Curve::Nurbs(Arc::new(n.clone()));
            let r = Revolution::new(&g, n.domain(), Point3::ORIGIN, Vec3::Z).unwrap();
            Surface::Procedural(Procedural::new(r).unwrap().into())
        };
        // the largest of `v^3 (v + PAST)` on [-PAST, 0] is 27/256 PAST^4
        let k = 1e-6 / (27.0 / 256.0 * fmath::powi(PAST, 4));
        let (plain, bent) = (generator(0.0), generator(k));
        let c = curve(Sense::Forward);
        let at = -0.75 * PAST;
        let off = (revolved(&bent).point(Point2::new(0.0, at)) - c.point(at)).length();
        assert!((off - 1e-6).abs() < 1e-8, "{off}");
        let standing = |c: &Curve, n: &NurbsCurve<3>, over| {
            pcurve_standing(c, &revolved(n), over, Resolution::default())
                .unwrap()
                .1
        };
        let over = span(-PAST, 1.0);
        // the samples show nothing of it, nor does the part inside the generator
        let row = Line2::new(Point2::ORIGIN, Vec2::new(0.0, 1.0)).unwrap();
        let seen = standing_of(&Curve2::Line(row), &c, &revolved(&bent), over);
        assert_eq!(seen, Standing::Exact);
        assert_eq!(standing(&c, &bent, span(0.0, 1.0)), Standing::Exact);
        assert_eq!(standing(&c, &bent, over), Standing::Near);
        assert_eq!(standing(&c, &plain, over), Standing::Near);
        // the same solid read from the other end: `t -> -t` on the curve and on the generator
        let back = curve(Sense::Reversed);
        let turned = |n: &NurbsCurve<3>| {
            let knots = n.knots().iter().rev().map(|x| -x).collect();
            let points = n.points().iter().rev().copied().collect();
            NurbsCurve::new(KnotVector::new(n.degree(), knots).unwrap(), points, None).unwrap()
        };
        let over = span(-1.0, PAST);
        assert_eq!(standing(&back, &turned(&bent), over), Standing::Near);
        assert_eq!(standing(&back, &turned(&plain), over), Standing::Near);
        // inside the generator, and an end past it by rounding: exact, by the bound
        let one = NurbsCurve::clone(&c.nurbs_form(span(0.0, 1.0)).unwrap().curve);
        let ulps = 1.0 + 2.0 * f64::EPSILON;
        assert_eq!(standing(&c, &one, span(0.0, 1.0)), Standing::Exact);
        assert_eq!(standing(&c, &one, span(0.0, ulps)), Standing::Exact);
        assert_eq!(
            standing(&back, &turned(&one), span(-ulps, 0.0)),
            Standing::Exact
        );
    }

    /// A screw net's row of many turns on its coaxial cylinder (PF1732: a lead screw's
    /// thread crest, 220 and 281 turns of pitch 1.5875 at radius 8.5) has its chart pcurve.
    /// The walk visits the row's knots: over 64 samples alone its steps of 7/8 of a turn read
    /// as 1/8 back, and the lift's band refused it (`NoClosedForm`).
    #[test]
    fn a_helix_of_many_turns_lifts_onto_its_cylinder() {
        let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let resolution = Resolution::default();
        let cyl = Surface::Cylinder(Cylinder::new(f, mm(8.5), Sense::Forward).unwrap());
        for turns in [220.0, 281.0] {
            let turn = Extent1d::new(0.0, turns * TAU).unwrap();
            let screw =
                crate::Screw::new(Point3::ORIGIN, Vec3::Z, 1.5875, turn, None, resolution).unwrap();
            let row = screw.path(Point3::new(8.5, 0.0, 0.0)).unwrap();
            let c = Curve::Nurbs(Arc::new(row));
            let pc = pcurve_of(&c, &cyl, turn, resolution).unwrap();
            for i in 0..=1000 {
                let t = turn.max() * f64::from(i) / 1000.0;
                let miss = (cyl.point(pc.point(t)) - c.point(t)).length();
                assert!(
                    miss <= resolution.approx().mm(),
                    "{turns} turns, t {t}: {miss}"
                );
            }
        }
    }

    /// The bound [`samples_bound_degree_two`] states: five nodes hold every polynomial of its spaces
    /// to 7/4 of its largest at them. Each box of places `x` in a cell and half-gaps `u` is bounded
    /// whole: `f(a u) / f(b u)` is `a s(a u) / (b s(b u))` with `s(z) = f(z) / z`, which falls on
    /// `[0, pi]` for the sine, rises for the hyperbolic sine and is 1 for the identity, so its ends
    /// bound it. A box is halved until its bound is under 7/4, less 1e-10 for rounding.
    #[test]
    fn five_samples_bound_a_miss_of_the_second_degree() {
        // The least and largest of `f(z) / z` between two places.
        type Range<'a> = &'a dyn Fn(f64, f64) -> [f64; 2];
        // Five nodes, in gaps from the first, that hold the first cell of nine samples, those for a
        // hyperbola, and five that hold their second and third cells.
        const END_NODES: [f64; 5] = [0.0, 1.0, 2.0, 4.0, 5.0];
        const FAR_NODES: [f64; 5] = [0.0, 1.0, 4.0, 7.0, 8.0];
        const MID_NODES: [f64; 5] = [0.0, 1.0, 2.0, 3.0, 4.0];
        let sinc = |z: f64| if z == 0.0 { 1.0 } else { fmath::sin(z) / z };
        let sinhc = |z: f64| if z == 0.0 { 1.0 } else { fmath::sinh(z) / z };
        // The least and largest of `s` over `[lo, hi]`.
        let trig = |lo: f64, hi: f64| [sinc(hi), sinc(lo)];
        let hyperbolic = |lo: f64, hi: f64| [sinhc(lo), sinhc(hi)];
        let bound = |s: Range<'_>, nodes: &[f64; 5], x: [f64; 2], u: [f64; 2]| {
            let mut sum = 0.0;
            for tj in nodes {
                let mut product = 1.0;
                for tk in nodes.iter().filter(|k| *k != tj) {
                    // each node and the cell's own ends stand off the grid by `EVEN` at most
                    let (lo, hi) = (x[0] - tk, x[1] - tk);
                    let far = lo.abs().max(hi.abs()) + 2.0 * EVEN;
                    let near = if lo * hi <= 0.0 {
                        0.0
                    } else {
                        lo.abs().min(hi.abs())
                    };
                    let near = (near - 2.0 * EVEN).max(0.0);
                    let b = (tj - tk).abs();
                    let (b0, b1) = (b - 2.0 * EVEN, b + 2.0 * EVEN);
                    let above = s(near * u[0], far * u[1])[1];
                    let below = s(b0 * u[0], b1 * u[1])[0];
                    assert!(below > 0.0);
                    product *= far * above / (b0 * below);
                }
                sum += product;
            }
            sum
        };
        let spaces: [(Range<'_>, f64, &[f64; 5]); 2] = [
            (&trig, 0.5 * FRAC_PI_3, &END_NODES),
            (&hyperbolic, 0.5 * HYPERBOLIC_GAP, &FAR_NODES),
        ];
        // At `u = 0` either is the polynomials' own.
        for (s, widest, end) in spaces {
            for (nodes, cells) in [(end, [0.0, 1.0]), (&MID_NODES, [1.0, 3.0])] {
                let mut boxes = vec![(cells, [0.0, widest], 0)];
                while let Some((x, u, depth)) = boxes.pop() {
                    if bound(s, nodes, x, u) < 1.75 - 1e-10 {
                        continue;
                    }
                    assert!(depth < 40, "{nodes:?}, x {x:?}, u {u:?}");
                    let half = |[a, b]: [f64; 2]| [[a, 0.5 * (a + b)], [0.5 * (a + b), b]];
                    if depth % 2 == 0 {
                        boxes.extend(half(x).map(|x| (x, u, depth + 1)));
                    } else {
                        boxes.extend(half(u).map(|u| (x, u, depth + 1)));
                    }
                }
            }
        }
        // Every cell of the nine is one of those in either space, as it lies or read backwards.
        let within = |end: &[f64; 5], cell: usize| {
            let from = |first: usize, nodes: &[f64; 5], cells: [usize; 2]| {
                let last = first + nodes[4] as usize;
                last < SAMPLES && (cells[0]..cells[1]).contains(&(cell.wrapping_sub(first)))
            };
            from(0, end, [0, 1]) || (0..SAMPLES).any(|k| from(k, &MID_NODES, [1, 3]))
        };
        for (_, _, end) in spaces {
            for cell in 0..SAMPLES - 1 {
                let either = within(end, cell) || within(end, SAMPLES - 2 - cell);
                assert!(either, "{cell}");
            }
        }
    }

    /// Row PF6835: a slant section of a cone is on it by its samples where the cone is nowhere
    /// twice as wide along it as elsewhere, and only near where it is, or on a torus.
    #[test]
    fn a_conic_through_a_chart_is_exact_only_where_its_samples_hold() {
        let cone = Cone::new(Frame::WORLD, Length::from_mm(10.0), 0.4, Sense::Forward).unwrap();
        // The plane `z = m x` cuts it in an ellipse, `x` the way of its long axis.
        let section = |m: f64| {
            let k = m * cone.slope();
            let [far, near] = [10.0 / (1.0 - k), -10.0 / (1.0 + k)];
            let mid = 0.5 * (far + near);
            let long = 0.5 * (far - near) * fmath::hypot(1.0, m);
            let y = ((10.0 + k * mid) * (10.0 + k * mid) - mid * mid).sqrt();
            let x = Vec3::new(1.0, 0.0, m);
            let z = x.cross(Vec3::Y);
            let at = Frame::new(Point3::new(mid, 0.0, m * mid), z, x).unwrap();
            let [long, y] = [long, y].map(Length::from_mm);
            Curve::Ellipse(Ellipse::new(at, long, y, Sense::Forward).unwrap())
        };
        let on = Surface::Cone(cone);
        for (m, want) in [(0.3, Standing::Exact), (1.5, Standing::Near)] {
            let c = section(m);
            for over in [span(0.0, 1.0), span(0.0, TAU)] {
                let (pc, got) = pcurve_standing(&c, &on, over, Resolution::DEFAULT).unwrap();
                assert!(matches!(pc, Curve2::OnChart(_)), "{pc:?}");
                let whole = over.length() > 2.0;
                assert!(!whole || got == want, "slope {m}: {got:?}");
                let points = samples(over).map(|t| c.point(t));
                let worst = (samples(over).iter().zip(points))
                    .map(|(&t, p)| (on.point(pc.point(t)) - p).length())
                    .fold(0.0, f64::max);
                assert!(
                    worst <= lift_rounding(&c, &on, &points),
                    "slope {m}: {worst:e}"
                );
            }
        }
    }

    /// Row PF6835: a net's side row that leaves a line between the samples. The row is linear in
    /// `x` over [0, 1] but for a bump in `z` on [1/32, 3/32], 1e-7 high at 1/16: the nine samples,
    /// at `i / 8`, all read it on the line, which its form is only near. Without the bump it is
    /// on it.
    #[test]
    fn a_line_beside_a_bump_no_sample_meets_is_near_its_iso_row() {
        let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap());
        for (bump, want) in [(1e-7, Standing::Near), (0.0, Standing::Exact)] {
            let u = KnotVector::new(
                1,
                vec![0.0, 0.0, 1.0 / 32.0, 1.0 / 16.0, 3.0 / 32.0, 1.0, 1.0],
            )
            .unwrap();
            let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let pts = [0.0, 1.0 / 32.0, 1.0 / 16.0, 3.0 / 32.0, 1.0]
                .into_iter()
                .flat_map(|x| {
                    let z = if x == 1.0 / 16.0 { bump } else { 0.0 };
                    [[x, 0.0, z], [x, 1.0, 0.0]]
                })
                .collect();
            let net = scx_nurbs_surface::Net::new(5, 2, pts).unwrap();
            let s = Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()));
            let (pc, got) =
                pcurve_standing(&line, &s, span(0.0, 1.0), Resolution::DEFAULT).unwrap();
            assert_eq!(got, want, "bump {bump:e}: {pc:?}");
            // the samples alone do not see it
            let alone = standing_of(&pc, &line, &s, span(0.0, 1.0));
            assert_eq!(alone, Standing::Exact, "bump {bump:e}");
        }
    }

    /// Row PF6835: what a caller's pcurve must be for samples of it to say anything between them. A
    /// line wound eight turns between two samples of a cylinder's ruling meets it at all nine, and
    /// so does the row of an extruded spline with a bump between two; rulings and rims are in kind.
    #[test]
    fn a_pcurve_is_in_kind_by_what_its_image_is() {
        let at = |x: f64, y: f64| Point2::new(x, y);
        let to = |o: Point2, d: Vec2| Curve2::Line(Line2::new(o, d).unwrap());
        let over = span(0.0, 1.0);
        let axial = Curve::Line(Line::new(Point3::new(1.0, 0.0, 0.0), Vec3::Z).unwrap());
        let unit = Cylinder::new(Frame::WORLD, mm(1.0), Sense::Forward).unwrap();
        let wall = Surface::Cylinder(unit);
        let wound = to(Point2::ORIGIN, Vec2::new(16.0 * PI, 1.0));
        assert_eq!(standing_of(&wound, &axial, &wall, over), Standing::Exact);
        assert!(!lifts_in_kind(&wound, &axial, &wall));
        let ruling = to(Point2::ORIGIN, Vec2::new(0.0, 1.0));
        assert!(lifts_in_kind(&ruling, &axial, &wall));

        // an extruded spline: its rulings are straight, its rows are the spline
        let knots = KnotVector::new(1, vec![0.0, 0.0, 0.0625, 1.0, 1.0]).unwrap();
        let pts = vec![[0.0; 3], [0.0625, 0.0, 1e-3], [1.0, 0.0, 0.0]];
        let g = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, pts, None).unwrap()));
        let e = crate::Extrusion::new(&g, over, Vec3::Y, over).unwrap();
        let s = Surface::Procedural(Procedural::new(e).unwrap().into());
        let up = Curve::Line(Line::new(Point3::new(1.0, 0.0, 0.0), Vec3::Y).unwrap());
        assert!(lifts_in_kind(&to(at(1.0, 0.0), Vec2::Y), &up, &s));
        let along = Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap());
        assert!(!lifts_in_kind(&to(Point2::ORIGIN, Vec2::X), &along, &s));

        // a parallel of the wall in its own arcs, and in arcs of another length
        let ring = Circle::new(Frame::WORLD, mm(1.0), Sense::Forward).unwrap();
        let ring = Curve::Circle(ring);
        for (arcs, want) in [(unit.arcs(), true), (TURN, false)] {
            let l = AngleLine2::new(arcs, AngleAxis::U, 0.0, Sense::Forward, 0.0, 0.0).unwrap();
            assert_eq!(lifts_in_kind(&Curve2::AngleLine(l), &ring, &wall), want);
        }
    }

    /// #798: the circle on a known row of a net of many rows. The last row, one inside and the first
    /// give the form and the gap [`pcurve_of`] and [`circle_row_gap`] find by their search; a row
    /// that is not the circle's and a knot between two rows give none.
    #[test]
    fn a_circle_on_a_known_row_is_read_on_that_row_alone() {
        let c = core::f64::consts::FRAC_1_SQRT_2;
        let radius = |i: usize| 1.0 + 1e-3 * i as f64;
        // a quarter round `Z` at each height, a hair wider from row to row, its rows at the knots of
        // `ku`
        let net = |ku: KnotVector| {
            let rows = ku.point_count();
            let points = (0..rows).flat_map(|i| {
                let (z, r) = (i as f64, radius(i));
                [[r, 0.0, z], [r, r, z], [0.0, r, z]]
            });
            let weights = (0..rows).flat_map(|_| [1.0, c, 1.0]).collect();
            let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let points = scx_nurbs_surface::Net::new(rows, 3, points.collect()).unwrap();
            let weights = scx_nurbs_surface::Net::new(rows, 3, weights).unwrap();
            Surface::Nurbs(Arc::new(
                NurbsSurface::new(ku, kv, points, Some(weights)).unwrap(),
            ))
        };
        let ring = |i: usize| {
            let at = Frame::new(Point3::new(0.0, 0.0, i as f64), Vec3::Z, Vec3::X).unwrap();
            Curve::Circle(Circle::new(at, mm(radius(i)), Sense::Forward).unwrap())
        };
        let (over, res) = (span(0.1, 1.4), res(1e-6));

        let last = 4000;
        let mut ku = vec![0.0, 0.0];
        ku.extend((1..last).map(|k| k as f64));
        ku.extend([last as f64; 2]);
        let dense = net(KnotVector::new(1, ku).unwrap());
        for i in [last, 1234, 0] {
            let (pc, gap) = circle_on_row(&ring(i), &dense, i as f64, over, res).unwrap();
            assert_eq!(pcurve_of(&ring(i), &dense, over, res).unwrap(), pc);
            let searched = circle_row_gap(&ring(i), &pc, &dense, over, res).unwrap();
            assert_eq!(searched.mm().to_bits(), gap.mm().to_bits());
            assert!(gap.mm() < 1e-11);
        }
        let none = |i: usize, u: f64| circle_on_row(&ring(i), &dense, u, over, res).is_none();
        assert!(none(last, last as f64 - 1.0));
        assert!(none(last, last as f64 + 1.0));
        assert!(none(1234, 1234.5));
        assert!(none(1234, f64::NAN));
        assert!(none(0, -1.0));

        // of degree two a row is passed only at a double knot
        let ku = vec![0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 3.0, 3.0, 3.0];
        let smooth = net(KnotVector::new(2, ku).unwrap());
        assert!(circle_on_row(&ring(3), &smooth, 2.0, over, res).is_some());
        assert!(circle_on_row(&ring(2), &smooth, 1.0, over, res).is_none());
    }
}
