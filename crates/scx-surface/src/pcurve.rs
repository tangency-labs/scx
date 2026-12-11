// Written for solidcorex. Apache-2.0.
//! The exact pcurve of a curve lying on a surface (research 63 D10, §4.11): the 2-D curve in
//! the surface's uv (D13) whose image is the curve, at the curve's own parameter.
//!
//! [`pcurve_of`] gives a closed form where one exists and refuses with a typed
//! [`PcurveError`] otherwise; it never fits or approximates (that is the writer's, BR9).
//! Every answer is checked by lifting: at sample parameters across the interval, the
//! surface's point at the pcurve's point lies within the tolerance of the curve's point.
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
//! | such a curve whose certified axis or band check (interval subdivision) can neither pass nor fail | [`PcurveError::Undecided`] |
//! | such a curve meeting the axis at an end, or whose angle spans a band half a period wide or more about the straight line between its ends' | [`PcurveError::NoClosedForm`] |
//! | a curve within the tolerance of a NURBS surface's iso curve at every parameter (certified: a side row, or an iso inside the domain) on that surface | [`Line2`]: `t -> (f, t)` or `(t, f)`, at the surface's own parameter |
//! | a line within the tolerance of a NURBS surface's straight iso curve, at a parameter affine in the surface's (certified the same way, PF1794) | [`Line2`]: `t -> (f, a + s t)` or `(a + s t, f)` |
//! | any other curve on a NURBS surface | [`PcurveError::NoClosedForm`] |
//! | a NURBS curve within the tolerance of a procedural surface's net iso curve (a screw wall's row), as it runs or reversed, lifting onto it through the definition | [`Line2`] on the net's uv, which is the surface's: `t -> (t, f)`, or `(-t, f)` reversed |
//! | circle about a procedural revolution's axis at a generator parameter that turns to it (a rim: the range's ends, or a line generator's exact root) | [`AngleLine2`] in `u`, the turn parameter's arc map, `v` fixed (row PF1135) |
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

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};

use scx_curve::arcs::Arcs;
use scx_curve::{
    AngleAxis, AngleLine2, AngleWave2, BoostLine2, Boosts, Chart, Circle, Circle2, Curve, Curve2,
    Ellipse, Ellipse2, Hyperbola2, Line2, OnChart, Parabola2,
};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::domain::ParamDomain;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Frame2, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use crate::chart_check::{Verdict, certify};
use crate::common::Axes;
use crate::invert::Closest;
use crate::procedural::TURN;
use crate::{Cone, Definition, Generator, Plane, Pole, Procedural, Revolution, Surface};

/// The parameters the lifting check samples, ends included.
const SAMPLES: usize = 9;

/// How near (relative: an angle in radians, an offset over the circle's radius) a circle's
/// axis and centre must be to a parallel's or a meridian's for that closed form to be
/// tried. It only picks the candidate; the lifting check at the tolerance decides.
const NEAR: f64 = 1e-6;

/// The samples [`on_chart`] unwraps the angle across, ends included.
pub(crate) const DENSE: usize = 64;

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
/// not their certified forms.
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
    let crate::Motion::Screw(m) = w.motion() else {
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
            let pc = arc_pcurve(c, net, iso.knot_vector(), (axis, f), over, tol)?;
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
    /// On it at every sample, to the rounding of the points compared.
    Exact,
    /// Off it at a sample by more than rounding, within `res.approx()`: the form is of a
    /// curve near this one. How far off it is everywhere is the caller's to certify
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
    let tol = res.approx().mm();
    if over.min() >= over.max() {
        return Err(PcurveError::EmptyInterval { at: over.min() });
    }
    let no_form = PcurveError::NoClosedForm {
        curve: CurveKind::of(curve),
        surface: SurfaceKind::of(surface),
    };
    let ts = samples(over);
    let points = ts.map(|t| curve.point(t));
    if let (Curve::Nurbs(c), Surface::Nurbs(s)) = (curve, surface) {
        let periodic = |a: ParamAxis| seamed(s, a);
        let pc = iso_line(c, s, periodic, points[0], over, tol).ok_or(no_form)?;
        let fit = lifted(&pc, curve, surface, &ts, &points, tol)?;
        return Ok((pc, fit));
    }
    // A line that is a straight iso curve of a NURBS face, in the face's own parameter (the
    // side of an extrusion's net, `C(u) + v d` at a fixed `u`, a slid edge's end path): the
    // iso line its degree-1 form is, when it lifts onto the line; otherwise as before.
    if let (Curve::Line(_), Surface::Nurbs(s)) = (curve, surface)
        && let Ok(form) = curve.nurbs_over(over)
        && let Some(pc) = iso_line(&form, s, |a: ParamAxis| seamed(s, a), points[0], over, tol)
        && let Ok(fit) = lifted(&pc, curve, surface, &ts, &points, tol)
    {
        return Ok((pc, fit));
    }
    // The same row run at another pace: the line's parameter affine in the row's but not
    // equal to it (PF1794: a sheet's side line over `t in [0, 1]` on a row of `v in [0, 10]`).
    if let (Curve::Line(l), Surface::Nurbs(s)) = (curve, surface)
        && let Some(pc) = affine_iso(l, s, over, tol)
        && let Ok(fit) = lifted(&pc, curve, surface, &ts, &points, tol)
    {
        return Ok((pc, fit));
    }
    // A circle that is a NURBS face's iso curve, a single rational quadratic arc of the
    // face's own (the sweep of a conic): the exact angle line through that arc's map, in
    // the circle's own angle (row `PF500`). Where it does not hold, the fit takes it, as
    // before.
    if let (Curve::Circle(c), Surface::Nurbs(s)) = (curve, surface)
        && let Some(pc) = conic_iso(c, s, over, tol)
        && let Ok(fit) = lifted(&pc, curve, surface, &ts, &points, tol)
    {
        return Ok((pc, fit));
    }
    // A circle that is a control row of a NURBS face laid out as quarter arcs from parameter
    // 0 (a quadric's own net in its uv, 63 D13: a whole torus's parallel or equator, SD13):
    // the exact angle line on those arcs. The layouts are told apart by their knots, so at
    // most one of the two forms is made for a face.
    if let (Curve::Circle(c), Surface::Nurbs(s)) = (curve, surface)
        && let Some(pc) = turn_iso(c, s, over, tol)
        && let Ok(fit) = lifted(&pc, curve, surface, &ts, &points, tol)
    {
        return Ok((pc, fit));
    }
    // A NURBS curve on a procedural surface's net iso curve (a screw wall's row, which the
    // closed form of a wall and a coaxial cylinder gives; a revolution's generator, the row at
    // `u = 0` and `u = 1` of its turn): that line, when it lifts onto the curve through the
    // definition; otherwise no closed form, as before. The periods are the surface's: its net
    // is clamped over one turn and has none of its own (row PF1135).
    if let (Curve::Nurbs(c), Surface::Procedural(s)) = (curve, surface)
        && let Some(pc) = iso_line(
            c,
            s.net(),
            |a| match a {
                ParamAxis::U => s.domain().u.period().is_some(),
                ParamAxis::V => s.domain().v.period().is_some(),
            },
            points[0],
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
        && let Some((pc, fit)) = meridians(curve, s, over)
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
    for (i, (&t, &p)) in ts.iter().zip(&points).enumerate() {
        let miss = distance(surface, p).ok_or(no_form)?;
        // NaN refuses (07 §6 rule 5).
        if miss.is_nan() || miss > tol {
            return Err(worst_miss(surface, &ts, &points, i, t, miss));
        }
    }
    let pc = match closed_form(curve, surface, &points, over)? {
        Some(pc) => pc,
        None => on_chart(curve, surface, over, tol)?.ok_or(no_form)?,
    };
    let fit = lifted(&pc, curve, surface, &ts, &points, tol)?;
    Ok((pc, fit))
}

/// The lifting check of `pc` against `curve`'s `points` at `ts`: [`PcurveError::Inexact`] at
/// the first sample off by more than `tol`.
fn lifted(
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
    Ok(if worst <= lift_rounding(curve, surface, points) {
        Standing::Exact
    } else {
        Standing::Near
    })
}

/// Whether `pc` is `curve`'s own projection onto `plane`, bit for bit as [`pcurve_of`] makes it.
#[must_use]
pub fn is_projection(curve: &Curve, pc: &Curve2, plane: &Plane) -> bool {
    on_plane(curve, plane).as_ref() == Some(pc)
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
/// [`pcurve_standing`] takes. A miss that is not a number is [`Standing::Near`].
#[must_use]
pub fn standing_of(pc: &Curve2, curve: &Curve, surface: &Surface, over: Extent1d) -> Standing {
    let ts = samples(over);
    let points = ts.map(|t| curve.point(t));
    lifted(pc, curve, surface, &ts, &points, f64::INFINITY).unwrap_or(Standing::Near)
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

/// The pcurve of `curve`'s closest-point projection onto `surface` over `over`, for a curve
/// that stands off the surface by at most `within`: the 2-D curve `p` with
/// `surface.point(p.point(t))` on the surface's nearest point to `curve.point(t)` for every
/// `t` in `over`, within `res.approx()`. On a curve within `res.approx()` of the surface it
/// is the curve's own pcurve to that tolerance, as [`pcurve_of`] gives it (which a caller
/// tries first: that one is exact). The forms are [`pcurve_of`]'s, which for a curve off
/// the surface are each the projection or miss it: a plane's affine uv is the orthogonal
/// projection, a cylinder's, sphere's or torus's parallel and chart the radial one, while a
/// cone's ruling and chart keep the height and so miss its nearest point by `d tan` of the
/// half-angle at a distance `d` ([`PcurveError::Inexact`] past the tolerance). A closed form
/// that misses the projection gives way to the chart's.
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
    for (i, (&t, &p)) in ts.iter().zip(&points).enumerate() {
        let miss = distance(surface, p).ok_or(no_form)?;
        // NaN refuses (07 §6 rule 5); `within` NaN gives `reach` the tolerance.
        if miss.is_nan() || miss > reach {
            return Err(worst_miss(surface, &ts, &points, i, t, miss));
        }
    }
    let mut feet = [Point3::ORIGIN; SAMPLES];
    for (f, &p) in feet.iter_mut().zip(&points) {
        *f = nearest(surface, p).ok_or(no_form)?;
    }
    let onto = |pc: &Curve2| {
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
    match on_chart(curve, surface, over, tol)? {
        Some(pc) => onto(&pc).map(|()| pc),
        // Last, a circle off its exact form by more than `NEAR` that the chart cannot
        // carry (a sphere's meridian, which ends on the poles): the near one.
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
#[must_use]
pub fn near_form(
    curve: &Curve,
    surface: &Surface,
    over: Extent1d,
    within: Length,
) -> Option<Curve2> {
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
            turn(u).and_then(|a| parallel(c, &axes, over, a, u, |h, _| h, near))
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
    start: Point3,
    over: Extent1d,
    tol: f64,
) -> Option<Curve2> {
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
        (d <= tol).then(|| line(axis, f)).flatten()
    };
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
    axes.into_iter().find_map(|axis| {
        let f = match axis {
            ParamAxis::U => foot.at.x,
            ParamAxis::V => foot.at.y,
        };
        on(axis, f)
    })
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
    surface: &NurbsSurface<3>,
    over: Extent1d,
    tol: f64,
) -> Option<Curve2> {
    let (t0, t1) = (over.min(), over.max());
    let ends = [line.point(t0), line.point(t1)];
    let foot = |p: Point3| {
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
    let fixed = |axis: ParamAxis, at: Point2| match axis {
        ParamAxis::U => at.x,
        ParamAxis::V => at.y,
    };
    // The pcurve on the row `f` of `axis`, when that row holds the line.
    let on = |axis: ParamAxis, f: f64| -> Option<Curve2> {
        let iso = surface.iso(axis, f).ok()?;
        let d = surface.knot_vector(other(axis)).domain();
        let at = |p: Point3, foot: Point2| {
            [d.min(), d.max()]
                .into_iter()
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
        Line2::new(origin, dir).ok().map(Curve2::Line)
    };
    for axis in [ParamAxis::U, ParamAxis::V] {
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
) -> Option<Curve2> {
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
) -> Option<Curve2> {
    let mut found: Vec<(ParamAxis, usize, Curve2)> = Vec::new();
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
    match found.as_slice() {
        [(_, _, pc)] => Some(pc.clone()),
        [(a, 0, pc), (b, j, _)]
            if a == b
                && surface.period(*a).is_some()
                && *j + 1 == surface.knot_vector(*a).point_count() =>
        {
            Some(pc.clone())
        }
        _ => None,
    }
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
) -> Option<Curve2> {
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
    if scx_nurbs::deviation::distance(&iso, &reference).ok()? > tol {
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
    let (start, sense) = if s > 0.0 {
        (-t0, Sense::Forward)
    } else {
        (t0, Sense::Reversed)
    };
    let along = match axis {
        ParamAxis::U => AngleAxis::V,
        ParamAxis::V => AngleAxis::U,
    };
    AngleLine2::new(arcs, along, start, sense, f, 0.0)
        .ok()
        .map(Curve2::AngleLine)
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
) -> Option<Curve2> {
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
    if scx_nurbs::deviation::distance(&iso, &reference).ok()? > tol {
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
    AngleLine2::on_arc(arcs, 0.5 * (s0 + s1), along, start, sense, f)
        .ok()
        .map(Curve2::AngleLine)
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
    start: Point3,
    over: Extent1d,
    tol: f64,
) -> Option<Curve2> {
    if let Some(pc) = nurbs_iso(curve, surface, periodic, start, over, tol) {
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
    match nurbs_iso(&curve.reversed(), surface, periodic, start, back, tol)? {
        Curve2::Line(l) => {
            let v = l.direction();
            Line2::new(l.origin(), Vec2::new(-v.x, -v.y))
                .ok()
                .map(Curve2::Line)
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
/// spans a band half a period wide or more about the straight line between its ends' (the
/// branch rule `OnChart` lifts by, nearest to the band's centre line, would be unsafe there);
/// [`PcurveError::CrossesPole`] where the curve meets the axis (a pole, an apex) inside the
/// interval; [`PcurveError::NoClosedForm`] (as `None`) where it meets it at an end, where
/// the angle has no value.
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
    // while the band's half-width is under half a period; a quarter keeps a margin.
    let mut reference = [start, end];
    for (k, p) in periods.iter().enumerate() {
        let Some(p) = *p else { continue };
        let (a, b) = (coord(start, k), coord(end, k));
        let (low, high) = walk
            .iter()
            .fold((0.0_f64, 0.0_f64), |(low, high), &(t, at)| {
                let d = coord(at, k) - (a + (b - a) * ((t - lo) / (hi - lo)));
                (low.min(d), high.max(d))
            });
        if high - low >= 0.5 * p {
            return Ok(None);
        }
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
    match certify(curve, &pc, &axes, over, tol, axis, periods)? {
        Verdict::Clear => Ok(Some(Curve2::from(pc))),
        Verdict::Band => Ok(None),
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
            rim_params(r, h, rho).into_iter().find_map(|v| {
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
            })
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
fn meridians(curve: &Curve, s: &Procedural, over: Extent1d) -> [Option<Curve2>; 3] {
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
            let angle = |q: Point3| {
                let w = q - origin;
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
                let (th0, thq) = (angle(back(edge(t0))), angle(back(edge(tq))));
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
/// `pi / 2` and `pi`, and a curve point's angle on it gives the turn parameter. Of the
/// angle's turns the one whose parameter at the interval's middle is nearest the range is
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
    let (th0, thq) = (angle(curve.point(t0)), angle(curve.point(tq)));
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

/// The generator parameters a rim at height `h` and radius `rho` about the axis may be at:
/// the range's ends (a revolved sheet's rims), and for a line generator the exact roots
/// (a rim cut across the face): the height's root for a generator steeper than it is wide,
/// else the radius's two roots. For a NURBS generator of degree 2 at most (the exact spline
/// of a parabola or hyperbola profile, `scx_step`'s open conics) the height's roots in
/// closed form, span by span ([`span_heights`]). A conic's or a higher-degree generator's
/// rims inside the range have no closed root here. The caller checks each candidate's point.
fn rim_params(r: &Revolution, h: f64, rho: f64) -> Vec<f64> {
    let range = r.range();
    let mut out = vec![range.min(), range.max()];
    let (o, z) = (r.origin(), r.axis().as_vec());
    let (g, d) = match r.generator() {
        Generator::Line {
            origin: g,
            direction: d,
        } => (g, d),
        Generator::Nurbs(n) => {
            out.extend(span_heights(&n, h + o.to_vec().dot(z), z));
            return out;
        }
        Generator::Conic { .. } | Generator::Meridian { .. } => return out,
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
    let rho = c.radius().mm();
    let fz = *c.frame().z();
    let off_centre = (c.frame().origin() - axes.o).length();
    if fz.dot(axes.z).abs() > near || off_centre > near * rho {
        return Ok(None);
    }
    let Some(d) = axes.z.cross(fz).normalized() else {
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
    let halves = [half(*d), half(-*d)];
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
    use scx_curve::{Circle, Ellipse, Hyperbola, Line, Parabola};
    use scx_num::frame::Frame;
    use scx_num::hash::Rng;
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
            let got = certify(&c, &pc, &axes, over, 1e-9, true, periods).unwrap();
            assert_eq!(got, want, "{half}");
        }
        let c = about(0.7, 0.7);
        let over = span(-1.0, 1.5);
        let r = chart.inverse(c.point(-1.0));
        let pc = OnChart::new(c.clone(), chart, over, [r, r]).unwrap();
        let e = certify(&c, &pc, &axes, over, 1e-9, true, periods).unwrap_err();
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
}
