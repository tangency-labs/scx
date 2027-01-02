// Written for solidcorex. Apache-2.0.
//! NURBS forms of circular and elliptical arcs of degree 2, 4 and 5 by angle and tolerance,
//! and the weights of a circle's form (nurbs slice 13, row PT900).
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `crv_basic::ConicType` | [`ConicDegree`] |
//! | `crv_basic::conic_data` (`N_CrvGetConicData`) | [`conic_data`] ([`ConicData`]) |
//! | `crv_common::Arc`, `EllipseArc`, `AngleType` | [`CircularArc`], [`EllipticalArc`], [`EllipseAngle`] |
//! | `crv_common::quadratic_arc_tol` (`N_CreateQuadraticArcTol`), `quadratic_arc_min_arcs` | [`NurbsCurve::quadratic_arc`] |
//! | `crv_common::quartic_arc_tol` (`N_CreateQuarticArcTol`) | [`NurbsCurve::quartic_arc`] |
//! | `crv_common::quintic_arc_tol` (`N_CreateQuinticArcTol`) | [`NurbsCurve::quintic_arc`] |
//! | `crv_common::circ_arc`, `circ_arc_tol` (`N_CreateCircArc`, `N_CreateCircArcTol`) | [`NurbsCurve::circular_arc`] |
//! | `crv_common::circ_weights` (`N_CalcCircWeights`) | [`circle_weights`] |
//! | `crv_common::elliptical_arc_tol`, `elliptical_arc_ang_type_tol` | [`NurbsCurve::elliptical_arc`] |
//!
//! The constructions are the pin's, in its arithmetic order: the quadratic arc's segments
//! from the end tangents' meeting point with weight `cos(dtheta / 2)`; the quartic's from
//! each quadratic segment reparameterised by a rational quadratic so that the points at a
//! quarter and three quarters of the sweep fall at those parameters; the quintic as a full
//! circle of one rational quintic Bezier piece, of which the arc is extracted between the
//! parameters of its ends (found by the pin's Newton iteration, each end then within
//! `MODEL_TOL` of the circle's point); the ellipse as the circle of the major radius over the
//! matching angles, scaled towards the major axis.
//!
//! An angle is in degrees. The end angle is moved into `(start, start + 360]`; a sweep within
//! `angle_tol` of a full turn closes the form exactly (its last control point the first).
//!
//! Deviations from the pin: the angles' turns are counted to [`MAX_TURNS`] (the pin's
//! `CONIC_MAX_TURNS`), as the pin does; the `ProofWork` hook of the pin's fillet callers has
//! no counterpart. Errors are typed ([`ConicError`]); the pin's `NL_*_ERR` numbers map one
//! to one (`ZeroAxis` 17, `ParallelTangents` and `EmptySegment` 14, `Numerical` 11,
//! `NotConverged` 12).

use core::f64::consts::PI;
use core::fmt;

use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;

use crate::lines::{LinesError, lines_meet};
use crate::{Approach, KnotVector, NurbsCurve, NurbsError};

/// The angle tolerance in degrees the pin's `N_CreateCircArc` passes (`at = 0.01`), and its
/// elliptical arc's for a tolerance that is not positive.
pub const DEFAULT_ANGLE_TOL: f64 = 0.01;

/// The most turns an end angle is moved by before it is refused (the pin's
/// `CONIC_MAX_TURNS`; upstream loops for ever).
pub const MAX_TURNS: usize = 1 << 20;

/// The sweep in degrees below which an arc is a full turn (the pin's `CONIC_ANGLE_TOL_DEG`).
const SWEEP_TOL: f64 = 1.0e-6;

/// The pin's `NL_PTOL`: a polar angle this close to 0 is 0.
const POINT_TOL: f64 = 1.0e-12;

/// The pin's `MODEL_TOL` (`NL_MTOL`): the Newton iteration's point and cosine tolerances,
/// and the closure test of the quintic's full circle.
const MODEL_TOL: f64 = 1.0e-7;

/// The pin's `ITER_LIMIT` (`NL_ITLIM`) of the Newton iteration.
const ITER_LIMIT: usize = 50;

/// The degree of a conic's form (the pin's `ConicType`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ConicDegree {
    /// Degree 2, double interior knots, up to four segments.
    Quadratic,
    /// Degree 4, quadruple interior knots, up to three segments, a better parameterisation.
    Quartic,
    /// Degree 5, one rational Bezier piece.
    Quintic,
}

/// A circle or circular arc: centre, axes (normalised when used), radius and start and end
/// angles in degrees (the pin's `Arc`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CircularArc {
    /// The centre.
    pub center: [f64; 3],
    /// The direction of angle 0.
    pub x: [f64; 3],
    /// The direction of angle 90; the normal is `x × y`.
    pub y: [f64; 3],
    /// The radius.
    pub radius: f64,
    /// The start angle in degrees.
    pub start: f64,
    /// The end angle in degrees.
    pub end: f64,
}

/// An ellipse or elliptical arc: centre, axes, major and minor radii and start and end angles
/// in degrees (the pin's `EllipseArc`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EllipticalArc {
    /// The centre.
    pub center: [f64; 3],
    /// The major axis's direction.
    pub x: [f64; 3],
    /// The minor axis's direction.
    pub y: [f64; 3],
    /// The radius along `x`.
    pub major: f64,
    /// The radius along `y`.
    pub minor: f64,
    /// The start angle in degrees.
    pub start: f64,
    /// The end angle in degrees.
    pub end: f64,
}

/// How an [`EllipticalArc`]'s angles are measured (the pin's `AngleType`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum EllipseAngle {
    /// The angle of the point on the circle of the major radius, projected to the ellipse
    /// (`atp = 0`).
    #[default]
    Circle,
    /// The polar angle of the point on the ellipse (`atp = 1`).
    Polar,
}

/// The counts of a conic's form over an arc (the pin's `ConicData`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ConicData {
    /// The end angle in degrees, moved into `(start, start + 360]`.
    pub end: f64,
    /// The highest control point index `n`.
    pub last: usize,
    /// The degree `p`.
    pub degree: usize,
}

/// Why a conic's form cannot be built.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum ConicError {
    /// An angle is not finite.
    AngleNotFinite {
        /// The angle.
        angle: f64,
    },
    /// The end angle is more than [`MAX_TURNS`] turns from the start.
    TooManyTurns,
    /// An axis has no direction (zero, or too small or large to normalise).
    ZeroAxis,
    /// A segment's end tangents are parallel or meet nowhere a quartic can use (the pin's
    /// `NL_INP_ERR`).
    ParallelTangents,
    /// The quartic's reparameterisation has no root in `[0, 1]`, or a division cannot be
    /// made (the pin's `NL_NUM_ERR`).
    Numerical,
    /// The Newton iteration for a quintic arc's end did not converge.
    NotConverged,
    /// The quintic arc's ends are found out of order.
    EmptySegment,
    /// The form is not a curve.
    Curve(NurbsError),
}

impl ConicError {
    /// The error's kind: [`ErrorKind::Exhausted`] for [`ConicError::TooManyTurns`],
    /// [`ErrorKind::Unsupported`] where the construction cannot finish, the curve's own for
    /// [`ConicError::Curve`], else [`ErrorKind::Refused`].
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::TooManyTurns => ErrorKind::Exhausted,
            Self::Numerical | Self::NotConverged | Self::EmptySegment => ErrorKind::Unsupported,
            Self::Curve(e) => e.kind(),
            Self::AngleNotFinite { .. } | Self::ZeroAxis | Self::ParallelTangents => {
                ErrorKind::Refused
            }
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::AngleNotFinite { .. } => "conic_angle_not_finite",
            Self::TooManyTurns => "conic_too_many_turns",
            Self::ZeroAxis => "conic_zero_axis",
            Self::ParallelTangents => "conic_parallel_tangents",
            Self::Numerical => "conic_numerical",
            Self::NotConverged => "conic_not_converged",
            Self::EmptySegment => "conic_empty_segment",
            Self::Curve(e) => e.name(),
        }
    }
}

impl fmt::Display for ConicError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::AngleNotFinite { angle } => write!(f, "the angle {angle} is not finite"),
            Self::TooManyTurns => f.write_str("the end angle is too many turns from the start"),
            Self::ZeroAxis => f.write_str("an axis has no direction"),
            Self::ParallelTangents => f.write_str("a segment's end tangents do not meet"),
            Self::Numerical => f.write_str("the construction's arithmetic cannot go on"),
            Self::NotConverged => f.write_str("an end of the quintic arc was not found"),
            Self::EmptySegment => f.write_str("the quintic arc's ends are out of order"),
            Self::Curve(e) => write!(f, "the form is not a curve: {e}"),
        }
    }
}

impl std::error::Error for ConicError {}

impl From<NurbsError> for ConicError {
    fn from(e: NurbsError) -> Self {
        Self::Curve(e)
    }
}

/// The result of a conic's construction.
pub type ConicResult<T> = Result<T, ConicError>;

/// Refuses an arc whose `start` or `end` angle is not finite, the start first.
fn check_angles(start: f64, end: f64) -> ConicResult<()> {
    for angle in [start, end] {
        if !angle.is_finite() {
            return Err(ConicError::AngleNotFinite { angle });
        }
    }
    Ok(())
}

/// The end angle moved into `(start, start + 360]` and the form's counts for `degree`
/// (`N_CrvGetConicData`): a sweep shorter than `1e-6` degrees is a full turn.
///
/// # Errors
///
/// [`ConicError::AngleNotFinite`]; [`ConicError::TooManyTurns`].
pub fn conic_data(degree: ConicDegree, start: f64, end: f64) -> ConicResult<ConicData> {
    check_angles(start, end)?;
    let mut ae = end;
    let mut turns = 0usize;
    while ae < (start + SWEEP_TOL) {
        ae += 360.0;
        turns += 1;
        if turns > MAX_TURNS {
            return Err(ConicError::TooManyTurns);
        }
    }
    while (ae - start) > 360.0 - SWEEP_TOL {
        ae -= 360.0;
        turns += 1;
        if turns > MAX_TURNS {
            return Err(ConicError::TooManyTurns);
        }
    }
    if (ae - start) < SWEEP_TOL {
        ae = start + 360.0;
    }
    let theta = ae - start;
    let (degree, last) = match degree {
        ConicDegree::Quadratic => {
            let n = if theta < 91.0 {
                2
            } else if theta < 181.0 {
                4
            } else if theta < 271.0 {
                6
            } else {
                8
            };
            (2, n)
        }
        ConicDegree::Quartic => {
            let n = if theta < 121.0 {
                4
            } else if theta < 241.0 {
                8
            } else {
                12
            };
            (4, n)
        }
        ConicDegree::Quintic => (5, 5),
    };
    Ok(ConicData {
        end: ae,
        last,
        degree,
    })
}

/// The weights of the unit circle's form from `start` to `end` degrees of `degree`, with the
/// default angle tolerance (`N_CalcCircWeights`).
///
/// # Errors
///
/// Those of [`NurbsCurve::circular_arc`].
pub fn circle_weights(start: f64, end: f64, degree: ConicDegree) -> ConicResult<Vec<f64>> {
    let arc = CircularArc {
        center: [0.0; 3],
        x: [1.0, 0.0, 0.0],
        y: [0.0, 1.0, 0.0],
        radius: 1.0,
        start,
        end,
    };
    let form = NurbsCurve::circular_arc(&arc, DEFAULT_ANGLE_TOL, degree)?;
    Ok(match form.weights() {
        Some(w) => w.to_vec(),
        None => vec![1.0; form.points().len()],
    })
}

impl NurbsCurve<3> {
    /// The form of `degree` of a circle or circular arc (`N_CreateCircArcTol`); a sweep
    /// within `angle_tol` degrees of a full turn closes exactly (module docs).
    ///
    /// # Errors
    ///
    /// Those of [`NurbsCurve::quadratic_arc`], [`NurbsCurve::quartic_arc`] or
    /// [`NurbsCurve::quintic_arc`].
    pub fn circular_arc(
        arc: &CircularArc,
        angle_tol: f64,
        degree: ConicDegree,
    ) -> ConicResult<Self> {
        match degree {
            ConicDegree::Quadratic => Self::quadratic_arc(arc, angle_tol, 0),
            ConicDegree::Quartic => Self::quartic_arc(arc, angle_tol),
            ConicDegree::Quintic => Self::quintic_arc(arc, angle_tol),
        }
    }

    /// The quadratic form of a circular arc in at least `min_arcs` (at most four) equal
    /// segments, double interior knots (`N_CreateQuadraticArcTol`, with the pin's floor on the
    /// count for its fillet sections; `0` is upstream's count from the sweep).
    ///
    /// # Errors
    ///
    /// Those of [`conic_data`]; [`ConicError::ZeroAxis`]; [`ConicError::ParallelTangents`]
    /// where a segment's tangent lines cannot be met (a zero tangent or a bad division);
    /// [`ConicError::Curve`].
    pub fn quadratic_arc(arc: &CircularArc, angle_tol: f64, min_arcs: usize) -> ConicResult<Self> {
        let (c, r, start) = (arc.center, arc.radius, arc.start);
        let cd = conic_data(ConicDegree::Quadratic, start, arc.end)?;
        let narcs = (cd.last / 2).max(min_arcs.min(4));
        let (ae, n) = (cd.end, 2 * narcs);
        let theta = ae - start;
        let dtheta = theta / narcs as f64;
        let x = normalize(arc.x)?;
        let y = normalize(arc.y)?;

        let mut angle = (PI * dtheta) / 360.0;
        let w1 = fmath::cos(angle);
        angle = (PI * start) / 180.0;
        let (mut p0, mut t0) = circle_point(c, x, y, r, angle);
        let mut pw: Vec<[f64; 4]> = Vec::with_capacity(n + 1);
        pw.push(weighted(p0, 1.0));
        let dangle = (PI * dtheta) / 180.0;
        for i in 1..=narcs {
            angle += dangle;
            let (p2, t2) = circle_point(c, x, y, r, angle);
            let p1 = match meet(p0, t0, p2, t2) {
                Ok(Some(hit)) => hit,
                // A segment this flat takes the middle of its ends.
                Ok(None) => combine(0.5, p0, 0.5, p2),
                Err(_) => return Err(ConicError::ParallelTangents),
            };
            pw.push(weighted(p1, w1));
            pw.push(weighted(p2, 1.0));
            if i < narcs {
                p0 = p2;
                t0 = t2;
            }
        }
        close(&mut pw, theta, angle_tol);
        let inner: &[f64] = match narcs {
            2 => &[0.5, 0.5],
            3 => &[1.0 / 3.0, 1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0],
            4 => &[0.25, 0.25, 0.50, 0.50, 0.75, 0.75],
            _ => &[],
        };
        let mut u = vec![0.0; 3];
        u.extend_from_slice(inner);
        u.extend([1.0; 3]);
        form(2, u, &pw)
    }

    /// The quartic form of a circular arc, quadruple interior knots, each quadratic segment
    /// reparameterised (`N_CreateQuarticArcTol`; module docs).
    ///
    /// # Errors
    ///
    /// Those of [`conic_data`]; [`ConicError::ZeroAxis`]; [`ConicError::Numerical`] where
    /// the reparameterisation has no root in `[0, 1]`; [`ConicError::ParallelTangents`];
    /// [`ConicError::Curve`].
    pub fn quartic_arc(arc: &CircularArc, angle_tol: f64) -> ConicResult<Self> {
        let (c, r, start) = (arc.center, arc.radius, arc.start);
        let cd = conic_data(ConicDegree::Quartic, start, arc.end)?;
        let (ae, n) = (cd.end, cd.last);
        let narcs = n / 4;
        let theta = ae - start;
        let x = normalize(arc.x)?;
        let y = normalize(arc.y)?;

        let dtheta = theta / narcs as f64;
        let mut angle = (PI * dtheta) / 180.0;
        let x2 = fmath::cos(angle);
        angle *= 0.5;
        let w1 = fmath::cos(angle);
        angle = (PI * start) / 180.0;
        let (mut p0, mut t0) = circle_point(c, x, y, r, angle);

        // The parameters of the quadratic segment at a quarter and three quarters of the
        // sweep.
        let mut roots = [0.0; 2];
        for (root, share) in roots.iter_mut().zip([0.25, 0.75]) {
            let cs = fmath::cos((share * PI * dtheta) / 180.0);
            let a = 1.0 - 2.0 * w1 + x2 - 2.0 * cs * (1.0 - w1);
            let b = 2.0 * (w1 - 1.0) + 2.0 * cs * (1.0 - w1);
            let cc = 1.0 - cs;
            let disc = b * b - 4.0 * a * cc;
            if disc < 0.0 {
                return Err(ConicError::Numerical);
            }
            let disc = disc.sqrt();
            let v1 = (-b + disc) / (2.0 * a);
            let v2 = (-b - disc) / (2.0 * a);
            *root = if (0.0..=1.0).contains(&v1) {
                v1
            } else if (0.0..=1.0).contains(&v2) {
                v2
            } else {
                return Err(ConicError::Numerical);
            };
        }
        let [u1, u2] = roots;
        // The rational quadratic reparameterisation: its middle control point and weight.
        let a = u1 - u2;
        let wf = -(8.0 + 10.0 * a) / (6.0 * a);
        let fw = (u1 * (10.0 + 6.0 * wf) - 1.0) / 6.0;
        let d = (2.0 * fw * fw) / 3.0;
        let cc = (1.0 - 6.0 * fw + 4.0 * wf * fw - 4.0 * fw * fw) / 3.0;
        let b = (-6.0 * wf + 2.0 * wf * wf - 4.0 * wf * fw + 6.0 * fw + 2.0 * fw * fw) / 3.0;
        let a = wf - fw;

        let mut pw: Vec<[f64; 4]> = vec![[0.0; 4]; n + 1];
        set(&mut pw, 0, weighted(p0, 1.0));
        let dangle = (PI * dtheta) / 180.0;
        let mut j = 0usize;
        for i in 1..=narcs {
            angle += dangle;
            let (p2, t2) = circle_point(c, x, y, r, angle);
            let hit = match meet(p0, t0, p2, t2) {
                Ok(Some(hit)) => hit,
                Ok(None) => return Err(ConicError::ParallelTangents),
                Err(e) => return Err(e),
            };
            let qw = weighted(hit, w1);
            let pj4 = weighted(p2, 1.0);
            set(&mut pw, j + 4, pj4);
            let pj = at(&pw, j);
            let pj1 = combine2h(a, pj, fw, qw);
            set(&mut pw, j + 1, pj1);
            set(&mut pw, j + 2, combine4h(b, pj, cc, qw, d, pj4, 2.0, pj1));
            set(&mut pw, j + 3, combine2h(a, qw, fw, pj4));
            if i < narcs {
                p0 = p2;
                t0 = t2;
            }
            j += 4;
        }
        close(&mut pw, theta, angle_tol);
        let mut u = vec![0.0; 5];
        match narcs {
            2 => u.extend([0.5; 4]),
            3 => {
                u.extend([1.0 / 3.0; 4]);
                u.extend([2.0 / 3.0; 4]);
            }
            _ => {}
        }
        u.extend([1.0; 5]);
        form(4, u, &pw)
    }

    /// The quintic form of a circular arc, one rational Bezier piece: the full quintic circle
    /// starting opposite the arc's middle, the arc extracted between its ends' parameters
    /// (`N_CreateQuinticArcTol`; module docs).
    ///
    /// # Errors
    ///
    /// Those of [`conic_data`]; [`ConicError::ZeroAxis`]; [`ConicError::NotConverged`] where
    /// an end's parameter is not found; [`ConicError::EmptySegment`] for ends out of order;
    /// [`ConicError::Curve`].
    pub fn quintic_arc(arc: &CircularArc, angle_tol: f64) -> ConicResult<Self> {
        let (c, r, start) = (arc.center, arc.radius, arc.start);
        let cd = conic_data(ConicDegree::Quintic, start, arc.end)?;
        let ae = cd.end;
        let mut am = 0.5 * (start + ae);
        am += 180.0;
        let x = normalize(arc.x)?;
        let y = normalize(arc.y)?;

        let mut angle = (PI * start) / 180.0;
        let ps = sum2(c, r * fmath::cos(angle), x, r * fmath::sin(angle), y);
        angle = (PI * ae) / 180.0;
        let pe = sum2(c, r * fmath::cos(angle), x, r * fmath::sin(angle), y);
        angle = (PI * am) / 180.0;
        let cosa = fmath::cos(angle);
        let sina = fmath::sin(angle);
        let pm = sum2(c, r * cosa, x, r * sina, y);
        let t = normalize(combine(-sina, x, cosa, y))?;
        let s = normalize(combine(-cosa, x, -sina, y))?;

        let mut pw = vec![
            weighted(pm, 5.0),
            weighted(combine(1.0, pm, 4.0 * r, t), 1.0),
            weighted(sum2(c, 3.0 * r, s, 2.0 * r, t), 1.0),
            weighted(sum2(c, 3.0 * r, s, -2.0 * r, t), 1.0),
            weighted(combine(1.0, pm, -4.0 * r, t), 1.0),
            weighted(pm, 5.0),
        ];
        let mut u = vec![0.0; 6];
        u.extend([1.0; 6]);
        if (ae - start) > 360.0 - angle_tol {
            let first = at(&pw, 0);
            set(&mut pw, 5, first);
            return form(5, u, &pw);
        }
        let full = form(5, u, &pw)?;
        let mut dangle = start - am;
        dangle += 360.0;
        let us = full.closest(ps, dangle / 360.0)?;
        dangle = ae - am;
        if dangle < 0.0 {
            dangle += 360.0;
        }
        let ue = full.closest(pe, dangle / 360.0)?;
        if ue <= us {
            return Err(ConicError::EmptySegment);
        }
        let range = Extent1d::new(us, ue).ok_or(ConicError::EmptySegment)?;
        Ok(full.trimmed(range)?)
    }

    /// The form of `degree` of an ellipse or elliptical arc: the circle of the major radius
    /// over the matching angles, scaled by `minor / major` towards the major axis
    /// (`N_CreateEllipticalArcAngTypeTol`; `N_CreateEllipticalArcTol` is
    /// [`EllipseAngle::Circle`] with [`DEFAULT_ANGLE_TOL`] for a tolerance that is not
    /// positive).
    ///
    /// # Errors
    ///
    /// [`ConicError::AngleNotFinite`] for either angle; [`ConicError::TooManyTurns`] for the
    /// end angle; [`ConicError::ZeroAxis`]; those of [`NurbsCurve::circular_arc`].
    pub fn elliptical_arc(
        e: &EllipticalArc,
        angle_tol: f64,
        angle: EllipseAngle,
        degree: ConicDegree,
    ) -> ConicResult<Self> {
        let (c, r1, r2, start) = (e.center, e.major, e.minor, e.start);
        let mut ae = e.end;
        let x = normalize(e.x)?;
        let y = normalize(e.y)?;
        check_angles(start, ae)?;
        let mut turns = 0usize;
        while ae <= start {
            ae += 360.0;
            turns += 1;
            if turns > MAX_TURNS {
                return Err(ConicError::TooManyTurns);
            }
        }
        while (ae - start) >= 360.1 {
            ae -= 360.0;
            turns += 1;
            if turns > MAX_TURNS {
                return Err(ConicError::TooManyTurns);
            }
        }
        if (ae - start) > 360.0 {
            ae = start + 360.0;
        }
        let mut polar = [0.0; 2];
        for (out, ang) in polar.iter_mut().zip([start, ae]) {
            let a = (PI * ang) / 180.0;
            let (alf, bet) = match angle {
                EllipseAngle::Circle => (r1 * fmath::cos(a), r2 * fmath::sin(a)),
                EllipseAngle::Polar => {
                    let tn = fmath::tan(a);
                    let mut alf = r1 * r2 / (r2 * r2 + r1 * r1 * tn * tn).sqrt();
                    if fmath::cos(a) < 0.0 {
                        alf = -alf;
                    }
                    let mut bet = r1 * r1 - alf * alf;
                    if bet < 1.0e-12 {
                        bet = 0.0;
                    } else {
                        bet = (r2 / r1) * bet.sqrt();
                    }
                    if fmath::sin(a) < 0.0 {
                        bet = -bet;
                    }
                    (alf, bet)
                }
            };
            let mut ap = (180.0 * fmath::atan2(bet / r2, alf / r1)) / PI;
            if ap.abs() <= POINT_TOL {
                ap = 0.0;
            }
            if ap < 0.0 {
                ap += 360.0;
            }
            *out = ap;
        }
        let circle = CircularArc {
            center: c,
            x,
            y,
            radius: r1,
            start: polar[0],
            end: polar[1],
        };
        let form = Self::circular_arc(&circle, angle_tol, degree)?;
        // Scale each control point towards the major axis, its weight kept.
        let fac = r2 / r1;
        let omf = 1.0 - fac;
        let w: Vec<f64> = match form.weights() {
            Some(w) => w.to_vec(),
            None => vec![1.0; form.points().len()],
        };
        let homogeneous = form.weighted_points().unwrap_or_else(|| form.points());
        let mut weighted_points = Vec::with_capacity(w.len());
        for (hp, &wi) in homogeneous.iter().zip(&w) {
            // The pin's `to_euclid`: by the weight's reciprocal.
            let inv = 1.0 / wi;
            let p = [hp[0] * inv, hp[1] * inv, hp[2] * inv];
            let q = onto_axis(c, x, p);
            let s = combine(fac, p, omf, q);
            weighted_points.push([wi * s[0], wi * s[1], wi * s[2]]);
        }
        Ok(Self::from_homogeneous(
            form.knot_vector().clone(),
            weighted_points,
            w,
        )?)
    }

    /// The parameter of the point of this closed form nearest `p`, from `u0`, by the pin's
    /// Newton iteration (`Curve::closest_pt` at `MODEL_TOL`): the point within `MODEL_TOL`
    /// of `p`, or the iteration's cosine and step within it at its best point.
    fn closest(&self, p: [f64; 3], u0: f64) -> ConicResult<f64> {
        let domain = self.domain();
        let (lo, hi) = (domain.min(), domain.max());
        let pts = self.points();
        let closed = match (pts.first(), pts.last()) {
            (Some(&a), Some(&b)) => dist(a, b) < MODEL_TOL,
            _ => false,
        };
        let mut best: Option<f64> = None;
        let mut best_dis = f64::MAX;
        let mut unew = u0;
        let mut ucount = 0usize;
        for _ in 0..ITER_LIMIT {
            let [d0, d1, d2] = self
                .derivs::<3>(unew, Approach::Above)
                .map_err(|_| ConicError::NotConverged)?;
            let v = sub(d0, p);
            let num = dot(d1, v);
            let der = norm(d1);
            let dis = norm(v);
            if dis < best_dis {
                best = Some(unew);
                best_dis = dis;
            }
            if dis <= MODEL_TOL {
                return best.ok_or(ConicError::NotConverged);
            }
            let zco = num.abs() / (der * dis);
            if !zco.is_finite() {
                return Err(ConicError::NotConverged);
            }
            if zco <= MODEL_TOL && dis == best_dis {
                return best.ok_or(ConicError::NotConverged);
            }
            let den = dot(d2, v) + der * der;
            let step = num / den;
            if !step.is_finite() {
                return Err(ConicError::NotConverged);
            }
            let uold = unew;
            unew = uold - step;
            if closed {
                if unew < lo {
                    if (lo - unew) < (100.0 * (hi - lo)) {
                        while unew < lo {
                            unew += hi - lo;
                        }
                        ucount = 0;
                    } else {
                        if ucount >= 2 {
                            return Err(ConicError::NotConverged);
                        }
                        unew = uold;
                        ucount += 1;
                    }
                } else if unew > hi {
                    if (unew - hi) < (100.0 * (hi - lo)) {
                        while unew > hi {
                            unew += lo - hi;
                        }
                        ucount = 0;
                    } else {
                        if ucount >= 2 {
                            return Err(ConicError::NotConverged);
                        }
                        unew = uold;
                        ucount += 1;
                    }
                } else {
                    ucount = 0;
                }
            } else {
                unew = unew.clamp(lo, hi);
            }
            if ((unew - uold) * der).abs() <= MODEL_TOL && dis == best_dis {
                return best.ok_or(ConicError::NotConverged);
            }
        }
        Err(ConicError::NotConverged)
    }
}

/// The curve of `degree` on knots `u` with homogeneous points `pw`.
fn form(degree: usize, u: Vec<f64>, pw: &[[f64; 4]]) -> ConicResult<NurbsCurve<3>> {
    let kv = KnotVector::new(degree, u)?;
    Ok(NurbsCurve::from_homogeneous(
        kv,
        pw.iter().map(|q| [q[0], q[1], q[2]]).collect(),
        pw.iter().map(|q| q[3]).collect(),
    )?)
}

/// The last point set to the first where the sweep is within `angle_tol` of a full turn.
fn close(pw: &mut [[f64; 4]], theta: f64, angle_tol: f64) {
    if theta > 360.0 - angle_tol
        && let Some(&first) = pw.first()
        && let Some(last) = pw.last_mut()
    {
        *last = first;
    }
}

fn at(pw: &[[f64; 4]], i: usize) -> [f64; 4] {
    pw.get(i).copied().unwrap_or([0.0; 4])
}

fn set(pw: &mut [[f64; 4]], i: usize, q: [f64; 4]) {
    if let Some(slot) = pw.get_mut(i) {
        *slot = q;
    }
}

/// `(w p, w)`.
fn weighted(p: [f64; 3], w: f64) -> [f64; 4] {
    [w * p[0], w * p[1], w * p[2], w]
}

/// `alf a + bet b` per homogeneous coordinate (the pin's `CPoint::combine2`).
fn combine2h(alf: f64, a: [f64; 4], bet: f64, b: [f64; 4]) -> [f64; 4] {
    let [a0, a1, a2, a3] = a;
    let [b0, b1, b2, b3] = b;
    [
        alf * a0 + bet * b0,
        alf * a1 + bet * b1,
        alf * a2 + bet * b2,
        alf * a3 + bet * b3,
    ]
}

/// `alf a + bet b + gam c + del d` per homogeneous coordinate, in the pin's order (its
/// `CPoint::combine4`).
#[allow(clippy::too_many_arguments)]
fn combine4h(
    alf: f64,
    a: [f64; 4],
    bet: f64,
    b: [f64; 4],
    gam: f64,
    c: [f64; 4],
    del: f64,
    d: [f64; 4],
) -> [f64; 4] {
    let mut out = [0.0; 4];
    for ((((o, a), b), c), d) in out.iter_mut().zip(a).zip(b).zip(c).zip(d) {
        *o = alf * a + bet * b + gam * c + del * d;
    }
    out
}

/// `c + alf x + bet y` (the pin's `translate_sum2_pts`).
fn sum2(c: [f64; 3], alf: f64, x: [f64; 3], bet: f64, y: [f64; 3]) -> [f64; 3] {
    [
        c[0] + alf * x[0] + bet * y[0],
        c[1] + alf * x[1] + bet * y[1],
        c[2] + alf * x[2] + bet * y[2],
    ]
}

/// `alf a + bet b` (the pin's `combine2_pts`).
fn combine(alf: f64, a: [f64; 3], bet: f64, b: [f64; 3]) -> [f64; 3] {
    [
        alf * a[0] + bet * b[0],
        alf * a[1] + bet * b[1],
        alf * a[2] + bet * b[2],
    ]
}

/// The point `C + r cos(a) X + r sin(a) Y` and its unit tangent `-sin(a) X + cos(a) Y`.
fn circle_point(c: [f64; 3], x: [f64; 3], y: [f64; 3], r: f64, angle: f64) -> ([f64; 3], [f64; 3]) {
    let cosa = fmath::cos(angle);
    let sina = fmath::sin(angle);
    (
        sum2(c, r * cosa, x, r * sina, y),
        combine(-sina, x, cosa, y),
    )
}

/// `a / |a|`, refused where `1 / |a|` is not finite or zero (the pin's `normalize`).
fn normalize(a: [f64; 3]) -> ConicResult<[f64; 3]> {
    let (unit, _) = normalized(a).ok_or(ConicError::ZeroAxis)?;
    Ok(unit)
}

fn normalized(a: [f64; 3]) -> Option<([f64; 3], f64)> {
    let d = norm(a);
    let inv = 1.0 / d;
    (d > 0.0 && inv.is_finite() && inv > 0.0).then(|| ([inv * a[0], inv * a[1], inv * a[2]], d))
}

/// The middle of the closest points of the lines `p1 + s v1` and `p2 + t v2` ([`lines_meet`],
/// the pin's `isect_line_line`): `None` for parallel lines.
fn meet(p1: [f64; 3], v1: [f64; 3], p2: [f64; 3], v2: [f64; 3]) -> ConicResult<Option<[f64; 3]>> {
    lines_meet(p1, v1, p2, v2).map_err(|e| match e {
        LinesError::ZeroDirection => ConicError::ZeroAxis,
        _ => ConicError::Numerical,
    })
}

/// The foot of `p` on the line through `c` along the unit `x` (the pin's `project_pt_line`;
/// its refusal of a line parallel to the plane cannot arise with a unit `x`, and a point that
/// is not finite is refused by the curve).
fn onto_axis(c: [f64; 3], x: [f64; 3], p: [f64; 3]) -> [f64; 3] {
    let alpha = dot(sub(p, c), x) / dot(x, x);
    combine(1.0, c, alpha, x)
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    norm(sub(a, b))
}
