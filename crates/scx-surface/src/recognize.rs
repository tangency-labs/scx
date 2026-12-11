// Written for solidcorex. Apache-2.0.
//! Quadric recognition: the plane, cylinder, cone, sphere or torus a surface written as
//! another kind or as NURBS stands for, with a proved bound of its deviation (research 74
//! §5.3, SU7). One function, shared by the importer and HLR.
//!
//! - [`recognize`] takes a surface and the uv extent it is used over (a face's box). A cone
//!   whose angle is nearly zero or nearly right is a cylinder or a plane over that extent, in
//!   closed form. A NURBS surface is a quadric when a certificate proves every point of it
//!   over the extent within the accuracy of the analytic surface found; samples only refute.
//!   The other analytic kinds come back as they are.
//! - [`recognize_written`] takes a kind's sizes as a file writes them where the kind
//!   refuses them: a cone of angle zero (a cylinder) and a torus whose major radius is zero
//!   or not above its minor (a sphere, within the major radius).
//!
//! # The NURBS path
//!
//! 1. **Candidates.** Points, normals and principal curvatures at a 5 x 5 grid inside the
//!    extent propose each kind in turn, simplest first (plane, sphere, cylinder, cone,
//!    torus): the plane from the points' least-squares fit, the sphere's centre where the
//!    normal lines meet, the cylinder's axis square to every normal, the cone's axis square
//!    to the normals' spread and its apex where the tangent planes meet, the torus's tube
//!    from the principal curvature every sample shares and its core circle through the
//!    centres of curvature. An exact surface of revolution (one direction rational of
//!    degree 2 in Bezier form, its control triples circular arcs about one line) gives the
//!    cylinder and the cone their axis in closed form from the arcs instead, so a narrow
//!    patch keeps its axis to rounding (row `PF1738`). A candidate further than `64` accuracies (or a millionth of the
//!    surface's size) from a sample is refuted. This is the whole cost of a reject.
//! 2. **Refinement.** Where a point of a 9 x 9 grid over the extent, edges included, is
//!    beyond the accuracy, Levenberg-Marquardt on the closed-form distances there; a point
//!    still beyond it refutes the candidate.
//! 3. **Certificate.** Over each Bezier patch of the surface restricted to the extent, in the
//!    candidate's frame, the implicit form `Q` of the kind in the patch's homogeneous
//!    coordinates is a polynomial in Bernstein form ([`scx_algo::bernstein::Bounded`], with a
//!    running error bound), and `Q / w^m` is a mean of its coefficients' quotients with
//!    positive weights, so no larger than their largest. The kind's distance is bounded by
//!    `|Q / w^m|` over a factor no smaller than its least over the piece (below). A piece
//!    whose bound is above the accuracy is halved; a corner (a surface point) beyond it
//!    refutes. Each piece is one unit of the budget, `2^16` pieces at most. The certificate
//!    is [`crate::certificate::on_analytic`]'s, shared.
//!
//! The bounds, for the distance `d` to the kind and `delta` its radial part:
//! - plane `z = 0`: `|z| = |Z / w|`, directly from the coefficients;
//! - sphere and cylinder of radius `r`: `Q = rho^2 - r^2 = delta (rho + r)` with
//!   `rho + r >= 2 r - delta`;
//! - cone `rho = s = r + k z`: `Q = rho^2 - s^2`, `delta = |rho - s|`, `rho + s >= 2 s_min -
//!   delta` with `s_min > 0` the least `s` over the piece (from `Z / w`), so the foot is on
//!   the cone's own nappe, and `d = delta cos(angle)`;
//! - torus `(R, r)`, `R > r`: `N = (|p|^2 + R^2 - r^2)^2 - 4 R^2 rho^2 = (d_t^2 - r^2)
//!   (d_t'^2 - r^2)` for `d_t` the distance to the core circle and `d_t'` to its opposite
//!   point, so `|N| >= delta (2 r - delta) ((2 R - r - delta)^2 - r^2)`.
//!
//! Each factor holds for `delta` up to a set `delta_max` (an eighth of the smallest size,
//! and no more than twice the accuracy's radial reach, so the factor loses little), so
//! `delta <= B / c` follows where that is under `delta_max` and a corner of the piece is
//! under it: `delta` is continuous over the piece and takes no value between. The torus's
//! second factor also takes `rho` no less than the piece's control points' least reach
//! along their mean direction. A piece with a corner within `1/64` of the accuracy is not
//! proved (`None`): the bound tends to the piece's largest distance as it is halved, but too
//! slowly there for the halvings to end.
//!
//! The deviation is one-sided: the largest distance from a point of the given surface over
//! the extent to the recognised one. It adds `16 eps` of the frame's size for the rounding of
//! the frame's axes.
//!
//! The normals of the result agree with the given surface's over the whole extent, proved
//! ([`agree`], row `PF2065`): the result is reversed where they all oppose, and a candidate
//! whose normals are not proved to take one side (a band shorter than the accuracy read as
//! the plane across it, a quarter turn from its own normal) is refused like one the
//! certificate does not prove.

// `!(x <= bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::matrix::Matrix;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

use crate::balance::{Balance, scaled};

use crate::certificate::{Analytic, Local, Placed, Proof, prove};
use crate::common::Axes;
use crate::cone::Cone;
use crate::cylinder::Cylinder;
use crate::error::SurfaceError;
use crate::nurbs_invert::up;
use crate::plane::Plane;
use crate::sphere::Sphere;
use crate::surface::Surface;
use crate::torus::Torus;

mod agree;
mod shape;

pub use agree::NormalSide;

pub use shape::{RevolvedShape, RuledShape, Rulings, SurfaceShape, surface_shape};

const EPS: f64 = f64::EPSILON;
const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];
/// The candidates' grid, inside the extent: `GRID x GRID`.
const GRID: usize = 5;
/// The refinement's grid, over the extent with its edges: `DENSE x DENSE`.
const DENSE: usize = 9;
/// How far past the accuracy a first candidate may be before refinement, in accuracies.
const LOOSE: f64 = 64.0;
/// The same, as a fraction of the surface's size: the floor where the accuracy is tiny.
const LOOSE_REL: f64 = 1e-6;
/// Levenberg-Marquardt iterations at most.
const LM_STEPS: usize = 30;

/// A recognised surface and the bound of its deviation.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct Recognized {
    /// The analytic surface.
    pub surface: Surface,
    /// A proved upper bound of the distance from every point of the given surface, over
    /// the extent it was recognised over, to [`Recognized::surface`].
    pub deviation: Length,
    /// What the proof of the surface's side left unread ([`Owed::SingularPiece`],
    /// [`Owed::UnreadSpan`]): empty unless a stated exception of [`agree`] applied. Each
    /// is a piece or span of the extent whose sign against the given normals is not proved.
    pub owed: Vec<Owed>,
}

/// A kind's sizes as a file writes them, including those the kind refuses.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Written {
    /// A cone ([`Cone::new`]'s arguments); a half-angle of zero is a cylinder.
    Cone {
        /// The frame.
        frame: Frame,
        /// The radius at `v = 0`.
        radius: Length,
        /// The half-angle, radians, signed.
        half_angle: f64,
        /// The sense.
        sense: Sense,
    },
    /// A torus ([`Torus::new`]'s arguments); a major radius of zero or not above the
    /// minor is a sphere of the minor radius, within the major.
    Torus {
        /// The frame.
        frame: Frame,
        /// The major radius.
        major: Length,
        /// The minor radius.
        minor: Length,
        /// The sense.
        sense: Sense,
    },
}

/// The kind `written` stands for, within `accuracy`: a cone of half-angle zero is the
/// cylinder of its radius (deviation 0); a torus of major radius 0 is the sphere of its
/// minor radius (deviation 0), and one whose major radius is not above its minor (a spindle
/// or horn torus) is that sphere within the major radius, every point of it being a point
/// of the sphere moved by the major radius. Any other sizes give the kind itself, deviation
/// 0, through its constructor.
///
/// # Errors
///
/// The constructor's: sizes that make no surface, and [`SurfaceError::SelfIntersecting`] for
/// a spindle or horn torus whose major radius is above `accuracy`.
pub fn recognize_written(
    written: &Written,
    accuracy: Accuracy,
) -> Result<Recognized, SurfaceError> {
    let exact = |surface| Recognized {
        surface,
        deviation: Length::ZERO,
        owed: Vec::new(),
    };
    match *written {
        Written::Cone {
            frame,
            radius,
            half_angle,
            sense,
        } => {
            if half_angle == 0.0 {
                return Cylinder::new(frame, radius, sense).map(|c| exact(Surface::Cylinder(c)));
            }
            Cone::new(frame, radius, half_angle, sense).map(|c| exact(Surface::Cone(c)))
        }
        Written::Torus {
            frame,
            major,
            minor,
            sense,
        } => {
            let (big, small) = (major.mm(), minor.mm());
            let degenerate = big == 0.0 || (big > 0.0 && big.is_finite() && small >= big);
            if degenerate && big <= accuracy.length().mm() {
                let sphere = Sphere::new(frame, minor, sense)?;
                return Ok(Recognized {
                    surface: Surface::Sphere(sphere),
                    deviation: major,
                    owed: Vec::new(),
                });
            }
            Torus::new(frame, major, minor, sense).map(|t| exact(Surface::Torus(t)))
        }
    }
}

/// The simplest analytic surface within `accuracy` of `surface` over `over`, and the proved
/// bound of its deviation there; `None` where none is proved (a sample beyond the accuracy
/// refutes a candidate, and a candidate the certificate cannot prove is dropped).
///
/// - A cone whose height range over `over` is within twice the accuracy is the plane square
///   to its axis at the middle height; one whose radius range is, the coaxial cylinder of
///   the middle radius; else the cone itself.
/// - A NURBS surface: the module's three steps.
/// - Any other analytic kind: itself, deviation 0.
///
/// Leaf query (research 74 R8): the NURBS certificate charges `budget` and polls `stop`.
///
/// # Errors
///
/// `Refused` for an `over` the surface's domain does not hold ([`Surface::restrict`]'s
/// errors), [`SurfaceError::Exhausted`] when the budget runs out, [`SurfaceError::Stopped`]
/// when `stop` is set, and [`SurfaceError::Defect`] where a Bernstein form cannot be built.
pub fn recognize(
    surface: &Surface,
    over: &Extent2d,
    accuracy: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Recognized>, SurfaceError> {
    recognize_kinds(surface, over, accuracy, RecognizeKinds::All, budget, stop)
}

/// The kinds a recognition may answer with ([`recognize_kinds`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum RecognizeKinds {
    /// Every kind: [`recognize`].
    All,
    /// A plane, a sphere or a cylinder: the first three kinds of [`recognize`]'s order, for
    /// a caller that has no use for a cone or a torus.
    UpToCylinder,
    /// Every kind but the cone: for a caller that reads a plane, a cylinder or a torus and has
    /// no use for a cone (a cone's certificate is then never paid for).
    AllButCone,
    /// A plane alone: the first kind of [`recognize`]'s order, for a caller that reads only a
    /// flat face as its plane (no other kind's certificate is paid for).
    Plane,
    /// A cylinder alone, for a caller that reads only a face on a cylinder as that cylinder
    /// (no other kind's candidate or certificate is paid for; a plane, a sphere or a cone
    /// answers `None`).
    Cylinder,
}

impl RecognizeKinds {
    /// Whether `kind` is one of these.
    const fn holds(self, kind: Kind) -> bool {
        match self {
            Self::All => true,
            Self::UpToCylinder => matches!(kind, Kind::Plane | Kind::Sphere | Kind::Cylinder),
            Self::AllButCone => !matches!(kind, Kind::Cone),
            Self::Plane => matches!(kind, Kind::Plane),
            Self::Cylinder => matches!(kind, Kind::Cylinder),
        }
    }

    /// Whether `surface`'s kind is one of these.
    const fn holds_surface(self, surface: &Surface) -> bool {
        match self {
            Self::All => true,
            Self::UpToCylinder => matches!(
                surface,
                Surface::Plane(_) | Surface::Sphere(_) | Surface::Cylinder(_)
            ),
            Self::AllButCone => !matches!(surface, Surface::Cone(_)),
            Self::Plane => matches!(surface, Surface::Plane(_)),
            Self::Cylinder => matches!(surface, Surface::Cylinder(_)),
        }
    }
}

/// [`recognize`]'s answer where its surface is one of `kinds`, else `None`. The NURBS path
/// tries its kinds in order and answers with the first it proves, so leaving out the kinds
/// after the last of `kinds` changes no answer but the ones of those kinds (now `None`); a
/// kind left out costs no candidate, refinement or certificate (a whole NURBS torus read for a
/// plane or a cylinder costs its torus's certificate otherwise, SD13).
///
/// # Errors
///
/// As [`recognize`], except that the work of a kind left out charges no budget, so a budget
/// [`recognize`] runs out of may last here.
pub fn recognize_kinds(
    surface: &Surface,
    over: &Extent2d,
    accuracy: Accuracy,
    kinds: RecognizeKinds,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Recognized>, SurfaceError> {
    stop.check().map_err(|_| SurfaceError::Stopped)?;
    let restricted = surface.restrict(*over)?;
    let acc = accuracy.length().mm();
    let found = match &restricted {
        Surface::Cone(c) => Some(cone(c, over, acc)),
        Surface::Nurbs(n) => match level(n) {
            Some(l) => nurbs(
                &Surface::Nurbs(l.clone()),
                &l,
                over,
                acc,
                kinds,
                budget,
                stop,
            )?,
            None => nurbs(&restricted, n, over, acc, kinds, budget, stop)?,
        },
        _ => Some(Recognized {
            surface: restricted,
            deviation: Length::ZERO,
            owed: Vec::new(),
        }),
    };
    Ok(found.filter(|r| kinds.holds_surface(&r.surface)))
}

/// One kind's candidate fitted to a NURBS surface's points: what a certificate is then
/// asked about ([`crate::certificate::on_analytic`]). Not proved, not refuted.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct Candidate {
    /// The fitted surface, its sense forward and its frame's x axis arbitrary.
    pub analytic: Analytic,
    /// The largest distance from it at a 9 x 9 grid over the extent, edges included: a
    /// sample (rounded floating point), not a bound.
    pub sampled: Length,
}

/// Each kind's candidate for the NURBS `surface` over `over`, simplest first (plane,
/// sphere, cylinder, cone, torus), whatever its distance: [`recognize`]'s first two steps
/// without its cut-off or its certificate, for a caller that wants each candidate's own
/// verdict (a refutation with its witness included). A candidate whose grid distance is
/// beyond `accuracy` is refined as [`recognize`] refines it. A kind whose fit does not
/// build (a torus with no shared tube curvature, a cone with no apex) is left out, so the
/// list may be empty. Any surface other than NURBS gives an empty list.
///
/// Leaf query (research 74 R8): charges `budget` (25 units for the first grid, 81 for the
/// second, 30 for each refinement) and polls `stop`.
///
/// # Errors
///
/// `Refused` for an `over` the surface's domain does not hold ([`Surface::restrict`]'s
/// errors), [`SurfaceError::Exhausted`] when the budget runs out, and
/// [`SurfaceError::Stopped`] when `stop` is set.
pub fn candidates(
    surface: &Surface,
    over: &Extent2d,
    accuracy: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Candidate>, SurfaceError> {
    stop.check().map_err(|_| SurfaceError::Stopped)?;
    let restricted = surface.restrict(*over)?;
    let Surface::Nurbs(n) = &restricted else {
        return Ok(Vec::new());
    };
    let levelled = level(n).map(Surface::Nurbs);
    let restricted = levelled.unwrap_or(restricted);
    let Surface::Nurbs(n) = &restricted else {
        return Ok(Vec::new());
    };
    let Some(norm) = normalised(n) else {
        return Ok(Vec::new());
    };
    let tick = |budget: &mut Budget, work: u64| -> Result<(), SurfaceError> {
        budget.charge(work).map_err(SurfaceError::Exhausted)?;
        stop.check().map_err(|_| SurfaceError::Stopped)
    };
    tick(budget, (GRID * GRID) as u64)?;
    let samples = grid_samples(&restricted, over, norm);
    if samples.len() < GRID * GRID / 2 {
        return Ok(Vec::new());
    }
    tick(budget, (DENSE * DENSE) as u64)?;
    let pts = dense_points(&restricted, over, norm);
    let acc_n = accuracy.length().mm() / norm.size;
    let mut out = Vec::new();
    // the axis of an exact surface of revolution, read from its arcs' control points (row
    // `PF1738`), chosen up front from the control net: the cylinder's and the cone's
    // candidates take it, and only their sizes are fitted
    let axis = revolution_axis(n, norm, acc_n);
    for kind in KINDS {
        let Some(mut theta) = first_candidate(kind, axis, &samples) else {
            continue;
        };
        if !(max_residual(kind, &theta, pts.iter().copied()) <= acc_n) {
            tick(budget, LM_STEPS as u64)?;
            refine(kind, &mut theta, &pts);
        }
        let sampled = max_residual(kind, &theta, pts.iter().copied()) * norm.size;
        let Some(built) = build(kind, &theta, norm) else {
            continue;
        };
        let Some(analytic) = Analytic::of(&built.surface) else {
            continue;
        };
        if sampled.is_finite() {
            out.push(Candidate {
                analytic,
                sampled: Length::from_mm(sampled),
            });
        }
    }
    Ok(out)
}

/// `n` with its weights levelled along each direction that is one Bezier span
/// ([`crate::balance`], row `PF1835`): the same surface on the same knots and domain, its pace
/// along that direction no longer crushed toward one end, so the samples spread over it and
/// the certificate reads a level weight form. `None` where nothing changes: a polynomial or
/// periodic surface, level weights, or a scaling that would not be exact.
fn level(n: &NurbsSurface<3>) -> Option<std::sync::Arc<NurbsSurface<3>>> {
    let weights = n.weights()?;
    if n.period(ParamAxis::U).is_some() || n.period(ParamAxis::V).is_some() {
        return None;
    }
    let (rows, cols) = (weights.nrows(), weights.ncols());
    let may = [
        rows == n.degree(ParamAxis::U) + 1,
        cols == n.degree(ParamAxis::V) + 1,
    ];
    let b = Balance::of((rows, cols), may, |i, j| weights.get(i, j).copied())?;
    let mut scaled_weights = Vec::with_capacity(rows * cols);
    for i in 0..rows {
        for j in 0..cols {
            scaled_weights.push(scaled(*weights.get(i, j)?, b.at(i, j)?)?);
        }
    }
    let w = Net::new(rows, cols, scaled_weights).ok()?;
    NurbsSurface::new(
        n.knot_vector(ParamAxis::U).clone(),
        n.knot_vector(ParamAxis::V).clone(),
        n.points().clone(),
        Some(w),
    )
    .ok()
    .map(std::sync::Arc::new)
}

/// The normalisation of `n`'s control box: its centre and diagonal; `None` for a box of no
/// size or none at all.
fn normalised(n: &NurbsSurface<3>) -> Option<Norm> {
    let bbox = Extent3d::hull(
        n.points()
            .points()
            .iter()
            .map(|a| Point3::new(a[0], a[1], a[2])),
    )?;
    let (lo, hi) = (bbox.min(), bbox.max());
    let size = (hi - lo).length();
    (size > 0.0 && size.is_finite()).then(|| Norm {
        centre: lo.midpoint(hi),
        size,
    })
}

// ---------------------------------------------------------------- the cone, closed form

/// The cone over `over` as a plane, a cylinder or itself.
fn cone(c: &Cone, over: &Extent2d, acc: f64) -> Recognized {
    let v = over.y_interval();
    let (v0, v1) = (v.min(), v.max());
    let vm = 0.5 * (v0 + v1);
    let reach = v0.abs().max(v1.abs());
    let axes = Axes::new(c.frame(), c.sense());
    let size = axes.o.to_vec().max_dimension();
    let (r, k) = (c.radius().mm(), c.slope());
    // The plane at the middle height: every point's height `v` is within the half-range.
    let plane_dev = up((vm - v0).max(v1 - vm) * (1.0 + 2.0 * EPS) + 8.0 * EPS * (size + reach));
    if plane_dev <= acc {
        // The cone's normal is `(s D - k Z) cos`: against its slope along the axis.
        let z = *c.frame().z() * (-k.signum());
        let origin = axes.o + axes.z * vm;
        if let Some(frame) = Frame::new(origin, z, *c.frame().x()) {
            return Recognized {
                surface: Surface::Plane(Plane::new(frame)),
                deviation: Length::from_mm(plane_dev),
                owed: Vec::new(),
            };
        }
    }
    // The coaxial cylinder of the middle radius: every radius is within the half-range.
    let rc = r + k * vm;
    let cyl_dev = up(
        (k * (v0 - vm)).abs().max((k * (v1 - vm)).abs()) * (1.0 + 4.0 * EPS)
            + 4.0 * EPS * (r + k.abs() * reach),
    );
    if cyl_dev <= acc
        && let Ok(cyl) = Cylinder::new(*c.frame(), Length::from_mm(rc), c.sense())
    {
        return Recognized {
            surface: Surface::Cylinder(cyl),
            deviation: Length::from_mm(cyl_dev),
            owed: Vec::new(),
        };
    }
    Recognized {
        surface: Surface::Cone(*c),
        deviation: Length::ZERO,
        owed: Vec::new(),
    }
}

// ---------------------------------------------------------------- a revolved line

/// The cone or cylinder a procedural surface of revolution whose generator is a straight
/// line stands for, read from its definition, with no fit (row `PF1766`): the axis is the
/// revolution's own, and the meridian is the chord through the generator's end controls
/// ([`crate::Revolution::generator_nurbs`]: a line's two ends, a curve's own net).
///
/// The deviation bound adds three parts: the generator's controls' largest distance from
/// that chord's line (the hull holds the curve, and turning moves no point's distance from
/// the turned line); the line's skew distance from the axis (a skew line turns to a
/// hyperboloid whose meridian `sqrt(s^2 + x^2)` lies within `s` of the chord through its
/// ends, the meridian being convex); and `16 eps` of the frame's size for rounding. A cone
/// nearly a cylinder over the generator's heights is that cylinder ([`recognize`]'s closed
/// form for a cone), adding its own bound. The normals agree with the given surface's over
/// `over`, proved ([`agree`]).
///
/// `None` for any other surface, a generator that is not straight within `accuracy`, one
/// whose controls lie on both sides of the axis (the two nappes), one square to the axis (a
/// plane, which this does not read), where the bound is beyond `accuracy`, or where the
/// normals are not proved to take one side (row `PF2065`).
#[must_use]
pub fn recognize_revolution(
    surface: &Surface,
    over: &Extent2d,
    accuracy: Accuracy,
) -> Option<Recognized> {
    let Surface::Procedural(p) = surface else {
        return None;
    };
    let crate::Definition::Revolution(r) = p.definition() else {
        return None;
    };
    let acc = accuracy.length().mm();
    let g = r.generator_nurbs()?;
    let pts: Vec<Point3> = g
        .points()
        .iter()
        .map(|c| Point3::new(c[0], c[1], c[2]))
        .collect();
    let (&a, &b) = (pts.first()?, pts.last()?);
    let (o, z) = (r.origin(), r.axis().as_vec());
    let height = |q: Point3| (q - o).dot(z);
    let radial = |q: Point3| {
        let w = q - o;
        w - z * w.dot(z)
    };
    let d = b - a;
    let dl = d.length();
    if !(dl > 0.0) {
        return None;
    }
    // straight: every control within `straight` of the chord's line
    let straight = pts
        .iter()
        .map(|&q| (q - a).cross(d).length() / dl)
        .fold(0.0_f64, f64::max);
    // one nappe: no control on the far side of the axis from the farther end
    let (ra, rb) = (radial(a), radial(b));
    let far = if rb.length() > ra.length() { rb } else { ra };
    if pts.iter().any(|&q| radial(q).dot(far) < 0.0) {
        return None;
    }
    let n = z.cross(d);
    let skew = if n.length() > EPS * dl {
        ((a - o).dot(n) / n.length()).abs()
    } else {
        0.0
    };
    // the end the farther from the axis gives the frame
    let (e, other) = if rb.length() > ra.length() {
        (b, a)
    } else {
        (a, b)
    };
    let (he, re) = (height(e), radial(e).length());
    let (dh, dr) = (height(other) - he, radial(other).length() - re);
    if !(dh.abs() > 0.0) {
        return None;
    }
    let slope = dr / dh;
    let (h0, h1) = pts.iter().fold((0.0_f64, 0.0_f64), |(lo, hi), &q| {
        let h = height(q) - he;
        (lo.min(h), hi.max(h))
    });
    let origin = o + z * he;
    let frame = Frame::new(origin, z, hint(z))?;
    let size = origin.to_vec().max_dimension() + re + (h1 - h0);
    let mut deviation = up(straight + skew + 16.0 * EPS * size);
    let (built, local) = if slope == 0.0 {
        let c = Cylinder::new(frame, Length::from_mm(re), Sense::Forward).ok()?;
        (Surface::Cylinder(c), Local::Cylinder { r: re })
    } else {
        let c = Cone::new(
            frame,
            Length::from_mm(re),
            fmath::atan(slope),
            Sense::Forward,
        )
        .ok()?;
        let heights = Extent2d::from_bounds(0.0, h0, 1.0, h1)?;
        let read = cone(&c, &heights, acc);
        deviation = up(deviation + read.deviation.mm());
        match read.surface {
            Surface::Cylinder(k) => {
                let r = k.radius().mm();
                (Surface::Cylinder(k), Local::Cylinder { r })
            }
            // a plane (nearly square to the axis) is not read here; the cone stands
            _ => (
                Surface::Cone(c),
                Local::Cone {
                    r: re,
                    k: c.slope(),
                },
            ),
        }
    };
    if !(deviation <= acc) {
        return None;
    }
    // a leaf read with no budget of its own: the sign proof is bounded by its splits
    let (surface, owed) = oriented(
        built,
        &local,
        surface,
        over,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .ok()??;
    Some(Recognized {
        surface,
        deviation: Length::from_mm(deviation),
        owed,
    })
}

// ---------------------------------------------------------------- the NURBS path

/// A kind's parameters in the normalised coordinates `(p - centre) / size`.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Kind {
    Plane,
    Sphere,
    Cylinder,
    Cone,
    Torus,
}

const KINDS: [Kind; 5] = [
    Kind::Plane,
    Kind::Sphere,
    Kind::Cylinder,
    Kind::Cone,
    Kind::Torus,
];

/// A sample: its point (normalised), unit normal and principal curvatures (normalised).
#[derive(Debug, Clone, Copy)]
struct Sample {
    q: Vec3,
    n: Vec3,
    curv: Option<[f64; 2]>,
}

/// The normalisation: `q = (p - centre) / size`.
#[derive(Debug, Clone, Copy)]
struct Norm {
    centre: Point3,
    size: f64,
}

impl Norm {
    fn to(self, p: Point3) -> Vec3 {
        (p - self.centre) * (1.0 / self.size)
    }

    fn from(self, q: Vec3) -> Point3 {
        self.centre + q * self.size
    }
}

fn nurbs(
    whole: &Surface,
    n: &NurbsSurface<3>,
    over: &Extent2d,
    acc: f64,
    kinds: RecognizeKinds,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Recognized>, SurfaceError> {
    let Some(norm) = normalised(n) else {
        return Ok(None);
    };
    let size = norm.size;
    let tick = |budget: &mut Budget, work: u64| -> Result<(), SurfaceError> {
        budget.charge(work).map_err(SurfaceError::Exhausted)?;
        stop.check().map_err(|_| SurfaceError::Stopped)
    };
    tick(budget, (GRID * GRID) as u64)?;
    let samples = grid_samples(whole, over, norm);
    if samples.len() < GRID * GRID / 2 {
        return Ok(None);
    }
    let acc_n = acc / size;
    let loose = (LOOSE * acc_n).max(LOOSE_REL);
    let mut dense: Option<Vec<Vec3>> = None;
    // the axis of an exact surface of revolution, closed form (row `PF1738`)
    let axis = revolution_axis(n, norm, acc_n);
    for kind in KINDS.into_iter().filter(|&k| kinds.holds(k)) {
        let Some(mut theta) = first_candidate(kind, axis, &samples) else {
            continue;
        };
        if max_residual(kind, &theta, samples.iter().map(|s| s.q)) > loose {
            continue;
        }
        let pts = if let Some(p) = &dense {
            p
        } else {
            tick(budget, (DENSE * DENSE) as u64)?;
            dense.insert(dense_points(whole, over, norm))
        };
        // A candidate already within the accuracy at every point goes to the certificate
        // as it is; refined where it is not, or where the certificate does not prove it.
        let mut refined = false;
        loop {
            if max_residual(kind, &theta, pts.iter().copied()) <= acc_n
                && let Some(built) = build(kind, &theta, norm)
                && let Some(deviation) = certify(n, &built, acc, budget, stop)?
            {
                // a candidate whose normals are not proved to take one side is refused
                // (row `PF2065`), as one the certificate does not prove
                let Some((surface, owed)) = oriented(
                    built.surface,
                    &built.placed.local,
                    whole,
                    over,
                    budget,
                    stop,
                )?
                else {
                    break;
                };
                return Ok(Some(Recognized {
                    surface,
                    deviation: Length::from_mm(deviation),
                    owed,
                }));
            }
            if refined {
                break;
            }
            tick(budget, LM_STEPS as u64)?;
            refine(kind, &mut theta, pts);
            refined = true;
        }
    }
    Ok(None)
}

/// Kind `kind`'s first candidate: about the closed-form `axis` for a cylinder or a cone of
/// an exact surface of revolution ([`about_axis`]), else from the samples ([`candidate`]).
/// Chosen up front from the control net, not after either is refuted.
fn first_candidate(kind: Kind, axis: Option<RevolutionAxis>, samples: &[Sample]) -> Option<Theta> {
    match (kind, axis) {
        (Kind::Cylinder | Kind::Cone, Some(axis)) => about_axis(kind, axis, samples),
        _ => candidate(kind, samples),
    }
}

/// An axis read in closed form: a point on it and its unit direction, normalised.
#[derive(Debug, Clone, Copy)]
struct RevolutionAxis {
    point: Vec3,
    along: Vec3,
}

/// The axis `n` turns about where it is an exact surface of revolution (row `PF1738`, the
/// pin's arc reading in `recognise_analytic`, `SmCircle::IsArc` on the rows): one direction
/// rational of degree 2 in Bezier form (every inner knot doubled), each of its control
/// triples a circular arc, whose centre and plane are closed forms of the triple: the centre
/// `C = P1 + (M - P1) / (1 - w^2)` with `M` the chord's middle and `w = w1 / sqrt(w0 w2)`
/// the arc's half-angle cosine, the plane's normal `(P0 - P1) x (P2 - P1)`. The arcs' normals
/// agree within `acc` (normalised; the recognition's accuracy, as an angle at the net's size)
/// and their centres lie within `acc` of the line through their mean along it. `None`
/// otherwise: the fit's candidate stands. Read in the normalised coordinates of `norm`.
fn revolution_axis(n: &NurbsSurface<3>, norm: Norm, acc: f64) -> Option<RevolutionAxis> {
    [ParamAxis::U, ParamAxis::V]
        .into_iter()
        .find_map(|axis| arcs_axis(n, norm, acc, axis))
}

/// The rounding an arc's control points are read to, in the normed frame (a few hundred
/// units in the last place of the unit box).
const ARC_ROUNDING: f64 = 256.0 * f64::EPSILON;

fn arcs_axis(n: &NurbsSurface<3>, norm: Norm, acc: f64, axis: ParamAxis) -> Option<RevolutionAxis> {
    let weights = n.weights()?;
    if n.degree(axis) != 2 {
        return None;
    }
    // Bezier form along `axis`: the inner knots each doubled
    let knots = n.knots(axis);
    let inner = knots.get(3..knots.len().checked_sub(3)?)?;
    if inner.len() % 2 != 0 || inner.chunks(2).any(|k| k.first() != k.last()) {
        return None;
    }
    let net = n.points();
    let (rows, cols) = (net.nrows(), net.ncols());
    // the lines along `axis`: for u, each column of the net; for v, each row
    let (lines, len) = match axis {
        ParamAxis::U => (cols, rows),
        ParamAxis::V => (rows, cols),
    };
    let at = |line: usize, k: usize| -> Option<(Vec3, f64)> {
        let (i, j) = match axis {
            ParamAxis::U => (k, line),
            ParamAxis::V => (line, k),
        };
        let p = net.get(i, j)?;
        Some((norm.to(Point3::new(p[0], p[1], p[2])), *weights.get(i, j)?))
    };
    // (centre, normal, theta, line)
    let mut arcs: Vec<(Vec3, Vec3, f64, usize)> = Vec::new();
    for line in 0..lines {
        for k in (0..len.checked_sub(2)?).step_by(2) {
            let ((p0, w0), (p1, w1), (p2, w2)) = (at(line, k)?, at(line, k + 1)?, at(line, k + 2)?);
            let normal = (p0 - p1).cross(p2 - p1);
            let nl = normal.length();
            // the half-angle from the leg and the chord (well conditioned for a narrow arc,
            // where the weight's `1 - w^2` is not), the radius from it, and the centre square
            // to the leg on the chord's side
            let (leg, chord) = (p1 - p0, p2 - p0);
            let theta = fmath::atan2(leg.cross(chord).length(), leg.dot(chord));
            let square = chord - leg * (chord.dot(leg) / leg.dot(leg));
            let sl = square.length();
            if !(w0 > 0.0 && w1 > 0.0 && w2 > 0.0 && nl > 0.0 && sl > 0.0 && theta > 0.0) {
                return None;
            }
            let r = leg.length() / fmath::tan(theta);
            let centre = p0 + square * (r / sl);
            // a circular arc: both ends and the conic's middle point as far from the centre
            // (the weight is the half-angle's cosine)
            let middle = (p0 * w0 + p1 * (2.0 * w1) + p2 * w2) * (1.0 / (w0 + 2.0 * w1 + w2));
            if !(((p2 - centre).length() - r).abs() <= acc
                && ((middle - centre).length() - r).abs() <= acc)
            {
                return None;
            }
            // a centre is read to about the points' rounding over `theta^2` (its leg and its
            // turn both shrink with the arc): weighted by `theta^4`, the inverse of that
            // variance, a sliver arc at a face's edge does not move the axis
            arcs.push((centre, normal * (1.0 / nl), theta, line));
        }
    }
    let weight = |theta: f64| (theta * theta) * (theta * theta);
    let (_, first, _, _) = *arcs.first()?;
    let along = arcs
        .iter()
        .map(|&(_, d, t, _)| {
            if d.dot(first) < 0.0 {
                -d * weight(t)
            } else {
                d * weight(t)
            }
        })
        .fold(Vec3::new(0.0, 0.0, 0.0), |a, d| a + d);
    let along = along * (1.0 / along.length());
    let total: f64 = arcs.iter().map(|&(_, _, t, _)| weight(t)).sum();
    let point = arcs
        .iter()
        .fold(Vec3::new(0.0, 0.0, 0.0), |a, &(c, _, t, _)| {
            a + c * weight(t)
        })
        * (1.0 / total);
    // the axis runs the way the arcs' centres advance from the first line to the last (the
    // surface's other parameter), as the fit orients it
    let (&(c0, _, _, l0), &(c1, _, _, l1)) = (arcs.first()?, arcs.last()?);
    let along = if l1 > l0 && (c1 - c0).dot(along) < 0.0 {
        -along
    } else {
        along
    };
    let off = |c: Vec3| {
        let w = c - point;
        (w - along * w.dot(along)).length()
    };
    // an exact surface of revolution: every arc on the axis to the rounding its centre (over
    // `theta^2`) and its plane (over `theta`) are read to, and to the accuracy; a net bent off
    // its revolution past that is fitted instead
    let agree = arcs.iter().all(|&(c, d, t, _)| {
        d.cross(along).length() <= acc.min(ARC_ROUNDING / t)
            && off(c) <= acc.min(ARC_ROUNDING / (t * t))
    });
    (agree && along.length().is_finite()).then_some(RevolutionAxis { point, along })
}

/// The cylinder's or the cone's candidate about the closed-form `axis` (row `PF1738`): the
/// cylinder's radius the samples' mean distance from it; the cone's radius and slope the
/// least-squares line of the samples' distance from the axis against their height along it,
/// placed at their mean height.
fn about_axis(kind: Kind, axis: RevolutionAxis, samples: &[Sample]) -> Option<Theta> {
    let RevolutionAxis { point, along: a } = axis;
    let zr: Vec<(f64, f64)> = samples
        .iter()
        .map(|s| {
            let w = s.q - point;
            (w.dot(a), w.cross(a).length())
        })
        .collect();
    let zbar = mean(zr.iter().map(|&(z, _)| z));
    let rbar = mean(zr.iter().map(|&(_, r)| r));
    match kind {
        Kind::Cylinder => Some(vec![point.x, point.y, point.z, a.x, a.y, a.z, rbar]),
        Kind::Cone => {
            let szz: f64 = zr.iter().map(|&(z, _)| (z - zbar) * (z - zbar)).sum();
            let szr: f64 = zr.iter().map(|&(z, r)| (z - zbar) * (r - rbar)).sum();
            if !(szz > 0.0) {
                return None;
            }
            let k = szr / szz;
            let o = point + a * zbar;
            Some(vec![o.x, o.y, o.z, a.x, a.y, a.z, rbar, k])
        }
        _ => None,
    }
}

/// The grid's parameters: `count` values over `[lo, hi]`, inside (`inside`) or with the ends.
fn ticks(lo: f64, hi: f64, count: usize, inside: bool) -> impl Iterator<Item = f64> {
    (0..count).map(move |i| {
        let t = if inside {
            (i as f64 + 0.5) / count as f64
        } else {
            i as f64 / (count - 1) as f64
        };
        lo + (hi - lo) * t
    })
}

fn grid_samples(s: &Surface, over: &Extent2d, norm: Norm) -> Vec<Sample> {
    let (u, v) = (over.x_interval(), over.y_interval());
    let mut out = Vec::with_capacity(GRID * GRID);
    for x in ticks(u.min(), u.max(), GRID, true) {
        for y in ticks(v.min(), v.max(), GRID, true) {
            let j = s.jet::<2>(Point2::new(x, y), ABOVE);
            let (Some(p), Some(su), Some(sv), Some(suu), Some(suv), Some(svv)) = (
                j.get(0, 0),
                j.get(1, 0),
                j.get(0, 1),
                j.get(2, 0),
                j.get(1, 1),
                j.get(0, 2),
            ) else {
                continue;
            };
            let Some(n) = su.cross(sv).normalized() else {
                continue;
            };
            let n = n.as_vec();
            let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
            let (l, m, nn) = (suu.dot(n), suv.dot(n), svv.dot(n));
            let det = e * g - f * f;
            let curv = (det > 0.0).then(|| {
                let gauss = (l * nn - m * m) / det;
                let mean = (e * nn - 2.0 * f * m + g * l) / (2.0 * det);
                let disc = (mean * mean - gauss).max(0.0).sqrt();
                [(mean - disc) * norm.size, (mean + disc) * norm.size]
            });
            let q = norm.to(Point3::new(p.x, p.y, p.z));
            if q.is_finite() && n.is_finite() {
                out.push(Sample { q, n, curv });
            }
        }
    }
    out
}

fn dense_points(s: &Surface, over: &Extent2d, norm: Norm) -> Vec<Vec3> {
    let (u, v) = (over.x_interval(), over.y_interval());
    let mut out = Vec::with_capacity(DENSE * DENSE);
    for x in ticks(u.min(), u.max(), DENSE, false) {
        for y in ticks(v.min(), v.max(), DENSE, false) {
            let q = norm.to(s.point(Point2::new(x, y)));
            if q.is_finite() {
                out.push(q);
            }
        }
    }
    out
}

// ---------------------------------------------------------------- candidates

/// The parameters, by kind:
/// - plane `[p, n]`, sphere `[c, r]`, cylinder `[q, a, r]`, cone `[o, a, r0, k]` (radius
///   `r0 + k z` at height `z` above `o`), torus `[c, a, R, r]`.
type Theta = Vec<f64>;

fn v3(t: &[f64], i: usize) -> Vec3 {
    let g = |k: usize| t.get(i + k).copied().unwrap_or(f64::NAN);
    Vec3::new(g(0), g(1), g(2))
}

fn s1(t: &[f64], i: usize) -> f64 {
    t.get(i).copied().unwrap_or(f64::NAN)
}

/// The signed distance of `q` from the kind (from the cone's line, for the cone).
fn residual(kind: Kind, t: &[f64], q: Vec3) -> f64 {
    match kind {
        Kind::Plane => {
            let n = v3(t, 3);
            (q - v3(t, 0)).dot(n) / n.length()
        }
        Kind::Sphere => (q - v3(t, 0)).length() - s1(t, 3),
        Kind::Cylinder => {
            let a = v3(t, 3);
            (q - v3(t, 0)).cross(a).length() / a.length() - s1(t, 6)
        }
        Kind::Cone => {
            let a = v3(t, 3);
            let al = a.length();
            let w = q - v3(t, 0);
            let (z, rho) = (w.dot(a) / al, w.cross(a).length() / al);
            let k = s1(t, 7);
            (rho - s1(t, 6) - k * z) / (1.0 + k * k).sqrt()
        }
        Kind::Torus => {
            let a = v3(t, 3);
            let al = a.length();
            let w = q - v3(t, 0);
            let (z, rho) = (w.dot(a) / al, w.cross(a).length() / al);
            let big = s1(t, 6);
            ((rho - big) * (rho - big) + z * z).sqrt() - s1(t, 7)
        }
    }
}

fn max_residual(kind: Kind, t: &[f64], qs: impl Iterator<Item = Vec3>) -> f64 {
    let mut m = 0.0_f64;
    for q in qs {
        let r = residual(kind, t, q).abs();
        if !r.is_finite() {
            return f64::INFINITY;
        }
        m = m.max(r);
    }
    m
}

fn mean(xs: impl Iterator<Item = f64>) -> f64 {
    let (mut s, mut c) = (0.0, 0.0);
    for x in xs {
        s += x;
        c += 1.0;
    }
    s / c
}

fn mean3(xs: impl Iterator<Item = Vec3>) -> Vec3 {
    let (mut s, mut c) = (Vec3::new(0.0, 0.0, 0.0), 0.0);
    for x in xs {
        s += x;
        c += 1.0;
    }
    s * (1.0 / c)
}

/// The symmetric 3 x 3 `sum f(x) f(x)^T`'s eigenvectors, smallest eigenvalue first.
fn eigen(rows: impl Iterator<Item = Vec3>) -> Option<([f64; 3], [Vec3; 3])> {
    let mut m = [0.0; 9];
    for v in rows {
        let a = [v.x, v.y, v.z];
        for (i, ai) in a.iter().enumerate() {
            for (j, aj) in a.iter().enumerate() {
                if let Some(slot) = m.get_mut(3 * i + j) {
                    *slot += ai * aj;
                }
            }
        }
    }
    let mut mat = Matrix::from_row_major(3, 3, m.to_vec()).ok()?;
    mat.compute_3x3_eigen_vectors().ok()
}

/// `x` with `A x = b` for the 3 x 3 `A`, `None` where it is near singular.
fn solve3(a: [f64; 9], b: Vec3) -> Option<Vec3> {
    let m = Matrix::from_row_major(3, 3, a.to_vec()).ok()?;
    let s = m.solve_linear_system(&[b.x, b.y, b.z]).ok()?;
    if s.near_singular {
        return None;
    }
    let v = Vec3::new(
        s.x.first().copied()?,
        s.x.get(1).copied()?,
        s.x.get(2).copied()?,
    );
    v.is_finite().then_some(v)
}

/// `sum (I - n n^T)` and `sum (I - n n^T) q` over the samples: where the normal lines meet.
fn normal_lines(samples: &[Sample]) -> ([f64; 9], Vec3) {
    let mut a = [0.0; 9];
    let mut b = Vec3::new(0.0, 0.0, 0.0);
    for s in samples {
        let n = [s.n.x, s.n.y, s.n.z];
        for (i, ni) in n.iter().enumerate() {
            for (j, nj) in n.iter().enumerate() {
                if let Some(slot) = a.get_mut(3 * i + j) {
                    *slot += if i == j { 1.0 } else { 0.0 } - ni * nj;
                }
            }
        }
        b += s.q - s.n * s.n.dot(s.q);
    }
    (a, b)
}

fn candidate(kind: Kind, samples: &[Sample]) -> Option<Theta> {
    let qs = || samples.iter().map(|s| s.q);
    match kind {
        Kind::Plane => {
            let c = mean3(qs());
            let (_, vecs) = eigen(qs().map(|q| q - c))?;
            let n = *vecs.first()?;
            Some(vec![c.x, c.y, c.z, n.x, n.y, n.z])
        }
        Kind::Sphere => {
            let (a, b) = normal_lines(samples);
            let c = solve3(a, b)?;
            let r = mean(qs().map(|q| (q - c).length()));
            Some(vec![c.x, c.y, c.z, r])
        }
        Kind::Cylinder => {
            let (_, vecs) = eigen(samples.iter().map(|s| s.n))?;
            let ax = *vecs.first()?;
            let (mut a, mut b) = normal_lines(samples);
            let count = samples.len() as f64;
            let axv = [ax.x, ax.y, ax.z];
            for (i, ai) in axv.iter().enumerate() {
                for (j, aj) in axv.iter().enumerate() {
                    if let Some(slot) = a.get_mut(3 * i + j) {
                        *slot += count * ai * aj;
                    }
                }
            }
            b += ax * (count * ax.dot(mean3(qs())));
            let q0 = solve3(a, b)?;
            let r = mean(qs().map(|q| (q - q0).cross(ax).length()));
            Some(vec![q0.x, q0.y, q0.z, ax.x, ax.y, ax.z, r])
        }
        Kind::Cone => {
            let nbar = mean3(samples.iter().map(|s| s.n));
            let (_, vecs) = eigen(samples.iter().map(|s| s.n - nbar))?;
            let mut ax = *vecs.first()?;
            // The tangent planes meet at the apex: `n . x = n . q`.
            let mut a = [0.0; 9];
            let mut b = Vec3::new(0.0, 0.0, 0.0);
            for s in samples {
                let n = [s.n.x, s.n.y, s.n.z];
                for (i, ni) in n.iter().enumerate() {
                    for (j, nj) in n.iter().enumerate() {
                        if let Some(slot) = a.get_mut(3 * i + j) {
                            *slot += ni * nj;
                        }
                    }
                }
                b += s.n * s.n.dot(s.q);
            }
            let apex = solve3(a, b)?;
            if mean(qs().map(|q| (q - apex).dot(ax))) < 0.0 {
                ax *= -1.0;
            }
            let zbar = mean(qs().map(|q| (q - apex).dot(ax)));
            let rbar = mean(qs().map(|q| (q - apex).cross(ax).length()));
            if !(zbar > 0.0) {
                return None;
            }
            let k = rbar / zbar;
            let o = apex + ax * zbar;
            Some(vec![o.x, o.y, o.z, ax.x, ax.y, ax.z, rbar, k])
        }
        Kind::Torus => torus_candidate(samples),
    }
}

/// The torus from the tube's curvature, which every sample shares, and the core circle
/// through three centres of curvature.
fn torus_candidate(samples: &[Sample]) -> Option<Theta> {
    let middle = samples.get(samples.len() / 2)?;
    let shared = |kappa: f64| {
        kappa.abs() > 0.0
            && samples.iter().all(|s| {
                s.curv
                    .is_some_and(|c| c.iter().any(|&x| (x - kappa).abs() <= 0.05 * kappa.abs()))
            })
    };
    let kappa = middle.curv?.into_iter().find(|&k| shared(k))?;
    let centre = |s: &Sample| s.q + s.n * (1.0 / kappa);
    // Three centres far apart: the first and last samples and the middle one.
    let (a, b, c) = (
        centre(samples.first()?),
        centre(middle),
        centre(samples.last()?),
    );
    let (ab, ac) = (b - a, c - a);
    let normal = ab.cross(ac);
    let nn = normal.length_squared();
    if !(nn > 0.0) {
        return None;
    }
    // The circumcentre of `a, b, c`.
    let o = a
        + (normal.cross(ab) * ac.length_squared() + ac.cross(normal) * ab.length_squared())
            * (0.5 / nn);
    let ax = normal * (1.0 / nn.sqrt());
    let big = (a - o).length();
    let small = 1.0 / kappa.abs();
    (big > small).then(|| vec![o.x, o.y, o.z, ax.x, ax.y, ax.z, big, small])
}

// ---------------------------------------------------------------- refinement

/// Levenberg-Marquardt on the residuals at `pts`, forward differences.
fn refine(kind: Kind, theta: &mut Theta, pts: &[Vec3]) {
    let m = theta.len();
    let cost = |t: &[f64]| -> f64 {
        pts.iter()
            .map(|&q| {
                let r = residual(kind, t, q);
                r * r
            })
            .sum()
    };
    let mut best = cost(theta);
    if !best.is_finite() {
        return;
    }
    let mut lambda = 1e-3;
    for _ in 0..LM_STEPS {
        let base: Vec<f64> = pts.iter().map(|&q| residual(kind, theta, q)).collect();
        let mut jac = vec![0.0; pts.len() * m];
        for j in 0..m {
            let Some(&tj) = theta.get(j) else { continue };
            let h = 1e-7 * tj.abs().max(1.0);
            let mut t = theta.clone();
            if let Some(slot) = t.get_mut(j) {
                *slot = tj + h;
            }
            for (i, (&q, &r0)) in pts.iter().zip(&base).enumerate() {
                if let Some(slot) = jac.get_mut(i * m + j) {
                    *slot = (residual(kind, &t, q) - r0) / h;
                }
            }
        }
        let mut jtj = vec![0.0; m * m];
        let mut jtr = vec![0.0; m];
        for (i, &r) in base.iter().enumerate() {
            let row = jac.get(i * m..(i + 1) * m).unwrap_or(&[]);
            for (a, &ja) in row.iter().enumerate() {
                if let Some(slot) = jtr.get_mut(a) {
                    *slot -= ja * r;
                }
                for (b, &jb) in row.iter().enumerate() {
                    if let Some(slot) = jtj.get_mut(a * m + b) {
                        *slot += ja * jb;
                    }
                }
            }
        }
        let mut improved = false;
        for _ in 0..8 {
            let mut a = jtj.clone();
            for d in 0..m {
                if let Some(slot) = a.get_mut(d * m + d) {
                    *slot += lambda * *slot + 1e-15;
                }
            }
            let Some(step) = Matrix::from_row_major(m, m, a)
                .ok()
                .and_then(|mat| mat.solve_linear_system(&jtr).ok())
            else {
                lambda *= 10.0;
                continue;
            };
            let trial: Theta = theta.iter().zip(&step.x).map(|(t, s)| t + s).collect();
            let c = cost(&trial);
            if c < best {
                let small = best - c <= 1e-15 * best;
                *theta = trial;
                best = c;
                lambda = (lambda * 0.1).max(1e-12);
                improved = !small;
                break;
            }
            lambda *= 10.0;
        }
        if !improved {
            break;
        }
    }
}

// ---------------------------------------------------------------- the analytic surface

struct Built {
    surface: Surface,
    placed: Placed,
}

/// A unit vector square to `z`.
fn hint(z: Vec3) -> Vec3 {
    let (x, y, w) = (z.x.abs(), z.y.abs(), z.z.abs());
    if x <= y && x <= w {
        Vec3::new(1.0, 0.0, 0.0)
    } else if y <= w {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    }
}

fn build(kind: Kind, t: &[f64], norm: Norm) -> Option<Built> {
    let len = |x: f64| Length::from_mm(x * norm.size);
    let frame = |o: Vec3, z: Vec3| Frame::new(norm.from(o), z, hint(z));
    let (surface, local, frame) = match kind {
        Kind::Plane => {
            let f = frame(v3(t, 0), v3(t, 3))?;
            (Surface::Plane(Plane::new(f)), Local::Plane, f)
        }
        Kind::Sphere => {
            let f = frame(v3(t, 0), Vec3::new(0.0, 0.0, 1.0))?;
            let s = Sphere::new(f, len(s1(t, 3)), Sense::Forward).ok()?;
            let r = s.radius().mm();
            (Surface::Sphere(s), Local::Sphere { r }, f)
        }
        Kind::Cylinder => {
            let f = frame(v3(t, 0), v3(t, 3))?;
            let c = Cylinder::new(f, len(s1(t, 6)), Sense::Forward).ok()?;
            let r = c.radius().mm();
            (Surface::Cylinder(c), Local::Cylinder { r }, f)
        }
        Kind::Cone => {
            let (mut a, mut k) = (v3(t, 3), s1(t, 7));
            if k < 0.0 {
                a *= -1.0;
                k = -k;
            }
            let f = frame(v3(t, 0), a)?;
            let c = Cone::new(f, len(s1(t, 6)), fmath::atan(k), Sense::Forward).ok()?;
            let (r, k) = (c.radius().mm(), c.slope());
            (Surface::Cone(c), Local::Cone { r, k }, f)
        }
        Kind::Torus => {
            let f = frame(v3(t, 0), v3(t, 3))?;
            let s = Torus::new(f, len(s1(t, 6)), len(s1(t, 7)), Sense::Forward).ok()?;
            let (big, small) = (s.major().mm(), s.minor().mm());
            (Surface::Torus(s), Local::Torus { big, small }, f)
        }
    };
    Some(Built {
        surface,
        placed: Placed {
            local,
            origin: frame.origin(),
            axes: [frame.x().as_vec(), frame.y().as_vec(), frame.z().as_vec()],
        },
    })
}

/// The side the normals of `given` over `over` take against the natural normal of the
/// analytic surface `exact` ([`NormalSide::opposed`]), with what the proof left unread
/// ([`NormalSide::owed`]), or `None` where they are not proved to take one side: proved over
/// the whole extent as [`recognize`] proves its result's side (rows `PF2065`, `PF2537`), so a
/// caller holding a surface and a form of it reads the side from this, not from one point.
/// `None` too for an `exact` that is not a plane, sphere, cylinder, cone or torus. Leaf
/// query: one unit of `budget` per piece, `stop` polled.
///
/// # Errors
///
/// [`SurfaceError::Exhausted`] when `budget` runs out, [`SurfaceError::Stopped`] when `stop`
/// is set.
pub fn normals_oppose(
    exact: &Surface,
    given: &Surface,
    over: &Extent2d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<NormalSide>, SurfaceError> {
    let Some((forward, turned)) = agree::Forward::natural(exact) else {
        return Ok(None);
    };
    Ok(
        agree::opposed(given, over, forward, budget, stop)?.map(|side| NormalSide {
            opposed: side.opposed != turned,
            owed: side.owed,
        }),
    )
}

/// `built`'s surface (with what the proof left unread), reversed where the given surface's
/// normals oppose its own over the whole of `over`; `None` where they are not proved to take one side ([`agree`]).
fn oriented(
    built: Surface,
    local: &Local,
    given: &Surface,
    over: &Extent2d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Surface, Vec<Owed>)>, SurfaceError> {
    let Some(forward) = agree::Forward::of(&built, local) else {
        return Ok(None);
    };
    let Some(side) = agree::opposed(given, over, forward, budget, stop)? else {
        return Ok(None);
    };
    let owed = side.owed;
    if !side.opposed {
        return Ok(Some((built, owed)));
    }
    Ok(match built {
        // The plane's normal is its frame's z: the frame turned over, x kept.
        Surface::Plane(k) => {
            let f = k.frame();
            Frame::new(f.origin(), f.z().as_vec() * -1.0, f.x().as_vec())
                .map(|f| (Surface::Plane(Plane::new(f)), owed))
        }
        other => Some((other.reversed(ParamAxis::U).0, owed)),
    })
}

/// The bound of the deviation of `n` from `built`, proved, or `None` (refuted or not
/// proved): [`crate::certificate`]'s surface certificate.
fn certify(
    n: &NurbsSurface<3>,
    built: &Built,
    acc: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, SurfaceError> {
    Ok(match prove(n, &built.placed, acc, budget, stop)? {
        Proof::Proved { bound } => Some(bound.mm()),
        Proof::Refuted { .. } | Proof::Undecided { .. } => None,
    })
}
