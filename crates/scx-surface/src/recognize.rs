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
//!    A net whose control polygon is straight along a parameter, to half of what a ball's own
//!    circles bend over its length, is asked for no ball (row `PF11638`): it may lie within the
//!    accuracy of one only for being short that way. This is a screen: the kinds after the ball
//!    (cylinder, cone, torus) are asked as ever, and each still needs its certificate.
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

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::matrix::Matrix;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{Boundary, Net, NurbsSurface, ParamAxis};

use crate::balance::{Balance, scaled};

use crate::certificate::{
    Analytic, Local, Placed, Proof, most_tilt, offset_excess, on_analytic, prove,
};
use crate::common::Axes;
use crate::cone::Cone;
use crate::cylinder::Cylinder;
use crate::error::SurfaceError;
use crate::nurbs_invert::up;
use crate::plane::Plane;
use crate::sphere::Sphere;
use crate::stand_in::StandInError;
use crate::surface::Surface;
use crate::torus::Torus;

mod agree;
mod shape;

pub use agree::NormalSide;
pub use agree::repaired::{RepairedPole, RepairedSide};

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
    /// [`Owed::UnreadSpan`], [`Owed::RoundedPole`]): empty unless a stated exception of [`agree`]
    /// applied. Each is a piece, span or strip of the extent whose sign against the given normals is
    /// not proved.
    pub owed: Vec<Owed>,
    /// The box [`Recognized::surface`]'s side is proved over, in the given surface's own parameters,
    /// where that is not the whole extent: it stops short of an end the given surface is drawn to a
    /// point at by rounding alone ([`NormalSide::short`]), by a strip whose image is no longer across
    /// than the accuracy asked for (rows `PF6775`, `PF6664`). Then [`Owed::RoundedPole`] is owed. The
    /// deviation holds on the strip too. Where no strip is that small nothing is recognised.
    pub short: Option<Extent2d>,
}

impl Recognized {
    /// Whether no strip is left out of what the side is proved over ([`Recognized::short`]): what a
    /// caller asks that takes [`Recognized::surface`]'s side for the whole face, besides the kind and
    /// the distance: where one is left out, it keeps the given surface, or shows that its face is clear of
    /// the strip.
    #[must_use]
    pub fn side_reaches_ends(&self) -> bool {
        self.short.is_none()
    }

    /// Whether the side is proved over the whole of a face read over `over` (the extent asked): no
    /// strip is left out, or the box it is proved over ([`Recognized::short`]) holds `trim`, an
    /// enclosure of the face's own region, within `over`. `trim` is asked for only where a strip is
    /// left out; `None` holds nothing. [`Owed::SingularPiece`] and [`Owed::UnreadSpan`] are not asked
    /// about.
    #[must_use]
    pub fn side_holds(&self, over: Extent2d, trim: impl FnOnce() -> Option<Extent2d>) -> bool {
        self.short.is_none_or(|b| {
            trim()
                .and_then(|t| t.intersect(over))
                .is_some_and(|t| b.union(t) == b)
        })
    }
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
    /// minor is a sphere of the minor radius, within the major, and one equal to the minor is
    /// a horn torus.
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
/// of the sphere moved by the major radius. Radii that are equal are the horn torus
/// (deviation 0). A minor radius above the major by however little is not read as that: its
/// tube crosses the axis off the centre (by `sqrt(r^2 - R^2)`, `5.1e-5` for radii of 1.3 that
/// differ by `1e-9`), where the caller's own vertices are. Any other sizes give the kind
/// itself, deviation 0, through its constructor.
///
/// # Errors
///
/// The constructor's: sizes that make no surface, and [`SurfaceError::SelfIntersecting`] for
/// a spindle torus whose major radius is above `accuracy`.
pub fn recognize_written(
    written: &Written,
    accuracy: Accuracy,
) -> Result<Recognized, SurfaceError> {
    let exact = |surface| Recognized {
        surface,
        deviation: Length::ZERO,
        owed: Vec::new(),
        short: None,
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
                    short: None,
                });
            }
            if big == small {
                return Torus::horn(frame, major, sense).map(|t| exact(Surface::Torus(t)));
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
/// - A NURBS surface: the module's three steps. A fitted torus whose radii are equal within
///   half the accuracy, or whose minor radius passes its major, is read as the horn torus of
///   their mean and proved as that.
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
    /// A plane, a sphere, a cylinder or a cone: every kind but the torus, for a caller that has
    /// no use for one.
    UpToCone,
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
            Self::UpToCone => !matches!(kind, Kind::Torus),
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
            Self::UpToCone => matches!(
                surface,
                Surface::Plane(_) | Surface::Sphere(_) | Surface::Cylinder(_) | Surface::Cone(_)
            ),
            Self::AllButCone => !matches!(surface, Surface::Cone(_)),
            Self::Plane => matches!(surface, Surface::Plane(_)),
            Self::Cylinder => matches!(surface, Surface::Cylinder(_)),
        }
    }
}

/// `over` with each direction it spans a period or more of a net's in replaced by the turn between the
/// net's knots: the same points. The box of a face whose loops lie either side of the net's cut is
/// longer than a turn (row `PF5973`), and no net is cut out over it.
fn within_a_turn(surface: &Surface, over: Extent2d) -> Extent2d {
    let Surface::Nurbs(n) = surface else {
        return over;
    };
    let turn = n.domain();
    let axis = |axis, over: Extent1d, turn: Extent1d| match n.period(axis) {
        Some(p) if over.length() >= p => turn,
        _ => over,
    };
    Extent2d::from_intervals(
        axis(ParamAxis::U, over.x_interval(), turn.x_interval()),
        axis(ParamAxis::V, over.y_interval(), turn.y_interval()),
    )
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
    let over = &within_a_turn(surface, *over);
    let restricted = surface.restrict(*over)?;
    let acc = accuracy.length().mm();
    let found = match &restricted {
        Surface::Cone(c) => Some(cone(c, over, acc)),
        Surface::Nurbs(n) => {
            if let Some((l, pace)) = level(n) {
                let whole = Surface::Nurbs(l.clone());
                nurbs([&whole, &whole], &l, over, acc, kinds, budget, stop)?.and_then(|r| {
                    // the same points at other parameters: the box is taken back to the caller's
                    let short = match r.short {
                        Some(b) => Some(own_box(&whole, pace, &b, acc)?),
                        None => None,
                    };
                    Some(Recognized { short, ..r })
                })
            } else {
                nurbs([&restricted, surface], n, over, acc, kinds, budget, stop)?
            }
        }
        _ => Some(Recognized {
            surface: restricted,
            deviation: Length::ZERO,
            owed: Vec::new(),
            short: None,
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
    let levelled = level(n).map(|(l, _)| Surface::Nurbs(l));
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
    // candidates take it, and only their sizes are fitted; a sphere takes its seat (`PF3709`)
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
        let Some(built) = build(kind, &theta, norm, axis.map(|a| a.seat)) else {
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
/// periodic surface, level weights, or a scaling that would not be exact. With the change of pace.
fn level(n: &NurbsSurface<3>) -> Option<(Arc<NurbsSurface<3>>, Balance)> {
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
    NurbsSurface::remade(
        n.knot_vector(ParamAxis::U).clone(),
        n.knot_vector(ParamAxis::V).clone(),
        n.points().clone(),
        Some(w),
        *n.side_origins(),
    )
    .ok()
    .map(|l| (Arc::new(l), b))
}

/// The box of the surface `level` was levelled from by `pace` that `short`, a box of `level` a side is
/// proved over, holds the points of: each end `short` is drawn in at is taken back rounded inward, so
/// the side is proved over all of the box. The strips it leaves out then hold a little more than those
/// `short` does, and their images, read on `level`, are enclosed again: `None` where one is longer
/// across than `acc`, or where nothing is left of the box (row `PF6664`).
fn own_box(level: &Surface, pace: Balance, short: &Extent2d, acc: f64) -> Option<Extent2d> {
    let Surface::Nurbs(n) = level else {
        return None;
    };
    let d = n.domain();
    let (lo, hi, a, b) = (d.min(), d.max(), short.min(), short.max());
    let back = |axis, t: f64, lo: f64, hi: f64| pace.back(axis, t, [lo, hi]);
    let x0 = if a.x > lo.x {
        back(ParamAxis::U, a.x, lo.x, hi.x)?.hi
    } else {
        a.x
    };
    let y0 = if a.y > lo.y {
        back(ParamAxis::V, a.y, lo.y, hi.y)?.hi
    } else {
        a.y
    };
    let x1 = if b.x < hi.x {
        back(ParamAxis::U, b.x, lo.x, hi.x)?.lo
    } else {
        b.x
    };
    let y1 = if b.y < hi.y {
        back(ParamAxis::V, b.y, lo.y, hi.y)?.lo
    } else {
        b.y
    };
    if !(lo.x <= x0 && x0 < x1 && x1 <= hi.x && lo.y <= y0 && y0 < y1 && y1 <= hi.y) {
        return None;
    }
    let to = |axis, s: f64, lo: f64, hi: f64| pace.level(axis, s, [lo, hi]);
    let small = |x0: f64, y0: f64, x1: f64, y1: f64| {
        Extent2d::from_bounds(x0, y0, x1, y1)
            .and_then(|e| agree::image_across(level, e))
            .is_some_and(|w| w <= acc)
    };
    let held = (x0 <= lo.x
        || small(
            lo.x,
            lo.y,
            to(ParamAxis::U, x0, lo.x, hi.x)?.hi.min(hi.x),
            hi.y,
        ))
        && (x1 >= hi.x
            || small(
                to(ParamAxis::U, x1, lo.x, hi.x)?.lo.max(lo.x),
                lo.y,
                hi.x,
                hi.y,
            ))
        && (y0 <= lo.y
            || small(
                lo.x,
                lo.y,
                hi.x,
                to(ParamAxis::V, y0, lo.y, hi.y)?.hi.min(hi.y),
            ))
        && (y1 >= hi.y
            || small(
                lo.x,
                to(ParamAxis::V, y1, lo.y, hi.y)?.lo.max(lo.y),
                hi.x,
                hi.y,
            ));
    held.then(|| Extent2d::from_bounds(x0, y0, x1, y1))?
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
                short: None,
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
            short: None,
        };
    }
    Recognized {
        surface: Surface::Cone(*c),
        deviation: Length::ZERO,
        owed: Vec::new(),
        short: None,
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
    let (surface, side) = oriented(
        built,
        &local,
        surface,
        over,
        acc,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .ok()??;
    Some(Recognized {
        surface,
        deviation: Length::from_mm(deviation),
        owed: side.owed,
        short: side.short,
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

/// The simplest kind the net `n` is proved to be over `over`: `whole` is `n` as a surface,
/// `given` the surface `n` was cut from (`n` itself where its weights were levelled, which moves
/// its points along their lines of parameters). The normals' side is read on `given`: where `over` ends
/// a few roundings past one of its knots, the cut leaves a sliver span whose own tangents are
/// rounding over rounding, and on `given` that sliver is a corner of a whole span (row
/// `PF6007`).
fn nurbs(
    [whole, given]: [&Surface; 2],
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
    // the axis of an exact surface of revolution, closed form (row `PF1738`); a sphere takes
    // its seat (`PF3709`)
    let axis = revolution_axis(n, norm, acc_n);
    let mut straight: Option<f64> = None;
    for kind in KINDS.into_iter().filter(|&k| kinds.holds(k)) {
        let Some(mut theta) = first_candidate(kind, axis, &samples) else {
            continue;
        };
        if max_residual(kind, &theta, samples.iter().map(|s| s.q)) > loose {
            continue;
        }
        // a spindle torus further from its horn torus than the refinement mends is no surface
        if kind == Kind::Torus && s1(&theta, 7) - s1(&theta, 6) > loose {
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
            // a wall straight one way is no ball, however little of it the accuracy tells apart
            if kind == Kind::Sphere {
                let below = if let Some(r) = straight {
                    r
                } else {
                    *straight.insert(straight_below(n, norm, |k| tick(budget, k))?)
                };
                if s1(&theta, 3) < below {
                    break;
                }
            }
            let fit = max_residual(kind, &theta, pts.iter().copied());
            let horn = (kind == Kind::Torus)
                .then(|| horn_of(&theta, fit, acc_n))
                .flatten();
            // the horn torus is another surface than the fit, so its own points are read
            let (t, fit) = match &horn {
                Some(h) => (h, max_residual(kind, h, pts.iter().copied())),
                None => (&theta, fit),
            };
            if fit <= acc_n
                && let Some(built) = build(kind, t, norm, axis.map(|a| a.seat))
                && let Some(deviation) = certify(n, &built, acc, budget, stop)?
            {
                // a candidate whose normals are not proved to take one side is refused
                // (row `PF2065`), as one the certificate does not prove
                let Some((surface, side)) = oriented(
                    built.surface,
                    &built.placed.local,
                    given,
                    over,
                    acc,
                    budget,
                    stop,
                )?
                else {
                    break;
                };
                return Ok(Some(Recognized {
                    surface,
                    deviation: Length::from_mm(deviation),
                    owed: side.owed,
                    short: side.short,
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

/// The control points [`straight_below`] pays for and reads at once.
const NET_BLOCK: usize = 64;

/// The radius, a length in `norm`, below which a ball bends more than the net `n` does along one
/// of its parameters: a candidate ball of a smaller radius is not asked further (row `PF11638`).
/// Zero where the net is straight along neither, infinite where its lines are straight.
///
/// A curve on a ball of radius `r` between two points `c` apart leaves their chord by at least
/// `c^2 / 8r`: it crosses the plane midway between them, and no point of the ball there is nearer
/// the chord. A line of control points that leaves its chord by less than half of that is taken
/// for straighter than the ball, and a net is where every such line along one parameter is: a low
/// wall swept along a line, say, which lies within a file's stated accuracy of a ball only for
/// being low. Read as one it would have poles, which the wall has not, and its edges could end
/// beside them.
///
/// It is a screen on the control polygon, whose inner lines need not be curves of the surface, and
/// the half is a choice: it proves nothing of the surface. A net it keeps from the ball goes on to
/// the kinds after it, and whatever replaces it is certified as ever. A line that is one point (a
/// pole's) has no chord and tells nothing. A torus is not asked: the curves on its inner half that
/// bend neither way leave their chords by less than any circle of it.
///
/// `pay` is asked for each block of at most [`NET_BLOCK`] control points before it is read.
///
/// # Errors
///
/// What `pay` refuses with.
// perf: at most two passes over the net, once for a surface, where a ball passes the samples
fn straight_below(
    n: &NurbsSurface<3>,
    norm: Norm,
    mut pay: impl FnMut(u64) -> Result<(), SurfaceError>,
) -> Result<f64, SurfaceError> {
    let net = n.points();
    let (rows, cols) = (net.nrows(), net.ncols());
    let mut most = 0.0_f64;
    for axis in [ParamAxis::U, ParamAxis::V] {
        let (lines, len) = match axis {
            ParamAxis::U => (cols, rows),
            ParamAxis::V => (rows, cols),
        };
        let point = |line: usize, k: usize| {
            let p = match axis {
                ParamAxis::U => net.get(k, line),
                ParamAxis::V => net.get(line, k),
            }?;
            Some(norm.to(Point3::new(p[0], p[1], p[2])))
        };
        // the least radius a line of this axis is straight below; none has said yet
        let mut least: Option<f64> = None;
        for line in 0..lines {
            let (mut chord, mut sag) = (None, 0.0_f64);
            for from in (0..len).step_by(NET_BLOCK) {
                let to = len.min(from + NET_BLOCK);
                pay((to - from) as u64)?;
                let (a, along) = if let Some(c) = chord {
                    c
                } else {
                    let (Some(a), Some(b)) = (point(line, 0), point(line, len - 1)) else {
                        return Ok(0.0);
                    };
                    *chord.insert((a, b - a))
                };
                let c = along.length();
                for q in (from..to).filter_map(|k| point(line, k)) {
                    let off = if c > 0.0 {
                        (q - a).cross(along).length() / c
                    } else {
                        (q - a).length()
                    };
                    sag = sag.max(off);
                }
            }
            let c = chord.map_or(0.0, |(_, along)| along.length());
            if c == 0.0 && sag == 0.0 {
                continue;
            }
            let below = c * c / (16.0 * sag);
            least = Some(least.map_or(below, |l| l.min(below)));
            if below == 0.0 {
                break;
            }
        }
        most = most.max(least.unwrap_or(0.0));
        if most == f64::INFINITY {
            break;
        }
    }
    Ok(most)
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

/// An axis read in closed form: a point on it and its unit direction, normalised, and where
/// the net's own seam lies about it ([`Seat`]).
#[derive(Debug, Clone, Copy)]
struct RevolutionAxis {
    point: Vec3,
    along: Vec3,
    seat: Seat,
}

/// The net's turn about its axis (row `PF3709`): the first arc's first control point (on the
/// meridian the arcs start from, the net's own seam where it is closed) and the unit normal
/// its arcs run counter-clockwise about, normalised. A sphere's frame is any frame about its
/// centre; the one read from these (z the turn, x toward the start) puts its seam on the
/// net's, as the pin's `IsNurbSurfaceSphere` frames its sphere on the net's circles, so an
/// edge the file gives the face twice as its seam stays a seam.
#[derive(Debug, Clone, Copy)]
struct Seat {
    start: Vec3,
    turn: Vec3,
}

/// The axis `n` turns about where it is an exact surface of revolution (row `PF1738`, the
/// pin's arc reading in `recognise_analytic`, `SmCircle::IsArc` on the rows): one direction
/// rational of degree 2 in Bezier form (every inner knot doubled), each of its control
/// triples a circular arc, whose centre and plane are closed forms of the triple: the centre
/// `C = P1 + (M - P1) / (1 - w^2)` with `M` the chord's middle and `w = w1 / sqrt(w0 w2)`
/// the arc's half-angle cosine, the plane's normal `(P0 - P1) x (P2 - P1)`. The arcs' normals
/// agree within `acc` (normalised; the recognition's accuracy, as an angle at the net's size)
/// and their centres lie within `acc` of the line through their mean along it; a line of
/// the net collapsed to one point (a pole or an apex row) has no arc and is skipped (row
/// `PF3728`). `None` otherwise: the fit's candidate stands. Read in the normalised
/// coordinates of `norm`.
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
    let mut poles: Vec<Vec3> = Vec::new();
    for line in 0..lines {
        // a line collapsed to one point within `acc` (a sphere's pole row, a cone's apex row)
        // has no arc and no turn: skipped, as the pin's `sm_TestForIsoCircles` skips its
        // degenerate iso curves (row `PF3728`); the other lines still give the axis
        let (first, _) = at(line, 0)?;
        if (1..len).all(|k| at(line, k).is_some_and(|(p, _)| (p - first).length() <= acc)) {
            poles.push(first);
            continue;
        }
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
    }) && poles.iter().all(|&p| off(p) <= acc);
    // the first arc runs from its first control point toward its second: counter-clockwise
    // about the opposite of its plane's normal as read above; it starts its line, on the net's
    // first meridian (a skipped pole line before it has no seat)
    let &(_, d0, _, l0) = arcs.first()?;
    let (start, _) = at(l0, 0)?;
    let seat = Seat { start, turn: -d0 };
    (agree && along.length().is_finite()).then_some(RevolutionAxis { point, along, seat })
}

/// The cylinder's or the cone's candidate about the closed-form `axis` (row `PF1738`): the
/// cylinder's radius the samples' mean distance from it; the cone's radius and slope the
/// least-squares line of the samples' distance from the axis against their height along it,
/// placed at their mean height.
fn about_axis(kind: Kind, axis: RevolutionAxis, samples: &[Sample]) -> Option<Theta> {
    let RevolutionAxis {
        point, along: a, ..
    } = axis;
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

/// The normal of the plane through their mean that lies nearest the points `rows`, given from that mean.
///
/// It is the direction the points spread least in, but read as that eigenvector it is lost on a long narrow
/// face: beside the square of the length the square of the width is a few roundings, so the plane turned
/// about the length by the rounding times the square of their ratio (5e-8 on a face 3 by 100000). The way
/// they spread most in is good to the rounding; the way across it is read from what is left of the points
/// off it, made as large as the rest was ([`eigen`] turns nothing under a fixed size), and the normal is
/// square to both.
fn plane_normal(rows: impl Iterator<Item = Vec3> + Clone) -> Option<Vec3> {
    let (_, [least, _, along]) = eigen(rows.clone())?;
    let along: Vec3 = along.normalized()?.into();
    let off = rows.map(|q| q - along * q.dot(along));
    let wide = off.clone().fold(0.0, |m: f64, q| m.max(q.length()));
    // points along one line have no way across it
    if wide == 0.0 {
        return Some(least);
    }
    let across = eigen(off.map(|q| q / wide)).map(|(_, [_, _, most])| most);
    let n = across.and_then(|w| along.cross(w).normalized());
    Some(n.map_or(least, Vec3::from))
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
            let n = plane_normal(qs().map(|q| q - c))?;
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
    Some(vec![o.x, o.y, o.z, ax.x, ax.y, ax.z, big, small])
}

/// The horn torus the fitted torus `t` is read as, `fit` the farthest sample from `t`, or
/// `None` where `t` is a ring torus. The radii decide it, before anything is proved:
///
/// - a minor radius at or past the major makes no ring torus, so the horn torus is the only
///   torus left to prove;
/// - a ring torus lies within `major - minor` of the horn torus of the mean radius (each radius
///   moves by half of that), so where that and the fit are within half the accuracy, the hole
///   is one the accuracy does not tell from a point. The other half is the certificate's.
fn horn_of(t: &[f64], fit: f64, acc: f64) -> Option<Theta> {
    let (big, small) = (s1(t, 6), s1(t, 7));
    if big > small && !(big - small + fit <= 0.5 * acc) {
        return None;
    }
    let mean = 0.5 * (big + small);
    let mut horn = t.to_vec();
    for slot in horn.iter_mut().skip(6) {
        *slot = mean;
    }
    Some(horn)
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

/// Kind `kind`'s surface for the fitted `t`. A sphere is framed on `seat` where the net turns
/// about an axis ([`Seat`]), else about the world's z.
fn build(kind: Kind, t: &[f64], norm: Norm, seat: Option<Seat>) -> Option<Built> {
    let len = |x: f64| Length::from_mm(x * norm.size);
    let frame = |o: Vec3, z: Vec3| Frame::new(norm.from(o), z, hint(z));
    let (surface, local, frame) = match kind {
        Kind::Plane => {
            let f = frame(v3(t, 0), v3(t, 3))?;
            (Surface::Plane(Plane::new(f)), Local::Plane, f)
        }
        Kind::Sphere => {
            let o = v3(t, 0);
            let f = match seat {
                Some(s) => Frame::toward_first(norm.from(o), s.turn, &[s.start - o, hint(s.turn)])?,
                None => frame(o, Vec3::new(0.0, 0.0, 1.0))?,
            };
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
            let (big, small) = (len(s1(t, 6)), len(s1(t, 7)));
            // equal radii are a horn torus ([`horn_of`]), which has its own constructor
            let s = if big == small {
                Torus::horn(f, big, Sense::Forward)
            } else {
                Torus::new(f, big, small, Sense::Forward)
            }
            .ok()?;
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
/// `None` too for an `exact` that is not a plane, sphere, cylinder, cone or torus. Beside an end
/// that is one point by rounding alone the side is proved short of it, off a strip whose image is no
/// longer across than `within` ([`NormalSide::short`]); at a `within` of zero it is `None`
/// there. Leaf query: one unit of `budget` per piece, `stop` polled.
///
/// # Errors
///
/// [`SurfaceError::Exhausted`] when `budget` runs out, [`SurfaceError::Stopped`] when `stop`
/// is set.
pub fn normals_oppose(
    exact: &Surface,
    given: &Surface,
    over: &Extent2d,
    within: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<NormalSide>, SurfaceError> {
    let Some((forward, turned)) = agree::Forward::natural(exact) else {
        return Ok(None);
    };
    Ok(
        agree::opposed(given, over, forward, within.mm(), budget, stop)?.map(|side| NormalSide {
            opposed: side.opposed != turned,
            owed: side.owed,
            short: side.short,
        }),
    )
}

/// The side `net` takes against the sphere `exact` once its ends over `over` that are points by rounding
/// alone are made points ([`RepairedSide`], row `PF7505`): for a caller that replaces the net by the sphere and
/// says it repaired it. It is no claim of `net` itself, whose [`Owed::RoundedPole`] stands. `None` where `exact`
/// is no sphere, `net` no NURBS surface or has no such end, the stored numbers of one are not one
/// point's products rounded, or the repaired surface is not proved to take one side over the whole of
/// `over`. Along a periodic direction `over` is read on the net's own copy, in two boxes where it runs
/// across the cut; past the end of a bounded one there is no repair. Leaf query: one unit of `budget` per
/// piece, `stop` polled.
///
/// # Errors
///
/// [`SurfaceError::Exhausted`] when `budget` runs out, [`SurfaceError::Stopped`] when `stop`
/// is set.
pub fn repaired_side(
    exact: &Surface,
    net: &Surface,
    over: &Extent2d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<RepairedSide>, SurfaceError> {
    let (Surface::Sphere(_), Surface::Nurbs(n), Some(f)) =
        (exact, net, agree::Forward::natural(exact))
    else {
        return Ok(None);
    };
    let mut all: Option<RepairedSide> = None;
    for w in on_own_copy(n, over) {
        let Some(part) = agree::repaired::side(net, &w, f, budget, stop)? else {
            return Ok(None);
        };
        all = match all {
            None => Some(part),
            // one side, and the same ends, on both sides of the cut
            Some(a) if a.opposed == part.opposed && a.poles == part.poles => Some(RepairedSide {
                by: Length::from_mm(a.by.mm().max(part.by.mm())),
                ..a
            }),
            Some(_) => return Ok(None),
        };
    }
    Ok(all)
}

/// The boxes of `n`'s own copy that hold its points over `over`: along a periodic direction a box
/// past the domain is taken back by whole periods, each end rounded outward, and is two where it
/// runs across the cut or the whole copy where it is a period long; along a bounded one it is as
/// given, past the domain or not.
///
/// The copy it starts on is the first it may be: the quotient is enclosed and its low end taken, so
/// where rounding cannot tell a start at the cut from one just before it, the box starts before it
/// and holds both sides. A part of a box thinner than its parameters are read to is widened
/// into the copy ([`THIN`] of a period): more is proved, not less.
#[must_use]
pub fn on_own_copy(n: &NurbsSurface<3>, over: &Extent2d) -> Vec<Extent2d> {
    let d = n.domain();
    let windows = |axis, want: Extent1d, have: Extent1d| -> Vec<Extent1d> {
        let (lo, hi, a, b) = (want.min(), want.max(), have.min(), have.max());
        let period = match n.period(axis) {
            Some(p) if p > 0.0 && !(a <= lo && hi <= b) => p,
            _ => return vec![want],
        };
        let turns = ((Ivl::from(lo) - Ivl::from(a)) / Ivl::from(period))
            .lo
            .floor();
        let m = Ivl::from(turns) * Ivl::from(period);
        let (lo, hi) = ((Ivl::from(lo) - m).lo.max(a), (Ivl::from(hi) - m).hi);
        let next = (Ivl::from(hi) - Ivl::from(period)).hi;
        let thin = THIN * period;
        if !(hi - lo < period - 2.0 * thin) {
            return vec![have];
        }
        let mut out = Vec::with_capacity(2);
        if lo < b {
            out.extend(Extent1d::new(lo.min(b - thin), hi.max(lo + thin).min(b)));
        }
        if next >= a {
            out.extend(Extent1d::new(a, next.max(a + thin)));
        }
        if out.is_empty() { vec![have] } else { out }
    };
    let us = windows(ParamAxis::U, over.x_interval(), d.x_interval());
    let vs = windows(ParamAxis::V, over.y_interval(), d.y_interval());
    us.iter()
        .flat_map(|&u| vs.iter().map(move |&v| Extent2d::from_intervals(u, v)))
        .collect()
}

/// The least part of a period a box is read over ([`on_own_copy`]).
const THIN: f64 = 1.0 / (1_u64 << 26) as f64;

/// `over` drawn in from the ends where no side of `surface`'s normals can be claimed
/// ([`agree::clear_of_poles`]): the points it is drawn to by rounding alone, and with `apex` every point
/// it is drawn to.
pub(crate) fn clear_of_poles(surface: &Surface, over: &Extent2d, apex: bool) -> Extent2d {
    agree::clear_of_poles(surface, over, apex)
}

/// A net cut from a surface's ([`cut_to`]).
struct Cut {
    net: Arc<NurbsSurface<3>>,
    /// A bound of how far each homogeneous coordinate of the net is from the exact cut's.
    error: f64,
    /// A bound of how far each point of the net is from the surface's own.
    moved: f64,
}

/// `n` cut to `over`, its end pieces continued past the bounded ends `over` passes, with a bound
/// of how far a point of the net built lies from the same point of the exact surface.
///
/// The bound `e` is carried on the homogeneous coordinates: the continuation's
/// ([`NurbsSurface::extended_bounded`]), then through each cut, a knot inserted at most `degree`
/// times by means `a x + (1 - a) y`, `0 <= a <= 1` (a de Boor level's rounding,
/// `scx_nurbs::extend`'s), then the quotient and the product by a weight a rational net is written
/// again with ([`level`], whose weights are exact scalings). A coordinate of a point is a mean of the
/// net's, so within `e` too, and for `p = X / w` the point built and `p0 = X0 / w0` the exact one
/// `p0 - p = ((X0 - X) - p (w0 - w)) / w0`, no longer than `e sqrt 3 (1 + c) / (w - e)` for `c` the
/// largest coordinate of `p`. Rounded outward.
fn cut_to(n: &Arc<NurbsSurface<3>>, over: &Extent2d) -> Result<Cut, StandInError> {
    let d = n.domain();
    let to = d.union(*over);
    let (whole, mut e) = if to == d {
        (Arc::clone(n), 0.0)
    } else {
        let (whole, e) = n.extended_bounded(to).map_err(SurfaceError::Nurbs)?;
        (Arc::new(whole), e)
    };
    let largest = |net: &Net<[f64; 3]>| {
        net.points()
            .iter()
            .flatten()
            .fold(0.0_f64, |m, x| m.max(x.abs()))
    };
    let mut size = whole.weights().map_or(1.0, |w| {
        w.points().iter().fold(0.0_f64, |m, x| m.max(x.abs()))
    });
    size = size.max(largest(
        whole.weighted_points().unwrap_or_else(|| whole.points()),
    ));
    let ends = [
        (ParamAxis::U, to.min().x < over.min().x),
        (ParamAxis::U, over.max().x < to.max().x),
        (ParamAxis::V, to.min().y < over.min().y),
        (ParamAxis::V, over.max().y < to.max().y),
    ];
    let levels = ends
        .iter()
        .filter(|(_, cut)| *cut)
        .map(|&(axis, _)| whole.degree(axis))
        .sum();
    for _ in 0..levels {
        size = up(size + e);
        let grown = 1.0 + gamma(4);
        e = up((grown * e + gamma(12) * (grown + 1.0) * size) * grown);
    }
    if whole.weights().is_some() {
        e = up(e + gamma(4) * up(size + e));
    }
    let Surface::Nurbs(cut) = Surface::Nurbs(whole).restrict(*over)? else {
        return Err(StandInError::NoStandIn);
    };
    let least = cut.weights().map_or(1.0, |w| {
        w.points().iter().copied().fold(f64::INFINITY, f64::min)
    });
    if !(least > e) {
        return Err(StandInError::OutsideDomain);
    }
    let one = Ivl::from(1.0);
    let moved = (Ivl::from(e) * Ivl::from(3.0).sqrt() * (one + Ivl::from(largest(cut.points())))
        / (Ivl::from(least) - Ivl::from(e)))
    .hi;
    if moved.is_finite() {
        Ok(Cut {
            net: cut,
            error: e,
            moved,
        })
    } else {
        Err(StandInError::OutsideDomain)
    }
}

/// What is left of `accuracy` for a proof on a net within `moved` of its surface: rounded down,
/// `None` where nothing is.
fn less(accuracy: Accuracy, moved: f64) -> Option<Accuracy> {
    let left = (Ivl::from(accuracy.length().mm()) - Ivl::from(moved)).lo;
    Accuracy::new(Length::from_mm(if moved > 0.0 {
        left
    } else {
        accuracy.length().mm()
    }))
}

/// `accuracy` less the rounding of the nets a claim of `surface` over `over` is proved on
/// ([`on_quadric`]): what a surface found for such a claim is to be found within. `None` where
/// nothing is left or a net does not build.
pub(crate) fn left_over(
    surface: &Surface,
    over: &Extent2d,
    accuracy: Accuracy,
) -> Option<Accuracy> {
    let Surface::Nurbs(own) = surface else {
        return Some(accuracy);
    };
    let mut most = 0.0_f64;
    for w in on_own_copy(own, over) {
        most = most.max(cut_to(own, &w).ok()?.moved);
    }
    less(accuracy, most)
}

/// Whether the normals of the NURBS `surface` are proved to take `exact`'s own side over the
/// whole of `over` ([`normals_oppose`]). Read off `surface` itself, not a net cut or continued from
/// it: the enclosures of its two partials and of its points ([`Surface::normal_over`],
/// [`Surface::box_over`]) are outward interval forms of its own pieces' polynomials, past the domain
/// its end pieces' (the polynomials [`Surface::point`] reads there), so the signed product clears
/// zero for the surface a claim is of. A distance alone does not carry the side over: a net a
/// rounding away may turn where the surface's tangent is nearly nothing (row `PF6347`). Every piece
/// is proved: a box that reaches a point where the kind has no normal ([`Owed::SingularPiece`], a
/// cone's apex), a span too thin to read ([`Owed::UnreadSpan`]) or a point the surface is drawn to by
/// rounding alone ([`NormalSide::short`]) is refused; a plan claims a box clear of them
/// ([`clear_of_poles`]).
///
/// # Errors
///
/// [`StandInError::Side`] where it is not proved, and [`normals_oppose`]'s.
pub(crate) fn on_side(
    surface: &Surface,
    exact: &Surface,
    over: &Extent2d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), StandInError> {
    let Surface::Nurbs(own) = surface else {
        return Err(StandInError::NoStandIn);
    };
    for w in on_own_copy(own, over) {
        match normals_oppose(exact, surface, &w, Length::ZERO, budget, stop)? {
            Some(side) if !side.opposed && side.owed.is_empty() && side.short.is_none() => {}
            _ => return Err(StandInError::Side),
        }
    }
    Ok(())
}

/// Whether the NURBS `surface` over `over` is proved to be the analytic `exact` within
/// `accuracy`: every point within it ([`crate::certificate::on_analytic`], on the net [`recognize`]
/// reads, its weights levelled, whose rounding is taken off the accuracy: [`cut_to`]) and the normals
/// on `exact`'s own side over the whole box ([`on_side`]). Past its domain the surface is its
/// end pieces continued. What [`recognize`] proves of a candidate it found, of one it is given
/// ([`crate::StandIn::proved`]). The bound proved of the surface, the net's rounding counted.
///
/// # Errors
///
/// [`StandInError::NotWithin`] or [`StandInError::Side`] where one is not proved, and
/// [`recognize`]'s refusals ([`StandInError::Surface`]).
pub(crate) fn on_quadric(
    surface: &Surface,
    exact: &Surface,
    over: &Extent2d,
    accuracy: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Length, StandInError> {
    let kind = Analytic::of(exact).ok_or(StandInError::NotAnalytic)?;
    let Surface::Nurbs(own) = surface else {
        return Err(StandInError::NoStandIn);
    };
    let off = StandInError::NotWithin {
        accuracy: accuracy.length(),
    };
    let mut most = Length::ZERO;
    for w in on_own_copy(own, over) {
        let cut = cut_to(own, &w)?;
        let left = less(accuracy, cut.moved).ok_or_else(|| off.clone())?;
        let n = level(&cut.net).map_or(cut.net, |(l, _)| l);
        let Proof::Proved { bound } = on_analytic(&n, &kind, left, budget, stop)? else {
            return Err(off);
        };
        most = most.max(Length::from_mm(up(bound.mm() + cut.moved)));
    }
    on_side(surface, exact, over, budget, stop)?;
    Ok(most)
}

/// Whether the offset by `d` of the NURBS `base` over `over` is proved within `accuracy` of the
/// offset by `d` of the analytic `exact`, `base` being proved within `deviation` of it with its
/// normals on its side: the deviation and what the angle between the two normals adds
/// ([`offset_excess`], row `PF6442`). The angle is the base's own: it is read off a net cut to the
/// box, each of whose coordinates carries its bound from the exact cut's ([`cut_to`]) through the
/// tangents and their product. A box that reaches a side drawn to a point by rounding alone is not
/// proved: the base may lean there by any angle.
///
/// # Errors
///
/// [`recognize`]'s.
#[allow(clippy::too_many_arguments)] // the claim's two surfaces, its scope and its two bounds
pub(crate) fn offset_on_quadric(
    base: &Surface,
    exact: &Surface,
    over: &Extent2d,
    d: Length,
    deviation: Length,
    accuracy: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SurfaceError> {
    let forward = match exact {
        Surface::Plane(_) => true,
        Surface::Cylinder(k) => k.sense() == Sense::Forward,
        Surface::Cone(k) => k.sense() == Sense::Forward,
        Surface::Sphere(k) => k.sense() == Sense::Forward,
        Surface::Torus(k) => k.sense() == Sense::Forward,
        _ => return Ok(false),
    };
    let Some(kind) = Analytic::of(exact) else {
        return Ok(false);
    };
    let (d, deviation) = (d.mm(), deviation.mm());
    let room = (Ivl::from(accuracy.length().mm()) - Ivl::from(deviation)).lo;
    let outward = (d > 0.0) == forward;
    let placed = kind.placed();
    each_cut(base, over, |net| {
        let excess = offset_excess(net, &placed, deviation, (d, outward), room, budget, stop)?;
        Ok(excess.is_some())
    })
}

/// Whether the normals of the NURBS `base` over `over`, proved within `deviation` of the analytic
/// `exact` with its normals on its side, are proved to stand nowhere at more than `lean` radians
/// from `exact`'s ([`most_tilt`]).
///
/// # Errors
///
/// [`recognize`]'s.
pub fn leans_from_quadric(
    base: &Surface,
    exact: &Surface,
    over: &Extent2d,
    deviation: Length,
    lean: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SurfaceError> {
    let Some(kind) = Analytic::of(exact) else {
        return Ok(false);
    };
    let placed = kind.placed();
    each_cut(base, over, |net| {
        Ok(most_tilt(net, &placed, deviation.mm(), lean, budget, stop)?.is_some())
    })
}

/// Whether `holds` of each net the NURBS `base` over `over` is read on ([`cut_to`]), given with
/// the error of its homogeneous coordinates and which of its sides are drawn to a point exactly
/// (`u`'s first and last, then `v`'s). Not where it reaches a side drawn to a point by rounding
/// alone: the base may lean there by any angle.
///
/// # Errors
///
/// [`recognize`]'s, and `holds`'s.
fn each_cut(
    base: &Surface,
    over: &Extent2d,
    mut holds: impl FnMut((&NurbsSurface<3>, f64, [bool; 4])) -> Result<bool, SurfaceError>,
) -> Result<bool, SurfaceError> {
    let Surface::Nurbs(own) = base else {
        return Ok(false);
    };
    let ends = own.domain();
    // the sides of the base drawn to a point, read off its own rows
    let sides = [
        (Boundary::UMin, ends.min().x),
        (Boundary::UMax, ends.max().x),
        (Boundary::VMin, ends.min().y),
        (Boundary::VMax, ends.max().y),
    ];
    let point = sides.map(|(side, _)| own.boundary_collapsed(side, 0.0).unwrap_or(false));
    let exact = sides.map(|(side, at)| own.one_point_exactly(side.along(), at));
    for w in on_own_copy(own, over) {
        let cut = match cut_to(own, &w) {
            Ok(cut) => cut,
            Err(StandInError::Surface(e)) => return Err(*e),
            Err(_) => return Ok(false),
        };
        // a levelled weight is its own times a power of two, and its row's error with it
        let (n, error) = match level(&cut.net) {
            Some((l, _)) => {
                let most = l.weights().zip(cut.net.weights()).map_or(1.0, |(l, w)| {
                    l.points()
                        .iter()
                        .zip(w.points())
                        .fold(1.0_f64, |m, (l, w)| m.max(l / w))
                });
                (l, up(cut.error * most))
            }
            None => (cut.net, cut.error),
        };
        #[allow(clippy::float_cmp)] // a box that reaches the side ends at the knot itself
        let reached = [
            w.min().x == ends.min().x,
            w.max().x == ends.max().x,
            w.min().y == ends.min().y,
            w.max().y == ends.max().y,
        ];
        let mut poles = [false; 4];
        for (((pole, reached), point), exact) in poles.iter_mut().zip(reached).zip(point).zip(exact)
        {
            if reached && point && !exact {
                return Ok(false);
            }
            *pole = reached && exact;
        }
        if !holds((&n, error, poles))? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// `built`'s surface (with what the proof left unread), reversed where the given surface's
/// normals oppose its own over the whole of `over`, short of an end that is a point by rounding alone by a
/// strip no longer across than `within`, mm; `None` where they are not proved to take one side ([`agree`]).
fn oriented(
    built: Surface,
    local: &Local,
    given: &Surface,
    over: &Extent2d,
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Surface, NormalSide)>, SurfaceError> {
    let Some(forward) = agree::Forward::of(&built, local) else {
        return Ok(None);
    };
    let Some(side) = agree::opposed(given, over, forward, within, budget, stop)? else {
        return Ok(None);
    };
    if !side.opposed {
        return Ok(Some((built, side)));
    }
    Ok(match built {
        // The plane's normal is its frame's z: the frame turned over, x kept.
        Surface::Plane(k) => {
            let f = k.frame();
            Frame::new(f.origin(), f.z().as_vec() * -1.0, f.x().as_vec())
                .map(|f| (Surface::Plane(Plane::new(f)), side))
        }
        other => Some((other.reversed(ParamAxis::U).0, side)),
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

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::float_cmp)]
mod straight_tests {
    use super::*;
    use scx_nurbs::KnotVector;

    /// The nearest plane of a long narrow face's points is good to the rounding over its width, whichever way
    /// it stands, not to that times its length over its width once more.
    #[test]
    fn a_long_narrow_face_keeps_its_plane() {
        for lean in [0.0_f64, 0.372, 0.6131, 1.226] {
            for turn in [0.0_f64, 0.3, 0.927] {
                let (s, c) = (fmath::sin(lean), fmath::cos(lean));
                let (st, ct) = (fmath::sin(turn), fmath::cos(turn));
                let along = Vec3::new(s, 0.0, c);
                let across = Vec3::new(c * ct, st, -s * ct);
                let n = along.cross(across);
                for ratio in [1.0, 0.1, 3e-5, 3e-6, 3e-7, 3e-9] {
                    let row = |i: i32| f64::from(i) / 8.0;
                    let points = (-4..=4).flat_map(|i| {
                        (-4..=4).map(move |j| along * row(i) + across * (ratio * row(j)))
                    });
                    let got = Vec3::from(plane_normal(points).unwrap().normalized().unwrap());
                    let off = got.cross(n).length();
                    assert!(
                        off <= 4.0 * f64::EPSILON / ratio,
                        "{lean} {turn} {ratio}: {off:e}"
                    );
                }
            }
        }
        // points along one line still give a direction square to it: along an axis nothing at all is left
        // off it, and the direction of least spread is the answer as it is
        for way in [Vec3::new(0.6, 0.0, 0.8), Vec3::X, Vec3::Y, Vec3::Z] {
            let line = (-4..=4).map(|i| way * f64::from(i));
            let n = plane_normal(line.clone()).unwrap();
            assert!(n.length() > 0.5 && n.dot(way).abs() <= 1e-12 * n.length());
            if way.x * way.z == 0.0 {
                let (_, [least, ..]) = eigen(line).unwrap();
                assert_eq!(n.to_array(), least.to_array());
            }
        }
    }

    /// A cubic arc of 0.3 rad and radius 2 swept 0.2 along `z`, each upright line of its net cut
    /// into `spans` straight pieces; its last line bulges by `bulge` in the middle.
    fn wall(spans: u32, bulge: f64) -> NurbsSurface<3> {
        let k = 4.0 / 3.0 * fmath::tan(0.3 / 4.0);
        let (c, s) = (fmath::cos(0.3), fmath::sin(0.3));
        let foot = [(1.0, 0.0), (1.0, k), (c + k * s, s - k * c), (c, s)];
        let mut net = Vec::new();
        for (i, (x, y)) in foot.into_iter().enumerate() {
            for j in 0..=spans {
                let t = f64::from(j) / f64::from(spans);
                let out = if i == 3 {
                    bulge * 4.0 * t * (1.0 - t)
                } else {
                    0.0
                };
                net.push([(2.0 + out) * x, (2.0 + out) * y, 0.2 * t]);
            }
        }
        let mut v = vec![0.0; 2];
        v.extend((1..spans).map(|j| f64::from(j) / f64::from(spans)));
        v.extend([1.0; 2]);
        let u = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(1, v).unwrap();
        let net = Net::new(4, spans as usize + 1, net).unwrap();
        NurbsSurface::new(u, v, net, None).unwrap()
    }

    /// Every block is paid for before it is read, along both parameters; the wall is straight
    /// below every radius, and below none where its last line alone bulges.
    #[test]
    fn a_net_is_paid_for_by_the_block_before_it_is_read() {
        for (spans, bulge) in [(1, 0.0), (700, 0.0), (700, 0.05)] {
            let n = &wall(spans, bulge);
            let norm = normalised(n).unwrap();
            let mut paid = Vec::new();
            let r = straight_below(n, norm, |k| {
                paid.push(k);
                Ok(())
            })
            .unwrap();
            let row = u64::from(spans) + 1;
            assert_eq!(paid.iter().sum::<u64>(), 2 * 4 * row);
            assert!(paid.iter().all(|&k| k <= NET_BLOCK as u64));
            if bulge == 0.0 {
                assert!(r > 1e6, "{r}");
            } else {
                assert!(r < 2.0 / norm.size, "{r}");
            }
            // refused at any payment, it asks for no other
            for at in [0, paid.len() / 2, paid.len() - 1] {
                let mut asked = 0;
                let got = straight_below(n, norm, |_| {
                    asked += 1;
                    if asked > at {
                        Err(SurfaceError::Stopped)
                    } else {
                        Ok(())
                    }
                });
                assert!(matches!(got, Err(SurfaceError::Stopped)));
                assert_eq!(asked, at + 1);
            }
        }
    }

    /// The caller's own grant and flag: a grant short of the net ends within a block past it, a
    /// stop set while the net is read ends at the next block, and a selection without the ball
    /// pays nothing for the net.
    #[test]
    fn a_short_grant_and_a_stop_end_the_read_of_a_net() {
        let n = &wall(700, 0.0);
        let norm = normalised(n).unwrap();
        for grant in [0, 63, 64, 2000, 5607] {
            let mut b = Budget::new(grant);
            let got = straight_below(n, norm, |k| b.charge(k).map_err(SurfaceError::Exhausted));
            assert!(matches!(got, Err(SurfaceError::Exhausted(_))), "{grant}");
            assert!(b.used() <= grant + NET_BLOCK as u64);
        }
        let (stop, mut blocks) = (Stop::new(), 0);
        let got = straight_below(n, norm, |_| {
            stop.check().map_err(|_| SurfaceError::Stopped)?;
            blocks += 1;
            if blocks == 20 {
                stop.set();
            }
            Ok(())
        });
        assert!(matches!(got, Err(SurfaceError::Stopped)));
        assert_eq!(blocks, 20);

        let s = Surface::Nurbs(Arc::new(n.clone()));
        let acc = Accuracy::new(Length::from_mm(0.01)).unwrap();
        let over = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let kinds = |kinds, grant| {
            let mut b = Budget::new(grant);
            let got = recognize_kinds(&s, &over, acc, kinds, &mut b, &Stop::new());
            (got, b.used())
        };
        // the grids and a refinement are under 200 units: past them, it is in the net's read
        let (got, used) = kinds(RecognizeKinds::All, 1000);
        assert!(matches!(got, Err(SurfaceError::Exhausted(_))), "{got:?}");
        assert!(used <= 1000 + NET_BLOCK as u64, "{used}");
        let (got, _) = kinds(RecognizeKinds::All, u64::MAX);
        assert!(matches!(
            got.unwrap().unwrap().surface,
            Surface::Cylinder(_)
        ));
        // without the ball the net is not read
        let (got, used) = kinds(RecognizeKinds::Plane, 1000);
        assert!(got.unwrap().is_none());
        assert!(used < 200, "{used}");
    }
}
