// Written for solidcorex (docs/research/74-step6-idiom-prep.md §6.3, §29).
//! Part 42 geometry, as `scx-p21` reads it, into the kernel's analytic kinds: planes,
//! cylinders, cones, spheres and tori; lines, circles, ellipses, parabolas and hyperbolas.
//!
//! A B-spline surface goes through `scx_surface::recognize` over its whole domain and is a
//! quadric only where that proves it within the resolution, however coarse the accuracy the file
//! states ([`Recognize::as_kind`]; `SP2b`, 74 §38, #4145); otherwise
//! it is the `Surface::Nurbs` the file writes, its net unchanged (`SP5`, 74 §67). A
//! `B_SPLINE_CURVE_WITH_KNOTS` is the `Curve::Nurbs` of its net and a `POLYLINE` the degree-1
//! spline through its points. A cone or torus whose written sizes the kinds refuse goes
//! through `recognize_written`. Every other kind is a typed [`Waits`](crate::Waits). A
//! swept surface is the quadric its generator sweeps where it is one (`SP6`, 74 §63, the
//! `swept` module), and an offset of an exact analytic basis its closed form; a procedural
//! one waits as the file's kind. Nothing is approximated without a record. A `SURFACE_CURVE` or `SEAM_CURVE` is its 3-D
//! curve, and a `TRIMMED_CURVE` its basis: an edge is bounded by its vertices, never by the
//! file's trims, and which way it runs along the basis the `trims` module says; the file's `PCURVE`s are not read (the writer gives each use its
//! exact pcurve).
//!
//! Frames follow ISO 10303-42: Z is the axis (+Z when absent), X the reference direction
//! made square to Z, and where the reference direction is absent `first_proj_axis`'s
//! default, +X, or +Y when Z lies along X.

use scx_curve::{Circle, CurveError};
use scx_curve::{Curve, Ellipse, Hyperbola, Line, Parabola};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::Clamp;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::{Ivl, cmax, norm3_upper};
use scx_num::units::Accuracy;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve, NurbsError};
use scx_nurbs_surface::{Boundary, Net, NurbsSurface, NurbsSurfaceError, ParamAxis};
use scx_p21::part42::geom::{self, Placement};
use scx_surface::{
    Cylinder, Definition, Plane, Recognized, Sphere, SpindlePart, Surface, SurfaceError, Torus,
    TorusPart, Written, recognize, recognize_written,
};

pub(crate) use crate::assemble::seam::apple::Spindle;
use crate::import::{GeomCause, Waits};

pub(crate) mod bounded;
mod breaks;
pub(crate) mod circle;
mod hull;
pub(crate) mod refined;
pub(crate) mod round_cone;
mod swept;
pub(crate) mod trims;
pub use hull::Hull;
pub(crate) use hull::poll;
pub(crate) use swept::Halves;
#[cfg(test)]
mod swept_truth;
pub(crate) mod unfold;

/// Why a curve or surface entity is not built: a kind a later task reads, or one whose
/// numbers do not make the kind.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum NotMade {
    /// A later task's kind.
    Waits(Waits),
    /// The numbers do not make the kind.
    Bad(GeomCause),
}

impl NotMade {
    /// The build error naming `entity`, the curve or surface not made.
    pub(crate) fn at(self, entity: u64) -> crate::BuildError {
        match self {
            Self::Waits(waits) => crate::BuildError::Pending { entity, waits },
            Self::Bad(cause) => crate::BuildError::Geometry { entity, cause },
        }
    }
}

pub(crate) fn vec(v: [f64; 3]) -> Vec3 {
    Vec3::new(v[0], v[1], v[2])
}

pub(crate) fn point(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

/// ISO 10303-42's `first_proj_axis` default for an absent reference direction: +X, or +Y
/// when `z` lies along X (its `dummy_gri || direction([1.0, 0.0, 0.0])`, `[0.0, 1.0, 0.0]`
/// for an axis of ratios `[1, 0, 0]` or `[-1, 0, 0]`). The placements of parts and the axes of
/// transformation operators take the same default.
pub(crate) fn default_ref(z: Vec3) -> Vec3 {
    if z.cross(Vec3::X).normalized().is_some() {
        Vec3::X
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    }
}

/// An `AXIS2_PLACEMENT_3D` as a frame; `None` for a direction of no length or a reference
/// direction along the axis.
pub(crate) fn frame(p: &Placement) -> Option<Frame> {
    let z = p
        .axis
        .map_or(Some(Vec3::Z), |a| Some(vec(a).normalized()?.as_vec()))?;
    let hint = p.ref_direction.map_or_else(|| default_ref(z), vec);
    Frame::new(point(p.origin), z, hint)
}

/// `frame` turned half a turn about its z axis: x and y negated.
fn half_turn(p: &Placement) -> Option<Frame> {
    let f = frame(p)?;
    Frame::new(f.origin(), f.z().as_vec(), -f.x().as_vec())
}

fn placed(p: &Placement) -> Result<Frame, NotMade> {
    frame(p).ok_or(NotMade::Bad(GeomCause::Placement))
}

fn curve_err(e: CurveError) -> NotMade {
    NotMade::Bad(GeomCause::Curve(e))
}

fn surface_err(e: SurfaceError) -> NotMade {
    NotMade::Bad(GeomCause::Surface(e))
}

/// The analytic curve an edge's geometry names: a `TRIMMED_CURVE`'s whole basis, run the
/// basis's way ([`trims::runs_as_made`] says whether the file's curve runs so too).
pub(crate) fn curve(c: &geom::Curve) -> Result<Curve, NotMade> {
    Ok(match c {
        geom::Curve::Line { origin, vector } => {
            Curve::Line(Line::new(point(*origin), vec(vector.orientation)).map_err(curve_err)?)
        }
        geom::Curve::Circle { position, radius } => Curve::Circle(
            Circle::new(placed(position)?, Length::from_mm(*radius), Sense::Forward)
                .map_err(curve_err)?,
        ),
        geom::Curve::Ellipse {
            position,
            semi_axis_1,
            semi_axis_2,
        } => Curve::Ellipse(
            Ellipse::new(
                placed(position)?,
                Length::from_mm(*semi_axis_1),
                Length::from_mm(*semi_axis_2),
                Sense::Forward,
            )
            .map_err(curve_err)?,
        ),
        geom::Curve::Hyperbola {
            position,
            semi_axis,
            semi_imag_axis,
        } => Curve::Hyperbola(
            Hyperbola::new(
                placed(position)?,
                Length::from_mm(*semi_axis),
                Length::from_mm(*semi_imag_axis),
                Sense::Forward,
            )
            .map_err(curve_err)?,
        ),
        // `origin + f t^2 X + 2 f t Y`: a negative `f` is the parabola of `|f|` opening
        // along -X, its y term along -Y, so the same points at the same `t`.
        geom::Curve::Parabola {
            position,
            focal_dist,
        } => {
            let f = if *focal_dist < 0.0 {
                half_turn(position).ok_or(NotMade::Bad(GeomCause::Placement))?
            } else {
                placed(position)?
            };
            Curve::Parabola(
                Parabola::new(f, Length::from_mm(focal_dist.abs()), Sense::Forward)
                    .map_err(curve_err)?,
            )
        }
        geom::Curve::SurfaceCurve { curve_3d, .. } => curve(curve_3d)?,
        geom::Curve::Trimmed { basis, .. } => curve(basis)?,
        geom::Curve::BSpline(b) => Curve::Nurbs(std::sync::Arc::new(nurbs_curve(b)?)),
        geom::Curve::Polyline(p) => Curve::Nurbs(std::sync::Arc::new(polyline(p)?)),
        geom::Curve::OffsetCurve3d { .. } => return Err(NotMade::Waits(Waits::OffsetCurve)),
        geom::Curve::Replica {
            parent,
            transformation,
        } => replica_curve(&curve(parent)?, transformation)?,
        _ => return Err(NotMade::Waits(Waits::OtherCurve)),
    })
}

/// An edge's curve: [`curve`], with a two-point degree-1 B-spline read as its line
/// ([`segment`]), and whether the result runs at the written curve's own parameter (a pcurve
/// a source gives over the written curve is one over the result only then).
///
/// A rational curve left whose weight function has a zero within a double's step of its
/// domain is refused here (PF1803, [`NurbsCurve::check_weight_zeros`]): no certified
/// enclosure of it can settle, so every one would split to the arithmetic's floor and refuse
/// late. The check runs after the line read, which takes the two-point segments of any
/// weights.
pub(crate) fn edge_curve(c: &geom::Curve) -> Result<(Curve, bool), NotMade> {
    let (made, same) = curve(c).map(segment)?;
    if let Curve::Nurbs(n) = &made {
        n.check_weight_zeros()
            .map_err(|e| curve_err(CurveError::Nurbs(e)))?;
    }
    Ok((made, same))
}

/// A curve as an edge reads it, and whether it runs at the curve's own parameter.
///
/// A degree-1 NURBS curve of two control points with positive weights (PF1781, PF1802) is the
/// straight segment between them whatever the weights: it is
/// `(w0 (1-u) P0 + w1 u P1) / (w0 (1-u) + w1 u)` at `u` across its domain, a convex
/// combination of the two points that runs from one to the other once. It is read as its
/// line, which holds the same points exactly. With one weight (or two equal ones) the line
/// runs at the curve's own parameter ([`Curve::as_line`]); with two, the line meets the
/// curve's ends at the curve's end parameters and runs evenly between them, while the curve
/// runs through `u` at `w1 u / (w0 (1-u) + w1 u)` of the way (not its parameter, so `false`).
/// A near-singular parametrisation (weights 1e20 and 1) otherwise sends every enclosure of
/// the curve through ever finer subdivision.
pub(crate) fn segment(made: Curve) -> (Curve, bool) {
    if let Some(line) = made.as_line() {
        let moved = !matches!(made, Curve::Line(_));
        return (if moved { Curve::Line(line) } else { made }, true);
    }
    let Curve::Nurbs(n) = &made else {
        return (made, true);
    };
    let ([p, q], Some(&[w0, w1])) = (n.points(), n.weights()) else {
        return (made, true);
    };
    let positive = |w: f64| w > 0.0 && w.is_finite();
    if n.degree() != 1 || !positive(w0) || !positive(w1) {
        return (made, true);
    }
    let over = n.domain();
    let (p, q) = (point(*p), point(*q));
    let velocity = (q - p) / over.length();
    match Line::new(p - velocity * over.min(), velocity) {
        Ok(line) => (Curve::Line(line), false),
        Err(_) => (made, true),
    }
}

/// A B-spline curve as a file writes it (distinct knots and multiplicities; weights where
/// rational), as the kernel's NURBS curve on the same parameter: ISO 10303-42's
/// `B_SPLINE_CURVE_WITH_KNOTS` is the curve over `[U[p], U[m-p]]` of its full knot vector,
/// which is [`NurbsCurve`]'s own domain. The form, closure, self-intersection and knot-type
/// flags are the writer's notes and change nothing: the points and knots are the curve.
///
/// Unclamped knots (a periodic curve written with uniform knots, its first points repeated at
/// its end) are clamped on the same domain, as the pin reads them (`assembly::spline_curve`),
/// so the curve starts and ends at its end control points and its polygon's ends are its own
/// ([`unfold`] keeps them still). [`NurbsCurve::clamped`] continues an unclamped end
/// piece one span past the domain and cuts it there: the same curve on the domain, up to the
/// rounding of its new points. Where a rational end piece's weight is not positive one span
/// past the domain (the continuation cannot be cut back), the curve keeps its written knots:
/// the same curve, only not clamped at that end.
fn nurbs_curve(b: &geom::BSplineCurve) -> Result<NurbsCurve<3>, NotMade> {
    let all = b
        .knots
        .iter()
        .zip(&b.multiplicities)
        .flat_map(|(&k, &m)| core::iter::repeat_n(k, m))
        .collect::<Vec<f64>>();
    let bad = |e| curve_err(CurveError::Nurbs(e));
    // A break whose two points are one (a Bézier chain written with full multiplicity) is
    // that chain, C0 there, exactly; any other break is left to the kernel's refusal (an edge
    // curve has no deviation to carry a move).
    let joined = breaks::any(&all, b.degree).then(|| {
        let line = breaks::homogeneous(&b.points, b.weights.as_deref());
        let lines: Vec<breaks::Line> = line.into_iter().map(|h| vec![h]).collect();
        breaks::join(&all, b.degree, &lines)
    });
    let (all, points, weights) = match joined.flatten() {
        Some(j) if j.is_exact() => {
            let h: Vec<[f64; 4]> = j.lines.iter().filter_map(|l| l.first().copied()).collect();
            let points = h
                .iter()
                .map(|h| [h[0] / h[3], h[1] / h[3], h[2] / h[3]])
                .collect();
            let weights = b.weights.as_ref().map(|_| h.iter().map(|h| h[3]).collect());
            (j.knots, points, weights)
        }
        _ => (all, b.points.clone(), b.weights.clone()),
    };
    let kv = KnotVector::new(b.degree, all).map_err(bad)?;
    let written = NurbsCurve::new(kv, points, weights).map_err(bad)?;
    if written.knot_vector().is_clamped() {
        return Ok(written);
    }
    match written.clamped() {
        Ok(clamped) => Ok(clamped),
        Err(NurbsError::Weight { .. }) => Ok(written),
        Err(e) => Err(bad(e)),
    }
}

/// A `POLYLINE` as the degree-1 spline through its points, segment `i` over `[i, i + 1]`
/// (ISO 10303-42's parametrisation of a polyline).
fn polyline(p: &[[f64; 3]]) -> Result<NurbsCurve<3>, NotMade> {
    let n = p.len();
    let mut all = Vec::with_capacity(n + 2);
    all.push(0.0);
    all.extend((0..n).map(|i| i as f64));
    all.push(n.saturating_sub(1) as f64);
    let bad = |e| curve_err(CurveError::Nurbs(e));
    let kv = KnotVector::new(1, all).map_err(bad)?;
    NurbsCurve::new(kv, p.to_vec(), None).map_err(bad)
}

/// A B-spline surface's distinct knots and multiplicities as one knot vector.
fn knots(
    axis: ParamAxis,
    degree: usize,
    distinct: &[f64],
    mult: &[usize],
) -> Result<KnotVector, NotMade> {
    let all = distinct
        .iter()
        .zip(mult)
        .flat_map(|(&k, &m)| core::iter::repeat_n(k, m))
        .collect();
    KnotVector::new(degree, all).map_err(|cause| {
        surface_err(SurfaceError::Nurbs(NurbsSurfaceError::BadKnots {
            axis,
            cause,
        }))
    })
}

/// The breaks a file's B-spline surface had joined ([`breaks`]): how many, and the bound on
/// how far the surface moved (zero where every pair of lines was one).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct KnotsJoined {
    /// The breaks joined, both directions.
    pub count: usize,
    /// The bound on the move.
    pub moved: Length,
}

/// The surface's full knots in u and v and its homogeneous rows (one per u index), each
/// break joined, where it has breaks and they join exactly or, given an `accuracy`, move the
/// surface by no more than it ([`breaks::Joined::moved`], summed over the breaks of both
/// directions). `None` where there is no break, a break would move it further (a real jump,
/// which the kernel refuses typed, `NurbsError::Multiplicity`), or the net's shape does not
/// fit (the constructor refuses that).
fn joined_net(b: &geom::BSplineSurface, accuracy: Option<Accuracy>) -> Option<JoinedNet> {
    let full = |d: &[f64], m: &[usize]| -> Vec<f64> {
        d.iter()
            .zip(m)
            .flat_map(|(&k, &m)| core::iter::repeat_n(k, m))
            .collect()
    };
    let (u, v) = (
        full(&b.u_knots, &b.u_multiplicities),
        full(&b.v_knots, &b.v_multiplicities),
    );
    if !breaks::any(&u, b.u_degree) && !breaks::any(&v, b.v_degree) {
        return None;
    }
    let cols = b.points.first()?.len();
    if b.points.iter().any(|r| r.len() != cols)
        || b.weights
            .as_ref()
            .is_some_and(|w| w.len() != b.points.len() || w.iter().any(|r| r.len() != cols))
    {
        return None;
    }
    let rows: Vec<breaks::Line> = b
        .points
        .iter()
        .enumerate()
        .map(|(i, r)| {
            let w = b.weights.as_ref().and_then(|w| w.get(i)).map(Vec::as_slice);
            breaks::homogeneous(r, w)
        })
        .collect();
    let ju = breaks::join(&u, b.u_degree, &rows);
    let rows = ju.as_ref().map_or(rows, |j| j.lines.clone());
    let jv = breaks::join(&v, b.v_degree, &transpose(&rows));
    if ju.is_none() && jv.is_none() {
        return None;
    }
    // The control net's size and least weight, as written: the bound's terms.
    let size = Extent3d::hull(b.points.iter().flatten().map(|&p| Point3::from(p)))
        .map_or(f64::INFINITY, |b| b.size().length());
    let least_weight = b.weights.as_ref().map_or(1.0, |w| {
        w.iter().flatten().copied().fold(f64::INFINITY, f64::min)
    });
    let exact = [&ju, &jv]
        .into_iter()
        .flatten()
        .all(breaks::Joined::is_exact);
    let moved: f64 = [&ju, &jv]
        .into_iter()
        .flatten()
        .map(|j| j.moved(size, least_weight))
        .sum();
    let count = [&ju, &jv].into_iter().flatten().map(|j| j.count).sum();
    let within = accuracy.is_some_and(|a| moved <= a.length().mm());
    if !(exact || within) {
        return None;
    }
    let (u, v) = (
        ju.map_or(u, |j| j.knots),
        jv.as_ref().map_or(v, |j| j.knots.clone()),
    );
    let rows = jv.map_or(rows, |j| transpose(&j.lines));
    let moved = Length::from_mm(if exact { 0.0 } else { moved });
    Some(JoinedNet {
        u,
        v,
        rows,
        joined: KnotsJoined { count, moved },
    })
}

/// A surface's full knots and homogeneous rows with its breaks joined ([`joined_net`]).
struct JoinedNet {
    u: Vec<f64>,
    v: Vec<f64>,
    rows: Vec<breaks::Line>,
    joined: KnotsJoined,
}

/// The columns of `rows`.
fn transpose(rows: &[breaks::Line]) -> Vec<breaks::Line> {
    let cols = rows.first().map_or(0, Vec::len);
    (0..cols)
        .map(|j| rows.iter().filter_map(|r| r.get(j).copied()).collect())
        .collect()
}

/// The breaks [`nurbs_joined`] joins in a face's B-spline surface within `accuracy`, for the
/// face's note.
pub(crate) fn knots_joined(s: &geom::Surface, accuracy: Accuracy) -> Option<KnotsJoined> {
    match s {
        // perf: the join is computed a second time for the note, only on surfaces with
        // breaks (PF1637).
        geom::Surface::BSpline(b) => joined_net(b, Some(accuracy)).map(|n| n.joined),
        _ => None,
    }
}

/// The B-spline surface a file writes, as a kernel NURBS surface: unclamped knots (a periodic
/// surface written with uniform knots, its first lines repeated at its end) clamped on the same
/// domain, as the pin reads them (`assembly::spline_surface`), so its boundary is its end lines
/// and a closed one's are one. Breaks join exactly only ([`nurbs_joined`]).
/// A side that is one point to rounding is marked so ([`marked`]).
pub(crate) fn nurbs(b: &geom::BSplineSurface) -> Result<NurbsSurface<3>, NotMade> {
    Ok(marked(nurbs_joined(b, None)?.0))
}

/// `n`, each side whose points are one only to rounding marked as such
/// ([`NurbsSurface::with_older_sides`], row `PF8525`), every number as read. A file writes a rational
/// net's quotients, rounded, so a pole its writer held comes back a rounding apart, and the file does
/// not say whether it is a pole or a very short edge: an offset reads it as a pole by estimate, and
/// owes `Owed::LegacyPole` for it. [`poles_within`] makes the sides that lie farther apart poles, and
/// states how far they moved.
fn marked(n: NurbsSurface<3>) -> NurbsSurface<3> {
    n.with_older_sides()
}

/// [`nurbs`], its breaks joined ([`joined_net`]) exactly or, given an `accuracy`, within it,
/// with what was joined.
fn nurbs_joined(
    b: &geom::BSplineSurface,
    accuracy: Option<Accuracy>,
) -> Result<(NurbsSurface<3>, Option<KnotsJoined>), NotMade> {
    let bad = |e| surface_err(SurfaceError::Nurbs(e));
    if let Some(JoinedNet { u, v, rows, joined }) = joined_net(b, accuracy) {
        let (nr, nc) = (rows.len(), rows.first().map_or(0, Vec::len));
        let h: Vec<[f64; 4]> = rows.into_iter().flatten().collect();
        let points = h
            .iter()
            .map(|h| [h[0] / h[3], h[1] / h[3], h[2] / h[3]])
            .collect();
        let net = Net::new(nr, nc, points).map_err(bad)?;
        let weights = match &b.weights {
            None => None,
            Some(_) => Some(Net::new(nr, nc, h.iter().map(|h| h[3]).collect()).map_err(bad)?),
        };
        let kv = |axis, degree, all| {
            KnotVector::new(degree, all).map_err(|cause| {
                surface_err(SurfaceError::Nurbs(NurbsSurfaceError::BadKnots {
                    axis,
                    cause,
                }))
            })
        };
        let n = NurbsSurface::new(
            kv(ParamAxis::U, b.u_degree, u)?,
            kv(ParamAxis::V, b.v_degree, v)?,
            net,
            weights,
        )
        .map_err(bad)?
        .clamped()
        .map_err(bad)?;
        return Ok((n, Some(joined)));
    }
    let (rows, cols) = (b.points.len(), b.points.first().map_or(0, Vec::len));
    let net = Net::new(rows, cols, b.points.iter().flatten().copied().collect()).map_err(bad)?;
    let weights = match &b.weights {
        None => None,
        Some(w) => Some(Net::new(rows, cols, w.iter().flatten().copied().collect()).map_err(bad)?),
    };
    let n = NurbsSurface::new(
        knots(ParamAxis::U, b.u_degree, &b.u_knots, &b.u_multiplicities)?,
        knots(ParamAxis::V, b.v_degree, &b.v_knots, &b.v_multiplicities)?,
        net,
        weights,
    )
    .map_err(bad)?
    .clamped()
    .map_err(bad)?;
    Ok((n, None))
}

/// Which of a spline surface's two ways [`closed_within`] may close.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Ends {
    /// One, where the surface doesn't meet itself the other way too: the rule of 0.8.0.
    OneWay,
    /// Each that meets itself.
    Each {
        /// Whether a surface was read otherwise than 0.8.0 did: one that meets itself both ways was
        /// closed, or one left open whose move is over the accuracy by no more than its rounding.
        since_0_8: bool,
    },
}

impl Ends {
    /// Each way, and nothing read otherwise yet.
    pub const EACH: Self = Self::Each { since_0_8: false };
}

/// A clamped spline surface whose first and last control lines along a parameter are the
/// same to within `accuracy` but not exactly (a file closing a surface on itself to its own
/// uncertainty, not to the last digit), with those two lines made one, their mean in
/// homogeneous form: it closes on itself, so a face on it reads as on any closed surface. Returned
/// with a bound on how far the surface as it is stored lies from the one given ([`moved`]), where
/// that is within `accuracy` and the surface is wider than ten times it across that parameter (the
/// pin's `topology::closed_within`).
///
/// A ring meets itself both ways. Where it isn't closed to rounding both ways already, each is
/// closed so, as `ends` allows (#4953), and the bound is that of the two together. A surface already
/// closed, one that doesn't meet, or one that would move farther than `accuracy` is returned as it
/// was, with its periods, and no bound.
fn closed_within(
    n: NurbsSurface<3>,
    accuracy: Accuracy,
    ends: &mut Ends,
) -> Result<(NurbsSurface<3>, Option<Length>), NotMade> {
    let tol = accuracy.length().mm();
    let [u, v] = [ParamAxis::U, ParamAxis::V].map(|axis| meets(&n, axis, tol));
    let n = n.with_periods();
    let open = |axis: ParamAxis| n.period(axis).is_none();
    let closed = match (u, v, *ends) {
        (true, false, _) if open(ParamAxis::U) => closed_along(&n, ParamAxis::U)?,
        (false, true, _) if open(ParamAxis::V) => closed_along(&n, ParamAxis::V)?,
        // The corners are the ends of both: the lines across `v` are still one after the
        // first is closed, and stay so, as two equal rows have equal means.
        (true, true, Ends::Each { .. }) if open(ParamAxis::U) || open(ParamAxis::V) => {
            closed_along(&closed_along(&n, ParamAxis::U)?, ParamAxis::V)?
        }
        _ => return Ok((n, None)),
    }
    .with_periods();
    let by = moved(&n, &closed);
    if let Ends::Each { since_0_8 } = ends {
        let within = by <= tol;
        *since_0_8 |= within == (u && v);
        if !within {
            return Ok((n, None));
        }
    }
    Ok((closed, Some(Length::from_mm(by))))
}

/// A bound on the distance between `was` and `now` at each parameter, two surfaces on the same
/// knots whose nets differ: of the numbers stored, rounded up.
///
/// With homogeneous controls `A`, `w` and `B`, `v` and the basis `N`, and `S` the first surface's
/// point, the second less the first is `sum N (B - A - S (v - w)) / sum N v`. With any point `C`
/// for each control, `B - A - S (v - w) = (B - A - C (v - w)) + (C - S) (v - w)`, so the distance is at
/// most the largest `(|B - A - C (v - w)| + |C - S| |v - w|) / v`. `C` is the second net's own point,
/// and `S` and `C` lie in the box of both nets.
fn moved(was: &NurbsSurface<3>, now: &NurbsSurface<3>) -> f64 {
    /// `f` of each two coordinates.
    fn each<A, B, C>([a, b, c]: [A; 3], [x, y, z]: [B; 3], f: impl Fn(A, B) -> C) -> [C; 3] {
        [f(a, x), f(b, y), f(c, z)]
    }
    // A rational surface stores its points and their products with the weights: each holds both.
    let net = |s: &NurbsSurface<3>| -> Vec<([Ivl; 3], f64)> {
        let plain = s.points().points().iter();
        match (s.weights(), s.weighted_points()) {
            (Some(ws), Some(hs)) => plain
                .zip(ws.points())
                .zip(hs.points())
                .map(|((&p, &w), &h)| {
                    let both = |p, h| Ivl::from(p).mul_ulp(Ivl::from(w)).hull(Ivl::from(h));
                    (each(p, h, both), w)
                })
                .collect(),
            _ => plain.map(|p| (p.map(Ivl::from), 1.0)).collect(),
        }
    };
    let (a, b) = (net(was), net(now));
    let at = now.points().points();
    let first = a.iter().map(|&(x, w)| x.map(|x| x.div_ulp(Ivl::from(w))));
    let held = first
        .chain(at.iter().map(|p| p.map(Ivl::from)))
        .reduce(|h, p| each(h, p, Ivl::hull));
    let size = held.map_or(0.0, |h| {
        norm3_upper(h.map(|x| Ivl::from(x.hi).sub_ulp(Ivl::from(x.lo)).mag()))
    });
    let mut most = 0.0_f64;
    for ((&(x, w), &(y, v)), &c) in a.iter().zip(&b).zip(at) {
        let more = Ivl::difference(v, w);
        let mut off = each(y, x, Ivl::sub_ulp);
        if more.mag() > 0.0 {
            off = each(off, c, |d, c| d.sub_ulp(Ivl::from(c).mul_ulp(more)));
        }
        let far = Ivl::from(norm3_upper(off.map(Ivl::mag)));
        let turned = Ivl::from(more.mag()).mul_ulp(Ivl::from(size));
        most = cmax(most, far.add_ulp(turned).div_ulp(Ivl::from(v)).hi);
    }
    most
}

/// Whether the two end lines of `n` across `axis` are within `tol` of each other and not one
/// already, the surface is wider than ten times `tol` there, and moves no farther than `tol` where the
/// two are made their mean, but for the rounding ([`moved`]).
fn meets(n: &NurbsSurface<3>, axis: ParamAxis, tol: f64) -> bool {
    let (points, given) = (n.points(), n.weights());
    let (rows, cols) = (points.nrows(), points.ncols());
    // The point and weight `k` along line `i` across `axis`.
    let at = |i: usize, k: usize| {
        let (r, c) = match axis {
            ParamAxis::U => (i, k),
            ParamAxis::V => (k, i),
        };
        let w = given.and_then(|w| w.get(r, c)).copied().unwrap_or(1.0);
        points.get(r, c).map(|p| (Point3::from(*p), w))
    };
    let (lines, along) = match axis {
        ParamAxis::U => (rows, cols),
        ParamAxis::V => (cols, rows),
    };
    let Some(last) = lines.checked_sub(1) else {
        return false;
    };
    let (mut gap, mut width, mut weights) = (0.0_f64, 0.0_f64, 0.0_f64);
    for k in 0..along {
        let (Some((p, wp)), Some((q, wq)), Some((m, _))) =
            (at(0, k), at(last, k), at(lines / 2, k))
        else {
            return false;
        };
        gap = gap.max(p.distance(q));
        width = width.max(p.distance(m));
        weights = weights.max((wp - wq).abs());
    }
    if !(gap > 0.0 && gap <= tol && width > 10.0 * tol) {
        return false;
    }
    // The control net's size: no point of the surface lies farther than it from a control point.
    let size = Extent3d::hull(points.points().iter().map(|&p| Point3::from(p)))
        .map_or(f64::INFINITY, |b| b.size().length());
    let least_weight = given.map_or(1.0, |w| {
        w.points().iter().copied().fold(f64::INFINITY, f64::min)
    });
    // The mean moves each control point by half the gap, so the surface by no more (its
    // points are convex combinations of them); halving a weight difference moves it by at
    // most half of it times the net's size over its least weight.
    0.5 * gap + 0.5 * weights * size / least_weight <= tol
}

/// `n` with its two end lines across `axis` set to their mean, in homogeneous form.
fn closed_along(n: &NurbsSurface<3>, axis: ParamAxis) -> Result<NurbsSurface<3>, NotMade> {
    let bad = |e| surface_err(SurfaceError::Nurbs(e));
    let (rows, cols) = (n.points().nrows(), n.points().ncols());
    let h = |r: usize, c: usize| {
        let w = (n.weights().and_then(|w| w.get(r, c)))
            .copied()
            .unwrap_or(1.0);
        match n.weighted_points() {
            Some(h) => h.get(r, c).map(|&p| (p, w)),
            None => n.points().get(r, c).map(|&p| (p, w)),
        }
    };
    let mut weighted: Vec<[f64; 3]> = Vec::with_capacity(rows * cols);
    let mut weights: Vec<f64> = Vec::with_capacity(rows * cols);
    for i in 0..rows {
        for j in 0..cols {
            let other = match axis {
                ParamAxis::U if i == 0 || i + 1 == rows => h(rows - 1 - i, j),
                ParamAxis::V if j == 0 || j + 1 == cols => h(i, cols - 1 - j),
                _ => None,
            };
            let (p, w) = match (h(i, j), other) {
                (Some(([a, b, c], w)), Some(([d, e, f], v))) => {
                    let mean = [0.5 * (a + d), 0.5 * (b + e), 0.5 * (c + f)];
                    (mean, 0.5 * (w + v))
                }
                (Some(own), None) => own,
                (None, _) => return Ok(n.clone()),
            };
            weighted.push(p);
            weights.push(w);
        }
    }
    let knots = |axis| n.knot_vector(axis).clone();
    let (u, v) = (knots(ParamAxis::U), knots(ParamAxis::V));
    let weighted = Net::new(rows, cols, weighted).map_err(bad)?;
    if n.is_rational() {
        NurbsSurface::from_homogeneous(u, v, weighted, Net::new(rows, cols, weights).map_err(bad)?)
    } else {
        NurbsSurface::new(u, v, weighted, None)
    }
    .map_err(bad)
}

/// A clamped spline surface with each side whose control points lie within `accuracy` of
/// one point, but are not one, made that point: the face's vertex the side's points are all
/// within `accuracy` of, so its loop reaches the pole at its vertex exactly, else their
/// centroid. Each point keeps its weight, so (the surface's points being convex combinations
/// of its control points) the surface moves by at most the farthest any moved, the bound
/// returned. A side is made a pole only where the surface narrows to it: some control line
/// parallel to it spreads more than ten times `accuracy` from its centroid; a sliver no wider
/// stays as it is, as does a side already a pole to rounding
/// ([`NurbsSurface::boundary_collapsed`] at reach 0), and one that an edge of the face may
/// run round (`rims`): the file writes a small rim there, a cone's cut tip, and no point (#4145).
/// The pin's `topology::poles_within`, which does not ask that.
fn poles_within(
    n: NurbsSurface<3>,
    accuracy: Accuracy,
    corners: &[Point3],
    rims: &[Rim],
) -> Result<(NurbsSurface<3>, Option<Length>), NotMade> {
    let bad = |e| surface_err(SurfaceError::Nurbs(e));
    let tol = accuracy.length().mm();
    let (rows, cols) = (n.points().nrows(), n.points().ncols());
    if rows < 2 || cols < 2 {
        return Ok((n, None));
    }
    let mut points = n.points().clone();
    // The points of the line `i` across `axis` (a row at u index `i` for U, a column for V).
    let line = |p: &Net<[f64; 3]>, axis: ParamAxis, i: usize| -> Vec<Point3> {
        let along = if axis == ParamAxis::U { cols } else { rows };
        (0..along)
            .filter_map(|k| {
                let (r, c) = if axis == ParamAxis::U { (i, k) } else { (k, i) };
                p.get(r, c).map(|q| Point3::from(*q))
            })
            .collect()
    };
    // The farthest of `l`'s points from `c`.
    let farthest = |l: &[Point3], c: Point3| l.iter().map(|q| q.distance(c)).fold(0.0, f64::max);
    let centroid = |l: &[Point3]| {
        let n = l.len().max(1) as f64;
        let s = l
            .iter()
            .fold([0.0; 3], |a, q| [a[0] + q.x, a[1] + q.y, a[2] + q.z]);
        Point3::new(s[0] / n, s[1] / n, s[2] / n)
    };
    let mut moved = 0.0_f64;
    let mut made = false;
    for (axis, lines) in [(ParamAxis::U, rows), (ParamAxis::V, cols)] {
        let width = (0..lines)
            .map(|i| {
                let l = line(&points, axis, i);
                farthest(&l, centroid(&l))
            })
            .fold(0.0, f64::max);
        if width <= 10.0 * tol {
            continue;
        }
        let sides = match axis {
            ParamAxis::U => [(Boundary::UMin, 0), (Boundary::UMax, lines - 1)],
            ParamAxis::V => [(Boundary::VMin, 0), (Boundary::VMax, lines - 1)],
        };
        for (side, i) in sides {
            if n.boundary_collapsed(side, 0.0).unwrap_or(false) {
                continue;
            }
            let l = line(&points, axis, i);
            let at_corner = corners
                .iter()
                .map(|&v| (v, farthest(&l, v)))
                .min_by(|a, b| a.1.total_cmp(&b.1));
            let (c, far) = match at_corner {
                Some((v, far)) if far <= tol => (v, far),
                _ => {
                    let c = centroid(&l);
                    (c, farthest(&l, c))
                }
            };
            if far > tol || rims.iter().any(|r| r.round(c, tol)) {
                continue;
            }
            for k in 0..l.len() {
                let (r, col) = if axis == ParamAxis::U { (i, k) } else { (k, i) };
                if let Some(q) = points.row_mut(r).and_then(|row| row.get_mut(col)) {
                    *q = [c.x, c.y, c.z];
                }
            }
            moved = moved.max(far);
            made = true;
        }
    }
    if !made {
        return Ok((n, None));
    }
    let poled = n.with_points(points).map_err(bad)?.with_periods();
    Ok((poled, Some(Length::from_mm(moved))))
}

/// What recognition needs: the file's accuracy, how far a surface may be read as another kind,
/// the face's small rims, a budget for the certificate, and the stop. A caller that knows
/// nothing more gives the document's zone as `kind` and no `rims`; a small rim at a spline's
/// nearly closed end is then taken for a point where `accuracy` allows it.
pub struct Recognize<'a> {
    /// How far the file's own edges, corners, seams and poles may miss a surface.
    pub accuracy: Accuracy,
    /// How far (mm, in the units the surface is read in) a surface may lie from the one the file
    /// writes as another kind, however much more `accuracy` allows ([`Recognize::as_kind`]):
    /// the proved bound may equal it. It is asked of a spline once its sides are closed, joined
    /// and made poles, and its folds taken out, which `accuracy` allows and which move it on
    /// their own.
    pub kind: f64,
    /// The face's edges that may run round the end of a spline that nearly closes to a point
    /// ([`Rim`]): the end one may run round is a rim, and is made no pole.
    pub rims: Vec<Rim>,
    /// Which ways a spline whose ends nearly meet may be closed, and whether a ring was.
    pub ends: Ends,
    /// The hull of the solid the surface bounds, where one is known: a spline is then read as a
    /// plane only where that moves it little beside the hull's width across the plane
    /// ([`Hull::dwarfs`]). `None` where none is, and nothing is asked.
    pub hull: Option<&'a mut Hull>,
    /// The budget the recognition's certificate is charged to.
    pub budget: &'a mut Budget,
    /// The stop.
    pub stop: &'a Stop,
}

/// Within which accuracy the parent of a scaled `SURFACE_REPLICA` is read ([`replica_surface`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Replicas {
    /// The one stated for the replica, in the parent's units.
    InTheirUnits,
    /// The one stated for the replica, as the number it is: the rule of 0.8.0.
    AsStated,
}

/// Whether `s` is a `SURFACE_REPLICA`, or lies on one, that is scaled, so that the
/// [`Replicas`] rule has a part in how it is read.
pub(crate) fn on_scaled_replica(mut s: &geom::Surface) -> bool {
    loop {
        s = match s {
            geom::Surface::RectangularTrimmed { basis, .. }
            | geom::Surface::Offset { basis, .. } => basis,
            geom::Surface::Replica {
                parent,
                transformation,
            } => {
                let map = crate::products::operator(transformation);
                if map.is_some_and(|a| stretch(&a).to_bits() != 1.0_f64.to_bits()) {
                    return true;
                }
                parent
            }
            _ => return false,
        };
    }
}

/// The largest stretch of the map `a`.
fn stretch(a: &scx_num::math::Affine) -> f64 {
    a.axis_lengths().into_iter().fold(0.0, f64::max)
}

/// An edge of a face that starts and ends at nearly one place and is not known to leave it, as
/// [`poles_within`] asks about it. Only a point of the edge proved away from its ends shows that
/// it leaves: an enclosure that reaches far shows nothing, a spline's control points standing
/// well off a small circle it runs round. So an edge nothing is known of is here too, and the
/// side it may run round stays as the file writes it.
#[derive(Clone, Copy, Debug)]
pub struct Rim {
    /// Its two ends.
    pub ends: [Point3; 2],
}

impl Rim {
    /// Whether the edge may run round `c` as a side within `tol` of it does: both its ends are
    /// within `tol` of `c`.
    fn round(&self, c: Point3, tol: f64) -> bool {
        self.ends.iter().all(|e| e.distance(c) <= tol)
    }

    /// How far a point of an edge with ends within `tol` of a side's middle has to be from one
    /// of them for the edge to leave the side: then it is more than twice `tol` from the middle,
    /// where no curve round a side within `tol` of it goes.
    pub(crate) fn away(tol: f64) -> f64 {
        3.0 * tol
    }
}

/// The [`Recognize::kind`] of a surface read on its own: the default resolution, below which two
/// points are one. What a file states as its accuracy says how well its edges and corners meet,
/// never what kind of surface a face is on: a pin 18 long that narrows by 0.006 is a cone in a
/// file accurate to 0.01 as well (#4145).
pub(crate) const KIND: f64 = scx_num::consts::ZONE_DEFAULT;

impl Recognize<'_> {
    /// The accuracy a surface may be read as another kind within: the smaller of the two.
    pub(crate) fn as_kind(&self) -> Accuracy {
        let own = Accuracy::new(Length::from_mm(self.kind)).unwrap_or(Accuracy::ZERO);
        if own.length().mm() < self.accuracy.length().mm() {
            own
        } else {
            self.accuracy
        }
    }
}

/// The surface a face names, and where it is not the kind the file wrote, the proved deviation
/// of the surface from the file's.
pub(crate) fn surface(
    s: &geom::Surface,
    rec: &mut Recognize<'_>,
) -> Result<(Surface, Option<Length>), NotMade> {
    cornered(s, rec, &[], None)
}

/// The surface of a face bounded by `bound` ([`cornered`]'s), where it is a cone within
/// [`Recognize::as_kind`] of its cylinder at its datum over the face, that cylinder (the pin's
/// `swept::map_surface` with `round_cone`, #33979): the reading of the face's own surface, once
/// any offset, trim or replica has composed on it, so the composed cone is what must stay
/// within the accuracy, measured from the written cone's datum carried through the
/// composition ([`cone_datum`]). Decided up front from the bound, made for the cone's frame
/// only for a cone written as one. The cylinder's deviation bounds the cone's from the written
/// surface and the cone's from the cylinder over the face together, within the accuracy.
pub(crate) fn face_surface<'b>(
    s: &geom::Surface,
    rec: &mut Recognize<'_>,
    corners: &[Point3],
    reach: Option<&Extent3d>,
    replicas: Replicas,
    bound: impl FnOnce(&Frame) -> round_cone::FaceBound<'b>,
) -> Result<(Surface, Option<Length>), NotMade> {
    let (surf, dev) = cornered_by(s, rec, corners, reach, replicas)?;
    let (Surface::Cone(cone), Some(datum)) = (&surf, cone_datum(s)) else {
        return Ok((surf, dev));
    };
    let before = dev.map_or(0.0, Length::mm);
    let within = rec.as_kind().length().mm();
    Ok(
        match round_cone::cylinder(cone, datum, &bound(cone.frame()), before, within) {
            Some((cyl, deviation)) => (Surface::Cylinder(cyl), Some(Length::from_mm(deviation))),
            None => (surf, dev),
        },
    )
}

/// A point of the reference plane of the cone `s` is written on, its datum (the plane across
/// its axis through its placement's origin, where its radius is the written one), carried
/// through what composes on it as the pin's `map_surface_in` carries the placement: a trim
/// keeps it; an offset keeps it (the pin's offset of a cone keeps the placement and moves the
/// radius there by `d / cos a`, which is scx's offset cone evaluated there, in real
/// arithmetic); a replica moves it by its operator, the plane's image the image's plane under a
/// similarity, the only map a cone takes. `None` for any other surface (a spline or a
/// revolution read as a cone, which the pin never reads as its cylinder) or an operator that
/// is not a placement.
pub(crate) fn cone_datum(s: &geom::Surface) -> Option<Point3> {
    match s {
        geom::Surface::Cone { position, .. } => Some(point(position.origin)),
        geom::Surface::Offset { basis, .. } | geom::Surface::RectangularTrimmed { basis, .. } => {
            cone_datum(basis)
        }
        geom::Surface::Replica {
            parent,
            transformation,
        } => {
            let a = crate::products::operator(transformation)?;
            Some(a.apply(cone_datum(parent)?))
        }
        _ => None,
    }
}

/// The frame of a written cone, turned where its face is on the nappe past its apex. A
/// `CONICAL_SURFACE` is both nappes (ISO 10303-42: `v` is unbounded, and the radius
/// `radius + v tan a` is negative past the apex); [`scx_surface::Cone`] is the one its radius is
/// positive on, so a face on the other one has none of its edges on it (#2692). A cone is its
/// own reflection through its apex, so there the frame is that reflection's: the origin
/// `2 radius / tan a` back along the axis, the axis and the x direction reversed, the radius
/// and the angle as written. The written normal, `(radius + v tan a)(D(u) - tan a Z)`, is the
/// reflection's too, so the face's sense stands.
///
/// The nappe is the one the corner farthest from the axis is on. The frame stays as written
/// where the axis at that corner's height is not `clear` (mm) past the cone, measured square to
/// it (`cos a` times the radius there: at 89 degrees a corner 1 off the cone is 57 off in that
/// radius), and with no corners (the basis of an offset, whose corners are the offset's).
fn on_corners_nappe(
    frame: Frame,
    radius: f64,
    semi_angle: f64,
    corners: &[Point3],
    clear: f64,
) -> Frame {
    let slope = fmath::tan(semi_angle);
    let widest = corners
        .iter()
        .map(|&p| frame.to_local(p))
        .max_by(|p, q| fmath::hypot(p.x, p.y).total_cmp(&fmath::hypot(q.x, q.y)));
    match widest {
        Some(p) if (radius + slope * p.z) * fmath::cos(semi_angle) < -clear => frame
            .offset(-2.0 * radius / slope)
            .map_or(frame, |f| f.half_turn_about_y()),
        _ => frame,
    }
}

/// Whether `s` is a cone, whatever composes on it, that a face with these `corners` has on the
/// nappe past the written one's apex ([`on_corners_nappe`]).
pub(crate) fn on_other_nappe(
    s: &geom::Surface,
    rec: &mut Recognize<'_>,
    corners: &[Point3],
    replicas: Replicas,
) -> bool {
    if cone_datum(s).is_none() {
        return false;
    }
    let mut axis = |corners: &[Point3]| match cornered_by(s, rec, corners, None, replicas) {
        Ok((Surface::Cone(c), _)) => Some(c.frame().z()),
        _ => None,
    };
    (axis(&[]).zip(axis(corners))).is_some_and(|(a, b)| a.as_vec().dot(b.as_vec()) < 0.0)
}

/// [`surface`] for a face whose vertices are `corners`: a spline side within the accuracy of
/// one of them is made a pole there ([`poles_within`]). `reach` is a box certified to hold the
/// face, where the caller has one ([`reaches`]): a swept surface unbounded along a direction
/// is made over the piece of it the box needs ([`swept`]).
pub(crate) fn cornered(
    s: &geom::Surface,
    rec: &mut Recognize<'_>,
    corners: &[Point3],
    reach: Option<&Extent3d>,
) -> Result<(Surface, Option<Length>), NotMade> {
    cornered_by(s, rec, corners, reach, Replicas::InTheirUnits)
}

/// [`cornered`], the parent of a scaled replica read by the rule `replicas`.
pub(crate) fn cornered_by(
    s: &geom::Surface,
    rec: &mut Recognize<'_>,
    corners: &[Point3],
    reach: Option<&Extent3d>,
    replicas: Replicas,
) -> Result<(Surface, Option<Length>), NotMade> {
    let mm = Length::from_mm;
    let exact = |s| Ok((s, None));
    // A kind written with sizes its constructor refuses is the kind it stands for, within
    // the deviation `recognize_written` proves.
    let written = |w: Written, rec: &Recognize<'_>| {
        let r = recognize_written(&w, rec.as_kind()).map_err(surface_err)?;
        let moved = r.deviation.mm() > 0.0;
        Ok((r.surface, moved.then_some(r.deviation)))
    };
    match s {
        geom::Surface::Plane { position } => exact(Surface::Plane(Plane::new(placed(position)?))),
        geom::Surface::Cylinder { position, radius } => exact(Surface::Cylinder(
            Cylinder::new(placed(position)?, mm(*radius), Sense::Forward).map_err(surface_err)?,
        )),
        geom::Surface::Cone {
            position,
            radius,
            semi_angle,
        } => {
            let clear = rec.accuracy.length().mm();
            let w = Written::Cone {
                frame: on_corners_nappe(placed(position)?, *radius, *semi_angle, corners, clear),
                radius: mm(*radius),
                half_angle: *semi_angle,
                sense: Sense::Forward,
            };
            let (surf, dev) = written(w, rec)?;
            // An angle of zero is the cylinder the file means; that is a recognition too.
            Ok((
                surf,
                dev.or_else(|| (*semi_angle == 0.0).then_some(Length::ZERO)),
            ))
        }
        geom::Surface::Sphere { position, radius } => exact(Surface::Sphere(
            Sphere::new(placed(position)?, mm(*radius), Sense::Forward).map_err(surface_err)?,
        )),
        // A torus of equal radii is the horn torus, its tube touching its axis at the centre
        // (the pin's `conic_side_arc`): the touch is the radii being equal, never worked out
        // from the circle's centre, which off the origin misses by a unit in the last place.
        geom::Surface::Torus {
            position,
            major_radius,
            minor_radius,
        } if major_radius == minor_radius => exact(Surface::Torus(
            Torus::horn(placed(position)?, mm(*minor_radius), Sense::Forward)
                .map_err(surface_err)?,
        )),
        geom::Surface::Torus {
            position,
            major_radius,
            minor_radius,
        } => {
            let w = Written::Torus {
                frame: placed(position)?,
                major: mm(*major_radius),
                minor: mm(*minor_radius),
                sense: Sense::Forward,
            };
            let (surf, dev) = written(w, rec)?;
            let sphere = matches!(surf, Surface::Sphere(_));
            Ok((surf, dev.or_else(|| sphere.then_some(Length::ZERO))))
        }
        geom::Surface::BSpline(b) => {
            // Periodic in each direction its ends are proved one curve in, so a seam or
            // rim that runs across the cut fits there (PR #19561); closed where its ends meet
            // within the allowance, moved by the bound `closed` gives.
            let (n, joined) = nurbs_joined(b, Some(rec.accuracy))?;
            // Breaks joined within the allowance move it by their bound (PF1637).
            let joined = joined.map(|j| j.moved).filter(|m| m.mm() > 0.0);
            let (n, closed) = closed_within(n, rec.accuracy, &mut rec.ends)?;
            // A side only close to a point is an exact pole before anything is measured on it.
            let (n, poled) = poles_within(n, rec.accuracy, corners, &rec.rims)?;
            let n = marked(n);
            // A net that turns back on itself within the allowance is unfolded (the pin's
            // `unfolded_surface`), so the check reads no fold the file's wiggle made.
            let (n, unfolded) = match unfold::surface(&n, rec.accuracy.length())? {
                Some((u, by)) => (u, Some(by)),
                None => (n, None),
            };
            let closed = [joined, closed, poled, unfolded]
                .into_iter()
                .flatten()
                .reduce(|a, b| a + b);
            let over = n.domain();
            let n = std::sync::Arc::new(n);
            let given = Surface::Nurbs(n.clone());
            // A quadric where one is proved within the allowance (SP2b); otherwise the
            // surface the file writes, exactly (SP5), or closed within the allowance. The faces take
            // the quadric's side to their poles, so one whose side is missing there is not taken.
            // The move asked about is the recognition's alone, from the net as joined, closed and
            // unfolded above; a plane not taken leaves that net.
            let mut found = recognize(&given, &over, rec.as_kind(), rec.budget, rec.stop)
                .map_err(surface_err)?
                .filter(Recognized::side_reaches_ends);
            if let (Some(r), Some(hull)) = (&found, rec.hull.as_deref_mut())
                && let Surface::Plane(p) = &r.surface
                && !hull
                    .dwarfs(r.deviation.mm(), p, rec.budget, rec.stop)
                    .map_err(|_| surface_err(SurfaceError::Stopped))?
            {
                found = None;
            }
            match found {
                Some(r) => Ok((
                    r.surface,
                    Some(closed.map_or(r.deviation, |c| c + r.deviation)),
                )),
                // Kept as the file's net: refused at once where a zero of its weights lies
                // within a double's step of a patch corner along a side, where no enclosure
                // of it can settle (PF1810, the surface form of `edge_curve`'s check).
                None => n
                    .check_weight_zeros()
                    .map(|()| (given, closed))
                    .map_err(|e| surface_err(SurfaceError::Nurbs(e))),
            }
        }
        geom::Surface::Revolution { profile, axis } => {
            swept::revolution(profile, axis, rec, reach, corners)
        }
        geom::Surface::Extrusion { profile, vector } => {
            swept::extrusion(profile, vector, rec, reach)
        }
        geom::Surface::Offset {
            basis, distance, ..
        } => {
            // Along the basis's normal, which a trim beneath may have turned.
            let (basis, turned) = untrimmed(basis);
            let distance = if turned { -distance } else { *distance };
            offset(basis, distance, rec, reach, replicas)
        }
        // The horn torus: the outer part of a degenerate torus whose radii are equal, the
        // surface the writer gives a horn torus.
        geom::Surface::DegenerateTorus {
            position,
            major_radius,
            minor_radius,
            select_outer: true,
        } if major_radius == minor_radius => exact(Surface::Torus(
            Torus::horn(placed(position)?, mm(*minor_radius), Sense::Forward)
                .map_err(surface_err)?,
        )),
        // A tube that does not reach its axis is the ring torus whichever part is selected.
        geom::Surface::DegenerateTorus {
            position,
            major_radius,
            minor_radius,
            ..
        } if *minor_radius < major_radius.abs() => surface(
            &geom::Surface::Torus {
                position: *position,
                major_radius: *major_radius,
                minor_radius: *minor_radius,
            },
            rec,
        ),
        // A spindle torus's apple (`select_outer`) or lemon, exactly: the revolution of its
        // tube's arc on that side of the axis (PF1067). The lemon of a horn torus is a point,
        // refused.
        geom::Surface::DegenerateTorus { .. } => {
            let at = spindle_named(s).ok_or(NotMade::Bad(GeomCause::Placement))?;
            let made = SpindlePart::new(&at.frame, at.major, at.minor, at.part);
            exact(spindle(&made.map_err(surface_err)?, &at)?)
        }
        // The basis surface (the pin's `map_surface_in`): the trim is the face's loops. A face
        // on it is built through [`untrimmed`], which also turns its normal by the senses.
        geom::Surface::RectangularTrimmed { basis, .. } => {
            cornered_by(basis, rec, corners, reach, replicas)
        }
        geom::Surface::Replica {
            parent,
            transformation,
        } => replica_surface(parent, transformation, rec, corners, reach, replicas),
        _ => Err(NotMade::Waits(Waits::OtherSurface)),
    }
}

/// A `CURVE_REPLICA`'s curve (the pin's `topology::replicate`): `parent` moved by the
/// operator, its exact image ([`Curve::transformed`]: a circle stays a circle under a
/// similarity and is an ellipse otherwise, a NURBS curve has its points moved). An edge is
/// bounded by its vertices, so the image's parameter need not be the parent's; only its
/// direction must be kept, so an image the map runs backwards is reversed. A mirror is exact
/// for a curve, so it is taken (the pin refuses it).
fn replica_curve(parent: &Curve, o: &scx_p21::product::Operator) -> Result<Curve, NotMade> {
    let a = crate::products::operator(o).ok_or(NotMade::Bad(GeomCause::Placement))?;
    let (image, shift) = parent.transformed(&a).map_err(curve_err)?;
    Ok(if shift.stretch() < 0.0 {
        image.reversed()
    } else {
        image
    })
}

/// A `SURFACE_REPLICA`'s surface (the pin's `read::replicate_surface`): `parent` moved by the
/// operator, its exact image ([`Surface::transformed`]). The image's sense is the map's
/// composed with the parent's, decided by the sign of the map's determinant
/// ([`Frame::transformed`]), so a mirror turns the normal with the replica's own `S_u x S_v`.
/// A plane takes any regular map; a cylinder, cone, sphere, torus or revolution a similarity
/// (a scale too, which the pin refuses for a plane, a cylinder or a cone because its pcurves
/// would no longer fit; scx reads no pcurves). Any other map, or a singular one, is refused
/// with the kernel's cause. `corners` are the face's vertices, and `reach` its box, taken back
/// into the parent's space for its own reading (the box as the hull of its corners' images,
/// which holds the image of the box under the affine map); a recognized parent's deviation is
/// scaled by the map's largest stretch. The accuracy goes back the same way, by that stretch
/// (of nested replicas, by each one's in turn): the parent is read in its own units, so a
/// length there is `stretch` times as long in the file, and one 0.00086 long on a replica 4096
/// times as large is 3.5, not nothing (#2692).
fn replica_surface(
    parent: &geom::Surface,
    o: &scx_p21::product::Operator,
    rec: &mut Recognize<'_>,
    corners: &[Point3],
    reach: Option<&Extent3d>,
    replicas: Replicas,
) -> Result<(Surface, Option<Length>), NotMade> {
    let a = crate::products::operator(o).ok_or(NotMade::Bad(GeomCause::Placement))?;
    let back = a.inverse().ok_or(NotMade::Bad(GeomCause::Placement))?;
    let local: Vec<Point3> = corners.iter().map(|&p| back.apply(p)).collect();
    let local_reach = reach.and_then(|bx| {
        let (lo, hi) = (bx.min(), bx.max());
        Extent3d::hull((0..8).map(|k| {
            let pick = |bit: u32, l: f64, h: f64| if k & (1 << bit) == 0 { l } else { h };
            back.apply(Point3::new(
                pick(0, lo.x, hi.x),
                pick(1, lo.y, hi.y),
                pick(2, lo.z, hi.z),
            ))
        }))
    });
    let stretch = stretch(&a);
    let stated = (rec.accuracy, rec.kind);
    let carried = |r: &Rim| Rim {
        ends: r.ends.map(|p| back.apply(p)),
    };
    let near = rec.rims.iter().map(carried).collect();
    let rims = core::mem::replace(&mut rec.rims, near);
    if replicas == Replicas::InTheirUnits {
        rec.accuracy =
            Accuracy::new(Length::from_mm(stated.0.length().mm() / stretch)).unwrap_or(stated.0);
        if stretch > 0.0 {
            rec.kind = stated.1 / stretch;
        }
    }
    let made = cornered_by(parent, rec, &local, local_reach.as_ref(), replicas);
    (rec.accuracy, rec.kind) = stated;
    rec.rims = rims;
    let (s, deviation) = made?;
    let (image, _) = s.transformed(&a).map_err(surface_err)?;
    Ok((image, deviation.map(|d| Length::from_mm(d.mm() * stretch))))
}

/// The surface of a spindle torus's part: its revolution's exact NURBS form over the part
/// (the form the gaps and the pole seams read; a procedural surface waits at the gaps),
/// periodic round the axis. Each end of its arc is its apex, one point: rounded where the torus
/// lies, the row there is a ring as wide as that rounding (1e-11 mm at 100,000 mm), which is
/// neither a pole nor an edge.
fn spindle(part: &SpindlePart, at: &Spindle) -> Result<Surface, NotMade> {
    let n = part.to_nurbs().map_err(surface_err)?;
    let (o, z) = (at.frame.origin(), at.frame.z().as_vec());
    let (major, minor) = (at.major.mm(), at.minor.mm());
    let high = ((minor - major) * (minor + major)).max(0.0).sqrt();
    let last = n.points().ncols().saturating_sub(1);
    let mut points = n.points().clone();
    for i in 0..points.nrows() {
        let Some(row) = points.row_mut(i) else {
            continue;
        };
        for (_, p) in row
            .iter_mut()
            .enumerate()
            .filter(|(j, _)| *j == 0 || *j == last)
        {
            let up = (Point3::from_array(*p) - o).dot(z);
            *p = (o + z * high.copysign(up)).to_array();
        }
    }
    let [u, v] = [ParamAxis::U, ParamAxis::V].map(|a| n.knot_vector(a).clone());
    let n = NurbsSurface::new(u, v, points, n.weights().cloned())
        .map_err(|e| surface_err(SurfaceError::Nurbs(e)))?
        .with_periods();
    Ok(Surface::Nurbs(std::sync::Arc::new(n)))
}

/// Whether making `s` needs a box holding its face ([`cornered`]'s `reach`): a swept surface,
/// or a replica, an offset or a trim of one. Only then does the build enclose the face's edges.
pub(crate) fn reaches(s: &geom::Surface) -> bool {
    match s {
        geom::Surface::Revolution { .. } | geom::Surface::Extrusion { .. } => true,
        geom::Surface::Replica { parent, .. } => reaches(parent),
        geom::Surface::Offset { basis, .. } | geom::Surface::RectangularTrimmed { basis, .. } => {
            reaches(basis)
        }
        _ => false,
    }
}

/// Whether `s` is a B-spline surface, or a trim or a replica of one: the surfaces whose sides
/// may close to a point ([`poles_within`]).
pub(crate) fn nets(s: &geom::Surface) -> bool {
    match s {
        geom::Surface::BSpline(_) => true,
        geom::Surface::Replica { parent, .. } => nets(parent),
        geom::Surface::RectangularTrimmed { basis, .. } => nets(basis),
        _ => false,
    }
}

/// The surface under any `RECTANGULAR_TRIMMED_SURFACE`s around `s` (PF1476; the pin's
/// `map_surface_in` reads the basis: a face's loops are its trim), and whether its normal is
/// the basis's turned: each trim whose `usense` and `vsense` differ runs one parameter against
/// the basis's, so its normal `S_u x S_v` is the basis's reversed (ISO 10303-42 4.4.39). An
/// offset has its basis's normal and a replica its parent's image, so a trim beneath either
/// turns it as well.
pub(crate) fn untrimmed(mut s: &geom::Surface) -> (&geom::Surface, bool) {
    let mut turned = false;
    while let geom::Surface::RectangularTrimmed {
        basis,
        u_sense,
        v_sense,
        ..
    } = s
    {
        turned ^= u_sense != v_sense;
        s = basis;
    }
    let beneath = match s {
        geom::Surface::Offset { basis, .. } => untrimmed(basis).1,
        geom::Surface::Replica { parent, .. } => untrimmed(parent).1,
        _ => false,
    };
    (s, turned ^ beneath)
}

/// Where a face on `s`, its corners `corners`, is on a `SURFACE_OF_REVOLUTION` of a whole
/// circle or ellipse that meets its axis and lies on either half of it: the halves
/// ([`swept::halves`]).
pub(crate) fn halves(s: &geom::Surface, accuracy: Length, corners: &[Point3]) -> Option<Halves> {
    match s {
        geom::Surface::Revolution { profile, axis } => {
            swept::halves(profile, axis, accuracy, corners)
        }
        _ => None,
    }
}

/// [`cornered`] on the half round `mid` of the whole revolved circle or ellipse of a face on
/// either half ([`halves`], [`swept::revolution_on`]); `None` for another surface.
pub(crate) fn cornered_on(
    s: &geom::Surface,
    rec: &mut Recognize<'_>,
    corners: &[Point3],
    reach: Option<&Extent3d>,
    mid: f64,
) -> Option<Result<(Surface, Option<Length>), NotMade>> {
    match s {
        geom::Surface::Revolution { profile, axis } => Some(swept::revolution_on(
            profile, axis, rec, reach, corners, mid,
        )),
        _ => None,
    }
}

/// Whether `s` is a `TOROIDAL_SURFACE` whose tube reaches its axis (`minor >= |major|`): a
/// spindle torus, which is the apple or the lemon by the side of its axis a face on it is on
/// ([`spindle_at`]). A near-sphere and the horn torus are made from the surface alone first.
pub(crate) fn sided(s: &geom::Surface) -> bool {
    matches!(s, geom::Surface::Torus { major_radius, minor_radius, .. }
        if *minor_radius >= major_radius.abs())
}

/// The part of the spindle torus `s` ([`sided`]) that `side`, a point of a face on it, lies
/// on (the pin's `torus_revolved`: the face's boundary says which part it is on, PF1067);
/// `None` for another surface.
///
/// # Errors
///
/// The part's refusal: a ring torus, a side point at an apex or as near one part as the
/// other.
pub(crate) fn spindle_at(
    s: &geom::Surface,
    side: Point3,
) -> Option<Result<(Surface, Spindle), NotMade>> {
    let geom::Surface::Torus {
        position,
        major_radius,
        minor_radius,
    } = s
    else {
        return None;
    };
    let [major, minor] = [*major_radius, *minor_radius].map(Length::from_mm);
    Some(placed(position).and_then(|frame| {
        let made = SpindlePart::at(&frame, major, minor, side).map_err(surface_err)?;
        let part = made.part();
        let numbers = Spindle {
            frame,
            major,
            minor,
            part,
        };
        Ok((spindle(&made, &numbers)?, numbers))
    }))
}

/// The part of a spindle torus that `s`, a `DEGENERATE_TOROIDAL_SURFACE`, names.
pub(crate) fn spindle_named(s: &geom::Surface) -> Option<Spindle> {
    let geom::Surface::DegenerateTorus {
        position,
        major_radius,
        minor_radius,
        select_outer,
    } = s
    else {
        return None;
    };
    Some(Spindle {
        frame: placed(position).ok()?,
        major: Length::from_mm(*major_radius),
        minor: Length::from_mm(*minor_radius),
        part: if *select_outer {
            TorusPart::Apple
        } else {
            TorusPart::Lemon
        },
    })
}

/// An `OFFSET_SURFACE` whose basis is made exactly as an analytic kind (directly, or as an
/// exact offset of one): the closed-form offset ([`Surface::offset`], O(1)), the distance along
/// the basis's normal as ISO 10303-42 states it. `self_intersect` is the writer's note and is
/// not read: a collapse is refused by the offset itself. A basis made only within a deviation
/// (a recognition) has a normal the deviation does not bound, so it waits, before any fit is
/// paid for.
///
/// A `B_SPLINE_SURFACE` basis (the pin's `spline_offset`, #25462, its issue #15527: a lofted
/// sheet thickened by its writer, whose offset faces were left out) is the spline the file
/// writes, never a recognition of it, so the file's pcurves stay on its `(u, v)`; its offset is
/// the procedural offset ([`scx_surface::Offset`]) over the spline's whole domain, its net
/// fitted within the file's accuracy, the pin's `tol`. Where both that bound and the absence
/// of folds are certified ([`scx_surface::OffsetProof::is_certified`]) the face is built on
/// the fitted bicubic net, in the spline's `(u, v)`, as a recognition within its certified
/// bound, as the pin builds its certified bicubic offset only within `tol`; otherwise it
/// waits.
///
/// A sweep basis ([`reaches`]: a `SURFACE_OF_REVOLUTION` or `SURFACE_OF_LINEAR_EXTRUSION`
/// that sweeps no quadric, or a replica of one; the pin's `swept::offset` of the spline
/// `map_surface_in` reads it as over the face's extent) is made over the piece of it the face
/// needs, `reach` grown by `|distance|` (every point of the face is that far from its foot on
/// the basis), and offset over that piece's whole domain. An extrusion's exact net offsets
/// the same way as a spline's. A revolution's procedural surface offsets, by its kind, to the
/// revolution of its offset meridian ([`Surface::offset`]: the normal of a revolution lies in
/// its meridian plane, so that is the offset exactly), whose one fitted curve is within the
/// file's accuracy or the offset is refused; that accuracy is its recognition's bound. The
/// pin's route is the generic certified offset of the spline it reads; the surface is the same
/// within the accuracy, at the cost of a curve fit, not a net's. Only an exact basis is offset:
/// a NURBS net or procedural surface made within a deviation (a recognition, or an offset's
/// fitted net) still waits.
fn offset(
    basis: &geom::Surface,
    distance: f64,
    rec: &mut Recognize<'_>,
    reach: Option<&Extent3d>,
    replicas: Replicas,
) -> Result<(Surface, Option<Length>), NotMade> {
    let (base, dev) = if let geom::Surface::BSpline(b) = basis {
        (
            Surface::Nurbs(std::sync::Arc::new(nurbs(b)?.with_periods())),
            None,
        )
    } else {
        let grown = reach.and_then(|bx| bx.expanded(distance.abs()));
        let (base, dev) = cornered_by(basis, rec, &[], grown.as_ref(), replicas)?;
        let exact = dev.is_none_or(|d| d.mm() == 0.0);
        let swept = matches!(base, Surface::Nurbs(_) | Surface::Procedural(_));
        if !exact || (swept && !reaches(basis)) {
            return Err(NotMade::Waits(Waits::OffsetSurface));
        }
        (base, dev)
    };
    let over = base.domain().working(Clamp::Sample, Clamp::Sample);
    let aim = rec.accuracy.length().mm();
    let revolution = base.offsets_as_revolution();
    let (moved, _) = base
        .offset(Length::from_mm(distance), over, aim, rec.budget, rec.stop)
        .map_err(|e| NotMade::Bad(GeomCause::Offset(e)))?;
    let Surface::Procedural(p) = &moved else {
        return Ok((moved, dev));
    };
    match p.definition() {
        Definition::Offset(o) if o.proof().is_certified() => {
            let net = o.net().clone().with_periods();
            Ok((
                Surface::Nurbs(std::sync::Arc::new(net)),
                Some(Length::from_mm(o.bound())),
            ))
        }
        // The meridian's fit is within `aim` or the offset was refused.
        Definition::Revolution(_) if revolution => Ok((moved, Some(Length::from_mm(aim)))),
        _ => Err(NotMade::Waits(Waits::OffsetSurface)),
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::float_cmp)]

    use super::*;

    #[test]
    fn an_absent_reference_direction_is_first_proj_axis_default() {
        let p = Placement {
            origin: [1.0, 2.0, 3.0],
            axis: Some([0.0, 0.0, 2.0]),
            ref_direction: None,
        };
        let f = frame(&p).unwrap();
        assert_eq!(f.x().as_vec(), Vec3::X);
        let along_x = Placement {
            axis: Some([-3.0, 0.0, 0.0]),
            ..p
        };
        let f = frame(&along_x).unwrap();
        assert_eq!(f.x().as_vec(), Vec3::new(0.0, 1.0, 0.0));
        assert_eq!(f.z().as_vec(), Vec3::new(-1.0, 0.0, 0.0));
    }

    #[test]
    fn a_negative_focal_distance_keeps_the_points() {
        let position = Placement {
            origin: [0.0, 0.0, 0.0],
            axis: None,
            ref_direction: None,
        };
        let c = curve(&geom::Curve::Parabola {
            position,
            focal_dist: -2.0,
        })
        .unwrap();
        for t in [-1.5, 0.0, 0.5, 2.0] {
            let p = c.point(t);
            let want = Point3::new(-2.0 * t * t, -4.0 * t, 0.0);
            assert!((p - want).length() < 1e-12, "{t}: {p:?}");
        }
    }

    /// A square tube of side 10 and height 5, degree 1 round it (u) and along it (v), its
    /// last control row `gap` along x from its first, the last row's weights `last_weight`.
    fn square_tube(gap: f64, last_weight: f64) -> NurbsSurface<3> {
        let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let sq = [
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0],
            [0.0, 10.0],
            [gap, 0.0],
        ];
        let points = sq
            .iter()
            .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 5.0]])
            .collect();
        let weights = (last_weight != 1.0).then(|| {
            Net::new(
                5,
                2,
                (0..10)
                    .map(|k| if k >= 8 { last_weight } else { 1.0 })
                    .collect(),
            )
            .unwrap()
        });
        NurbsSurface::new(u, v, Net::new(5, 2, points).unwrap(), weights).unwrap()
    }

    /// The pin's `a_spline_surface_whose_ends_meet_within_the_tolerance_is_closed`: end rows
    /// within the accuracy become their mean, the surface periodic and moved by half the gap;
    /// one closed exactly, one whose ends are farther apart, or one whose weights differ at
    /// its ends by more than the accuracy allows is left as it is.
    #[test]
    fn a_spline_surface_whose_ends_meet_within_the_accuracy_is_closed() {
        let tol = accuracy(1e-3);
        let (closed, moved) =
            closed_within(square_tube(1e-5, 1.0), tol, &mut Ends::EACH.clone()).unwrap();
        assert_eq!(closed.period(ParamAxis::U), Some(4.0));
        assert_eq!(closed.period(ParamAxis::V), None);
        let moved = moved.unwrap().mm();
        assert!(
            (5e-6..5e-6 * (1.0 + 1e-14)).contains(&moved),
            "rounded up: {moved}"
        );
        let p = closed.points();
        assert_eq!(p.row(0), p.row(4));
        assert!(
            (p.get(0, 0).unwrap()[0] - 5e-6).abs() < 1e-15,
            "the mean of the two rows"
        );
        let (exact, moved) =
            closed_within(square_tube(0.0, 1.0), tol, &mut Ends::EACH.clone()).unwrap();
        assert_eq!((exact.period(ParamAxis::U), moved), (Some(4.0), None));
        let (far, moved) =
            closed_within(square_tube(1e-2, 1.0), tol, &mut Ends::EACH.clone()).unwrap();
        assert_eq!((far.period(ParamAxis::U), moved), (None, None));
        let (weighed, moved) =
            closed_within(square_tube(1e-5, 2.0), tol, &mut Ends::EACH.clone()).unwrap();
        assert_eq!((weighed.period(ParamAxis::U), moved), (None, None));
    }

    /// A ring of 4 and 1 whose end rows are `round` apart one way and `tube` the other, a polyhedron
    /// of 4 by 4.
    fn square_ring([round, tube]: [f64; 2]) -> NurbsSurface<3> {
        let turn = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0], [1.0, 0.0]];
        let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
        let mut points = Vec::new();
        for (i, [x, y]) in turn.into_iter().enumerate() {
            for (j, [r, z]) in turn.into_iter().enumerate() {
                let off = if i == 4 { round } else { 0.0 } + if j == 4 { tube } else { 0.0 };
                points.push([(4.0 + r) * x, (4.0 + r) * y, z + off]);
            }
        }
        NurbsSurface::new(knots(), knots(), Net::new(5, 5, points).unwrap(), None).unwrap()
    }

    /// A ring is closed both ways where the two moves together are within the accuracy (#4953), by 0.8.0's
    /// rule neither way; one closed already both ways is left as it is.
    #[test]
    fn a_ring_whose_ends_meet_within_the_accuracy_is_closed_both_ways() {
        let tol = accuracy(1e-3);
        let (both, neither) = ([Some(4.0); 2], [None; 2]);
        for (gaps, want, moves) in [
            ([1e-5, 2e-5], both, Some(1.5e-5)),
            ([1e-5, 0.0], both, Some(5e-6)),
            ([0.0, 1e-5], both, Some(5e-6)),
            ([0.0, 0.0], both, None),
            ([9.9e-4, 9.8e-4], both, Some(9.85e-4)),
            ([2e-3, 1e-5], [None, Some(4.0)], Some(5e-6)),
            ([2e-3, 2e-3], neither, None),
        ] {
            let mut ends = Ends::EACH;
            let (n, moved) = closed_within(square_ring(gaps), tol, &mut ends).unwrap();
            let periods = [ParamAxis::U, ParamAxis::V].map(|a| n.period(a));
            assert_eq!(periods, want, "{gaps:?}");
            let moved = moved.map(Length::mm);
            assert_eq!(moved.is_some(), moves.is_some(), "{gaps:?}");
            let off = moved.unwrap_or(0.0) - moves.unwrap_or(0.0);
            assert!(off.abs() < 1e-12, "{gaps:?}: {moved:?}");
            let ring = gaps.iter().all(|&g| g > 0.0 && g < 2e-3);
            assert_eq!(ends, Ends::Each { since_0_8: ring }, "{gaps:?}");
        }
        let old = &mut Ends::OneWay;
        let (n, moved) = closed_within(square_ring([1e-5, 1e-5]), tol, old).unwrap();
        assert_eq!((n.period(ParamAxis::U), moved), (None, None));
    }

    /// The bound said is no less than what the net stored moved, rounding and all, a thousand from the
    /// origin, where a coordinate's own spacing shows, and no more than the accuracy: also where the two
    /// gaps together are the accuracy itself and no room is left for the rounding.
    #[test]
    fn a_ring_moves_no_farther_than_is_said() {
        let d = 1000.0_f64.next_up() - 1000.0;
        let g = 87_960_934.0 * d;
        let mut closed = [0; 2];
        for gaps in [
            [g, g - d],
            [g, g],
            [g - 4.0 * d; 2],
            [g / 2.0, g / 4.0],
            [g, 3.0 * d],
            [d, d],
        ] {
            for weight in [None, Some(0.1), Some(1.0), Some(3.7)] {
                for slope in [0.0, 1e-9] {
                    let ring = square_ring(gaps);
                    let up = ring.points().clone().map(|p| [p[0], p[1], p[2] + 1000.0]);
                    let knots = |a| ring.knot_vector(a).clone();
                    let weights = weight.map(|w| {
                        let ws = (0..25).map(|k| w * (1.0 + slope * f64::from(k / 5)));
                        Net::new(5, 5, ws.collect()).unwrap()
                    });
                    let n =
                        NurbsSurface::new(knots(ParamAxis::U), knots(ParamAxis::V), up, weights)
                            .unwrap();
                    let what = format!("{gaps:?} {weight:?} {slope}");
                    let mut ends = Ends::EACH;
                    let (now, moved) = closed_within(n.clone(), accuracy(g), &mut ends).unwrap();
                    closed[usize::from(moved.is_some())] += 1;
                    let Some(moved) = moved.map(Length::mm) else {
                        assert_eq!(now.points(), n.points(), "{what}");
                        continue;
                    };
                    assert!(moved <= g, "{what}: {moved}");
                    for k in 0..=16 {
                        for l in 0..=16 {
                            let at = [f64::from(k) / 4.0, f64::from(l) / 4.0];
                            let on = |s: &NurbsSurface<3>| {
                                Point3::from(s.point(at, [Approach::Above; 2]).unwrap())
                            };
                            let corner = k % 4 == 0 && l % 4 == 0;
                            // Between the corners the evaluation's own rounding is in the reading.
                            let room = if corner && weight.is_none() {
                                0.0
                            } else {
                                4.0 * d
                            };
                            let off = on(&n).distance(on(&now));
                            assert!(off <= moved + room, "{what} {at:?}: {off} past {moved}");
                        }
                    }
                    for (p, q) in n.points().points().iter().zip(now.points().points()) {
                        let off = Point3::from(*p).distance(Point3::from(*q));
                        assert!(slope > 0.0 || off <= moved, "{what}: {off} past {moved}");
                    }
                }
            }
        }
        assert!(closed[0] >= 8 && closed[1] >= 16, "{closed:?}");
    }

    /// A fan narrowing to a point at v = 1, degree 2 along u and 1 along v, whose last
    /// control column is the apex `(0, 0, 10)` with the k-th of its three points moved by
    /// `off[k]` along x, with `weights` on its rows where given.
    fn fan(off: [f64; 3], weights: Option<[f64; 3]>) -> NurbsSurface<3> {
        let base = [[-5.0, 0.0, 0.0], [0.0, -5.0, 0.0], [5.0, 0.0, 0.0]];
        let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = base
            .iter()
            .zip(off)
            .flat_map(|(&p, o)| [p, [o, 0.0, 10.0]])
            .collect();
        let weights =
            weights.map(|w| Net::new(3, 2, w.iter().flat_map(|&x| [x, x]).collect()).unwrap());
        NurbsSurface::new(u, v, Net::new(3, 2, points).unwrap(), weights).unwrap()
    }

    /// The pin's `a_spline_side_that_closes_to_a_point_within_the_tolerance_is_made_an_exact_pole`:
    /// a side whose control points all lie within the accuracy of their centroid, not one
    /// point, becomes that point, the surface moving by at most the farthest any moved; with
    /// a face vertex within the accuracy of all of them, the vertex. A side already one point
    /// (or one to rounding), one spread wider than the accuracy, and a sliver no wider than
    /// ten accuracies anywhere are left as they are; a rational side keeps its weights.
    #[test]
    fn a_spline_side_that_closes_to_a_point_within_the_accuracy_is_made_an_exact_pole() {
        let tol = accuracy(1e-3);
        let off: [f64; 3] = [2e-4, -1e-4, 5e-5];
        let apex = [(off[0] + off[1] + off[2]) / 3.0, 0.0, 10.0];
        let far = off.iter().map(|o| (o - apex[0]).abs()).fold(0.0, f64::max);
        let (pole, moved) = poles_within(fan(off, None), tol, &[], &[]).unwrap();
        assert_eq!(moved, Some(Length::from_mm(far)));
        let (p, was) = (pole.points(), fan(off, None));
        for i in 0..3 {
            assert_eq!(p.get(i, 1), Some(&apex));
            assert_eq!(p.get(i, 0), was.points().get(i, 0), "the other side stays");
        }
        assert!(pole.boundary_collapsed(Boundary::VMax, 0.0).unwrap());
        let mut most = 0.0_f64;
        for i in 0..=20 {
            for j in 0..=20 {
                let uv = [f64::from(i) / 20.0, f64::from(j) / 20.0];
                let at =
                    |s: &NurbsSurface<3>| Point3::from(s.point(uv, [Approach::Below; 2]).unwrap());
                most = most.max(at(&was).distance(at(&pole)));
            }
        }
        assert!(
            most <= far * (1.0 + 1e-12),
            "moved {most}, farthest control point {far}"
        );
        // An edge of the face round that end makes it a rim, whichever end is asked about, and
        // one that runs away from it, or lies elsewhere, does not.
        let rim = |to: [f64; 3], z: f64| {
            let (a, b) = (Point3::new(-1e-4, 0.0, z), Point3::from(to));
            Rim { ends: [a, b] }
        };
        let round = rim([2e-4, 1e-4, 10.0], 10.0);
        for flip in [false, true] {
            let net = if flip {
                fan(off, None).reversed(ParamAxis::V)
            } else {
                fan(off, None)
            };
            let left = poles_within(net.clone(), tol, &[], &[round]).unwrap();
            assert_eq!(left, (net, None), "flip {flip}");
        }
        for other in [rim([-1e-4, 0.0, 7.9], 10.0), rim([2e-4, 1e-4, 0.0], 0.0)] {
            let (made, _) = poles_within(fan(off, None), tol, &[], &[other]).unwrap();
            assert_eq!(made, pole);
        }
        // A vertex at the apex is the pole; one farther than the accuracy is not.
        let vertex = Point3::new(0.0, 0.0, 10.0);
        let (at_vertex, _) = poles_within(
            fan(off, None),
            tol,
            &[Point3::new(5.0, 0.0, 0.0), vertex],
            &[],
        )
        .unwrap();
        assert!((0..3).all(|i| at_vertex.points().get(i, 1) == Some(&[0.0, 0.0, 10.0])));
        let (off_vertex, _) =
            poles_within(fan(off, None), tol, &[Point3::new(0.0, 0.0, 10.01)], &[]).unwrap();
        assert!((0..3).all(|i| off_vertex.points().get(i, 1) == Some(&apex)));
        assert_eq!(
            poles_within(fan([0.0; 3], None), tol, &[], &[]).unwrap().1,
            None,
            "already a pole"
        );
        let ulp = f64::from_bits(10.0_f64.to_bits() + 1);
        let mut rounding = fan([0.0; 3], None).points().clone();
        rounding.row_mut(1).unwrap()[1][2] = ulp;
        let rounding = fan([0.0; 3], None).with_points(rounding).unwrap();
        assert_eq!(
            poles_within(rounding, tol, &[], &[]).unwrap().1,
            None,
            "one to rounding"
        );
        let spread = poles_within(fan([2e-3, 0.0, 0.0], None), tol, &[], &[])
            .unwrap()
            .1;
        assert_eq!(spread, None, "farther from a point than the accuracy");
        let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let sliver = NurbsSurface::new(
            u.clone(),
            u,
            Net::new(
                2,
                2,
                vec![
                    [0.0, 0.0, 0.0],
                    [0.0, 0.0, 10.0],
                    [5e-3, 0.0, 0.0],
                    [5e-4, 0.0, 10.0],
                ],
            )
            .unwrap(),
            None,
        )
        .unwrap();
        assert_eq!(
            poles_within(sliver, tol, &[], &[]).unwrap().1,
            None,
            "a sliver is thin, not collapsed"
        );
        let weights = [1.0, 0.5, 2.0];
        let (rational, _) = poles_within(fan(off, Some(weights)), tol, &[], &[]).unwrap();
        for (i, w) in weights.iter().enumerate() {
            assert_eq!(
                rational.weights().unwrap().get(i, 1),
                Some(w),
                "the weight stays"
            );
            assert_eq!(rational.points().get(i, 1), Some(&apex));
        }
    }

    // ---- SP2b: quadrics written as other kinds (74 §38)

    use scx_num::extent1d::Extent1d;
    use scx_num::extent2d::Extent2d;
    use scx_num::fmath::hypot;
    use scx_num::vector2d::Point2;
    use scx_nurbs::Approach;
    use scx_nurbs_surface::SideOrigin;
    use scx_p21::part42::geom::{CurveForm, KnotSpec, Logical, SurfaceForm};

    fn accuracy(mm: f64) -> Accuracy {
        Accuracy::new(Length::from_mm(mm)).unwrap()
    }

    /// `n` as a file writes it: rows along u, distinct knots and multiplicities.
    fn written_bspline(n: &NurbsSurface<3>) -> geom::BSplineSurface {
        let net = n.points();
        let rows = |f: &dyn Fn(usize, usize) -> [f64; 3]| -> Vec<Vec<[f64; 3]>> {
            (0..net.nrows())
                .map(|i| (0..net.ncols()).map(|j| f(i, j)).collect())
                .collect()
        };
        let pts = net.points();
        let cols = net.ncols();
        let knots = |a: ParamAxis| {
            let kv = n.knot_vector(a);
            let (k, m): (Vec<f64>, Vec<usize>) = kv.breakpoints().unzip();
            (kv.degree(), k, m)
        };
        let (ud, uk, um) = knots(ParamAxis::U);
        let (vd, vk, vm) = knots(ParamAxis::V);
        geom::BSplineSurface {
            u_degree: ud,
            v_degree: vd,
            points: rows(&|i, j| pts[i * cols + j]),
            weights: n.weights().map(|w| {
                (0..net.nrows())
                    .map(|i| (0..cols).map(|j| w.points()[i * cols + j]).collect())
                    .collect()
            }),
            u_knots: uk,
            u_multiplicities: um,
            v_knots: vk,
            v_multiplicities: vm,
            form: SurfaceForm::Unspecified,
            u_closed: Logical::Unknown,
            v_closed: Logical::Unknown,
            self_intersect: Logical::Unknown,
            knot_spec: KnotSpec::Unspecified,
        }
    }

    /// A cone is turned onto its other nappe ([`on_corners_nappe`]) only where its face is
    /// surely there: a corner on the axis past the apex, off the cone by less than the accuracy,
    /// turns nothing, on a steep cone or a very flat one. A nearly straight cone that is turned
    /// is not read as its cylinder: its radius at the written origin is the written one negated.
    #[test]
    fn a_cone_turns_to_its_other_nappe_only_past_the_accuracy() {
        let (radius, clear) = (4.0, 1e-3);
        let up = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        for degrees in [1.0f64, 45.0, 89.0] {
            let a = degrees.to_radians();
            let apex = -radius / fmath::tan(a);
            let on = |below: f64| {
                let corner = Point3::new(0.0, 0.0, apex - below / fmath::sin(a));
                on_corners_nappe(up, radius, a, &[corner], clear)
            };
            assert_eq!(on(0.9 * clear), up, "{degrees}");
            let turned = on(1.1 * clear);
            assert_eq!(turned.z().as_vec(), Vec3::new(0.0, 0.0, -1.0), "{degrees}");
            assert!((turned.origin().z - 2.0 * apex).abs() < 1e-12 * apex.abs());
        }
        // A band 1 high on the far nappe of a cone within 1e-6 of its cylinder over it.
        let a = 1e-7;
        let apex = -radius / fmath::tan(a);
        let rim = |r: f64, z: f64| {
            Curve::Circle(
                Circle::new(up.offset(z).unwrap(), Length::from_mm(r), Sense::Forward).unwrap(),
            )
        };
        let (low, high) = (rim(radius, 2.0 * apex), rim(radius, 2.0 * apex + 1.0));
        let corner = Point3::new(radius, 0.0, 2.0 * apex);
        let frame = on_corners_nappe(up, radius, a, &[corner], clear);
        assert_ne!(frame, up);
        let cone = scx_surface::Cone::new(frame, Length::from_mm(radius), a, Sense::Forward);
        let whole = Extent1d::new(0.0, 1.0).unwrap();
        let band = |c, turns| round_cone::LoopBound {
            curves: Some(vec![(c, whole)]),
            turns: Some(turns),
        };
        let bound = round_cone::FaceBound {
            loops: vec![band(&low, 1), band(&high, -1)],
            points: Some(Vec::new()),
        };
        let read = |datum| round_cone::cylinder(&cone.unwrap(), datum, &bound, 0.0, 1e-3);
        assert!(read(up.origin()).is_none());
        // Written from the face's side it is that cylinder.
        assert!(read(frame.origin()).is_some());
    }

    fn through(
        s: &Surface,
        over: (f64, f64, f64, f64),
        acc: f64,
        bump: Option<f64>,
    ) -> Result<(Surface, Option<Length>), NotMade> {
        let ext = Extent2d::from_bounds(over.0, over.2, over.1, over.3).unwrap();
        let n = s.to_nurbs(&ext).unwrap();
        let mut b = written_bspline(&n);
        if let Some(d) = bump {
            b.points[1][1][0] += d;
        }
        let mut rec = Recognize {
            accuracy: accuracy(acc),
            kind: KIND,
            rims: Vec::new(),
            ends: Ends::EACH,
            hull: None,
            budget: &mut Budget::unlimited(),
            stop: &Stop::new(),
        };
        surface(&geom::Surface::BSpline(Box::new(b)), &mut rec)
    }

    fn frame3() -> Frame {
        Frame::new(
            Point3::new(1.5, -2.0, 0.7),
            Vec3::new(0.3, -0.4, 0.86),
            Vec3::new(1.0, 0.2, 0.0),
        )
        .unwrap()
    }

    fn close(a: f64, b: f64) {
        assert!((a - b).abs() < 1e-9, "{a} vs {b}");
    }

    #[test]
    fn exact_bspline_forms_of_each_quadric_are_recognised_with_their_sizes() {
        let mm = Length::from_mm;
        let f = frame3();
        let cases: [(Surface, (f64, f64, f64, f64)); 5] = [
            (Surface::Plane(Plane::new(f)), (-1.0, 2.0, 0.0, 3.0)),
            (
                Surface::Cylinder(Cylinder::new(f, mm(2.5), Sense::Forward).unwrap()),
                (0.05, 0.8, -1.0, 4.0),
            ),
            (
                Surface::Cone(scx_surface::Cone::new(f, mm(2.0), 0.3, Sense::Forward).unwrap()),
                (0.0, 0.6, 0.5, 3.0),
            ),
            (
                Surface::Sphere(Sphere::new(f, mm(3.0), Sense::Forward).unwrap()),
                (0.1, 0.7, 0.3, 0.7),
            ),
            (
                Surface::Torus(Torus::new(f, mm(5.0), mm(1.5), Sense::Forward).unwrap()),
                (0.0, 0.5, 0.0, 0.8),
            ),
        ];
        for (truth, over) in cases {
            let (got, dev) = through(&truth, over, 1e-6, None).unwrap();
            let dev = dev.unwrap().mm();
            assert!((0.0..1e-9).contains(&dev), "{truth:?}: {dev}");
            match (&truth, &got) {
                (Surface::Plane(a), Surface::Plane(b)) => {
                    close(
                        (b.frame().origin() - a.frame().origin()).dot(a.frame().z().as_vec()),
                        0.0,
                    );
                    close(a.frame().z().as_vec().dot(b.frame().z().as_vec()), 1.0);
                }
                (Surface::Cylinder(a), Surface::Cylinder(b)) => {
                    close(a.radius().mm(), b.radius().mm());
                    close(
                        a.frame().z().as_vec().dot(b.frame().z().as_vec()).abs(),
                        1.0,
                    );
                }
                (Surface::Cone(a), Surface::Cone(b)) => {
                    close(a.half_angle().abs(), b.half_angle().abs());
                }
                (Surface::Sphere(a), Surface::Sphere(b)) => {
                    close(a.radius().mm(), b.radius().mm());
                    close((a.frame().origin() - b.frame().origin()).length(), 0.0);
                }
                (Surface::Torus(a), Surface::Torus(b)) => {
                    close(a.major().mm(), b.major().mm());
                    close(a.minor().mm(), b.minor().mm());
                }
                _ => panic!("{truth:?} recognised as {got:?}"),
            }
        }
    }

    /// SP5 (74 §67): a B-spline no quadric fits within the allowance is the surface the file
    /// writes, its net unchanged; within the allowance it is the quadric (`SP2b`).
    #[test]
    fn a_bspline_beyond_coincidence_with_a_quadric_is_the_written_surface() {
        let cyl = Surface::Cylinder(
            Cylinder::new(frame3(), Length::from_mm(2.5), Sense::Forward).unwrap(),
        );
        let over = (0.05, 0.8, -1.0, 4.0);
        // A control point moved 1e-9 is within 1e-6; moved 1e-3 it is not.
        let (near, dev) = through(&cyl, over, 1e-6, Some(1e-9)).unwrap();
        assert!(matches!(near, Surface::Cylinder(_)) && dev.is_some());
        let (far, dev) = through(&cyl, over, 1e-6, Some(1e-3)).unwrap();
        assert_eq!(dev, None);
        let Surface::Nurbs(got) = far else {
            panic!("{far:?}")
        };
        let ext = Extent2d::from_bounds(over.0, over.2, over.1, over.3).unwrap();
        let mut want = written_bspline(&cyl.to_nurbs(&ext).unwrap());
        want.points[1][1][0] += 1e-3;
        assert_eq!(*got, nurbs(&want).unwrap());
        let net = got.points();
        for (i, row) in want.points.iter().enumerate() {
            for (j, p) in row.iter().enumerate() {
                assert_eq!(net.points()[i * net.ncols() + j], *p, "({i}, {j})");
            }
        }
        assert_eq!(
            got.weights().unwrap().points(),
            want.weights.unwrap().concat().as_slice()
        );
    }

    /// SP5: a `B_SPLINE_CURVE_WITH_KNOTS` (rational or not) is the kernel's NURBS curve with
    /// the written degree, knots, points and weights, on the same parameter; a `POLYLINE` is
    /// the degree-1 spline through its points, segment `i` over `[i, i + 1]`.
    #[test]
    fn a_bspline_curve_and_a_polyline_are_their_written_nets() {
        let points = vec![
            [0.0, 0.0, 0.0],
            [1.0, 2.0, 0.5],
            [3.0, 2.5, -1.0],
            [4.0, 0.0, 0.25],
            [5.5, -1.0, 0.0],
        ];
        for weights in [None, Some(vec![1.0, 0.7, 1.3, 0.9, 1.0])] {
            let b = geom::BSplineCurve {
                degree: 3,
                points: points.clone(),
                weights: weights.clone(),
                knots: vec![-1.0, 0.25, 2.0],
                multiplicities: vec![4, 1, 4],
                form: CurveForm::Unspecified,
                closed: Logical::False,
                self_intersect: Logical::False,
                knot_spec: KnotSpec::Unspecified,
            };
            let Curve::Nurbs(n) = curve(&geom::Curve::BSpline(Box::new(b))).unwrap() else {
                panic!()
            };
            assert_eq!(n.degree(), 3);
            assert_eq!(
                n.knots(),
                &[-1.0, -1.0, -1.0, -1.0, 0.25, 2.0, 2.0, 2.0, 2.0]
            );
            assert_eq!(n.points(), points.as_slice());
            assert_eq!(n.weights(), weights.as_deref());
            // Clamped: the ends are the end points, at the written ends of the domain.
            let c = Curve::Nurbs(n);
            assert!((c.point(-1.0) - point(points[0])).length() < 1e-15);
            assert!((c.point(2.0) - point(points[4])).length() < 1e-15);
        }
        let Curve::Nurbs(p) = curve(&geom::Curve::Polyline(points.clone())).unwrap() else {
            panic!()
        };
        let c = Curve::Nurbs(p);
        for (i, q) in points.iter().enumerate() {
            assert!((c.point(i as f64) - point(*q)).length() < 1e-15, "{i}");
        }
        let mid = c.point(1.5);
        let want = point(points[1]).lerp(point(points[2]), 0.5);
        assert!((mid - want).length() < 1e-15);
        // Knots that do not add up are the curve constructor's refusal, by name.
        let bad = geom::BSplineCurve {
            degree: 3,
            points,
            weights: None,
            knots: vec![0.0, 1.0],
            multiplicities: vec![4, 4],
            form: CurveForm::Unspecified,
            closed: Logical::False,
            self_intersect: Logical::False,
            knot_spec: KnotSpec::Unspecified,
        };
        assert!(matches!(
            curve(&geom::Curve::BSpline(Box::new(bad))),
            Err(NotMade::Bad(GeomCause::Curve(CurveError::Nurbs(_))))
        ));
    }

    #[test]
    fn a_cone_of_angle_zero_is_the_cylinder_and_a_spindle_torus_a_sphere() {
        let position = Placement {
            origin: [0.0, 0.0, 0.0],
            axis: None,
            ref_direction: None,
        };
        let mut rec = Recognize {
            accuracy: accuracy(1e-3),
            kind: KIND,
            rims: Vec::new(),
            ends: Ends::EACH,
            hull: None,
            budget: &mut Budget::unlimited(),
            stop: &Stop::new(),
        };
        let (s, dev) = surface(
            &geom::Surface::Cone {
                position,
                radius: 5.0,
                semi_angle: 0.0,
            },
            &mut rec,
        )
        .unwrap();
        assert!(matches!(&s, Surface::Cylinder(c) if c.radius().mm() == 5.0));
        assert_eq!(dev, Some(Length::ZERO));
        let torus = |major| geom::Surface::Torus {
            position,
            major_radius: major,
            minor_radius: 2.0,
        };
        // Within 1e-5: the sphere of the minor radius, moved by at most the major.
        let (s, dev) = surface(&torus(5e-6), &mut rec).unwrap();
        assert!(matches!(&s, Surface::Sphere(c) if c.radius().mm() == 2.0));
        assert_eq!(dev, Some(Length::from_mm(5e-6)));
        // Beyond it: the torus's own refusal, never a sphere, within the file's accuracy too.
        for major in [5e-4, 0.5] {
            assert!(matches!(
                surface(&torus(major), &mut rec),
                Err(NotMade::Bad(GeomCause::Surface(
                    SurfaceError::SelfIntersecting { .. }
                )))
            ));
        }
        // SP9: a degenerate torus of equal radii, outer part, is the horn torus, exactly; a
        // spindle (major < minor) is its part's revolution, exactly (PF1067); the inner part
        // of a horn is a point, refused; a ring is the ring torus whichever part.
        let degenerate = |major, select_outer| geom::Surface::DegenerateTorus {
            position,
            major_radius: major,
            minor_radius: 2.0,
            select_outer,
        };
        let (s, dev) = surface(&degenerate(2.0, true), &mut rec).unwrap();
        assert!(matches!(&s, Surface::Torus(t) if t.pole().is_some()
            && t.major().mm() == 2.0 && t.minor().mm() == 2.0));
        assert_eq!(dev, None);
        for select_outer in [true, false] {
            let (s, dev) = surface(&degenerate(1.5, select_outer), &mut rec).unwrap();
            assert!(matches!(&s, Surface::Nurbs(_)), "{s:?}");
            assert_eq!(dev, None);
            let (s, dev) = surface(&degenerate(3.0, select_outer), &mut rec).unwrap();
            assert!(
                matches!(&s, Surface::Torus(t) if t.pole().is_none()),
                "{s:?}"
            );
            assert_eq!(dev, None);
        }
        assert!(matches!(
            surface(&degenerate(2.0, false), &mut rec),
            Err(NotMade::Bad(GeomCause::Surface(
                SurfaceError::Degenerate { .. }
            )))
        ));
        // An ordinary cone and torus are not recognitions.
        let cone = geom::Surface::Cone {
            position,
            radius: 5.0,
            semi_angle: 0.4,
        };
        assert_eq!(surface(&cone, &mut rec).unwrap().1, None);
        assert_eq!(surface(&torus(5.0), &mut rec).unwrap().1, None);
    }

    /// Pin #23509: a torus read back from a form is kept only where the form proves it. Over
    /// tubes that show from 60 down to 0.02 degrees (a tube of radius 13.7 about a major circle
    /// of 26, at and away from the origin), a B-spline of the torus is either the torus, within
    /// the allowance of the written net, or the written net unchanged; never a torus the net
    /// does not lie on. A torus the file writes with sizes its kind accepts is kept to the
    /// last bit, with no deviation.
    #[test]
    fn a_torus_read_from_its_net_is_kept_only_where_the_net_proves_it() {
        let acc = 1e-6;
        let mut kept = 0;
        for origin in [[0.0, 0.0, 0.0], [80.0, -12.0, 40.0]] {
            let f = Frame::new(
                Point3::new(origin[0], origin[1], origin[2]),
                Vec3::new(0.3, -0.4, 0.86),
                Vec3::new(1.0, 0.2, 0.0),
            )
            .unwrap();
            let truth = Surface::Torus(
                Torus::new(
                    f,
                    Length::from_mm(26.0),
                    Length::from_mm(13.7),
                    Sense::Forward,
                )
                .unwrap(),
            );
            for arc in [60.0, 10.0, 1.2, 0.3, 0.1, 0.02] {
                let turns = arc / 360.0;
                let over = (0.0, 0.25, 0.1, 0.1 + turns);
                let at = format!("origin {origin:?}, {arc} degrees");
                let ext = Extent2d::from_bounds(over.0, over.2, over.1, over.3).unwrap();
                let written = nurbs(&written_bspline(&truth.to_nurbs(&ext).unwrap())).unwrap();
                let (got, dev) = through(&truth, over, acc, None).unwrap();
                match (&got, dev) {
                    (Surface::Torus(t), Some(dev)) => {
                        kept += 1;
                        assert!(dev.mm() <= acc, "{at}: deviation {dev:?}");
                        // the net lies within the allowance of the torus kept
                        let d = written.domain();
                        for (a, b) in [(0.0, 0.0), (0.3, 0.8), (0.5, 0.5), (1.0, 1.0), (0.9, 0.1)] {
                            let uv = [
                                d.min().x + a * (d.max().x - d.min().x),
                                d.min().y + b * (d.max().y - d.min().y),
                            ];
                            let p = written.point(uv, [Approach::Below; 2]).unwrap();
                            let q = Point3::new(p[0], p[1], p[2]) - t.frame().origin();
                            let (x, y, z) = (
                                q.dot(t.frame().x().as_vec()),
                                q.dot(t.frame().y().as_vec()),
                                q.dot(t.frame().z().as_vec()),
                            );
                            let off =
                                (hypot(hypot(x, y) - t.major().mm(), z) - t.minor().mm()).abs();
                            assert!(off <= acc, "{at}: net {off} off the torus kept");
                        }
                    }
                    // a tube too short to fix its circle is proved as the sphere it lies on
                    (Surface::Sphere(sp), Some(dev)) => {
                        assert!(dev.mm() <= acc && arc < 1.0, "{at}: deviation {dev:?}");
                        let d = written.domain();
                        for (a, b) in [(0.0, 0.0), (0.5, 0.5), (1.0, 1.0)] {
                            let uv = [
                                d.min().x + a * (d.max().x - d.min().x),
                                d.min().y + b * (d.max().y - d.min().y),
                            ];
                            let p = written.point(uv, [Approach::Below; 2]).unwrap();
                            let q = Point3::new(p[0], p[1], p[2]) - sp.frame().origin();
                            let off = (q.length() - sp.radius().mm()).abs();
                            assert!(off <= acc, "{at}: net {off} off the sphere");
                        }
                    }
                    (Surface::Nurbs(n), None) => {
                        assert_eq!(**n, written, "{at}: the net as written");
                    }
                    _ => panic!("{at}: {got:?} with {dev:?}"),
                }
            }
        }
        assert!(kept > 0, "the long tubes are recognised");
        // the file's own torus, to the last bit
        let position = Placement {
            origin: [80.0, -12.0, 40.0],
            axis: Some([0.3, -0.4, 0.86]),
            ref_direction: Some([1.0, 0.2, 0.0]),
        };
        let mut rec = Recognize {
            accuracy: accuracy(acc),
            kind: KIND,
            rims: Vec::new(),
            ends: Ends::EACH,
            hull: None,
            budget: &mut Budget::unlimited(),
            stop: &Stop::new(),
        };
        let written = geom::Surface::Torus {
            position,
            major_radius: 26.0,
            minor_radius: 13.7,
        };
        let (s, dev) = surface(&written, &mut rec).unwrap();
        let Surface::Torus(t) = s else {
            panic!("{s:?}")
        };
        assert_eq!(t.major().mm().to_bits(), 26.0f64.to_bits());
        assert_eq!(t.minor().mm().to_bits(), 13.7f64.to_bits());
        assert_eq!(dev, None);
    }

    /// An `OFFSET_SURFACE` on an analytic basis is the closed-form offset at no budget; a
    /// collapse is the offset's own refusal; a basis made only within a deviation waits.
    #[test]
    fn an_offset_of_an_analytic_basis_is_its_closed_form() {
        let position = Placement {
            origin: [0.0, 0.0, 0.0],
            axis: None,
            ref_direction: None,
        };
        let offset = |basis: geom::Surface, distance: f64| geom::Surface::Offset {
            basis: std::sync::Arc::new(basis),
            distance,
            self_intersect: Logical::False,
        };
        let mut budget = Budget::new(1);
        let mut rec = Recognize {
            accuracy: Accuracy::new(Length::from_mm(1e-3)).unwrap(),
            kind: KIND,
            rims: Vec::new(),
            ends: Ends::EACH,
            hull: None,
            budget: &mut budget,
            stop: &Stop::new(),
        };
        let (s, dev) = surface(&offset(geom::Surface::Plane { position }, 1.0), &mut rec).unwrap();
        assert_eq!(dev, None);
        let Surface::Plane(p) = &s else {
            panic!("{s:?}")
        };
        assert_eq!(p.frame().origin(), Point3::new(0.0, 0.0, 1.0));
        // A cone of angle zero is made exactly as its cylinder, so its offset is made.
        let cone = geom::Surface::Cone {
            position,
            radius: 1.0,
            semi_angle: 0.0,
        };
        let (s, _) = surface(&offset(cone.clone(), 0.5), &mut rec).unwrap();
        assert!(
            matches!(&s, Surface::Cylinder(c) if c.radius().mm() == 1.5),
            "{s:?}"
        );
        assert!(matches!(
            surface(&offset(cone, -2.0), &mut rec),
            Err(NotMade::Bad(GeomCause::Offset(_)))
        ));
        // A torus within 1e-5 of a sphere is a recognition: its offset waits.
        let torus = geom::Surface::Torus {
            position,
            major_radius: 5e-6,
            minor_radius: 2.0,
        };
        assert_eq!(
            surface(&offset(torus, 1.0), &mut rec).map(|_| ()),
            Err(NotMade::Waits(Waits::OffsetSurface))
        );
        assert_eq!(rec.budget.used(), 0);
    }

    /// The pin's `assembly::spline_curve`: a full circle written unclamped, as some writers
    /// give a closed rational circle (the pin's `a_circle_written_with_unclamped_knots_is_a_circle`,
    /// solidcore#3401): nine points on the square's corners and edge middles, knots -0.25, 0
    /// (twice) ... 1 (twice), 1.25. Read, it is clamped on the same domain `[0, 1]`, starts and
    /// ends at its end points, and is the same curve there: on its circle at every sample.
    #[test]
    fn a_rational_circle_written_unclamped_is_read_clamped_on_its_domain() {
        let (r, o) = (2.0, [-3.0, -132.0, 152.7]);
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let corners = [
            (1.0, 0.0),
            (1.0, 1.0),
            (0.0, 1.0),
            (-1.0, 1.0),
            (-1.0, 0.0),
            (-1.0, -1.0),
            (0.0, -1.0),
            (1.0, -1.0),
            (1.0, 0.0),
        ];
        let b = geom::BSplineCurve {
            degree: 2,
            points: corners
                .iter()
                .map(|(x, z)| [o[0] + r * x, o[1], o[2] + r * z])
                .collect(),
            weights: Some((0..9).map(|i| if i % 2 == 1 { w } else { 1.0 }).collect()),
            knots: vec![-0.25, 0.0, 0.25, 0.5, 0.75, 1.0, 1.25],
            multiplicities: vec![1, 2, 2, 2, 2, 2, 1],
            form: CurveForm::Unspecified,
            closed: Logical::True,
            self_intersect: Logical::False,
            knot_spec: KnotSpec::Unspecified,
        };
        let Curve::Nurbs(n) = curve(&geom::Curve::BSpline(Box::new(b))).unwrap() else {
            panic!()
        };
        assert!(n.knot_vector().is_clamped());
        assert_eq!(n.knot_vector().ends(), (0.0, 1.0));
        let start = [o[0] + r, o[1], o[2]];
        for end in [n.points().first(), n.points().last()] {
            let p = end.unwrap();
            assert!(
                p.iter().zip(start).all(|(a, b)| (a - b).abs() <= 1e-12),
                "{p:?}"
            );
        }
        for i in 0..=64 {
            let p = n.point(f64::from(i) / 64.0, Approach::Above).unwrap();
            let off = hypot(p[0] - o[0], p[2] - o[2]) - r;
            assert!(
                off.abs() <= 1e-12 && (p[1] - o[1]).abs() <= 1e-12,
                "{i}: {p:?}"
            );
        }
    }

    /// The pin's `assembly::spline_surface`: a closed tube written periodically, its cubic ring
    /// on uniform knots from -3 with its first three rows again at its end, is read clamped on
    /// the same domain `[0, 8]`, the same surface there; its end rows then meet, so it has its
    /// period. Written as it is, unclamped, it has none.
    #[test]
    fn a_periodic_bspline_surface_is_read_clamped_and_closed() {
        let n = 8;
        let ring = |k: usize| {
            let a = core::f64::consts::TAU * (k % n) as f64 / n as f64;
            let r = if k.is_multiple_of(2) { 5.0 } else { 6.0 };
            [r * fmath::cos(a), r * fmath::sin(a)]
        };
        let file = geom::BSplineSurface {
            u_degree: 3,
            v_degree: 1,
            points: (0..n + 3)
                .map(|i| {
                    let [x, y] = ring(i);
                    vec![[x, y, 0.0], [x, y, 10.0]]
                })
                .collect(),
            weights: None,
            u_knots: (0..n + 7).map(|i| i as f64 - 3.0).collect(),
            u_multiplicities: vec![1; n + 7],
            v_knots: vec![0.0, 1.0],
            v_multiplicities: vec![2, 2],
            form: SurfaceForm::Unspecified,
            u_closed: Logical::True,
            v_closed: Logical::False,
            self_intersect: Logical::False,
            knot_spec: KnotSpec::Unspecified,
        };
        let got = nurbs(&file).unwrap();
        let written = NurbsSurface::new(
            knots(ParamAxis::U, 3, &file.u_knots, &file.u_multiplicities).unwrap(),
            knots(ParamAxis::V, 1, &file.v_knots, &file.v_multiplicities).unwrap(),
            Net::new(n + 3, 2, file.points.iter().flatten().copied().collect()).unwrap(),
            None,
        )
        .unwrap();
        for axis in [ParamAxis::U, ParamAxis::V] {
            assert!(got.knot_vector(axis).is_clamped());
            assert_eq!(
                got.knot_vector(axis).ends(),
                written.knot_vector(axis).ends()
            );
        }
        let side = [Approach::Above, Approach::Above];
        for i in 0..=16 {
            for v in [0.0, 0.4, 1.0] {
                let uv = [f64::from(i) * 0.5, v];
                let (a, b) = (
                    got.point(uv, side).unwrap(),
                    written.point(uv, side).unwrap(),
                );
                let d = hypot(hypot(a[0] - b[0], a[1] - b[1]), a[2] - b[2]);
                assert!(d < 1e-12, "{uv:?}: {a:?} against {b:?}");
            }
        }
        assert_eq!(got.with_periods().period(ParamAxis::U), Some(8.0));
        assert_eq!(written.with_periods().period(ParamAxis::U), None);
    }

    /// Row `PF8525`: a ball's net written by a system that holds homogeneous points alone: the points
    /// of its poles' sides are quotients, a rounding apart. The net read has the file's points, each
    /// such side marked as one whose maker's word is missing, and an offset finds both poles. Written and
    /// read again it is the same net, its marks the same. A side wider than rounding is an edge.
    #[test]
    fn a_ball_s_net_written_by_its_quotients_has_its_poles_back() {
        let mut apart = 0;
        for (r, x0) in [
            (0.7, 20.0),
            (4.1, 2.3),
            (33.3, 7.1),
            (5.3, 0.0),
            (9.7, 11.9),
        ] {
            let at = Point3::new(x0, 0.3, -1.7);
            let f = Frame::new(at, Vec3::new(0.3, -0.4, 0.86), Vec3::new(1.0, 0.2, 0.0)).unwrap();
            let ball = Sphere::new(f, Length::from_mm(r), Sense::Forward).unwrap();
            let over = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
            let n = Surface::Sphere(ball).to_nurbs(&over).unwrap();
            let held = NurbsSurface::from_homogeneous(
                n.knot_vector(ParamAxis::U).clone(),
                n.knot_vector(ParamAxis::V).clone(),
                n.weighted_points().unwrap().clone(),
                n.weights().unwrap().clone(),
            )
            .unwrap();
            let file = written_bspline(&held);
            let read = nurbs(&file).unwrap();
            let points: Vec<_> = file.points.iter().flatten().copied().collect();
            assert_eq!(
                read.points().points(),
                points,
                "radius {r}: no number moves"
            );
            let marked = |n: &NurbsSurface<3>| {
                let older = |s: &&SideOrigin<3>| **s == SideOrigin::Older;
                n.side_origins().iter().filter(older).count()
            };
            let older = marked(&read);
            apart += older;
            assert_eq!(read.pole_factors().len(), 2 - older, "radius {r}");
            assert_eq!(read.smooth_poles().len(), 2, "radius {r}");
            let again = nurbs(&written_bspline(&read)).unwrap();
            assert_eq!(again, read, "radius {r}");
            assert_eq!(again.side_origins(), read.side_origins(), "radius {r}");
            let mut wide = file.clone();
            for (row, by) in wide.points.iter_mut().zip([0.0, 1e-9].into_iter().cycle()) {
                for end in [0, row.len() - 1] {
                    row[end][0] += by;
                }
            }
            assert_eq!(marked(&nurbs(&wide).unwrap()), 0, "radius {r}: an edge");
            let d = read.domain();
            for (i, j) in (0..=8).flat_map(|i| (0..=8).map(move |j| (i, j))) {
                let u = d.x_min() + d.x_length() * f64::from(i) / 8.0;
                let v = d.y_min() + d.y_length() * f64::from(j) / 8.0;
                let p = read.point([u, v], [Approach::Above; 2]).unwrap();
                let far = Point3::from(p).distance(at);
                assert!((far - r).abs() < 1e-12, "{r}: {u} {v} at {far}");
            }
        }
        assert!(apart > 0, "every pole here shows itself");
    }

    /// An `OFFSET_SURFACE` of a B-spline (the pin's `offset_of_a_spline_is_its_certified_offset`,
    /// #25462: a lofted sheet thickened by its writer, #15527) is the certified net of its
    /// procedural offset over the spline's own `(u, v)`: at each of the file's parameters within the accuracy of the
    /// spline's point moved the distance along its normal `S_u x S_v`, either way along it,
    /// with that normal. The sheet is the pin's bicubic over `[0, 30]^2` with a bump in the
    /// middle, sampled inside its parameters as the pin's test does.
    #[test]
    fn an_offset_of_a_spline_is_its_certified_offset() {
        const TOL: f64 = 1e-6;
        let bump = |i: usize, j: usize| [0.0, 4.0, 3.0, 1.0][i] + [0.0, 2.0, 2.5, 0.5][j];
        let sheet = geom::BSplineSurface {
            u_degree: 3,
            v_degree: 3,
            points: (0..4)
                .map(|i| {
                    (0..4)
                        .map(|j| [10.0 * i as f64, 10.0 * j as f64, bump(i, j)])
                        .collect()
                })
                .collect(),
            weights: None,
            u_knots: vec![0.0, 1.0],
            u_multiplicities: vec![4, 4],
            v_knots: vec![0.0, 1.0],
            v_multiplicities: vec![4, 4],
            form: SurfaceForm::Unspecified,
            u_closed: Logical::False,
            v_closed: Logical::False,
            self_intersect: Logical::False,
            knot_spec: KnotSpec::Unspecified,
        };
        let base = Surface::Nurbs(std::sync::Arc::new(nurbs(&sheet).unwrap()));
        let side = [Approach::Above, Approach::Above];
        for d in [2.5, -2.5] {
            let mut budget = Budget::unlimited();
            let mut rec = Recognize {
                accuracy: accuracy(TOL),
                kind: KIND,
                rims: Vec::new(),
                ends: Ends::EACH,
                hull: None,
                budget: &mut budget,
                stop: &Stop::new(),
            };
            let file = geom::Surface::Offset {
                basis: std::sync::Arc::new(geom::Surface::BSpline(Box::new(sheet.clone()))),
                distance: d,
                self_intersect: Logical::False,
            };
            let (s, dev) = surface(&file, &mut rec).unwrap_or_else(|e| panic!("{d}: {e:?}"));
            assert!(dev.is_some_and(|b| b.mm() <= TOL), "{d}: {dev:?}");
            assert!(matches!(s, Surface::Nurbs(_)), "{d}: {s:?}");
            for i in 0..=8 {
                for j in 0..=8 {
                    let uv = Point2::new(
                        0.01 + 0.98 * f64::from(i) / 8.0,
                        0.01 + 0.98 * f64::from(j) / 8.0,
                    );
                    let n = base.normal(uv, side).unwrap().as_vec();
                    let want = base.point(uv) + n * d;
                    let off = (s.point(uv) - want).length();
                    assert!(off <= TOL, "{d}: {uv:?} is {off:e} off");
                    let theirs = s.normal(uv, side).unwrap().as_vec();
                    assert!(theirs.dot(n) > 0.999, "{d}: {uv:?} normal {theirs:?}");
                }
            }
        }
    }

    /// A degree-2 by degree-1 spline sheet whose u knots break at 1 (three copies): rows 2
    /// and 3 the two sides, row 3 moved by `bump` along y.
    fn broken_sheet(bump: f64) -> geom::BSplineSurface {
        let profile = [
            (0.0, 0.0),
            (1.0, 1.0),
            (2.0, 0.0),
            (2.0, 0.0),
            (3.0, -2.0),
            (4.0, 0.5),
        ];
        let points = profile
            .iter()
            .enumerate()
            .map(|(i, &(x, z))| {
                let dy = if i == 3 { bump } else { 0.0 };
                vec![[x, dy, z], [x, 1.0 + dy, 1.5 * z + 0.3]]
            })
            .collect();
        geom::BSplineSurface {
            u_degree: 2,
            v_degree: 1,
            points,
            weights: None,
            u_knots: vec![0.0, 1.0, 2.0],
            u_multiplicities: vec![3, 3, 3],
            v_knots: vec![0.0, 1.0],
            v_multiplicities: vec![2, 2],
            form: SurfaceForm::Unspecified,
            u_closed: Logical::Unknown,
            v_closed: Logical::Unknown,
            self_intersect: Logical::Unknown,
            knot_spec: KnotSpec::Unspecified,
        }
    }

    fn sheet_surface(bump: f64, acc: f64) -> Result<(Surface, Option<Length>), NotMade> {
        let mut rec = Recognize {
            accuracy: accuracy(acc),
            kind: KIND,
            rims: Vec::new(),
            ends: Ends::EACH,
            hull: None,
            budget: &mut Budget::unlimited(),
            stop: &Stop::new(),
        };
        surface(
            &geom::Surface::BSpline(Box::new(broken_sheet(bump))),
            &mut rec,
        )
    }

    /// PF1637: a break whose two lines are one is joined exactly: the written surface, C0 at
    /// the break (two knot copies), no deviation, the note's move zero.
    #[test]
    fn a_break_of_equal_lines_joins_exactly() {
        let (s, dev) = sheet_surface(0.0, 1e-3).unwrap();
        assert_eq!(dev, None);
        let Surface::Nurbs(n) = &s else {
            panic!("{s:?}")
        };
        assert_eq!(
            n.knot_vector(ParamAxis::U).knots(),
            &[0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]
        );
        assert_eq!(n.points().nrows(), 5);
        let joined = knots_joined(
            &geom::Surface::BSpline(Box::new(broken_sheet(0.0))),
            accuracy(1e-3),
        );
        assert_eq!(
            joined,
            Some(KnotsJoined {
                count: 1,
                moved: Length::ZERO
            })
        );
    }

    /// PF1637: lines apart within the accuracy join at their mean; the surface's deviation is
    /// the bound, half the gap.
    #[test]
    fn a_break_within_the_accuracy_joins_with_its_bound() {
        let (s, dev) = sheet_surface(1e-5, 1e-3).unwrap();
        assert!(matches!(s, Surface::Nurbs(_)), "{s:?}");
        // Half the gap, the gap as the coordinates round it (1 + 1e-5 - 1).
        let half_gap = 0.5 * ((1.0 + 1e-5) - 1.0);
        assert_eq!(dev, Some(Length::from_mm(half_gap)));
        let joined = knots_joined(
            &geom::Surface::BSpline(Box::new(broken_sheet(1e-5))),
            accuracy(1e-3),
        );
        assert_eq!(
            joined.map(|j| (j.count, j.moved)),
            Some((1, Length::from_mm(half_gap)))
        );
    }

    /// PF1637: a real jump (lines farther apart than the accuracy allows) is refused typed,
    /// the kernel's multiplicity refusal, and has no note.
    #[test]
    fn a_real_jump_is_refused_as_multiplicity() {
        let refused = sheet_surface(0.1, 1e-3);
        assert!(
            matches!(
                refused,
                Err(NotMade::Bad(GeomCause::Surface(SurfaceError::Nurbs(
                    NurbsSurfaceError::BadKnots {
                        axis: ParamAxis::U,
                        cause: NurbsError::Multiplicity {
                            multiplicity: 3,
                            max: 2,
                            ..
                        },
                    }
                ))))
            ),
            "{refused:?}"
        );
        assert_eq!(
            knots_joined(
                &geom::Surface::BSpline(Box::new(broken_sheet(0.1))),
                accuracy(1e-3)
            ),
            None
        );
    }

    /// Rows with no support (iges correct rows): u knots `1` written `3 + k` times put `k`
    /// rows inside the break whose basis functions vanish; they are dropped exactly, here far
    /// from the joint (the pin's mean would take them in), and the break joins as written.
    #[test]
    fn rows_without_support_are_dropped_and_the_break_joins_exactly() {
        for extra in [1, 2] {
            let mut b = broken_sheet(0.0);
            for i in 0..extra {
                let far = 50.0 + f64::from(i);
                b.points
                    .insert(3, vec![[far, far, far], [far, 1.0 + far, -far]]);
            }
            b.u_multiplicities = vec![3, 3 + extra as usize, 3];
            let mut rec = Recognize {
                accuracy: accuracy(1e-3),
                kind: KIND,
                rims: Vec::new(),
                ends: Ends::EACH,
                hull: None,
                budget: &mut Budget::unlimited(),
                stop: &Stop::new(),
            };
            let (s, dev) = surface(&geom::Surface::BSpline(Box::new(b.clone())), &mut rec).unwrap();
            assert_eq!(dev, None, "{extra}");
            let Surface::Nurbs(n) = &s else {
                panic!("{s:?}")
            };
            assert_eq!(
                n.knot_vector(ParamAxis::U).knots(),
                &[0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]
            );
            let Surface::Nurbs(plain) = sheet_surface(0.0, 1e-3).unwrap().0 else {
                panic!()
            };
            assert_eq!(n.points(), plain.points(), "{extra}");
            assert_eq!(
                knots_joined(&geom::Surface::BSpline(Box::new(b)), accuracy(1e-3)),
                Some(KnotsJoined {
                    count: 1,
                    moved: Length::ZERO
                })
            );
        }
    }

    /// Lines with no support on an edge curve (iges correct rows): a linear curve with knot `1`
    /// three times holds one line that never reaches it; dropped, the break of equal points
    /// joins exactly. With the points either side apart it stays the multiplicity refusal.
    #[test]
    fn a_curve_line_without_support_is_dropped() {
        let curve = |bump: f64| geom::BSplineCurve {
            degree: 1,
            points: vec![
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [5.0, 1.0, 0.0],
                [1.0, bump, 0.0],
                [1.0, 1.0, 0.0],
            ],
            weights: None,
            knots: vec![0.0, 1.0, 2.0],
            multiplicities: vec![2, 3, 2],
            form: CurveForm::Unspecified,
            closed: Logical::Unknown,
            self_intersect: Logical::Unknown,
            knot_spec: KnotSpec::Unspecified,
        };
        let joined = nurbs_curve(&curve(0.0)).unwrap();
        assert_eq!(joined.knot_vector().knots(), &[0.0, 0.0, 1.0, 2.0, 2.0]);
        assert_eq!(
            joined.points(),
            &[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]]
        );
        assert!(matches!(
            nurbs_curve(&curve(1e-9)),
            Err(NotMade::Bad(GeomCause::Curve(CurveError::Nurbs(
                NurbsError::Multiplicity { .. }
            ))))
        ));
    }

    /// PF1637: an edge curve's break joins only where its two points are one (an edge has no
    /// deviation to carry a move); any other break is refused as multiplicity.
    #[test]
    fn a_curve_break_joins_only_exactly() {
        let curve = |bump: f64| geom::BSplineCurve {
            degree: 1,
            points: vec![
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [1.0, bump, 0.0],
                [1.0, 1.0, 0.0],
            ],
            weights: None,
            knots: vec![0.0, 1.0, 2.0],
            multiplicities: vec![2, 2, 2],
            form: CurveForm::Unspecified,
            closed: Logical::Unknown,
            self_intersect: Logical::Unknown,
            knot_spec: KnotSpec::Unspecified,
        };
        let joined = nurbs_curve(&curve(0.0)).unwrap();
        assert_eq!(joined.knot_vector().knots(), &[0.0, 0.0, 1.0, 2.0, 2.0]);
        assert_eq!(
            joined.points(),
            &[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]]
        );
        assert!(matches!(
            nurbs_curve(&curve(1e-9)),
            Err(NotMade::Bad(GeomCause::Curve(CurveError::Nurbs(
                NurbsError::Multiplicity {
                    multiplicity: 2,
                    max: 1,
                    ..
                }
            ))))
        ));
    }
}
