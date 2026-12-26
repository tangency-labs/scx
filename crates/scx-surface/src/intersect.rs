// Written for solidcorex. Apache-2.0.
//! Where a line, circle, ellipse, parabola or hyperbola meets a plane, cylinder, cone,
//! sphere or torus (research 63 §4.2, SU6; §4.13, §4.14 and §3.12 have the decisions).
//!
//! **The equation.** The curve is taken into the surface's axes (its frame, z times its
//! sense) as a polynomial in a parameter `u` on `[0, 1]`, in Bernstein form and homogeneous:
//! coordinates `X, Y, Z` over a weight `H`.
//!
//! - A line over its extent `[lo, hi]` is the segment's two ends (`H = 1`), `t = (1 - u) lo +
//!   u hi`.
//! - A conic `C + a cos t X + b sin t Y` is two half turns, each the rational quadratic
//!   `[C - B, A, C + B]` over `[1, 0, 1]` (`A = a X`, `B = b Y`, signs flipped for the second
//!   half): `w = 2u - 1 = tan((t - t0) / 2)`, `t0` zero or `pi`. The halves meet at the
//!   same control point, so an end coefficient is the same bits in both and a sign change at
//!   the seam is seen by exactly one of them.
//! - A parabola `V + F s^2 X + 2 F s Y` over `[lo, hi]` is the polynomial quadratic
//!   `[P(lo), V + A lo hi + B (lo + hi) / 2, P(hi)]` over `[1, 1, 1]` (`A = F X`,
//!   `B = 2 F Y`), `s` affine in `u` as a line's `t`.
//! - A hyperbola `C + a cosh t X + b sinh t Y` over `[lo, hi]` is the rational quadratic
//!   whose control points are the ends and the meeting point of their tangents,
//!   `C + (A cosh m + B sinh m) / cosh w`, over `[1, cosh w, 1]` (`m` the middle and `w`
//!   the half width): `2u - 1 = tanh((t - m) / 2) / tanh(w / 2)`, the conic's map with the
//!   hyperbolic functions.
//!
//! The surface is the zero set of a homogeneous polynomial in the axes' coordinates: plane
//! `Z`; cylinder `X^2 + Y^2 - r^2 H^2`; cone `X^2 + Y^2 - (r H + k Z)^2` (both nappes; the
//! far one is discarded); sphere `X^2 + Y^2 + Z^2 - r^2 H^2`; torus
//! `(X^2 + Y^2 + Z^2 + (R^2 - r^2) H^2)^2 - 4 R^2 H^2 (X^2 + Y^2)`. Substituted, the
//! equation `g(u)` has degree 1, 2 or 4 for a line and 2, 4 or 8 for a conic, the degrees
//! of 63 §4.2 and testkit T2.
//!
//! **The roots.** `scx-algo`'s [`bernstein_roots`] isolates the sign changes of `g` (its
//! crossings) and of the derivative of `g / H^d` (its turning points: `g'` for a line,
//! `H g' - d H' g` for a conic), each certified by a sign change and refined to rounding.
//! Nothing samples a grid: where neither changes sign there is no root, and an empty answer
//! is final (04, research 68).
//!
//! **Tangency at the tolerance.** The roots, the turning points and the extent's ends are
//! events in `t`; between two neighbours `g` is monotone and keeps one sign. On the plane,
//! cylinder and sphere `g` is a function of the distance, so the curve moves steadily toward
//! or away from the surface there. On the others it is the distance times a factor that
//! changes with the place (the cone's `(rho - R)(rho + R)`), so its turns are not the
//! distance's: between two events the curve may leave `tol` and come back, or come within it
//! and leave. Each stretch is bounded: where it leaves between near events it is parted by a far
//! one, and where it comes near beside a far one and goes again that approach is an event, a turn
//! at its nearest place (module `strays`). An event is near when the curve is within `tol` of the
//! surface there (a root always is, but the cone's far nappe). A run of near events is one
//! stretch within `tol` of the surface:
//!
//! - every event near: the curve lies on the surface, [`CurveSurfaceHit::Overlap`] over
//!   the whole extent;
//! - a run with a turning point: one [`Contact::Tangent`] at its nearest turning point
//!   (an exact double root is a turning point of `g`; a near miss or a pair of crossings
//!   closer than `tol` allows is the same touch at the tolerance);
//! - a run with one root and no turning point: a [`Contact::Crossing`] at the root;
//! - either of those placed at the curve's end where the run holds one, a turn only where
//!   the end is no farther off the surface than the turn (the curve is within `tol` over
//!   the run, so the end stands for it: an arc starting on a plane a hair inside its
//!   circle touches at its start);
//! - a run that is only an end: a crossing at that end (the root lies just past it).
//!
//! **The uv** is the foot of the hit's point on the surface in D13's parameters, with no
//! transcendental function (the arcs' `of_direction`), then wrapped by the surface's periods
//! into `se`; a point whose uv is outside `se` is dropped. An overlap is clipped by `se`
//! into the pieces whose uv is inside it (§4.14): the cuts are where the curve meets the
//! planes, in the surface's axes, that hold `se`'s sides (a side of constant `u` is a
//! plane through the axis; one of constant `v` a plane across it, or the plane's own
//! lines), each piece is kept when its middle's uv is in `se`, and a touch of no length is
//! dropped.
//!
//! **A curve stated to lie on the surface** ([`curve_on_surface`]). The answer is
//! [`intersect_curve`]'s, read as whether every event was near. On a plane, before the
//! roots, the curve's height above it is bounded in closed form; when the bound is within
//! `tol` less an event's rounding, every event would be near and the answer is the clip
//! alone, the same bits with no polynomial isolated.

use core::cell::OnceCell;
use core::f64::consts::{PI, TAU};

use scx_algo::bernstein::{RootLimits, bernstein_roots};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Licence, Proofs, Unproved};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};

use crate::common::Axes;
use crate::error::SurfaceError;
use crate::invert::Inversion;
use crate::nurbs_hits::{Hunt, MidFoot};
use crate::surface::Surface;
use scx_curve::arcs::Arcs;

mod across_axis;
mod cylinder_wall;
mod generator;
pub use generator::screw_outruns_lean;
mod helix_wall;
mod level_wall;
mod meridian;
mod nurbs_curve;
mod path_plane;
pub use path_plane::{MeetBy, PathPlaneError, PathPlaneMeet, PathPoint, path_plane_meets};
mod ruling;
mod screw_wall;
mod strays;
mod upright_wall;

pub(crate) use ruling::ruling_pcurve;

/// How the curve meets the surface at a point.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Contact {
    /// The curve crosses the surface.
    Crossing,
    /// The curve touches the surface within the tolerance: a multiple root, a near miss, or
    /// crossings closer together than the tolerance tells apart.
    Tangent,
}

/// One place where a curve meets a surface.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum CurveSurfaceHit {
    /// An isolated point.
    Point {
        /// The curve's parameter (a conic's angle in radians, inside the curve's extent).
        t: f64,
        /// The surface's parameters (D13), inside the surface's extent.
        uv: Point2,
        /// The curve's point at `t`.
        point: Point3,
        /// Crossing or tangent.
        contact: Contact,
    },
    /// The curve lies on the surface, within the tolerance, over this extent: a piece of
    /// the curve extent whose uv lies in the surface's extent (an analytic curve on an
    /// analytic surface is on it everywhere or at isolated points, so the pieces are where
    /// the curve leaves and re-enters `se`). The whole extent when no part leaves `se`;
    /// on a closed curve a piece across the turn's start runs past `ce.min() + 2 pi`
    /// (63 §4.14). On a NURBS surface each end the certified search gives is proved no
    /// more than a 64th of the tolerance past it from the surface, moved in to where it is, and
    /// the call is undecided where no place of the overlap is; an end read from samples (`Owed::CoincidentRange`) has no such bound.
    Overlap {
        /// The curve parameters.
        t: Extent1d,
    },
}

impl CurveSurfaceHit {
    /// The curve parameter that orders the hits: the point's `t`, an overlap's start.
    fn order_t(&self) -> f64 {
        match self {
            Self::Point { t, .. } => *t,
            Self::Overlap { t } => t.min(),
        }
    }
}

/// Every place where the curve `c` over `ce` meets the surface `s` inside `se`, within
/// `res.zone()` (`tol` below), sorted by `t`, then `u`, then `v` (63 A14).
///
/// A point lies on the curve at its `t` and within `tol` of the surface (a crossing within
/// the rounding of the root); its uv is the surface's foot of that point. A conic's `t` is
/// its angle in radians; a closed extent (`ce` a turn or more) is the one turn from
/// `ce.min()`. The analytic arms are closed forms: they charge `budget` one unit for each
/// polynomial isolated and check `stop` before each piece of the curve.
///
/// `se` is judged within `tol` too: a point past a side of `se` by no more than `tol` is
/// taken onto it (its uv clamped there), and a side the curve runs along within `tol` over
/// the whole extent is not cut at, so the answer does not hang on the rounding of the
/// surface's axes (BO-tilt, 81 §34: a tilted frame lost a crossing and half a line).
///
/// # Errors
///
/// - [`SurfaceError::NurbsIntersection`] (Unsupported) on a procedural surface: not built
///   yet, never an empty answer. A NURBS curve against an analytic surface is answered span
///   by span (`nurbs_curve`, research 77 RY1); any curve on a NURBS surface is searched by
///   certified boxes over its Bézier patches (`nurbs_hits`, research 77 §6.3), a NURBS curve
///   Bézier piece by piece against them (research 80 `BO23g`).
/// - [`SurfaceError::Undecided`] (Unsupported) where a stretch of the curve between two places
///   near a cone, torus, skew revolved line or oblique cylinder is neither proved within the
///   tolerance nor found to leave it, or beside a far one comes to it and is not told to pass it
///   (module `strays`), where a NURBS curve's root near `t` cannot be
///   certified at the resolution, or the patch search cannot decide a box down to it (a ray
///   through a pole, a NURBS curve flatter against the patch than the resolution resolves):
///   never a lost hit or an empty answer.
/// - [`SurfaceError::Exhausted`] when `budget` runs out, [`SurfaceError::Stopped`] when
///   `stop` is set; neither returns a partial answer.
pub fn intersect_curve(
    c: &Curve,
    ce: &Extent1d,
    s: &Surface,
    se: &Extent2d,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<CurveSurfaceHit>, SurfaceError> {
    intersect_curve_apart(c, ce, s, se, res, [false; 2], budget, stop)
}

/// The hits of a circle coaxial with the cone `s`, or a line in a plane through its axis,
/// that stands off it by a gap past `res`, `None` for any other pair or one within `res` (left to
/// the general reading). The gap is measured square to the wall, the difference of the radii at a
/// height times the cosine of the half angle, as two coaxial cones are told apart (D138, PF8382;
/// PF5236 read the difference of the radii): a rim or ruling of one is read against the other by
/// the same gap, so while the cones are two it is not read lying on the other. Such a circle keeps
/// its gap all round and meets the cone nowhere; such a line meets it only where its radius crosses
/// the cone's (a ruling through the shared apex, there), each crossing in closed form.
fn off_coaxial_cone(
    c: &Curve,
    ce: &Extent1d,
    s: &Surface,
    se: &Extent2d,
    res: Resolution,
) -> Option<Vec<CurveSurfaceHit>> {
    let Surface::Cone(n) = s else {
        return None;
    };
    // The height `v` runs along the frame's z turned by the cone's sense (`Axes::new`).
    let (o, z): (Point3, Vec3) = (n.frame().origin(), *n.frame().z() * n.sense().sign());
    let (r, k) = (n.radius().mm(), n.slope());
    let tol = res.zone().mm();
    // A gap of the radii over this stands `res` square to the wall.
    let lean = fmath::hypot(1.0, k);
    match c {
        Curve::Circle(q) => {
            let off = q.frame().origin() - o;
            let size = [q.frame().origin(), o]
                .iter()
                .flat_map(|p| [p.x, p.y, p.z])
                .fold(0.0_f64, |m, x| m.max(x.abs()))
                + q.radius().mm()
                + r;
            let rounding = scx_num::tol::rounding_of_copies(size).mm();
            let h = off.dot(z);
            if z.cross(*q.frame().z()).length() > 1e-12 || (off - z * h).length() > rounding {
                return None;
            }
            let gap = (q.radius().mm() - (r + k * h).abs()).abs();
            (gap > tol * lean + rounding).then(Vec::new)
        }
        Curve::Line(l) => {
            let (a, b) = (l.point(ce.min()), l.point(ce.max()));
            let size = [a, b, o]
                .iter()
                .flat_map(|p| [p.x, p.y, p.z])
                .fold(0.0_f64, |m, x| m.max(x.abs()))
                + r;
            let rounding = scx_num::tol::rounding_of_copies(size).mm();
            let (ha, hb) = ((a - o).dot(z), (b - o).dot(z));
            let (ra, rb) = ((a - o) - z * ha, (b - o) - z * hb);
            // In a plane through the axis: the two radial vectors are parallel (or one is on
            // the axis); `e` the half-plane's direction, the radii signed along it.
            let e = if ra.length() >= rb.length() { ra } else { rb };
            let e = e.normalized()?;
            let e: Vec3 = *e;
            if ra.cross(e).length() > rounding || rb.cross(e).length() > rounding {
                return None;
            }
            let (sa, sb) = (ra.dot(e), rb.dot(e));
            let (ca, cb) = (r + k * ha, r + k * hb);
            // Either nappe: the cone's section in the plane is the two lines `s = +-rc`.
            let within = |sign: f64| {
                (sa - sign * ca).abs() <= tol * lean + rounding
                    && (sb - sign * cb).abs() <= tol * lean + rounding
            };
            if within(1.0) || within(-1.0) {
                return None;
            }
            let mut hits: Vec<CurveSurfaceHit> = Vec::new();
            for sign in [1.0, -1.0] {
                // `sa - sign ca` to `sb - sign cb`, linear in the parameter: its root.
                let (ga, gb) = (sa - sign * ca, sb - sign * cb);
                if ga == gb || ga.signum() == gb.signum() && ga != 0.0 && gb != 0.0 {
                    continue;
                }
                let f = ga / (ga - gb);
                let t = ce.min() + f * (ce.max() - ce.min());
                // Only an end of the line at the cone's apex (a ruling of a coaxial cone
                // through the shared apex) is placed here. Any other crossing, inside the line
                // or at an end on the cone's rim or wall, is left to the general reading,
                // which places it against the face's extent and classifies it.
                let at_end = (l.point(ce.min()).distance(l.point(t)))
                    .min(l.point(ce.max()).distance(l.point(t)))
                    <= tol;
                let at_apex = (r + k * (ha + f * (hb - ha))).abs() <= tol + rounding;
                if !(at_end && at_apex) {
                    return None;
                }
                let point = l.point(t);
                if hits.iter().any(|h| match h {
                    CurveSurfaceHit::Point { point: p, .. } => p.distance(point) <= tol,
                    CurveSurfaceHit::Overlap { .. } => false,
                }) {
                    continue;
                }
                // A crossing off the surface's extent is no hit of it.
                let Inversion::Inside(foot) = n.invert(point, Some(se)) else {
                    continue;
                };
                let uv = foot.at;
                hits.push(CurveSurfaceHit::Point {
                    t,
                    uv,
                    point,
                    contact: Contact::Crossing,
                });
            }
            hits.sort_by(|x, y| x.order_t().total_cmp(&y.order_t()));
            Some(hits)
        }
        _ => None,
    }
}

/// [`intersect_curve`] where the caller knows that an end of the extent (`apart[0]` its
/// start, `apart[1]` its end) is apart from the surface though within `tol` of it: a sphere's
/// pole in the band of a shallow crossing, the sphere crossing the surface beyond the
/// tolerance (PF2882, `scx-boolean`'s `pole_apart`). Such an end never stands for a run's
/// root or turn, as [`classify`] lets an end do (the thin lens): the run's root is its
/// crossing, and a run that is only that end is no hit. Read so for an analytic surface
/// against a conic or line; elsewhere (a NURBS curve, whose run keeps its root beside its
/// end, PF1085, or a procedural surface) the answer is [`intersect_curve`]'s, and the caller
/// drops a hit at the apart end.
///
/// # Errors
///
/// As [`intersect_curve`].
#[expect(
    clippy::too_many_arguments,
    reason = "intersect_curve's arguments and the ends"
)]
pub fn intersect_curve_apart(
    c: &Curve,
    ce: &Extent1d,
    s: &Surface,
    se: &Extent2d,
    res: Resolution,
    apart: [bool; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<CurveSurfaceHit>, SurfaceError> {
    if let Surface::Nurbs(n) = s {
        return crate::nurbs_hits::intersect(c, ce, s, n, se, res, budget, stop);
    }
    if let Some(hits) = off_coaxial_cone(c, ce, s, se, res) {
        return Ok(hits);
    }
    if let Surface::Procedural(q) = s
        && let Some(x) = across_axis::AcrossAxis::of(c, q, res)
    {
        // A NURBS curve across a revolution's axis in a plane through it: its meetings with
        // the generator turned into the plane's two halves (PF2641).
        return x.hits(ce, se, res, budget, stop);
    }
    if let Surface::Procedural(q) = s
        && let Some(m) = meridian::Meridian::of(c, ce, q)
    {
        // A circle centred on a revolution's axis in a plane through it: the generator
        // against the circle's sphere (PF1551).
        return m.hits(c, ce, s, se, res, budget, stop);
    }
    if let Surface::Procedural(q) = s
        && let Some(r) = ruling::Ruling::of(c, ce, q)
    {
        // A line on an end ruling of a screwed line: its stretch there (PF1577).
        stop.check().map_err(|_| SurfaceError::Stopped)?;
        budget.charge(1).map_err(SurfaceError::Exhausted)?;
        return r.hits(ce, se, res);
    }
    if let Surface::Procedural(q) = s
        && let Some(r) = screw_wall::ScrewWall::of(c, ce, q)
    {
        // A line against a screwed line square to or along the axis, in closed form (PF1577).
        stop.check().map_err(|_| SurfaceError::Stopped)?;
        budget.charge(1).map_err(SurfaceError::Exhausted)?;
        return r.hits(ce, se, res);
    }
    if let Surface::Procedural(q) = s
        && let Some(h) = helix_wall::HelixWall::of(c, q)
    {
        // A screw's row of a point against a wall of the same screw of a line square to or
        // along the axis: overlaps or nothing, in closed form (BB2).
        stop.check().map_err(|_| SurfaceError::Stopped)?;
        budget.charge(1).map_err(SurfaceError::Exhausted)?;
        return h.hits(c, ce, se, res);
    }
    if let Surface::Procedural(q) = s
        && let Some(l) = level_wall::LevelWall::of(c, ce, q)
    {
        // A level line or circle against a screw's wall of a level circle: its meets with
        // the one circle of the wall at its height, in closed form (PF1917).
        stop.check().map_err(|_| SurfaceError::Stopped)?;
        budget.charge(1).map_err(SurfaceError::Exhausted)?;
        return l.hits(ce, se, res);
    }
    if let Surface::Procedural(q) = s
        && let Some(w) = upright_wall::UprightWall::of(c, ce, q)
    {
        // A line along a screw's axis against its wall of a circle or ellipse: the conic's
        // points at the line's distance from the axis, turned onto it (PF2053).
        stop.check().map_err(|_| SurfaceError::Stopped)?;
        budget.charge(1).map_err(SurfaceError::Exhausted)?;
        return w.hits(ce, se, res, budget, stop);
    }
    if let Surface::Procedural(q) = s
        && let Some(w) = cylinder_wall::CylinderWall::of(c, q)
    {
        // A circle against a screw's wall of a line along its axis: the circle against the
        // wall's cylinder, placed on the wall (PF1917).
        stop.check().map_err(|_| SurfaceError::Stopped)?;
        budget.charge(1).map_err(SurfaceError::Exhausted)?;
        return w.hits(c, ce, se, res, budget, stop);
    }
    if let Surface::Procedural(q) = s
        && let Some(g) = generator::OnGenerator::of(c, ce, q)
    {
        // A NURBS curve or conic that is a screw sweep's generator at an end of its turn: on
        // its rim, and (a conic) nowhere else on the wall (PF2053).
        stop.check().map_err(|_| SurfaceError::Stopped)?;
        budget.charge(1).map_err(SurfaceError::Exhausted)?;
        return g.hits(ce, se, res);
    }
    let Some(target) = Target::of(s) else {
        return Err(SurfaceError::NurbsIntersection);
    };
    let found = match (c, Path::of(c, ce)) {
        (_, Some(path)) => isolate(c, ce, &path, &target, se, res, apart, budget, stop)?,
        (Curve::Nurbs(n), None) => {
            nurbs_curve::isolate(n, c, ce, s, &target, se, res, budget, stop)?
        }
        (_, None) => return Err(SurfaceError::NurbsIntersection),
    };
    Ok(match found {
        OnSurface::Proved(t) | OnSurface::Isolated(t) => t
            .into_iter()
            .map(|t| CurveSurfaceHit::Overlap { t })
            .collect(),
        OnSurface::Leaves(hits) => hits,
    })
}

/// Whether [`intersect_curve`] reads `s` by its own closed form, not a net: every analytic
/// kind, and a procedural revolution of a line skew to its axis (a one-sheet hyperboloid,
/// BB2). A caller that would read a procedural face through its net ([`crate::read_as`])
/// reads such a face as itself instead: the exact quadric decides a curve lying on it (a
/// ruling) where the net's patch search leaves it undecided.
#[must_use]
pub fn reads_exactly(s: &Surface) -> bool {
    Target::of(s).is_some()
}

/// Whether [`intersect_curve`] reads `s` against the curve `c` over `ce` by a closed form,
/// not a net: [`reads_exactly`], or a circle centred on the axis of a NURBS generator's
/// revolution in a plane through it, read as the generator against the circle's sphere (the
/// meridian reduction, PF1551), or a line on an end ruling of a screw sweep of a line square
/// to or along its axis (a body edge on its screw prism's wall, PF1577), or a line along or
/// square to a screw's axis against the sweep of a line square to it, or a line not along the
/// axis against the sweep of a line along it (PF1577), or a screw's row of a point against
/// a wall of the same screw of a line square to or along its axis (BB2), or a line square to a
/// screw's axis or a circle in a plane square to it against the screw's sweep of a circle
/// square to the axis, or a circle not about the axis against a screw's sweep of a line along
/// it (PF1917), or a NURBS curve or conic that is a screw sweep's generator at an end of its
/// turn, or a line along a screw's axis against its sweep of a circle or ellipse (PF2053), or a
/// NURBS curve in a plane through a revolution's axis running across it, the revolution
/// reaching the axis at a pole (`across_axis`, PF2641), or a circle in such a plane centred
/// off the axis that the generator, turned into its half, is proved an arc of within `res`
/// (`across_axis`, PF3573). A caller that would read a procedural face through its net reads
/// such a face as itself for that curve, at `res`: the resolution it then passes to
/// [`intersect_curve`].
#[must_use]
pub fn reads_exactly_along(c: &Curve, ce: &Extent1d, s: &Surface, res: Resolution) -> bool {
    reads_exactly(s)
        || matches!(s, Surface::Procedural(q) if meridian::Meridian::of(c, ce, q).is_some()
            || across_axis::AcrossAxis::of(c, q, res).is_some()
            || ruling::Ruling::of(c, ce, q).is_some()
            || screw_wall::ScrewWall::of(c, ce, q).is_some()
            || helix_wall::HelixWall::of(c, q).is_some()
            || level_wall::LevelWall::of(c, ce, q).is_some()
            || cylinder_wall::CylinderWall::of(c, q).is_some()
            || upright_wall::UprightWall::of(c, ce, q).is_some()
            || generator::OnGenerator::of(c, ce, q).is_some())
}

/// What places a crossing [`intersect_curve`] solved in closed form (a line or conic against a
/// plane, cylinder, cone, sphere or torus): the sine of the curve's angle to the surface there
/// and the length the rounding of the surface's equation is read against (PF3793).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ClosedCrossing {
    /// The sine of the curve's angle to the surface at the crossing, `|grad f . d| / (|grad f|
    /// |d|)`: a point off the surface by `h` is off the crossing by `h / sine` along the curve.
    pub sine: f64,
    /// The size of the surface equation's terms at the point over its gradient, in mm (zero
    /// for a plane, whose equation is the point's own height): the equation's rounding, a few
    /// ulps of its terms, moves the root by as many ulps of this off the surface.
    pub terms: f64,
}

/// The crossing of the curve `c` (over `ce`) at `t` with `s` as [`intersect_curve`] solves it in
/// closed form, read for its error (PF3793): its root is polished by Newton steps on the
/// surface's equation `f` at the curve's point while `|f|` falls, so the solved point stands off
/// the surface by the rounding of the point in the surface's axes and of `f` there (a few
/// ulps of the coordinates and of [`ClosedCrossing::terms`]), and the exact crossing within that
/// over [`ClosedCrossing::sine`] along the curve. `None` for any other pair (a NURBS curve, a
/// NURBS or procedural surface), or where the curve runs along the surface at `t`: a touch,
/// with no crossing to place.
#[must_use]
pub fn closed_crossing(c: &Curve, ce: &Extent1d, s: &Surface, t: f64) -> Option<ClosedCrossing> {
    if !matches!(
        s,
        Surface::Plane(_)
            | Surface::Cylinder(_)
            | Surface::Cone(_)
            | Surface::Sphere(_)
            | Surface::Torus(_)
    ) {
        return None;
    }
    let target = Target::of(s)?;
    let path = Path::of(c, ce)?;
    let (l, d) = path.local(&target, t);
    let (_, grad) = target.implicit(l);
    let norm = |v: [f64; 3]| fmath::hypot(fmath::hypot(v[0], v[1]), v[2]);
    let (g, speed) = (norm(grad), norm(d));
    let slope = (grad[0] * d[0] + grad[1] * d[1] + grad[2] * d[2]).abs();
    let sine = slope / (g * speed);
    let terms = target.equation_terms(l) / g;
    (sine > 0.0 && sine.is_finite() && terms.is_finite()).then_some(ClosedCrossing { sine, terms })
}

/// [`intersect_curve`] on a NURBS surface, answering a curve the pin's coincidence check
/// reads as lying on the surface by the stretches of it that do, as the pin's
/// `coincident_drop` does, where [`intersect_curve`] leaves it [`SurfaceError::Undecided`]. The
/// flag is true where the answer is such stretches: Sampled (a short stretch off the surface
/// between stations is not seen), owing
/// [`Owed::CoincidentRange`](scx_num::cert::Owed::CoincidentRange) (80 `BO23m`). Any other
/// surface is [`intersect_curve`]'s, flag false.
///
/// # Errors
///
/// As [`intersect_curve`].
pub fn intersect_curve_ranged(
    c: &Curve,
    ce: &Extent1d,
    s: &Surface,
    se: &Extent2d,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<CurveSurfaceHit>, bool), SurfaceError> {
    intersect_curve_ranged_under(Proofs::Prove, c, ce, s, se, res, budget, stop)
}

/// [`intersect_curve_ranged`], the meetings that break a curve lying on the surface into its
/// stretches asked under the caller's `proofs` ([`Curve::meetings_under`], row PF4388).
///
/// # Errors
///
/// As [`intersect_curve_ranged`].
#[allow(clippy::too_many_arguments)]
pub fn intersect_curve_ranged_under(
    proofs: Proofs,
    c: &Curve,
    ce: &Extent1d,
    s: &Surface,
    se: &Extent2d,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<CurveSurfaceHit>, bool), SurfaceError> {
    if let Surface::Nurbs(n) = s {
        let (mid, hunt) = (MidFoot::Certified, Hunt::Certified);
        return crate::nurbs_hits::intersect_ranged(
            c, ce, s, n, se, res, mid, hunt, proofs, budget, stop,
        );
    }
    intersect_curve(c, ce, s, se, res, budget, stop).map(|hits| (hits, false))
}

/// [`intersect_curve_ranged`] in the sampled arm of the decision site
/// [`Owed::CoincidenceCheck`](scx_num::cert::Owed::CoincidenceCheck) (research 105; the
/// licence is the arm's): on a NURBS surface the coincidence check drops the curve's middle
/// to the surface as the pin's `Surface::simple_coincidence_checker` does, by its global point
/// solve (seeds and Newton, [`Surface::invert_sampled`]), not by the certified search. Whether
/// the curve is read as lying on the surface, and so whether it is answered by its stretches
/// or searched, is then sampled. Everything else is [`intersect_curve_ranged`]'s.
///
/// # Errors
///
/// As [`intersect_curve_ranged`].
#[allow(clippy::too_many_arguments)]
pub fn intersect_curve_ranged_sampled(
    licence: &Licence<'_>,
    c: &Curve,
    ce: &Extent1d,
    s: &Surface,
    se: &Extent2d,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Unproved<(Vec<CurveSurfaceHit>, bool)>, SurfaceError> {
    let found = if let Surface::Nurbs(n) = s {
        let (mid, hunt) = (MidFoot::Sampled(licence), Hunt::Certified);
        crate::nurbs_hits::intersect_ranged(
            c,
            ce,
            s,
            n,
            se,
            res,
            mid,
            hunt,
            Proofs::Prove,
            budget,
            stop,
        )?
    } else {
        intersect_curve(c, ce, s, se, res, budget, stop).map(|hits| (hits, false))?
    };
    Ok(licence.unproved(found))
}

/// [`intersect_curve_ranged_sampled`] whose search, too, is in the sampled arm of the decision
/// site [`Owed::CurveSurfaceSeeds`](scx_num::cert::Owed::CurveSurfaceSeeds) (row PF3756;
/// `seeds` is that arm's licence, `coincidence` the coincidence check's): on a NURBS surface a
/// curve that is not a line and that the check does not read as lying on the surface is met
/// as the pin's `Surface::global_curve_intersect` meets it, by seeds from the surface's
/// patches and the curve's pieces whose boxes meet and Newton from each (`CsiGlobalSolver`,
/// `SmCSIGlobalSolver::LocalSolve`), not by the certified search. A meeting no seed's Newton
/// reaches is missed, and crossings and touches are told apart by the curve's side at sampled
/// points. Everything else is [`intersect_curve_ranged_sampled`]'s.
///
/// # Errors
///
/// As [`intersect_curve_ranged`].
#[allow(clippy::too_many_arguments)]
pub fn intersect_curve_ranged_seeded(
    coincidence: &Licence<'_>,
    seeds: &Licence<'_>,
    c: &Curve,
    ce: &Extent1d,
    s: &Surface,
    se: &Extent2d,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Unproved<(Vec<CurveSurfaceHit>, bool)>, SurfaceError> {
    let found = if let Surface::Nurbs(n) = s {
        let (mid, hunt) = (MidFoot::Sampled(coincidence), Hunt::Seeded(seeds));
        crate::nurbs_hits::intersect_ranged(
            c,
            ce,
            s,
            n,
            se,
            res,
            mid,
            hunt,
            Proofs::Prove,
            budget,
            stop,
        )?
    } else {
        intersect_curve(c, ce, s, se, res, budget, stop).map(|hits| (hits, false))?
    };
    Ok(seeds.unproved(found))
}

/// [`intersect_curve_ranged_under`] in the sampled arm of a decision site whose one licence
/// covers both steps of the pin's `Surface::global_curve_intersect` (row PF4388, a patch's side
/// against the other patch as the pin's `find_boundary_start_points_under` meets its iso
/// boundary curves, `Owed::RimSidesSeeded`): on a NURBS surface the coincidence check's middle
/// foot and the meetings both by the pin's seeds and Newton, as [`intersect_curve_seeded`]
/// takes them, with the meetings that break a curve lying on the surface into its stretches
/// asked under `proofs`. Every other surface is [`intersect_curve`]'s. Nothing here is proved:
/// a meeting no seed's Newton reaches is missed.
///
/// # Errors
///
/// As [`intersect_curve_ranged`].
#[allow(clippy::too_many_arguments)]
pub fn intersect_curve_ranged_seeded_under(
    licence: &Licence<'_>,
    proofs: Proofs,
    c: &Curve,
    ce: &Extent1d,
    s: &Surface,
    se: &Extent2d,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Unproved<(Vec<CurveSurfaceHit>, bool)>, SurfaceError> {
    let found = if let Surface::Nurbs(n) = s {
        let (mid, hunt) = (MidFoot::Sampled(licence), Hunt::Seeded(licence));
        crate::nurbs_hits::intersect_ranged(c, ce, s, n, se, res, mid, hunt, proofs, budget, stop)?
    } else {
        intersect_curve(c, ce, s, se, res, budget, stop).map(|hits| (hits, false))?
    };
    Ok(licence.unproved(found))
}

/// [`intersect_curve`] in the sampled arm of a decision site whose one licence covers both
/// steps of the pin's `Surface::global_curve_intersect` (row PF3833, a stepped mitre's rail
/// meeting a round, `Owed::StepRailMeet`): on a NURBS surface the coincidence check's middle
/// foot and the meetings both by the pin's seeds and Newton, as
/// [`intersect_curve_ranged_seeded`] takes them under its two licences; a curve the check reads
/// as lying on the surface is answered by the stretches that do (overlaps). Every other
/// surface is [`intersect_curve`]'s. Nothing here is proved: a meeting no seed's Newton reaches
/// is missed.
///
/// # Errors
///
/// As [`intersect_curve_ranged`].
#[allow(clippy::too_many_arguments)]
pub fn intersect_curve_seeded(
    licence: &Licence<'_>,
    c: &Curve,
    ce: &Extent1d,
    s: &Surface,
    se: &Extent2d,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Unproved<Vec<CurveSurfaceHit>>, SurfaceError> {
    let found = if let Surface::Nurbs(n) = s {
        let (mid, hunt) = (MidFoot::Sampled(licence), Hunt::Seeded(licence));
        crate::nurbs_hits::intersect_ranged(
            c,
            ce,
            s,
            n,
            se,
            res,
            mid,
            hunt,
            Proofs::Prove,
            budget,
            stop,
        )?
        .0
    } else {
        intersect_curve(c, ce, s, se, res, budget, stop)?
    };
    Ok(licence.unproved(found))
}

/// [`intersect_curve`] of a line in the sampled arm of the decision site
/// [`Owed::PointClass`](scx_num::cert::Owed::PointClass) (row PF3769; the licence is the
/// arm's): on a NURBS surface the line's meetings as the pin's ray fire finds them, its tree
/// walk by the line's box test and a local f64 solve in each patch kept (`nurbs_ray`), not the
/// certified box search; a crossing Newton does not converge to is not seen. Every other
/// surface, and a curve that is not a line, is [`intersect_curve`]'s. The hits are the arm's
/// own reading, which it hands on only through its [`Unproved`] answer: no Prove code can call
/// this without the licence.
///
/// # Errors
///
/// As [`intersect_curve`]; on a NURBS surface only [`SurfaceError::Exhausted`] and
/// [`SurfaceError::Stopped`].
#[allow(clippy::too_many_arguments)]
pub fn intersect_line_sampled(
    licence: &Licence<'_>,
    c: &Curve,
    ce: &Extent1d,
    s: &Surface,
    se: &Extent2d,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<CurveSurfaceHit>, SurfaceError> {
    if let (Surface::Nurbs(n), Curve::Line(line)) = (s, c) {
        let dir = line.direction();
        let speed = dir.length();
        if speed > 0.0 && speed.is_finite() {
            let d = dir / speed;
            let o = line.point(ce.min());
            let len = (ce.max() - ce.min()) * speed;
            let tol = res.zone().mm();
            let hits =
                crate::nurbs_ray::ray_hits_sampled(licence, n, o, d, len, se, tol, budget, stop)?
                    .into_iter()
                    .map(|h| match h {
                        CurveSurfaceHit::Point {
                            t,
                            uv,
                            point,
                            contact,
                        } => CurveSurfaceHit::Point {
                            t: ce.min() + t / speed,
                            uv,
                            point,
                            contact,
                        },
                        overlap @ CurveSurfaceHit::Overlap { .. } => overlap,
                    })
                    .collect();
            return Ok(hits);
        }
    }
    intersect_curve(c, ce, s, se, res, budget, stop)
}

/// Every run where `c` over `ce` comes within `reach` of the NURBS surface `s` in `se`, as
/// [`intersect_curve`] at the tolerance `reach` reports them (crossings, a turning run's
/// [`Contact::Tangent`] at its least distance, an overlap's range), with the search's boxes cut
/// down to `res`'s zone, not only to `reach`, before one is undecided: a band much wider than
/// the resolution (a ray's aperture about a face, research 88 PT400) is decided as finely as
/// the resolution decides a crossing.
///
/// # Errors
///
/// [`SurfaceError::NurbsIntersection`] where `s` is not a NURBS surface or `reach` is not
/// finite and positive; otherwise as [`intersect_curve`] on a NURBS surface.
#[allow(clippy::too_many_arguments)]
pub fn curve_within_nurbs(
    c: &Curve,
    ce: &Extent1d,
    s: &Surface,
    se: &Extent2d,
    reach: Length,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<CurveSurfaceHit>, SurfaceError> {
    let Surface::Nurbs(n) = s else {
        return Err(SurfaceError::NurbsIntersection);
    };
    let tol = reach.mm();
    if !(tol.is_finite() && tol > 0.0) {
        return Err(SurfaceError::NurbsIntersection);
    }
    crate::nurbs_hits::intersect_fine(c, ce, s, n, se, tol, res.zone().mm(), budget, stop)
}

/// What [`curve_on_surface`] found of a curve stated to lie on a surface.
#[derive(Clone, Debug, PartialEq)]
pub enum OnSurface {
    /// The curve lies on the surface, proved by a closed-form bound on its distance with no
    /// root isolated: the overlap's pieces in `se`, those of [`intersect_curve`]'s
    /// [`CurveSurfaceHit::Overlap`] answer to the bit.
    Proved(Vec<Extent1d>),
    /// No bound proved it (or none is had for this surface), and every event
    /// [`intersect_curve`] isolates is near: its overlap's pieces in `se`, as it gives them.
    Isolated(Vec<Extent1d>),
    /// The curve leaves the surface: [`intersect_curve`]'s answer, isolated points only.
    Leaves(Vec<CurveSurfaceHit>),
}

/// [`intersect_curve`] for a curve stated to lie on the surface: the same answer, read as
/// whether it lies there, with the roots skipped where a closed-form bound proves it.
///
/// On a plane the curve's signed height in the plane's axes is affine in a line's `t`,
/// `gamma + alpha cos t + beta sin t` on a conic, quadratic in a parabola's `t` and
/// `gamma + alpha cosh t + beta sinh t` on a hyperbola, so a bound on its size over `ce`
/// is a few products (`|gamma| + hypot(alpha, beta)` for a conic). When the bound is within
/// `tol` less the rounding of an event's distance (a few ulps of the coordinates' size),
/// every event [`intersect_curve`] could isolate is near, so its answer is the overlap's
/// clip, returned as [`OnSurface::Proved`] for one unit of `budget` and no polynomial
/// isolated. Otherwise, and on every other surface (whose isolation is itself a closed
/// form of two units a piece, which no bound tried here undercuts), it is
/// [`intersect_curve`] itself: [`OnSurface::Isolated`] when every event is near, else
/// [`OnSurface::Leaves`].
///
/// # Errors
///
/// As [`intersect_curve`].
pub fn curve_on_surface(
    c: &Curve,
    ce: &Extent1d,
    s: &Surface,
    se: &Extent2d,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<OnSurface, SurfaceError> {
    if let Surface::Nurbs(n) = s {
        let hits = crate::nurbs_hits::intersect(c, ce, s, n, se, res, budget, stop)?;
        let overlaps: Option<Vec<Extent1d>> = hits
            .iter()
            .map(|h| match h {
                CurveSurfaceHit::Overlap { t } => Some(*t),
                CurveSurfaceHit::Point { .. } => None,
            })
            .collect();
        return Ok(match overlaps {
            Some(t) if !t.is_empty() => OnSurface::Isolated(t),
            _ => OnSurface::Leaves(hits),
        });
    }
    if let Surface::Procedural(q) = s
        && let Some(x) = across_axis::AcrossAxis::of(c, q, res)
    {
        let hits = x.hits(ce, se, res, budget, stop)?;
        let overlaps: Option<Vec<Extent1d>> = hits
            .iter()
            .map(|h| match h {
                CurveSurfaceHit::Overlap { t } => Some(*t),
                CurveSurfaceHit::Point { .. } => None,
            })
            .collect();
        return Ok(match overlaps {
            Some(t) if !t.is_empty() => OnSurface::Proved(t),
            _ => OnSurface::Leaves(hits),
        });
    }
    if let Surface::Procedural(q) = s
        && let Some(r) = ruling::Ruling::of(c, ce, q)
    {
        stop.check().map_err(|_| SurfaceError::Stopped)?;
        budget.charge(1).map_err(SurfaceError::Exhausted)?;
        let hits = r.hits(ce, se, res)?;
        return Ok(match hits.as_slice() {
            [CurveSurfaceHit::Overlap { t }] => OnSurface::Proved(vec![*t]),
            _ => OnSurface::Leaves(hits),
        });
    }
    if let Surface::Procedural(q) = s
        && let Some(r) = screw_wall::ScrewWall::of(c, ce, q)
    {
        stop.check().map_err(|_| SurfaceError::Stopped)?;
        budget.charge(1).map_err(SurfaceError::Exhausted)?;
        return Ok(OnSurface::Leaves(r.hits(ce, se, res)?));
    }
    if let Surface::Procedural(q) = s
        && let Some(g) = generator::OnGenerator::of(c, ce, q)
    {
        stop.check().map_err(|_| SurfaceError::Stopped)?;
        budget.charge(1).map_err(SurfaceError::Exhausted)?;
        let hits = g.hits(ce, se, res)?;
        let overlaps: Option<Vec<Extent1d>> = hits
            .iter()
            .map(|h| match h {
                CurveSurfaceHit::Overlap { t } => Some(*t),
                CurveSurfaceHit::Point { .. } => None,
            })
            .collect();
        return Ok(match overlaps {
            Some(t) if !t.is_empty() => OnSurface::Proved(t),
            _ => OnSurface::Leaves(hits),
        });
    }
    if let Surface::Procedural(q) = s
        && let Some(h) = helix_wall::HelixWall::of(c, q)
    {
        stop.check().map_err(|_| SurfaceError::Stopped)?;
        budget.charge(1).map_err(SurfaceError::Exhausted)?;
        let hits = h.hits(c, ce, se, res)?;
        let overlaps: Option<Vec<Extent1d>> = hits
            .iter()
            .map(|h| match h {
                CurveSurfaceHit::Overlap { t } => Some(*t),
                CurveSurfaceHit::Point { .. } => None,
            })
            .collect();
        return Ok(match overlaps {
            Some(t) if !t.is_empty() => OnSurface::Proved(t),
            _ => OnSurface::Leaves(hits),
        });
    }
    let Some(target) = Target::of(s) else {
        return Err(SurfaceError::NurbsIntersection);
    };
    let Some(path) = Path::of(c, ce) else {
        let Curve::Nurbs(n) = c else {
            return Err(SurfaceError::NurbsIntersection);
        };
        if let Some((height, rounding)) = nurbs_curve::plane_height(n, ce, &target) {
            stop.check().map_err(|_| SurfaceError::Stopped)?;
            budget.charge(1).map_err(SurfaceError::Exhausted)?;
            if height <= res.zone().mm() - rounding {
                return Ok(OnSurface::Proved(nurbs_curve::clip_whole(
                    c,
                    n,
                    ce,
                    &target,
                    se,
                    res.zone().mm(),
                )?));
            }
        }
        return nurbs_curve::isolate(n, c, ce, s, &target, se, res, budget, stop);
    };
    if let Some(height) = path.plane_height(&target) {
        stop.check().map_err(|_| SurfaceError::Stopped)?;
        budget.charge(1).map_err(SurfaceError::Exhausted)?;
        if height <= res.zone().mm() - path.rounding(&target) {
            return Ok(OnSurface::Proved(path.clip(
                c,
                &target,
                se,
                res.zone().mm(),
            )?));
        }
    }
    isolate(c, ce, &path, &target, se, res, [false; 2], budget, stop)
}

/// The roots and turning points of the equation along the curve, unsorted: every event of a run
/// but the extent's ends.
#[inline]
fn inner_events(
    c: &Curve,
    path: &Path,
    target: &Target,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
    events: &mut Vec<Event>,
) -> Result<(), SurfaceError> {
    for piece in path.pieces(target) {
        stop.check().map_err(|_| SurfaceError::Stopped)?;
        let g = target.equation(&piece);
        let dg = piece.turns(&g);
        budget.charge(2).map_err(SurfaceError::Exhausted)?;
        let roots = bernstein_roots(g.coefficients(), 0.0, 1.0, RootLimits::DEFAULT);
        let turns = bernstein_roots(dg.coefficients(), 0.0, 1.0, RootLimits::DEFAULT);
        for (places, kind) in [(roots.places, Kind::Root), (turns.places, Kind::Turn)] {
            for u in places {
                let t = piece.map.t(u);
                let t = if kind == Kind::Root {
                    path.polish(target, t)
                } else {
                    t
                };
                if let Some(t) = path.place(t) {
                    events.push(Event::new(c, target, t, kind, tol));
                }
            }
        }
    }
    Ok(())
}

/// [`intersect_curve`]'s events and their reading, after the curve and surface are taken.
#[expect(
    clippy::too_many_arguments,
    reason = "intersect_curve's arguments, taken"
)]
fn isolate(
    c: &Curve,
    ce: &Extent1d,
    path: &Path,
    target: &Target,
    se: &Extent2d,
    res: Resolution,
    apart: [bool; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<OnSurface, SurfaceError> {
    let tol = res.zone().mm();
    let mut events = Vec::with_capacity(16);
    inner_events(c, path, target, tol, budget, stop, &mut events)?;
    let (ends, kind) = if path.closed {
        let lo = ce.min();
        ([lo, lo + PI], Kind::Probe)
    } else {
        ([ce.min(), ce.max()], Kind::End)
    };
    // An end the caller knows to be apart from the surface stands for no run's root or turn
    // ([`intersect_curve_apart`]). It is a probe: the curve is still read up to it, so a crossing the
    // equation lost beside it is not passed over. A closed curve has no ends.
    let dropped = kind == Kind::End && apart.contains(&true);
    for (t, apart) in ends.into_iter().zip(apart) {
        if !(apart && kind == Kind::End) {
            events.push(Event::new(c, target, t, kind, tol));
        } else if !target.by_distance() {
            events.push(Event::new(c, target, t, Kind::Probe, tol));
        }
    }
    in_order(&mut events);
    if !target.by_distance() {
        let pace = || {
            Some(strays::Pace {
                speed: path.speed(),
                rounding: path.rounding(target),
            })
        };
        // One answer for the whole curve, worked out at the first stretch that asks.
        let whole = OnceCell::new();
        let over = if path.closed {
            [ce.min(), ce.min() + TAU]
        } else {
            [ce.min(), ce.max()]
        };
        let motion = strays::Motion {
            over,
            pace: &pace,
            bends: &|_| Some(*whole.get_or_init(|| path.bends(target))),
        };
        strays::part_strays(
            c,
            target,
            &mut events,
            path.closed.then_some(TAU),
            &motion,
            || strays::Strip::all(path, target),
            tol,
            budget,
            stop,
        )?;
    }
    // With an end dropped as apart the curve is not on the surface there, so the events
    // left being all near (or none at all) is no overlap: the runs' roots and turns are
    // the hits, and with no event there is none (PF2882 review).
    if dropped && events.is_empty() {
        return Ok(OnSurface::Leaves(Vec::new()));
    }
    if !dropped && events.iter().all(|e| e.near) {
        return Ok(OnSurface::Isolated(path.clip(c, target, se, tol)?));
    }
    // A closed curve's events are a cycle: start after a far one, so no run is cut in two.
    if path.closed
        && let Some(i) = events.iter().position(|e| !e.near)
    {
        events.rotate_left(i + 1);
    }
    // A line against a plane: `g` is linear in `t` ([`classify`]).
    let linear = matches!(c, Curve::Line(_)) && matches!(target.shape, Shape::Plane);
    let mut hits = Vec::new();
    for run in events.split(|e| !e.near) {
        if let Some((t, contact)) = classify(run, linear) {
            let pole = target.pole_beside(
                c,
                run,
                (t, contact),
                &Beside {
                    placed: &|t| path.placed(target, t),
                    place: &|t| path.place(t),
                    period: path.closed.then_some(TAU),
                    // An arc leaves its chord by no more than this, and the place is convex.
                    stays: &|a, b| {
                        let off = crate::nurbs_invert::up(
                            path.bends(target).turn * (b - a) * (b - a) / 8.0,
                        );
                        [a, b]
                            .iter()
                            .all(|&t| target.at_pole(path.placed(target, t), off, tol))
                    },
                },
                tol,
            );
            let read = pole_first(pole, t, |t| {
                target
                    .uv_near(c.point(t), &|| path.placed(target, t), se, tol, tol)
                    .map_err(|Unresolved| SurfaceError::Undecided { t })
            })?;
            if let Some((t, uv)) = read {
                hits.push(CurveSurfaceHit::Point {
                    t,
                    uv,
                    point: c.point(t),
                    contact,
                });
            }
        }
    }
    hits.sort_by(|a, b| {
        let key = |h: &CurveSurfaceHit| match h {
            CurveSurfaceHit::Point { uv, .. } => (uv.x, uv.y),
            CurveSurfaceHit::Overlap { .. } => (f64::NEG_INFINITY, f64::NEG_INFINITY),
        };
        let (ka, kb) = (key(a), key(b));
        a.order_t()
            .total_cmp(&b.order_t())
            .then(ka.0.total_cmp(&kb.0))
            .then(ka.1.total_cmp(&kb.1))
    });
    Ok(OnSurface::Leaves(hits))
}

/// Sorts the events by `t` and drops a second one of a kind at the same place.
#[inline]
fn in_order(events: &mut Vec<Event>) {
    events.sort_by(|a, b| a.t.total_cmp(&b.t).then(a.kind.cmp(&b.kind)));
    events.dedup_by(|b, a| {
        a.kind == b.kind && (b.t - a.t).abs() <= 8.0 * f64::EPSILON * a.t.abs().max(1.0)
    });
}

/// The hit a run of near events stands for: the nearest turning point as a tangent, else
/// the one root as a crossing (the middle one, should rounding leave more), else a lone
/// end as a crossing. One root is placed at the run's end of the curve if it holds one,
/// a turn where that end is no farther off the surface than the turn.
///
/// The end is preferred because a curved `g` can bend away inside a run: an arc that starts
/// a hair inside a plane's circle meets it at its start, and its root or turn a little on is
/// an artefact of the bend. Where `linear` (a line against a plane), `g` is linear in `t`,
/// so it cannot bend: its one root is the exact crossing, and the run is only the stretch
/// where the line stays within the tolerance, `tol / sin(angle)` long either side of it. The
/// end at the run's edge is then that far from the crossing, not a better place for it (a
/// box edge turned 6e-6 rad from a face's plane crosses it 1.19 mm from its end, PF942),
/// so the root stands. The end itself, within the tolerance, is the vertex tests' to place.
fn classify(run: &[Event], linear: bool) -> Option<(f64, Contact)> {
    // The curve is within the tolerance over the whole run (its events are all near, and
    // between two the distance is bounded: module `strays`), so a run holding the curve's end may touch at that end:
    // an arc that starts on a plane a hair inside its circle touches it at its start, not
    // at the turn or crossing a little further on (case 20390-edge-notches, the pin's
    // `Ellipse::intersect_with_line`; the depth rule, research 04 SS4 thin lens). A touch
    // stays at its turn where the end stands farther off the surface than the turn does: a
    // line grazing a small sphere whose end is only just within the tolerance.
    let end = run.iter().find(|e| e.kind == Kind::End);
    let nearest_turn = run
        .iter()
        .filter(|e| e.kind == Kind::Turn)
        .min_by(|a, b| a.distance.total_cmp(&b.distance));
    if let Some(e) = nearest_turn {
        let at = end.filter(|x| x.distance <= e.distance).unwrap_or(e);
        return Some((at.t, Contact::Tangent));
    }
    let roots: Vec<&Event> = run.iter().filter(|e| e.kind == Kind::Root).collect();
    match roots.len() {
        0 => run
            .iter()
            .find(|e| e.kind == Kind::End)
            .map(|e| (e.t, Contact::Crossing)),
        1 if linear => roots.first().map(|e| (e.t, Contact::Crossing)),
        1 => end
            .or_else(|| roots.first().copied())
            .map(|e| (e.t, Contact::Crossing)),
        n => roots.get(n / 2).map(|e| (e.t, Contact::Tangent)),
    }
}

/// What [`Target::pole_beside`] asks of the curve.
struct Beside<'a> {
    /// Its point in the axes with its error.
    placed: &'a dyn Fn(f64) -> ([f64; 3], [f64; 3]),
    /// A parameter in its extent.
    place: &'a dyn Fn(f64) -> Option<f64>,
    /// A closed curve's.
    period: Option<f64>,
    /// Whether all of it between two parameters is proved [`Target::at_pole`].
    stays: &'a dyn Fn(f64, f64) -> bool,
}

/// The uv of a touch read at `t`, or at a horn torus's pole the curve goes through beside it
/// ([`Target::pole_beside`]): there where the pole is on the patch, else where it was read. An
/// undecided pole is no answer of its own, but "none" beside it is not either.
fn pole_first(
    pole: Option<f64>,
    t: f64,
    ask: impl Fn(f64) -> Result<Option<Point2>, SurfaceError>,
) -> Result<Option<(f64, Point2)>, SurfaceError> {
    let mut open = None;
    if let Some(at) = pole {
        match ask(at) {
            Ok(Some(uv)) => return Ok(Some((at, uv))),
            Ok(None) => {}
            Err(e @ SurfaceError::Undecided { .. }) => open = Some(e),
            Err(e) => return Err(e),
        }
    }
    match (ask(t)?, open) {
        (Some(uv), _) => Ok(Some((t, uv))),
        (None, Some(e)) => Err(e),
        (None, None) => Ok(None),
    }
}

/// What an event is. The order breaks ties in `t`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Kind {
    /// A root of `g`.
    Root,
    /// A turning point of `g` along the curve.
    Turn,
    /// An end of the extent.
    End,
    /// A closed curve's probe, an end known to be apart from the surface, or a place found far between
    /// two near events: breaks a run where it is far, stands for nothing.
    Probe,
}

/// A place on the curve where something may happen.
#[derive(Clone, Copy, Debug)]
struct Event {
    t: f64,
    kind: Kind,
    /// The curve point's distance from the surface.
    distance: f64,
    /// Within `tol` of the surface (a root on the surface's own sheet always is).
    near: bool,
}

impl Event {
    fn new(c: &Curve, target: &Target, t: f64, kind: Kind, tol: f64) -> Self {
        let l = target.axes.local(c.point(t));
        let distance = target.distance(l);
        let near = distance <= tol || (kind == Kind::Root && target.on_sheet(l));
        Self {
            t,
            kind,
            distance,
            near,
        }
    }
}

// ---------------------------------------------------------------- the curve

/// How a piece's `u` gives the curve's `t`.
#[derive(Clone, Copy, Debug)]
enum Map {
    /// `t = (1 - u) lo + u hi`.
    Segment { lo: f64, hi: f64 },
    /// `t = t0 + 2 atan(2u - 1)`.
    Half { t0: f64 },
    /// `t = m + 2 atanh(k (2u - 1))`, `k = tanh(w / 2)`, `m` and `w` the middle and half
    /// width of `[lo, hi]`; the ends are `lo` and `hi` to the bit. Kept as `k` and
    /// `c = 1 - k = 2 / (1 + e^w)`, so `1 +- k (2u - 1)` are sums of positive terms,
    /// `c + 2 k u` and `c + 2 k (1 - u)`, with no cancellation however near one `k` is.
    Hyper { lo: f64, hi: f64, k: f64, c: f64 },
}

impl Map {
    fn t(self, u: f64) -> f64 {
        match self {
            Self::Segment { lo, hi } => (1.0 - u) * lo + u * hi,
            Self::Half { t0 } => t0 + 2.0 * fmath::atan(2.0 * u - 1.0),
            // 2 atanh x = ln((1 + x) / (1 - x)), to a few ulps of `t`'s size; the root's
            // polish on the curve's own point refines it.
            Self::Hyper { lo, hi, k, c } => match u {
                0.0 => lo,
                1.0 => hi,
                _ => {
                    let r = (c + 2.0 * k * u) / (c + 2.0 * k * (1.0 - u));
                    (0.5 * (lo + hi) + fmath::ln(r)).clamp(lo, hi)
                }
            },
        }
    }
}

impl Map {
    /// The `u` of `t`: [`Map::t`] turned round.
    fn u(self, t: f64) -> f64 {
        match self {
            Self::Segment { lo, hi } => (t - lo) / (hi - lo),
            Self::Half { t0 } => 0.5 + 0.5 * fmath::tan(0.5 * (t - t0)),
            Self::Hyper { lo, hi, k, .. } => {
                0.5 + 0.5 * fmath::tanh(0.5 * (t - 0.5 * (lo + hi))) / k
            }
        }
    }
}

/// A piece of the curve in the surface's axes: Bernstein coordinates over `[0, 1]` and
/// their weight.
#[derive(Clone, Copy, Debug)]
struct Piece {
    x: Bern,
    y: Bern,
    z: Bern,
    h: Bern,
    map: Map,
}

impl Piece {
    /// A polynomial whose roots are the turning points of the equation's affine value
    /// `f = g / H^d` along the piece: `g'` for a segment (`H` is one), else the numerator
    /// `H g' - d H' g` of `f'` (`g` is homogeneous of degree `d` in the coordinates, so
    /// `d = deg g / deg H`), one degree up.
    fn turns(&self, g: &Bern) -> Bern {
        match self.map {
            Map::Segment { .. } => g.derivative(),
            Map::Half { .. } | Map::Hyper { .. } => {
                let d = (g.n / self.h.n) as f64;
                self.h
                    .mul(&g.derivative())
                    .sub(&self.h.derivative().mul(g).scale(d))
            }
        }
    }
}

/// The curve over its extent.
#[derive(Clone, Copy, Debug)]
struct Path {
    kind: PathKind,
    extent: Extent1d,
    /// A conic over a turn or more.
    closed: bool,
}

#[derive(Clone, Copy, Debug)]
enum PathKind {
    Line {
        origin: Point3,
        direction: Vec3,
    },
    Conic {
        centre: Point3,
        a: Vec3,
        b: Vec3,
    },
    /// `vertex + a s^2 + b s`.
    Parabola {
        vertex: Point3,
        a: Vec3,
        b: Vec3,
    },
    /// `centre + a cosh t + b sinh t`.
    Hyperbola {
        centre: Point3,
        a: Vec3,
        b: Vec3,
    },
}

impl Path {
    fn of(c: &Curve, ce: &Extent1d) -> Option<Self> {
        let conic = |f: &Frame, a: f64, b: f64| PathKind::Conic {
            centre: f.origin(),
            a: f.x().as_vec() * a,
            b: f.y().as_vec() * b,
        };
        let kind = match c {
            Curve::Line(l) => PathKind::Line {
                origin: l.origin(),
                direction: l.direction(),
            },
            Curve::Circle(k) => {
                let r = k.radius().mm();
                conic(k.frame(), r, r * k.sense().sign())
            }
            Curve::Ellipse(e) => conic(
                e.frame(),
                e.semi_x().mm(),
                e.semi_y().mm() * e.sense().sign(),
            ),
            Curve::Parabola(p) => {
                let (f, sign) = (p.focal().mm(), p.sense().sign());
                PathKind::Parabola {
                    vertex: p.frame().origin(),
                    a: p.frame().x().as_vec() * f,
                    b: p.frame().y().as_vec() * (2.0 * f * sign),
                }
            }
            Curve::Hyperbola(h) => PathKind::Hyperbola {
                centre: h.frame().origin(),
                a: h.frame().x().as_vec() * h.semi_x().mm(),
                b: h.frame().y().as_vec() * (h.semi_y().mm() * h.sense().sign()),
            },
            _ => return None,
        };
        let closed = matches!(kind, PathKind::Conic { .. }) && ce.length() >= TAU;
        Some(Self {
            kind,
            extent: *ce,
            closed,
        })
    }

    /// The pieces in the target's axes: the segment, the two half turns, or the open
    /// conic's arc.
    #[allow(clippy::inline_always)] // `#[inline]` left it out of line: 230 instructions a call
    #[inline(always)]
    fn pieces(&self, target: &Target) -> impl Iterator<Item = Piece> {
        let ax = &target.axes;
        let lin = |p: [f64; 3], q: [f64; 3], map| Piece {
            x: Bern::new(&[p[0], q[0]]),
            y: Bern::new(&[p[1], q[1]]),
            z: Bern::new(&[p[2], q[2]]),
            h: Bern::new(&[1.0, 1.0]),
            map,
        };
        let quad = |p: [f64; 3], m: [f64; 3], q: [f64; 3], map| Piece {
            x: Bern::new(&[p[0], m[0], q[0]]),
            y: Bern::new(&[p[1], m[1], q[1]]),
            z: Bern::new(&[p[2], m[2], q[2]]),
            h: Bern::new(&[1.0, 0.0, 1.0]),
            map,
        };
        let quad3 = |p: [f64; 3], m: [f64; 3], q: [f64; 3], w: f64, map| Piece {
            x: Bern::new(&[p[0], m[0] * w, q[0]]),
            y: Bern::new(&[p[1], m[1] * w, q[1]]),
            z: Bern::new(&[p[2], m[2] * w, q[2]]),
            h: Bern::new(&[1.0, w, 1.0]),
            map,
        };
        let local = |p: Point3| tuple(ax.local(p));
        let (lo, hi) = (self.extent.min(), self.extent.max());
        let mut out = [None, None];
        match self.kind {
            PathKind::Line { origin, direction } => {
                let (lo, hi) = (self.extent.min(), self.extent.max());
                let p = tuple(ax.local(origin + direction * lo));
                let q = tuple(ax.local(origin + direction * hi));
                out[0] = Some(lin(p, q, Map::Segment { lo, hi }));
            }
            PathKind::Conic { centre, a, b } => {
                let (cx, cy, cz) = ax.local(centre);
                let c = Vec3::new(cx, cy, cz);
                let along = |v: Vec3| Vec3::new(v.dot(ax.x), v.dot(ax.y), v.dot(ax.z));
                let (a, b) = (along(a), along(b));
                for (slot, (t0, s)) in out.iter_mut().zip([(0.0, 1.0), (PI, -1.0)]) {
                    let (a, b) = (a * s, b * s);
                    *slot = Some(quad(
                        (c - b).to_array(),
                        a.to_array(),
                        (c + b).to_array(),
                        Map::Half { t0 },
                    ));
                }
            }
            PathKind::Parabola { vertex, a, b } => {
                let at = |s: f64| vertex + a * (s * s) + b * s;
                let mid = vertex + a * (lo * hi) + b * (0.5 * (lo + hi));
                let map = Map::Segment { lo, hi };
                out[0] = Some(quad3(local(at(lo)), local(mid), local(at(hi)), 1.0, map));
            }
            PathKind::Hyperbola { centre, a, b } => {
                let at = |t: f64| {
                    let (sh, ch) = fmath::sinh_cosh(t);
                    centre + a * ch + b * sh
                };
                // The middle and half width; the tangents at the ends meet at `mid`.
                let (m, w) = (0.5 * (lo + hi), 0.5 * (hi - lo));
                let (sh, ch) = fmath::sinh_cosh(m);
                let cw = fmath::cosh(w);
                let mid = centre + (a * ch + b * sh) / cw;
                let map = Map::Hyper {
                    lo,
                    hi,
                    k: fmath::tanh(0.5 * w),
                    c: 2.0 / (1.0 + fmath::exp(w)),
                };
                out[0] = Some(quad3(local(at(lo)), local(mid), local(at(hi)), cw, map));
            }
        }
        out.into_iter().flatten()
    }

    /// On a plane, a bound on the size of the curve's height above it over the extent, in
    /// the plane's axes (see [`curve_on_surface`]); `None` on any other surface.
    fn plane_height(&self, target: &Target) -> Option<f64> {
        if !matches!(target.shape, Shape::Plane) {
            return None;
        }
        let ax = &target.axes;
        let z = |p: Point3| ax.local(p).2.abs();
        let along = |v: Vec3| v.dot(ax.z);
        let (lo, hi) = (self.extent.min(), self.extent.max());
        let s = lo.abs().max(hi.abs());
        Some(match self.kind {
            PathKind::Line { origin, direction } => {
                z(origin + direction * lo).max(z(origin + direction * hi))
            }
            PathKind::Conic { centre, a, b } => z(centre) + fmath::hypot(along(a), along(b)),
            PathKind::Parabola { vertex, a, b } => {
                z(vertex) + along(a).abs() * s * s + along(b).abs() * s
            }
            PathKind::Hyperbola { centre, a, b } => {
                z(centre) + (along(a).abs() + along(b).abs()) * fmath::cosh(s)
            }
        })
    }

    /// A bound on the size of the curve's signed distance to `side`'s plane over the
    /// extent, in the target's axes: the plane height's bounds (`plane_height`) for a
    /// general plane.
    fn side_height(&self, target: &Target, side: &SidePlane) -> f64 {
        let ax = &target.axes;
        let n = side.normal;
        let at = |p: Point3| {
            let (x, y, z) = ax.local(p);
            (n[0] * x + n[1] * y + n[2] * z - side.offset).abs()
        };
        let along = |v: Vec3| n[0] * v.dot(ax.x) + n[1] * v.dot(ax.y) + n[2] * v.dot(ax.z);
        let (lo, hi) = (self.extent.min(), self.extent.max());
        let s = lo.abs().max(hi.abs());
        match self.kind {
            PathKind::Line { origin, direction } => {
                at(origin + direction * lo).max(at(origin + direction * hi))
            }
            PathKind::Conic { centre, a, b } => at(centre) + fmath::hypot(along(a), along(b)),
            PathKind::Parabola { vertex, a, b } => {
                at(vertex) + along(a).abs() * s * s + along(b).abs() * s
            }
            PathKind::Hyperbola { centre, a, b } => {
                at(centre) + (along(a).abs() + along(b).abs()) * fmath::cosh(s)
            }
        }
    }

    /// A bound on the rounding of an event's distance in [`Event::new`]: the curve's point
    /// at any `t` of the extent, taken into the target's axes and measured there, each a
    /// few rounded steps on numbers no larger than `m` (the point's and the axes' origin's
    /// coordinates and the surface's size), so within `ROUNDING` ulps of `m`, with room
    /// to spare (the error-model argument is research 75 §13, BO21).
    fn rounding(&self, target: &Target) -> f64 {
        let big = |p: Point3| p.x.abs().max(p.y.abs()).max(p.z.abs());
        let len = |v: Vec3| v.x.abs() + v.y.abs() + v.z.abs();
        let s = self.extent.min().abs().max(self.extent.max().abs());
        let curve = match self.kind {
            PathKind::Line { origin, direction } => big(origin) + len(direction) * s,
            PathKind::Conic { centre, a, b } => big(centre) + len(a) + len(b),
            PathKind::Parabola { vertex, a, b } => big(vertex) + len(a) * s * s + len(b) * s,
            PathKind::Hyperbola { centre, a, b } => {
                big(centre) + (len(a) + len(b)) * fmath::cosh(s)
            }
        };
        let o = big(target.axes.o);
        let size = match target.shape {
            Shape::Plane => 0.0,
            Shape::Cylinder { r, .. } | Shape::Sphere { r } => r,
            Shape::Cone { r, k, .. } => r.abs() + k.abs() * (curve + o),
            Shape::Torus { big, small } => big + small,
            Shape::Hyperboloid { r, c, .. } => r + c.abs() * (curve + o),
            Shape::Oblique { r, a, b, .. } => r + (a.abs() + b.abs()) * (curve + o),
        };
        ROUNDING * (curve + o + size)
    }

    /// The curve in the target's axes, and a bound on the error of each coordinate of its
    /// [`Path::pieces`]' control points there, before the weight: roundings of that coordinate's
    /// own size in the axes, however far off the model stands.
    fn in_axes(&self, target: &Target) -> (Self, [f64; 3]) {
        /// Ulps of a coordinate: its (hyperbolic) functions within a few, a product and a sum.
        const STEPS: f64 = 24.0 * f64::EPSILON;
        let s = self.extent.min().abs().max(self.extent.max().abs());
        let ax = &target.axes;
        let mut err = [0.0; 3];
        // A vector of the curve is its frame's times a size: one more rounding, in `along`'s bound.
        let mut taken = |o: Point3, a: Vec3, fa: f64, b: Vec3, fb: f64| {
            let ((o, eo), (a, ea), (b, eb)) = (ax.local_within(o), ax.along(a), ax.along(b));
            for (k, e) in err.iter_mut().enumerate() {
                let most = |[o, a, b]: [&[f64; 3]; 3]| {
                    let of = |v: &[f64; 3]| v.get(k).copied().unwrap_or(f64::NAN).abs();
                    of(o) + of(a) * fa + of(b) * fb
                };
                *e = (most([&eo, &ea, &eb]) + STEPS * most([&o, &a, &b]))
                    * (1.0 + 16.0 * f64::EPSILON);
            }
            let v = |[x, y, z]: [f64; 3]| Vec3::new(x, y, z);
            (Point3::ORIGIN + v(o), v(a), v(b))
        };
        let none = Vec3::new(0.0, 0.0, 0.0);
        let kind = match self.kind {
            PathKind::Line { origin, direction } => {
                let (origin, direction, _) = taken(origin, direction, s, none, 0.0);
                PathKind::Line { origin, direction }
            }
            PathKind::Conic { centre, a, b } => {
                let (centre, a, b) = taken(centre, a, 1.0, b, 1.0);
                PathKind::Conic { centre, a, b }
            }
            PathKind::Parabola { vertex, a, b } => {
                let (vertex, a, b) = taken(vertex, a, s * s, b, s);
                PathKind::Parabola { vertex, a, b }
            }
            PathKind::Hyperbola { centre, a, b } => {
                let most = fmath::cosh(s);
                let (centre, a, b) = taken(centre, a, most, b, most);
                PathKind::Hyperbola { centre, a, b }
            }
        };
        (Self { kind, ..*self }, err)
    }

    /// The curve's point at `t` in the target's axes, each coordinate with a bound of its error:
    /// from the curve taken into them ([`Self::in_axes`]), so as near however far off both stand.
    fn placed(&self, target: &Target, t: f64) -> ([f64; 3], [f64; 3]) {
        let (path, err) = self.in_axes(target);
        let p = match path.kind {
            PathKind::Line { origin, direction } => origin + direction * t,
            PathKind::Conic { centre, a, b } => centre + a * fmath::cos(t) + b * fmath::sin(t),
            PathKind::Parabola { vertex, a, b } => vertex + a * (t * t) + b * t,
            PathKind::Hyperbola { centre, a, b } => {
                centre + a * fmath::cosh(t) + b * fmath::sinh(t)
            }
        };
        (p.to_array(), err)
    }

    /// Where a piece between two of `clip`'s cuts can part from what one point of it says
    /// against a torus's tube-angle sides: where it crosses the ray at such a side's angle in the
    /// meridian plane (there it goes in or out; a side's height alone does not tell the two sides
    /// of a tube's crest apart), and where its distance from the axis, its height or how far it is
    /// past a side turns. Between them each of these goes one way, so its values at the ends hold
    /// those between, but over a group of roots the solver did not part ([`TubeCuts::loose`]). The
    /// ends of the equations' pieces are among them, a turn just there may be in neither.
    ///
    /// The equations are those of the curve taken into the axes ([`Self::in_axes`]), as the points
    /// they are asked for are ([`Self::placed`]): in the model's own numbers a curve far off loses
    /// its motion to the place's rounding, and with it every cut (review 1272S).
    fn tube_cuts(&self, target: &Target, se: &Extent2d, big: f64) -> TubeCuts {
        let (path, err) = self.in_axes(target);
        let here = target.in_own_axes();
        let rays = [se.min().y, se.max().y].map(|v| {
            let phi = TURN.angle(v);
            [fmath::sin(phi), fmath::cos(phi)]
        });
        let mut out = TubeCuts {
            path,
            big,
            rays,
            at: Vec::with_capacity(24),
            loose: Vec::new(),
            spread: [0.0; 2],
            error: err.iter().sum::<f64>() + path.rounding(&here),
            turned: 0.0,
        };
        let mut first = None;
        for p in path.pieces(&here) {
            let rad2 = p.x.mul(&p.x).add(&p.y.mul(&p.y));
            let h2 = p.h.mul(&p.h);
            // How far rho^2 and z go from one value over the curve: `H` is 1 on a segment, no less
            // than a half on the half turns and no less than 1 on the open conics.
            let low: f64 = if matches!(p.map, Map::Half { .. }) {
                0.5
            } else {
                1.0
            };
            let base = *first.get_or_insert_with(|| {
                let [a, b] = [(&rad2, &h2), (&p.z, &p.h)].map(|(q, w)| q.c[0] / w.c[0]);
                [a, b]
            });
            for (k, (q, w, low)) in [(&rad2, &h2, low * low), (&p.z, &p.h, low)]
                .into_iter()
                .enumerate()
            {
                let (Some(b), Some(most)) = (base.get(k), out.spread.get_mut(k)) else {
                    continue;
                };
                let off = q.sub(&w.scale(*b));
                *most = (off.coefficients().iter()).fold(*most, |m, c| m.max(2.0 * c.abs() / low));
            }
            out.at.extend([p.map.t(0.0), p.map.t(1.0)]);
            out.add(&p, &p.turns(&rad2), None);
            out.add(&p, &p.turns(&p.z), None);
            for ray in rays {
                let [sin, cos] = ray;
                // On the ray z cos = (rho - R) sin: (z cos + R sin)^2 = rho^2 sin^2.
                let w = p.z.scale(cos).add(&p.h.scale(big * sin));
                let g = w.mul(&w).sub(&rad2.scale(sin * sin));
                out.add(&p, &p.turns(&g), None);
                out.add(&p, &g, Some((&here, ray)));
            }
        }
        out
    }

    /// A crossing `t` of the ray at a tube angle, refined on the curve's own point in the axes
    /// ([`Self::polish`] of `z cos - (rho - R) sin`).
    fn on_ray(&self, target: &Target, mut t: f64, big: f64, [sin, cos]: [f64; 2]) -> f64 {
        let off = |t: f64| {
            let ([x, y, z], d) = self.local(target, t);
            let rho = fmath::hypot(x, y);
            let rate = d[2] * cos - (x * d[0] + y * d[1]) / rho * sin;
            (z * cos - (rho - big) * sin, rate)
        };
        let (mut f, mut rate) = off(t);
        for _ in 0..3 {
            let step = f / rate;
            if !step.is_finite() || step == 0.0 || step.abs() > 1e-6 * (1.0 + t.abs()) {
                break;
            }
            let (g, next) = off(t - step);
            if g.abs() >= f.abs() {
                break;
            }
            (t, f, rate) = (t - step, g, next);
        }
        t
    }

    /// The least and the most distance from an angle side over the piece `[a, b]` between two
    /// cuts, whose middle is past that side. Inside a torus's `u` sides the distance is that in the
    /// meridian plane, and what the distance from the axis and the height are at the ends holds
    /// them between ([`Self::tube_cuts`]), but for `loose`, how far a point of the piece can be from
    /// its middle where they may turn between; past a `u` side (a window of the rounding's width) it
    /// is the middle's, give or take how far the curve goes. No point is on the side where an end is
    /// past it by more than the rounding: the piece is truly out, whichever of its points is the
    /// middle.
    fn off_side(
        &self,
        target: &Target,
        se: &Extent2d,
        [a, b]: [f64; 2],
        [loose, error]: [f64; 2],
        side: &OffSide,
    ) -> [f64; 2] {
        let ends = [a, b].map(|t| self.placed(target, t));
        if ends.iter().any(|(l, err)| {
            let rounding = side.rounding.max(target.place_error(*l, *err));
            matches!(target.angle_side(*l, se, rounding), Some(Turned::Past))
        }) {
            return [f64::INFINITY, f64::INFINITY];
        }
        let moved = || {
            let moved = self.speed() * 0.5 * (b - a);
            [(side.at - moved).max(0.0), side.at + moved]
        };
        let (big, small) = match target.shape {
            Shape::Torus { big, small } if side.inside => (big, small),
            // A line's distance from the side, a stretch of a line, is convex along it: no more
            // than at the farther end, and no less than the middle's falls short of that.
            Shape::Hyperboloid { .. } if matches!(self.kind, PathKind::Line { .. }) => {
                let far = ends
                    .map(|(l, err)| {
                        let (at, error) = target.away((l, err), target.on_side(l, side.to, se));
                        at + error
                    })
                    .into_iter()
                    .fold(side.at, f64::max);
                return [(2.0 * side.at - far).max(0.0), far];
            }
            _ => return moved(),
        };
        let phi = TURN.angle(side.to.y);
        let (radius, height) = (big + small * fmath::cos(phi), small * fmath::sin(phi));
        let [p, q] = ends.map(|([x, y, z], _)| [fmath::hypot(x, y) - radius, z - height]);
        let least = |x: f64, y: f64| {
            if x * y > 0.0 {
                x.abs().min(y.abs())
            } else {
                0.0
            }
        };
        let most = |x: f64, y: f64| x.abs().max(y.abs());
        let near = fmath::hypot(least(p[0], q[0]), least(p[1], q[1])).min(side.at - loose);
        let far = fmath::hypot(most(p[0], q[0]), most(p[1], q[1])).max(side.at + loose);
        [(near - error).max(0.0), far + error]
    }

    /// No less than the curve's speed in its parameter anywhere on the extent.
    fn speed(&self) -> f64 {
        let s = self.extent.min().abs().max(self.extent.max().abs());
        let most = match self.kind {
            PathKind::Line { direction, .. } => direction.length(),
            PathKind::Conic { a, b, .. } => a.length() + b.length(),
            PathKind::Parabola { a, b, .. } => 2.0 * a.length() * s + b.length(),
            PathKind::Hyperbola { a, b, .. } => (a.length() + b.length()) * fmath::cosh(s),
        };
        most * (1.0 + 16.0 * f64::EPSILON)
    }

    /// How the curve moves over the whole extent.
    fn bends(&self, target: &Target) -> strays::Bends {
        let s = self.extent.min().abs().max(self.extent.max().abs());
        let off = |p: Point3| {
            let (x, y, z) = target.axes.local(p);
            fmath::hypot(fmath::hypot(x, y), z)
        };
        let (place, turn) = match self.kind {
            PathKind::Line { origin, direction } => {
                let end = |t: f64| off(origin + direction * t);
                (end(self.extent.min()).max(end(self.extent.max())), 0.0)
            }
            PathKind::Conic { centre, a, b } => {
                let r = a.length() + b.length();
                (off(centre) + r, r)
            }
            PathKind::Parabola { vertex, a, b } => {
                let (a, b) = (a.length(), b.length());
                (off(vertex) + a * s * s + b * s, 2.0 * a)
            }
            PathKind::Hyperbola { centre, a, b } => {
                let r = (a.length() + b.length()) * fmath::cosh(s);
                (off(centre) + r, r)
            }
        };
        strays::Bends {
            place,
            speed: self.speed(),
            turn,
            rounding: self.rounding(target),
        }
    }

    /// The point and velocity at `t` in the target's axes.
    fn local(&self, target: &Target, t: f64) -> ([f64; 3], [f64; 3]) {
        let ax = &target.axes;
        let along = |v: Vec3| [v.dot(ax.x), v.dot(ax.y), v.dot(ax.z)];
        let (p, d) = match self.kind {
            PathKind::Line { origin, direction } => (origin + direction * t, direction),
            PathKind::Conic { centre, a, b } => {
                let (sin, cos) = (fmath::sin(t), fmath::cos(t));
                (centre + a * cos + b * sin, b * cos - a * sin)
            }
            PathKind::Parabola { vertex, a, b } => {
                (vertex + a * (t * t) + b * t, a * (2.0 * t) + b)
            }
            PathKind::Hyperbola { centre, a, b } => {
                let (sh, ch) = fmath::sinh_cosh(t);
                (centre + a * ch + b * sh, a * sh + b * ch)
            }
        };
        (tuple(ax.local(p)), along(d))
    }

    /// A root `t` of the Bernstein equation refined on the surface's own equation, whose
    /// value the curve's point gives without the coefficients' rounding: Newton steps
    /// kept only while each lowers `|f|` and moves `t` by less than a millionth of the
    /// curve's scale, so a root never moves to another.
    fn polish(&self, target: &Target, mut t: f64) -> f64 {
        let reach = match self.kind {
            PathKind::Line { .. } => 1e-6 * (self.extent.length() + t.abs()),
            PathKind::Conic { .. } | PathKind::Hyperbola { .. } => 1e-6,
            PathKind::Parabola { .. } => 1e-6 * (1.0 + t.abs()),
        };
        let (l, mut d) = self.local(target, t);
        let (mut f, mut grad) = target.implicit(l);
        for _ in 0..3 {
            let slope = grad[0] * d[0] + grad[1] * d[1] + grad[2] * d[2];
            let step = f / slope;
            if !step.is_finite() || step.abs() > reach || step == 0.0 {
                break;
            }
            let next = t - step;
            let (l, d2) = self.local(target, next);
            let (g, grad2) = target.implicit(l);
            if g.abs() >= f.abs() {
                break;
            }
            (t, f, grad, d) = (next, g, grad2, d2);
        }
        t
    }

    /// The pieces of an overlap whose uv lies in `se`, sorted by `t` (63 §4.14).
    ///
    /// The uv can leave `se` only where it meets one of `se`'s sides. Each side is a set
    /// the curve's point meets on a plane in the surface's axes: a plane's `x` or `y`; a
    /// height `z` for a cylinder's or cone's `v`, a sphere's latitude (`r sin`) or a torus's
    /// tube angle (the minor radius times its sine); and for an angle `u` the plane through
    /// the axis at that azimuth (both its halves). On a plane, the curve's signed distance
    /// is affine in a line's `t`, `alpha cos t + beta sin t + gamma` on a conic, quadratic in
    /// a parabola's `t` and `alpha cosh t + beta sinh t + gamma` on a hyperbola, so the
    /// meeting parameters are closed forms. Between neighbours the uv is wholly in or out
    /// of `se`, which the midpoint decides; neighbouring pieces inside merge, and on a
    /// closed curve the pieces at the turn's two ends join across it. A piece of zero
    /// length (a touch of a side from outside) is dropped.
    ///
    /// A side the curve runs along, within `tol` of its plane over the whole extent, is not
    /// a cut: where the curve meets that plane is decided by the rounding alone (a line along
    /// a plane face's edge in a tilted frame meets it at a parameter of the rounding's
    /// choosing, and the half past it was dropped). The curve is on that side within the
    /// tolerance, so it is in `se` across it, and the other sides decide
    /// ([`Target::in_along`]). A side with no one way in (a torus's tube angle) is cut at as
    /// before.
    ///
    /// A torus's tube sides are cut at by angle too, where a height does not tell the inside from
    /// the outside ([`Self::tube_cuts`]). A piece past such a side is kept or dropped by its distance
    /// from it over the whole piece, not at its middle: [`SurfaceError::Undecided`] where neither all
    /// of it nor none is within the tolerance ([`Target::uv_near_over`]), and where the curve's
    /// error in the torus's axes, the turns added to a conic's angle to place a cut, or a stretch whose crossings are not told apart, could hide that
    /// it goes over a side.
    fn clip(
        &self,
        c: &Curve,
        target: &Target,
        se: &Extent2d,
        tol: f64,
    ) -> Result<Vec<Extent1d>, SurfaceError> {
        let (lo, hi) = (self.extent.min(), self.extent.max());
        let end = if self.closed { lo + TAU } else { hi };
        let mut cuts: Vec<f64> = Vec::with_capacity(18);
        cuts.push(lo);
        cuts.push(end);
        // The most a cut's angle is moved by when whole turns are added to it, here or where the
        // pieces at the two ends of a closed curve join.
        let mut turned: f64 = 0.0;
        let mut charge = |t: f64| turned = turned.max(self.placing_error(t));
        let mut along: Vec<SidePlane> = Vec::new();
        for side in target.sides(se) {
            if side.inward.is_some() && self.side_height(target, &side) <= tol {
                along.push(side);
                continue;
            }
            for t in self
                .meets(target, side.normal, side.offset)
                .into_iter()
                .flatten()
            {
                if matches!(target.shape, Shape::Torus { .. }) {
                    charge(t);
                }
                if let Some(t) = self.place(t).filter(|t| *t > lo && *t < end) {
                    cuts.push(t);
                }
            }
        }
        let mut tube = match target.shape {
            Shape::Torus { big, .. } if se.max().y - se.min().y < 1.0 => {
                Some(self.tube_cuts(target, se, big))
            }
            _ => None,
        };
        if let Some(tube) = &mut tube {
            tube.at.iter().for_each(|t| charge(*t));
            charge(lo);
            tube.turned = turned;
            // A cut is off the place it stands for by the curve's error there and by what the turns
            // to it moved it, whether or not that took it out of the extent. Past a rim by a
            // sixteenth of the tolerance is within 1.002 of it of the patch: a change they can
            // hide is no more.
            if tube.error + self.speed() * turned > tol / 16.0 {
                return Err(SurfaceError::Undecided {
                    t: 0.5 * (lo + end),
                });
            }
            cuts.extend(
                (tube.at.iter())
                    .filter_map(|t| self.place(*t))
                    .filter(|t| *t > lo && *t < end),
            );
        }
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        let slack = self.rounding(target);
        let mut pieces: Vec<(f64, f64)> = Vec::new();
        for w in cuts.windows(2) {
            let &[a, b] = w else { continue };
            let t = 0.5 * (a + b);
            let mid = c.point(t);
            // How far a point of the piece can be from its middle where it may turn or cross
            // a rim's ray between its ends, and the error of a point: neither may take it over a
            // rim unseen.
            let (loose, error) = tube.as_ref().map_or((0.0, 0.0), |tube| {
                (tube.loose(self, target, [a, b]), tube.error)
            });
            if loose > tol / 16.0
                && !(tube.as_ref()).is_some_and(|tube| tube.clear(self.placed(target, t).0, loose))
            {
                return Err(SurfaceError::Undecided { t });
            }
            // Where the curve touches a side from inside, the side's plane meets it in a
            // double root that rounding splits into two roots a hair apart (or a pair a
            // hair outside): the window between them is the curve at the side, its middle
            // past it by no more than the rounding of the distance, and is kept, so the span
            // is not cut in two at a touching point. The slack is that rounding, never
            // `tol`: a curve that crosses out and back by under `tol` (a bore `5e-6`
            // inside a sphere's clipped rim) has a window truly outside, and keeping it
            // gave a wrong body.
            let inside = if along.is_empty() {
                target
                    .uv_near_over(
                        mid,
                        &|| self.placed(target, t),
                        &|side| self.off_side(target, se, [a, b], [loose, error], side),
                        se,
                        slack,
                        tol,
                    )
                    .map_err(|Unresolved| SurfaceError::Undecided { t })?
                    .is_some()
            } else {
                target.in_along(mid, se, &along, tol)
            };
            if !inside {
                continue;
            }
            match pieces.last_mut() {
                Some(last) if last.1 == a => last.1 = b,
                _ => pieces.push((a, b)),
            }
        }
        if pieces.as_slice() == [(lo, end)] {
            return Ok(vec![self.extent]);
        }
        if self.closed
            && pieces.len() > 1
            && pieces.first().is_some_and(|p| p.0 == lo)
            && pieces.last().is_some_and(|p| p.1 == end)
            && let Some(first) = pieces.first().copied()
        {
            pieces.remove(0);
            if let Some(last) = pieces.last_mut() {
                last.1 = first.1 + TAU;
            }
        }
        Ok(pieces
            .into_iter()
            .filter_map(|(a, b)| Extent1d::new(a, b))
            .collect())
    }

    /// The parameters where the curve meets the plane `normal . l = offset` in the
    /// target's axes, unplaced: a line's one (none when parallel), a conic's two (none
    /// when it misses or lies in a parallel plane), a parabola's up to two (the roots of a
    /// quadratic in `t`) and a hyperbola's up to two (of a quadratic in `e^t`).
    fn meets(&self, target: &Target, normal: [f64; 3], offset: f64) -> [Option<f64>; 2] {
        let ax = &target.axes;
        let dot = |l: [f64; 3]| normal[0] * l[0] + normal[1] * l[1] + normal[2] * l[2];
        let along = |v: Vec3| dot([v.dot(ax.x), v.dot(ax.y), v.dot(ax.z)]);
        match self.kind {
            PathKind::Line { origin, direction } => {
                let (rate, at0) = (along(direction), dot(tuple(ax.local(origin))) - offset);
                let t = -at0 / rate;
                [t.is_finite().then_some(t), None]
            }
            PathKind::Conic { centre, a, b } => {
                let (alpha, beta) = (along(a), along(b));
                let gamma = dot(tuple(ax.local(centre))) - offset;
                let amp = fmath::hypot(alpha, beta);
                let cos = -gamma / amp;
                if !(amp > 0.0 && cos.abs() <= 1.0) {
                    return [None, None];
                }
                let (psi, half) = (fmath::atan2(beta, alpha), fmath::acos(cos));
                [Some(psi - half), Some(psi + half)]
            }
            PathKind::Parabola { vertex, a, b } => {
                let gamma = dot(tuple(ax.local(vertex))) - offset;
                quadratic_roots(along(a), along(b), gamma)
            }
            PathKind::Hyperbola { centre, a, b } => {
                // `alpha cosh t + beta sinh t + gamma` times `2 e^t`, in `u = e^t > 0`.
                let (alpha, beta) = (along(a), along(b));
                let gamma = dot(tuple(ax.local(centre))) - offset;
                quadratic_roots(alpha + beta, 2.0 * gamma, alpha - beta)
                    .map(|u| u.filter(|u| *u > 0.0).map(fmath::ln))
            }
        }
    }

    /// `t` placed in the extent (a conic's angle wrapped to the turn from `ce.min()`), or
    /// `None` outside it.
    fn place(&self, t: f64) -> Option<f64> {
        let (lo, hi) = (self.extent.min(), self.extent.max());
        let t = self.turned(t);
        if self.closed {
            (t < lo + TAU).then_some(t)
        } else {
            (lo..=hi).contains(&t).then_some(t)
        }
    }

    /// A conic's angle wrapped to the turn from `ce.min()`; another curve's `t` as it is.
    fn turned(&self, t: f64) -> f64 {
        let lo = self.extent.min();
        match self.kind {
            PathKind::Line { .. } | PathKind::Parabola { .. } | PathKind::Hyperbola { .. } => t,
            PathKind::Conic { .. } => {
                let mut t = t + TAU * ((lo - t) / TAU).ceil();
                if t < lo {
                    t += TAU;
                }
                if t >= lo + TAU {
                    t -= TAU;
                }
                t.max(lo)
            }
        }
    }

    /// The most a cut's angle `t` is moved by ([`Self::turn_error`]) in being placed in the extent,
    /// and on a closed curve in being carried a turn on, where the pieces at its two ends join: that
    /// turn's own, and both together, which can add.
    fn placing_error(&self, t: f64) -> f64 {
        let to = self.turned(t);
        let placed = self.turn_error(t, to);
        if !self.closed {
            return placed;
        }
        let on = to + TAU;
        placed
            .max(self.turn_error(to, on))
            .max(self.turn_error(t, on))
    }

    /// No less than the angle between a conic's directions at `t` and at `to`, the same angle
    /// some whole turns on: what the turns' own rounding and that of the sum moved it by. The sine
    /// and cosine are of the double as it stands, however many turns are in it.
    fn turn_error(&self, t: f64, to: f64) -> f64 {
        if t == to || !matches!(self.kind, PathKind::Conic { .. }) {
            return 0.0;
        }
        let chord = fmath::hypot(
            fmath::cos(to) - fmath::cos(t),
            fmath::sin(to) - fmath::sin(t),
        );
        // An angle is no more than pi/2 of its chord.
        0.5 * PI * chord + 8.0 * f64::EPSILON
    }
}

/// The real roots of `a x^2 + b x + c` (one when `a` is zero; none when both are), by the
/// stable form that never subtracts nearly equal terms.
fn quadratic_roots(a: f64, b: f64, c: f64) -> [Option<f64>; 2] {
    let fin = |x: f64| x.is_finite().then_some(x);
    if a == 0.0 {
        return [fin(-c / b), None];
    }
    let disc = b * b - 4.0 * a * c;
    if disc.is_nan() || disc < 0.0 {
        return [None, None];
    }
    let q = -0.5 * (b + disc.sqrt().copysign(b));
    if q == 0.0 {
        return [Some(0.0), None];
    }
    [fin(q / a), fin(c / q)]
}

fn tuple((x, y, z): (f64, f64, f64)) -> [f64; 3] {
    [x, y, z]
}

// ---------------------------------------------------------------- the surface

/// A surface's equation in its axes.
#[derive(Clone, Copy, Debug)]
enum Shape {
    Plane,
    Cylinder {
        r: f64,
        arcs: Arcs,
    },
    /// `x^2 + y^2 = (r + k z)^2`, its `v` the height over `dz` (`1` for the analytic cone; a
    /// revolved line's own parameter, whose height rises `dz` per unit, row `PF1766`).
    Cone {
        r: f64,
        k: f64,
        dz: f64,
    },
    Sphere {
        r: f64,
    },
    Torus {
        big: f64,
        small: f64,
    },
    /// A line skew to the axis revolved about it, in its waist's axes (`z` the axis, `x`
    /// towards the line's nearest point, at `r` from the axis): `x^2 + y^2 = r^2 + c^2 z^2`,
    /// one sheet. The line is `(r, dy t, dz t)` at its own parameter `v0 + t` (so `c = dy /
    /// dz`); `u` is the turn from it ([`Target::hyperboloid`]).
    Hyperboloid {
        r: f64,
        c: f64,
        dy: f64,
        dz: f64,
        v0: f64,
    },
    /// A circle extruded along a direction off its plane (an elliptic cylinder), in the
    /// circle's axes (`z` its normal, `x` and `y` its semi-diameters): `(x - a z)^2 + (y -
    /// b z)^2 = r^2`, the direction `(a, b, 1) dz` per unit of `v` (so `v` is the height over
    /// `dz`); `u` is the circle's own turn ([`Target::extruded_circle`]).
    Oblique {
        r: f64,
        a: f64,
        b: f64,
        dz: f64,
    },
}

/// Where a point lies against an extent's angle sides that no plane has one way in from: round a
/// torus's tube, or about the axis from a hyperboloid's generator ([`Target::angle_side`]).
#[derive(Clone, Copy, Debug)]
enum Turned {
    /// At this angle, inside.
    Within(f64),
    /// On the side at this angle, past it by the rounding alone.
    Side(f64),
    /// Outside.
    Past,
}

/// Where a curve can go over a torus's tube-angle sides, or turn beside them
/// ([`Path::tube_cuts`]).
#[derive(Clone, Debug)]
struct TubeCuts {
    /// The curve in the torus's axes.
    path: Path,
    big: f64,
    /// The sides' angles in the meridian plane, `[sin, cos]`.
    rays: [[f64; 2]; 2],
    /// The parameters, unplaced.
    at: Vec<f64>,
    /// Stretches holding roots that were not told apart, their ends in `at`: the curve may cross
    /// a ray or turn anywhere in one.
    loose: Vec<[f64; 2]>,
    /// No less than the most `rho^2` and `z` differ by between two points of the curve.
    spread: [f64; 2],
    /// A bound of a point's error in the axes, with that of what is worked out from it.
    error: f64,
    /// The most a parameter of `at` is moved by in being placed ([`Path::turn_error`]).
    turned: f64,
}

impl TubeCuts {
    /// Takes in the roots of `g` over the piece `p`; crossings of a ray are refined on the curve.
    fn add(&mut self, p: &Piece, g: &Bern, ray: Option<(&Target, [f64; 2])>) {
        let roots = bernstein_roots(g.coefficients(), 0.0, 1.0, RootLimits::DEFAULT);
        let grouped = |u: f64| roots.undecided.iter().any(|[a, b]| (*a..=*b).contains(&u));
        for &u in &roots.places {
            let t = p.map.t(u);
            self.at.push(match ray {
                Some((here, ray)) if !grouped(u) => self.path.on_ray(here, t, self.big, ray),
                _ => t,
            });
        }
        (self.loose).extend(roots.undecided.iter().map(|g| g.map(|u| p.map.t(u))));
    }

    /// How far a point of `path`'s piece `[a, b]` can be from its middle in the meridian plane where
    /// the piece is in a stretch of [`Self::loose`]; zero elsewhere, where the ends tell.
    fn loose(&self, path: &Path, target: &Target, [a, b]: [f64; 2]) -> f64 {
        let mid = 0.5 * (a + b);
        let turn = matches!(path.kind, PathKind::Conic { .. });
        let inside = self.loose.iter().any(|&[lo, hi]| {
            let (lo, hi) = (lo - self.turned, hi + self.turned);
            let t = if turn {
                mid - TAU * ((mid - lo) / TAU).floor()
            } else {
                mid
            };
            (lo..=hi).contains(&t)
        });
        if !inside {
            return 0.0;
        }
        let ([x, y, _], _) = path.placed(target, mid);
        let [rad2, z] = self.spread;
        // |rho - rho_mid| = |rho^2 - rho_mid^2| / (rho + rho_mid).
        let within = fmath::hypot(rad2 / fmath::hypot(x, y), z);
        let moved = path.speed() * 0.5 * (b - a);
        if within < moved { within } else { moved }
    }

    /// Whether every point within `off` of `l` in the meridian plane is on `l`'s side of both rays.
    fn clear(&self, [x, y, z]: [f64; 3], off: f64) -> bool {
        let out = fmath::hypot(x, y) - self.big;
        (self.rays.iter()).all(|[sin, cos]| (z * cos - out * sin).abs() > off + self.error)
    }
}

/// A curve's point on an angle side, past it ([`Target::uv_near_over`]).
#[derive(Clone, Copy, Debug)]
struct OffSide {
    /// The patch's point on the side nearest it.
    to: Point2,
    /// Whether the point is inside the other two sides.
    inside: bool,
    /// Its distance from the patch's point there.
    at: f64,
    /// How far past the side a point may be and be on it.
    rounding: f64,
}

/// A point's error does not tell whether it is within the tolerance of a side of the extent
/// ([`Target::uv_near`]).
#[derive(Clone, Copy, Debug)]
struct Unresolved;

/// A plane in a target's axes, `normal . l = offset`, holding the points where the uv meets
/// a side of an extent, and the way into the extent across it: `Some(1.0)` along `normal`,
/// `Some(-1.0)` against it, `None` when neither is (a torus's tube angle, a hyperboloid's turn).
#[derive(Clone, Copy, Debug)]
struct SidePlane {
    normal: [f64; 3],
    offset: f64,
    inward: Option<f64>,
}

/// The surface's axes, equation and uv.
#[derive(Clone, Copy, Debug)]
struct Target {
    axes: Axes,
    shape: Shape,
}

/// The rounding of a point's distance or angle against a target, in parts of the size of the
/// numbers in it: each step rounds once, and none takes 16 ([`Path::rounding`]).
const ROUNDING: f64 = 64.0 * f64::EPSILON;

/// The cone's and sphere's `u`, and both of the torus's: a turn over `[0, 1]`.
const TURN: Arcs = Arcs::turn(1.0);
/// The sphere's `v`.
const HALF: Arcs = Arcs::half();

impl Target {
    /// The same surface seen in its own axes, for a curve taken into them ([`Path::in_axes`]).
    fn in_own_axes(&self) -> Self {
        let axes = Axes {
            o: Point3::ORIGIN,
            x: Vec3::new(1.0, 0.0, 0.0),
            y: Vec3::new(0.0, 1.0, 0.0),
            z: Vec3::new(0.0, 0.0, 1.0),
        };
        Self { axes, ..*self }
    }

    fn of(s: &Surface) -> Option<Self> {
        let (axes, shape) = match s {
            Surface::Plane(p) => (Axes::new(p.frame(), Sense::Forward), Shape::Plane),
            Surface::Cylinder(c) => {
                let r = c.radius().mm();
                (
                    Axes::new(c.frame(), c.sense()),
                    Shape::Cylinder {
                        r,
                        arcs: Arcs::turn(2.0 * PI * r),
                    },
                )
            }
            Surface::Cone(c) => (
                Axes::new(c.frame(), c.sense()),
                Shape::Cone {
                    r: c.radius().mm(),
                    k: c.slope(),
                    dz: 1.0,
                },
            ),
            Surface::Sphere(c) => (
                Axes::new(c.frame(), c.sense()),
                Shape::Sphere { r: c.radius().mm() },
            ),
            Surface::Torus(c) => (
                Axes::new(c.frame(), c.sense()),
                Shape::Torus {
                    big: c.major().mm(),
                    small: c.minor().mm(),
                },
            ),
            Surface::Procedural(p) => {
                return Self::revolved_line(p).or_else(|| Self::extruded_circle(p));
            }
            Surface::Nurbs(_) => return None,
        };
        Some(Self { axes, shape })
    }

    /// A procedural revolution of a line: skew to its axis (the wall an edge sweeps turning
    /// about a line it neither meets nor parallels, BB2), the one-sheet hyperboloid; meeting
    /// it within the rounding, or parallel to it, the cone or cylinder (row `PF1766`, read as
    /// [`Shape::Cone`] in the revolution's own uv: `u` the turn from the generator, `v` its
    /// parameter, the cylinder as a cone of slope `0`), where the generator's range stays on
    /// one side of the axis (one nappe). Each an exact quadric, so a curve meets it at the
    /// roots of the same closed form as the other quadrics. `None` for every other procedural
    /// surface, for a line within the rounding of being square to the axis (a plane, not
    /// read here), and for a cone's generator crossing the axis.
    fn revolved_line(p: &crate::procedural::Procedural) -> Option<Self> {
        use crate::procedural::{Closed, ClosedForm};
        let Some(ClosedForm::Revolution(rev, Closed::Line { o, d })) = p.closed_form() else {
            return None;
        };
        let a = rev.axis().as_vec();
        let radial = |v: Vec3| v - a * v.dot(a);
        let w = o - rev.origin();
        let (rw, rd) = (radial(w), radial(d));
        let dl = d.length();
        let eps = 1e3 * f64::EPSILON;
        // square to the axis (a plane): not read here
        if d.dot(a).abs() <= eps * dl {
            return None;
        }
        // parallel to the axis (a cylinder): the cone of slope 0
        if rd.length() <= eps * dl {
            return Self::revolved_cone(rev, o, d, rw, true);
        }
        // meeting the axis: the cone
        if rev.line_apex().is_some() {
            return Self::revolved_cone(rev, o, d, rw, false);
        }
        let v0 = -rw.dot(rd) / rd.dot(rd);
        let waist = rw + rd * v0;
        let r = waist.length();
        let x = waist * (1.0 / r);
        let y = a.cross(x);
        let centre = rev.origin() + a * (w + d * v0).dot(a);
        let frame = Frame::new(centre, a, x)?;
        let (dy, dz) = (rd.dot(y), d.dot(a));
        Some(Self {
            axes: Axes::new(&frame, Sense::Forward),
            shape: Shape::Hyperboloid {
                r,
                c: dy / dz,
                dy,
                dz,
                v0,
            },
        })
    }

    /// A procedural extrusion of a circle along a direction off its plane (the wall a circle's
    /// edge sweeps slid aslant, the pin's `SurfOfExtrusion`): an elliptic cylinder, an exact
    /// quadric, so a curve meets it at the roots of the same closed form as the other
    /// quadrics ([`Shape::Oblique`]). The extrusion's `u` is the circle's turn on its quarter
    /// arcs and `v` the multiple of the direction, as here. `None` for every other procedural
    /// surface, for a conic that is not a circle within the rounding (an ellipse), and for a
    /// direction within the rounding of the circle's plane.
    fn extruded_circle(p: &crate::procedural::Procedural) -> Option<Self> {
        use crate::procedural::{Closed, ClosedForm};
        let Some(ClosedForm::Extrusion(ext, Closed::Conic { o, a, b })) = p.closed_form() else {
            return None;
        };
        let r = a.length();
        let eps = 1e3 * f64::EPSILON;
        // a circle: square semi-diameters of one length
        if (b.length() - r).abs() > eps * r || a.dot(b).abs() > eps * r * r {
            return None;
        }
        let x = a * (1.0 / r);
        let y = b * (1.0 / b.length());
        let z = x.cross(y).normalized()?.as_vec();
        let along = ext.along();
        let dz = along.dot(z);
        // off the circle's plane
        if dz.abs() <= eps * along.length() {
            return None;
        }
        Some(Self {
            axes: Axes { o, x, y, z },
            shape: Shape::Oblique {
                r,
                a: along.dot(x) / dz,
                b: along.dot(y) / dz,
                dz,
            },
        })
    }

    /// [`Target::revolved_line`]'s cone or cylinder: the generator `o + d t` about `rev`'s
    /// axis, `rw` the radial part of `o` from the axis's origin, `parallel` for a cylinder
    /// (slope `0`; else the radius's rise per height along the generator). The axes sit at
    /// `o`'s foot on the axis with `x` towards `o` (towards the generator's side where `o` is
    /// on the axis), so `u` is the turn from the generator and `t` is the height over
    /// `d . a`. `None` where the generator's range reaches the far nappe.
    fn revolved_cone(
        rev: &crate::procedural::Revolution,
        o: Point3,
        d: Vec3,
        rw: Vec3,
        parallel: bool,
    ) -> Option<Self> {
        let a = rev.axis().as_vec();
        let dz = d.dot(a);
        let r = rw.length();
        let side = rw
            .normalized()
            .or_else(|| (d - a * dz).normalized())?
            .as_vec();
        let k = if parallel {
            0.0
        } else {
            (d - a * dz).dot(side) / dz
        };
        let range = rev.range();
        // one nappe: the radius `r + k dz t` is not negative over the range
        if [range.min(), range.max()]
            .iter()
            .any(|&t| r + k * dz * t < -1e3 * f64::EPSILON * (r + (d * t).length()))
        {
            return None;
        }
        let foot = o - rw;
        let frame = Frame::new(foot, a, side)?;
        Some(Self {
            axes: Axes::new(&frame, Sense::Forward),
            shape: Shape::Cone { r, k, dz },
        })
    }

    /// `g(u)`: the equation on the piece.
    fn equation(&self, p: &Piece) -> Bern {
        let (x, y, z, h) = (&p.x, &p.y, &p.z, &p.h);
        let rad2 = x.mul(x).add(&y.mul(y));
        match self.shape {
            Shape::Plane => *z,
            Shape::Cylinder { r, .. } => rad2.sub(&h.mul(h).scale(r * r)),
            Shape::Cone { r, k, .. } => {
                let w = h.scale(r).add(&z.scale(k));
                rad2.sub(&w.mul(&w))
            }
            Shape::Sphere { r } => rad2.add(&z.mul(z)).sub(&h.mul(h).scale(r * r)),
            Shape::Torus { big, small } => {
                let h2 = h.mul(h);
                let q = (big - small) * (big + small);
                let s = rad2.add(&z.mul(z)).add(&h2.scale(q));
                s.mul(&s).sub(&h2.mul(&rad2).scale(4.0 * big * big))
            }
            Shape::Hyperboloid { r, c, .. } => {
                rad2.sub(&h.mul(h).scale(r * r)).sub(&z.mul(z).scale(c * c))
            }
            Shape::Oblique { r, a, b, .. } => {
                let (sx, sy) = (x.sub(&z.scale(a)), y.sub(&z.scale(b)));
                sx.mul(&sx).add(&sy.mul(&sy)).sub(&h.mul(h).scale(r * r))
            }
        }
    }

    /// The affine equation at `l` in the axes (the homogeneous one at `H = 1`) and its
    /// gradient.
    fn implicit(&self, [x, y, z]: [f64; 3]) -> (f64, [f64; 3]) {
        let rad2 = x * x + y * y;
        match self.shape {
            Shape::Plane => (z, [0.0, 0.0, 1.0]),
            Shape::Cylinder { r, .. } => (rad2 - r * r, [2.0 * x, 2.0 * y, 0.0]),
            Shape::Cone { r, k, .. } => {
                let w = r + k * z;
                (rad2 - w * w, [2.0 * x, 2.0 * y, -2.0 * k * w])
            }
            Shape::Sphere { r } => (rad2 + z * z - r * r, [2.0 * x, 2.0 * y, 2.0 * z]),
            Shape::Torus { big, small } => {
                let s = rad2 + z * z + (big - small) * (big + small);
                let b = 4.0 * big * big;
                (
                    s * s - b * rad2,
                    [
                        4.0 * s * x - 2.0 * b * x,
                        4.0 * s * y - 2.0 * b * y,
                        4.0 * s * z,
                    ],
                )
            }
            Shape::Hyperboloid { r, c, .. } => (
                rad2 - r * r - c * c * z * z,
                [2.0 * x, 2.0 * y, -2.0 * c * c * z],
            ),
            Shape::Oblique { r, a, b, .. } => {
                let (sx, sy) = (x - a * z, y - b * z);
                (
                    sx * sx + sy * sy - r * r,
                    [2.0 * sx, 2.0 * sy, -2.0 * (a * sx + b * sy)],
                )
            }
        }
    }

    /// The size of the terms of the affine equation [`Target::implicit`] at `l`, each taken
    /// positive: its evaluation rounds within a few ulps of this, where `f` cancels them to
    /// zero on the surface. Zero for the plane, whose `z` is the point's own coordinate.
    fn equation_terms(&self, [x, y, z]: [f64; 3]) -> f64 {
        let rad2 = x * x + y * y;
        match self.shape {
            Shape::Plane => 0.0,
            Shape::Cylinder { r, .. } => rad2 + r * r,
            Shape::Cone { r, k, .. } => {
                let w = r.abs() + (k * z).abs();
                rad2 + w * w
            }
            Shape::Sphere { r } => rad2 + z * z + r * r,
            Shape::Torus { big, small } => {
                let s = rad2 + z * z + ((big - small) * (big + small)).abs();
                s * s + 4.0 * big * big * rad2
            }
            Shape::Hyperboloid { r, c, .. } => rad2 + r * r + c * c * z * z,
            Shape::Oblique { r, a, b, .. } => {
                let (sx, sy) = (x.abs() + (a * z).abs(), y.abs() + (b * z).abs());
                sx * sx + sy * sy + r * r
            }
        }
    }

    /// Whether the equation is a function of the distance alone, so that both turn together.
    fn by_distance(&self) -> bool {
        matches!(
            self.shape,
            Shape::Plane | Shape::Cylinder { .. } | Shape::Sphere { .. }
        )
    }

    /// The distance from the surface of the point at `l` in the axes.
    fn distance(&self, (x, y, z): (f64, f64, f64)) -> f64 {
        let rho = || fmath::hypot(x, y);
        match self.shape {
            Shape::Plane => z.abs(),
            Shape::Cylinder { r, .. } => (rho() - r).abs(),
            Shape::Sphere { r } => (fmath::hypot(rho(), z) - r).abs(),
            Shape::Torus { big, small } => (fmath::hypot(rho() - big, z) - small).abs(),
            Shape::Cone { r, k, .. } => {
                let rho = rho();
                let n = (k * k + 1.0).sqrt();
                if r + k * cone_foot(rho, z, r, k) > 0.0 {
                    ((rho - r) - k * z).abs() / n
                } else {
                    fmath::hypot(rho, z + r / k)
                }
            }
            // First order, `|F| / |grad F|`: the roots judged here lie on the curve within the
            // rounding of the surface, where the second-order term is far below the
            // tolerance (`|grad F| >= 2 r` on and near the sheet).
            // As the hyperboloid's: on and near the sheet `|grad F| >= 2 r`, its part across
            // the direction being `2 (x - a z, y - b z)`.
            Shape::Hyperboloid { r, .. } | Shape::Oblique { r, .. } => {
                let (f, g) = self.implicit([x, y, z]);
                let n = fmath::hypot(fmath::hypot(g[0], g[1]), g[2]).max(2.0 * r);
                f.abs() / n
            }
        }
    }

    /// Whether the point at `l` in the axes is on the axis's side of the surface, or in a torus's
    /// tube.
    fn inside(&self, (x, y, z): (f64, f64, f64)) -> bool {
        let rho = fmath::hypot(x, y);
        match self.shape {
            Shape::Cone { r, k, .. } => rho < r + k * z,
            Shape::Torus { big, small } => fmath::hypot(rho - big, z) < small,
            _ => self.implicit([x, y, z]).0 < 0.0,
        }
    }

    /// Whether a root at `l` is on the surface itself: every root but the cone's on its
    /// far nappe.
    fn on_sheet(&self, (_, _, z): (f64, f64, f64)) -> bool {
        match self.shape {
            Shape::Cone { r, k, .. } => r + k * z >= 0.0,
            _ => true,
        }
    }

    /// Planes in the axes, `normal . l = offset`, that hold every point on the surface
    /// where its uv meets a side of `se` (see [`Path::clip`]); a side at an infinite bound,
    /// or an angle range of a whole period or more, has none. Each names the way into `se`
    /// across it where that is one way of its normal (`inward`).
    fn sides(&self, se: &Extent2d) -> Vec<SidePlane> {
        const Z: [f64; 3] = [0.0, 0.0, 1.0];
        let (lo, hi) = (se.min(), se.max());
        let mut out = Vec::with_capacity(4);
        let side = |normal, offset, inward| SidePlane {
            normal,
            offset,
            inward,
        };
        // An angle direction's sides: the planes through the axis at their azimuths. The
        // normal is the way the angle grows, so `se` lies along it from the low side.
        let angles = |out: &mut Vec<_>, arcs: Arcs, period: f64| {
            if hi.x - lo.x < period {
                for (u, inward) in [(lo.x, 1.0), (hi.x, -1.0)] {
                    let phi = arcs.angle(u);
                    out.push(side(
                        [-fmath::sin(phi), fmath::cos(phi), 0.0],
                        0.0,
                        Some(inward),
                    ));
                }
            }
        };
        let pair = |out: &mut Vec<_>, normal, [a, b]: [f64; 2]| {
            out.extend([side(normal, a, Some(1.0)), side(normal, b, Some(-1.0))]);
        };
        match self.shape {
            Shape::Plane => {
                pair(&mut out, [1.0, 0.0, 0.0], [lo.x, hi.x]);
                pair(&mut out, [0.0, 1.0, 0.0], [lo.y, hi.y]);
            }
            Shape::Cylinder { r, arcs } => {
                angles(&mut out, arcs, 2.0 * PI * r);
                pair(&mut out, Z, [lo.y, hi.y]);
            }
            Shape::Cone { dz, .. } => {
                angles(&mut out, TURN, 1.0);
                // `v`'s sides are heights, rising with `v` where `dz > 0`.
                let (a, b) = (lo.y * dz, hi.y * dz);
                pair(&mut out, Z, if dz > 0.0 { [a, b] } else { [b, a] });
            }
            Shape::Sphere { r } => {
                angles(&mut out, TURN, 1.0);
                // The latitude grows with the height.
                let at = |v: f64| r * fmath::sin(HALF.angle(v));
                pair(&mut out, Z, [at(lo.y), at(hi.y)]);
            }
            Shape::Torus { small, .. } => {
                angles(&mut out, TURN, 1.0);
                if hi.y - lo.y < 1.0 {
                    // A tube angle's plane holds two of them, on either side of the
                    // equator: no one way in.
                    for v in [lo.y, hi.y] {
                        out.push(side(Z, small * fmath::sin(TURN.angle(v)), None));
                    }
                }
            }
            Shape::Hyperboloid { r, dz, v0, .. } => {
                // An angle's iso line is the turned generator: the tangent plane at its
                // waist point holds it (and the ruling of the other family through that
                // point, so no one way in).
                if hi.x - lo.x < 1.0 {
                    for u in [lo.x, hi.x] {
                        let phi = TURN.angle(u);
                        out.push(side([fmath::cos(phi), fmath::sin(phi), 0.0], r, None));
                    }
                }
                // `v`'s sides are heights, rising with `v` where `dz > 0`.
                let (a, b) = ((lo.y - v0) * dz, (hi.y - v0) * dz);
                pair(&mut out, Z, if dz > 0.0 { [a, b] } else { [b, a] });
            }
            Shape::Oblique { a, b, dz, .. } => {
                // An angle's iso line is the ruling through the circle's point there: the
                // plane through it and the centre's line along the direction, `-sin X + cos
                // Y = 0` in `X = x - a z`, `Y = y - b z`, its normal the way the angle grows.
                if hi.x - lo.x < 1.0 {
                    for (u, inward) in [(lo.x, 1.0), (hi.x, -1.0)] {
                        let phi = TURN.angle(u);
                        let (s, c) = (fmath::sin(phi), fmath::cos(phi));
                        let n = [-s, c, a * s - b * c];
                        let len = fmath::hypot(1.0, n[2]);
                        out.push(side(
                            [n[0] / len, n[1] / len, n[2] / len],
                            0.0,
                            Some(inward),
                        ));
                    }
                }
                // `v`'s sides are heights, rising with `v` where `dz > 0`.
                let (a, b) = (lo.y * dz, hi.y * dz);
                pair(&mut out, Z, if dz > 0.0 { [a, b] } else { [b, a] });
            }
        }
        out.retain(|s| s.offset.is_finite());
        out
    }

    /// Whether `p` lies in `se` once moved onto each of the `along` sides (a side the curve
    /// runs along within `tol`, which [`Path::clip`] does not cut at) and then `tol` into
    /// `se` across it: so the side is passed, whatever the rounding of the curve's height
    /// above it, and the other sides decide. The move is along each side's normal, at most
    /// `2 tol` (the sides of one direction are parallel, and of two directions orthogonal).
    fn in_along(&self, p: Point3, se: &Extent2d, along: &[SidePlane], tol: f64) -> bool {
        let (x, y, z) = self.axes.local(p);
        let mut l = [x, y, z];
        for s in along {
            let Some(inward) = s.inward else { continue };
            let n = s.normal;
            let d = n[0] * l[0] + n[1] * l[1] + n[2] * l[2] - s.offset;
            let step = inward * tol - d;
            for (c, k) in l.iter_mut().zip(n) {
                *c += step * k;
            }
        }
        self.uv_in_local((l[0], l[1], l[2]), se).is_some()
    }

    /// The foot of `p` in D13's uv, wrapped by the periods into `se`, or `None` outside.
    fn uv_in(&self, p: Point3, se: &Extent2d) -> Option<Point2> {
        self.uv_in_local(self.axes.local(p), se)
    }

    /// [`Target::uv_in`] of a point in the axes.
    fn uv_in_local(&self, l: (f64, f64, f64), se: &Extent2d) -> Option<Point2> {
        let (uv, periods) = self.uv_raw(l);
        let (lo, hi) = (se.min(), se.max());
        let u = wrap(uv.x, periods.0, lo.x, hi.x)?;
        let v = wrap(uv.y, periods.1, lo.y, hi.y)?;
        Some(Point2::new(u, v))
    }

    /// The foot of `p` in D13's uv in `se`, as [`Target::uv_in`], or for a point outside `se`
    /// within `tol` of the planes of the sides it is past, its uv there brought onto `se`
    /// (each coordinate by whole periods to its nearest copy, then clamped): a point on a
    /// side within the tolerance is on it, whatever the rounding of the axes says (a
    /// crossing at a face's rim in a tilted frame read `1e-16` outside its uv box and was
    /// dropped). `None` when it is past a side by more than `tol`, or past a side with no one
    /// way in; an angle side no plane has one way in from ([`Self::has_angle_side`]) is asked of
    /// [`Self::angle_side`] first, with the point as `placed` has it in the axes. A point on one
    /// that the other sides keep is a hit where the patch's point there is within the geometric
    /// tolerance `zone` of it (`tol` may be a rounding slack), and [`Unresolved`] where its
    /// error does not tell.
    fn uv_near(
        &self,
        p: Point3,
        placed: &dyn Fn() -> ([f64; 3], [f64; 3]),
        se: &Extent2d,
        tol: f64,
        zone: f64,
    ) -> Result<Option<Point2>, Unresolved> {
        self.uv_near_over(p, placed, &|side| [side.at, side.at], se, tol, zone)
    }

    /// [`Self::uv_near`] of the middle `p` of a piece of a curve, for the whole piece. An
    /// angle side ([`Self::has_angle_side`]) takes the piece where every point of it is within
    /// `zone` of the patch's
    /// point there and leaves it where none is; else [`Unresolved`]. `over` gives the least and
    /// the most of that distance over the piece.
    fn uv_near_over(
        &self,
        p: Point3,
        placed: &dyn Fn() -> ([f64; 3], [f64; 3]),
        over: &dyn Fn(&OffSide) -> [f64; 2],
        se: &Extent2d,
        tol: f64,
        zone: f64,
    ) -> Result<Option<Point2>, Unresolved> {
        let within = self.uv_in(p, se);
        if self.has_angle_side(se) {
            let (l, err) = placed();
            // The point's place in the model, and here where the curve is stated from farther off.
            let size = |p: Point3| p.x.abs().max(p.y.abs()).max(p.z.abs());
            let model = ROUNDING * (size(p) + size(self.axes.o) + self.size());
            let rounding = model.max(self.place_error(l, err));
            let side = self.angle_side(l, se, rounding);
            let angle = match side {
                None | Some(Turned::Past) => return Ok(None),
                Some(Turned::Within(_)) if within.is_some() => return Ok(within),
                Some(Turned::Within(angle) | Turned::Side(angle)) => angle,
            };
            // The other two sides, with the angle all round.
            let (lo, hi) = (se.min(), se.max());
            let by_u = matches!(self.shape, Shape::Hyperboloid { .. });
            let round = if by_u {
                Extent2d::from_bounds(0.0, lo.y, 1.0, hi.y)
            } else {
                Extent2d::from_bounds(lo.x, 0.0, hi.x, 1.0)
            };
            let Some(round) = round else {
                return Ok(None);
            };
            let Some(uv) = self.uv_near(p, placed, &round, tol, zone)? else {
                return Ok(None);
            };
            let on = if by_u {
                Point2::new(angle, uv.y)
            } else {
                Point2::new(uv.x, angle)
            };
            if matches!(side, Some(Turned::Within(_))) {
                return Ok(Some(on));
            }
            // Far off the rounding outgrows the zone: the point must lie within it of the patch's
            // own point, its distance from the full surface and past either side together.
            let to = self.on_side(l, on, se);
            let (at, error) = self.away((l, err), to);
            let (raw, (period, _)) = self.uv_raw((l[0], l[1], l[2]));
            let inside = if by_u {
                (lo.y..=hi.y).contains(&raw.y)
            } else {
                wrap(raw.x, period, lo.x, hi.x).is_some()
            };
            let [least, most] = over(&OffSide {
                to,
                inside,
                at,
                rounding,
            });
            return if most + error <= zone {
                Ok(Some(to))
            } else if least - error > zone {
                Ok(None)
            } else {
                Err(Unresolved)
            };
        }
        if within.is_some() {
            return Ok(within);
        }
        let l = self.axes.local(p);
        let near: Vec<SidePlane> = self
            .sides(se)
            .into_iter()
            .filter(|s| {
                let n = s.normal;
                s.inward.is_some() && (n[0] * l.0 + n[1] * l.1 + n[2] * l.2 - s.offset).abs() <= tol
            })
            .collect();
        if near.is_empty() || !self.in_along(p, se, &near, tol) {
            return Ok(None);
        }
        let (uv, periods) = self.uv_raw(l);
        let (lo, hi) = (se.min(), se.max());
        Ok(Some(Point2::new(
            onto(uv.x, periods.0, lo.x, hi.x),
            onto(uv.y, periods.1, lo.y, hi.y),
        )))
    }

    /// Where the curve goes through a horn torus's pole beside the touch the run `run` was read as
    /// ([`classify`]), `None` where it does not or that is an end of the curve. The equation is the
    /// product of the distances of the two sheets that meet there, so a touch at the pole is read
    /// up to a few `1e-5` along the curve from it, and on one half of the tube only, though the pole
    /// is on both (row PF9104). The run is left as it is: the distance has a cusp at the pole, and
    /// no step on its slope tells one branch from the other.
    ///
    /// The pole is the touch's only where the curve is within the tolerance all the way to it: it
    /// lies between two of the run's events, or the stretch to it is proved. Another piece of the
    /// curve may go through the pole too, and that is a run of its own.
    fn pole_beside(
        &self,
        c: &Curve,
        run: &[Event],
        (t, contact): (f64, Contact),
        curve: &Beside<'_>,
        tol: f64,
    ) -> Option<f64> {
        let Shape::Torus { big, small } = self.shape else {
            return None;
        };
        let end = || run.iter().any(|e| e.kind == Kind::End && e.t == t);
        if (big - small).abs() > ROUNDING * (big + small)
            || contact != Contact::Tangent
            || end()
            || !self.at_pole((curve.placed)(t), 0.0, tol)
        {
            return None;
        }
        // The curve's nearest point to the pole, the axes' origin: beside it, a line but for the
        // square of the step.
        let mut at = t;
        for _ in 0..4 {
            let d = c.jet::<1>(at, scx_nurbs::Approach::Above).d;
            let d = d.first().copied().unwrap_or_default();
            let (x, y, z) = self.axes.local(c.point(at));
            let along = self.axes.x * x + self.axes.y * y + self.axes.z * z;
            let next = at - along.dot(d) / d.dot(d);
            if !next.is_finite() {
                return None;
            }
            at = next;
        }
        let at = (curve.place)(at)?;
        let (l, err) = (curve.placed)(at);
        let [x, y, z] = l;
        let off = fmath::hypot(fmath::hypot(x, y), z);
        if off > self.place_error(l, err) {
            return None;
        }
        // A closed curve's run may go on past the turn's end, and so may the way from `t`.
        let (first, last) = (run.first()?.t, run.last()?.t);
        let within = if last < first {
            at >= first || at <= last
        } else {
            (first..=last).contains(&at)
        };
        let near = curve
            .period
            .map_or(at, |turn| at + turn * ((t - at) / turn).round());
        (within || (curve.stays)(t, near)).then_some(at)
    }

    /// Whether a point in the axes, each coordinate within its error, and all within `off` of it
    /// lie so near a horn torus's pole that both sheets are within `tol`. The farther sheet's
    /// distance is `|(rho + big, z)| - small`, and no point is farther from the torus than that. It
    /// is convex, so a stretch of a line is there where its ends are, a spline where its Bezier
    /// points are.
    fn at_pole(&self, (l, err): ([f64; 3], [f64; 3]), off: f64, tol: f64) -> bool {
        let Shape::Torus { big, small } = self.shape else {
            return false;
        };
        let [x, y, z] = l;
        let far = fmath::hypot(fmath::hypot(x, y) + big, z) - small;
        far + off + self.place_error(l, err) <= tol
    }

    /// Whether `se` ends at an angle side that no plane has one way in from: a torus's tube angle,
    /// or a hyperboloid's turn (the tangent plane that holds one ruling holds one of the other
    /// family too).
    fn has_angle_side(&self, se: &Extent2d) -> bool {
        let (lo, hi) = (se.min(), se.max());
        match self.shape {
            Shape::Torus { .. } => hi.y - lo.y < 1.0,
            Shape::Hyperboloid { .. } => hi.x - lo.x < 1.0,
            _ => false,
        }
    }

    /// The size of a surface with an angle side ([`Self::has_angle_side`]).
    fn size(&self) -> f64 {
        match self.shape {
            Shape::Torus { big, small } => big + small,
            Shape::Hyperboloid { r, .. } => r,
            _ => 0.0,
        }
    }

    /// A bound of the error of a length worked out from a point `l` in the axes, each coordinate
    /// within `err`, and the surface's size.
    fn place_error(&self, [x, y, z]: [f64; 3], [ex, ey, ez]: [f64; 3]) -> f64 {
        let sizes = x.abs() + y.abs() + z.abs() + self.size();
        ex + ey + ez + ROUNDING * sizes
    }

    /// Where a point `l` in the axes lies against `se`'s angle sides, round a torus's tube or
    /// about a hyperboloid's axis from its generator; `None` where `se` has none. A point past a
    /// side by no more than `rounding`, that of the point's place, is on it (row PF7507:
    /// the circle a rim's round ends on touches another such round exactly on that side, and was
    /// dropped or kept by the last bit of its angle; row PF9104: a line that crosses a hyperboloid
    /// on its angle side). Not by the tolerance: a curve that comes by
    /// the side a few times `1e-7` past it does not end on it. How far past is the chord between
    /// the two directions, round the tube or at the point's distance from the axis.
    fn angle_side(&self, [x, y, z]: [f64; 3], se: &Extent2d, rounding: f64) -> Option<Turned> {
        if !self.has_angle_side(se) {
            return None;
        }
        let (uv, (around, about)) = self.uv_raw((x, y, z));
        let (lo, hi) = (se.min(), se.max());
        // the angle, its bounds, and the point's direction at it, with the radius it is turned at
        let (at, period, [lo, hi], [cos, sin], radius) =
            if let Shape::Torus { big, small } = self.shape {
                let out = fmath::hypot(x, y) - big;
                let len = fmath::hypot(out, z);
                (uv.y, about, [lo.y, hi.y], [out / len, z / len], small)
            } else {
                let phi = TURN.angle(uv.x);
                let turned = [fmath::cos(phi), fmath::sin(phi)];
                (uv.x, around, [lo.x, hi.x], turned, fmath::hypot(x, y))
            };
        if let Some(v) = wrap(at, period, lo, hi) {
            return Some(Turned::Within(v));
        }
        let past = |v: f64| {
            let phi = TURN.angle(v);
            radius * fmath::hypot(cos - fmath::cos(phi), sin - fmath::sin(phi))
        };
        let (at_lo, at_hi) = (past(lo), past(hi));
        let (v, off) = if at_hi < at_lo {
            (hi, at_hi)
        } else {
            (lo, at_lo)
        };
        Some(if off <= rounding {
            Turned::Side(v)
        } else {
            Turned::Past
        })
    }

    /// The patch's point nearest `l` on its angle side through `on`: a circle about a torus's
    /// axis, or a hyperboloid's ruling, between the other two sides.
    fn on_side(&self, [x, y, z]: [f64; 3], on: Point2, se: &Extent2d) -> Point2 {
        let (lo, hi) = (se.min(), se.max());
        if let Shape::Hyperboloid { r, dy, dz, v0, .. } = self.shape {
            let phi = TURN.angle(on.x);
            let (cos, sin) = (fmath::cos(phi), fmath::sin(phi));
            let along = dy * ((y - r * sin) * cos - (x - r * cos) * sin) + dz * z;
            let v = v0 + along / (dy * dy + dz * dz);
            return Point2::new(on.x, v.clamp(lo.y, hi.y));
        }
        let (raw, (period, _)) = self.uv_raw((x, y, z));
        Point2::new(onto(raw.x, period, lo.x, hi.x), on.y)
    }

    /// The distance from a point `l` in the axes, each coordinate within `err`, to the point at
    /// `uv` of a surface with an angle side, and a bound of its error: the same wherever the
    /// surface stands.
    fn away(&self, (l, err): ([f64; 3], [f64; 3]), uv: Point2) -> (f64, f64) {
        let theta = TURN.angle(uv.x);
        let (cos, sin) = (fmath::cos(theta), fmath::sin(theta));
        let [x, y, z] = match self.shape {
            Shape::Torus { big, small } => {
                let phi = TURN.angle(uv.y);
                let rho = big + small * fmath::cos(phi);
                [rho * cos, rho * sin, small * fmath::sin(phi)]
            }
            Shape::Hyperboloid { r, dy, dz, v0, .. } => {
                let t = uv.y - v0;
                [r * cos - dy * t * sin, r * sin + dy * t * cos, dz * t]
            }
            _ => [f64::NAN; 3],
        };
        (
            fmath::hypot(fmath::hypot(l[0] - x, l[1] - y), l[2] - z),
            self.place_error(l, err),
        )
    }

    /// The foot of a point in the axes in D13's uv, unwrapped, and the periods of `u` and
    /// `v`.
    fn uv_raw(&self, (x, y, z): (f64, f64, f64)) -> (Point2, (Option<f64>, Option<f64>)) {
        let rho = || fmath::hypot(x, y);
        match self.shape {
            Shape::Plane => (Point2::new(x, y), (None, None)),
            Shape::Cylinder { r, arcs } => (
                Point2::new(arcs.of_direction(x, y), z),
                (Some(2.0 * PI * r), None),
            ),
            Shape::Cone { r, k, dz } => {
                let v = cone_foot(rho(), z, r, k);
                let v = if r + k * v > 0.0 { v } else { -r / k };
                (
                    Point2::new(TURN.of_direction(x, y), v / dz),
                    (Some(1.0), None),
                )
            }
            Shape::Sphere { .. } => (
                Point2::new(TURN.of_direction(x, y), HALF.of_direction(rho(), z)),
                (Some(1.0), None),
            ),
            Shape::Torus { big, .. } => (
                Point2::new(TURN.of_direction(x, y), TURN.of_direction(rho() - big, z)),
                (Some(1.0), Some(1.0)),
            ),
            Shape::Hyperboloid { r, dy, dz, v0, .. } => {
                // the generator's point at this height is at the azimuth of `(r, dy t)`:
                // turn the point back by it, so `u` is the turn from the generator
                let t = z / dz;
                let (gx, gy) = (r, dy * t);
                let (x, y) = (x * gx + y * gy, y * gx - x * gy);
                (
                    Point2::new(TURN.of_direction(x, y), v0 + t),
                    (Some(1.0), None),
                )
            }
            Shape::Oblique { a, b, dz, .. } => (
                Point2::new(TURN.of_direction(x - a * z, y - b * z), z / dz),
                (Some(1.0), None),
            ),
        }
    }
}

/// `x` moved by whole periods to its copy nearest `[lo, hi]`, then clamped into it.
fn onto(x: f64, period: Option<f64>, lo: f64, hi: f64) -> f64 {
    let x = match period {
        Some(p) if x < lo || x > hi => {
            let above = x + p * ((lo - x) / p).ceil();
            let below = above - p;
            if above - hi <= lo - below {
                above
            } else {
                below
            }
        }
        _ => x,
    };
    x.clamp(lo, hi)
}

/// The height of the foot of `(rho, h)` on the generator `rho = r + k v`.
fn cone_foot(rho: f64, h: f64, r: f64, k: f64) -> f64 {
    ((rho - r) * k + h) / (k * k + 1.0)
}

/// `x` moved by whole periods into `[lo, hi]` (the copy at or above `lo`), or `None`.
fn wrap(x: f64, period: Option<f64>, lo: f64, hi: f64) -> Option<f64> {
    let x = match period {
        Some(p) if x < lo || x > hi => x + p * ((lo - x) / p).ceil(),
        _ => x,
    };
    (lo..=hi).contains(&x).then_some(x)
}

// ---------------------------------------------------------------- Bernstein polynomials

/// The most degree a polynomial here reaches: a conic (closed or open) against the torus is
/// 8, its turning points 9.
const MAX: usize = 9;

/// `C(n, k)` for `n <= MAX` (Pascal's triangle, exact).
const BINOMIAL: [[f64; MAX + 1]; MAX + 1] = [
    [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [1.0, 2.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [1.0, 3.0, 3.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [1.0, 4.0, 6.0, 4.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [1.0, 5.0, 10.0, 10.0, 5.0, 1.0, 0.0, 0.0, 0.0, 0.0],
    [1.0, 6.0, 15.0, 20.0, 15.0, 6.0, 1.0, 0.0, 0.0, 0.0],
    [1.0, 7.0, 21.0, 35.0, 35.0, 21.0, 7.0, 1.0, 0.0, 0.0],
    [1.0, 8.0, 28.0, 56.0, 70.0, 56.0, 28.0, 8.0, 1.0, 0.0],
    [1.0, 9.0, 36.0, 84.0, 126.0, 126.0, 84.0, 36.0, 9.0, 1.0],
];

/// `C(n, k)`, zero past the table.
fn binomial(n: usize, k: usize) -> f64 {
    BINOMIAL
        .get(n)
        .and_then(|row| row.get(k))
        .copied()
        .unwrap_or(0.0)
}

/// A polynomial of degree `n <= 9` on `[0, 1]` in Bernstein form.
#[derive(Clone, Copy, Debug)]
struct Bern {
    c: [f64; MAX + 1],
    n: usize,
}

impl Bern {
    fn new(c: &[f64]) -> Self {
        debug_assert!((1..=MAX + 1).contains(&c.len()));
        let mut out = [0.0; MAX + 1];
        for (o, x) in out.iter_mut().zip(c) {
            *o = *x;
        }
        Self {
            c: out,
            n: c.len().clamp(1, MAX + 1) - 1,
        }
    }

    fn coefficients(&self) -> &[f64] {
        self.c.get(..=self.n).unwrap_or(&self.c)
    }

    fn mul(&self, o: &Self) -> Self {
        let n = self.n + o.n;
        let mut c = [0.0; MAX + 1];
        for (i, a) in self.coefficients().iter().enumerate() {
            for (j, b) in o.coefficients().iter().enumerate() {
                if let Some(x) = c.get_mut(i + j) {
                    *x += binomial(self.n, i) * binomial(o.n, j) * a * b;
                }
            }
        }
        for (k, x) in c.iter_mut().enumerate().take(n + 1) {
            *x /= binomial(n, k);
        }
        Self { c, n }
    }

    /// The sum of two of the same degree.
    fn add(&self, o: &Self) -> Self {
        debug_assert_eq!(self.n, o.n);
        let mut c = self.c;
        for (x, y) in c.iter_mut().zip(o.c) {
            *x += y;
        }
        Self { c, n: self.n }
    }

    fn sub(&self, o: &Self) -> Self {
        self.add(&o.scale(-1.0))
    }

    fn scale(&self, k: f64) -> Self {
        Self {
            c: self.c.map(|x| x * k),
            n: self.n,
        }
    }

    /// `d/du`, degree `n - 1` (a constant's is the zero constant).
    fn derivative(&self) -> Self {
        if self.n == 0 {
            return Self::new(&[0.0]);
        }
        let mut c = [0.0; MAX + 1];
        let k = self.coefficients();
        for (x, (lo, hi)) in c.iter_mut().zip(k.iter().zip(k.iter().skip(1))) {
            *x = self.n as f64 * (hi - lo);
        }
        Self { c, n: self.n - 1 }
    }
}

#[cfg(test)]
mod tests;
