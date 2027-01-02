// Written for solidcorex. Apache-2.0.
//! A revolution or a linear extrusion of a curve as the surface the kernel holds it as
//! ([`revolved`], [`extruded`]): the plane, cylinder, cone, sphere or torus a line or a circle
//! sweeps, recognised in closed form with its deviation proved; every other generator the
//! procedural [`Revolution`] or the exact NURBS form of the [`Extrusion`]. The one home of
//! this recognition: the STEP reader's `SURFACE_OF_REVOLUTION` and
//! `SURFACE_OF_LINEAR_EXTRUSION`, and a SolidCraft record's placed revolution (the pin
//! SolidCraft's `smlib` import `analytic`), both read their surfaces here.
//!
//! By ISO 10303-42's definitions:
//!
//! - revolution, `S(u, v) = C + r cos u + (r . V) V (1 - cos u) + (V x r) sin u` with
//!   `r = G(v) - C`, `u` the angle right-handed about the unit axis `V`, `v` the swept curve's
//!   parameter, normal along `S_u x S_v = (V x r) x G'`;
//! - extrusion, `S(u, v) = G(u) + v A`, `A` the extrusion vector, normal along `G' x A`.
//!
//! A generator a quadric sweeps is that quadric, its normal turned to the standard's: a line
//! along the axis gives a cylinder, square to it a plane, any other line a hyperboloid that is
//! the cone through the axis's nearest point within its throat radius; a circle centred within
//! the allowance of the axis a sphere, one in a plane through the axis a torus. An extruded
//! line is a plane, a circle or an ellipse whose section square to the vector is a circle
//! within the allowance a cylinder. A rational spline that is exactly a circle
//! ([`spline_circle`]) sweeps what that circle sweeps, its bound added. Each is a recognition,
//! with the deviation proved here: zero, or the bound named at its arm. Every other revolution
//! (of a NURBS curve or polyline, a conic that sweeps no quadric, a skew line) is the
//! procedural [`Revolution`], the one implementation, axis kept, as the pin's placed
//! revolution (`topology::swept::revolution_of`, `revolved`). Every other extrusion is the
//! exact NURBS form of the procedural [`Extrusion`], its net by rule (the same points at the
//! same `(u, v)`), as the pin's exact spline (`extrusion`, `extruded`). Where the surface is
//! unbounded along a direction (an extrusion's vector, a skew line's run) it is made over the
//! piece the face needs, from `reach`, a box certified to hold the face (its edges'
//! enclosures); with no box it is [`SweptError::Unbounded`], as is every surface that is no
//! quadric: a caller that cannot place a procedural face keeps its own form.

use core::f64::consts::TAU;
use core::fmt;
use std::sync::Arc;

use scx_curve::{Boosts, Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::Clamp;
use scx_num::error::ErrorKind;
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_num::{eft, fmath};
use scx_nurbs::Approach;

use crate::spline_circle::{SplineCircle, spline_circle};
use crate::{
    Cone, Cylinder, Definition, Extrusion, Plane, Procedural, ProceduralError, Revolution, Sphere,
    Surface, SurfaceError, Torus,
};

/// Why a swept surface is not made.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SweptError {
    /// No quadric, and the surface needs the box the face lies in (`reach`), which the caller
    /// did not give: a caller that cannot place a procedural face keeps its own form.
    Unbounded,
    /// An axis, vector or generator direction of no length, or a point not finite.
    Placement,
    /// The generator's curve refuses a form (a parabola's NURBS form, a hyperbola's pieces).
    Curve(CurveError),
    /// The surface's constructor refuses its numbers, or its inversion did not finish.
    Surface(SurfaceError),
    /// A revolved circle or ellipse that meets its axis: the face's boundary lies on the
    /// other half of the profile from the piece the file writes (row PF5745).
    Side,
}

impl SweptError {
    /// The error's kind.
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::Unbounded => ErrorKind::Unsupported,
            Self::Placement | Self::Side => ErrorKind::Refused,
            Self::Curve(e) => e.kind(),
            Self::Surface(e) => e.kind(),
        }
    }

    /// The error's stable name.
    #[must_use]
    pub fn name(&self) -> &'static str {
        match self {
            Self::Unbounded => "swept_unbounded",
            Self::Placement => "swept_placement",
            Self::Side => "swept_side",
            Self::Curve(e) => e.name(),
            Self::Surface(e) => e.name(),
        }
    }
}

impl fmt::Display for SweptError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Unbounded => {
                f.write_str("the swept surface is no quadric and has no box to be made over")
            }
            Self::Placement => {
                f.write_str("the swept surface's axis, vector or curve has no direction")
            }
            Self::Side => f.write_str(
                "the revolved face's boundary lies on the other side of the axis from its profile",
            ),
            Self::Curve(e) => write!(f, "{e}"),
            Self::Surface(e) => write!(f, "{e}"),
        }
    }
}

impl std::error::Error for SweptError {}

/// The swept curve as an analytic curve that runs the way the surface's `v` (a revolution's)
/// or `u` (an extrusion's) runs, the parameter of the middle of the piece the face uses where
/// the caller knows it, and that piece's parameters (low first).
#[derive(Debug, Clone)]
pub struct SweptCurve {
    /// The curve.
    pub curve: Curve,
    /// The middle of the piece used: the side of the axis and the normal are read there.
    pub mid: Option<f64>,
    /// The piece used (low, high): an open conic is swept over it alone.
    pub ends: Option<(f64, f64)>,
}

/// A swept surface and, where it is a recognised kind, the proved bound of its distance from
/// the swept surface (zero when exact); `None` for the exact swept surface itself.
pub type Swept = (Surface, Option<Length>);

type Made = Result<Swept, SweptError>;

/// What a recognition reads: how far (mm) a quadric may lie from the swept surface, how far a
/// face's corners may miss it, and the budget and stop of its proofs.
struct Rec<'a> {
    acc: f64,
    corners: f64,
    budget: &'a mut Budget,
    stop: &'a Stop,
}

fn refused(e: ProceduralError) -> SweptError {
    SweptError::Surface(SurfaceError::Procedural(e))
}

/// A frame's reference direction for an axis `z`: world `x`, or `y` where `z` is along `x`.
fn default_ref(z: Vec3) -> Vec3 {
    if z.cross(Vec3::X).normalized().is_some() {
        Vec3::X
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    }
}

/// The surface the generator `g` sweeps turning about the axis through `origin` along `axis`
/// (any length), ISO 10303-42's `SURFACE_OF_REVOLUTION`: the quadric it is where it is one
/// within `allowance` (the bound proved, the standard's normal), else the procedural
/// [`Revolution`]: a NURBS or conic generator's whole turn; a skew line's or an open conic's
/// over the piece the box `reach` (certified to hold the face, its points `corners`) needs.
/// A rational spline that is exactly a circle sweeps what that circle does, where that is a
/// quadric.
///
/// # Errors
///
/// [`SweptError::Unbounded`] for a surface that is no quadric with `reach` `None`;
/// [`SweptError::Placement`] for an axis of no direction or an origin not finite; the
/// [`Revolution`]'s and the quadrics' refusals (a generator on the axis, a conic in a plane
/// square to it) as [`SweptError::Surface`].
pub fn revolved(
    g: &SweptCurve,
    origin: Point3,
    axis: Vec3,
    allowance: Length,
    reach: Option<&Extent3d>,
    corners: &[Point3],
    budget: &mut Budget,
    stop: &Stop,
) -> Made {
    let both = [allowance; 2];
    revolved_apart(g, origin, axis, both, reach, corners, budget, stop)
}

/// [`revolved`] with an allowance for each of the two things it is asked about: how far a
/// quadric may lie from the swept surface to be read for it, and how far the face's `corners`
/// may miss the half of a whole conic they choose. A file that states a coarse accuracy says
/// the second, not the first.
///
/// # Errors
///
/// As [`revolved`].
pub fn revolved_apart(
    g: &SweptCurve,
    origin: Point3,
    axis: Vec3,
    [quadric, miss]: [Length; 2],
    reach: Option<&Extent3d>,
    corners: &[Point3],
    budget: &mut Budget,
    stop: &Stop,
) -> Made {
    if axis.normalized().is_none() || !origin.is_finite() {
        return Err(SweptError::Placement);
    }
    let rec = &mut Rec {
        acc: quadric.mm(),
        corners: miss.mm(),
        budget,
        stop,
    };
    let written = (origin, axis);
    // A rational spline that is exactly a circle sweeps what that circle sweeps, where that is
    // a quadric (the pin's `canonical`, PF1123); otherwise the spline is swept as written.
    if let Some((k, bound)) = circle_generator(g, rec)
        && let Ok(made) = revolve(&k, written, rec, None, &[])
    {
        return Ok(with_bound(made, bound));
    }
    revolve(g, written, rec, reach, corners)
}

/// The surface the generator `g` sweeps along the vector `a` (mm), ISO 10303-42's
/// `SURFACE_OF_LINEAR_EXTRUSION`: a line's plane, a conic's cylinder where its section is a
/// circle within `allowance`, else the exact NURBS form of the [`Extrusion`] over the piece of
/// `v` the box `reach` (certified to hold the face) needs.
///
/// # Errors
///
/// [`SweptError::Unbounded`] for a surface that is no quadric with `reach` `None`;
/// [`SweptError::Placement`] for a vector of no length or not finite; the [`Extrusion`]'s and
/// the quadrics' refusals as [`SweptError::Surface`] (a generator along the vector, a conic
/// whose plane holds it).
pub fn extruded(
    g: &SweptCurve,
    a: Vec3,
    allowance: Length,
    reach: Option<&Extent3d>,
    budget: &mut Budget,
    stop: &Stop,
) -> Made {
    if !a.is_finite() {
        return Err(SweptError::Placement);
    }
    let ah = a.normalized().ok_or(SweptError::Placement)?.as_vec();
    let rec = &mut Rec {
        acc: allowance.mm(),
        corners: allowance.mm(),
        budget,
        stop,
    };
    // As in [`revolved`]: a spline that is exactly a circle extrudes as that circle where that
    // is a cylinder (the pin's `canonical`, PF1123).
    if let Some((k, bound)) = circle_generator(g, rec)
        && let Ok(made) = extrude(&k, a, ah, rec, None)
    {
        return Ok(with_bound(made, bound));
    }
    extrude(g, a, ah, rec, reach)
}

/// A direction this close to parallel or square (as the sine or cosine of the angle) is taken
/// as exactly so: rounding of the written numbers, not a shape.
const FLAT: f64 = 16.0 * f64::EPSILON;

/// A sample's normal shorter than this fraction of its factors' product does not point.
const POINTS: f64 = 1e-6;

/// `d`, or 0 where it is within rounding of `scale` (a bound that rounding alone keeps
/// from 0 must not stop an exact surface counting as exact, as an offset of it needs).
///
/// What this covers, and only this: the storage rounding of a recognised quadric's own
/// frame and dimensions, `FLAT` (16 units in the last place) of the scale of the numbers
/// stored. A sphere's or torus's frame is a point and a unit direction in `f64`: its centre
/// cannot in general be put exactly on the written axis (the foot of a circle's centre
/// rounds to the coordinates' last place), as its unit direction cannot be exactly the
/// written ratios' (never counted). Either moves the surface by that rounding of where it
/// is stored, which is the representation's, not a deviation of the shape; counted, no
/// oblique torus or sphere would be exact and its closed-form offset would wait. It decides
/// nothing: whether a circle sweeps a sphere, a ring or a spindle, and its radii, come from
/// [`axis_offset`] of its centre against the written axis, before any frame is stored
/// (t2 1220zzL7). A procedural revolution evaluated about a foot far from the written point
/// is not covered: its displacement is carried unsnapped ([`revolve`]).
fn snapped(d: f64, scale: f64) -> f64 {
    if d <= FLAT * scale { 0.0 } else { d }
}

/// The conic's frame and its two semi-axis vectors (the second signed by its sense).
fn conic(c: &Curve) -> Option<(Frame, Vec3, Vec3)> {
    match c {
        Curve::Circle(k) => {
            let (f, r) = (*k.frame(), k.radius().mm());
            Some((
                f,
                f.x().as_vec() * r,
                f.y().as_vec() * (r * k.sense().sign()),
            ))
        }
        Curve::Ellipse(e) => {
            let f = *e.frame();
            let b = e.semi_y().mm() * e.sense().sign();
            Some((f, f.x().as_vec() * e.semi_x().mm(), f.y().as_vec() * b))
        }
        _ => None,
    }
}

/// An open conic's terms along its frame's `x` and `y`: `f t^2` and `k t` for a parabola
/// (`k = 2 f`, signed by its sense), `a cosh t` and `b sinh t` for a hyperbola (`b` signed).
#[derive(Clone, Copy)]
enum Open {
    Parabola { f: f64, k: f64 },
    Hyperbola { a: f64, b: f64 },
}

/// Most parameter step of one rational quadratic hyperbola piece: its middle weight
/// `cosh(step / 2)` stays near 1 (the pin's `HYPERBOLA_STEP`, `topology::swept`).
const HYPERBOLA_STEP: f64 = 1.0;

/// The parameters the pin probes an untrimmed profile at for its side of the axis
/// (`revolution_of`).
const PROBES: [f64; 8] = [-1.0, 0.0, 0.5, 1.0, 2.0, 3.0, 4.0, 5.0];

/// Most hyperbola pieces (the pin's `MAX_PIECES`): a longer profile is refused.
const MAX_PIECES: u32 = 64;

impl Open {
    /// The terms at `t`.
    fn terms(self, t: f64) -> (f64, f64) {
        match self {
            Self::Parabola { f, k } => (f * (t * t), k * t),
            Self::Hyperbola { a, b } => {
                let (sh, ch) = fmath::sinh_cosh(t);
                (a * ch, b * sh)
            }
        }
    }

    /// The parameter where the `y` term is `y`: the term is monotone in `t`, so this is the
    /// parameter of the curve's one point at that `y` (the pin's `planar_param`).
    fn param(self, y: f64) -> Option<f64> {
        let t = match self {
            Self::Parabola { k, .. } => y / k,
            Self::Hyperbola { b, .. } => fmath::asinh(y / b),
        };
        t.is_finite().then_some(t)
    }

    /// The parameters within `|t| <= T` of every point of the curve within `r` of its frame's
    /// origin: each term alone is at most `r` there.
    fn within(self, r: f64) -> Option<f64> {
        let t = match self {
            Self::Parabola { f, k } => (r / f).sqrt().min(r / k.abs()),
            Self::Hyperbola { a, b } => {
                if r < a {
                    return None;
                }
                fmath::acosh(r / a).min(fmath::asinh(r / b.abs()))
            }
        };
        t.is_finite().then_some(t)
    }

    /// The real roots, ascending, of `c + p X(t) + q Y(t)` (`X`, `Y` the terms): for a
    /// parabola a quadratic in `t`, for a hyperbola one in `e^t`.
    fn roots(self, c: f64, p: f64, q: f64) -> Vec<f64> {
        let mut out = match self {
            Self::Parabola { f, k } => quadratic(p * f, q * k, c),
            Self::Hyperbola { a, b } => {
                let (pa, qb) = (p * a, q * b);
                quadratic(0.5 * (pa + qb), c, 0.5 * (pa - qb))
                    .into_iter()
                    .filter(|&z| z > 0.0)
                    .map(fmath::ln)
                    .collect()
            }
        };
        out.retain(|t| t.is_finite());
        out.sort_by(f64::total_cmp);
        out
    }
}

/// The real roots of `a x^2 + b x + c` (a linear one where `a` is 0), each from the form
/// that does not cancel.
fn quadratic(a: f64, b: f64, c: f64) -> Vec<f64> {
    if a == 0.0 {
        return if b == 0.0 { Vec::new() } else { vec![-c / b] };
    }
    let disc = b * b - 4.0 * a * c;
    if disc < 0.0 {
        return Vec::new();
    }
    let q = -0.5 * (b + disc.sqrt().copysign(b));
    if q == 0.0 {
        return vec![0.0];
    }
    vec![q / a, c / q]
}

/// The frame and terms of a parabola or a hyperbola.
fn open(c: &Curve) -> Option<(Frame, Open)> {
    match c {
        Curve::Parabola(p) => {
            let f = p.focal().mm();
            Some((
                *p.frame(),
                Open::Parabola {
                    f,
                    k: 2.0 * f * p.sense().sign(),
                },
            ))
        }
        Curve::Hyperbola(h) => Some((
            *h.frame(),
            Open::Hyperbola {
                a: h.semi_x().mm(),
                b: h.semi_y().mm() * h.sense().sign(),
            },
        )),
        _ => None,
    }
}

/// An open conic over `range` as one exact NURBS curve (the pin's `bounded` of a parabola
/// or hyperbola profile): a parabola its quadratic Bezier on its own parameter (the pin's
/// `parabola_spline`), a hyperbola rational quadratic pieces of at most [`HYPERBOLA_STEP`]
/// each, knots at their ends' parameters (`hyperbola_spline`), each piece the curve's own
/// form ([`Boosts::spline`]). A hyperbola of more than [`MAX_PIECES`] pieces is refused,
/// as the pin's is.
fn open_nurbs(c: &Curve, range: Extent1d) -> Result<Curve, SweptError> {
    let bad = || {
        refused(ProceduralError::Range {
            min: range.min(),
            max: range.max(),
        })
    };
    match c {
        Curve::Parabola(_) => c
            .nurbs_form(range)
            .map(|f| Curve::Nurbs(f.curve))
            .map_err(SweptError::Curve),
        Curve::Hyperbola(h) => {
            let pieces = Boosts::covering(range, HYPERBOLA_STEP, MAX_PIECES).ok_or_else(bad)?;
            let n = pieces.spline(h).map_err(SweptError::Curve)?;
            Ok(Curve::Nurbs(Arc::new(n)))
        }
        _ => Err(bad()),
    }
}

/// The range an open conic generator `g` is swept over: the file's trimmed piece where it
/// trims it (the pin's `trimmed_range`), else the parameters `t0..t1` the face can need.
fn open_range(g: &SweptCurve, t0: f64, t1: f64) -> Result<Extent1d, SweptError> {
    let (lo, hi) = g.ends.unwrap_or_else(|| (t0.min(t1), t0.max(t1)));
    Extent1d::new(lo, hi).ok_or_else(|| refused(ProceduralError::Range { min: lo, max: hi }))
}

/// The parameters of an open conic generator `g` that an extrusion along `a` needs for a
/// face in the box `bx`: each point of the face slides along `a` onto the conic's plane
/// (the pin's `extrusion`, `onto`), and the slide is affine, so the face's points land within
/// the `y` range of the box's corners'; `y` is monotone in the parameter ([`Open::param`]).
fn open_extruded(
    g: &SweptCurve,
    f: &Frame,
    o: Open,
    a: Vec3,
    bx: &Extent3d,
) -> Result<Extent1d, SweptError> {
    if g.ends.is_some() {
        return open_range(g, 0.0, 0.0);
    }
    let n = f.z().as_vec();
    let an = a.dot(n);
    if an.abs() <= FLAT * a.length() {
        return Err(refused(ProceduralError::Flat));
    }
    let y = f.y().as_vec();
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for p in bx.corners() {
        let w = p - f.origin();
        let at = (w - a * (w.dot(n) / an)).dot(y);
        (lo, hi) = (lo.min(at), hi.max(at));
    }
    let ends = o.param(lo).zip(o.param(hi));
    let (t0, t1) = ends.ok_or_else(|| refused(ProceduralError::NotFinite))?;
    open_range(g, t0, t1)
}

/// The parameters of an open conic generator `g` that a revolution about the axis through
/// `c` along unit `v` needs for a face in the box `bx` with points `corners`, as the pin's
/// `revolution_of` bounds it: the trimmed piece where the file trims it; else every
/// parameter whose point turns into the box (a turn keeps the distance from `c`, so within
/// the box's farthest corner's; [`Open::within`]), cut where the generator crosses the
/// plane through the axis square to its side `e` (the pin's `crossing`: beyond it the
/// surface folds back over itself). The side is the one the face is on: the radial
/// direction of the generator's point where the face's corner farthest from the axis turns
/// onto it (the pin's `param`, on whichever side of the axis the generator lands nearer,
/// the first probe's side on a tie), or with no corner, of the farthest of the pin's probes.
fn open_revolved(
    g: &SweptCurve,
    f: &Frame,
    o: Open,
    (c, v): (Point3, Vec3),
    bx: &Extent3d,
    corners: &[Point3],
) -> Result<Extent1d, SweptError> {
    if g.ends.is_some() {
        return open_range(g, 0.0, 0.0);
    }
    let radial = |w: Vec3| w - v * w.dot(v);
    let (fo, fx, fy) = (f.origin(), f.x().as_vec(), f.y().as_vec());
    let point = |t: f64| {
        let (x, y) = o.terms(t);
        fo + fx * x + fy * y
    };
    let far = bx
        .corners()
        .iter()
        .map(|&p| (p - c).length())
        .fold(0.0, f64::max);
    let reach = far + (fo - c).length();
    let t_max = o.within(reach).ok_or_else(|| {
        refused(ProceduralError::Range {
            min: 0.0,
            max: reach,
        })
    })?;
    // The pin's probes: the trimmed middle, else a few fixed parameters; the farthest from
    // the axis says the side.
    let (probe, e0) = g
        .mid
        .as_ref()
        .map_or(&PROBES[..], core::slice::from_ref)
        .iter()
        .map(|&t| (t, radial(point(t) - c)))
        .fold((0.0, Vec3::ZERO), |best, (t, r)| {
            if r.length() > best.1.length() {
                (t, r)
            } else {
                best
            }
        });
    let e0 = e0
        .normalized()
        .ok_or_else(|| refused(ProceduralError::OnAxis))?
        .as_vec();
    let landed = corners
        .iter()
        .map(|&q| (q, radial(q - c).length()))
        .fold(None, |best: Option<(Point3, f64)>, (q, r)| match best {
            Some((_, b)) if b >= r => best,
            _ => Some((q, r)),
        })
        .and_then(|(q, r)| {
            let h = (q - c).dot(v);
            [e0, -e0]
                .into_iter()
                .filter_map(|side| {
                    let at = c + v * h + side * r;
                    let t = o.param((at - fo).dot(fy))?;
                    Some((t, (point(t) - at).length()))
                })
                .fold(None, |best: Option<(f64, f64)>, (t, d)| match best {
                    Some((_, b)) if b <= d => best,
                    _ => Some((t, d)),
                })
        });
    let t_ref = landed.map_or(probe, |(t, _)| t).clamp(-t_max, t_max);
    let e = radial(point(t_ref) - c)
        .normalized()
        .map_or(e0, UnitVec3::as_vec);
    let roots = o.roots((fo - c).dot(e), fx.dot(e), fy.dot(e));
    let lo = roots
        .iter()
        .copied()
        .filter(|&t| t < t_ref)
        .fold(-t_max, f64::max);
    let hi = roots
        .iter()
        .copied()
        .filter(|&t| t > t_ref)
        .fold(t_max, f64::min);
    open_range(g, lo, hi)
}

/// A side's arc `(lo, hi)` on the generator, and where the face's boundary lies on both
/// halves of the conic (its piece unwritten), both halves' arcs, the side's first.
type SideArc = ((f64, f64), Option<[(f64, f64); 2]>);

/// The centre of the circle or ellipse `g` (`None` for another curve): heights along a
/// revolved conic's axis are read over it ([`RevolvedHalf::crossing`]).
#[must_use]
pub fn conic_centre(g: &SweptCurve) -> Option<Point3> {
    conic(&g.curve).map(|(f, _, _)| f.origin())
}

/// The offset of `p` from the axis through `c` along the written ratios `u` (any length):
/// the part of `p - c` square to `u`, `((u x d) x u) / (u . u)`. `u` is first scaled by a
/// power of two to a largest part of one (exactly), `d = p - c` is kept exactly as two
/// parts ([`eft::two_sum`]) and each product sum is compensated ([`dot2`]). The offset is
/// then good to a few units in its own last place plus an absolute part of about
/// `16 eps^2 |p - c|`, the rounding of the compensated sums before they cancel: a projection
/// by the rounded unit axis has `eps |p - c|` instead (t2 1220zzL3, 1220zzL4). Ratios of any
/// finite size, subnormal ones too, are scaled first. Where the parts of `p - c` are below
/// about `1e-290` the products underflow and the compensation is lost: the absolute part then
/// grows by up to `32` of the smallest subnormal, a few `1e-322` (t2 1220zzL6). For points
/// whose parts are below `1e150` in size (STEP's numbers are far smaller); `None` for a zero
/// or non-finite `u`, or where the arithmetic overflows.
#[must_use]
pub fn axis_offset(p: Point3, c: Point3, u: Vec3) -> Option<Vec3> {
    let big = u.x.abs().max(u.y.abs()).max(u.z.abs());
    if !(big > 0.0 && big.is_finite()) {
        return None;
    }
    // Subnormal ratios first made normal by `2^64` (exact).
    let (u, big) = if big < f64::MIN_POSITIVE {
        let up = f64::from_bits((1023 + 64) << 52);
        (u * up, big * up)
    } else {
        (u, big)
    };
    // The power of two that takes `big` into [1, 2), so the scaling is exact and `u . u`
    // lies in [1, 12].
    let exponent = ((big.to_bits() >> 52) & 0x7ff) as i64 - 1023;
    let u = u * f64::from_bits(((1023 - exponent).max(1) as u64) << 52);
    let [(hx, lx), (hy, ly), (hz, lz)] =
        [(p.x, c.x), (p.y, c.y), (p.z, c.z)].map(|(p, c)| eft::two_sum(p, -c));
    let w = Vec3::new(
        dot2(&[(u.y, hz), (u.y, lz), (-u.z, hy), (-u.z, ly)]),
        dot2(&[(u.z, hx), (u.z, lx), (-u.x, hz), (-u.x, lz)]),
        dot2(&[(u.x, hy), (u.x, ly), (-u.y, hx), (-u.y, lx)]),
    );
    let uu = dot2(&[(u.x, u.x), (u.y, u.y), (u.z, u.z)]);
    let r = Vec3::new(
        dot2(&[(w.y, u.z), (-w.z, u.y)]),
        dot2(&[(w.z, u.x), (-w.x, u.z)]),
        dot2(&[(w.x, u.y), (-w.y, u.x)]),
    ) * (1.0 / uu);
    (uu > 0.0 && r.is_finite()).then_some(r)
}

/// `made` about a foot `slip` off the written axis: each point turned moves by at most twice
/// that (`|(I - R) s|`), added to the bound unless it is the storage rounding of a frame of
/// numbers of size `stored` ([`snapped`]).
fn framed(made: (Surface, Option<Length>), slip: f64, stored: f64) -> (Surface, Option<Length>) {
    let moved = snapped(2.0 * slip, stored);
    if moved > 0.0 {
        with_bound(made, moved)
    } else {
        made
    }
}

/// `u x (p - c)` exactly ([`Expansion`]: its terms carry their own exponents, so no product
/// overflows or underflows). `None` for a coordinate that is not finite.
fn cross_exact(p: Point3, c: Point3, u: Vec3) -> Option<[Expansion; 3]> {
    if !(p.to_vec().is_finite() && c.to_vec().is_finite() && u.is_finite()) {
        return None;
    }
    let d = [(p.x, c.x), (p.y, c.y), (p.z, c.z)].map(|(p, c)| Expansion::difference(p, c));
    let [dx, dy, dz] = &d;
    let minor = |a: f64, y: &Expansion, b: f64, x: &Expansion| {
        y.mul(&Expansion::of(a)).sub(&x.mul(&Expansion::of(b)))
    };
    Some([
        minor(u.y, dz, u.z, dy),
        minor(u.z, dx, u.x, dz),
        minor(u.x, dy, u.y, dx),
    ])
}

/// Whether `p` lies exactly on the line through `c` along `u`: `u x (p - c)` is exactly
/// zero ([`cross_exact`]).
fn on_line(p: Point3, c: Point3, u: Vec3) -> bool {
    cross_exact(p, c, u).is_some_and(|w| w.iter().all(|x| x.sign() == 0))
}

/// How the distance of `p` from the axis through `c` along `u` compares with `r`, exactly:
/// the sign of `|u x (p - c)|^2 - r^2 |u|^2`, the same for any scale of `u` (t2 1220zzLF).
/// `None` only for a number that is not finite. A circle is a ring's only where this is
/// `Greater` and meets the axis twice only where it is `Less` (t2 1220zzL9): equality, a
/// horn, is never decided by a rounded length.
fn beyond(p: Point3, c: Point3, u: Vec3, r: f64) -> Option<core::cmp::Ordering> {
    if !r.is_finite() {
        return None;
    }
    let square = |[x, y, z]: &[Expansion; 3]| x.mul(x).add(&y.mul(y)).add(&z.mul(z));
    let far = square(&cross_exact(p, c, u)?);
    let ru = [u.x, u.y, u.z].map(|x| Expansion::of(x).mul(&Expansion::of(r)));
    Some(far.sub(&square(&ru)).sign().cmp(&0))
}

/// `sum a b` as if in twice the working precision, then rounded (Ogita, Rump and Oishi's
/// `Dot2`).
fn dot2(terms: &[(f64, f64)]) -> f64 {
    let (mut s, mut e) = (0.0, 0.0);
    for &(a, b) in terms {
        let (p, pe) = eft::two_prod(a, b);
        let (t, te) = eft::two_sum(s, p);
        s = t;
        e += pe + te;
    }
    s + e
}

/// How far the rounding of a few products and sums of vectors of length up to `scale` may
/// take a distance computed from them: 64 units in the last place of `scale`, far below any
/// allowance (t2 1220zzKZ).
fn rounding(scale: f64) -> f64 {
    64.0 * f64::EPSILON * scale
}

/// The arc of the circle or ellipse `g` on the face's side of the axis through `c` along unit
/// `v`, from where it meets the axis to where it meets it again (the pin's `conic_side_arc`, as
/// `revolution_of` reads the side), run the conic's own way, and whether the face's boundary
/// lies on both halves of the conic (an unwritten side the boundary leaves open). Only for a
/// conic in a plane through the axis, within `acc` over its height, whose arc ends on the axis
/// within `acc`: a conic off that plane keeps its whole turn (it never meets the axis however
/// its offset along one way reads; t2 1218zzFE, placement-free since 1218zzFH).
///
/// The side `e`: where the file writes the piece used (`g.mid`, a trimmed profile), the radial
/// way of the generator at its middle, kept (the pin's arc is the one round the trimmed range,
/// `conic_side_arc`'s `near`). The face's boundary then only has to agree: its farthest corner
/// from the axis turned onto the profile's plane off that arc by more than `acc`, and turned
/// onto the other side on the conic, is a boundary on the other half and refuses
/// ([`SweptError::Side`]).
///
/// A whole generator (no piece written) has its side read from the face's boundary, as the
/// pin's `revolution_of` reads it, but only where the boundary tells the halves apart: the
/// half whose arc holds every corner turned onto it within `acc`, where one does and the
/// other does not. Where both hold them (a symmetric conic, or a tilted ellipse centred on
/// the axis whose face is bounded at its centre's height, where the two halves are equally
/// wide), the boundary says nothing and the side is the generator's own, the farthest of
/// the pin's [`PROBES`], and both halves' arcs are given, for the caller to decide from the
/// face's senses and its neighbours ([`revolved_halves`]). A symmetric conic is no
/// exception: its halves sweep one locus, but their parameterizations give it opposite
/// normals, so a face's senses select opposite parts of it (t2 1218zzHF). Comparing the two
/// turnings' rounded residuals there chose a half by the last bit of a vertex: a reflected
/// solid (t2 1218zzGS, row PF5745).
/// Where neither half holds them, the nearer turning of the farthest corner (the pin's
/// reading).
///
/// The conic's offset along `e` is `s0 + m cos(t - phi)`, zero at `phi +- acos(-s0 / m)`, the
/// copy of `phi` nearest the side's parameter taken. `None` where the conic does not cross the
/// axis's line along `e` (or only touches it). Where the turn starts is not chosen here: the
/// face's bounds may cross it (the pin's form is periodic; rows PF5811, PF5745), and its inner
/// bounds are run the way its outer bound says.
fn side_arc(
    g: &SweptCurve,
    (c, u): (Point3, Vec3),
    corners: &[Point3],
    acc: f64,
) -> Result<Option<SideArc>, SweptError> {
    let Some((f, a, b)) = conic(&g.curve) else {
        return Ok(None);
    };
    // A circle no nearer the written axis than its radius, exactly ([`beyond`]), never meets
    // it but at a touch: a horn or a ring keeps its whole turn, however the ratios are
    // scaled; no rounded ratio at the pole decides (t2 1220zzL9).
    if let Curve::Circle(k) = &g.curve
        && beyond(f.origin(), c, u, k.radius().mm()) != Some(core::cmp::Ordering::Less)
    {
        return Ok(None);
    }
    let Some(v) = u.normalized().map(UnitVec3::as_vec) else {
        return Ok(None);
    };
    // Everything below is read relative to the foot of the conic's centre on the axis: the
    // centre `fo`, its points, the corners (from the centre, so differenced where they are
    // written) and the corners turned onto a meridian. No point is made in world space,
    // whose rounding far from the origin could decide (t2 1220zzKY), and no length is the
    // axis's point's distance, however far along the axis it is written (t2 1220zzL1): the
    // centre's offset from the axis is [`axis_offset`]'s, from the axis's written ratios
    // (t2 1220zzL3).
    let radial = |w: Vec3| w - v * w.dot(v);
    let Some(fo) = axis_offset(f.origin(), c, u) else {
        return Ok(None);
    };
    // In a plane through the axis: the axis's points level with the conic (within its larger
    // semi-axis `r` of its centre's height) within the allowance of the conic's plane, at most
    // `|radial(fo - c) . n| + r |n . v|` off it. Read in the conic's own place about the axis,
    // so the same for any origin along the axis.
    let Some(n) = a.cross(b).normalized() else {
        return Ok(None);
    };
    let n = n.as_vec();
    let r = a.length().max(b.length());
    if (fo.dot(n)).abs() + r * (n.dot(v)).abs() > acc {
        return Ok(None);
    }
    // The conic's point at `t` and the angle of `w`'s direction in its own affine frame
    // ([`parameter_of`]), both relative to `c`.
    let point = |t: f64| fo + a * fmath::cos(t) + b * fmath::sin(t);
    let angle = |w: Vec3| {
        let w = w - fo;
        fmath::atan2(w.dot(b) / b.dot(b), w.dot(a) / a.dot(a))
    };
    let (probe, e0) = g
        .mid
        .as_ref()
        .map_or(&PROBES[..], core::slice::from_ref)
        .iter()
        .map(|&t| (t, radial(point(t))))
        .fold((0.0, Vec3::ZERO), |best, (t, r)| {
            if r.length() > best.1.length() {
                (t, r)
            } else {
                best
            }
        });
    let Some(e0) = e0.normalized() else {
        return Ok(None);
    };
    let e0 = e0.as_vec();
    // The arc on the side `e`, its middle the copy of `phi` nearest `near`.
    let arc = |e: Vec3, near: f64| {
        let (s0, ca, cb) = (fo.dot(e), a.dot(e), b.dot(e));
        let m = fmath::hypot(ca, cb);
        let ratio = -s0 / m;
        if !(m > 0.0 && (-1.0..=1.0).contains(&ratio)) {
            return None;
        }
        let half = fmath::acos(ratio);
        let phi = fmath::atan2(cb, ca);
        let centre = phi + ((near - phi) / TAU).round() * TAU;
        (centre.is_finite() && half > 0.0).then_some((centre - half, centre + half))
    };
    // How far `p` is from the arc `(lo, hi)`: from its point at the same angle where that
    // lies on the arc, else from the nearer pole.
    let off_arc = |(lo, hi): (f64, f64), p: Vec3| {
        let to_pole = (point(lo) - p).length().min((point(hi) - p).length());
        let t = lo + (angle(p) - lo).rem_euclid(TAU);
        if t <= hi {
            (point(t) - p).length()
        } else {
            to_pole
        }
    };
    // Each corner as its height over the foot and its radius; the farthest from the axis.
    let meridian: Vec<(f64, f64)> = corners
        .iter()
        .map(|&q| {
            let w = (q - f.origin()) + fo;
            (w.dot(v), radial(w).length())
        })
        .collect();
    let far = meridian
        .iter()
        .copied()
        .fold(None, |best: Option<(f64, f64)>, (h, r)| match best {
            Some((_, d)) if d >= r => best,
            _ => Some((h, r)),
        });
    let at = |side: Vec3, (h, r): (f64, f64)| v * h + side * r;
    // The parameter of the farthest corner turned onto `side`, else the probe's.
    let landed = |side: Vec3| far.map_or(probe, |f| angle(at(side, f)));
    // How far the rounding of the vectors above may take a distance from them: a corner
    // within the allowance and this of a side is not excluded by it, so a comparison left
    // unresolved at the allowance never picks a half; both are given, and the face's shell
    // decides ([`revolved_halves`], t2 1220zzKZ).
    let slack = rounding(
        fo.length()
            + r
            + meridian
                .iter()
                .map(|&(h, d)| h.abs() + d)
                .fold(0.0, f64::max),
    );
    // Whether the arc on `side` may hold every corner turned onto it: no corner is farther
    // from it than the allowance by more than the rounding.
    let holds = |side: Vec3| {
        !meridian.is_empty()
            && arc(side, landed(side)).is_some_and(|s| {
                meridian
                    .iter()
                    .all(|&m| off_arc(s, at(side, m)) <= acc + slack)
            })
    };
    let (t_ref, either) = match g.mid {
        Some(_) => (probe, None),
        None => match (holds(e0), holds(-e0)) {
            // Both halves hold the boundary: both arcs are given ([`revolved_halves`]).
            (true, true) => (
                landed(e0),
                arc(e0, landed(e0))
                    .zip(arc(-e0, landed(-e0)))
                    .map(|(p, q)| [p, q]),
            ),
            (true, false) => (landed(e0), None),
            (false, true) => (landed(-e0), None),
            (false, false) => {
                let nearer = far.and_then(|f| {
                    [e0, -e0]
                        .into_iter()
                        .map(|side| {
                            let p = at(side, f);
                            let t = angle(p);
                            (t, (point(t) - p).length())
                        })
                        .fold(None, |best: Option<(f64, f64)>, (t, d)| match best {
                            Some((_, b)) if b <= d => best,
                            _ => Some((t, d)),
                        })
                });
                (nearer.map_or(probe, |(t, _)| t), None)
            }
        },
    };
    let e = radial(point(t_ref))
        .normalized()
        .map_or(e0, UnitVec3::as_vec);
    let Some((lo, hi)) = arc(e, t_ref) else {
        return Ok(None);
    };
    let on_axis = |t: f64| radial(point(t)).length() <= acc;
    if !(on_axis(lo) && on_axis(hi)) {
        return Ok(None);
    }
    // A written piece's side, against the boundary: the farthest corner turned onto the
    // profile's plane on this side lies on the arc, or turned onto the other side it does not
    // lie on the conic.
    if let (Some(_), Some(f)) = (g.mid, far) {
        let on_conic = |p: Vec3| (point(angle(p)) - p).length() <= acc;
        if off_arc((lo, hi), at(e, f)) > acc && on_conic(at(-e, f)) {
            return Err(SweptError::Side);
        }
    }
    Ok(Some(((lo, hi), either)))
}

/// A half of a whole circle or ellipse that meets its axis, from pole to pole, run the
/// conic's own way: one of the two [`revolved_halves`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RevolvedHalf {
    lo: f64,
    hi: f64,
}

impl RevolvedHalf {
    /// The parameter of its middle: `g` with this for its written piece (`SweptCurve::mid`)
    /// turns this half ([`revolved`]).
    #[must_use]
    pub fn mid(&self) -> f64 {
        0.5 * (self.lo + self.hi)
    }

    /// Where this half crosses the plane square to the axis through `c` along the written
    /// ratios `u` at `height` along the axis over the conic's centre ([`conic_centre`]),
    /// against the circle of `radius` about the axis there: [`Crossing::At`] with whether the
    /// generator runs the way of the axis, where it crosses once between its poles, plainly
    /// across the plane, within `acc` of the circle however the rounding fell;
    /// [`Crossing::Off`] where it crosses so but off the circle by more than `acc` however it
    /// fell, or where no point of the whole surface is that far from the axis (the rim is not
    /// on this half); [`Crossing::Unknown`] otherwise.
    ///
    /// The plane meets the conic `f + a cos t + b sin t` where `(a.v) cos t + (b.v) sin t`
    /// is the height over `f`: at most two angles `psi +- acos(height / m)`; this half holds
    /// those between its poles. The rim is given by its height over the conic's centre and its
    /// radius, and the conic is read about the foot of its centre on the axis
    /// ([`axis_offset`]), so no point is made far from it, no azimuth has a say (t2
    /// 1220zzKS), and nothing is the axis's point's distance (t2 1220zzL1, 1220zzL3). Both
    /// angles are enclosed, each by its height's miss (with the rounding of the conic's own
    /// size) over a lower bound of the rise across the enclosure, not its value at the angle
    /// found, the rise bounded down and its change bounded up past their rounding. One must
    /// lie plainly on this half's side of the axis (its middle's) and the other plainly on
    /// the other's, read from the sign of the point's offset over the enclosure, not from the
    /// stored poles; and the distance from the axis is bounded over the enclosure with the
    /// rounding of the conic's own size: whatever that leaves unsettled says nothing (t2
    /// 1220zzL4, 1220zzL6). The rounding is never allowance: `At` and `Off` hold however it
    /// fell.
    #[must_use]
    pub fn crossing(
        &self,
        g: &SweptCurve,
        c: Point3,
        u: Vec3,
        height: f64,
        radius: f64,
        acc: f64,
    ) -> Crossing {
        let Some(v) = u.normalized().map(UnitVec3::as_vec) else {
            return Crossing::Unknown;
        };
        let Some((f, a, b)) = conic(&g.curve) else {
            return Crossing::Unknown;
        };
        let Some(fr) = axis_offset(f.origin(), c, u) else {
            return Crossing::Unknown;
        };
        let radial = |w: Vec3| w - v * w.dot(v);
        let point = |t: f64| fr + a * fmath::cos(t) + b * fmath::sin(t);
        let (av, bv) = (a.dot(v), b.dot(v));
        // `|a| + |b|` bounds the conic's reach from its centre and its curvature `|w''|`,
        // orthogonal or not.
        let size = a.length() + b.length();
        let eps = f64::EPSILON;
        // The offset's own absolute part ([`axis_offset`]).
        let tiny = 16.0 * eps * eps * (f.origin() - c).length();
        // The rounding of a point of the conic from the foot and of its distance from the
        // axis, its own size's: `a` and `b` as stored (one unit in the last place each),
        // `cos` and `sin` (one each), the two products and two sums (four), the projection
        // on the unit axis, itself unit within two, and the length (six): under 16 units of
        // `|fr| + |a| + |b|`, with one of `radius` for the difference, which is exact where
        // the two are within a factor of two of each other (Sterbenz).
        let er = 16.0 * eps * (fr.length() + size) + eps * radius + tiny;
        // The rounding of the height's miss, its value read with it.
        let eh = rounding(fr.length() + size + height.abs()) + tiny;
        // The rounding of `a . v`, `b . v` and so of the rise and of `m`.
        let es = 16.0 * eps * size;
        // No point of the whole surface is as far from the axis as the rim: off both halves.
        let widest = radial(fr).length() + fmath::hypot(radial(a).length(), radial(b).length());
        if radius - widest > acc + er {
            return Crossing::Off;
        }
        let m = fmath::hypot(av, bv);
        let ratio = height / m;
        if !(m > 0.0 && ratio.abs() < 1.0) {
            return Crossing::Unknown;
        }
        // This half's side of the axis: its middle's radial direction, which turns by at
        // most `tilt` with the rounding of that offset (nothing where it is not plainly off
        // the axis).
        let middle = radial(point(self.mid()));
        let Some(side) = middle.normalized().map(UnitVec3::as_vec) else {
            return Crossing::Unknown;
        };
        if middle.length() <= 4.0 * er {
            return Crossing::Unknown;
        }
        let tilt = 2.0 * er / middle.length() + 4.0 * eps;
        // Each of the two angles where the plane meets the conic, enclosed: the height's
        // miss there `r` (rounding added) and the rise `|h'|` (bounded down) give the root
        // within `d = 2 r / |h'|` wherever `m d` (`m` bounded up, `|h''| <= m`) is at most
        // half the rise, so the rise holds its sign across and the root is simple. Each
        // root's side is the sign of its point's offset along `side` over that, not its
        // angle against the stored poles: one plainly on this side, the other plainly on
        // the other.
        let (psi, half) = (fmath::atan2(bv, av), fmath::acos(ratio));
        let roots = [psi - half, psi + half].map(|t| {
            let (cos, sin) = (fmath::cos(t), fmath::sin(t));
            let rise = bv * cos - av * sin;
            let low = rise.abs() - es;
            let d = 2.0 * ((av * cos + bv * sin - height).abs() + eh) / low;
            if !(low > 0.0 && (m + es) * d <= 0.5 * low) {
                return None;
            }
            // The point and its slope both taken square to the axis before the side is
            // read, so no height times the side's own tilt off square has a say (t2
            // 1220zzL7); the side's turn, the slope's rounding and the curvature bounded.
            let off = radial(point(t));
            let at = off.dot(side);
            let slope = radial(b * cos - a * sin).dot(side).abs() + es;
            let spread = er + off.length() * tilt + slope * d + 0.5 * size * d * d;
            let on = if at > spread {
                Some(true)
            } else if at < -spread {
                Some(false)
            } else {
                None
            };
            Some((t, rise, d, on?))
        });
        let ([Some((t, rise, d, true)), Some((_, _, _, false))]
        | [Some((_, _, _, false)), Some((t, rise, d, true))]) = roots
        else {
            return Crossing::Unknown;
        };
        // The conic's distance from the axis there, from the foot, and how far it may be
        // from the distance at the root: the slope's radial part over `d`, the curvature
        // over `d^2 / 2`, and the rounding.
        let (cos, sin) = (fmath::cos(t), fmath::sin(t));
        let slope = radial(b * cos - a * sin).length() + es;
        let spread = er + slope * d + 0.5 * size * d * d;
        let miss = (radial(point(t)).length() - radius).abs();
        // Decided against the allowance itself: within it or beyond it however the
        // rounding fell, else nothing (t2 1220zzL4).
        if miss + spread <= acc {
            Crossing::At(rise > 0.0)
        } else if miss - spread > acc {
            Crossing::Off
        } else {
            Crossing::Unknown
        }
    }
}

/// Where a [`RevolvedHalf`] crosses a rim's plane ([`RevolvedHalf::crossing`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Crossing {
    /// Once, on the rim's circle within the allowance: whether the generator runs the way
    /// of the axis there.
    At(bool),
    /// Once, off the rim's circle by more than the allowance: the rim is not on this half.
    Off,
    /// Not once between the poles, or along the plane: the half says nothing.
    Unknown,
}

/// The two halves of the circle or ellipse `g` that a face of the surface [`revolved`] makes
/// turning `g` about the axis through `c` along `v`, its corners `corners`, allowance `acc`
/// mm, may lie on: where `g` meets the axis, its piece is unwritten (`mid` `None`), and the
/// face's boundary lies on both halves within `acc` (it does not say which half is turned).
/// The half [`revolved`] turns first. The halves' parameterizations give their surfaces
/// opposite normals where they meet (a symmetric conic's halves sweep one locus), so the
/// face's senses select a different part on each: the caller decides from the face's
/// neighbours, then gives the half's [`RevolvedHalf::mid`] as the written piece (row
/// PF5745, t2 1218zzHF). `None` where the boundary tells the halves apart or nothing does.
#[must_use]
pub fn revolved_halves(
    g: &SweptCurve,
    c: Point3,
    v: Vec3,
    corners: &[Point3],
    acc: f64,
) -> Option<[RevolvedHalf; 2]> {
    let (_, halves) = side_arc(g, (c, v), corners, acc).ok().flatten()?;
    halves.map(|h| h.map(|(lo, hi)| RevolvedHalf { lo, hi }))
}

/// The parameter of `g` at its point nearest `p` (for a conic, the angle of `p`'s direction
/// in the conic's own affine frame).
pub fn parameter_of(g: &Curve, p: Point3) -> Option<f64> {
    if let Curve::Line(l) = g {
        let d = l.direction();
        return Some((p - l.origin()).dot(d) / d.dot(d));
    }
    if let Some((f, o)) = open(g) {
        return o.param((p - f.origin()).dot(f.y().as_vec()));
    }
    let (f, a, b) = conic(g)?;
    let w = p - f.origin();
    Some(fmath::atan2(w.dot(b) / b.dot(b), w.dot(a) / a.dot(a)))
}

/// A point of the generator and the standard's normal of the surface there (not unit), from
/// `normal(point, tangent)`: at the middle of the trimmed piece where the file trims the
/// curve, else at the first of a few fixed parameters where the normal points. `None` where
/// none does.
fn sample(g: &SweptCurve, normal: impl Fn(Point3, Vec3) -> (Vec3, f64)) -> Option<(Point3, Vec3)> {
    const FIXED: [f64; 6] = [0.0, 0.5, -0.5, 1.0, -1.0, 2.0];
    g.mid.into_iter().chain(FIXED).find_map(|t| {
        let j = g.curve.jet::<1>(t, Approach::Above);
        let (n, scale) = normal(j.point, j.d[0]);
        (scale > 0.0 && n.length() > POINTS * scale).then_some((j.point, n))
    })
}

/// The kind `make` builds, its sense chosen so its normal at the foot of `at` agrees with the
/// standard's normal `iso` there.
fn oriented(
    make: impl Fn(Sense) -> Result<Surface, SurfaceError>,
    at: Point3,
    iso: Vec3,
    rec: &mut Rec<'_>,
) -> Result<Surface, SweptError> {
    let s = make(Sense::Forward).map_err(SweptError::Surface)?;
    let foot = s
        .invert(at, None, None, rec.budget, rec.stop)
        .map_err(SweptError::Surface)?
        .into_foot();
    match s.normal(foot.at, [Approach::Above; 2]) {
        Some(n) if n.as_vec().dot(iso) < 0.0 => make(Sense::Reversed).map_err(SweptError::Surface),
        _ => Ok(s),
    }
}

/// The span of `bx` along `a`: the least and greatest `p . a` over its points.
fn span(bx: &Extent3d, a: Vec3) -> (f64, f64) {
    let (lo, hi) = (bx.min(), bx.max());
    let mut out = (0.0, 0.0);
    for (l, h, k) in [(lo.x, hi.x, a.x), (lo.y, hi.y, a.y), (lo.z, hi.z, a.z)] {
        out.0 += (l * k).min(h * k);
        out.1 += (l * k).max(h * k);
    }
    out
}

/// The exact NURBS form of the procedural surface `def` over its whole domain (a revolution's
/// turn, the generator's range, an extrusion's `v`), periodic where it closes: the net
/// [`Procedural::to_nurbs`] builds by rule, so the file's surface exactly, with no deviation.
/// The build's gaps and pcurves read a NURBS face; a procedural one would wait there.
fn exact(def: impl Into<Definition>) -> Made {
    let p = Procedural::new(def).map_err(refused)?;
    let over = p.domain().working(Clamp::Sample, Clamp::Sample);
    let n = p
        .to_nurbs(&over)
        .map_err(SweptError::Surface)?
        .with_periods();
    Ok((Surface::Nurbs(Arc::new(n)), None))
}

/// The procedural [`Revolution`] `r`, the one implementation of a revolution that sweeps no
/// quadric: its axis kept for the seams and closed forms that read it (ruled 12-05).
fn procedural(r: Revolution) -> Made {
    let p = Procedural::new(r).map_err(refused)?;
    Ok((Surface::Procedural(Arc::new(p)), None))
}

/// The circle a rational spline generator is ([`spline_circle`], charged to `rec`'s budget),
/// as a generator whose middle is the spline's middle point's angle, and the certified bound
/// of the spline from that circle, mm. `None` for any other generator.
fn circle_generator(g: &SweptCurve, rec: &mut Rec<'_>) -> Option<(SweptCurve, f64)> {
    let Curve::Nurbs(n) = &g.curve else {
        return None;
    };
    let SplineCircle { circle, bound, .. } = spline_circle(n, rec.budget, rec.stop)?;
    let k = Curve::Circle(circle);
    let mid = g.mid.and_then(|t| parameter_of(&k, g.curve.point(t)));
    Some((
        SweptCurve {
            curve: k,
            mid,
            ends: None,
        },
        bound,
    ))
}

/// `made` with `bound` (mm) added to its deviation: a surface swept by the circle a spline is
/// within `bound` of, so the file's surface is within the sum.
fn with_bound((s, d): (Surface, Option<Length>), bound: f64) -> (Surface, Option<Length>) {
    let d = d.map_or(bound, |d| d.mm() + bound);
    (s, Some(Length::from_mm(d)))
}

/// [`revolved`] of the generator `g` about the axis through `c` along the written ratios
/// `u`. A conic's offset from the axis, its side and its dimensions are read from these
/// ([`axis_offset`], [`side_arc`]), never from a foot made in world space, so that point's
/// rounding decides nothing: not the side (t2 1220zzL6), not sphere, ring or spindle
/// (t2 1220zzL7).
fn revolve(
    g: &SweptCurve,
    written: (Point3, Vec3),
    rec: &mut Rec<'_>,
    reach: Option<&Extent3d>,
    corners: &[Point3],
) -> Made {
    let (c, u) = written;
    let v = u.normalized().ok_or(SweptError::Placement)?.as_vec();
    // A NURBS generator (a B-spline, a polyline) sweeps no quadric here (one that is a circle
    // was taken above): its whole turn, exactly, the pin's placed revolution of the whole
    // spline (`topology::swept::revolution_of`, `whole`).
    if let Curve::Nurbs(n) = &g.curve {
        if reach.is_none() {
            return Err(SweptError::Unbounded);
        }
        return procedural(Revolution::new(&g.curve, n.domain(), c, v).map_err(refused)?);
    }
    let radial = |w: Vec3| w - v * w.dot(v);
    let foot = |p: Point3| c + v * (p - c).dot(v);
    let (at, iso) = sample(g, |p, d| {
        let s_u = v.cross(p - c);
        (s_u.cross(d), s_u.length() * d.length())
    })
    .ok_or_else(|| refused(ProceduralError::OnAxis))?;
    let acc = rec.acc;
    let mm = Length::from_mm;
    // A proved bound at rounding level of its scale is no deviation: the surface is exact.
    let recognized = |s: Surface, d: f64, scale: f64| Ok((s, Some(mm(snapped(d, scale)))));
    match &g.curve {
        Curve::Line(l) => {
            let o = l.origin();
            let d = l
                .direction()
                .normalized()
                .ok_or(SweptError::Placement)?
                .as_vec();
            let n = d.cross(v);
            let (tilt, along) = (n.length(), d.dot(v));
            if tilt <= FLAT {
                // A line along the axis: the cylinder of its distance.
                let w = radial(o - c);
                if w.length() <= FLAT * (o - c).length() {
                    return Err(refused(ProceduralError::OnAxis));
                }
                let frame = Frame::new(foot(o), v, w).ok_or(SweptError::Placement)?;
                let s = oriented(
                    |sense| Cylinder::new(frame, mm(w.length()), sense).map(Surface::Cylinder),
                    at,
                    iso,
                    rec,
                )?;
                return recognized(s, 0.0, 1.0);
            }
            if along.abs() <= FLAT {
                // Square to the axis: the plane it turns in.
                let z = if iso.dot(v) < 0.0 { -v } else { v };
                let frame = Frame::new(o, z, d).ok_or(SweptError::Placement)?;
                return recognized(Surface::Plane(Plane::new(frame)), 0.0, 1.0);
            }
            // A skew line sweeps the hyperboloid whose throat is its distance `e` from the
            // axis; it lies within `e` of the cone through the axis's nearest point (the
            // radius at every height differs by at most `e`).
            let w0 = o - c;
            let e = w0.dot(n).abs() / tilt;
            if e <= acc {
                let apex = c + v * ((w0.dot(v) - along * w0.dot(d)) / (tilt * tilt));
                let h = (at - apex).dot(v);
                let z = if h < 0.0 { -v } else { v };
                let frame = Frame::new(apex, z, default_ref(z)).ok_or(SweptError::Placement)?;
                let angle = fmath::atan2(tilt, along.abs());
                // The cone of the other sense runs `v` the other way along the axis, so its
                // half-angle is negated with it: the same nappe, opening along `z` from the
                // apex, with a positive radius (a cone of the other sense and the same angle
                // is the other nappe, its radius negative over the face).
                let s = oriented(
                    |sense| {
                        Cone::new(frame, Length::ZERO, angle * sense.sign(), sense)
                            .map(Surface::Cone)
                    },
                    at,
                    iso,
                    rec,
                )?;
                return recognized(s, e, w0.length());
            }
            let Some(bx) = reach else {
                return Err(SweptError::Unbounded);
            };
            let (z0, z1) = span(bx, v);
            let (base, rate) = (w0.dot(v), l.direction().dot(v));
            let (s0, s1) = (
                (z0 - c.to_vec().dot(v) - base) / rate,
                (z1 - c.to_vec().dot(v) - base) / rate,
            );
            let range = Extent1d::new(s0.min(s1), s0.max(s1))
                .ok_or_else(|| refused(ProceduralError::Range { min: s0, max: s1 }))?;
            procedural(Revolution::new(&g.curve, range, c, v).map_err(refused)?)
        }
        Curve::Circle(_) | Curve::Ellipse(_) => {
            let Some((f, a, b)) = conic(&g.curve) else {
                return Err(SweptError::Unbounded);
            };
            // The centre's offset from the axis as written, and its foot there: a world point,
            // so off the written axis by its rounding `slip`, bounded above; zero only where
            // the foot is proved exactly on the written line ([`on_line`]; t2 1220zzL7).
            let o = f.origin();
            let w = axis_offset(o, c, u).ok_or(SweptError::Placement)?;
            let centre = o - w;
            let slip = if on_line(centre, c, u) {
                0.0
            } else {
                axis_offset(centre, c, u)
                    .ok_or(SweptError::Placement)?
                    .length()
                    * (1.0 + 8.0 * f64::EPSILON)
                    + 16.0 * f64::EPSILON * f64::EPSILON * (centre - c).length()
            };
            let n = f.z().as_vec();
            if n.cross(v).length() <= FLAT {
                // In a plane square to the axis: the turn folds the conic flat onto that
                // plane (ISO 10303-42 asks for a curve no two points of which share a radius
                // and height).
                return Err(refused(ProceduralError::Flat));
            }
            if let Curve::Circle(k) = &g.curve {
                let r = k.radius().mm();
                let big = w.length();
                // The size of the numbers the quadric's frame and radii are stored as.
                let stored = centre.x.abs().max(centre.y.abs()).max(centre.z.abs()) + big + r;
                if big <= acc {
                    // Turning about a line through the sphere's centre keeps it; a centre
                    // `big` off the axis moves every point at most `big` from the sphere about
                    // its foot, that foot's slip carried (twice it) as for the torus.
                    let frame =
                        Frame::new(centre, v, default_ref(v)).ok_or(SweptError::Placement)?;
                    let s = oriented(
                        |sense| Sphere::new(frame, mm(r), sense).map(Surface::Sphere),
                        at,
                        iso,
                        rec,
                    )?;
                    let made = recognized(s, big, r)?;
                    return Ok(framed(made, slip, stored));
                }
                // A circle whose plane holds the axis sweeps the torus; one turned from that
                // plane by `gamma` about its centre is within the chord `2 r sin(gamma / 2)`
                // of the circle that does, so of the torus.
                let m = v.cross(w) * (1.0 / big);
                let side = if n.dot(m) < 0.0 { -1.0 } else { 1.0 };
                let chord = r * (n - m * side).length();
                // A ring only where the centre is proved strictly farther from the written
                // axis than the radius ([`beyond`]), and its major radius as stored is
                // too; a horn (equality) or a spindle is no ring (t2 1220zzL9).
                if chord <= acc
                    && big > r
                    && beyond(o, c, u, r) == Some(core::cmp::Ordering::Greater)
                {
                    let frame = Frame::new(centre, v, w).ok_or(SweptError::Placement)?;
                    let s = oriented(
                        |sense| Torus::new(frame, mm(big), mm(r), sense).map(Surface::Torus),
                        at,
                        iso,
                        rec,
                    )?;
                    // About the foot: its slip, twice it (`|(I - R) s|`), the frame's storage
                    // rounding ([`snapped`]) where it is within that.
                    let made = recognized(s, chord, r)?;
                    return Ok(framed(made, slip, stored));
                }
            }
            if reach.is_none() {
                return Err(SweptError::Unbounded);
            }
            // A conic that meets the axis: its arc on the face's side, pole to pole (the pin's
            // `conic_side_arc`, row PF5745); turned whole it covers the surface twice, once
            // each way round. Any other conic: its whole turn (the box only says the caller
            // can use it).
            let range = match side_arc(g, written, corners, rec.corners)? {
                Some(((lo, hi), _)) => Extent1d::new(lo, hi),
                None => Extent1d::new(0.0, TAU),
            }
            .ok_or_else(|| refused(ProceduralError::Range { min: 0.0, max: TAU }))?;
            // Evaluated about the written point, exactly the written line, unless that is
            // farther from the conic than its own reach, where points about it would cancel
            // (t2 1220zzL3): then about the foot, its slip carried as the bound, twice it
            // (`|(I - R) s|`, t2 1220zzL6, 1220zzL7).
            let reach_of = w.length() + a.length() + b.length();
            if (o - c).length() <= 2.0 * reach_of {
                procedural(Revolution::new(&g.curve, range, c, v).map_err(refused)?)
            } else {
                procedural(Revolution::new(&g.curve, range, centre, v).map_err(refused)?).map(
                    |made| {
                        if slip > 0.0 {
                            with_bound(made, 2.0 * slip)
                        } else {
                            made
                        }
                    },
                )
            }
        }
        // A parabola or hyperbola: its exact NURBS form over the piece the face needs,
        // revolved as a NURBS generator is (the pin's `bounded`, `revolved`).
        Curve::Parabola(_) | Curve::Hyperbola(_) => {
            let (Some(bx), Some((f, o))) = (reach, open(&g.curve)) else {
                return Err(SweptError::Unbounded);
            };
            let range = open_revolved(g, &f, o, (c, v), bx, corners)?;
            let n = open_nurbs(&g.curve, range)?;
            procedural(Revolution::new(&n, range, c, v).map_err(refused)?)
        }
        _ => Err(SweptError::Unbounded),
    }
}

/// [`extruded`] of the generator `g` along `a` (unit `ah`).
fn extrude(g: &SweptCurve, a: Vec3, ah: Vec3, rec: &mut Rec<'_>, reach: Option<&Extent3d>) -> Made {
    let acc = rec.acc;
    let mm = Length::from_mm;
    match &g.curve {
        Curve::Line(l) => {
            let d = l.direction();
            let n = d.cross(ah);
            if n.length() <= FLAT * d.length() {
                return Err(refused(ProceduralError::Flat));
            }
            let z = n.normalized().ok_or(SweptError::Placement)?.as_vec();
            let frame = Frame::new(l.origin(), z, d).ok_or(SweptError::Placement)?;
            Ok((Surface::Plane(Plane::new(frame)), Some(Length::ZERO)))
        }
        Curve::Circle(_) | Curve::Ellipse(_) => {
            let Some((f, sa, sb)) = conic(&g.curve) else {
                return Err(SweptError::Unbounded);
            };
            if f.z().as_vec().dot(ah).abs() <= FLAT {
                return Err(refused(ProceduralError::Flat));
            }
            // The section square to the vector is the ellipse of the projected semi-axes,
            // whose semi-axes are the singular values `s1 >= s2`; its radius at every angle
            // lies in `[s2, s1]`, so within `(s1 - s2) / 2` of the circle of the mean.
            let pa = sa - ah * sa.dot(ah);
            let pb = sb - ah * sb.dot(ah);
            let (p, q, x) = (pa.dot(pa), pb.dot(pb), pa.dot(pb));
            let gap = ((p - q) * (p - q) + 4.0 * x * x).sqrt();
            let s1 = (0.5 * (p + q + gap)).sqrt();
            let s2 = (0.5 * (p + q - gap)).max(0.0).sqrt();
            let dev = gap / (2.0 * (s1 + s2));
            if dev <= acc {
                let (at, iso) = sample(g, |_, t| (t.cross(a), t.length() * a.length()))
                    .ok_or_else(|| refused(ProceduralError::Flat))?;
                let frame = Frame::new(f.origin(), ah, pa).ok_or(SweptError::Placement)?;
                let r = 0.5 * (s1 + s2);
                let s = oriented(
                    |sense| Cylinder::new(frame, mm(r), sense).map(Surface::Cylinder),
                    at,
                    iso,
                    rec,
                )?;
                return Ok((s, Some(mm(snapped(dev, s1)))));
            }
            let Some(bx) = reach else {
                return Err(SweptError::Unbounded);
            };
            // `v |A|^2 = (p - G) . A`, `G . A` within `O . A +- |(a . A, b . A)|`.
            let (lo, hi) = span(bx, a);
            let (o, half) = (
                f.origin().to_vec().dot(a),
                (sa.dot(a) * sa.dot(a) + sb.dot(a) * sb.dot(a)).sqrt(),
            );
            let k = a.dot(a);
            let (v0, v1) = ((lo - o - half) / k, (hi - o + half) / k);
            let v = Extent1d::new(v0, v1)
                .ok_or_else(|| refused(ProceduralError::Range { min: v0, max: v1 }))?;
            let turn = Extent1d::new(0.0, TAU)
                .ok_or_else(|| refused(ProceduralError::Range { min: 0.0, max: TAU }))?;
            exact(Extrusion::new(&g.curve, turn, a, v).map_err(refused)?)
        }
        // A NURBS generator (a B-spline, a polyline; one that is a circle was taken above),
        // whole along `u` as the pin sweeps it (`whole`), over the `v` the box needs:
        // `v |A|^2 = (p - G) . A`, `G` within the enclosure of the generator's points.
        Curve::Nurbs(n) => {
            let Some(bx) = reach else {
                return Err(SweptError::Unbounded);
            };
            extrude_whole(&g.curve, n.domain(), a, bx)
        }
        // A parabola or hyperbola: its exact NURBS form over the piece the face needs,
        // extruded as a NURBS generator is (the pin's `bounded`, `extruded`).
        Curve::Parabola(_) | Curve::Hyperbola(_) => {
            let (Some(bx), Some((f, o))) = (reach, open(&g.curve)) else {
                return Err(SweptError::Unbounded);
            };
            let range = open_extruded(g, &f, o, a, bx)?;
            extrude_whole(&open_nurbs(&g.curve, range)?, range, a, bx)
        }
        _ => Err(SweptError::Unbounded),
    }
}

/// The exact extrusion along `a` of the NURBS generator `curve` over its whole domain `dom`,
/// over the `v` the box `bx` needs: `v |A|^2 = (p - G) . A`, `G` within the enclosure of the
/// generator's points.
fn extrude_whole(curve: &Curve, dom: Extent1d, a: Vec3, bx: &Extent3d) -> Made {
    let e = curve.enclose_over(dom.min(), dom.max());
    let hull = Extent3d::from_corners(
        Point3::new(e.x.lo, e.y.lo, e.z.lo),
        Point3::new(e.x.hi, e.y.hi, e.z.hi),
    )
    .ok_or_else(|| refused(ProceduralError::NotFinite))?;
    let ((lo, hi), (g0, g1)) = (span(bx, a), span(&hull, a));
    let k = a.dot(a);
    let (v0, v1) = ((lo - g1) / k, (hi - g0) / k);
    let v = Extent1d::new(v0, v1)
        .ok_or_else(|| refused(ProceduralError::Range { min: v0, max: v1 }))?;
    exact(Extrusion::new(curve, dom, a, v).map_err(refused)?)
}

#[cfg(test)]
mod exact_tests {
    use super::*;

    /// t2 1220zzL9, 1220zzLF: the signs are exact whatever the scale of the axis's ratios.
    /// The circle at `(25, 0, 0)` is exactly 24 from the axis through the origin along
    /// `(7, 0, 24) 2^k`, also where the squares pass the doubles' range (`k = 501`, `510`) or
    /// fall below `2^-900` (`k = -501`). `(0.25, 0, 0)` is off the line along
    /// `(1, 2^-1074, 0)` by a product, `2^-1076`, that no double holds.
    #[test]
    fn a_side_of_the_axis_is_exact_at_every_scale_of_its_ratios() {
        use core::cmp::Ordering::{Equal, Greater, Less};
        let tiny = Vec3::new(1.0, f64::from_bits(1), 0.0);
        assert!(!on_line(Point3::new(0.25, 0.0, 0.0), Point3::ORIGIN, tiny));
        let at = Point3::new(25.0, 0.0, 0.0);
        for ratios in [Vec3::new(7.0, 0.0, 24.0), Vec3::new(35.0, 0.0, 120.0)] {
            for k in [0, 501, 510, -501] {
                let u = ratios * fmath::powi(2.0, k);
                assert!(on_line(Point3::ORIGIN + ratios * 2.0, Point3::ORIGIN, u));
                for (r, want) in [
                    (1.0, Greater),
                    (23.999, Greater),
                    (24.0_f64.next_down(), Greater),
                    (24.0, Equal),
                    (24.0_f64.next_up(), Less),
                    (24.001, Less),
                ] {
                    let got = beyond(at, Point3::ORIGIN, u, r);
                    assert_eq!(got, Some(want), "{ratios:?} 2^{k}, r {r}");
                }
            }
        }
        let nan = Vec3::new(f64::NAN, 0.0, 1.0);
        assert!(!on_line(Point3::ORIGIN, Point3::ORIGIN, nan));
        assert_eq!(beyond(at, Point3::ORIGIN, nan, 1.0), None);
    }
}
