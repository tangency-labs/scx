// Written for solidcorex. Apache-2.0.
//! One face's boundary integral, the pin's method (`boundary_properties`): Green's theorem in
//! the face's uv turns `∫∫ F du dv` into `∮ -G(u, v) du` with `G(u, v) = ∫_base^v F(u, s) ds`
//! and `base` the loops' lowest `v`, or the break line it is a rounding below
//! ([`base_v`]).
//!
//! - The outer integral runs over each trim piece by the 7-point Kronrod rule, split at the
//!   trim's own knots and where it crosses a break line of the surface; the inner one by the
//!   15-point rule (a span at most [`SHORT`] of the face's `v` range by the 3-point one, its
//!   error the same two rules' difference and rounding), split at the surface's `v` breaks inside `(base, v)`. Both are held to a
//!   tenth of the accuracy asked.
//! - On a plane both levels are polynomial: the inner integrand of degree 3 at most in `v`,
//!   and along a straight piece (a segment, a line, a NURBS of degree 1 with no weights) the
//!   outer one of degree 4 at most in `t`. Each takes one piece of the 3-point Gauss rule,
//!   exact to degree 5 ([`G3`], the pin's `polynomial_iso_lines` and `gauss3_integrate`,
//!   #23863). scx's planes are unbounded and its faces have no thickness, so the pin's
//!   domain and thickness conditions do not arise.
//! - Where `du/dt` is exactly zero (a seam, a meridian) the integrand is zero and the inner
//!   integral is not taken.
//! - The outer loop runs counter-clockwise in uv seen from the front and the inner loops
//!   clockwise (`scx_brep::record`), so the sum is the integral over the face, its
//!   orientation the natural normal's `S_u x S_v`.
//! - A use's pcurve runs over the edge's interval, min to max, whatever the use's sense; a
//!   reversed use is integrated over the same interval and negated.
//! - Consecutive pieces of a loop meet where the next starts: a pole (a point use) is
//!   closed by the straight path between the pcurves either side, along the pole's line;
//!   a jump by whole periods (a loop crossing a seam) is no path at all, the seam's `du`
//!   being zero. A gap left after that is closed by a straight path ([`join`]); where
//!   either use has a recorded accuracy, the corner also gets its fan of the gap closure
//!   ([`crate::closure`]), and each such use its strip.
//! - Each face is integrated about its own reference ([`reference`]), so its subdivision and
//!   rounding depend on the face alone; the caller shifts the result.
//! - A face crossing twelve or more of its surface's `v` breaks is taken in bands between them
//!   ([`crate::bands`]): `base` is then the floor of the piece's own band, and each band's full
//!   height under the trims is integrated once along `u`, not at every sample above it.

use scx_brep::{EdgeShape, Entity, Face, FaceId, UseGeom};
use scx_curve::{Curve, Curve2, OnChart};
use scx_num::cert::Owed;
use scx_num::frame::Sense;
use scx_num::jet::CurveJet;
use scx_num::math::Affine;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Definition, Surface, SurfaceJets};
use std::sync::Arc;

use crate::bands::Bands;
use crate::breaks::{
    Dir, Extent, SHORT, base_v, cell_lines, crossing_samples, crossings, curve_breaks, excursions,
    surface_breaks,
};
use crate::closure::{self, Strip};
use crate::error::{MassDefect, MassError, MassUnsupported};
use crate::integrand::Set;
use crate::kronrod::{self, Fail, G3, K3, K5, K7, K15, MAX_COMPONENTS, Meter, Rule, Tol};
use crate::rounding::{gamma, larger};

/// The samples a piece is read at to find its crossings, its extent and its length.
const SAMPLES: u32 = 16;

/// A face's integral about its reference: [`Set`]-ordered values and error estimates.
#[derive(Debug, Clone, Copy)]
pub(crate) struct FaceIntegral {
    pub(crate) reference: Point3,
    pub(crate) value: [f64; MAX_COMPONENTS],
    pub(crate) error: [f64; MAX_COMPONENTS],
    /// [`Owed::ScxRetry`] where [`integrate`]'s second or third attempt made the integral:
    /// the first gave up (`StepControl`) and the face was integrated again on looser terms.
    pub(crate) owed: Option<Owed>,
}

impl scx_brep::op::Weigh for FaceIntegral {
    fn heap_bytes(&self) -> usize {
        0
    }
}

/// What a piece of a loop runs along.
#[derive(Clone, Copy)]
enum Path<'a> {
    /// A pcurve, forward or negated.
    Curve { curve: &'a Curve2, sign: f64 },
    /// A straight path `a + t d`, `t` in `[0, 1]`.
    Segment { a: Point2, d: Vec2 },
}

/// A piece of a loop: a path over `[lo, hi]`.
#[derive(Clone, Copy)]
struct Piece<'a> {
    path: Path<'a>,
    lo: f64,
    hi: f64,
    /// The edge to close onto, for a use with a recorded accuracy.
    strip: Option<Strip<'a>>,
}

/// A corner between two consecutive pieces, at least one with a recorded accuracy.
#[derive(Clone, Copy)]
struct Corner<'a> {
    from: Piece<'a>,
    to: Piece<'a>,
}

impl Piece<'_> {
    /// The point and the derivative along the loop's direction at `t`.
    fn at(&self, t: f64) -> (Point2, Vec2) {
        match self.path {
            Path::Curve { curve, sign } => {
                let j = curve.jet::<1>(t, Approach::Above);
                let [d] = j.d;
                (j.point, d * sign)
            }
            Path::Segment { a, d } => (a + d * t, d),
        }
    }

    /// The derivative in the path's own parameter at `t`, read from `side`.
    fn slope(&self, t: f64, side: Approach) -> Vec2 {
        match self.path {
            Path::Curve { curve, .. } => {
                let [d] = curve.jet::<1>(t, side).d;
                d
            }
            Path::Segment { d, .. } => d,
        }
    }

    /// The sign the path's derivative is taken with: a negated pcurve's `-1`.
    fn sign(&self) -> f64 {
        match self.path {
            Path::Curve { sign, .. } => sign,
            Path::Segment { .. } => 1.0,
        }
    }

    /// Whether the path is affine in its parameter between its breaks: a straight path, a
    /// line, or a NURBS curve of degree 1 with no weights (the pin's `straight`).
    fn straight(&self) -> bool {
        match self.path {
            Path::Segment { .. }
            | Path::Curve {
                curve: Curve2::Line(_),
                ..
            } => true,
            Path::Curve {
                curve: Curve2::Nurbs(c),
                ..
            } => c.degree() == 1 && c.weights().is_none(),
            Path::Curve { .. } => false,
        }
    }

    fn point(&self, t: f64) -> Point2 {
        match self.path {
            Path::Curve { curve, .. } => curve.point(t),
            Path::Segment { a, d } => a + d * t,
        }
    }

    /// The parameter where the loop enters the piece, and where it leaves it.
    fn params(&self) -> (f64, f64) {
        match self.path {
            Path::Curve { sign, .. } if sign < 0.0 => (self.hi, self.lo),
            _ => (self.lo, self.hi),
        }
    }

    /// The size the piece's points are summed from, where it is a conic: [`conic_size`].
    fn build(&self) -> f64 {
        match self.path {
            Path::Curve { curve, .. } => conic_size(curve),
            Path::Segment { .. } => 0.0,
        }
    }

    /// Where the loop enters the piece.
    fn start(&self) -> Point2 {
        match self.path {
            Path::Curve { sign, .. } if sign < 0.0 => self.point(self.hi),
            _ => self.point(self.lo),
        }
    }

    /// Where the loop leaves it.
    fn end(&self) -> Point2 {
        match self.path {
            Path::Curve { sign, .. } if sign < 0.0 => self.point(self.lo),
            _ => self.point(self.hi),
        }
    }

    /// Tells `bands` that the piece passes from one band to another at `t`, as `t` rises.
    fn pass(&self, bands: &mut Bands, (from, to): (usize, usize), t: f64) {
        if from == to {
            return;
        }
        let q = self.point(t);
        let off = point_rounding(q, self.build());
        // The loop runs a reversed use the other way, so it leaves a band where `t` enters it.
        let reversed = matches!(self.path, Path::Curve { sign, .. } if sign < 0.0);
        let (from, to) = if reversed { (to, from) } else { (from, to) };
        bands.pass(from, to, q.x, off);
    }

    /// Its own breaks inside `(lo, hi)`.
    fn breaks(&self) -> Vec<f64> {
        match self.path {
            Path::Curve { curve, .. } => curve_breaks(curve, self.lo, self.hi),
            Path::Segment { .. } => Vec::new(),
        }
    }
}

/// The surface's periods: `u`, then `v`.
type Periods = (Option<f64>, Option<f64>);

/// `x` less the whole multiple of `period` nearest it.
fn reduce(x: f64, period: Option<f64>) -> f64 {
    match period {
        Some(p) => x - (x / p).round() * p,
        None => x,
    }
}

/// The path that closes a loop from `from` (where a piece ends) to `to` (where the next
/// starts), once whole periods are dropped: none where it runs along `v` alone, whose `du`
/// is zero. Exact pcurves meet at their vertex, so this closes only a pole and the rounding
/// of a pcurve's end. A use with a recorded accuracy is closed onto its edge's curve by
/// [`crate::closure`], with a fan at this corner ([`pieces`] records it).
fn join<'a>(from: Point2, to: Point2, periods: Periods) -> (Vec2, Option<Piece<'a>>) {
    let gap = to - from;
    let d = Vec2::new(reduce(gap.x, periods.0), reduce(gap.y, periods.1));
    let piece = (d.x != 0.0).then_some(Piece {
        path: Path::Segment { a: from, d },
        lo: 0.0,
        hi: 1.0,
        strip: None,
    });
    (d, piece)
}

/// The face's loops as pieces, joined; refuses the windings the integral cannot close.
fn pieces(
    face: Face<'_>,
    periods: Periods,
) -> Result<(Vec<Piece<'_>>, Vec<Corner<'_>>), MassError> {
    let id = face.id();
    let mut out = Vec::new();
    let mut corners = Vec::new();
    let mut net_u = 0.0;
    for lp in face.loops() {
        let curves: Vec<Piece<'_>> = lp
            .uses()
            .filter_map(|u| match u.geom() {
                UseGeom::Pcurve { curve, interval } => Some(Piece {
                    path: Path::Curve {
                        curve,
                        sign: match u.sense() {
                            Sense::Forward => 1.0,
                            Sense::Reversed => -1.0,
                        },
                    },
                    lo: interval.min(),
                    hi: interval.max(),
                    strip: strip(u),
                }),
                UseGeom::Point(_) => None,
            })
            .collect();
        let (mut wind_u, mut wind_v) = (0.0, 0.0);
        for (i, p) in curves.iter().enumerate() {
            let next = curves.get((i + 1) % curves.len()).unwrap_or(p);
            let (s, e) = (p.start(), p.end());
            let (d, closing) = join(e, next.start(), periods);
            wind_u += (e.x - s.x) + d.x;
            wind_v += (e.y - s.y) + d.y;
            out.push(*p);
            out.extend(closing);
            if p.strip.is_some() || next.strip.is_some() {
                corners.push(Corner {
                    from: *p,
                    to: *next,
                });
            }
        }
        if let Some(pv) = periods.1
            && wind_v.abs() > 0.5 * pv
        {
            return Err(MassError::Unsupported(MassUnsupported::VWrap { face: id }));
        }
        net_u += wind_u;
    }
    if let Some(pu) = periods.0
        && net_u.abs() > 0.5 * pu
    {
        return Err(MassError::Unsupported(MassUnsupported::NetWinding {
            face: id,
        }));
    }
    Ok((out, corners))
}

/// The distance within which `u` is closed onto its edge: the largest of the bounds recorded
/// on the edge's uses and on the edge itself, or `None` where none is recorded (every pcurve
/// and the curve exact, nothing to close).
///
/// The edge decides, not the use: closing some of its uses and not the others is right only
/// if those others are exact, and a body from a writer that left an inexact one unrecorded
/// (or a file from before 01 §2.1) would leak more than with none closed. An exact use's
/// strip is zero to its rounding.
///
/// An edge's own record counts as well (PF1581): a Sampled curve's deviation is recorded on
/// its edge alone and covers both its pcurves' images (`BO40a`), which lie on their surfaces
/// but up to that deviation from the curve and from each other, so the faces leak through
/// the gap as if the uses had recorded it.
pub(crate) fn closing(u: scx_brep::Use<'_>) -> Option<f64> {
    let edge = u.edge();
    edge.uses()
        .filter_map(scx_brep::Use::bound)
        .chain(edge.accuracy())
        .map(|r| r.acc.length().mm())
        .reduce(f64::max)
}

/// The edge a use is closed onto ([`closing`]); `None` for a collapsed edge's.
fn strip(u: scx_brep::Use<'_>) -> Option<Strip<'_>> {
    let tol = closing(u)?;
    let EdgeShape::Curve { curve, .. } = u.edge().shape() else {
        return None;
    };
    Some(Strip {
        edge: curve,
        tol,
        start: u.start().point(),
        end: u.end().point(),
        terms: closure::EdgeTerms::of(curve),
    })
}

/// `2^floor(log2 d)` for a finite `d > 0` in the normal range; 1 otherwise.
fn binade(d: f64) -> f64 {
    if d.is_normal() && d > 0.0 {
        f64::from_bits(d.to_bits() & 0x7ff0_0000_0000_0000)
    } else {
        1.0
    }
}

/// A box's middle rounded to the power-of-two grid a sixteenth of the box's binade, so it
/// is exact and moves only with the box: the face's (or body's) reference.
pub(crate) fn reference(mid: Point3, size: f64) -> Point3 {
    let g = binade(size) / 16.0;
    let r = |x: f64| (x / g).round() * g;
    Point3::new(r(mid.x), r(mid.y), r(mid.z))
}

/// The coordinates' rounding (`eps` of the largest, over the size) a piece's difference of
/// rules cannot go below, times a margin. Measured: sweeping the accuracy over the generated
/// kinds at 1e4, 1e6 and 1e8, the step control gave up at a tenth of the accuracy up to 0.32
/// of `eps far / size` and converged from 1.0; 8 is eight times the largest seen.
const COORD_ROUNDINGS: f64 = 8.0;

/// The relative accuracy the coordinates of a thing in the box `min`..`max`, of longest side
/// `size`, can give: their rounding over the size. Zero for a box at the origin.
pub(crate) fn reachable(min: Point3, max: Point3, size: f64) -> f64 {
    let far = [min.x, min.y, min.z, max.x, max.y, max.z]
        .into_iter()
        .fold(0.0_f64, |m, c| m.max(c.abs()));
    if size > 0.0 && far.is_finite() {
        COORD_ROUNDINGS * f64::EPSILON * far / size
    } else {
        0.0
    }
}

/// The same, for a surface that sums its points from a frame's origin and local terms: the
/// rounding is of the terms' size, so the far coordinate is also the origin's and the
/// box's corners' distance from it. A flat face of a huge cylinder is small and near the
/// world's origin, but its points are a radius from the cylinder's own, and carry that
/// radius's rounding; so the answer does not depend on where the body sits.
///
/// On a plane the face's `uv` are its points' distances from the frame's origin along the
/// frame's two axes, so a pcurve's coordinates round at that distance, and an inner
/// integral's ends at a `v` (or `u`) between two of them cancel down to the face's width
/// across that axis, not its largest extent. Over a thin face whose plane's origin lies far
/// off, the coordinates' rounding is read over that width: the box's extent across the
/// narrower of the two axes (PF1187: a shell's cavity face 1e-3 wide, its plane's origin
/// 400 away, made by a far half-space block).
fn reachable_on(surface: &Surface, pcurve_far: f64, min: Point3, max: Point3, size: f64) -> f64 {
    let plain = reachable(min, max, size);
    let size = match surface {
        Surface::Plane(p) => {
            let d = max - min;
            let across = |a: Vec3| a.x.abs() * d.x + a.y.abs() * d.y + a.z.abs() * d.z;
            let (x, y) = (p.frame().x().as_vec(), p.frame().y().as_vec());
            size.min(across(x).min(across(y)))
        }
        _ => size,
    };
    let mut far = pcurve_far;
    let Terms::Frame { origin, .. } = Terms::of(surface) else {
        return plain.max(far_noise(far, size));
    };
    far = far
        .max(origin.x.abs())
        .max(origin.y.abs())
        .max(origin.z.abs());
    for x in [min.x, max.x] {
        for y in [min.y, max.y] {
            for z in [min.z, max.z] {
                far = far
                    .max((x - origin.x).abs())
                    .max((y - origin.y).abs())
                    .max((z - origin.z).abs());
            }
        }
    }
    plain.max(far_noise(far, size))
}

/// How far out, in multiples of its own extent, a net may sit before it is evaluated
/// about its own origin ([`Local`]). Its control points then round at up to this times its
/// size, and a rational net's derivatives amplify that by its weights' change, which the
/// integrator's rounding model does not follow (bench fillets `far`, 74 `MR1t` as built).
/// Below it, every body the corpus builds in place is left as it was, to the bit.
const LOCAL_REACH: f64 = 1024.0;

/// The net a face on `surface` is evaluated from: a NURBS surface's own, or a blend's face
/// read as its net (74 §89.2); `None` for every other kind.
fn net_of(surface: &Surface) -> Option<&NurbsSurface<3>> {
    match surface {
        Surface::Nurbs(n) => Some(n),
        Surface::Procedural(p) => match p.definition() {
            Definition::Blend(b) => Some(b.net()),
            _ => None,
        },
        _ => None,
    }
}

/// A net face evaluated about a local origin (74 `MR1t` as built).
///
/// A NURBS net's point and partials are sums of its control points, so they round at the
/// size of those points: a net a million units out gives partials whose rounding (`eps` of
/// the distance, times the weights' change for a rational net, `(A' - w' S) / w`) is far
/// above anything their own size tells; the step control can then neither meet the
/// accuracy nor see why. Moved to `c`, its points are of the net's own size wherever it
/// sits, and its integrals round as they do in place.
///
/// Only nets move. An analytic kind's [`Terms::Frame`] already carries its origin's
/// rounding, and moving one gained nothing on the far bench (74 `MR1t` as built).
///
/// `c` is the middle of the net's extent truncated to a multiple of `4 s`, `s` the least
/// power of two at least that extent, as the general intersector's local frame (74 §85.2):
/// each coordinate is then within a few `s` of a multiple of `s` no smaller than its own
/// last place, so the move is exact. It is checked, not assumed: every moved coordinate's
/// two-sum error is zero, or there is no move.
struct Local {
    /// The local origin, in the world.
    c: Vec3,
    /// The net moved by `-c`, on the same `uv` (a blend's face read as its net).
    net: Surface,
    /// Its largest moved control-point coordinate: what its points round at.
    far: f64,
}

impl Local {
    /// The local frame of a face on `surface` with reference `reference`: a NURBS surface or
    /// a blend's face read as its net (74 §89.2). `None` for every other kind, for a net
    /// within [`LOCAL_REACH`] times its extent of the origin (in place: its world points are
    /// already of its size) and where the move would not be exact.
    fn of(surface: &Surface, reference: Point3) -> Option<Self> {
        let net = net_of(surface)?;
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for p in net.points().points() {
            for ((l, h), x) in lo.iter_mut().zip(hi.iter_mut()).zip(p) {
                *l = l.min(*x);
                *h = h.max(*x);
            }
        }
        let extent = lo
            .iter()
            .zip(&hi)
            .fold(0.0_f64, |m, (l, h)| larger(h - l, m));
        if !(extent.is_finite() && extent > 0.0) {
            return None;
        }
        let reach = lo
            .iter()
            .chain(&hi)
            .fold(0.0_f64, |m, x| larger(x.abs(), m));
        if reach <= LOCAL_REACH * extent {
            return None;
        }
        let s = binade(extent);
        let step = 4.0 * if s < extent { 2.0 * s } else { s };
        let snap = |l: f64, h: f64| ((0.5 * l + 0.5 * h) / step).trunc() * step;
        let c = [snap(lo[0], hi[0]), snap(lo[1], hi[1]), snap(lo[2], hi[2])];
        if c == [0.0; 3] || !c.iter().all(|x| x.is_finite()) {
            return None;
        }
        let d = [-c[0], -c[1], -c[2]];
        let exact = |p: [f64; 3], q: [f64; 3]| {
            p.iter()
                .zip(&q)
                .zip(&d)
                .all(|((x, y), d)| *y == *x + d && two_sum_error(*x, *d, *y) == 0.0)
        };
        // The face's reference moves with it, exactly too.
        let r = [reference.x, reference.y, reference.z];
        if !exact(r, [r[0] + d[0], r[1] + d[1], r[2] + d[2]]) {
            return None;
        }
        let c = Vec3::new(c[0], c[1], c[2]);
        let moved = net.transformed(&Affine::translation(-c)).ok()?;
        let mut far = 0.0_f64;
        for (p, q) in net.points().points().iter().zip(moved.points().points()) {
            if !exact(*p, *q) {
                return None;
            }
            far = q.iter().fold(far, |m, y| larger(y.abs(), m));
        }
        Some(Self {
            c,
            net: Surface::Nurbs(Arc::new(moved)),
            far,
        })
    }

    /// The relative accuracy the moved net's coordinates can give ([`reachable_on`] in the
    /// local frame): its box less `c`, its moved control points, and its pcurves.
    fn reachable(&self, pcurve_far: f64, min: Point3, max: Point3, size: f64) -> f64 {
        let (min, max) = (min - self.c, max - self.c);
        reachable_on(&self.net, pcurve_far.max(self.far), min, max, size)
    }
}

/// The exact error `(x + d) - y` of `y = fl(x + d)` (Knuth's two-sum).
fn two_sum_error(x: f64, d: f64, y: f64) -> f64 {
    let dd = y - x;
    let xx = y - dd;
    (x - xx) + (d - dd)
}

/// The rounding of coordinates up to `far`, over `size`.
fn far_noise(far: f64, size: f64) -> f64 {
    if size > 0.0 && far.is_finite() {
        COORD_ROUNDINGS * f64::EPSILON * far / size
    } else {
        0.0
    }
}

/// The size a conic pcurve's point is summed from: its centre's larger coordinate and its
/// radius. A flat arc of a huge circle runs near the origin but is a radius from its
/// centre, and its points carry that radius's rounding; a line or a NURBS curve's are of
/// the point's own size (see [`Piece::build`]).
fn conic_size(curve: &Curve2) -> f64 {
    match curve {
        Curve2::Circle(c) => {
            let o = c.frame().origin();
            o.x.abs().max(o.y.abs()) + c.radius().mm()
        }
        Curve2::Ellipse(e) => {
            let o = e.frame().origin();
            o.x.abs().max(o.y.abs()) + e.semi_x().mm().max(e.semi_y().mm())
        }
        _ => 0.0,
    }
}

/// The largest [`conic_size`] of the face's pcurves.
fn pcurve_far(face: Face<'_>) -> f64 {
    face.loops()
        .flat_map(scx_brep::Loop::uses)
        .filter_map(|u| match u.geom() {
            UseGeom::Pcurve { curve, .. } => Some(conic_size(curve)),
            UseGeom::Point(_) => None,
        })
        .fold(0.0, f64::max)
}

/// The pin's area estimate of a box: half its surface, the larger of a face's projections.
fn area_estimate(sides: Vec3) -> f64 {
    let a = sides.x * sides.y + sides.y * sides.z + sides.z * sides.x;
    if a > 0.0 {
        a
    } else {
        let d = sides.x.max(sides.y).max(sides.z);
        d * d
    }
}

/// Maps the integrator's failure at `face` to the error it is.
pub(crate) fn fail(at: Entity, f: Fail) -> MassError {
    match f {
        Fail::Step => MassError::Defect(MassDefect::StepControl { at }),
        Fail::NotFinite => MassError::Defect(MassDefect::IntegrandNotFinite { at }),
        Fail::Exhausted(limit) => MassError::Exhausted { limit },
        Fail::Cancelled => MassError::Cancelled,
    }
}

/// What the inner integral reads.
struct Inner<'n> {
    set: Set,
    reference: Vec3,
    /// What its points and derivatives are summed from.
    terms: Terms,
    /// Whether the integrand along `v` is a low polynomial: a plane's or a ruled quadric's.
    low: bool,
    /// Whether every component is a polynomial of degree 5 at most along `v`, so one piece of
    /// the 3-point Gauss rule ([`G3`]) integrates it exactly, as on a plane: a volume request
    /// on a procedural surface affine along `v` ([`Surface::affine_along_v`]). Its point is
    /// affine in `v`, and so are `S_u` and the normal `S_u x S_v` (`S_v` is constant along
    /// the line), so `n_z` and `z n_z` are of degree 2 at most. The pin takes the rule on
    /// planes only (#23863); truth over pin (12-08, SD221). The area terms `|n|` are the
    /// root of a quadratic along the line and keep the face's rule and estimate.
    flux_exact: bool,
    /// The widest span taken by the 3-point rule.
    short: f64,
    accuracy: f64,
    /// Per component, the floor per unit of `u` times `v`.
    density: [f64; MAX_COMPONENTS],
    /// The surface's `v` breaks inside the face's `v` range. None on a procedural surface
    /// affine along `v` ([`Surface::affine_along_v`]), read from its definition: its point
    /// is a polynomial along `v`, so its fitted net's `v` knots (the fit's, not the
    /// definition's) break nothing it integrates, and neither the inner integrals nor the
    /// trims are cut there (12-09, SD221). A net read in place of it ([`Local`]) keeps its
    /// knots, which are its own.
    v_breaks: Vec<f64>,
    /// A plane's origin and axes, read once: its sample is then `O + X u + Y v` with the
    /// axes themselves as derivatives, the arithmetic of `Plane::point` and `Plane::jet`
    /// without recomputing `Y = Z x X` at each sample.
    plane: Option<PlaneAxes>,
    /// Whether the samples' reported rounding bounds their noise ([`Terms::with_polygon`]):
    /// then a piece whose rules differ by no more than it passes, the rounding added to
    /// its error, as the outer rule does for a pcurve's polygon (74 `MR2a` as built).
    counted: bool,
    /// A net read in place by a stuck face's last attempt: its `u` derivative's polygon
    /// rounding is bounded over the span at each inner integral's `u`, not the face's whole
    /// `u` range, so one short span (a blend's net ending a station gap short of its run)
    /// states its own noise and no other's (88 `PF99`).
    polygon: Option<(&'n NurbsSurface<3>, Polygon)>,
    /// An exact offset read by a stuck face's last attempt (row `PF2951`): its rounding at
    /// each sample bounded by the offset's own enclosure there ([`Terms::Enclosed`]), in
    /// place of its fitted net's polygon, which is not what is evaluated.
    offset: Option<&'n scx_surface::Offset>,
}

/// A plane's origin and its `x` and `y` axes.
#[derive(Clone, Copy)]
struct PlaneAxes {
    origin: Point3,
    x: Vec3,
    y: Vec3,
}

impl PlaneAxes {
    fn of(surface: &Surface) -> Option<Self> {
        let Surface::Plane(k) = surface else {
            return None;
        };
        let frame = k.frame();
        Some(Self {
            origin: frame.origin(),
            x: *frame.x(),
            y: *frame.y(),
        })
    }
}

/// The largest of an inner integrand and of its change along `u`, per component, over the
/// nodes of one `G(u, v)`.
#[derive(Clone, Copy)]
struct Peaks {
    f: [f64; MAX_COMPONENTS],
    du: [f64; MAX_COMPONENTS],
}

impl Peaks {
    const ZERO: Self = Self {
        f: [0.0; MAX_COMPONENTS],
        du: [0.0; MAX_COMPONENTS],
    };
}

/// The cell between two of the surface's `u` break lines that one trim window runs in. A
/// window is cut at every crossing of a line the search finds, so its samples lie in one
/// cell; but a trim that touches a line without crossing it (a fitted seam pcurve tangent
/// to the period line, PF1779) has samples that round onto the line or a few roundings past
/// it. Read there from the line's far side, the integrand takes the next piece of the
/// surface (across the period line, the other end of a closed net, whose partials need not
/// match), and jumps back and forth at the rounding's scale, which halving never resolves
/// (SD139: the coil wire's two seam windows took 865,000 of 905,000 evaluations). Such a
/// sample is read on the line from the window's own side: the same point within the
/// sample's own rounding, which its error already carries.
#[derive(Clone, Copy)]
struct Cell {
    lo: f64,
    hi: f64,
    /// `hi` is the face's last line: no part of the face lies above it (PF2015).
    last: bool,
}

impl Cell {
    /// The cell of `lines` (ascending) holding `u`, unbounded past the outermost lines.
    fn of(lines: &[f64], u: f64) -> Self {
        let i = lines.partition_point(|&k| k <= u);
        Self {
            lo: i
                .checked_sub(1)
                .and_then(|j| lines.get(j))
                .copied()
                .unwrap_or(f64::NEG_INFINITY),
            hi: lines.get(i).copied().unwrap_or(f64::INFINITY),
            last: false,
        }
    }

    /// The cell as [`Self::of`], its upper line marked [`Self::last`] where it is `end`, the
    /// face's extent's end.
    ///
    /// The face's extent `(start, end)` may pass its first or last line by a rounding of `u`
    /// alone: a trim that starts on the line and is stored a rounding below it. A window in
    /// that sliver is in the face's first (last) cell, and its samples are read on the line
    /// from the face's side, never from the net's span past it (PF2692: a thread's groove
    /// flank, its trim one ulp below the radial law's knot where the face starts, was read
    /// from the span below, and `G` jumped by 7.5e-4 of itself where `u` reached the knot).
    fn within(lines: &[f64], u: f64, (start, end): (f64, f64)) -> Self {
        let sliver = |line: f64, at: f64| (line - at).abs() <= gamma(PCURVE_ROUNDINGS) * at.abs();
        let u = match (lines.first(), lines.last()) {
            (Some(&first), _) if u < first && sliver(first, start) => first,
            (_, Some(&last)) if u >= last && last < end && sliver(last, end) => last.next_down(),
            _ => u,
        };
        let cell = Self::of(lines, u);
        let last = cell.hi == end || (end > cell.hi && sliver(cell.hi, end));
        Self { last, ..cell }
    }

    /// Where and from which side the surface is read for a sample at `u` with rounding `du`.
    /// Off the cell's upper line by `du` at most, from below, at the line where `u` lies past
    /// it; within `du` of its lower line, from above, at that line where `u` lies below it;
    /// elsewhere, and on an inner upper line itself, `u` from above, as every other sample and
    /// the band cells' ends read it (a farther sample is a crossing the search missed, left as
    /// it is). On the face's [`Self::last`] line, from below: nothing of the face lies above
    /// it (PF2015: a trim at a face's last knot, a crease, read from above there, saw `G` jump
    /// by 6e-6 of itself and never converged). A sample inside the cell keeps its place, so
    /// the integrand stays smooth along the window; only the side it is read from turns to
    /// the cell's, which on a closed surface keeps a sample a rounding below the period line
    /// on its own copy of the net.
    fn read(self, u: f64, du: f64) -> (f64, Approach) {
        if (u != self.hi || self.last) && (u - self.hi).abs() <= du {
            (u.min(self.hi), Approach::Below)
        } else if (u - self.lo).abs() <= du {
            (u.max(self.lo), Approach::Above)
        } else {
            (u, Approach::Above)
        }
    }
}

/// The roundings a curved analytic surface's point is taken to carry, of its local terms'
/// size per axis: the local point's own (a radius times a cosine and its trigonometry's),
/// its products by the axes, and the additions after them (72 §14.31).
pub(crate) const POINT_ROUNDINGS: u32 = 8;
/// A plane's point `(O + X u) + Y v` per axis: a product and two additions on the `u` term,
/// one less on the `v` term. Its derivatives are its axes, stored: no rounding.
const PLANE_ROUNDINGS: u32 = 3;
/// The roundings of the frame's origin in an analytic surface's point: the jets add it
/// last (one), the plane's point after its `u` term (two). Far from the world's origin it
/// is most of the point, and of its rounding.
const ORIGIN_ROUNDINGS: u32 = 2;
/// The roundings each of an analytic surface's first derivatives is taken to carry, of its
/// terms' size per axis.
const DERIVATIVE_ROUNDINGS: u32 = 8;
/// The roundings a pcurve's point and derivative are taken to carry, of their size: a line
/// or a circle's centre and radius terms, or a cubic's de Boor steps.
const PCURVE_ROUNDINGS: u32 = 8;

/// A bound of the rounding of a pcurve's point `q`, summed from terms of the size `build`
/// ([`conic_size`]).
fn point_rounding(q: Point2, build: f64) -> f64 {
    gamma(PCURVE_ROUNDINGS) * q.x.abs().max(q.y.abs()).max(build)
}

/// The part of its face a span of a trim runs over, or of its edge a span of a strip, below
/// which the 5-point rule is tried first. A trim cut into thousands of spans by its own knots
/// has as many pieces whatever the accuracy, each far smoother than the larger rule needs.
const SMALL: f64 = 1.0 / 256.0;

/// The rules of a trim's span, `small` as [`SMALL`] says.
const fn outer(small: bool) -> &'static [&'static Rule] {
    if small { &[&K5, &K7] } else { &[&K7] }
}

/// The share of the asked accuracy a band's cells are held to: they are few beside the trims'
/// samples, so holding them closer costs little and keeps their estimates out of the sum.
const CELL: f64 = 0.1;

/// The roundings of a component's own evaluation from the point and normal: the powers,
/// the products, the normal's length.
pub(crate) const EVAL_ROUNDINGS: u32 = 10;

/// A bound of the rounding of a NURBS pcurve's derivative over `[a, b]`, from its control
/// polygon (research 75 §13.77).
///
/// The derivative is the sum `Σ N'_i P_i` (over `w` and less `w' C` for a rational curve).
/// Its terms are of the polygon's size over the knot gaps, not of the derivative's: where
/// the points are close together and far from the origin they cancel, and the sum's rounding
/// is that of the terms. On a span `Σ |N'_i| <= 2 p / g`, `g` the least gap
/// `U[j + p] - U[j]` of the degree `p - 1` functions there; each term carries the basis
/// recurrences' and the sum's roundings, `4 p + 8` in all. A rational curve's
/// numerator and weight derivatives are bounded alike, and the quotient adds the point's
/// rounding times the weight's derivative: each over the least weight. The largest over
/// the spans `[a, b]` meets.
fn derivative_rounding<const D: usize>(curve: &NurbsCurve<D>, a: f64, b: f64) -> f64 {
    let p = curve.degree();
    let knots = curve.knots();
    let points = curve.points();
    let weights = curve.weights();
    let Ok(rounds) = u32::try_from(4 * p + 8) else {
        return f64::INFINITY;
    };
    let domain = curve.domain();
    let (a, b) = (a.max(domain.min()), b.min(domain.max()));
    let mut most = 0.0_f64;
    // The knots do not fall, so the spans `[a, b]` meets start at the last knot not past
    // `a` and stop at the first not before `b`: found by search, not by a walk from the
    // first span, so a pcurve of many spans cut into many windows costs each window its
    // own spans only.
    let first = p.max(knots.partition_point(|&k| k <= a).saturating_sub(1));
    for s in first..points.len() {
        let (Some(&lo), Some(&hi)) = (knots.get(s), knots.get(s + 1)) else {
            break;
        };
        if lo.partial_cmp(&b) != Some(core::cmp::Ordering::Less) {
            break;
        }
        if !(lo < hi && hi > a) {
            continue;
        }
        let gap = (s + 1 - p..=s)
            .filter_map(|j| Some(knots.get(j + p)? - knots.get(j)?))
            .fold(f64::INFINITY, f64::min);
        let Some(near) = points.get(s - p..=s) else {
            continue;
        };
        let reach = 2.0 * p as f64 / gap;
        let size = near
            .iter()
            .fold(0.0_f64, |m, q| q.iter().fold(m, |m, x| m.max(x.abs())));
        let bound = match weights.and_then(|w| w.get(s - p..=s)) {
            None => reach * size,
            Some(w) => {
                let (least, largest) = w
                    .iter()
                    .fold((f64::INFINITY, 0.0_f64), |(l, h), &x| (l.min(x), h.max(x)));
                let weighted = near.iter().zip(w).fold(0.0_f64, |m, (q, x)| {
                    q.iter().fold(m, |m, c| m.max((c * x).abs()))
                });
                reach * (weighted + size * largest) * (1.0 + largest / least) / least
            }
        };
        most = most.max(bound);
    }
    gamma(rounds) * most
}

/// The rounding of an exact pcurve's `u` derivative ([`OnChart`]: a 3-D curve through an
/// analytic surface's chart inverse) over one window of the trim, where its 3-D curve is a
/// NURBS curve (88 `PF1140`).
///
/// The chart is exact, but the 3-D curve's derivative carries its polygon's rounding
/// ([`derivative_rounding`]): a fitted edge curve whose knots are close together has
/// derivatives far below its terms, and their rounding, taken through the chart, makes the
/// pcurve's `u` derivative noisy far above its own size (a trimmed torus face's edges at
/// 1e-12, the trim's derivative noisy at 1e-11 of itself). At a point the chart's first
/// derivative is linear in the 3-D curve's, so a derivative off by up to `r` on each axis
/// moves `u'` by up to `r` times the sum of `|u'|` the chart gives each axis's unit vector:
/// the inverse Jacobian's `u` row, read at the sample. A NURBS pcurve's own polygon
/// rounding is [`derivative_rounding`] alone; any other 3-D curve's derivative is a closed
/// form's, and none is added.
struct ChartNoise<'c> {
    curve: &'c OnChart,
    /// [`derivative_rounding`] of the 3-D curve over the window, at its own parameter.
    rounding: f64,
}

impl<'c> ChartNoise<'c> {
    /// `None` where the 3-D curve is not a NURBS curve or its bound is not finite.
    fn of(curve: &'c OnChart, a: f64, b: f64) -> Option<Self> {
        let Curve::Nurbs(c) = curve.curve() else {
            return None;
        };
        let shift = curve.shift();
        let (ca, cb) = (shift.unapply(a), shift.unapply(b));
        let rounding = derivative_rounding(c, ca.min(cb), ca.max(cb));
        (rounding.is_finite() && rounding > 0.0).then_some(Self { curve, rounding })
    }

    /// The pcurve's point and derivative at `t`, the same bits as its own jet, and the bound
    /// of `u'`'s rounding there: the 3-D curve's jet is evaluated once, then taken through
    /// the chart with its derivative and with each axis's unit vector. The bound is `0`
    /// where the chart's map is not finite (on a turn's axis), which adds nothing.
    fn at(&self, t: f64) -> (Point2, Vec2, f64) {
        let mut point = None;
        let j = self.curve.jet_through::<f64, 1>(t, Approach::Above, |at| {
            let c = self.curve.curve().jet_over::<f64, 1>(at, Approach::Above);
            point = Some(c.point);
            c
        });
        let [d] = j.d;
        let Some(point) = point else {
            return (j.point, d, 0.0);
        };
        let mut reach = 0.0;
        for e in [
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        ] {
            let [u] = self
                .curve
                .jet_through::<f64, 1>(t, Approach::Above, |_| CurveJet { point, d: [e] })
                .d;
            reach += u.x.abs();
        }
        let r = reach * self.rounding;
        (j.point, d, if r.is_finite() { r } else { 0.0 })
    }
}

/// A bound of the rounding of a net's first derivative along `axis`, on every axis, over
/// the spans `[lo, hi]` meets (74 `MR2a` as built): [`derivative_rounding`]'s for a surface.
///
/// The derivative is `Σ N'_i(u) N_j(v) P_ij` (over `w` and less `w_u S` for a rational
/// net). The `v` basis sums to one, so along `u` the terms are of the polygon's size times
/// `Σ |N'_i| <= 2 p / g`, `g` the least gap `U[i + p] - U[i]` of the degree `p - 1`
/// functions on those spans. A net traced in many short spans (a blend's net far out,
/// stations a floor apart) has derivatives far below those terms, so the sum rounds at the
/// terms' size, which the plain model (`gamma` of the derivative's own size) misses. Each
/// term carries both directions' basis recurrences and the sums, `4 (p + q) + 8`
/// roundings; a rational net's quotient adds the point's rounding times the weight's
/// derivative, each over the least weight. The polygon's largest point and weight stand
/// for every span's (a bound, not the least one).
fn polygon_rounding(net: &NurbsSurface<3>, axis: ParamAxis, range: (f64, f64)) -> f64 {
    Polygon::of(net).map_or(f64::INFINITY, |p| p.along(net, axis, range))
}

/// Where along `u` a line of `net` at `u` read from above is evaluated, as a range for
/// [`Polygon::along`]: just above `u`, and at or past either end of the domain the end span,
/// which the line reads there. No span lies past an end, and over none the bound would read
/// nothing: the last attempt then stopped at a blend net's end at 1e-12, the rounding of its
/// short spans' partials unread.
fn read_span(net: &NurbsSurface<3>, u: f64) -> (f64, f64) {
    let d = net.domain();
    let (first, last) = (d.min().x, d.max().x);
    if u >= last {
        (last.next_down(), last)
    } else {
        let u = u.max(first);
        (u, u.next_up())
    }
}

/// What [`polygon_rounding`] reads of a whole net, once: its roundings and its polygon's
/// largest point and weights. Only the reach over the knot gaps depends on the spans.
#[derive(Clone, Copy)]
struct Polygon {
    /// `gamma` of each term's roundings.
    g: f64,
    /// The largest control-point coordinate.
    size: f64,
    /// A rational net's `weighted + size * largest`, `1 + largest / least` and `least`.
    rational: Option<(f64, f64, f64)>,
}

impl Polygon {
    /// `None` where the roundings overflow a count: then no bound.
    fn of(net: &NurbsSurface<3>) -> Option<Self> {
        let rounds =
            u32::try_from(4 * (net.degree(ParamAxis::U) + net.degree(ParamAxis::V)) + 8).ok()?;
        let size = net
            .points()
            .points()
            .iter()
            .fold(0.0_f64, |m, q| q.iter().fold(m, |m, x| m.max(x.abs())));
        let rational = match (net.weights(), net.weighted_points()) {
            (Some(w), Some(wp)) => {
                let (least, largest) = w
                    .points()
                    .iter()
                    .fold((f64::INFINITY, 0.0_f64), |(l, h), &x| (l.min(x), h.max(x)));
                let weighted = wp
                    .points()
                    .iter()
                    .fold(0.0_f64, |m, q| q.iter().fold(m, |m, x| m.max(x.abs())));
                Some((weighted + size * largest, 1.0 + largest / least, least))
            }
            _ => None,
        };
        Some(Self {
            g: gamma(rounds),
            size,
            rational,
        })
    }

    /// The bound along `axis` over the spans `[lo, hi]` meets.
    fn along(self, net: &NurbsSurface<3>, axis: ParamAxis, (lo, hi): (f64, f64)) -> f64 {
        let p = net.degree(axis);
        let knots = net.knots(axis);
        if p == 0 {
            return 0.0;
        }
        let first = p.max(knots.partition_point(|&k| k <= lo).saturating_sub(1));
        let mut gap = f64::INFINITY;
        for s in first..knots.len().saturating_sub(p + 1) {
            let (Some(&a), Some(&b)) = (knots.get(s), knots.get(s + 1)) else {
                break;
            };
            if a.partial_cmp(&hi) != Some(core::cmp::Ordering::Less) {
                break;
            }
            if !(a < b && b > lo) {
                continue;
            }
            gap = (s + 1 - p..=s)
                .filter_map(|j| Some(knots.get(j + p)? - knots.get(j)?))
                .fold(gap, f64::min);
        }
        if gap == f64::INFINITY {
            return 0.0;
        }
        let reach = 2.0 * p as f64 / gap;
        let bound = match self.rational {
            Some((a, b, least)) => reach * a * b / least,
            None => reach * self.size,
        };
        self.g * bound
    }
}

impl Terms {
    /// An exact offset's errors at `(u, v)`, `u` read from `side`, of the readings `s`,
    /// `su`, `sv` (row `PF2951`): [`Terms::Enclosed`] from the offset's enclosure there
    /// ([`scx_surface::Offset::partials_enclosed`], the piece `side` picks at a break).
    /// [`Terms::Unknown`] where an enclosure is not finite: no bound.
    ///
    /// An offset of a net continued by a short span past a knot (the pin's Ruled
    /// continuation, `8e-5`) has derivatives that round at its polygon's size over that span,
    /// far above their own: the plain model missed it, and no piece of a sliver read there
    /// met its floor (the pin's railed-loft shell, 88 `PF2951`).
    fn enclosed(
        offset: &scx_surface::Offset,
        (u, side): (f64, Approach),
        v: f64,
        (s, su, sv): (Vec3, Vec3, Vec3),
    ) -> Self {
        let j = offset.partials_enclosed(Point2::new(u, v), [side, Approach::Above]);
        let far = |at: Option<[scx_num::interval::Ivl; 3]>, x: Vec3| -> Option<Vec3> {
            let [a, b, c] = at?;
            let e = |i: scx_num::interval::Ivl, x: f64| (x - i.lo).abs().max((i.hi - x).abs());
            let d = Vec3::new(e(a, x.x), e(b, x.y), e(c, x.z));
            (d.x.is_finite() && d.y.is_finite() && d.z.is_finite()).then_some(d)
        };
        match (
            far(j.get(0, 0), s),
            far(j.get(1, 0), su),
            far(j.get(0, 1), sv),
        ) {
            (Some(point), Some(du), Some(dv)) => Self::Enclosed { point, du, dv },
            _ => Self::Unknown,
        }
    }
}

fn max_abs(v: Vec3) -> f64 {
    v.x.abs().max(v.y.abs()).max(v.z.abs())
}

fn abs3(v: Vec3) -> Vec3 {
    Vec3::new(v.x.abs(), v.y.abs(), v.z.abs())
}

/// What a surface's point and first derivatives are summed from, per axis: the size their
/// rounding is relative to (72 §14.31).
#[derive(Clone, Copy)]
pub(crate) enum Terms {
    /// An analytic kind: its frame's origin plus a local point along the three axes, the
    /// local point's `x` and `y` a radius by a cosine and a sine (or a plane's `u`, `v`) and
    /// its `z` along the axis, each rounded relative to its own size.
    Frame {
        /// `gamma` of the local terms' roundings in the point, and in the derivatives.
        point: f64,
        derivative: f64,
        origin: Vec3,
        axes: [Vec3; 3],
        /// Per world axis, `|x_i| + |y_i|`, `|z_i|` and `|origin_i|`.
        radial: Vec3,
        along: Vec3,
        at: Vec3,
    },
    /// A NURBS surface: a convex combination of its control points, per axis the largest
    /// control point's size, and the roundings of its de Boor steps and division; and,
    /// where [`Terms::with_polygon`] set them, the rounding of its first derivatives from
    /// its control polygon over the knot gaps (`0` otherwise).
    Hull {
        size: Vec3,
        rounds: u32,
        du: f64,
        dv: f64,
    },
    /// A kind this crate does not know: the point's largest axis, on every axis.
    Unknown,
    /// The point's and first derivatives' errors per axis, proved at the sample: each the
    /// distance from the value read to the far end of the surface's own enclosure of it
    /// there, which holds the exact value, so the reading's rounding is in it
    /// ([`Terms::enclosed`]).
    Enclosed { point: Vec3, du: Vec3, dv: Vec3 },
}

impl Terms {
    pub(crate) fn of(surface: &Surface) -> Self {
        let curved = (gamma(POINT_ROUNDINGS), gamma(DERIVATIVE_ROUNDINGS));
        let ((point, derivative), frame) = match surface {
            Surface::Plane(k) => ((gamma(PLANE_ROUNDINGS), 0.0), k.frame()),
            Surface::Cylinder(k) => (curved, k.frame()),
            Surface::Cone(k) => (curved, k.frame()),
            Surface::Sphere(k) => (curved, k.frame()),
            Surface::Torus(k) => (curved, k.frame()),
            Surface::Nurbs(n) => return Self::hull(n),
            _ => return Self::Unknown,
        };
        let origin = frame.origin() - Point3::new(0.0, 0.0, 0.0);
        let (x, y, z) = (*frame.x(), *frame.y(), *frame.z());
        Self::Frame {
            point,
            derivative,
            origin,
            axes: [x, y, z],
            radial: abs3(x) + abs3(y),
            along: abs3(z),
            at: abs3(origin),
        }
    }

    /// A NURBS net's terms: per axis its largest control point, and the roundings of its de
    /// Boor steps and division.
    fn hull(n: &NurbsSurface<3>) -> Self {
        let size = n
            .points()
            .points()
            .iter()
            .fold(Vec3::new(0.0, 0.0, 0.0), |m: Vec3, p| {
                let [x, y, z] = *p;
                Vec3::new(m.x.max(x.abs()), m.y.max(y.abs()), m.z.max(z.abs()))
            });
        let degrees = n.degree(ParamAxis::U) + n.degree(ParamAxis::V);
        // Each de Boor step is two products and a sum; a rational one divides.
        let rounds = u32::try_from(3 * degrees + 4).unwrap_or(u32::MAX);
        Self::Hull {
            size,
            rounds,
            du: 0.0,
            dv: 0.0,
        }
    }

    /// A net's terms with its first derivatives' rounding bounded from its control polygon
    /// over `[u_lo, u_hi] x [v_lo, v_hi]` ([`polygon_rounding`]); other terms as they are.
    fn with_polygon(self, net: &NurbsSurface<3>, u: (f64, f64), v: (f64, f64)) -> Self {
        match self {
            Self::Hull { size, rounds, .. } => Self::Hull {
                size,
                rounds,
                du: polygon_rounding(net, ParamAxis::U, u),
                dv: polygon_rounding(net, ParamAxis::V, v),
            },
            terms => terms,
        }
    }

    /// The terms with the `u` derivative's polygon rounding `du` ([`Terms::Hull`] only).
    fn with_du(self, du: f64) -> Self {
        match self {
            Self::Hull {
                size, rounds, dv, ..
            } => Self::Hull {
                size,
                rounds,
                du,
                dv,
            },
            terms => terms,
        }
    }

    /// Per axis, the rounding of the point `s` and of the derivatives `su`, `sv`; `None`
    /// for derivatives that are exact.
    pub(crate) fn rounding(self, s: Vec3, su: Vec3, sv: Vec3) -> (Vec3, Option<(Vec3, Vec3)>) {
        match self {
            Self::Frame {
                point,
                derivative,
                origin,
                axes: [x, y, z],
                radial,
                along,
                at,
            } => {
                // A local vector's terms per world axis: its radial part (`x`, `y`) along
                // both radial axes, its `z` part along the axis.
                let terms = |v: Vec3| {
                    let (vx, vy) = (v.dot(x), v.dot(y));
                    radial * (vx * vx + vy * vy).sqrt() + along * v.dot(z).abs()
                };
                let at = at * gamma(ORIGIN_ROUNDINGS) + terms(s - origin) * point;
                let derivatives =
                    (derivative != 0.0).then(|| (terms(su) * derivative, terms(sv) * derivative));
                (at, derivatives)
            }
            Self::Hull {
                size,
                rounds,
                du,
                dv,
            } => {
                let g = gamma(rounds);
                let s = abs3(s);
                let point = Vec3::new(size.x.max(s.x), size.y.max(s.y), size.z.max(s.z)) * g;
                let (a, b) = ((max_abs(su) * g).max(du), (max_abs(sv) * g).max(dv));
                (point, Some((Vec3::new(a, a, a), Vec3::new(b, b, b))))
            }
            Self::Enclosed { point, du, dv } => (point, Some((du, dv))),
            Self::Unknown => {
                let g = gamma(POINT_ROUNDINGS);
                let (p, a, b) = (max_abs(s) * g, max_abs(su) * g, max_abs(sv) * g);
                (
                    Vec3::new(p, p, p),
                    Some((Vec3::new(a, a, a), Vec3::new(b, b, b))),
                )
            }
        }
    }
}

impl Inner<'_> {
    /// The rounding of the components at the surface point `s` (`p` about the reference)
    /// with normal `n = su x sv`, into `error`, and their change per unit `u` through the
    /// point, into `along`: the point's rounding and the reference's subtraction, the
    /// derivatives' carried through the cross product and its own, moved through each
    /// component ([`Set::rounding`]), and the components' evaluation.
    fn sample_rounding(
        &self,
        terms: Terms,
        (s, p): (Vec3, Vec3),
        (su, sv): (Vec3, Vec3),
        n: Vec3,
        error: &mut [f64],
        along: &mut [f64],
    ) {
        let (point, derivatives) = terms.rounding(s, su, sv);
        let dp = point + abs3(p) * gamma(1);
        let (a, b) = (abs3(su), abs3(sv));
        // Each axis of `su x sv` is two products less one another: their rounding, and the
        // derivatives' carried through them. Exact derivatives (a plane's stored axes)
        // carry nothing, and their zero terms are left out: every term is a finite size,
        // so adding `+0` would leave the same bits.
        let g2 = gamma(2);
        let own = Vec3::new(
            g2 * (a.y * b.z + a.z * b.y),
            g2 * (a.z * b.x + a.x * b.z),
            g2 * (a.x * b.y + a.y * b.x),
        );
        let dn = match derivatives {
            None => own,
            Some((du, dv)) => Vec3::new(
                own.x + du.y * b.z + a.y * dv.z + du.z * b.y + a.z * dv.y,
                own.y + du.z * b.x + a.z * dv.x + du.x * b.z + a.x * dv.z,
                own.z + du.x * b.y + a.x * dv.y + du.y * b.x + a.y * dv.x,
            ),
        };
        self.set
            .rounding((p, n), (dp, dn), su, gamma(EVAL_ROUNDINGS), error, along);
    }

    /// `G(u, v) = ∫_base^v F(u, s) ds` into `g` and its error into `ge`, and into `peak` the
    /// largest of the integrand (`f`) and of its change along `u` through the point (`du`) at
    /// the nodes: what an error in `v` or in `u` moves `G` by, per unit. The surface is read
    /// at `u` from `side` ([`Cell::read`]).
    fn at(
        &self,
        (u, side): (f64, Approach),
        (base, v): (f64, f64),
        jets: &mut SurfaceJets<'_, 1>,
        g: &mut [f64],
        ge: &mut [f64],
        peak: &mut Peaks,
        meter: &mut Meter<'_>,
    ) -> Result<(), Fail> {
        let (lo, hi, sign) = if v >= base {
            (base, v, 1.0)
        } else {
            (v, base, -1.0)
        };
        // NaN ends integrate nothing, as an empty interval.
        if lo.partial_cmp(&hi) != Some(std::cmp::Ordering::Less) {
            return Ok(());
        }
        let n = self.set.len();
        // (u is fixed here: a turned kind's axes and trig at u are built once, XT13)
        let mut line = jets.iso_u(u, side);
        // The span the line is read on.
        let terms = match self.polygon {
            Some((net, polygon)) => {
                self.terms
                    .with_du(polygon.along(net, ParamAxis::U, read_span(net, u)))
            }
            None => self.terms,
        };
        let mut ends = Vec::new();
        ends.push(lo);
        let first = self.v_breaks.partition_point(|&b| b <= lo);
        let above = self.v_breaks.iter().skip(first);
        ends.extend(above.copied().take_while(|&b| b < hi));
        ends.push(hi);
        for w in ends.windows(2) {
            let [a, b] = *w else { continue };
            let mut floor = [0.0; MAX_COMPONENTS];
            for (f, d) in floor.iter_mut().zip(&self.density) {
                *f = d * (b - a);
            }
            let tol = Tol {
                accuracy: self.accuracy,
                floor: floor.get(..n).unwrap_or_default(),
                within_rounding: self.counted,
            };
            // A trim that runs along the base or a break leaves a span of a few roundings.
            // A plane's integrand along `v` is a polynomial of degree 3 at most (its point
            // affine in `(u, v)`, its normal constant, the monomials of degree 3 at most):
            // one piece of the 3-point Gauss rule, exact to degree 5 (pin #23863). So is a
            // volume's along a surface affine along `v` ([`Inner::flux_exact`]).
            let rules: &[&Rule] = if self.plane.is_some() || self.flux_exact {
                &[&G3]
            } else if b - a <= self.short {
                &[&K3]
            } else if self.low {
                &[&K5, &K15]
            } else {
                &[&K15]
            };
            kronrod::integrate(
                rules,
                (a, b),
                tol,
                g.get_mut(..n).unwrap_or_default(),
                ge.get_mut(..n).unwrap_or_default(),
                meter,
                |s, out, _| {
                    let (point, su, sv) = if let Some(a) = &self.plane {
                        ((a.origin + a.x * u + a.y * s).to_vec(), a.x, a.y)
                    } else {
                        let j = line.jet(s, Approach::Above);
                        let (Some(su), Some(sv)) = (j.get(1, 0), j.get(0, 1)) else {
                            return Err(Fail::NotFinite);
                        };
                        (j.point(), su, sv)
                    };
                    let p = point - self.reference;
                    let nrm = su.cross(sv);
                    self.set.eval(p, nrm, out.value);
                    for (f, v) in peak.f.iter_mut().zip(out.value.iter()) {
                        *f = larger(v.abs(), *f);
                    }
                    if out.rounds {
                        let mut along = [0.0; MAX_COMPONENTS];
                        let along = along.get_mut(..out.rounding.len()).unwrap_or_default();
                        let at = (point, p);
                        let terms = match self.offset {
                            Some(o) => Terms::enclosed(o, (u, side), s, (point, su, sv)),
                            None => terms,
                        };
                        self.sample_rounding(terms, at, (su, sv), nrm, out.rounding, along);
                        for (d, a) in peak.du.iter_mut().zip(along.iter()) {
                            *d = larger(*a, *d);
                        }
                    }
                    Ok(())
                },
            )?;
        }
        if sign < 0.0 {
            for x in g.iter_mut().take(n) {
                *x = -*x;
            }
        }
        Ok(())
    }
}

/// The evaluations a first attempt may take where the coordinates' rounding may be what
/// stops it: a face that converges takes at most tens of thousands (the costliest in the
/// tests, a sphere's lunes at 1e-9, 50,000 in all, a body of ten faces), the nested bisection of one that does
/// not is bounded only by 100,000 pieces a call, two deep (see [`integrate`]).
pub(crate) const FIRST_WORK: u64 = 200_000;

/// The face's `set` integrals about its reference, each piece held to `accuracy / 10`.
///
/// Where the coordinates' own rounding (`eps` of the distance from the origin, over the
/// face's size: [`reachable`]) is above that, the integration may be unable to meet it: a
/// piece's difference of rules is the rounding's, however it is cut. Then the first attempt
/// is made as always but with a bound on the work it may take; if it gives up
/// (`StepControl`) the face is integrated again with each piece held to the rounding, and
/// the rounding times the face's scale is added to the stated error. A request the
/// coordinates allow never reaches the second attempt and its result is the same bits as
/// without it.
///
/// A net face far out ([`LOCAL_REACH`]) is first moved to its own origin ([`Local`]),
/// exactly, and the test is made on the moved coordinates: it then integrates as it does in
/// place (74 `MR1t` as built). Every other face is evaluated where it is, as before.
///
/// Where the outer rule still gives up, the face is integrated once more with the inner
/// integrals' stated error read as the outer samples' noise ([`InnerError::Noise`]). Each
/// `G(u, v)` is its own adaptive integral, and where its cuts change with `u` it steps by up
/// to its error: the outer rule sees a jump whose difference of rules shrinks with the piece
/// as its share of the floor does, so halving never passes it (a thin wall round a corner,
/// radius 1e-3 a few units out, at 1e-12: 88 `PF38`). The jump is within what the inner
/// errors already state, and the piece's error gains it. The pin passes the same pieces by
/// holding each to the whole face's scale, at least 1e-12 absolute; scx keeps the per-piece
/// share and states the inner noise instead. On a net in place (a blend's face) that attempt
/// also reads the net's polygon rounding over the span at each inner integral's `u`, as a
/// moved net does over its whole range: one short span at a net's end has partials that
/// round at its polygon's size over its gap, far above their own, and its inner rules can
/// then differ by that however they cut (88 `PF99`). A face that converges never reaches
/// this attempt: its result is the same bits as without it.
pub(crate) fn integrate(
    face: Face<'_>,
    set: Set,
    accuracy: f64,
    meter: &mut Meter<'_>,
) -> Result<FaceIntegral, MassError> {
    let Some(b) = face.bounding_box() else {
        return attempt(
            face,
            set,
            accuracy / 10.0,
            0.0,
            None,
            InnerError::Carried,
            meter,
        );
    };
    let (min, max, size) = (b.min(), b.max(), b.max_length());
    let far = pcurve_far(face);
    // A net face far out is evaluated about its own origin, where its terms round at its
    // size; then only what that frame still cannot give is the coordinates'.
    let local = Local::of(face.surface(), reference(b.mid(), size));
    let noise = match &local {
        Some(l) => l.reachable(far, min, max, size),
        None => reachable_on(face.surface(), far, min, max, size),
    };
    let local = local.as_ref();
    let held = accuracy / 10.0;
    let (first, held, reported) = if noise <= held {
        let first = attempt(face, set, held, 0.0, local, InnerError::Carried, meter);
        (first, held, 0.0)
    } else {
        meter.allow(Some(FIRST_WORK));
        let first = attempt(face, set, held, 0.0, local, InnerError::Carried, meter);
        meter.allow(None);
        let first = match first {
            Err(MassError::Defect(MassDefect::StepControl { .. })) => {
                attempt(face, set, noise, noise, local, InnerError::Carried, meter).map(retried)
            }
            done => done,
        };
        (first, noise, noise)
    };
    match first {
        Err(MassError::Defect(MassDefect::StepControl { .. })) => {
            attempt(face, set, held, reported, local, InnerError::Noise, meter).map(retried)
        }
        done => done,
    }
}

/// An integral made by [`integrate`]'s second or third attempt, owing [`Owed::ScxRetry`]
/// (PF1222): scx's own retry chain, which the pin does not have (it holds each piece to the
/// face's scale up front). The first attempt, each piece held to `accuracy / 10` (with a bound
/// on its work where the coordinates' rounding is above that), gave up with `StepControl`,
/// and the face was integrated again held to the rounding, or with the inner integrals'
/// stated error read as the outer samples' noise. Kept: holding to the rounding up front
/// loosens the stated error of faces the first attempt meets (retry-fix1). The caller that
/// holds the operation's scratch owes it on the result.
fn retried(mut integral: FaceIntegral) -> FaceIntegral {
    integral.owed = Some(Owed::ScxRetry);
    integral
}

/// How the outer rule reads the inner integrals' stated error.
#[derive(Clone, Copy, PartialEq, Eq)]
enum InnerError {
    /// Beside the value only: the outer rule resolves `G` as if exact.
    Carried,
    /// Also as the outer samples' noise: a piece whose rules differ by no more than the
    /// inner errors can make them passes, and its error gains that ([`integrate`]).
    Noise,
}

/// One attempt of [`integrate`]: each piece held to `held`, `reported` times the scale added
/// to the error, the surface evaluated about `local`'s origin where there is one, the inner
/// integrals' error read by the outer rule as `inner_error` says.
fn attempt(
    face: Face<'_>,
    set: Set,
    held: f64,
    reported: f64,
    local: Option<&Local>,
    inner_error: InnerError,
    meter: &mut Meter<'_>,
) -> Result<FaceIntegral, MassError> {
    let id: FaceId = face.id();
    let at = Entity::from(id);
    let bbox = face
        .bounding_box()
        .ok_or(MassError::Unsupported(MassUnsupported::NoBox { at }))?;
    let size = bbox.max_length();
    let reference = reference(bbox.mid(), size);
    let surface = face.surface();
    let domain = surface.domain();
    let periods = (domain.u.period(), domain.v.period());
    let (pieces, corners) = pieces(face, periods)?;

    // Each piece's samples: the extents, the base, the lengths and the crossings.
    let mut sampled = Vec::with_capacity(pieces.len());
    let (mut u_lo, mut u_hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let (mut v_lo, mut v_hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let mut total = 0.0;
    for p in &pieces {
        let pts: Vec<(f64, Point2)> = (0..=SAMPLES)
            .map(|i| {
                let t = p.lo + (p.hi - p.lo) * f64::from(i) / f64::from(SAMPLES);
                (t, p.point(t))
            })
            .collect();
        let mut len = 0.0;
        for w in pts.windows(2) {
            if let [(_, a), (_, b)] = w {
                len += (*b - *a).length();
            }
        }
        for (_, q) in &pts {
            u_lo = u_lo.min(q.x);
            u_hi = u_hi.max(q.x);
            v_lo = v_lo.min(q.y);
            v_hi = v_hi.max(q.y);
        }
        total += len;
        sampled.push((pts, len));
    }
    let mut value = [0.0; MAX_COMPONENTS];
    let mut error = [0.0; MAX_COMPONENTS];
    if pieces.is_empty() || !(u_lo <= u_hi && v_lo <= v_hi) {
        return Ok(FaceIntegral {
            reference,
            value,
            error,
            owed: None,
        });
    }
    let extents: Vec<Extent> = sampled
        .iter()
        .map(|(pts, _)| Extent::of(pts.iter().map(|(_, q)| *q)))
        .collect();
    let base = base_v(surface, &extents);
    let sides = bbox.max() - bbox.min();
    let area = area_estimate(sides);
    let powers = set.powers();
    let mut scale = [0.0; MAX_COMPONENTS];
    for (s, &p) in scale.iter_mut().zip(&powers) {
        *s = area * (0..p).fold(1.0, |a, _| a * size);
    }
    let uv_area = (u_hi - u_lo) * (v_hi - v_lo);
    let uv_area = if uv_area > 0.0 { uv_area } else { 1.0 };
    let mut density = [0.0; MAX_COMPONENTS];
    for (d, s) in density.iter_mut().zip(&scale) {
        *d = s / uv_area;
    }
    // About `c`, the reference is `reference - c`, exact ([`Local::of`] checks it).
    let (evaluated, origin) = match local {
        Some(l) => (&l.net, Point3::new(0.0, 0.0, 0.0) + l.c),
        None => (surface, Point3::new(0.0, 0.0, 0.0)),
    };
    // A moved net's derivatives are bounded from its polygon, and its inner rule reads that
    // bound (74 `MR2a` as built). A net in place does so only in a stuck face's last
    // attempt, its `u` bound taken per inner integral (88 `PF99`); every other face in place
    // integrates as before, to the bit.
    let offset = match (local, inner_error, surface) {
        (None, InnerError::Noise, Surface::Procedural(p)) => match p.definition() {
            Definition::Offset(o) => Some(o),
            _ => None,
        },
        _ => None,
    };
    let in_place = match (local, inner_error) {
        (None, InnerError::Noise) if offset.is_none() => net_of(surface),
        _ => None,
    };
    let terms = match (local, in_place) {
        (Some(_), _) => net_of(evaluated).map_or_else(
            || Terms::of(evaluated),
            |n| Terms::hull(n).with_polygon(n, (u_lo, u_hi), (v_lo, v_hi)),
        ),
        (None, Some(n)) => Terms::hull(n).with_polygon(n, (u_lo, u_hi), (v_lo, v_hi)),
        (None, None) => Terms::of(evaluated),
    };
    let inner = Inner {
        set,
        reference: reference - origin,
        terms,
        counted: local.is_some() || in_place.is_some() || offset.is_some(),
        polygon: in_place.and_then(|n| Some((n, Polygon::of(n)?))),
        offset,
        plane: PlaneAxes::of(evaluated),
        low: matches!(
            evaluated,
            Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_)
        ),
        flux_exact: set == Set::Volume && evaluated.affine_along_v(),
        short: SHORT * (v_hi - v_lo),
        accuracy: held,
        density,
        v_breaks: if evaluated.affine_along_v() {
            Vec::new()
        } else {
            surface_breaks(surface, Dir::V, v_lo, v_hi)
        },
    };
    // The inner integrals hold `u` and share their nodes in `v` between the surface's
    // breaks: a NURBS surface's bases are computed once per parameter.
    let mut jets = evaluated.jets::<1>();
    let u_lines = surface_breaks(surface, Dir::U, u_lo, u_hi);
    let cell_lines = cell_lines(surface, Dir::U, u_lo, u_hi);
    let mut bands = Bands::new(base, &inner.v_breaks);
    let n = set.len();
    let total = if total > 0.0 { total } else { 1.0 };
    for (p, (_, len)) in pieces.iter().zip(&sampled) {
        let mut ends = vec![p.lo, p.hi];
        ends.extend(p.breaks());
        // The crossings are searched span by span (the pin's `trim_curve_breaks`); the
        // piece's extent and length keep the samples above.
        let curve = match p.path {
            Path::Curve { curve, .. } => Some(curve),
            Path::Segment { .. } => None,
        };
        let search = crossing_samples(curve, (p.lo, p.hi), SAMPLES, |t| p.point(t));
        let us: Vec<(f64, f64)> = search.iter().map(|(t, q)| (*t, q.x)).collect();
        let vs: Vec<(f64, f64)> = search.iter().map(|(t, q)| (*t, q.y)).collect();
        ends.extend(
            crossings(&us, &u_lines, |t| p.point(t).x)
                .iter()
                .map(|c| c.at),
        );
        ends.extend(
            crossings(&vs, &inner.v_breaks, |t| p.point(t).y)
                .iter()
                .map(|c| c.at),
        );
        // perf: SD139. The excursion pass looks at every sample pair against its nearest
        // lines and finds nothing on most trims: +2.9% on a trim of 8,192 spans
        // (`a_trim_of_tiny_spans_measures_as_one_of_few`), against the coil wire's 1e-8 run
        // falling to a fifth.
        ends.extend(excursions(
            &us,
            &u_lines,
            |t, side| p.slope(t, side).x,
            |t| p.point(t).x,
        ));
        ends.extend(excursions(
            &vs,
            &inner.v_breaks,
            |t, side| p.slope(t, side).y,
            |t| p.point(t).y,
        ));
        ends.sort_by(f64::total_cmp);
        ends.dedup();
        let width = p.hi - p.lo;
        let build = p.build();
        let mut band = 0;
        for w in ends.windows(2) {
            let [a, b] = *w else { continue };
            let within = bands.of(p.point(0.5 * (a + b)).y);
            p.pass(&mut bands, (band, within), a);
            band = within;
            let base = bands.floor(band);
            let share = len / total * (b - a) / width;
            let mut floor = [0.0; MAX_COMPONENTS];
            for (f, s) in floor.iter_mut().zip(&scale) {
                *f = s * share;
            }
            let tol = Tol {
                accuracy: held,
                floor: floor.get(..n).unwrap_or_default(),
                within_rounding: true,
            };
            let noise = match p.path {
                Path::Curve {
                    curve: Curve2::Nurbs(c),
                    ..
                } => derivative_rounding(c, a, b),
                _ => 0.0,
            };
            let chart = match p.path {
                Path::Curve {
                    curve: Curve2::OnChart(c),
                    ..
                } => ChartNoise::of(c, a, b),
                _ => None,
            };
            let (from, to) = (p.point(a), p.point(b));
            let cell = Cell::within(&cell_lines, p.point(0.5 * (a + b)).x, (u_lo, u_hi));
            let small = (to.x - from.x).abs() <= SMALL * (u_hi - u_lo)
                && (to.y - from.y).abs() <= SMALL * (v_hi - v_lo);
            // On a plane `G` is a polynomial of degree 4 at most in `(u, v)`, and along a
            // straight piece `(u, v)` is affine in `t`: the integrand `-G du/dt` is one of
            // degree 4 at most in `t`, one 3-point Gauss piece, exact (pin #23863).
            let rules = if inner.plane.is_some() && p.straight() {
                &[&G3][..]
            } else {
                outer(small)
            };
            kronrod::integrate(
                rules,
                (a, b),
                tol,
                value.get_mut(..n).unwrap_or_default(),
                error.get_mut(..n).unwrap_or_default(),
                meter,
                |t, out, meter| {
                    // Where the sample's rounding is read on an exact pcurve, its point and
                    // derivative come with their chart rounding from one curve jet.
                    let (q, d, chart_noise) = match &chart {
                        Some(c) if out.rounds => {
                            let (q, d, r) = c.at(t);
                            (q, d * p.sign(), r)
                        }
                        _ => {
                            let (q, d) = p.at(t);
                            (q, d, 0.0)
                        }
                    };
                    if d.x == 0.0 {
                        return Ok(());
                    }
                    let dq = point_rounding(q, build);
                    let mut g = [0.0; MAX_COMPONENTS];
                    let mut ge = [0.0; MAX_COMPONENTS];
                    let mut peak = Peaks::ZERO;
                    inner.at(
                        cell.read(q.x, dq),
                        (base, q.y),
                        &mut jets,
                        &mut g,
                        &mut ge,
                        &mut peak,
                        meter,
                    )?;
                    // The pcurve's rounding (72 §14.31): a point off by `dq` in `v` moves
                    // `G` by the integrand there times `dq`, and in `u` by `G`'s change
                    // along `u`, at most the integrand's over the span from the base; the
                    // derivative off by its own rounding; the product's.
                    let dd = gamma(PCURVE_ROUNDINGS) * d.x.abs().max(d.y.abs());
                    let span = (q.y - base).abs();
                    let dx = d.x.abs();
                    let reads = g.iter().zip(&ge).zip(peak.f.iter().zip(&peak.du));
                    for ((v, e), ((gv, gerr), (pf, pu))) in
                        out.value.iter_mut().zip(out.error.iter_mut()).zip(reads)
                    {
                        *v = -gv * d.x;
                        *e = gerr * dx
                            + gamma(1) * (gv * d.x).abs()
                            + gv.abs() * dd
                            + (pf + span * pu) * dq * dx;
                    }
                    // A NURBS pcurve's derivative also carries its polygon's rounding, which
                    // may be far above its own size: a rounding, as the step control reads it.
                    // So does an exact pcurve's, its 3-D curve's polygon rounding carried
                    // through the chart (88 `PF1140`).
                    let noise = noise + chart_noise;
                    for (r, gv) in out.rounding.iter_mut().zip(&g) {
                        *r = gv.abs() * noise;
                    }
                    // Where the inner rule passes on its samples' rounding (a moved net),
                    // `G` is off by up to its stated error however the outer rule cuts:
                    // that too is a rounding, as the step control reads it (74 `MR2a`). So
                    // it is where `G`'s own cuts made the outer rule give up (88 `PF38`).
                    if inner.counted || inner_error == InnerError::Noise {
                        for (r, gerr) in out.rounding.iter_mut().zip(&ge) {
                            *r += gerr * dx;
                        }
                    }
                    Ok(())
                },
            )
            .map_err(|f| fail(at, f))?;
        }
        p.pass(&mut bands, (band, 0), p.hi);
        let shift = reference - Point3::new(0.0, 0.0, 0.0);
        if let Some(strip) = p.strip.filter(|_| set != Set::Area) {
            let sign = match p.path {
                Path::Curve { sign, .. } => sign,
                Path::Segment { .. } => 1.0,
            };
            // The strip runs on the surface in place, not a moved net ([`Local`]).
            let strip_terms = Terms::of(surface);
            let mut ends = ends.clone();
            if let Curve::Nurbs(c) = strip.edge {
                ends.extend(c.knots().iter().copied().filter(|&k| p.lo < k && k < p.hi));
                ends.sort_by(f64::total_cmp);
                ends.dedup();
            }
            let mut wide = strip.tol;
            for w in ends.windows(2) {
                let [a, b] = *w else { continue };
                let share = len / total * (b - a) / width;
                let mut floor = [0.0; MAX_COMPONENTS];
                for (f, s) in floor.iter_mut().zip(&scale) {
                    *f = s * share;
                }
                // The strip's samples round at its points' size, which halving cannot
                // resolve where the pcurve's image runs a few roundings from the edge: a
                // piece within it passes, its rounding added to its error (88 `PF99`).
                let tol = Tol {
                    accuracy: held,
                    floor: floor.get(..n).unwrap_or_default(),
                    within_rounding: true,
                };
                kronrod::integrate(
                    outer(b - a <= SMALL * width),
                    (a, b),
                    tol,
                    value.get_mut(..n).unwrap_or_default(),
                    error.get_mut(..n).unwrap_or_default(),
                    meter,
                    |t, out, _| {
                        let rounding = out.rounds.then_some((strip_terms, out.rounding));
                        let at = p.at(t);
                        let w = closure::strip_at(
                            set, surface, &strip, sign, shift, at, t, out.value, rounding,
                        )?;
                        wide = wide.max(w);
                        Ok(())
                    },
                )
                .map_err(|f| fail(at, f))?;
            }
            let mut length = 0.0;
            let mut last = strip.edge.point(p.lo);
            for i in 1..=SAMPLES {
                let t = p.lo + (p.hi - p.lo) * f64::from(i) / f64::from(SAMPLES);
                let q = strip.edge.point(t);
                length += (q - last).length();
                last = q;
            }
            closure::model_error(
                set,
                std::f64::consts::PI * wide * wide * length,
                size,
                &mut error,
            );
        }
    }
    for band in bands.full(&u_lines) {
        let (lo, hi) = band.v;
        let mut widest = Peaks::ZERO;
        for cell in &band.cells {
            let (a, b) = cell.u;
            let mut floor = [0.0; MAX_COMPONENTS];
            for (f, d) in floor.iter_mut().zip(&density) {
                *f = d * (b - a) * (hi - lo);
            }
            let tol = Tol {
                accuracy: held * CELL,
                floor: floor.get(..n).unwrap_or_default(),
                within_rounding: true,
            };
            // Two trims that meet on a floor leave a cell of a few roundings between them.
            let rule = if b - a <= SHORT * (u_hi - u_lo) {
                &K3
            } else {
                &K7
            };
            let count = f64::from(cell.count);
            kronrod::integrate(
                &[rule],
                (a, b),
                tol,
                value.get_mut(..n).unwrap_or_default(),
                error.get_mut(..n).unwrap_or_default(),
                meter,
                |u, out, meter| {
                    inner.at(
                        (u, Approach::Above),
                        (lo, hi),
                        &mut jets,
                        out.value,
                        out.error,
                        &mut widest,
                        meter,
                    )?;
                    for (v, e) in out.value.iter_mut().zip(out.error.iter_mut()) {
                        *v *= count;
                        *e = *e * count.abs() + gamma(1) * v.abs();
                    }
                    // (read as the trim's samples' is, above)
                    if inner.counted || inner_error == InnerError::Noise {
                        for (r, e) in out.rounding.iter_mut().zip(out.error.iter()) {
                            *r += e;
                        }
                    }
                    Ok(())
                },
            )
            .map_err(|f| fail(at, f))?;
        }
        if band.cells.is_empty() {
            // Its ends cancel: only their rounding is left, and no cell has read `G` there.
            let mut g = [0.0; MAX_COMPONENTS];
            let mut ge = [0.0; MAX_COMPONENTS];
            inner
                .at(
                    (band.end, Approach::Above),
                    (lo, hi),
                    &mut jets,
                    &mut g,
                    &mut ge,
                    &mut widest,
                    meter,
                )
                .map_err(|f| fail(at, f))?;
        }
        // The ends' `u` rounds: each moves the band by `G` there times that, `G` at most the
        // largest integrand read times the height.
        for (e, f) in error.iter_mut().zip(&widest.f).take(n) {
            *e += f * (hi - lo) * band.off;
        }
    }
    for Corner { from, to } in corners {
        if set == Set::Area {
            break;
        }
        let (_, leave) = from.params();
        let (enter, _) = to.params();
        let q_end = surface.point(from.end());
        let q_start = surface.point(to.start());
        let e_end = from.strip.map_or(q_end, |s| s.edge.point(leave));
        let e_start = to.strip.map_or(q_start, |s| s.edge.point(enter));
        let Some(vertex) = from
            .strip
            .map(|s| s.end)
            .or_else(|| to.strip.map(|s| s.start))
        else {
            continue;
        };
        let tol = from
            .strip
            .iter()
            .chain(&to.strip)
            .fold(0.0_f64, |m, s| m.max(s.tol));
        let tol = [
            (q_end, e_end),
            (q_start, e_start),
            (e_end, vertex),
            (e_start, vertex),
        ]
        .iter()
        .fold(tol, |m, (a, b)| m.max((*a - *b).length()));
        let polygon = [q_end, e_end, vertex, e_start, q_start].map(|p| p - reference);
        let mut fan = [0.0; MAX_COMPONENTS];
        closure::fan(set, &polygon, &mut fan);
        for ((v, e), f) in value.iter_mut().zip(error.iter_mut()).zip(&fan).take(n) {
            *v += f;
            *e += gamma(1) * v.abs();
        }
        closure::model_error(
            set,
            4.0 / 3.0 * std::f64::consts::PI * tol * tol * tol,
            size,
            &mut error,
        );
    }
    if reported > 0.0 {
        for (e, s) in error.iter_mut().zip(&scale).take(n) {
            *e += reported * s;
        }
    }
    Ok(FaceIntegral {
        reference,
        value,
        error,
        owed: None,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    /// PF2015: a face whose trim reaches a crease knot at its extent's end (the thickened hood
    /// corner's offset face, along its net's last knot `u = 1`) bounds its windows' cell with
    /// that knot, and a sample on it is read from the face's side: from above it would take
    /// the next span's `S_u`, and `G` jumped by 6e-6 of itself across one rounding of `u`.
    #[test]
    fn a_sample_on_a_crease_knot_at_the_faces_end_is_read_from_the_face() {
        // degree 1 in `u`: the knot at 1 is a crease, the net turns there
        let points: Vec<[f64; 3]> = [[0.0, 0.0], [1.0, 0.0], [2.0, 1.0]]
            .iter()
            .flat_map(|[x, z]| (0..2).map(move |j| [*x, f64::from(j), *z]))
            .collect();
        let ku = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(3, 2, points).unwrap();
        let surface = Surface::Nurbs(Arc::new(NurbsSurface::new(ku, kv, net, None).unwrap()));
        // the face's trim spans `u` in [0, 1]: the knot at 1 is no break inside it, but it
        // bounds the cell
        assert!(surface_breaks(&surface, Dir::U, 0.0, 1.0).is_empty());
        let lines = cell_lines(&surface, Dir::U, 0.0, 1.0);
        assert_eq!(lines, vec![0.0, 1.0]);
        let cell = Cell::within(&lines, 0.5, (0.0, 1.0));
        let (u, side) = cell.read(1.0, 1e-15);
        assert_eq!((u, side), (1.0, Approach::Below));
        let su = |side| {
            let jet = surface.jet::<1>(Point2::new(u, 0.5), [side, Approach::Above]);
            jet.get(1, 0).unwrap().z
        };
        // the face's own slope, not the span past the crease
        assert_eq!(su(side), 0.0);
        assert_eq!(su(Approach::Above), 1.0);
    }

    /// PF2692: a face that starts on a crease knot (a thread groove's flank, on the radial
    /// law's knot where the face begins) and whose trim is stored a rounding below it has a
    /// window in that sliver; it lies in the face's first cell and its samples are read on the
    /// knot from above, the face's own slope, not the span below. The same at the face's end
    /// from below. A face that truly runs past a line keeps the cell it is in.
    #[test]
    fn a_trim_a_rounding_past_the_faces_first_line_is_read_from_the_face() {
        // degree 1 in `u`: the knot at 1 is a crease, the net turns there
        let points: Vec<[f64; 3]> = [[0.0, 1.0], [1.0, 0.0], [2.0, 0.0]]
            .iter()
            .flat_map(|[x, z]| (0..2).map(move |j| [*x, f64::from(j), *z]))
            .collect();
        let ku = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(3, 2, points).unwrap();
        let surface = Surface::Nurbs(Arc::new(NurbsSurface::new(ku, kv, net, None).unwrap()));
        // the face spans `u` in [1, 2], its trim's lowest sample one ulp below the knot
        let start = 1.0_f64.next_down();
        let lines = cell_lines(&surface, Dir::U, start, 2.0);
        assert_eq!(lines, vec![1.0, 2.0]);
        let du = point_rounding(Point2::new(start, 0.5), 0.0);
        let cell = Cell::within(&lines, start, (start, 2.0));
        assert_eq!((cell.lo, cell.hi, cell.last), (1.0, 2.0, true));
        let (u, side) = cell.read(start, du);
        assert_eq!((u, side), (1.0, Approach::Above));
        let su = |u, side| {
            let jet = surface.jet::<1>(Point2::new(u, 0.5), [side, Approach::Above]);
            jet.get(1, 0).unwrap().z
        };
        // the face's own slope; the cell below would read the span past the crease
        assert_eq!(su(u, side), 0.0);
        let below = Cell::of(&lines, start).read(start, du);
        assert_eq!(su(below.0, below.1), -1.0);
        // the end, mirrored: a face on [0, 1] whose trim reaches one ulp past the knot
        let end = 1.0_f64.next_up();
        let lines = cell_lines(&surface, Dir::U, 0.0, end);
        assert_eq!(lines, vec![0.0, 1.0]);
        let cell = Cell::within(&lines, end, (0.0, end));
        assert_eq!((cell.lo, cell.hi, cell.last), (0.0, 1.0, true));
        assert_eq!(cell.read(end, du), (1.0, Approach::Below));
        // a face that runs well below its first line keeps the cell it is in
        let cell = Cell::within(&[1.0, 2.0], 0.5, (0.0, 2.0));
        assert_eq!((cell.lo, cell.hi), (f64::NEG_INFINITY, 1.0));
    }

    /// PF1779, SD139: a sample within its rounding of its cell's line is read from the cell's
    /// side, on the line where it lies past it, never across it; elsewhere at itself.
    #[test]
    fn a_sample_by_its_cells_line_is_read_from_inside_the_cell() {
        let lines = [-1.0, 0.0, 1.0];
        let cell = Cell::of(&lines, 0.5);
        assert_eq!((cell.lo, cell.hi), (0.0, 1.0));
        let du = 1e-15;
        // Past a line, or on the lower: on it, from the cell's side.
        assert_eq!(cell.read(1.0_f64.next_up(), du), (1.0, Approach::Below));
        // On an inner upper line itself, as the band cells' ends read it; on the face's last
        // line, from the face's side (PF2015).
        assert_eq!(cell.read(1.0, du), (1.0, Approach::Above));
        assert_eq!(
            Cell::within(&lines, 0.5, (0.0, 1.0)).read(1.0, du),
            (1.0, Approach::Below)
        );
        for u in [-1e-16, 0.0] {
            assert_eq!(cell.read(u, du), (0.0, Approach::Above), "{u:e}");
        }
        // Inside, by a line: its own place, from the cell's side.
        assert_eq!(cell.read(1.0 - 1e-16, du), (1.0 - 1e-16, Approach::Below));
        assert_eq!(cell.read(1e-16, du), (1e-16, Approach::Above));
        assert_eq!(cell.read(0.5, du), (0.5, Approach::Above));
        // A sample farther past the line is left as it is.
        assert_eq!(cell.read(1.0 + 1e-14, du), (1.0 + 1e-14, Approach::Above));
        // Past the outermost lines a cell is unbounded on that side.
        let out = Cell::of(&lines, 2.0);
        assert_eq!((out.lo, out.hi), (1.0, f64::INFINITY));
        assert_eq!(out.read(1e300, du), (1e300, Approach::Above));
        assert_eq!(Cell::of(&lines, -2.0).lo, f64::NEG_INFINITY);
    }

    /// PF1187: a plane face 1e-3 wide and 0.12 long whose frame's origin lies 400 away. Its
    /// pcurves' coordinates round at 400 and an inner integral's ends cancel down to its
    /// width, so the reachable accuracy is read over the 1e-3, not over the 0.12: eight
    /// roundings of 400 over 1e-3, above the 1e-13 a piece is held to, so the integration
    /// takes the rounding's floor rather than failing to meet the 1e-13.
    #[test]
    fn a_thin_plane_face_far_from_its_frames_origin_reads_its_rounding_over_its_width() {
        use scx_num::frame::Frame;
        let frame = Frame::new(
            Point3::new(-264.0, -294.0, 25.5),
            Vec3::new(0.0, 0.0, -1.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap();
        let plane = Surface::Plane(scx_surface::Plane::new(frame));
        let (min, max) = (
            Point3::new(29.5, -0.06, 25.5),
            Point3::new(29.501, 0.06, 25.5),
        );
        // The largest coordinate from the origin: y, from -294 out to 0.06.
        let far = 294.06;
        let got = reachable_on(&plane, 0.0, min, max, 0.12);
        let want = COORD_ROUNDINGS * f64::EPSILON * far / 1e-3;
        assert!(
            (got - want).abs() <= 1e-3 * want,
            "{got:e} against {want:e}"
        );
        assert!(got > 1e-13);
        // Square to the frame's axes the face is as wide as it is long: its extent stands.
        let square = (
            Point3::new(29.5, -0.06, 25.5),
            Point3::new(29.62, 0.06, 25.5),
        );
        let wide = reachable_on(&plane, 0.0, square.0, square.1, 0.12);
        assert!(wide <= 1e-3 / 0.12 * got * (1.0 + 1e-9), "{wide:e}");
    }

    /// A cubic Bezier pcurve `A + D t` far from the origin and short: its derivative is the
    /// difference of points of the polygon's size, and its rounding is that size's, far above
    /// the derivative's own (the squeezed ridge, research 75 §13.77). The polygon bound covers
    /// what the evaluation misses by; the derivative's own size would not.
    #[test]
    fn a_short_pcurve_far_out_has_its_polygons_rounding() {
        let (a, d) = ([5.0, 7.071_067_811_865_476], [1e-4, 0.0]);
        let points: Vec<[f64; 2]> = (0..4)
            .map(|i| {
                let s = f64::from(i) / 3.0;
                [a[0] + d[0] * s, a[1] + d[1] * s]
            })
            .collect();
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let curve = NurbsCurve::new(knots, points, None).unwrap();
        let bound = derivative_rounding(&curve, 0.0, 1.0);
        // The polygon's own rounding moves the exact derivative `3 (P[1] - P[0])` and its
        // kind by at most a few roundings of the points.
        let placed = 6.0 * f64::EPSILON * 8.0;
        let mut worst = 0.0_f64;
        for i in 1..1000 {
            let t = f64::from(i) / 1000.0;
            let (_, [dt]) = curve.jet::<1>(t, Approach::Above).unwrap();
            worst = worst.max((dt[0] - d[0]).abs()).max((dt[1] - d[1]).abs());
        }
        assert!(worst <= bound + placed, "{worst} against {bound}");
        assert!(worst > gamma(PCURVE_ROUNDINGS) * d[0], "{worst}");
        assert!(bound > 1000.0 * gamma(PCURVE_ROUNDINGS) * d[0], "{bound}");
    }

    /// An exact pcurve on a torus over a short cubic edge curve beside the tube (88 `PF1140`):
    /// the 3-D derivative is a difference of polygon points of the tube's size, rounding far
    /// above its own size, and the chart carries that into the pcurve's `u'`. The bound
    /// covers what the evaluation misses by, where the pcurve's own size (all a non-NURBS
    /// pcurve had before) does not.
    #[test]
    fn an_exact_pcurve_carries_its_curves_polygon_rounding() {
        use scx_curve::{Chart, ChartKind};
        use scx_num::extent1d::Extent1d;
        use scx_num::frame::Frame;
        use scx_num::units::Length;
        let frame = Frame::from_axes(
            Point3::new(10.0, -1.0, 7.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap();
        let chart = Chart::new(
            frame,
            Sense::Forward,
            ChartKind::Torus {
                major: Length::from_mm(7.0),
            },
        )
        .unwrap();
        let (a, d) = ([16.3, 2.1, 7.6], [-3e-4, 7e-4, 1e-4]);
        let points: Vec<[f64; 3]> = (0..4)
            .map(|i| {
                let s = f64::from(i) / 3.0;
                [a[0] + d[0] * s, a[1] + d[1] * s, a[2] + d[2] * s]
            })
            .collect();
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let curve = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let q = OnChart::new(curve, chart, over, [Point2::new(0.0, 0.0); 2]).unwrap();
        let reference =
            OnChart::new(q.curve().clone(), chart, over, [q.point(0.0), q.point(1.0)]).unwrap();
        let noise = ChartNoise::of(&reference, 0.0, 1.0).unwrap();
        let exact = Vec3::new(d[0], d[1], d[2]);
        let mut worst = 0.0_f64;
        let mut size = 0.0_f64;
        for i in 1..1000 {
            let t = f64::from(i) / 1000.0;
            let [got] = reference.jet::<1>(t, Approach::Above).d;
            let [want] = reference
                .jet_through::<f64, 1>(t, Approach::Above, |at| CurveJet {
                    point: reference.curve().point(at),
                    d: [exact],
                })
                .d;
            let off = (got.x - want.x).abs();
            let (q, dq, bound) = noise.at(t);
            assert_eq!((q, dq), (reference.point(t), got), "{t}");
            assert!(
                off <= bound + 4.0 * f64::EPSILON * want.x.abs(),
                "{t}: {off}"
            );
            worst = worst.max(off);
            size = size.max(want.x.abs());
        }
        assert!(
            worst > gamma(PCURVE_ROUNDINGS) * size,
            "{worst} against {size}"
        );
    }

    /// A line read at or past either end of a net is evaluated on the end span, and the
    /// polygon bound is read there: over the range just above the upper end it would read no
    /// span and bound nothing, as it did at a blend net's end (a box's rounded corner whose
    /// foot is rounded on, at 1e-12).
    #[test]
    fn a_line_at_a_nets_end_reads_its_end_span() {
        let points: Vec<[f64; 3]> = (0..4)
            .flat_map(|i| (0..2).map(move |j| [5.0 + 1e-4 * f64::from(i), f64::from(j), 3.3]))
            .collect();
        let ku = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(4, 2, points).unwrap();
        let surface = NurbsSurface::new(ku, kv, net, None).unwrap();
        let whole = polygon_rounding(&surface, ParamAxis::U, (0.0, 1.0));
        assert!(whole > 0.0);
        assert_eq!(
            polygon_rounding(&surface, ParamAxis::U, (1.0, 1.0_f64.next_up())),
            0.0
        );
        for u in [
            0.0_f64.next_down(),
            0.0,
            0.5,
            1.0_f64.next_down(),
            1.0,
            1.0_f64.next_up(),
        ] {
            let span = read_span(&surface, u);
            assert_eq!(polygon_rounding(&surface, ParamAxis::U, span), whole, "{u}");
        }
    }

    /// A net of short spans far out (a blend's net traced at the floor): its `u` derivative
    /// is far below its control points over the knot gap, so the evaluation rounds at the
    /// terms' size, many times the plain model's (74 `MR2a` as built). The polygon bound
    /// covers what the evaluation misses by, and is the larger by the terms' ratio.
    #[test]
    fn a_net_of_short_spans_has_its_polygons_rounding() {
        let (a, d) = ([5.0, 7.071_067_811_865_476, 3.3], 1e-4);
        let mut points = Vec::new();
        for i in 0..4 {
            for j in 0..2 {
                let s = f64::from(i) / 3.0;
                points.push([a[0] + d * s, a[1] + f64::from(j), a[2]]);
            }
        }
        let ku = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(4, 2, points).unwrap();
        let surface = NurbsSurface::new(ku, kv, net, None).unwrap();
        let bound = polygon_rounding(&surface, ParamAxis::U, (0.0, 1.0));
        let placed = 6.0 * f64::EPSILON * 8.0;
        let mut worst = 0.0_f64;
        for i in 1..200 {
            for k in 0..5 {
                let uv = [f64::from(i) / 200.0, f64::from(k) / 4.0];
                let jet = surface.jet::<1>(uv, [Approach::Above; 2]).unwrap();
                let su = jet.get(1, 0).unwrap();
                worst = worst
                    .max((su[0] - d).abs())
                    .max(su[1].abs())
                    .max(su[2].abs());
            }
        }
        let rounds = 3 * (3 + 1) + 4;
        assert!(worst <= bound + placed, "{worst} against {bound}");
        assert!(worst > gamma(rounds) * d, "{worst}");
        assert!(bound > 1000.0 * gamma(rounds) * d, "{bound}");
        // The `v` derivative's terms are of its own size: no gap shrinks it.
        let v = polygon_rounding(&surface, ParamAxis::V, (0.0, 1.0));
        assert!(v < 100.0 * gamma(32) * 8.0, "{v}");
    }

    /// A rational curve's bound is at least its polynomial one, and a window past its domain
    /// is held to the end spans.
    #[test]
    fn the_bound_covers_weights_and_ends() {
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]).unwrap();
        let points = vec![[1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [-1.0, 1.0]];
        let plain = NurbsCurve::new(knots.clone(), points.clone(), None).unwrap();
        let rational = NurbsCurve::new(knots, points, Some(vec![1.0, 0.5, 2.0, 1.0])).unwrap();
        let b = derivative_rounding(&plain, 0.0, 1.0);
        assert!(b > 0.0 && b.is_finite());
        assert!(derivative_rounding(&rational, 0.0, 1.0) >= b);
        assert_eq!(derivative_rounding(&plain, -1.0, 2.0), b);
        assert!(derivative_rounding(&plain, 0.0, 0.25) <= b);
    }
}
