// Written for solidcorex. Apache-2.0.
//! Guide rails (research 75 MK7b): where a rail crosses a station's plane.
//!
//! A rail is a line, a circular arc or a clamped NURBS curve (a polyline is a degree-1
//! one). Each is taken as rational Bezier spans in homogeneous form: a line is one span of
//! degree 1, an arc one quadratic span per quarter turn or less (the middle weight
//! `cos(half the span's angle)`), a NURBS curve its spans, each interior
//! knot raised to the degree. The plane through `p` square to the unit `t` meets a span at the
//! roots of its signed distance `(X(s) - p W(s)) . t`, whose Bernstein coefficients are the
//! control points' own, isolated by [`bernstein_roots`] (the pin's `rail_crossing`).
//!
//! - A span whose every coefficient is within its rounding (`gamma_5` of the sum of its terms' sizes,
//!   from the five roundings of `sum_j (x_ij - p_j w_i) t_j`, inflated by `1 + gamma_6` for the
//!   bound's own, and what the span was made with) lies in the plane. One within it at a knot puts a
//!   crossing there only where what crossing there is lies within [`KNOT_SHARE`] of the
//!   resolution; else, and where a root's place is not told that well, the distance is read again
//!   from the rail's own numbers with no rounding ([`crossings`]).
//! - The rail's own ends lie in the plane when within the document's resolution of it (the
//!   rule by which a path's pieces meet in research 75's `MK7a`, in place of the pin's
//!   relative `1e-9`): a rail drawn to start on the path's first station reaches it however
//!   its end rounded.
//! - A root at a knot is one value for both spans that share it (exact duplicates only).
//! - A loft's rail ([`crossing_in`]): a plane met other than exactly once, with the distance
//!   changing sign over the rail, is refused by name ([`RailFault`]).
//! - A sweep's rail ([`crossing_start`], [`crossing_on`]): the stations walk along the path, each taking the
//!   first crossing on from the station before's (the pin's walk), so a plane that meets
//!   the rail again elsewhere (a closed rail's two ends, a concentric rail across an arc's
//!   axis) is no refusal.

use core::f64::consts::FRAC_PI_2;
use std::sync::Arc;

use scx_algo::bernstein::{RootLimits, bernstein_roots};
use scx_num::certified::gamma;
use scx_num::eft::two_prod;
use scx_num::expansion::Expansion;
use scx_num::fmath;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{NurbsCurve, homogeneous_near_one};

use crate::frames::{Corner, Rotation};

/// A guide rail.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum Rail {
    /// From `from` to `to`.
    Line {
        /// Its start.
        from: Point3,
        /// Its end.
        to: Point3,
    },
    /// From `start`, `angle` radians (in `(0, 2 pi]`) right-handed about `axis` through
    /// `centre`.
    Arc {
        /// A point of the axis.
        centre: Point3,
        /// The axis.
        axis: UnitVec3,
        /// Its start, off the axis.
        start: Point3,
        /// The angle run (radians).
        angle: f64,
    },
    /// A clamped NURBS curve over its domain.
    Nurbs(Arc<NurbsCurve<3>>),
}

/// Why a rail does not guide a station.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum RailFault {
    /// A line not finite or not longer than the resolution, an arc not finite, of no radius
    /// or of an angle outside `(0, 2 pi]`, or a NURBS curve not clamped.
    Shape,
    /// It does not reach the station's plane: a rail must run the path's length.
    Short,
    /// It touches the station's plane without crossing it.
    Touches,
    /// It crosses the station's plane more than once.
    Twice,
    /// It lies in the station's plane.
    InPlane,
    /// It runs too near the station's plane to tell where it crosses.
    TooNear,
    /// It does not turn with the path at a corner: it needs a corner of its own there, in the
    /// plane halving the path's corner, by the same turn about the same axis (the pin's
    /// `run_rails`).
    NoCorner,
    /// The path is closed and turns at its closing corner: a rail runs from the path's start to
    /// its end, so it cannot be cut there (the pin's `run_rails`).
    ClosingCorner,
    /// It turns within the resolution of the station, more than once or beside it, and what it
    /// does between carries the profile further than a section there can stand for, or is not told
    /// from that (PF6801).
    Crowded,
}

impl RailFault {
    /// The stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Shape => "shape",
            Self::Short => "short",
            Self::Touches => "touches",
            Self::Twice => "twice",
            Self::InPlane => "in_plane",
            Self::TooNear => "too_near",
            Self::NoCorner => "no_corner",
            Self::ClosingCorner => "closing_corner",
            Self::Crowded => "crowded",
        }
    }

    pub(crate) const fn says(self) -> &'static str {
        match self {
            Self::Shape => "is not a finite line, arc or clamped NURBS curve of some size",
            Self::Short => "does not reach the station's plane: it must run the path's length",
            Self::Touches => "touches the station's plane without crossing it",
            Self::Twice => "crosses the station's plane more than once",
            Self::InPlane => "lies in the station's plane",
            Self::TooNear => "runs too near the station's plane to tell where it crosses",
            Self::NoCorner => {
                "has no corner of its own in the plane halving the path's corner, by its turn"
            }
            Self::ClosingCorner => {
                "runs from start to end, so it cannot turn at the closing corner"
            }
            Self::Crowded => {
                "turns within the resolution of the station, which may move the profile by more"
            }
        }
    }
}

/// A rational Bezier span in homogeneous form `(w x, w y, w z, w)` over `[lo, hi]` of the
/// rail's parameter.
pub(crate) struct Span {
    /// The rail is one curve across its start: once differentiable there by its knots, or one arc.
    runs_on: bool,
    lo: f64,
    hi: f64,
    hom: Vec<[f64; 4]>,
    /// How far each control point's coordinates may be off by how the span was made, each by its
    /// own ([`nurbs_spans`]).
    offs: Vec<[f64; 3]>,
    /// What they were made of; `None` where they are the rail's own numbers.
    made: Option<Making>,
}

/// The control points a span of degree `p` was made of, as [`rows`] holds them, and the `2 p` knots
/// about it ([`nurbs_spans`]).
struct Making {
    rows: Vec<[f64; 4]>,
    knots: Vec<f64>,
}

impl Span {
    /// The most its control points' coordinates may be off by how it was made.
    fn made_off(&self) -> f64 {
        self.offs.iter().flatten().copied().fold(0.0, f64::max)
    }
}

fn hom(p: Point3, w: f64) -> [f64; 4] {
    [p.x * w, p.y * w, p.z * w, w]
}

impl Rail {
    /// The rail's control points' count in its NURBS form: the skin's least station count
    /// follows it (the pin's `fractions`).
    pub fn control_points(&self) -> usize {
        match self {
            Self::Line { .. } => 2,
            Self::Arc { angle, .. } => 2 * quarters(*angle) + 1,
            Self::Nurbs(c) => c.points().len(),
        }
    }

    /// Checks the rail's shape at the resolution `tiny`.
    pub(crate) fn check(&self, tiny: f64) -> Result<(), RailFault> {
        let fine = match self {
            Self::Line { from, to } => {
                from.is_finite() && to.is_finite() && from.distance(*to) > tiny
            }
            Self::Arc {
                centre,
                start,
                angle,
                ..
            } => {
                let r = self.radial().map_or(0.0, |(_, r)| r.length());
                centre.is_finite()
                    && start.is_finite()
                    && *angle > 0.0
                    && *angle <= core::f64::consts::TAU
                    && r > tiny
                    && r.is_finite()
            }
            Self::Nurbs(c) => c.knot_vector().is_clamped(),
        };
        if fine { Ok(()) } else { Err(RailFault::Shape) }
    }

    /// The rail's start and end: a NURBS rail's first and last control points (it is
    /// clamped), an arc's start turned by its angle. `None` for a NURBS rail with no points.
    pub(crate) fn ends(&self) -> Option<[Point3; 2]> {
        match self {
            Self::Line { from, to } => Some([*from, *to]),
            Self::Arc { axis, angle, .. } => {
                let (foot, radial) = self.radial()?;
                Some([
                    foot + radial,
                    foot + Rotation::about(*axis, *angle).apply(radial),
                ])
            }
            Self::Nurbs(c) => {
                let point = |p: &[f64; 3]| Point3::new(p[0], p[1], p[2]);
                Some([point(c.points().first()?), point(c.points().last()?)])
            }
        }
    }

    /// Balls (centre and radius) whose convex hull holds the rail: a line's ends, an arc's whole
    /// circle, a NURBS rail's control points (its weights are positive).
    pub(crate) fn within(&self) -> Vec<(Point3, f64)> {
        match self {
            Self::Line { from, to } => vec![(*from, 0.0), (*to, 0.0)],
            Self::Arc { .. } => self
                .radial()
                .map(|(foot, r)| (foot, r.length()))
                .into_iter()
                .collect(),
            Self::Nurbs(c) => c
                .points()
                .iter()
                .map(|p| (Point3::from_array(*p), 0.0))
                .collect(),
        }
    }

    /// An arc's foot of the start on the axis and its radius vector there.
    fn radial(&self) -> Option<(Point3, Vec3)> {
        let Self::Arc {
            centre,
            axis,
            start,
            ..
        } = *self
        else {
            return None;
        };
        let d = start - centre;
        let n = axis.as_vec();
        let radial = d - n * n.dot(d);
        Some((start - radial, radial))
    }

    pub(crate) fn spans(&self) -> Result<Vec<Span>, RailFault> {
        unhalted(|each| self.spans_by(each))
    }

    /// [`Rail::spans`], with `each` before every span is made.
    pub(crate) fn spans_by<E>(&self, each: &mut Each<'_, E>) -> Result<Vec<Span>, Unread<E>> {
        match self {
            Self::Line { from, to } => Ok(vec![Span {
                runs_on: false,
                lo: 0.0,
                hi: 1.0,
                hom: vec![hom(*from, 1.0), hom(*to, 1.0)],
                offs: vec![[0.0; 3]; 2],
                made: None,
            }]),
            Self::Arc { axis, angle, .. } => {
                let (foot, radial) = self.radial().ok_or(RailFault::Shape)?;
                let k = quarters(*angle);
                let step = angle / k as f64;
                let w = fmath::cos(0.5 * step);
                let on = |phi: f64| foot + Rotation::about(*axis, phi).apply(radial);
                Ok((0..k)
                    .map(|i| {
                        let a = step * i as f64;
                        let mid =
                            foot + Rotation::about(*axis, a + 0.5 * step).apply(radial) * (1.0 / w);
                        Span {
                            runs_on: i > 0,
                            lo: a,
                            hi: a + step,
                            hom: vec![hom(on(a), 1.0), hom(mid, w), hom(on(a + step), 1.0)],
                            offs: vec![[0.0; 3]; 3],
                            made: None,
                        }
                    })
                    .collect())
            }
            Self::Nurbs(c) => nurbs_spans(c, None, each),
        }
    }
}

/// Why a rail was not read: the rail's own fault, or the caller's halt.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum Unread<E> {
    Fault(RailFault),
    Halted(E),
}

impl<E> From<RailFault> for Unread<E> {
    fn from(fault: RailFault) -> Self {
        Self::Fault(fault)
    }
}

/// What a walk over a rail calls before each piece of its work, with the control points or places that
/// piece goes over: the caller's price and stop.
pub(crate) type Each<'a, E> = dyn FnMut(usize) -> Result<(), E> + 'a;

/// A walk nobody halts.
fn unhalted<T>(
    walk: impl FnOnce(
        &mut Each<'_, core::convert::Infallible>,
    ) -> Result<T, Unread<core::convert::Infallible>>,
) -> Result<T, RailFault> {
    walk(&mut |_| Ok(())).map_err(|e| match e {
        Unread::Fault(fault) => fault,
        Unread::Halted(never) => match never {},
    })
}

/// The quarter turns (at least 1) an arc of `angle` is split into.
fn quarters(angle: f64) -> usize {
    let q = (angle / FRAC_PI_2).ceil();
    if q.is_finite() && q >= 1.0 {
        q as usize
    } else {
        1
    }
}

/// A clamped NURBS curve's Bezier spans, seen from `from` where it is given, each from the control
/// points it hangs on ([`rows`]): the control point `i` of the span `[a, b]` is
/// the curve's blossom at `p - i` times `a` and `i` times `b`, by de Boor's triangle.
///
/// Each step mixes two points by the shares `(hi - t) / (hi - lo)` and `(t - lo) / (hi - lo)`, each
/// from its own difference and neither negative: so a weight, a sum of positive terms, is off by
/// eight roundings a step of itself, and a coordinate by those of the terms it is the sum of,
/// carried through the steps. The size of what comes out does not say it: a far control
/// point's term may have cancelled or be out of sight (t2 1246A). A share of nothing leaves the
/// other point as it is, so a span between knots of full multiplicity is the control points' own.
///
/// Each span's rows are first brought near one, all by one power of two, so no product here falls
/// out of range but by what [`mixed`] charges; where the weights come out too small for that, or
/// the rows do not scale exactly, how far the span is off is infinite, and no bound is made of it
/// (t2 1248W).
///
/// `each` comes before every span.
fn nurbs_spans<E>(
    c: &NurbsCurve<3>,
    from: Option<Point3>,
    each: &mut Each<'_, E>,
) -> Result<Vec<Span>, Unread<E>> {
    let p = c.degree();
    let knots = c.knots();
    let at = |i: usize| knots.get(i).copied().ok_or(RailFault::Shape);
    let mut out = Vec::new();
    for j in p..c.points().len() {
        let (a, b) = (at(j)?, at(j + 1)?);
        if a >= b {
            continue;
        }
        each((p + 1).saturating_mul(p + 1)).map_err(Unread::Halted)?;
        let near = rows(c, j - p..=j, from).ok_or(RailFault::Shape)?;
        let mut hom = Vec::with_capacity(p + 1);
        let mut offs = Vec::with_capacity(p + 1);
        for i in 0..=p {
            let mut work = near.clone();
            for step in 1..=p {
                let t = if step <= p - i { a } else { b };
                let mut next = Vec::with_capacity(work.len());
                for (k, pair) in work.windows(2).enumerate() {
                    let &[x, y] = pair else {
                        return Err(RailFault::Shape.into());
                    };
                    let first = j + step + k - p;
                    next.push(mixed(x, y, [at(first)?, at(first + p + 1 - step)?], t));
                }
                work = next;
            }
            let &[(h, off)] = work.as_slice() else {
                return Err(RailFault::Shape.into());
            };
            if off.iter().any(|x| x.is_nan()) || !h.iter().all(|x| x.is_finite()) {
                return Err(RailFault::Shape.into());
            }
            hom.push(h);
            offs.push(off);
        }
        out.push(Span {
            // once differentiable there in homogeneous form: one tangent, where it has any
            runs_on: !out.is_empty() && at(j + 1 - p)? < a,
            lo: a,
            hi: b,
            hom,
            offs,
            made: Some(Making {
                rows: near.iter().map(|x| x.0).collect(),
                knots: knots
                    .get(j + 1 - p..=j + p)
                    .ok_or(RailFault::Shape)?
                    .to_vec(),
            }),
        });
    }
    if out.is_empty() {
        return Err(RailFault::Shape.into());
    }
    Ok(out)
}

/// The control points `which` of a curve in homogeneous form, near one and seen from `from`, each
/// with how far its coordinates may be off.
///
/// They are scaled together before anything is made of them. A curve holds its points both ways,
/// the weight in them and not: where the two differ by more than a rounding (a product lost under
/// the least double) that is charged. Seen from `from` each is off by two roundings of itself, none
/// of the world's.
fn rows(
    c: &NurbsCurve<3>,
    which: core::ops::RangeInclusive<usize>,
    from: Option<Point3>,
) -> Option<Vec<Made>> {
    let points = c.points().get(which.clone())?;
    let (drawn, weights, told) = match (c.weighted_points(), c.weights()) {
        (Some(drawn), Some(weights)) => {
            let (drawn, weights) = (drawn.get(which.clone())?, weights.get(which)?);
            homogeneous_near_one(drawn, weights).map_or_else(
                || (drawn.to_vec(), weights.to_vec(), false),
                |(drawn, weights)| (drawn, weights, true),
            )
        }
        _ => (points.to_vec(), vec![1.0; points.len()], true),
    };
    let heavy = weights.iter().copied().fold(0.0, f64::max);
    let told = told && heavy >= LEAST_WEIGHT;
    let row = |((&[x, y, z], &w), q): ((&[f64; 3], &f64), &[f64; 3])| {
        let h = [x, y, z, w];
        let own = [(x, q[0]), (y, q[1]), (z, q[2])].map(|(x, q)| {
            let split = (x - q * w).abs();
            if !told {
                f64::INFINITY
            } else if split <= gamma(4) * x.abs() {
                0.0
            } else {
                split
            }
        });
        let Some(from) = from else {
            return (h, own);
        };
        let less = |x: f64, c: f64| {
            let (whole, rest) = two_prod(c, w);
            (x - whole) - rest
        };
        let [x, y, z] = [less(x, from.x), less(y, from.y), less(z, from.z)];
        let lost = if w == 1.0 { 0.0 } else { f64::MIN_POSITIVE };
        let [a, b, c] = own;
        let off = [(a, x), (b, y), (c, z)].map(|(own, x)| own + gamma(4) * x.abs() + lost);
        ([x, y, z, w], off)
    };
    Some(drawn.iter().zip(&weights).zip(points).map(row).collect())
}

/// The least weight a span near one may have, or a point mixed in it: what a sum of products of four
/// such loses under the least double is then nothing beside it.
const LEAST_WEIGHT: f64 = 1e-60;

/// A homogeneous control point as a span is made of it, and how far each coordinate may be off, by
/// its own terms: the largest one's rounding is not another's (t2 1251P).
type Made = ([f64; 4], [f64; 3]);

/// The point at `t` between `x` at `lo` and `y` at `hi`, with its rounding ([`nurbs_spans`]).
fn mixed(x: Made, y: Made, [lo, hi]: [f64; 2], t: f64) -> Made {
    if t <= lo {
        return x;
    }
    if t >= hi {
        return y;
    }
    let (u, v) = ((hi - t) / (hi - lo), (t - lo) / (hi - lo));
    let ([ax, ay, az, aw], [bx, by, bz, bw]) = (x.0, y.0);
    let h = [
        ax * u + bx * v,
        ay * u + by * v,
        az * u + bz * v,
        aw * u + bw * v,
    ];
    if aw * u + bw * v < LEAST_WEIGHT {
        return (h, [f64::INFINITY; 3]);
    }
    // a share under the least normal double is off by less than that one, and so is each product
    let lost = f64::MIN_POSITIVE * (1.0 + widest(&x.0) + widest(&y.0));
    let ([ox, oy, oz], [qx, qy, qz]) = (x.1, y.1);
    let off = [(ax, bx, ox, qx), (ay, by, oy, qy), (az, bz, oz, qz)].map(|(a, b, o, q)| {
        (o * u + q * v) * (1.0 + gamma(8)) + gamma(8) * (a.abs() * u + b.abs() * v) + lost
    });
    (h, off)
}

/// The point of a rational Bezier span at `s` in `[0, 1]` (de Casteljau, homogeneous).
fn point_at(hom: &[[f64; 4]], s: f64) -> Option<Point3> {
    let mut work = hom.to_vec();
    let n = work.len();
    for level in 1..n {
        for i in 0..n - level {
            let (Some(&a), Some(&b)) = (work.get(i), work.get(i + 1)) else {
                return None;
            };
            let [ax, ay, az, aw] = a;
            let [bx, by, bz, bw] = b;
            let mixed = [
                ax + (bx - ax) * s,
                ay + (by - ay) * s,
                az + (bz - az) * s,
                aw + (bw - aw) * s,
            ];
            *work.get_mut(i)? = mixed;
        }
    }
    let [x, y, z, w] = *work.first()?;
    Some(Point3::new(x / w, y / w, z / w))
}

/// Where the rail of `spans` crosses the plane through `p` square to the unit `t` exactly once, `tiny` the
/// document's resolution (module docs), and the crossing's parameter on the rail's spans (a
/// NURBS rail's own parameter).
///
/// `each` comes before every span and root is gone over.
fn crossing_in<E>(
    spans: &[Span],
    p: Point3,
    t: UnitVec3,
    tiny: f64,
    each: &mut Each<'_, E>,
) -> Result<(f64, Point3), Unread<E>> {
    let all = Walked {
        at: f64::NEG_INFINITY,
        back: false,
    };
    let met = met(spans, p, t, tiny, all, each)?;
    if let Some((_, fault)) = met.blocked {
        return Err(fault.into());
    }
    match met.roots.as_slice() {
        &[(x, k, s, kind)] => {
            let same_side = met
                .ends
                .is_some_and(|(a, b)| (a > 0.0 && b > 0.0) || (a < 0.0 && b < 0.0));
            if same_side {
                return Err(RailFault::Touches.into());
            }
            if matches!(kind, Kind::Untold | Kind::Unbounded) {
                return Err(RailFault::TooNear.into());
            }
            let span = spans.get(k).ok_or(RailFault::Shape)?;
            let at = point_at(&span.hom, s).ok_or(RailFault::Shape)?;
            Ok((x, at))
        }
        [] => Err(RailFault::Short.into()),
        _ => Err(RailFault::Twice.into()),
    }
}

/// A place a rail meets a plane in [`meeting_at`], in the rail's order: a root (parameter,
/// span, place in it, what it is), or a run of spans `a..=b` lying in the plane.
enum Place {
    Root(f64, usize, f64, Kind),
    Run(usize, usize),
}

/// How a loft's rail meets a section's plane ([`meeting_at`]).
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum Meeting {
    /// It crosses the plane exactly once ([`crossing_in`]): the parameter and the point.
    Crosses(f64, Point3),
    /// It meets the plane more than once, or lies in it along runs of its spans: each place it
    /// meets it, in the rail's order (a crossing, or an end of a run), for the section to pick
    /// the one on it, and whether a run of its spans lies in the plane (`lies`, where
    /// [`crossing_in`] refuses [`RailFault::InPlane`]).
    Several {
        /// The places, in the rail's order.
        meets: Vec<Meet>,
        /// A run of the rail's spans lies in the plane.
        lies: bool,
    },
}

/// A place a rail meets a section's plane, one of [`Meeting::Several`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Meet {
    /// The rail's parameter.
    pub(crate) t: f64,
    /// The point.
    pub(crate) at: Point3,
    /// For a departure (an end of a run in the plane where the rail leaves it, the pin's
    /// `plane_departures`), the side it leaves to: `true` along the plane's normal. `None` for
    /// a crossing, or a run's end that is the rail's own.
    pub(crate) leaves: Option<bool>,
}

/// Where `rail` meets the plane through `p` square to the unit `t`, `tiny` the document's
/// resolution: [`crossing_in`]'s one crossing, or else every place it meets it, crossings and
/// the ends of each run of its spans that lies in the plane (each of the span's control points
/// within its rounding, as [`crossing_in`] reads a zero). A root where the distance keeps its
/// sign is a touch, not a meeting, and so is a run inside the rail that arrives and leaves on
/// one side; a run's end is the rail's own end or a departure. The section then picks the
/// place on it (`loft::rails::met_on`): the pin's `rail_crossing` takes a rail's first point on
/// the plane from its cursor, and `opened` a departure on the section (SolidCraft's
/// `loft_rails.rs`, PF3556). Which spans lie in the plane is read once, before either.
///
/// # Errors
///
/// [`crossing_in`]'s where no span lies in the plane and it is not [`RailFault::Twice`];
/// otherwise [`RailFault::TooNear`] where a span off the runs cannot be read or beside a run
/// lies too near the plane to tell its side, and [`RailFault::Touches`] (or
/// [`RailFault::Short`]) where it only touches the plane (or never meets it).
pub(crate) fn meeting_at(
    rail: &Rail,
    p: Point3,
    t: UnitVec3,
    tiny: f64,
) -> Result<Meeting, RailFault> {
    let spans = rail.spans()?;
    unhalted(|each| meeting_in(&spans, p, t, tiny, each))
}

/// [`meeting_at`] of the rail of `spans`, with `each` before every span and place is gone over.
fn meeting_in<E>(
    spans: &[Span],
    p: Point3,
    t: UnitVec3,
    tiny: f64,
    each: &mut Each<'_, E>,
) -> Result<Meeting, Unread<E>> {
    let tv = t.as_vec();
    // perf: one pass of the spans' coefficients more than `crossing_in`'s, per rail and
    // planar section (PF3556); a plane met more than once reads the rail a third time.
    let mut read: Vec<Result<Reading, RailFault>> = Vec::new();
    let mut lies = false;
    for (k, span) in spans.iter().enumerate() {
        each(span.hom.len()).map_err(Unread::Halted)?;
        let found = crossings(spans, k, (p, tv), tiny);
        lies |= matches!(found, Ok(Reading::Lies));
        read.push(found);
    }
    let lying = |k: usize| matches!(read.get(k), Some(Ok(Reading::Lies)));
    if !lies {
        match crossing_in(spans, p, t, tiny, each) {
            Ok((x, at)) => return Ok(Meeting::Crosses(x, at)),
            Err(Unread::Fault(RailFault::Twice)) => {}
            Err(other) => return Err(other),
        }
    }
    let (Some(first), Some(last)) = (spans.first(), spans.last()) else {
        return Err(RailFault::Shape.into());
    };
    let (rail_lo, rail_hi) = (first.lo, last.hi);
    let mut places: Vec<Place> = Vec::new();
    for (k, (span, found)) in spans.iter().zip(&read).enumerate() {
        each(1).map_err(Unread::Halted)?;
        let Reading::Meets { places: found, .. } = found.as_ref().map_err(|e| *e)? else {
            if let Some(Place::Run(_, b)) = places.last_mut()
                && *b + 1 == k
            {
                *b = k;
            } else {
                places.push(Place::Run(k, k));
            }
            continue;
        };
        for &Spot { s, kind, past } in found {
            // the rail's own end stands for it
            if past.is_some() {
                continue;
            }
            // a run's ends are its own; a root at a knot is one value for both spans
            let after_run = s == 0.0 && k > 0 && lying(k - 1);
            let before_run = s == 1.0 && lying(k + 1);
            if after_run || before_run {
                continue;
            }
            let x = if s == 0.0 {
                span.lo
            } else if s == 1.0 {
                span.hi
            } else {
                span.lo + (span.hi - span.lo) * s
            };
            if !matches!(places.last(), Some(Place::Root(y, ..)) if *y == x) {
                places.push(Place::Root(x, k, s, kind));
            }
        }
    }
    // Where each place starts and ends on the rail, and the signed distance between places.
    let bounds = |place: &Place| match *place {
        Place::Root(x, ..) => Some((x, x)),
        Place::Run(a, b) => Some((spans.get(a)?.lo, spans.get(b)?.hi)),
    };
    let side = |u: f64| -> Option<f64> {
        // (the first that reaches `u`: they follow one another)
        let span = spans.get(spans.partition_point(|s| s.hi < u))?;
        if span.lo > u {
            return None;
        }
        let width = span.hi - span.lo;
        let s = if width > 0.0 {
            (u - span.lo) / width
        } else {
            0.0
        };
        point_at(&span.hom, s).map(|q| (q - p).dot(tv))
    };
    let between = |a: f64, b: f64| if a < b { side(0.5 * (a + b)) } else { None };
    let mut meets = Vec::new();
    let mut touched = false;
    for (i, place) in places.iter().enumerate() {
        each(1).map_err(Unread::Halted)?;
        let (lo, hi) = bounds(place).ok_or(RailFault::Shape)?;
        let before = i
            .checked_sub(1)
            .and_then(|j| places.get(j))
            .and_then(bounds)
            .map_or(rail_lo, |b| b.1);
        let after = places.get(i + 1).and_then(bounds).map_or(rail_hi, |b| b.0);
        let (b, a) = (between(before, lo), between(hi, after));
        match *place {
            Place::Root(x, k, s, kind) => {
                let rail_end = x == rail_lo || x == rail_hi;
                if rail_end || !matches!((b, a), (Some(b), Some(a)) if b * a > 0.0) {
                    if matches!(kind, Kind::Untold | Kind::Unbounded) {
                        return Err(RailFault::TooNear.into());
                    }
                    let span = spans.get(k).ok_or(RailFault::Shape)?;
                    let at = point_at(&span.hom, s).ok_or(RailFault::Shape)?;
                    meets.push(Meet {
                        t: x,
                        at,
                        leaves: None,
                    });
                } else {
                    touched = true;
                }
            }
            Place::Run(ka, kb) => {
                let (Some(sa), Some(sb)) = (spans.get(ka), spans.get(kb)) else {
                    return Err(RailFault::Shape.into());
                };
                // the side the rail leaves to at a departure: off the run, read halfway to the
                // next place, where the distance has no root
                let leaves = |d: Option<f64>, departs: bool| match (departs, d) {
                    (false, _) => Ok(None),
                    (true, Some(d)) if d != 0.0 => Ok(Some(d > 0.0)),
                    (true, _) => Err(RailFault::TooNear),
                };
                let (la, lb) = (leaves(b, lo > rail_lo)?, leaves(a, hi < rail_hi)?);
                if let (Some(x), Some(y)) = (la, lb)
                    && x == y
                {
                    touched = true;
                    continue;
                }
                let start = point_at(&sa.hom, 0.0).ok_or(RailFault::Shape)?;
                let end = point_at(&sb.hom, 1.0).ok_or(RailFault::Shape)?;
                meets.push(Meet {
                    t: lo,
                    at: start,
                    leaves: la,
                });
                meets.push(Meet {
                    t: hi,
                    at: end,
                    leaves: lb,
                });
            }
        }
    }
    match meets.as_slice() {
        [] if touched => Err(RailFault::Touches.into()),
        [] => Err(RailFault::Short.into()),
        _ => Ok(Meeting::Several { meets, lies }),
    }
}

/// Where a loft's rail meets the plane of a station between two sections, the rail met at the
/// parameters `between` on them (either order): [`crossing_in`]'s one crossing; where the plane
/// meets the rail more than once ([`RailFault::Twice`], the places then read by
/// [`meeting_at`]), the one crossing strictly between. The pin walks each rail on from the
/// station before's crossing (`rail_crossing`'s cursor), so a rail that meets a station's plane
/// again outside the stretch between the sections (one running on past the last section and
/// back across the stations' planes, or whose own end on a section lies within the resolution
/// of the plane of a station beside it) is met within it, as the pin's. The second read is the one route for a plane met more than once, not a
/// retry: [`crossing_in`]'s `Twice` says only that it met more than one root.
///
/// # Errors
///
/// [`crossing_in`]'s but `Twice`; [`meeting_at`]'s; [`RailFault::Twice`] where not exactly one
/// crossing lies strictly between.
pub(crate) fn crossing_between<E>(
    spans: &[Span],
    p: Point3,
    t: UnitVec3,
    tiny: f64,
    between: (f64, f64),
    each: &mut Each<'_, E>,
) -> Result<(f64, Point3), Unread<E>> {
    match crossing_in(spans, p, t, tiny, each) {
        Err(Unread::Fault(RailFault::Twice)) => {}
        read => return read,
    }
    let (lo, hi) = if between.0 <= between.1 {
        between
    } else {
        (between.1, between.0)
    };
    let meets = match meeting_in(spans, p, t, tiny, each)? {
        Meeting::Crosses(x, at) => return Ok((x, at)),
        Meeting::Several { meets, .. } => meets,
    };
    each(meets.len()).map_err(Unread::Halted)?;
    let mut inside = meets
        .iter()
        .filter(|m| m.leaves.is_none() && lo < m.t && m.t < hi);
    match (inside.next(), inside.next()) {
        (Some(m), None) => Ok((m.t, m.at)),
        _ => Err(RailFault::Twice.into()),
    }
}

/// Where a walk along the path stands on a rail: the rail's parameter at the station before's
/// crossing, and which way along the rail the walk goes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Walked {
    /// The parameter at the last crossing.
    pub(crate) at: f64,
    /// The walk goes towards the rail's start (a rail drawn against the path).
    pub(crate) back: bool,
}

/// The direction a rail runs in at a place of one of its spans.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Heading {
    /// The unit tangent.
    pub(crate) along: Vec3,
    /// How far it may be off: its rounding, and its turn up to where the rail crosses the
    /// plane exactly ([`headings`]).
    pub(crate) off: f64,
    /// How far the place read lies off the plane, along its normal.
    pub(crate) beside: f64,
}

/// A span's direction at one place, and how fast it may turn.
struct Runs {
    along: Vec3,
    off: f64,
    /// `|D|` there and the most `|D'|` is over the span, `D = A' W - A W'` the tangent's own
    /// direction, `A = W (P - c)` about a point `c` by the place read; and the most `W` is.
    speed: f64,
    turning: f64,
    heavy: f64,
    /// How far rounding may put a point of the span off its place.
    place_off: f64,
}

impl Runs {
    /// How far the direction may turn between the place read, `residual` off a plane of unit
    /// normal `t`, and where the span crosses that plane; `None` where it is not told.
    ///
    /// The distance from the plane changes at `D . t / W^2`. While `|D'| ds` is at most half
    /// `|D . t|` that is at least `|D . t| / (2 heavy^2)`, so the plane is met within `ds = 2
    /// residual heavy^2 / |D . t|`, on the side the rail has (past its own end it has no other
    /// tangent), and `D` turned by at most twice `|D'| ds / |D|`.
    fn turned(&self, t: Vec3, residual: f64) -> Option<f64> {
        if self.turning == 0.0 || residual == 0.0 {
            return Some(0.0);
        }
        let on = self.speed * (self.along.dot(t).abs() - self.off);
        let by = self.turning * 2.0 * residual * self.heavy * self.heavy / on;
        // the weights are at most 2 ([`heading_at`]); a product lost under the least double says
        // nothing
        (on > 0.0 && by > 0.0 && by <= 0.5 * on).then(|| 2.0 * by / self.speed)
    }
}

/// The direction the span runs in at `s` in `[0, 1]` (the last two points of de Casteljau's
/// triangle: along the tangent, of no length in particular), and how far its rounding may put
/// it off; `None` where it has none, or a weight is not positive.
///
/// The span's own points come by at most `n` knot insertions a knot, `n` the degree, and de
/// Casteljau's by `n - 1` steps more, three operations each and each an average: a homogeneous
/// coordinate is off by `gamma(3 n (n + 1))` of the largest (for one of a span's points, its
/// weight times its place). Each of the difference's two points is a quotient, off by twice that
/// over its weight, in three coordinates (under `2` in length); and the unit vector by twice the
/// difference's share.
///
/// What the span's making put its coordinates off by comes on top, from the numbers it was made of
/// ([`nurbs_spans`]): those above are of what came out.
///
/// A span's homogeneous points are near one ([`rows`]), its weights no more than 2: what is told of
/// the rail does not hang on the size its weights have.
fn heading_at(span: &Span, s: f64) -> Option<Runs> {
    let hom = &span.hom;
    if hom.iter().any(|&[_, _, _, w]| w.is_nan() || w <= 0.0) {
        return None;
    }
    let most = hom
        .iter()
        .map(|&[x, y, z, w]| Vec3::new(x / w, y / w, z / w).length())
        .fold(0.0, f64::max);
    let mut work = hom.clone();
    while work.len() > 2 {
        work = work
            .windows(2)
            .filter_map(|w| match *w {
                [[ax, ay, az, aw], [bx, by, bz, bw]] => Some([
                    ax + (bx - ax) * s,
                    ay + (by - ay) * s,
                    az + (bz - az) * s,
                    aw + (bw - aw) * s,
                ]),
                _ => None,
            })
            .collect();
    }
    let [[ax, ay, az, aw], [bx, by, bz, bw]] = *work.as_slice() else {
        return None;
    };
    let d = Vec3::new(bx / bw - ax / aw, by / bw - ay / aw, bz / bw - az / aw);
    let n = hom.len();
    let heavy = hom.iter().map(|&[_, _, _, w]| w).fold(0.0, f64::max);
    let least = hom
        .iter()
        .map(|&[_, _, _, w]| w)
        .fold(f64::INFINITY, f64::min);
    let rounding = gamma(3 * n * n + 8);
    let made = span.made_off();
    let off = 16.0 * (rounding * heavy * most + made) / aw.min(bw) / d.length();
    let along = d.normalized()?.as_vec();
    // `D = m aw bw d` at the place, `m` the degree; `D' = A'' W - A W''` by the control points'
    // second differences, none on a line of even weights
    let m = (n - 1) as f64;
    let c = Vec3::new(ax / aw, ay / aw, az / aw);
    let about: Vec<(Vec3, f64)> = hom
        .iter()
        .map(|&[x, y, z, w]| (Vec3::new(x - c.x * w, y - c.y * w, z - c.z * w), w))
        .collect();
    let bent = about
        .windows(3)
        .map(|w| match *w {
            [(a, u), (b, v), (e, w)] => (
                (a - b * 2.0 + e).length() + 8.0 * (rounding * heavy * most + made),
                (u - v * 2.0 + w).abs() + 8.0 * rounding * heavy,
            ),
            _ => (0.0, 0.0),
        })
        .fold((0.0_f64, 0.0_f64), |m, x| (m.0.max(x.0), m.1.max(x.1)));
    let wide = about.iter().map(|(a, _)| a.length()).fold(0.0, f64::max);
    off.is_finite().then_some(Runs {
        along,
        off,
        speed: m * aw * bw * d.length(),
        turning: m * (m - 1.0) * (bent.0 * heavy + wide * bent.1),
        heavy,
        place_off: 4.0 * (rounding * heavy * most + made) / least,
    })
}

/// The knots of a rail one station stands for: the first and the last of them in the rail's own
/// order, each named by the span that starts at it.
pub(crate) type Knots = (usize, usize);

/// The unit tangents of `rail` just before and just on from where a walk stands on it
/// (`walked`, its crossing with the plane through `p` square to the unit `t`), either way
/// round: one but where the station stands for `knots` of the rail, then the span's that ends at
/// the first and the span's that starts at the last (PF6801: a wall creases at a joint where the
/// rail turns too). Which knots those are is the caller's to say, never read from how near they
/// lie: two corners a zone and a half apart each have their own station, and the same tangent
/// outside them both ([`strays`]; t2 1227J).
///
/// Each is off by its rounding ([`heading_at`]) and by its turn up to the exact crossing
/// ([`Runs::turned`]): an end of the rail within the resolution of the plane is taken for a
/// crossing, and stands off it.
pub(crate) fn headings(
    spans: &[Span],
    walked: Walked,
    (p, t): (Point3, UnitVec3),
    knots: Option<Knots>,
) -> Option<[Heading; 2]> {
    let read = |k: usize, s: f64| {
        let span = spans.get(k)?;
        let runs = heading_at(span, s)?;
        let q = point_at(&span.hom, s)?;
        // the point's own rounding, and that of the difference and the product
        let size = q.to_vec().length() + p.to_vec().length();
        let beside = (q - p).dot(*t).abs() + runs.place_off + gamma(16) * size;
        Some(Heading {
            along: runs.along,
            off: runs.off + runs.turned(*t, beside)?,
            beside,
        })
    };
    if let Some((first, last)) = knots {
        let two = [read(first.checked_sub(1)?, 1.0)?, read(last, 0.0)?];
        return Some(if walked.back { [two[1], two[0]] } else { two });
    }
    let (k, s) = stands(spans, walked.at)?;
    let one = read(k, s)?;
    Some([one, one])
}

/// The span a rail's parameter lies on, and the place in it.
fn stands(spans: &[Span], at: f64) -> Option<(usize, f64)> {
    let k = spans.iter().position(|s| s.lo <= at && at <= s.hi)?;
    let span = spans.get(k)?;
    let width = span.hi - span.lo;
    let s = if width > 0.0 {
        (at - span.lo) / width
    } else {
        0.0
    };
    Some((k, s))
}

/// How far the rail runs, across the plane through `p` square to the unit `t`, from the one corner
/// its station there makes of `knots`: its crossing `walked`, and from there the tangents
/// [`headings`] reads either side. None where the one knot is the crossing; between two knots,
/// or a knot and a crossing beside it, what the rail does there is in no section. `None` where it
/// is not told.
///
/// The rail there lies in its control points' hull, and how far a point is off either tangent's
/// line, moved along to the point's own plane, is convex: so the most over the points of both.
///
/// It is a bound, its rounding added and none taken off: how small it is says nothing before the
/// section's size is on it (t2 1240N). So all of it is read about the first knot, where that
/// rounding is of the rail's own spans and not of how far they lie from the origin ([`rows`]), carried
/// from the control points they were made of ([`nurbs_spans`]).
/// The crossing is where its parameter says; what that is itself rounded by is any station's.
/// With `h = T . t`, a point `v` from the crossing, off by `e`, and the tangent off by `o`, the
/// point's `v - T (v . t) / h` is off by `e (1 + 1 / h)` and `2 |v . t| o / h^2`, `h` its least.
pub(crate) fn strays(
    rail: &Rail,
    walked: Walked,
    (p, t): (Point3, UnitVec3),
    knots: Knots,
) -> Option<f64> {
    let spans = rail.spans().ok()?;
    let (first, last) = (spans.get(knots.0)?.lo, spans.get(knots.1)?.lo);
    let (lo, hi) = (first.min(walked.at), last.max(walked.at));
    if lo >= hi {
        return Some(0.0);
    }
    // a line has no knot, and an arc is one curve across its own
    let Rail::Nurbs(curve) = rail else {
        return None;
    };
    let c = point_at(&spans.get(knots.0)?.hom, 0.0)?;
    let spans = unhalted(|each| nurbs_spans(curve, Some(c), each)).ok()?;
    let (k, _) = stands(&spans, walked.at)?;
    let (from, from_off) = Leg::of(spans.get(k)?).at(walked.at)?;
    let mut hull: Vec<(Vec3, f64)> = Vec::new();
    for span in spans.iter().filter(|x| x.lo < hi && x.hi > lo) {
        for (q, off) in Leg::of(span).between(lo, hi)? {
            hull.push((q - from, off + from_off));
        }
    }
    if hull.iter().all(|&(v, off)| v == Vec3::ZERO && off == 0.0) {
        return Some(0.0);
    }
    let mut most = 0.0_f64;
    let p = Point3::ORIGIN + (p - c);
    for h in headings(&spans, walked, (p, t), Some(knots))? {
        let through = h.along.dot(*t);
        let off = h.off + gamma(8);
        let least = through.abs() - off;
        if least.is_nan() || least <= off {
            return None;
        }
        for &(v, v_off) in &hull {
            let on = v.dot(*t);
            let slid = on.abs() / least;
            let by = (v - h.along * (on / through)).length()
                + v_off * (1.0 + 1.0 / least)
                + 2.0 * slid * off / least
                + gamma(16) * v.length() * (1.0 + 1.0 / least);
            most = most.max(by);
        }
    }
    most.is_finite().then_some(most)
}

/// A homogeneous control point, and how far any of its three coordinates may be off.
type Held = ([f64; 4], f64);

/// A span seen from a point by it ([`rows`]), its control points with their rounding.
struct Leg {
    lo: f64,
    hi: f64,
    points: Vec<Held>,
    /// How far a weight may be off, of itself.
    heavy_off: f64,
}

impl Leg {
    fn of(span: &Span) -> Self {
        let most = |off: &[f64; 3]| off.iter().copied().fold(0.0, f64::max);
        let own = span.hom.iter().copied().zip(span.offs.iter().map(most));
        Self {
            lo: span.lo,
            hi: span.hi,
            points: own.collect(),
            // eight roundings a step of making it, and as many of cutting it
            heavy_off: gamma(16 * span.hom.len()),
        }
    }

    /// The control points of the part `gone` of the span's parameter long from one of its ends, the
    /// last where `on`: de Casteljau's, each step with the rounding of what goes into it, so that
    /// near an end that is the origin it is of how near.
    fn part(&self, on: bool, gone: f64) -> Vec<Held> {
        let width = self.hi - self.lo;
        let mut work = self.points.clone();
        if on {
            work.reverse();
        }
        if gone <= 0.0 {
            work.truncate(1);
        }
        if gone <= 0.0 || gone >= width {
            return work;
        }
        let s = gone / width;
        let mut out = Vec::with_capacity(work.len());
        while let Some(&x) = work.first() {
            out.push(x);
            work = work
                .windows(2)
                .filter_map(|w| match *w {
                    [(x, x_off), (y, y_off)] => {
                        let mixed = core::array::from_fn(|i| {
                            x.get(i).copied().unwrap_or(0.0) * (1.0 - s)
                                + y.get(i).copied().unwrap_or(0.0) * s
                        });
                        let off = x_off + y_off * s + gamma(8) * (widest(&x) + widest(&y) * s);
                        Some((mixed, off))
                    }
                    _ => None,
                })
                .collect();
        }
        out
    }

    /// A homogeneous point's place and how far it may be off: two quotients' worth in each of
    /// three coordinates.
    fn place(&self, &([x, y, z, w], off): &Held) -> Option<(Point3, f64)> {
        (w > 0.0).then(|| {
            let q = Point3::new(x / w, y / w, z / w);
            (q, 4.0 * (off / w + q.to_vec().length() * self.heavy_off))
        })
    }

    /// The point at the parameter `at`, from the end nearer to it.
    fn at(&self, at: f64) -> Option<(Point3, f64)> {
        let (gone, left) = (at - self.lo, self.hi - at);
        self.place(self.part(left < gone, left.min(gone)).last()?)
    }

    /// The control points of what runs between `lo` and `hi`: all of the span, or the part from one
    /// of its ends (`None` for one between: a knot is an end of what [`strays`] reads).
    fn between(&self, lo: f64, hi: f64) -> Option<Vec<(Point3, f64)>> {
        let on = lo > self.lo;
        if on && hi < self.hi {
            return None;
        }
        let gone = if on { self.hi - lo } else { hi - self.lo };
        self.part(on, gone).iter().map(|q| self.place(q)).collect()
    }
}

/// The largest of a homogeneous point's three coordinates.
const fn widest(&[x, y, z, _]: &[f64; 4]) -> f64 {
    x.abs().max(y.abs()).max(z.abs())
}

/// Whether the rail's tangent is one at each knot between its spans `a` and `b`, by how it is
/// made and not by comparing the two sides' ([`Span::runs_on`]): it has a tangent there, told
/// from none.
fn one_curve(spans: &[Span], a: usize, b: usize) -> bool {
    let told = |k: usize, s: f64| {
        spans
            .get(k)
            .and_then(|x| heading_at(x, s))
            .is_some_and(|h| h.off < 0.5)
    };
    (a..b).all(|k| spans.get(k + 1).is_some_and(|x| x.runs_on) && told(k, 1.0) && told(k + 1, 0.0))
}

/// The knots past one place of a walk along `rail`, up to the next and with it, where the speed
/// its crossing moves on at may jump, each with its place: every one but those the rail runs
/// across as one curve ([`one_curve`]). A knot is named by the span that starts at it. How little
/// its tangents turn says nothing here: a jump of `9e-9` turns a wall by a degree where the rail
/// comes within ten zones of the path (PF6801, t2 1222zD). The walls' own turn is read there on
/// the section itself.
pub(crate) fn corners_between(rail: &Rail, from: Walked, to: Walked) -> Vec<(usize, Point3)> {
    let Ok(spans) = rail.spans() else {
        return Vec::new();
    };
    (1..spans.len())
        .filter_map(|k| {
            let knot = spans.get(k)?.lo;
            let passed = if from.back {
                to.at <= knot && knot < from.at
            } else {
                from.at < knot && knot <= to.at
            };
            (passed && !one_curve(&spans, k - 1, k))
                .then(|| Some((k, point_at(&spans.get(k)?.hom, 0.0)?)))
                .flatten()
        })
        .collect()
}

/// How a rail lies along a straight line ([`beside_line`]).
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct NearRail {
    /// The offsets of its control points square to the line.
    pub(crate) offsets: Vec<Vec3>,
    /// The most its tangent leans off the line: the tangent of the angle.
    pub(crate) lean: f64,
    /// How far along the line its two ends lie.
    pub(crate) ends: [f64; 2],
    /// How far rounding may put an offset or an end off.
    pub(crate) off: f64,
}

/// How a rail lies along a straight line through `start` along the unit `t`; its lean is
/// bounded by the control polygon's legs, whose cone holds every tangent. `None` where some leg
/// does not run along the line, or all do not one way.
///
/// An offset is what is left of a control point's place once its part along the line is taken
/// off, so it is off by a few roundings of the place itself and the start's, however near the
/// line it lies; the place by the knots inserted ([`heading_at`]).
pub(crate) fn beside_line(rail: &Rail, start: Point3, t: UnitVec3) -> Option<NearRail> {
    let spans = rail.spans().ok()?;
    let mut offsets = Vec::new();
    let (mut lean, mut way, mut size) = (0.0_f64, 0.0_f64, 0.0_f64);
    let mut ends: Option<[f64; 2]> = None;
    for span in &spans {
        let n = span.hom.len();
        let weights = || span.hom.iter().map(|&[_, _, _, w]| w);
        if weights().any(|w| w.is_nan() || w <= 0.0) {
            return None;
        }
        let uneven = weights().fold(0.0, f64::max) / weights().fold(f64::INFINITY, f64::min);
        let rounding = 2.0 * gamma(3 * n * n + 16) * uneven;
        let most = span
            .hom
            .iter()
            .map(|&[x, y, z, w]| Vec3::new(x / w, y / w, z / w).length())
            .fold(0.0, f64::max);
        let least = weights().fold(f64::INFINITY, f64::min);
        let slack = rounding * (most + start.to_vec().length()) + 4.0 * span.made_off() / least;
        size = size.max(slack);
        let mut last: Option<Point3> = None;
        for &[x, y, z, w] in &span.hom {
            let q = Point3::new(x / w, y / w, z / w);
            if let Some(p) = last {
                let leg = q - p;
                let on = leg.dot(*t);
                if on.abs() <= 2.0 * slack || on * way < 0.0 {
                    return None;
                }
                way = on;
                lean =
                    lean.max(((leg - *t * on).length() + 2.0 * slack) / (on.abs() - 2.0 * slack));
            }
            let from = q - start;
            let on = from.dot(*t);
            offsets.push(from - *t * on);
            ends = Some([ends.map_or(on, |e| e[0]), on]);
            last = Some(q);
        }
    }
    Some(NearRail {
        offsets,
        lean,
        ends: ends?,
        off: size,
    })
}

/// Where a walk along the path first meets `rail`, at the start's plane through `p` square to
/// the unit `t`, and the way it walks on (decided here, once, from the geometry): from the
/// rail's start towards its end where the rail heads along `t` there (its signed distance
/// grows), else from its end towards its start where it heads along `t` that way (a rail drawn
/// against the path, which a plane met exactly once reads either way).
///
/// # Errors
///
/// As [`crossing_on`]; [`RailFault::Twice`] where the rail heads against the path from both
/// its ends' first crossings (it turns back across the start's plane).
pub(crate) fn crossing_start(
    rail: &Rail,
    p: Point3,
    t: UnitVec3,
    tiny: f64,
) -> Result<(Walked, Point3), RailFault> {
    let spans = rail.spans()?;
    let (Some(first), Some(last)) = (spans.first(), spans.last()) else {
        return Err(RailFault::Shape);
    };
    let on = Walked {
        at: first.lo,
        back: false,
    };
    let (x, at, heading) = walk(&spans, p, t, tiny, on)?;
    if heading > 0.0 {
        return Ok((Walked { at: x, back: false }, at));
    }
    let back = Walked {
        at: last.hi,
        back: true,
    };
    let (x, at, heading) = walk(&spans, p, t, tiny, back)?;
    if heading > 0.0 {
        return Ok((Walked { at: x, back: true }, at));
    }
    Err(RailFault::Twice)
}

/// Where a walk along the path meets `rail` at the plane through `p` square to the unit `t`:
/// the first crossing on from `from`, the crossing at the station before, the way the walk
/// goes (the pin's walk, SolidCraft's `rail_crossing` `from`: each rail point found after the
/// last), and the parameter there. A rail's own end in the plane is a crossing (module docs);
/// a root inside it is one where its signed distance changes sign, read halfway to the roots
/// beside it (a touch is walked past). The plane may meet the rail elsewhere too: a closed
/// rail round a closed path meets the start's plane at both its ends, and the plane of a
/// station on an arc turning past a half turn meets a concentric rail again across the axis. A
/// span lying in the plane, or too near it to isolate its roots, refuses only where the walk
/// reaches it before a crossing (the pin's walk stops at its first crossing).
///
/// The walk takes the first crossing on, so stations must lie close enough that the rail does
/// not cross a station's plane twice between one station and the next (the pin's assumption:
/// its stations are a skin's, a degree of turn apart at most).
///
/// # Errors
///
/// [`RailFault::Short`] for no crossing on, [`RailFault::Touches`] where the walk meets only
/// touches, [`RailFault::InPlane`] or [`RailFault::TooNear`] for a span it cannot pass.
pub(crate) fn crossing_on(
    rail: &Rail,
    p: Point3,
    t: UnitVec3,
    tiny: f64,
    from: Walked,
) -> Result<(Walked, Point3), RailFault> {
    let spans = rail.spans()?;
    let (x, at, _) = walk(&spans, p, t, tiny, from)?;
    Ok((
        Walked {
            at: x,
            back: from.back,
        },
        at,
    ))
}

/// The walk of [`crossing_on`] over `rail`'s `spans`: the crossing's parameter and point, and
/// the rail's heading there, the sign of its signed distance just on from the crossing the way
/// the walk goes (just before it, negated, at the rail's last end).
fn walk(
    spans: &[Span],
    p: Point3,
    t: UnitVec3,
    tiny: f64,
    from: Walked,
) -> Result<(f64, Point3, f64), RailFault> {
    let met = unhalted(|each| met(spans, p, t, tiny, from, each))?;
    let (Some(first), Some(last)) = (spans.first(), spans.last()) else {
        return Err(RailFault::Shape);
    };
    let (rail_lo, rail_hi) = (first.lo, last.hi);
    // the walk's own order: `ahead(a, b)` where `a` comes before `b`
    let ahead = |a: f64, b: f64| if from.back { a > b } else { a < b };
    // where the walk starts and the farthest it may read (the start of a span it cannot pass)
    let begin = from.at;
    let end = match met.blocked {
        Some((k, _)) => spans
            .get(k)
            .map_or(rail_hi, |s| if from.back { s.hi } else { s.lo }),
        None if from.back => rail_lo,
        None => rail_hi,
    };
    let tv = t.as_vec();
    // the signed distance at the rail's parameter `u` (`None` outside the spans)
    let side = |u: f64| -> Option<f64> {
        let span = spans.iter().find(|s| s.lo <= u && u <= s.hi)?;
        let width = span.hi - span.lo;
        let s = if width > 0.0 {
            (u - span.lo) / width
        } else {
            0.0
        };
        point_at(&span.hom, s).map(|q| (q - p).dot(tv))
    };
    let mut touched = false;
    for (i, &(x, k, s, kind)) in met.roots.iter().enumerate() {
        if ahead(x, begin) {
            continue;
        }
        let before = i
            .checked_sub(1)
            .and_then(|j| met.roots.get(j))
            .map_or(begin, |r| r.0);
        let next = met.roots.get(i + 1).map_or(end, |r| r.0);
        // the signed distance just before the crossing and just on from it, the walk's way
        let (b, a) = (
            if before == x {
                None
            } else {
                side(0.5 * (before + x))
            },
            if next == x {
                None
            } else {
                side(0.5 * (x + next))
            },
        );
        let rail_end = x == rail_lo || x == rail_hi;
        let crosses = rail_end || !matches!((b, a), (Some(b), Some(a)) if b * a > 0.0);
        if crosses {
            // one placed no better than its parameter is told goes with what the skin owes
            // (`Owed::PathSkin`)
            if kind == Kind::Untold {
                return Err(RailFault::TooNear);
            }
            let heading = match (a, b) {
                (Some(a), _) if a != 0.0 => a,
                (_, Some(b)) => -b,
                _ => 0.0,
            };
            let span = spans.get(k).ok_or(RailFault::Shape)?;
            let at = point_at(&span.hom, s).ok_or(RailFault::Shape)?;
            return Ok((x, at, heading));
        }
        touched = true;
    }
    Err(match met.blocked {
        Some((_, fault)) => fault,
        None if touched => RailFault::Touches,
        None => RailFault::Short,
    })
}

/// The roots of a rail's signed distance from a plane, on its spans from where a walk stands
/// on, in the walk's order.
struct Met {
    /// (parameter, span, place in it, what it is) of each root.
    roots: Vec<(f64, usize, f64, Kind)>,
    /// The signed distances at the rail's own two ends (zeroed as the coefficients are), read
    /// where no span is skipped or blocked.
    ends: Option<(f64, f64)>,
    /// The first span the walk reaches lying in the plane ([`RailFault::InPlane`]) or too near
    /// it to isolate its roots ([`RailFault::TooNear`]): no root is read on it or past it.
    blocked: Option<(usize, RailFault)>,
}

/// The roots of the signed distance of the rail of `spans` from the plane through `p` square
/// to the unit `t` (module docs), on the spans from `from` on its way, up to the first it
/// cannot read.
///
/// `each` comes before every span, and before a root is held against those found.
fn met<E>(
    spans: &[Span],
    p: Point3,
    t: UnitVec3,
    tiny: f64,
    from: Walked,
    each: &mut Each<'_, E>,
) -> Result<Met, Unread<E>> {
    let t = t.as_vec();
    let mut roots: Vec<(f64, usize, f64, Kind)> = Vec::new();
    let mut ends: Option<(f64, f64)> = None;
    let mut blocked = None;
    for i in 0..spans.len() {
        each(1).map_err(Unread::Halted)?;
        let k = if from.back { spans.len() - 1 - i } else { i };
        let Some(span) = spans.get(k) else {
            return Err(RailFault::Shape.into());
        };
        if (!from.back && span.hi < from.at) || (from.back && span.lo > from.at) {
            continue;
        }
        each(span.hom.len()).map_err(Unread::Halted)?;
        let (mut places, [first, last]) = match crossings(spans, k, (p, t), tiny) {
            Ok(Reading::Meets { places, ends }) => (places, ends),
            Ok(Reading::Lies) => {
                blocked = Some((k, RailFault::InPlane));
                break;
            }
            Err(fault) => {
                blocked = Some((k, fault));
                break;
            }
        };
        ends = Some((ends.map_or(first, |(s, _)| s), last));
        if from.back {
            places.reverse();
        }
        for Spot { s, kind, past } in places {
            // the rail's own end stands for it, but where the walk is past that
            if let Some(last) = past {
                let end = if last { span.hi } else { span.lo };
                let behind = if from.back {
                    end > from.at
                } else {
                    end < from.at
                };
                if !behind {
                    continue;
                }
            }
            // a span's ends are its knots exactly, so a root at a knot is one value for both
            // spans that share it
            let x = if s == 0.0 {
                span.lo
            } else if s == 1.0 {
                span.hi
            } else {
                span.lo + (span.hi - span.lo) * s
            };
            each(roots.len()).map_err(Unread::Halted)?;
            if !roots.iter().any(|r| r.0 == x) {
                roots.push((x, k, s, kind));
            }
        }
    }
    Ok(Met {
        roots,
        ends,
        blocked,
    })
}

/// The share of the document's resolution a crossing may be moved by to be read at a knot beside it
/// ([`crossings`]): small beside the half of it a station may leave out of the walls
/// ([`strays`]).
const KNOT_SHARE: f64 = 1.0 / 16.0;

/// What a place where a span of a rail meets a plane is ([`crossings`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Kind {
    /// The rail changes sides within [`KNOT_SHARE`] of the resolution, along the rail, of the place.
    Crossing,
    /// It changes sides at the place as well as a double parameter tells it, which on so fast a
    /// rail is no bound of how far that is.
    Unbounded,
    /// Both spans of a knot leave the plane within [`KNOT_SHARE`] of the resolution of it, or the
    /// distance is 0 there: a crossing beside the knot is no further from it. That it changes sides is
    /// not said.
    Knot,
    /// The rail's own end, within the resolution of the plane: on it by convention.
    RailEnd,
    /// The end of a run of the rail in the plane: the span on the other side of the knot lies in it.
    RunEnd,
    /// One side at both hands, a touch, or two crossings nearer than is told.
    Untold,
}

/// A place where a span of a rail meets a plane.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Spot {
    /// The place in the span.
    s: f64,
    kind: Kind,
    /// Beside the rail's own end (its last where `true`) that is on the plane by convention, the
    /// rail nowhere further from the plane between them: the end stands for it, but for a walk
    /// already past that end ([`Off::nears`]).
    past: Option<bool>,
}

impl Spot {
    const fn new(s: f64, kind: Kind) -> Self {
        Self {
            s,
            kind,
            past: None,
        }
    }
}

/// Where one span of a rail meets a plane ([`crossings`]).
enum Reading {
    /// No coefficient of its distance is told from 0.
    Lies,
    Meets {
        /// The places in the span, in order.
        places: Vec<Spot>,
        /// The sides the span's ends are on, by sign; 0 where it meets the plane there.
        ends: [f64; 2],
    },
}

/// Where span `k` of `spans` meets the plane through `p` square to the unit `t` (module docs).
///
/// The rail's own end within `tiny` of the plane is on it, a place beside those the rail's own
/// distance has: no coefficient is changed for it (t2 1258B). Else a distance within its rounding at a
/// knot is a place there only where both spans of the knot have left the plane, told
/// from it, within [`KNOT_SHARE`] of `tiny` along the rail ([`Off::leaves`]): any crossing nearer
/// than that is taken for the one at the knot, and the rest of the span is read for others. Where
/// the span beyond lies in the plane that is the end of its run ([`Kind::RunEnd`]), no crossing. A
/// place inside a span is told where the distance has one sign that far before it and the other as
/// far after ([`Off::told`]).
///
/// What neither tells is read again from the rail's own numbers with no rounding ([`Off::exactly`],
/// [`Exact::places`]), by the sign on either side of it and never by a slope, so a rail that
/// crosses at its inflection, along the plane there, is met as any other. A rail that runs at
/// `2^-26` to the plane crosses it zones away from where the distance rounds to 0 (t2 1251P,
/// 1255V). A place not told even so is no station: [`RailFault::TooNear`], where it is asked for.
fn crossings(
    spans: &[Span],
    k: usize,
    plane: (Point3, Vec3),
    tiny: f64,
) -> Result<Reading, RailFault> {
    let off = Off::of(spans, k, plane, tiny).ok_or(RailFault::Shape)?;
    if off.lies {
        return Ok(Reading::Lies);
    }
    let mut again = !off.held;
    let mut knots = [None; 2];
    for (last, knot) in [false, true].into_iter().zip(&mut knots) {
        let (unsure, reaches) = (off.unsure(last), off.reaches(last));
        if !unsure && !reaches {
            continue;
        }
        let beside = if last { Some(k + 1) } else { k.checked_sub(1) };
        // perf: a knot's other span is read again only where this one's coefficient is in doubt
        let kind = match beside.and_then(|j| Off::of(spans, j, plane, tiny)) {
            None if reaches => Some(Kind::RailEnd),
            Some(x) if x.lies => Some(Kind::RunEnd),
            None => Some(Kind::Knot),
            Some(x) => x.leaves(!last).map(|_| Kind::Knot),
        };
        *knot = off.leaves(last).zip(kind);
        again |= unsure && knot.is_none();
    }
    if !again && let Some(found) = off.places(knots) {
        return Ok(off.reading(found, knots));
    }
    // perf: exact sums, only where the rounded ones leave a crossing untold
    let exact = off.exactly(plane).ok_or(RailFault::TooNear)?;
    let found = exact.places(knots, &off.pace()).ok_or(RailFault::TooNear)?;
    Ok(off.reading(found, knots))
}

/// The homogeneous points of a span, and how much of its parameter runs over a length.
struct Pace {
    hom: Vec<[f64; 4]>,
    /// How far each coordinate may be off.
    off: f64,
    /// [`KNOT_SHARE`] of the resolution.
    share: f64,
    /// For the whole span, `None` where that is finer than its parameter tells.
    whole: Option<f64>,
}

/// The least a parameter in `[0, 1]` is probed beside a place.
const FINEST: f64 = 4.0 * f64::EPSILON;

impl Pace {
    fn of(span: &Span, tiny: f64) -> Self {
        let mut pace = Self {
            hom: span.hom.clone(),
            off: if span.made_off().is_finite() {
                span.made_off()
            } else {
                0.0
            },
            share: KNOT_SHARE * tiny,
            whole: None,
        };
        pace.whole = pace.within(&pace.hom, 1.0);
        pace
    }

    /// The parameter that runs over no more than the share, on the part `hom` of the span, `width`
    /// of its parameter long; `None` where it is under [`FINEST`], or no speed is known. A quarter
    /// of it is left for the parameter's own rounding.
    ///
    /// With `A` the homogeneous points seen from the first, `P' = A' / W - A W' / W^2`, each derivative
    /// `n` times a mean of differences; the points' roundings are on the differences.
    fn within(&self, hom: &[[f64; 4]], width: f64) -> Option<f64> {
        let least = hom.iter().map(|h| h[3]).fold(f64::INFINITY, f64::min);
        let &[x, y, z, w] = hom.first()?;
        if least.is_nan() || least <= 0.0 {
            return None;
        }
        let end = Vec3::new(x / w, y / w, z / w);
        let seen: Vec<(Vec3, f64)> = hom
            .iter()
            .map(|&[x, y, z, w]| (Vec3::new(x, y, z) - end * w, w))
            .collect();
        let far = seen.iter().map(|x| x.0.length()).fold(0.0, f64::max);
        let (step, heavier) = seen
            .windows(2)
            .map(|x| match *x {
                [(a, u), (b, v)] => ((b - a).length(), (v - u).abs()),
                _ => (0.0, 0.0),
            })
            .fold((0.0_f64, 0.0_f64), |m, x| (m.0.max(x.0), m.1.max(x.1)));
        let n = hom.len();
        let size = hom.iter().map(widest).fold(0.0, f64::max);
        let heavy = hom.iter().map(|h| h[3]).fold(0.0, f64::max);
        let rounding = gamma(16 * n);
        let step = step + 4.0 * (rounding * size + self.off);
        let heavier = heavier + rounding * heavy;
        let speed = (n - 1) as f64 * (step + far * heavier / least) / least / width;
        let by = self.share / (1.25 * speed);
        (by >= FINEST).then_some(by.min(0.5))
    }

    /// The parameter beside `s` that runs over no more than the share, and whether it is told: by
    /// the whole span's speed, or where that is too coarse (a control point far off, weights far
    /// apart) by that of a short part about `s`. [`FINEST`] where neither tells.
    fn at(&self, s: f64) -> (f64, bool) {
        if let Some(by) = self.whole {
            return (by, true);
        }
        let reach = NEARBY;
        let (lo, hi) = ((s - reach).max(0.0), (s + reach).min(1.0));
        let part = cut_hom(&cut_hom(&self.hom, lo, true), (hi - lo) / (1.0 - lo), false);
        self.within(&part, hi - lo)
            .map_or((FINEST, false), |by| (by.min(reach), true))
    }
}

/// How far about a place [`Pace::at`] reads the speed there: `2^-12` of the span.
const NEARBY: f64 = 1.0 / 4096.0;

/// The signed distance of a rail's span from a plane.
struct Off<'a> {
    span: &'a Span,
    /// Its Bernstein coefficients, each with how far it may be off: by the arithmetic and by how
    /// the span was made ([`nurbs_spans`]).
    read: Vec<(f64, f64)>,
    /// The document's resolution.
    tiny: f64,
    /// The span's start and its end are the rail's own, within the resolution of the plane.
    ends: [bool; 2],
    /// No coefficient is told from 0.
    lies: bool,
    /// How the span was made is bounded.
    held: bool,
}

impl<'a> Off<'a> {
    fn of(spans: &'a [Span], k: usize, (p, t): (Point3, Vec3), tiny: f64) -> Option<Self> {
        let span = spans.get(k)?;
        let floor = gamma(5) * (1.0 + gamma(6));
        let n = span.hom.len();
        let along = p.to_vec().dot(t).abs()
            + gamma(8) * ((p.x * t.x).abs() + (p.y * t.y).abs() + (p.z * t.z).abs());
        let held = span.made_off().is_finite();
        let mut ends = [false; 2];
        let mut lies = true;
        let mut read = Vec::with_capacity(n);
        for (i, (&[x, y, z, w], &[ox, oy, oz])) in span.hom.iter().zip(&span.offs).enumerate() {
            let d = (x - p.x * w) * t.x + (y - p.y * w) * t.y + (z - p.z * w) * t.z;
            let size = (x.abs() + p.x.abs() * w) * t.x.abs()
                + (y.abs() + p.y.abs() * w) * t.y.abs()
                + (z.abs() + p.z.abs() * w) * t.z.abs();
            // how the span was made: its coordinates' own, each along the normal, and its
            // weight's by its steps
            let made = if held && ox + oy + oz > 0.0 {
                ox * t.x.abs() + oy * t.y.abs() + oz * t.z.abs() + gamma(8 * n) * along * w
            } else {
                0.0
            };
            let near = (d / w).abs() <= tiny;
            let reaches = [
                near && k == 0 && i == 0,
                near && k + 1 == spans.len() && i + 1 == n,
            ];
            ends = [ends[0] || reaches[0], ends[1] || reaches[1]];
            let off = floor * size + made;
            let on = reaches[0] || reaches[1];
            lies &= on || d.abs() <= off;
            read.push((d, off));
        }
        Some(Self {
            span,
            read,
            tiny,
            ends,
            lies,
            held,
        })
    }

    /// Its coefficients as they are for the rail's own numbers, the plane's and the knots: exact sums
    /// of the distances of the control points it was made of.
    fn exactly(&self, (p, t): (Point3, Vec3)) -> Option<Exact> {
        let distance = |&[x, y, z, w]: &[f64; 4]| {
            let w = Expansion::of(-w);
            [(x, p.x, t.x), (y, p.y, t.y), (z, p.z, t.z)]
                .into_iter()
                .fold(Expansion::default(), |sum, (x, p, t)| {
                    let from = Expansion::of(x).add(&Expansion::of(p).mul(&w));
                    sum.add(&from.mul(&Expansion::of(t)))
                })
        };
        let own = |own: &[[f64; 4]]| own.iter().map(distance).collect::<Vec<_>>();
        let c = match &self.span.made {
            None => own(&self.span.hom),
            Some(made) => {
                let rows = own(&made.rows);
                (0..rows.len())
                    .map(|i| blossom(&rows, &made.knots, [self.span.lo, self.span.hi], i))
                    .collect::<Option<_>>()?
            }
        };
        Some(Exact(c))
    }

    fn pace(&self) -> Pace {
        Pace::of(self.span, self.tiny)
    }

    /// Whether the span's end (its last where `last`) is within its rounding of the plane.
    fn unsure(&self, last: bool) -> bool {
        let end = if last {
            self.read.last()
        } else {
            self.read.first()
        };
        end.is_some_and(|&(d, off)| d.abs() <= off)
    }

    /// The distance at `s`, where it is told from 0: by de Casteljau's steps, the coefficients'
    /// roundings averaged with them.
    fn at(&self, s: f64) -> Option<f64> {
        let mut work = self.read.clone();
        while work.len() > 1 {
            work = work
                .windows(2)
                .filter_map(|x| match *x {
                    [(a, a_off), (b, b_off)] => {
                        let (a, b) = (a * (1.0 - s), b * s);
                        let off = a_off * (1.0 - s) + b_off * s;
                        Some((a + b, off + gamma(4) * (a.abs() + b.abs())))
                    }
                    _ => None,
                })
                .collect();
        }
        work.first()
            .and_then(|&(d, off)| (d.abs() > off).then_some(d))
    }

    /// Whether the span's end (its last where `last`) is the rail's own, in the plane.
    const fn reaches(&self, last: bool) -> bool {
        let [first, end] = self.ends;
        if last { end } else { first }
    }

    /// The part of the span's parameter from its end (its last where `last`) after which it is off
    /// the plane, told from it, within [`KNOT_SHARE`] of the resolution along the rail.
    fn leaves(&self, last: bool) -> Option<f64> {
        let (s, told) = self.pace().at(if last { 1.0 } else { 0.0 });
        let at = self.at(if last { 1.0 - s } else { s });
        at.filter(|_| told).map(|_| s)
    }

    /// Whether the rail crosses the plane within [`KNOT_SHARE`] of the resolution of its place `s`.
    fn told(&self, pace: &Pace, s: f64) -> bool {
        let (by, told) = pace.at(s);
        let sides = (self.at((s - by).max(0.0)), self.at((s + by).min(1.0)));
        told && matches!(sides, (Some(a), Some(b)) if (a > 0.0) != (b > 0.0))
    }

    /// The places inside the span where it crosses the plane, but for the parts `knots` takes
    /// for its ends; `None` where one is not told.
    fn places(&self, knots: Knotted) -> Option<Vec<(f64, Kind)>> {
        let (lo, hi) = beside(knots);
        if lo >= hi {
            return Some(Vec::new());
        }
        let mut c: Vec<f64> = self.read.iter().map(|x| x.0).collect();
        if lo > 0.0 {
            c = cut(&c, lo, true);
        }
        if hi < 1.0 {
            c = cut(&c, (hi - lo) / (1.0 - lo), false);
        }
        let found = bernstein_roots(&c, lo, hi, RootLimits::DEFAULT);
        // perf: read only where there is a place to tell
        let told = found.isolated
            && (found.places.is_empty() || {
                let pace = self.pace();
                found.places.iter().all(|&s| self.told(&pace, s))
            });
        told.then(|| {
            found
                .places
                .into_iter()
                .map(|s| (s, Kind::Crossing))
                .collect()
        })
    }

    /// The span's places, those `found` inside it and its ends.
    fn reading(&self, found: Vec<(f64, Kind)>, knots: Knotted) -> Reading {
        let kind = |last: bool, knot: Option<(f64, Kind)>| {
            knot.map(|x| x.1)
                .or_else(|| self.reaches(last).then_some(Kind::RailEnd))
        };
        let on = [kind(false, knots[0]), kind(true, knots[1])];
        let mut places: Vec<Spot> = on[0].map(|k| Spot::new(0.0, k)).into_iter().collect();
        for (s, kind) in found {
            // an end has one place
            if (s == 0.0 && on[0].is_some()) || (s == 1.0 && on[1].is_some()) {
                continue;
            }
            let past = [false, true]
                .into_iter()
                .find(|&last| self.reaches(last) && self.nears(last, s));
            places.push(Spot { s, kind, past });
        }
        places.extend(on[1].map(|k| Spot::new(1.0, k)));
        let side = |on: Option<Kind>, x: Option<&(f64, f64)>| match (on, x) {
            (None, Some(x)) => x.0,
            _ => 0.0,
        };
        let ends = [
            side(on[0], self.read.first()),
            side(on[1], self.read.last()),
        ];
        Reading::Meets { places, ends }
    }

    /// Whether the span from its end (its last where `last`) to its place `s` is told to be nowhere further
    /// from the plane than at that end, nor on the other side of it, but for rounding.
    ///
    /// The distance is the numerator read over the weight. Both are cut to that part: each coefficient
    /// `N_i` between 0 and `d w_i`, `d` the end's distance, keeps their quotient between 0 and `d`. The
    /// numerator alone does not: where the weight falls the rail may leave the plane and come back
    /// (t2 1259Y). Each is allowed its own rounding and that of the cut, and past the plane what the
    /// place's parameter, told to [`FINEST`], leaves over.
    fn nears(&self, last: bool, s: f64) -> bool {
        let part = |c: Vec<f64>| cut(&c, s, last);
        let read = part(self.read.iter().map(|x| x.0).collect());
        let sizes = part(self.read.iter().map(|x| x.0.abs()).collect());
        let offs = part(self.read.iter().map(|x| x.1).collect());
        let weights = part(self.span.hom.iter().map(|h| h[3]).collect());
        let rounding = gamma(8 * read.len());
        let most = self.read.iter().map(|x| x.0.abs()).fold(0.0, f64::max);
        let beyond = FINEST * 2.0 * read.len() as f64 * most;
        let each: Vec<(f64, f64, f64)> = read
            .iter()
            .zip(&sizes)
            .zip(&offs)
            .zip(&weights)
            .map(|(((&d, &size), &off), &w)| (d, off + rounding * size, w))
            .collect();
        let end = if last { each.last() } else { each.first() };
        end.is_some_and(|&(end, end_off, heavy)| {
            each.iter().all(|&(d, off, w)| {
                let most = end.abs() * w + end_off * w + off * heavy;
                w > 0.0 && d * end.signum() >= -(off + beyond) && d.abs() * heavy <= most
            })
        })
    }
}

/// How much of a span's parameter beside its start and its end is taken for a place there, and
/// what that is.
type Knotted = [Option<(f64, Kind)>; 2];

/// What is left of a span between them.
fn beside(knots: Knotted) -> (f64, f64) {
    let [first, last] = knots.map(|x| x.map_or(0.0, |x| x.0));
    (first, 1.0 - last)
}

/// The homogeneous points of the part of a span past `s` where `on`, else up to it.
fn cut_hom(hom: &[[f64; 4]], s: f64, on: bool) -> Vec<[f64; 4]> {
    let [x, y, z, w] = [0, 1, 2, 3].map(|i| {
        let c: Vec<f64> = hom.iter().filter_map(|h| h.get(i).copied()).collect();
        cut(&c, s, on)
    });
    let xyz = x.into_iter().zip(y).zip(z).zip(w);
    xyz.map(|(((x, y), z), w)| [x, y, z, w]).collect()
}

/// The Bernstein coefficients of the part of a polynomial past `s` where `on`, else up to it.
fn cut(c: &[f64], s: f64, on: bool) -> Vec<f64> {
    let mut work = c.to_vec();
    let mut out = Vec::with_capacity(c.len());
    while let Some(&end) = if on { work.last() } else { work.first() } {
        out.push(end);
        work = work
            .windows(2)
            .filter_map(|x| match *x {
                [a, b] => Some(a * (1.0 - s) + b * s),
                _ => None,
            })
            .collect();
    }
    if on {
        out.reverse();
    }
    out
}

/// The Bernstein coefficients over `[0, 1]` of a multiple of a span's signed distance from a plane, all
/// by one positive factor, exactly.
struct Exact(Vec<Expansion>);

/// `(a + b) / 2`.
fn halfway(a: &Expansion, b: &Expansion) -> Expansion {
    a.add(b).mul(&Expansion::of(0.5))
}

impl Exact {
    /// The sign at `s`: de Casteljau's steps, exact.
    fn sign_at(c: &[Expansion], s: f64) -> i32 {
        let (u, v) = (Expansion::difference(1.0, s), Expansion::of(s));
        let mut work = c.to_vec();
        while work.len() > 1 {
            work = work
                .windows(2)
                .filter_map(|x| match x {
                    [a, b] => Some(a.mul(&u).add(&b.mul(&v))),
                    _ => None,
                })
                .collect();
        }
        work.first().map_or(0, Expansion::sign)
    }

    /// Whether the piece `c` has one side at `by` before its place `s` and the other
    /// at `by` after, neither past its ends.
    fn crosses(c: &[Expansion], s: f64, by: f64) -> bool {
        Self::sign_at(c, (s - by).max(0.0)) * Self::sign_at(c, (s + by).min(1.0)) < 0
    }

    /// The span's halves.
    fn halves(c: &[Expansion]) -> (Vec<Expansion>, Vec<Expansion>) {
        let (mut left, mut right) = (Vec::new(), Vec::new());
        let mut work = c.to_vec();
        while let (Some(a), Some(b)) = (work.first(), work.last()) {
            left.push(a.clone());
            right.push(b.clone());
            work = work
                .windows(2)
                .filter_map(|x| match x {
                    [a, b] => Some(halfway(a, b)),
                    _ => None,
                })
                .collect();
        }
        right.reverse();
        (left, right)
    }

    /// The root of a piece whose coefficients change sign once, as the rounded ones have it.
    fn rounded_root(c: &[Expansion]) -> Option<f64> {
        let top = c.iter().fold(Expansion::default(), |m, x| {
            let x = if x.sign() < 0 { x.neg() } else { x.clone() };
            if x.sub(&m).sign() > 0 { x } else { m }
        });
        let c: Vec<f64> = c.iter().map(|x| x.quotient(&top)).collect();
        let found = bernstein_roots(&c, 0.0, 1.0, RootLimits::DEFAULT);
        found.places.first().copied()
    }

    /// The places inside the span where it meets the plane, but for the parts `knots` takes for its ends,
    /// and its ends where the distance there is 0.
    ///
    /// The span is halved, exactly, until a piece has no change of sign (no root), or one whose root
    /// is placed by opposite signs either side, the budget `pace` gives away, or is no longer
    /// than that: then opposite signs at its ends place a crossing in it, and one sign is a place
    /// not told. `None` past the most halvings.
    fn places(&self, knots: Knotted, pace: &Pace) -> Option<Vec<(f64, Kind)>> {
        let (lo, hi) = beside(knots);
        let kind = |crosses: bool, told: bool| match (crosses, told) {
            (true, true) => Kind::Crossing,
            (true, false) => Kind::Unbounded,
            (false, _) => Kind::Untold,
        };
        let mut places: Vec<(f64, Kind)> = Vec::new();
        let zero = |x: Option<&Expansion>| x.is_some_and(|x| x.sign() == 0);
        if zero(self.0.first()) {
            places.push((0.0, Kind::Knot));
        }
        let mut left = RootLimits::DEFAULT.subdivisions;
        let mut work = vec![(self.0.clone(), 0.0, 1.0)];
        while let Some((c, a, width)) = work.pop() {
            // what is beside a knot is the knot's
            if a + width <= lo || a >= hi {
                continue;
            }
            let signs: Vec<i32> = c.iter().map(Expansion::sign).filter(|x| *x != 0).collect();
            let changes = signs.windows(2).filter(|x| x.first() != x.last()).count();
            if changes == 0 {
                continue;
            }
            let half = 0.5 * width;
            let (from, to) = (c.first()?.sign(), c.last()?.sign());
            let apart = from != 0 && to != 0;
            if changes == 1
                && apart
                && let Some(s) = Self::rounded_root(&c)
            {
                let (by, told) = pace.at(a + s * width);
                if Self::crosses(&c, s, by / width) {
                    places.push((a + s * width, kind(true, told)));
                    continue;
                }
            }
            let (by, told) = pace.at(a + half);
            if width <= by {
                if apart {
                    places.push((a + half, kind(from != to, told)));
                }
                continue;
            }
            left = left.checked_sub(1)?;
            let (before, after) = Self::halves(&c);
            if zero(after.first()) {
                places.push((a + half, kind(Self::crosses(&c, 0.5, by / width), told)));
            }
            work.push((after, a + half, half));
            work.push((before, a, half));
        }
        if zero(self.0.last()) {
            places.push((1.0, Kind::Knot));
        }
        places.retain(|&(s, _)| (lo == 0.0 || lo < s) && (hi == 1.0 || s < hi));
        places.sort_by(|x, y| x.0.total_cmp(&y.0));
        Some(places)
    }
}

/// The Bernstein coefficient `i` over `[a, b]` of the spline of coefficients `rows` with the knots
/// `knots` about it, as [`nurbs_spans`] makes it but exact, times the lengths of the knot intervals
/// each step divides by: the same factor for every `i`.
fn blossom(rows: &[Expansion], knots: &[f64], [a, b]: [f64; 2], i: usize) -> Option<Expansion> {
    let p = rows.len() - 1;
    let mut work = rows.to_vec();
    for step in 1..=p {
        let t = if step <= p - i { a } else { b };
        let mut mixed = Vec::with_capacity(work.len());
        let mut over = Vec::with_capacity(work.len());
        for (k, pair) in work.windows(2).enumerate() {
            let [x, y] = pair else { return None };
            let (lo, hi) = (*knots.get(step + k - 1)?, *knots.get(k + p)?);
            let (u, v) = (Expansion::difference(hi, t), Expansion::difference(t, lo));
            mixed.push(x.mul(&u).add(&y.mul(&v)));
            over.push(Expansion::difference(hi, lo));
        }
        work = mixed
            .into_iter()
            .enumerate()
            .map(|(k, x)| {
                let others = over.iter().enumerate().filter(|(j, _)| *j != k);
                others.fold(x, |x, (_, by)| x.mul(by))
            })
            .collect();
    }
    work.first().cloned()
}

/// How far a rail's own corner may lie from the plane halving the path's corner, relative to
/// the rail's length, and at least [`CORNER_PLANE_FLOOR`] (mm): the pin's `run_rails`
/// (`size * 1e-6`, at least `1e-6`).
const CORNER_PLANE: f64 = 1e-6;
/// The floor of [`CORNER_PLANE`]'s distance (mm), the pin's.
const CORNER_PLANE_FLOOR: f64 = 1e-6;
/// How far a rail's turn at its corner may differ from the path's (radians), the pin's
/// `run_rails` `1e-3`.
const CORNER_TURN: f64 = 1e-3;
/// How far the axis of a rail's turn may lean from the path's, as `1 - cos`: the pin's
/// `run_rails` `1e-6`.
const CORNER_AXIS: f64 = 1e-6;

impl Rail {
    /// The rail cut at its own corner where the path turns at `corner` (the pin's `run_rails`):
    /// the rail up to that corner and the rail on from it. The corner is the first control
    /// point of a polyline (a degree 1 NURBS rail; the pin's rails are polylines) that lies in
    /// the plane halving the path's corner and where the rail turns by the path's turn about its
    /// axis, each within the pin's tolerances. `None` where there is none: a line, an arc or a
    /// curve of higher degree has no corner to cut.
    fn cut_at(&self, corner: &Corner) -> Option<(Self, Self)> {
        let Self::Nurbs(c) = self else {
            return None;
        };
        if c.degree() != 1 {
            return None;
        }
        let (from, to) = (corner.from.as_vec(), corner.to.as_vec());
        let m = (from + to).normalized()?;
        let k = from.cross(to).normalized()?;
        let points = c.points();
        let at = |i: usize| points.get(i).copied().map(Point3::from_array);
        let size: f64 = points
            .windows(2)
            .map(|w| match w {
                [a, b] => Point3::from_array(*a).distance(Point3::from_array(*b)),
                _ => 0.0,
            })
            .sum();
        let tol = (size * CORNER_PLANE).max(CORNER_PLANE_FLOOR);
        let turns_here = |j: usize| -> Option<bool> {
            let (p, q, r) = (at(j.checked_sub(1)?)?, at(j)?, at(j + 1)?);
            let (d1, d2) = ((q - p).normalized()?, (r - q).normalized()?);
            let cross = d1.cross(*d2);
            let turn = fmath::atan2(cross.length(), d1.dot(*d2));
            let axis = cross.normalized()?;
            Some(
                (q - corner.at).dot(m.as_vec()).abs() <= tol
                    && (turn - corner.angle).abs() <= CORNER_TURN
                    && axis.dot(*k) > 1.0 - CORNER_AXIS,
            )
        };
        let j = (1..points.len().saturating_sub(1)).find(|&j| turns_here(j) == Some(true))?;
        let knots = c.knots();
        let split = *knots.get(j + 1)?;
        let weights = c.weights();
        let piece = |knots: Vec<f64>, range: core::ops::Range<usize>| -> Option<Self> {
            let kv = scx_nurbs::KnotVector::new(1, knots).ok()?;
            let w = weights.map(|w| w.get(range.clone()).map(<[f64]>::to_vec));
            let w = match w {
                Some(None) => return None,
                Some(Some(w)) => Some(w),
                None => None,
            };
            let curve = NurbsCurve::new(kv, points.get(range)?.to_vec(), w).ok()?;
            Some(Self::Nurbs(Arc::new(curve)))
        };
        let mut head = knots.get(..=j + 1)?.to_vec();
        head.push(split);
        let mut tail = vec![split];
        tail.extend_from_slice(knots.get(j + 1..)?);
        Some((piece(head, 0..j + 1)?, piece(tail, j..points.len())?))
    }
}

impl super::Rails {
    /// The rails cut where the path turns at its `j`th corner `corner` (the pin's `run_rails`):
    /// each rail must turn with the path there ([`Rail::cut_at`]); the rails up to the corner
    /// and the rails on from it.
    ///
    /// # Errors
    ///
    /// [`Refusal::Law`](crate::Refusal::Law) with [`RailFault::NoCorner`] for a rail that does
    /// not turn with the path there.
    pub fn cut_at(&self, corner: &Corner, j: usize) -> Result<(Self, Self), crate::MakeError> {
        let cut = |rail: usize, r: &Rail| {
            r.cut_at(corner)
                .ok_or(crate::MakeError::Refused(crate::Refusal::Law(
                    super::LawFault::Rail {
                        rail,
                        stop: crate::frames::Stop::Corner(j),
                        fault: RailFault::NoCorner,
                    },
                )))
        };
        Ok(match self {
            Self::One(a) => {
                let (a0, a1) = cut(0, a)?;
                (Self::One(a0), Self::One(a1))
            }
            Self::Two(a, b) => {
                let ((a0, a1), (b0, b1)) = (cut(0, a)?, cut(1, b)?);
                (Self::Two(a0, b0), Self::Two(a1, b1))
            }
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::rational::scale_by_pow2;
    use scx_nurbs::KnotVector;

    /// The polyline through `points` as a degree-1 rail.
    fn polyline(points: &[[f64; 3]]) -> Rail {
        let n = points.len();
        let mut knots = vec![0.0];
        knots.extend((0..n).map(|i| i as f64));
        knots.push((n - 1) as f64);
        let c = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points.to_vec(), None);
        Rail::Nurbs(Arc::new(c.unwrap()))
    }

    fn meets(rail: &Rail, x: f64) -> Result<Meeting, RailFault> {
        meeting_at(rail, Point3::new(x, 0.0, 0.0), UnitVec3::X, 1e-7)
    }

    /// [`crossing_in`] over the spans of `rail`.
    fn crossing_at(
        rail: &Rail,
        p: Point3,
        t: UnitVec3,
        tiny: f64,
    ) -> Result<(f64, Point3), RailFault> {
        let spans = rail.spans()?;
        unhalted(|each| crossing_in(&spans, p, t, tiny, each))
    }

    fn at(t: f64, y: f64, leaves: Option<bool>) -> Meet {
        Meet {
            t,
            at: Point3::new(0.0, y, 0.0),
            leaves,
        }
    }

    /// A walk over 10,000 spans from either end asks for its first span before all else: stopped
    /// there it asks no more, and where that span lies in the plane it ends after it. Its roots
    /// come in its own order.
    #[test]
    fn a_walk_over_a_long_rail_ends_at_its_first_span() {
        // the first leg in the plane, the next two across it and back, then a long way off it
        let mut points = vec![[0.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 2.0, 0.0]];
        points.push([-1.0, 3.0, 0.0]);
        points.extend((4..=10_000).map(|i| [1.0, f64::from(i), 0.0]));
        for back in [false, true] {
            if back {
                points.reverse();
            }
            let spans = polyline(&points).spans().unwrap();
            assert_eq!(spans.len(), 10_000);
            let nth = |i: usize| if back { spans.len() - 1 - i } else { i };
            let ask = |x: f64, halt: usize| {
                let at = if back {
                    f64::INFINITY
                } else {
                    f64::NEG_INFINITY
                };
                let (p, mut calls) = (Point3::new(x, 0.0, 0.0), 0);
                let got = met(
                    &spans,
                    p,
                    UnitVec3::X,
                    1e-7,
                    Walked { at, back },
                    &mut |_| {
                        calls += 1;
                        if calls == halt { Err(()) } else { Ok(()) }
                    },
                );
                (calls, got)
            };
            let (calls, got) = ask(0.0, usize::MAX);
            let Ok(got) = got else { panic!("read") };
            assert_eq!(got.blocked, Some((nth(0), RailFault::InPlane)));
            assert_eq!((calls, got.roots.len()), (2, 0));

            let (calls, got) = ask(0.0, 1);
            assert!(matches!(got, Err(Unread::Halted(()))));
            assert_eq!(calls, 1);

            let (calls, got) = ask(0.5, usize::MAX);
            let Ok(got) = got else { panic!("read") };
            let order: Vec<usize> = got.roots.iter().map(|r| r.1).collect();
            assert_eq!(order, [nth(1), nth(2), nth(3)]);
            assert!(calls >= 2 * spans.len(), "{calls}");
        }
    }

    // PF3556: a rail is met where it crosses the plane once, or else at each place it meets it:
    // its crossings and the ends of its runs in it, a departure with the side it leaves to.
    #[test]
    fn a_rail_lying_in_a_plane_meets_it_at_the_ends_of_its_run() {
        let several = |m: &[Meet], lies: bool| {
            Ok(Meeting::Several {
                meets: m.to_vec(),
                lies,
            })
        };
        // crosses once
        let r = polyline(&[[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);
        assert_eq!(
            meets(&r, 0.0),
            Ok(Meeting::Crosses(0.5, Point3::new(0.0, 0.0, 0.0)))
        );
        // a first leg in the plane, then on: its start (the rail's end) and its departure
        let r = polyline(&[[0.0, 0.0, 0.0], [0.0, 10.0, 0.0], [100.0, 10.0, 0.0]]);
        let want = [at(0.0, 0.0, None), at(1.0, 10.0, Some(true))];
        assert_eq!(meets(&r, 0.0), several(&want, true));
        // the whole rail in the plane: both its ends
        let r = polyline(&[[0.0, 0.0, 0.0], [0.0, 10.0, 0.0]]);
        let want = [at(0.0, 0.0, None), at(1.0, 10.0, None)];
        assert_eq!(meets(&r, 0.0), several(&want, true));
        // an inner run, arriving from one side and leaving to the other
        let r = polyline(&[
            [-1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 2.0, 0.0],
            [1.0, 3.0, 0.0],
        ]);
        let want = [at(1.0, 1.0, Some(false)), at(2.0, 2.0, Some(true))];
        assert_eq!(meets(&r, 0.0), several(&want, true));
        // an inner run that turns back to the side it came from touches
        let r = polyline(&[
            [-1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 2.0, 0.0],
            [-1.0, 3.0, 0.0],
        ]);
        assert_eq!(meets(&r, 0.0), Err(RailFault::Touches));
        // a run, then a crossing elsewhere; two runs; two crossings (F3, depart-review-1)
        let r = polyline(&[
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 2.0, 0.0],
            [-1.0, 3.0, 0.0],
        ]);
        let want = [
            at(0.0, 0.0, None),
            at(1.0, 1.0, Some(true)),
            at(2.5, 2.5, None),
        ];
        assert_eq!(meets(&r, 0.0), several(&want, true));
        let r = polyline(&[
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 2.0, 0.0],
            [0.0, 3.0, 0.0],
            [0.0, 4.0, 0.0],
        ]);
        let want = [
            at(0.0, 0.0, None),
            at(1.0, 1.0, Some(true)),
            at(3.0, 3.0, Some(true)),
            at(4.0, 4.0, None),
        ];
        assert_eq!(meets(&r, 0.0), several(&want, true));
        let r = polyline(&[[0.0, 0.0, 0.0], [-1.0, 1.0, 0.0], [1.0, 2.0, 0.0]]);
        let want = [at(0.0, 0.0, None), at(1.5, 1.5, None)];
        assert_eq!(meets(&r, 0.0), several(&want, false));
    }

    fn point([x, y, z]: [f64; 3]) -> Point3 {
        Point3::new(x, y, z)
    }

    fn curve(degree: usize, knots: &[f64], points: &[[f64; 3]]) -> Rail {
        let knots = KnotVector::new(degree, knots.to_vec()).unwrap();
        Rail::Nurbs(Arc::new(
            NurbsCurve::new(knots, points.to_vec(), None).unwrap(),
        ))
    }

    /// PF6801: a knot a rail runs across as one curve is no corner by how the curve is made;
    /// one it may turn at is read, however little it turns there, and two within the
    /// resolution of a plane are read as one, by the tangents before the first and after the
    /// second.
    #[test]
    fn every_knot_a_rail_may_turn_at_is_read() {
        let (from, to) = (
            Walked {
                at: 0.0,
                back: false,
            },
            Walked {
                at: 2.0,
                back: false,
            },
        );
        let read = |rail: &Rail| corners_between(rail, from, to).len();
        let five = [0.0, 1.0, 2.0, 3.0, 4.0].map(|x| [x, 0.0, 1.0 + x * x]);
        let once = [0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0, 2.0];
        assert_eq!(read(&curve(3, &once, &five)), 0);
        let hair = [[0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [2.0, 0.0, 1.0 + 1e-15]];
        assert_eq!(read(&polyline(&hair)), 1);
        // three control points at the knot: no tangent there told
        let stands = [0.0, 1.0, 1.0, 1.0, 2.0].map(|x| [x, 0.0, 1.0]);
        let twice = [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0];
        assert_eq!(read(&curve(2, &twice, &stands)), 1);
    }

    /// PF6801 (t2 1227J): a rail that rises by `d` over a run of `d` between two level parts turns
    /// at both ends of the run, however short it is: each corner is read by its own two spans, not by
    /// the level ones outside them both, the walk going either way. One station for both reads the
    /// outside, and the rail strays by `d` from that.
    #[test]
    fn each_of_two_corners_close_together_is_read_by_its_own_spans() {
        let rise = Vec3::new(1.0, 0.0, 1.0).normalized().unwrap().as_vec();
        for d in [1.5e-5, 2e-6] {
            let rail = polyline(&[
                [0.0, 0.0, 1.0],
                [4.0, 0.0, 1.0],
                [4.0 + d, 0.0, 1.0 + d],
                [8.0, 0.0, 1.0 + d],
            ]);
            for back in [false, true] {
                let walk = |at: f64| Walked { at, back };
                let (from, to) = if back { (3.0, 0.0) } else { (0.0, 3.0) };
                let knots: Vec<usize> = corners_between(&rail, walk(from), walk(to))
                    .iter()
                    .map(|k| k.0)
                    .collect();
                assert_eq!(knots, [1, 2]);
                let t = if back { -UnitVec3::X } else { UnitVec3::X };
                let way = if back { -1.0 } else { 1.0 };
                for (k, x, turns) in [(1, 4.0, [Vec3::X, rise]), (2, 4.0 + d, [rise, Vec3::X])] {
                    let plane = (Point3::new(x, 0.0, 0.0), t);
                    let at = walk(k as f64);
                    let got = headings(&rail.spans().unwrap(), at, plane, Some((k, k))).unwrap();
                    let want = if back { [turns[1], turns[0]] } else { turns };
                    for (g, w) in got.iter().zip(want) {
                        assert!((g.along - w).length() <= g.off + 1e-15, "{d} {back}: {g:?}");
                        assert!(g.off < 1e-7, "{d} {back}: {g:?}");
                    }
                    assert_eq!(strays(&rail, at, plane, (k, k)), Some(0.0));
                    let off = strays(&rail, at, plane, (1, 2)).unwrap();
                    assert!((off - d).abs() < 1e-12, "{d} {back} {way}: {off:e}");
                }
            }
        }
    }

    /// The same step, `2^-18` high, with the whole setup moved `2^28` along `y` (t2 1240N): every
    /// coordinate is exact there, so it strays by the same `d`, for all that the world's own
    /// rounding is `6e-8`. Read as one corner with the knot its crossing, by nothing.
    #[test]
    fn a_step_strays_as_far_however_far_from_the_origin() {
        let d = scale_by_pow2(1.0, -18);
        for far in [0.0, 1e3, scale_by_pow2(1.0, 28)] {
            let rail = polyline(&[
                [0.0, far, 1.0],
                [4.0, far, 1.0],
                [4.0 + d, far, 1.0 + d],
                [8.0, far, 1.0 + d],
            ]);
            for (back, t) in [(false, UnitVec3::X), (true, -UnitVec3::X)] {
                for (k, x) in [(1, 4.0), (2, 4.0 + d)] {
                    let at = Walked { at: k as f64, back };
                    let plane = (Point3::new(x, far, 0.0), t);
                    let off = strays(&rail, at, plane, (1, 2)).unwrap();
                    assert!(off >= d && off - d < 1e-12, "{far} {back} {k}: {off:e}");
                    assert_eq!(strays(&rail, at, plane, (k, k)), Some(0.0));
                }
            }
        }
    }

    /// A crossing a hair off its knot strays by that hair, by the rail's own slope, near the origin
    /// and far from it: never nothing, and no more than a millionth over. A rail so steep that its
    /// tangent is not told from the plane says nothing.
    #[test]
    fn a_crossing_a_hair_off_its_knot_strays_by_the_hair() {
        let hair = scale_by_pow2(1.0, -40);
        for far in [0.0, scale_by_pow2(1.0, 28)] {
            for steep in [1.0, 1024.0] {
                let rail = polyline(&[
                    [0.0, far, 1.0],
                    [1.0, far, 1.0],
                    [2.0, far, 1.0 + steep],
                    [3.0, far, 1.0 + steep],
                ]);
                for at in [1.0 + hair, 1.0 - hair] {
                    let walked = Walked { at, back: false };
                    let plane = (Point3::new(at, far, 0.0), UnitVec3::X);
                    let off = strays(&rail, walked, plane, (1, 1)).unwrap();
                    let want = steep * hair;
                    assert!(
                        off >= want && off < want * 1.01 + 1e-15,
                        "{far} {steep} {at}: {off:e}"
                    );
                }
            }
            let up = polyline(&[[0.0, far, 1.0], [1.0, far, 1.0], [1.0 + 1e-15, far, 9.0]]);
            let walked = Walked {
                at: 1.0 + hair,
                back: false,
            };
            let plane = (Point3::new(1.0, far, 0.0), UnitVec3::X);
            assert_eq!(strays(&up, walked, plane, (1, 1)), None, "{far}");
        }
    }

    /// A control point `2^36` off that a short span hangs on by a share of `2^-54` (t2 1246A): the rail
    /// leaves its line by `2^-26` at a sixteenth of the span from its double knot, sixteen times
    /// what the span is long, though every place it comes out at is no farther than `2^-18`. Drawn
    /// either way that is in the bound, or nothing is told.
    #[test]
    fn a_far_control_point_s_share_of_a_short_span_is_charged() {
        let (e, h) = (scale_by_pow2(1.0, -54), scale_by_pow2(1.0, -30));
        let knots = [-1.0, -1.0, -1.0, 0.0, e, e, 1.0, 1.0, 1.0];
        let points = [
            [-1.0, 0.0],
            [0.0, scale_by_pow2(1.0, 36)],
            [0.0, 0.0],
            [h, 0.0],
            [2.0 * h, 0.0],
            [1.0, 0.0],
        ]
        .map(|[x, y]| [x, y, 0.0]);
        let x = h * (225.0 / 256.0);
        let leaves = scale_by_pow2(1.0, -26);
        for turned in [false, true] {
            let (mut knots, mut points) = (knots, points);
            if turned {
                knots.reverse();
                knots = knots.map(|u| -u);
                points.reverse();
            }
            let rail = curve(2, &knots, &points);
            // the short span starts off the line, where its own share of the far point is
            let spans = rail.spans().unwrap();
            let short = spans.get(1).unwrap();
            let far = if turned { short.hom[2] } else { short.hom[0] };
            let want = scale_by_pow2(1.0, -18);
            assert!((far[1] - want).abs() < 1e-12 * want, "{turned}: {far:?}");
            assert!(short.made_off() > 0.0 && short.made_off() < 1e-12 * want);
            let k = if turned { 1 } else { 2 };
            let at = 15.0 / 16.0 * if turned { -e } else { e };
            for t in [UnitVec3::X, -UnitVec3::X] {
                let back = turned != (t == -UnitVec3::X);
                let plane = (Point3::new(x, 0.0, 0.0), t);
                let off = strays(&rail, Walked { at, back }, plane, (k, k));
                assert!(off.is_none_or(|o| o >= 0.99 * leaves), "{turned}: {off:?}");
            }
        }
    }

    /// Weights of one size say nothing of a rail (t2 1248W): at `2^-1060` half the least double is
    /// nothing, and the point where two spans meet, `2^-15` off the axis, was read on it, with slopes
    /// of `-2^-14` and 0 for `-2^-15` on both sides. Every span is the one of weight 1, to the bit,
    /// drawn either way, and so is what is read of it.
    #[test]
    fn a_rail_is_the_same_whatever_one_size_its_weights_have() {
        let y = scale_by_pow2(1.0, -14);
        for turned in [false, true] {
            let mut points =
                [[-1.0, 0.0], [0.0, y], [2.0, 0.0], [3.0, 0.0]].map(|[x, y]| [x, y, 0.0]);
            if turned {
                points.reverse();
            }
            let rail = |weight: f64| {
                let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
                let c = NurbsCurve::new(knots, points.to_vec(), Some(vec![weight; 4]));
                Rail::Nurbs(Arc::new(c.unwrap()))
            };
            let plane = (Point3::new(1.0, 0.0, 0.0), UnitVec3::X);
            let walk = |at: f64| Walked { at, back: turned };
            let read = |weight: f64| {
                let rail = rail(weight);
                let spans = rail.spans().unwrap();
                let two = headings(&spans, walk(1.0), plane, Some((1, 1))).unwrap();
                let beside = walk(1.0 + scale_by_pow2(1.0, -20));
                let off = strays(&rail, beside, plane, (1, 1)).unwrap();
                (point_at(&spans[0].hom, 1.0), two, off)
            };
            let one = read(1.0);
            assert_eq!(one.0, Some(Point3::new(1.0, 0.5 * y, 0.0)));
            let slope = Vec3::new(1.0, -0.5 * y, 0.0).normalized().unwrap().as_vec();
            let way = if turned { -slope } else { slope };
            for h in one.1 {
                assert!((h.along - way).length() <= h.off && h.off < 1e-10, "{h:?}");
            }
            for power in [-1060, -600, 900] {
                assert_eq!(read(scale_by_pow2(1.0, power)), one, "{turned} {power}");
            }
        }
    }

    /// Weights so far apart that no one size brings them all in range: the span they meet in tells
    /// nothing, where its neighbour, of small ones alone, still does.
    #[test]
    fn weights_too_far_apart_tell_nothing() {
        let light = scale_by_pow2(1.0, -1060);
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
        let points = [[-1.0, 0.0], [0.0, 1.0], [2.0, 0.0], [3.0, 0.0]].map(|[x, y]| [x, y, 0.0]);
        let c = NurbsCurve::new(knots, points.to_vec(), Some(vec![light, light, light, 1.0]));
        let rail = Rail::Nurbs(Arc::new(c.unwrap()));
        let spans = rail.spans().unwrap();
        assert!(spans[0].made_off() < 1e-14 && spans[1].made_off() == f64::INFINITY);
        let plane = (Point3::new(1.0, 0.0, 0.0), UnitVec3::X);
        let walk = |at: f64| Walked { at, back: false };
        let half = (Point3::ORIGIN, UnitVec3::X);
        assert!(headings(&spans, walk(0.5), half, None).is_some());
        assert_eq!(headings(&spans, walk(1.0), plane, Some((1, 1))), None);
        assert_eq!(strays(&rail, walk(1.0 + 1e-6), plane, (1, 1)), None);
    }

    /// A control point the span's making puts on the plane but for its rounding is read on it
    /// ([`crossings`]): `1 (n - 1) / n - (n - 1) / n` is nothing, and its own five roundings, of a
    /// number that is nothing but rounding, do not say so.
    #[test]
    fn a_made_control_point_on_the_plane_is_read_there() {
        let n = 6.0;
        let knots = [0.0, 0.0, 0.0, 1.0, n, n, n];
        let points = [[0.0, 2.0], [1.0, 1.0], [2.0, 1.0 - n], [3.0, -n]].map(|[x, y]| [x, y, 0.0]);
        let rail = curve(2, &knots, &points);
        let spans = rail.spans().unwrap();
        let (hom, off) = (spans[0].hom[2], spans[0].offs[2][1]);
        assert!(hom[1] != 0.0 && hom[1].abs() <= off, "{hom:?} {off:e}");
        let read = |k: usize, y: f64| {
            let p = Point3::new(0.0, y, 0.0);
            match crossings(&spans, k, (p, Vec3::Y), 1e-9) {
                Ok(Reading::Meets { places, ends }) => (places, ends),
                _ => panic!("{k} {y}"),
            }
        };
        assert_eq!(read(0, 0.0), (vec![Spot::new(1.0, Kind::Knot)], [2.0, 0.0]));
        assert_eq!(read(1, 0.0).0, [Spot::new(0.0, Kind::Knot)]);
        // a plane past the rounding is not read as on it
        assert!(read(0, 1e-12).1[1] < 0.0);
        let (at, _) = crossing_at(&rail, Point3::ORIGIN, UnitVec3::Y, 1e-9).unwrap();
        assert_eq!(at.to_bits(), 1.0_f64.to_bits());
    }

    /// A line at `2^-23` to the plane is `2^-37` off it at its knot and crosses `2^-14` before, over
    /// six zones (t2 1251P): that is within the rounding of its place along the plane, at 16384, and
    /// it is not read at the knot for it. The same with that place taken off, and turned out of the
    /// axes by the triangle of 3, 4 and 5 (five times the size, every point exact), where the
    /// rounding of the one coordinate is the distance's too; drawn either way.
    #[test]
    fn a_shallow_crossing_is_not_moved_to_the_knot_beside_it() {
        let knots = [0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0];
        let (up, rise) = (scale_by_pow2(1.0, -37), scale_by_pow2(1.0, -16));
        let before = scale_by_pow2(1.0, -14);
        let slanted = Vec3::new(-0.6, 0.8, 0.0).normalized().unwrap();
        // turned at 12288: under 2^16, where every point is still a double
        for (turned, fars) in [(false, [0.0, 16384.0]), (true, [0.0, 12288.0])] {
            for far in fars {
                let place = |x: f64, y: f64| {
                    if turned {
                        [4.0 * x - 3.0 * y, 3.0 * x + 4.0 * y, 0.0]
                    } else {
                        [x, y, 0.0]
                    }
                };
                let t = if turned { slanted } else { UnitVec3::Y };
                let p = point(place(far, 0.0));
                let want = point(place(far - before, 0.0));
                let mut points =
                    [-3.0, -1.0, 1.0, 3.0].map(|i| place(far + 128.0 * i, up + i * rise));
                for back in [false, true] {
                    let rail = curve(2, &knots, &points);
                    let from = Walked {
                        at: if back { 2.0 } else { 0.0 },
                        back,
                    };
                    let (_, met) = crossing_at(&rail, p, t, 1e-5).unwrap();
                    let (start, first) = crossing_start(&rail, p, t, 1e-5).unwrap();
                    let (on, walked) = crossing_on(&rail, p, t, 1e-5, from).unwrap();
                    assert_eq!((start.back, on.back), (back, back));
                    for at in [met, first, walked] {
                        let off = at.distance(want);
                        assert!(off < 1e-8, "{far} {turned} {back}: {off:e}");
                    }
                    points.reverse();
                }
            }
        }
    }

    /// A line at `2^-26` to the plane, whose crossing lies `2^-15` from a knot, over three zones, by the
    /// plane's own offset, which is lost in the difference from 16384: the distance at the knot
    /// comes out as 0, and is not (t2 1255V). To either side of the knot and on it, and with the
    /// crossing in the middle of a span, where the offset is lost as well; drawn either way.
    #[test]
    fn a_distance_that_rounds_to_nothing_is_no_crossing() {
        let slanted = Vec3::new(1.0, -1.0, 0.0).normalized().unwrap();
        let (small, step) = (scale_by_pow2(1.0, -41), scale_by_pow2(1.0, -15));
        for shift in [0.0, 1024.0] {
            for side in [1.0, 0.0, -1.0] {
                let mut points = [-1.0, 0.0, 1.0].map(|i| {
                    let z = i * 2048.0 + shift;
                    [16384.0, 16384.0 - z * scale_by_pow2(1.0, -26), z]
                });
                let p = Point3::new(side * small, 0.0, 0.0);
                let want = Point3::new(16384.0, 16384.0 - side * small, side * step);
                for back in [false, true] {
                    // the distance grows with z
                    let rail = curve(1, &[0.0, 0.0, 1.0, 2.0, 2.0], &points);
                    let from = Walked {
                        at: if back { 2.0 } else { 0.0 },
                        back,
                    };
                    let (_, met) = crossing_at(&rail, p, slanted, 1e-5).unwrap();
                    let (start, first) = crossing_start(&rail, p, slanted, 1e-5).unwrap();
                    let (_, walked) = crossing_on(&rail, p, slanted, 1e-5, from).unwrap();
                    assert_eq!(start.back, back);
                    for at in [met, first, walked] {
                        let off = at.distance(want);
                        assert!(off < 1e-9, "{shift} {side} {back}: {off:e}");
                    }
                    points.reverse();
                }
            }
        }
    }

    /// A cubic that crosses a plane at its inflection, along the plane there: `x = c (u - a)^3`. No slope
    /// tells it, the sides do. At the middle of the span, where halving meets it, and off it; and one
    /// that only touches, `x = (u - a)^2`, is no crossing.
    #[test]
    fn a_rail_is_met_at_its_inflection() {
        let knots = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        for a in [0.5, 0.375, 0.3] {
            // the polar form of the cube, and of the square, at 0 0 0, 0 0 1, 0 1 1, 1 1 1
            let (l, h) = (-a, 1.0 - a);
            let cube = [l * l * l, l * l * h, l * h * h, h * h * h];
            let square = [
                l * l,
                (l * l + 2.0 * l * h) / 3.0,
                (h * h + 2.0 * l * h) / 3.0,
                h * h,
            ];
            let rail = |x: [f64; 4], back: bool| {
                let mut points = [0, 1, 2, 3].map(|i| [8.0 * x[i], 2.0 * i as f64, 0.0]);
                if back {
                    points.reverse();
                }
                curve(3, &knots, &points)
            };
            for back in [false, true] {
                let rails = (rail(cube, back), rail(square, back));
                let (_, at) = crossing_at(&rails.0, Point3::ORIGIN, UnitVec3::X, 1e-5).unwrap();
                let (from, on) =
                    crossing_start(&rails.0, Point3::ORIGIN, UnitVec3::X, 1e-5).unwrap();
                assert_eq!(from.back, back);
                for at in [at, on] {
                    // the points' own rounding, 1e-15 of 8 and more, moves the crossing by its cube root
                    let off = at.distance(Point3::new(0.0, 6.0 * a, 0.0));
                    let most = if a == 0.3 { 1e-4 } else { 1e-6 };
                    assert!(off < most, "{a} {back}: {off:e}");
                }
                let touch = crossing_at(&rails.1, Point3::ORIGIN, UnitVec3::X, 1e-5);
                assert!(touch.is_err(), "{a} {back}: {touch:?}");
            }
        }
    }

    /// The cubic `(2 s - 1)^3` with its even fellow (t2 1258B): the one zero, at a half, is a crossing
    /// from below, and the walk against it one from above; `(2 s - 1)^2` touches there.
    #[test]
    fn an_odd_root_crosses_and_an_even_one_touches() {
        let knots = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        for back in [false, true] {
            let rail = |y: [f64; 4]| {
                let mut points = [0, 1, 2, 3].map(|i| [i as f64, y[i], 0.0]);
                if back {
                    points.reverse();
                }
                curve(3, &knots, &points)
            };
            let from = Walked {
                at: if back { 1.0 } else { 0.0 },
                back,
            };
            let plane = (Point3::ORIGIN, UnitVec3::Y);
            let odd = rail([-1.0, 1.0, -1.0, 1.0]);
            let on = Point3::new(1.5, 0.0, 0.0);
            let (x, at) = crossing_at(&odd, plane.0, plane.1, 1e-5).unwrap();
            assert!(
                (x - 0.5).abs() < 1e-7 && at.distance(on) < 1e-6,
                "{x} {at:?}"
            );
            let (walked, at) = crossing_on(&odd, plane.0, plane.1, 1e-5, from).unwrap();
            assert!((walked.at - 0.5).abs() < 1e-7 && at.distance(on) < 1e-6);
            let (walked, _) = crossing_start(&odd, plane.0, plane.1, 1e-5).unwrap();
            assert_eq!(walked.back, back);
            // three times the square, whose coefficients are doubles
            let even = rail([3.0, -1.0, -1.0, 3.0]);
            let touches = Err(RailFault::Touches);
            assert_eq!(crossing_at(&even, plane.0, plane.1, 1e-5), touches);
            let walk = crossing_on(&even, plane.0, plane.1, 1e-5, from);
            assert_eq!(walk.map(|x| x.1), touches.map(|x| x.1));
        }
    }

    /// A rail that starts `2^-18` before a plane, on it by convention, dips and crosses it half way along
    /// (t2 1258B): the walk that is past the start meets the crossing where it is, by the
    /// rail's own start and not by one put on the plane, 0.143 short.
    #[test]
    fn a_rail_s_end_on_the_plane_moves_no_crossing_inside() {
        let h = scale_by_pow2(1.0, -18);
        let mut points = [[0.0, -h, 0.0], [5.0, -8.0 * h, 0.0], [10.0, 16.0 * h, 0.0]];
        let s = (7.0 + 80.0_f64.sqrt()) / 31.0;
        for back in [false, true] {
            let rail = curve(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0], &points);
            let from = |at: f64| Walked {
                at: if back { 1.0 - at } else { at },
                back,
            };
            let on = |at: f64| crossing_on(&rail, Point3::ORIGIN, UnitVec3::Y, 1e-5, from(at));
            let (_, at) = on(0.25).unwrap();
            assert!((at.x - 10.0 * s).abs() < 1e-9, "{back}: {at:?}");
            // from its start the first place on is the start
            assert_eq!(on(0.0).unwrap().1.x.to_bits(), 0.0_f64.to_bits());
            points.reverse();
        }
    }

    /// A rail drawn a little past the last plane ends on it, by convention; one that walks from beyond
    /// that end meets the crossing beside it.
    #[test]
    fn a_rail_drawn_past_its_plane_ends_on_it() {
        let e = scale_by_pow2(1.0, -18);
        let rail = polyline(&[[0.0, 0.0, 0.0], [8.0 + e, 1.0, 0.0]]);
        let p = Point3::new(8.0, 0.0, 0.0);
        let (x, _) = crossing_at(&rail, p, UnitVec3::X, 1e-5).unwrap();
        assert_eq!(x.to_bits(), 1.0_f64.to_bits());
        let from = Walked {
            at: 0.0,
            back: false,
        };
        let (on, _) = crossing_on(&rail, p, UnitVec3::X, 1e-5, from).unwrap();
        assert_eq!(on.at.to_bits(), 1.0_f64.to_bits());
        // the crossing is a place of its own, named for what it is
        let spans = rail.spans().unwrap();
        let Ok(Reading::Meets { places, .. }) = crossings(&spans, 0, (p, Vec3::X), 1e-5) else {
            panic!("no places");
        };
        let kinds: Vec<_> = places.iter().map(|x| (x.kind, x.past)).collect();
        assert_eq!(kinds, [(Kind::Crossing, Some(true)), (Kind::RailEnd, None)]);
    }

    /// A rail that starts within the resolution of a plane, leaves it where its weight falls, and crosses it
    /// a millimetre on (t2 1259Y): that crossing is a place of its own, though the distance times the
    /// weight never grows. The walk back from the far end stands on it, not on the start; drawn
    /// either way. With even weights the same distances stay by the plane, and the end stands for it.
    #[test]
    fn a_crossing_a_weighted_rail_leaves_the_plane_before_is_its_own() {
        let h = 9.0 * scale_by_pow2(1.0, -20);
        let sixteenth = 1.0 / 16.0;
        for turned in [false, true] {
            let rail = |y: [f64; 3], mut weights: Vec<f64>| {
                let mut points = [0, 1, 2].map(|i| [5.0 * i as f64, h * y[i], 0.0]);
                if turned {
                    points.reverse();
                    weights.reverse();
                }
                let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
                let c = NurbsCurve::new(knots, points.to_vec(), Some(weights)).unwrap();
                Rail::Nurbs(Arc::new(c))
            };
            // the walk that comes from the far end, and the one from the start
            let [far, near] = [false, true].map(|near| Walked {
                at: if near == turned { 1.0 } else { 0.0 },
                back: near == turned,
            });
            let plane = (Point3::ORIGIN, UnitVec3::Y);
            let on = |rail: &Rail, from| crossing_on(rail, plane.0, plane.1, 1e-5, from);
            let uneven = rail([1.0, 16.0, -48.0], vec![1.0, sixteenth, sixteenth]);
            let (_, at) = on(&uneven, far).unwrap();
            assert!((at.x - 20.0 / 19.0).abs() < 1e-9, "{turned}: {at:?}");
            assert_eq!(on(&uneven, near).unwrap().1.x.to_bits(), 0.0_f64.to_bits());
            let both = crossing_at(&uneven, plane.0, plane.1, 1e-5);
            assert_eq!(both, Err(RailFault::Twice));
            let even = rail([1.0, 1.0, -3.0], vec![1.0; 3]);
            for from in [far, near] {
                assert_eq!(on(&even, from).unwrap().1.x.to_bits(), 0.0_f64.to_bits());
            }
        }
    }

    /// The end of a run in the plane is named for that, not a crossing told by both its spans.
    #[test]
    fn a_run_s_end_is_no_crossing() {
        let rail = polyline(&[[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 1.0, 0.0]]);
        let spans = rail.spans().unwrap();
        let plane = (Point3::ORIGIN, Vec3::Y);
        assert!(matches!(
            crossings(&spans, 0, plane, 1e-5),
            Ok(Reading::Lies)
        ));
        let Ok(Reading::Meets { places, .. }) = crossings(&spans, 1, plane, 1e-5) else {
            panic!("no places");
        };
        assert_eq!(places, [Spot::new(0.0, Kind::RunEnd)]);
    }

    /// Weights `2^40` apart: the bound of the whole span's speed is finer than its parameter, and that
    /// about the place is not. A rail so long that neither is says so.
    #[test]
    fn a_crossing_is_bounded_only_where_its_parameter_tells_it() {
        let light = scale_by_pow2(1.0, -40);
        let read = |points: [[f64; 3]; 3], weights: Option<Vec<f64>>, x: f64| {
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let c = NurbsCurve::new(knots, points.to_vec(), weights).unwrap();
            let rail = Rail::Nurbs(Arc::new(c));
            let (spans, p) = (rail.spans().unwrap(), Point3::new(x, 0.0, 0.0));
            let whole = Pace::of(&spans[0], 1e-5).whole;
            let Ok(Reading::Meets { places, .. }) = crossings(&spans, 0, (p, Vec3::X), 1e-5) else {
                panic!("no places");
            };
            assert!(whole.is_none() && places.len() == 1, "{places:?}");
            places[0].kind
        };
        let short = [0.0, 1.0, 2.0].map(|x| [x, 0.0, 0.0]);
        let uneven = Some(vec![1.0, 1.0, light]);
        assert_eq!(read(short, uneven, 0.5), Kind::Crossing);
        let long = [0.0, 1e11, 2e11].map(|x| [x, 0.0, 0.0]);
        assert_eq!(read(long, None, 7e10), Kind::Unbounded);
    }

    /// A rail in a slanted plane but for the rounding of the plane's normal lies in it, and one that
    /// leaves it at a knot leaves it there: those roundings, read exactly, are no crossings.
    #[test]
    fn a_rail_in_a_slanted_plane_lies_in_it() {
        let t = Vec3::new(-0.6, 0.8, 0.0).normalized().unwrap();
        for far in [0.0, 1e4] {
            let on = |k: f64| [4.0 * (far + k), 3.0 * (far + k), 0.0];
            let rail = polyline(&[on(-1.0), on(1.0), [on(2.0)[0] - 3.0, on(2.0)[1] + 4.0, 0.0]]);
            let p = point(on(0.3));
            let Ok(Meeting::Several { meets, lies }) = meeting_at(&rail, p, t, 1e-5) else {
                panic!("{far}");
            };
            let at: Vec<_> = meets.iter().map(|m| (m.t, m.leaves)).collect();
            assert!(lies && at == [(0.0, None), (1.0, Some(true))], "{at:?}");
            assert_eq!(crossing_at(&rail, p, t, 1e-5), Err(RailFault::InPlane));
        }
    }

    /// Weights and inserted knots: a rail of degree 2 that steps like the polyline, each leg of one
    /// weight of its own, strays by the same.
    #[test]
    fn a_weighted_step_strays_as_far() {
        let d = scale_by_pow2(1.0, -18);
        for far in [0.0, 1e3] {
            let half = 4.0 + 0.5 * d;
            let points = vec![
                [0.0, far, 1.0],
                [2.0, far, 1.0],
                [4.0, far, 1.0],
                [half, far, 1.0 + 0.5 * d],
                [4.0 + d, far, 1.0 + d],
                [6.0, far, 1.0 + d],
                [7.0, far, 1.0 + d],
                [8.0, far, 1.0 + d],
            ];
            // the last leg has a knot of its own, run across smoothly
            let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.5, 3.0, 3.0, 3.0];
            let knots = KnotVector::new(2, knots).unwrap();
            let weights = vec![1.0, 0.75, 0.6, 0.6, 0.6, 0.7, 0.9, 1.0];
            let c = NurbsCurve::new(knots, points, Some(weights)).unwrap();
            let rail = Rail::Nurbs(Arc::new(c));
            let at = Walked {
                at: 1.0,
                back: false,
            };
            let plane = (Point3::new(4.0, far, 0.0), UnitVec3::X);
            let off = strays(&rail, at, plane, (1, 2)).unwrap();
            // over by the second leg's own bend up to the plane, bounded by its uneven weights
            assert!(off >= d - 1e-12 && off < d * 1.0001, "{far}: {off:e}");
        }
    }

    /// A knot a little before its station: what the rail does between is what the turn there
    /// moves it by, `2 d` for a slope of 2.
    #[test]
    fn a_corner_beside_its_station_strays_by_its_turn_over_the_distance() {
        let rail = polyline(&[[0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [2.0, 0.0, 3.0]]);
        let d = 4e-6;
        let at = Walked {
            at: 1.0 + d,
            back: false,
        };
        let plane = (Point3::new(1.0 + d, 0.0, 0.0), UnitVec3::X);
        let off = strays(&rail, at, plane, (1, 1)).unwrap();
        assert!((off - 2.0 * d).abs() < 1e-12, "{off:e}");
    }

    /// PF6917 (t2 1222zD): a rail that starts 5e-6 before the plane is taken to cross it at its
    /// end, and what that leaves out of the section's rate is in [`super::super::SectionMotion::unsure`]:
    /// rising by 1 a unit the line across is 5e-6 longer at the exact crossing; bending by
    /// `z = 1 + 100 (x + 5e-6)^2` the rail has turned by 1e-3 there. A bound for exact crossings
    /// is given by neither.
    #[test]
    fn a_rail_s_end_beside_the_plane_is_no_exact_crossing() {
        use super::super::{NearLine, RailFit, RailGuide, Rails};
        let e = 5e-6;
        let t = UnitVec3::X;
        let still = [(Vec3::X, 0.0), (Vec3::ZERO, 0.0)];
        let line = NearLine {
            off: 0.0,
            lean: 0.0,
            bend: 0.0,
            end: 1.0,
        };
        let straight = |start: f64| Rail::Line {
            from: point([start, 0.0, 1.0]),
            to: point([2.0, 0.0, 3.0]),
        };
        // the same curve whatever one size its weights have, drawn either way
        let bends = |weight: f64, back: bool| {
            let mut at = [[-e, 0.0, 1.0], [1.0 - e, 0.0, 1.0], [2.0 - e, 0.0, 401.0]];
            if back {
                at.reverse();
            }
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let c = NurbsCurve::new(knots, at.to_vec(), Some(vec![weight; 3]));
            Rail::Nurbs(Arc::new(c.unwrap()))
        };
        let light = scale_by_pow2(1.0, -300);
        for (rail, truth, snapped) in [
            (straight(0.0), 1.0, false),
            (straight(-e), 1.0 / (1.0 + e), true),
            (bends(1.0, false), 1e-3, true),
            (bends(light, false), 1e-3, true),
            (bends(1.0, true), 1e-3, true),
            (bends(light, true), 1e-3, true),
        ] {
            let rails = Rails::One(rail);
            let start = (Point3::ORIGIN, t);
            let guide = RailGuide::new(&rails, RailFit::Scale, start, 1e-5).unwrap();
            let [_, after] = guide.motions(start, [still; 2], guide.start(), &[]);
            let after = after.unwrap();
            let off = (after.grow - truth).abs();
            assert!(off <= after.unsure[1], "{off:e} {after:?}");
            assert!(
                after.unsure[1] < if snapped { 2e-2 } else { 1e-11 },
                "{after:?}"
            );
            let normal = Vec3::new(1.0, 1e-6, 0.0);
            assert_eq!(
                guide.crosses_one_way(normal, 1.0, line),
                !snapped,
                "{after:?}"
            );
        }
    }
}
