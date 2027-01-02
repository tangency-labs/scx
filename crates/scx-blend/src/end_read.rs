// Written for solidcorex. Apache-2.0.
//! Whether an edge's two faces are tangent at one of its ends (row PF7170), by the normals the
//! faces have there as the edge runs into the end.
//!
//! Away from a pole that is each surface's normal at the end. At a pole a surface has no normal
//! of its own, and what its partials give there is their rounding: a net whose pole is stored as
//! a row of points a rounding apart gives any direction at all. What it has is a limit along the
//! line the edge comes in on, and that is read: a net's by [`NurbsSurface::pole_normal`], which
//! encloses the first term of `S_u x S_v` along that line that does not vanish, a revolution's by
//! the same first term in closed form. The line is the one the edge's own pcurve ends on.
//!
//! A net may be creased along a knot, and its limits to the two sides of one are two. The edge's is
//! the one of the piece its pcurve is proved to come in from, and of an edge proved to run along the
//! crease, the piece its face lies on ([`Leg::run`]). Where neither is proved, both are read, and if
//! they differ the end is not.
//!
//! **What counts as a pole.** A round of size `r` between faces that open by the sine `s` is `r s`
//! wide, so the caller's `within`, its tolerance over `r`, is the opening whose section is no wider
//! than the tolerance, in mm. A net whose side is one point to that tolerance, taken as one point,
//! moves by no more than the section may, so its side is read as a pole.
//!
//! **What is proved.** Each normal carries a bound ([`End::held`] where both do and the opening is
//! clear of `within` by them). A pole of higher order, a surface with no normal and no pole line,
//! and a point with no foot leave the end unread: nothing here guesses at it.
//!
//! **A face that closes to a point** ([`toward`]) is asked more strictly: the first term of a net's normal
//! counts however small it is, unless it leads over no more than the rounding of the net's numbers and a
//! small part of the tolerance; and where it leads over more than that, but less than the tolerance or that
//! rounding, and the next one says otherwise, nothing is read.
//!
//! [`NurbsSurface::pole_normal`]: scx_nurbs_surface::NurbsSurface::pole_normal

use scx_brep::{Brep, EdgeId, FaceId, Use, UseGeom};
use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::{dot_error, gamma, unit_error, unit_error_of};
use scx_num::domain::ParamDomain;
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::closure::{Tol, closes, ends_within};
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis, PoleNormal};
use scx_surface::Surface;

use crate::TraceError;
use crate::chain::{curve_of, read};
use one_side::one_side;

mod one_side;

/// An edge's end, as its faces' normals there give it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct End {
    /// Whether the faces are tangent there, to the sine asked.
    pub(crate) tangent: bool,
    /// Whether that is proved: by the bounds of both normals.
    pub(crate) held: bool,
}

/// The end of `e` at its parameter `t`: whether each face's direction into it lies in the other's
/// tangent plane to the sine `within`, and the two run on into each other. `tol` is the length two
/// points may be apart and be one, `within` the same over the round's size (module docs).
///
/// # Errors
///
/// A spent budget or a stop. An end that does not read is not tangent and not held; an edge
/// without two faces is not tangent, and that is held.
pub(crate) fn end(
    body: &Brep,
    e: EdgeId,
    t: f64,
    (tol, within): (f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<End, TraceError> {
    let unread = End {
        tangent: false,
        held: false,
    };
    let plain = match read(body, e, t, budget, stop) {
        Ok(r) => Some(r),
        Err(x @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(x),
        Err(TraceError::NotTwoFaces { .. }) => {
            return Ok(End {
                held: true,
                ..unread
            });
        }
        Err(_) => None,
    };
    let Some(edge) = body.edge(e) else {
        return Ok(unread);
    };
    let (curve, [t0, t1]) = curve_of(body, e)?;
    let jet = curve.jet::<1>(t, inside(t, t0, t1));
    let Some(run) = jet.d[0].normalized().map(UnitVec3::as_vec) else {
        return Ok(unread);
    };
    let mut sides = Vec::with_capacity(2);
    for (k, u) in edge.uses().enumerate() {
        let from = plain.and_then(|r| {
            let of = |k: usize| Some((*r.faces.get(k)?, *r.uv.get(k)?, *r.n.get(k)?));
            of(k)
        });
        let (UseGeom::Pcurve { curve, interval }, face) = (u.geom(), u.face()) else {
            return Ok(unread);
        };
        let leg = Leg::of(curve, *interval, t, u.sense());
        budget.charge(1)?;
        let own = from.filter(|&(f, ..)| f == face.id());
        let Some((n, error)) = normal(face.surface(), &leg, (jet.point, tol, within), own) else {
            return Ok(unread);
        };
        let run = if u.sense() == Sense::Forward {
            run
        } else {
            -run
        };
        let Some(b) = n.cross(run).normalized() else {
            return Ok(unread);
        };
        // the product with the edge's direction turns the normal's error with it, and is made unit
        sides.push((n, b.as_vec(), error, 2.0 * error + unit_error()));
    }
    let &[(n0, b0, e0, d0), (n1, b1, e1, d1)] = sides.as_slice() else {
        return Ok(unread);
    };
    let (s0, s1) = (b1.dot(n0).abs(), b0.dot(n1).abs());
    let (r0, r1) = (dot_error(d1, e0), dot_error(d0, e1));
    let (on, turn) = (b0.dot(b1), dot_error(d0, d1));
    let tangent = s0 <= within && s1 <= within && on <= 0.0;
    let held = if tangent {
        s0 + r0 <= within && s1 + r1 <= within && on + turn <= 0.0
    } else {
        s0 - r0 > within || s1 - r1 > within || on - turn > 0.0
    };
    Ok(End { tangent, held })
}

/// The side of `t`, an end of `lo..hi`, that is inside: an edge's end may be a knot its curve turns at.
fn inside(t: f64, lo: f64, hi: f64) -> Approach {
    // by its distances to the two: the middle of an interval an ulp or two long rounds to an end
    if t - lo <= hi - t {
        Approach::Above
    } else {
        Approach::Below
    }
}

/// The unit normal of `u`'s face, along `S_u x S_v`, that its edge comes in to at its end `t`, the point
/// `p`, and a bound on its error: at a pole the limit along the edge's own line ([`normal`]). A side of a
/// net that is one point to `tol` but not to its rounding is read both as a point and as it is stored,
/// and the two have to agree. `None` where the normal is not read or not bounded. A net's control points
/// are paid for before they are looked at.
///
/// # Errors
///
/// A spent budget or a stop.
pub(crate) fn toward(
    u: Use<'_>,
    t: f64,
    p: Point3,
    (tol, within): (f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Vec3, f64)>, TraceError> {
    let UseGeom::Pcurve { curve, interval } = u.geom() else {
        return Ok(None);
    };
    let (s, leg) = (u.face().surface(), Leg::of(curve, *interval, t, u.sense()));
    let Some(net) = net_of(s) else {
        let own = s.normal(leg.at, [Approach::Above; 2]);
        let own = own.map(|n| (u.face().id(), leg.at, n.as_vec()));
        return Ok(normal(s, &leg, (p, tol, within), own));
    };
    let mut size = 0.0_f64;
    for points in net.points().points().chunks(256) {
        stop.check().map_err(|_| TraceError::Stopped)?;
        budget.charge(points.len() as u64)?;
        size = points.iter().flatten().fold(size, |m, x| m.max(x.abs()));
    }
    Ok(net_toward(net, &leg, (tol, within), STORED * size))
}

/// The rounding of a net's own numbers, over the largest of them: a pole written by a few products and
/// sums is off by some units in the last place, and a term of the normal that leads over no more than
/// this is not told from nothing.
const STORED: f64 = 1024.0 * f64::EPSILON;

/// The most of the tolerance that rounding may make nothing of ([`leading`]): far from the origin the
/// rounding of one coordinate says nothing of a length that is resolved along another.
const CEILING: f64 = 1.0 / 1024.0;

/// [`toward`] on a net whose numbers are stored to `rounding`.
fn net_toward(
    net: &NurbsSurface<3>,
    leg: &Leg<'_>,
    (tol, within): (f64, f64),
    rounding: f64,
) -> Option<(Vec3, f64)> {
    let read = |reach| net_normal_to(net, leg, (tol, reach, within), Some(rounding), None);
    let (n, error) = read(tol)?;
    let on = net.on_range(leg.at.to_array(), leg.into);
    let on = net.domain().clamp_point(Point2::new(on[0], on[1]));
    let closed = |reach: f64| net.collapse(on.to_array(), reach).ok();
    if closed(tol)? == closed(0.0)? {
        return Some((n, error));
    }
    let (stored, held) = read(0.0)?;
    let apart = (n - stored).length() + held;
    (apart <= within).then(|| (n, error.max(apart)))
}

/// The net `s` is, a sweep's or another definition's exact one included.
fn net_of(s: &Surface) -> Option<&NurbsSurface<3>> {
    match s {
        Surface::Nurbs(n) => Some(&**n),
        Surface::Procedural(q) => q.exact_net(),
        _ => None,
    }
}

/// How an edge's pcurve leaves its end.
#[derive(Debug, Clone, Copy)]
struct Leg<'a> {
    curve: &'a Curve2,
    /// The curve's parameter at the end.
    from: f64,
    /// Its parameter at the edge's other end.
    to: f64,
    /// Where it ends.
    at: Point2,
    /// Its unit direction there, into the edge.
    into: [f64; 2],
    /// 1 where the face lies on the left of the way into the edge, -1 on the right.
    left: f64,
}

/// How a pcurve stands to a line of its net that it ends on.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Run {
    /// It leaves the line to the side of this sign.
    Leaves(f64),
    /// It runs along the line, its face to the side of this sign.
    Along(f64),
}

impl<'a> Leg<'a> {
    /// The leg at the end `t` of the use whose pcurve is `curve` over `interval`, run along `sense`.
    fn of(curve: &'a Curve2, interval: Extent1d, t: f64, sense: Sense) -> Self {
        let side = inside(t, interval.min(), interval.max());
        let way = if side == Approach::Above { 1.0 } else { -1.0 };
        let into = curve
            .tangent_dir(t, side)
            .map_or([0.0; 2], |d| [way * d.x, way * d.y]);
        Leg {
            curve,
            from: t,
            to: if way > 0.0 {
                interval.max()
            } else {
                interval.min()
            },
            at: curve.point(t),
            into,
            // a use runs with its face on the left
            left: if (sense == Sense::Forward) == (way > 0.0) {
                1.0
            } else {
                -1.0
            },
        }
    }

    /// How the pcurve leaves the line of `net` at `x` along `axis`, the knot `on` is met at, which is its
    /// end taken into the net's domain. `None` where neither is proved, or a point does not read.
    ///
    /// - **Leaves**: a stretch from the end goes past the line to one side only, with no rounding
    ///   allowed the other way ([`one_side`]), and its far end stands off the line's point beside it by
    ///   more than `tol`. The stretch is the whole edge, or a half of the last one tried: a pcurve
    ///   may come back to the line, or cross it, further on.
    /// - **Along**: its piece at the end holds the line's parameter exactly ([`Curve2::held_at`]); or, by
    ///   convention, the whole edge lies within `tol` of the line, by the enclosures of the pcurve and of
    ///   the net's partial across the line, whichever side of it that is on. The face is then to one side of
    ///   the way the edge runs.
    ///
    /// No single point decides it: a middle back on the line, or one that rounds to an end, is no evidence.
    /// perf: a stretch costs its coefficients' signs, an enclosure and two points. The first
    /// decides an edge that stays on its side; one with no answer is halved 52 times.
    #[allow(clippy::float_cmp)] // a domain's end is met at itself; a half is the stretch's own end or not
    fn run(
        &self,
        net: &NurbsSurface<3>,
        axis: ParamAxis,
        (x, on): (f64, Point2),
        tol: f64,
    ) -> Option<Run> {
        let k = usize::from(axis == ParamAxis::V);
        let of = |p: [f64; 2]| if k == 0 { (p[0], p[1]) } else { (p[1], p[0]) };
        let uv = |a: f64, c: f64| if k == 0 { [a, c] } else { [c, a] };
        let ((on, on_across), (at, at_across)) = (of(on.to_array()), of(self.at.to_array()));
        // onto the net's own copy of its domain, where it is closed
        let shift = [on - at, on_across - at_across];
        let point = |a: f64, c: f64| {
            let q = net.on_range(uv(a, c), [0.0; 2]);
            let q = net.domain().clamp_point(Point2::new(q[0], q[1]));
            let p = net.point(q.to_array(), [Approach::Above; 2]).ok()?;
            Some(Point3::from_array(p))
        };
        let gap = |p: Point3, q: Point3| (p - q).length();
        // the pcurve over the stretch to `to`: off the line, and across
        let over = |to: f64| {
            let b = self
                .curve
                .enclose_over(self.from.min(to), self.from.max(to));
            let (a, c) = if k == 0 { (b.x, b.y) } else { (b.y, b.x) };
            [
                a + Ivl::from(shift[0]) - Ivl::from(x),
                c + Ivl::from(shift[1]),
            ]
        };
        let domain = net.knot_vector(axis).domain();
        let (lo, hi) = (domain.min(), domain.max());
        // the two ends of a closed net are one line: the copy of it the pcurve ends on
        let x = if (x == lo || x == hi) && net.period(axis).is_some() {
            if on - lo <= hi - on { lo } else { hi }
        } else {
            x
        };
        // the line on the copy of a closed net the pcurve runs on, exactly
        let line = match net.period(axis) {
            Some(period) => {
                let turns = ((at - on) / period).round();
                Expansion::of(x).add(&Expansion::of(turns).mul(&Expansion::of(period)))
            }
            None => Expansion::of(x),
        };
        // the left of an edge that runs up v along a line of u is its lower u, and of one that runs up u
        // along a line of v its upper v
        let left = if k == 0 { -self.left } else { self.left };
        let inward = if self.to > self.from {
            Approach::Above
        } else {
            Approach::Below
        };
        let [held_u, held_v] = self.curve.held_at(self.from, inward);
        let held = if k == 0 { held_u } else { held_v };
        if held.is_some_and(|h| Expansion::of(h).sub(&line).sign() == 0) {
            return Some(Run::Along(left * of(self.into).1));
        }
        let mut to = self.to;
        loop {
            let [off, across] = over(to);
            if !(off.is_finite() && across.is_finite()) {
                return None;
            }
            let (a, c) = of(self.curve.point(to).to_array());
            let far = [a + shift[0], c + shift[1]];
            let (there, beside) = (point(far[0], far[1])?, point(x, far[1])?);
            if gap(there, beside) > tol {
                if let Some(side) = one_side(self.curve, k, &line, [self.from, to]) {
                    return Some(Run::Leaves(side));
                }
            } else if to == self.to && within(net, axis, x, [off, across], tol) {
                return Some(Run::Along(left * (far[1] - on_across)));
            }
            let half = self.from + 0.5 * (to - self.from);
            // a stretch no longer than a rounding of the edge says nothing of it
            let least = f64::EPSILON * (self.to - self.from).abs();
            if half == self.from || half == to || (half - self.from).abs() < least {
                return None;
            }
            to = half;
        }
    }
}

/// Whether every point of `net` whose parameter along `axis` is `x` and a part of `off`, and the other
/// in `across`, is within `tol` of the point beside it at `x`.
#[allow(clippy::float_cmp)] // a domain's end is met at itself
fn within(
    net: &NurbsSurface<3>,
    axis: ParamAxis,
    x: f64,
    [off, across]: [Ivl; 2],
    tol: f64,
) -> bool {
    let ranges = |axis: ParamAxis| {
        let d = net.knot_vector(axis).domain();
        (d.min(), d.max())
    };
    let ((lo, hi), (least, most)) = (
        ranges(axis),
        ranges(match axis {
            ParamAxis::U => ParamAxis::V,
            ParamAxis::V => ParamAxis::U,
        }),
    );
    let across = if least <= across.lo && across.hi <= most {
        across
    } else {
        // past its ends a closed net starts again
        Ivl::new(least, most)
    };
    // the two ends of a closed net are one line
    let (above, below) = if (x == lo || x == hi) && net.period(axis).is_some() {
        (lo, hi)
    } else {
        (x, x)
    };
    let strips = [
        (off.hi, Ivl::new(above, (above + off.hi.max(0.0)).min(hi))),
        (-off.lo, Ivl::new((below + off.lo.min(0.0)).max(lo), below)),
    ];
    strips.into_iter().all(|(wide, strip)| {
        if wide <= 0.0 {
            return true;
        }
        let (uv, order) = match axis {
            ParamAxis::U => ([strip, across], (1, 0)),
            ParamAxis::V => ([across, strip], (0, 1)),
        };
        let Ok(jet) = net.partials_over::<1>(uv, 0, About::Middle) else {
            return false;
        };
        jet.get(order.0, order.1).is_some_and(|d| {
            let fast = d.iter().map(|c| c.mag() * c.mag()).sum::<f64>().sqrt();
            fast * wide * (1.0 + gamma(8)) <= tol
        })
    })
}

/// The unit normal of `s` that an edge ending at the point `p` comes in to, along `S_u x S_v`, and
/// a bound on its error; its pcurve ends as `leg` says. `own` is what the
/// surface reads at the foot of `p` ([`read`]), which stands where that is no pole. `None` where
/// the normal is not read, or a net's is not bounded.
fn normal(
    s: &Surface,
    leg: &Leg<'_>,
    (p, tol, within): (Point3, f64, f64),
    own: Option<(FaceId, Point2, Vec3)>,
) -> Option<(Vec3, f64)> {
    if let Some(net) = net_of(s) {
        return net_normal(net, leg, (tol, within), own.map(|(_, foot, _)| foot));
    }
    let pole = s
        .pole_lines()
        .into_iter()
        .flatten()
        .find(|q| (q.point - p).length() <= tol);
    match (s, pole) {
        // a horn torus's pole: its formula's normal is one factor times a unit vector that does not
        // vanish with it, so the pcurve's own station has the limit
        (Surface::Torus(k), Some(q)) => {
            Some((k.normal(Point2::new(leg.at.x, q.v)).as_vec(), unit_error()))
        }
        // `S_u = 0` along the pole's line, so past it `S_u x S_v` is the step across times
        // `S_uv x S_v`. A sphere's normal is its own there
        (Surface::Cone(_) | Surface::Procedural(_), Some(q)) => {
            let up = match s.domain().v {
                ParamDomain::AtLeast { .. } => true,
                ParamDomain::Bounded(v) => q.v - v.min() <= v.max() - q.v,
                _ => false,
            };
            let (side, way) = if up {
                (Approach::Above, 1.0)
            } else {
                (Approach::Below, -1.0)
            };
            let j = s.jet::<2>(Point2::new(leg.at.x, q.v), [Approach::Above, side]);
            let (suv, sv) = (j.get(1, 1)?, j.get(0, 1)?);
            let n = suv.cross(sv) * way;
            let error = unit_error_of(gamma(64) * suv.length() * sv.length(), n.length());
            Some((n.normalized()?.as_vec(), 2.0 * error))
        }
        _ => own.map(|(_, _, n)| (n, unit_error())),
    }
}

/// The parameter a net is read at along one axis, with the way into the net from it (1 or -1): two
/// of them where the pcurve does not say which side of a knot it comes from.
type Sides = [Option<(f64, f64)>; 2];

/// The [`Sides`] of `net` along `axis` at `x`, which may stand `off` from the edge's own parameter,
/// for a pcurve that leaves along `into` and stands to the knot's line as `run` says ([`Leg::run`]).
/// `row`: the net is one point along the other axis here, so its normal turns over from one side to
/// the other, and a face to one side of a run says nothing.
#[allow(clippy::float_cmp)] // a knot, an end of the range among them, is met at the knot itself
fn sides(
    (net, axis): (&NurbsSurface<3>, ParamAxis),
    (x, off): (f64, f64),
    into: f64,
    row: bool,
    run: impl FnOnce(f64) -> Option<Run>,
) -> Sides {
    let vector = net.knot_vector(axis);
    let (lo, hi) = (vector.domain().min(), vector.domain().max());
    // a parameter its own distance or the range's rounding from a knot is on it
    let near = off + gamma(8) * lo.abs().max(hi.abs());
    let at = |x: f64| vector.knots().partition_point(|&k| k < x);
    let close = vector.knots().get(at(x - near)..at((x + near).next_up()));
    if close.is_some_and(|w| w.first() != w.last()) {
        // two knots as near: which piece the end is on is not known
        return [None, None];
    }
    let i = vector.knots().partition_point(|&k| k < x);
    let knot = [i.checked_sub(1), Some(i)]
        .into_iter()
        .filter_map(|i| vector.knots().get(i?).copied())
        .filter(|k| (lo..=hi).contains(k) && (k - x).abs() <= near)
        .min_by(|a, b| (a - x).abs().total_cmp(&(b - x).abs()));
    let x = knot.unwrap_or(x);
    let (end, closed) = (x == lo || x == hi, net.period(axis).is_some());
    // the two ends of a closed net are one knot
    let (above, below) = if end && closed { (lo, hi) } else { (x, x) };
    if end && !closed {
        return [Some((x, if x == lo { 1.0 } else { -1.0 })), None];
    }
    let to = |way: f64| (if way > 0.0 { above } else { below }, way);
    let sharp = end || row || vector.multiplicity(x) >= vector.degree();
    if !sharp {
        // the normal, at a pole its first term, takes one partial across the knot, and that is one
        return [Some(to(if into < 0.0 { -1.0 } else { 1.0 })), None];
    }
    let way = match run(x) {
        Some(Run::Leaves(way)) => way,
        Some(Run::Along(face)) if !row => face,
        _ => 0.0,
    };
    if way == 0.0 {
        [Some(to(1.0)), Some(to(-1.0))]
    } else {
        [Some(to(way.signum())), None]
    }
}

/// The place on the edge's own side of a net's seam of a point whose `foot` was found on the other
/// (row PF8248): the ends the net closes on across `axis` are one line in space, a period stated or
/// not, and a foot on one of them is on the other as well. `None`, and the foot stands, unless
///
/// - the net is proved to close there to `tol` along the whole side, and is no strip as narrow,
/// - the foot is on the one end to the range's rounding, and the pcurve's station `on` nearer the
///   other, and
/// - from `on` to that place, along both parameters, the net moves by no more than `tol`.
///
/// The place is on the seam itself, so how far `on` is from it stays the reading's doubt ([`sides`]).
fn seam_foot(net: &NurbsSurface<3>, foot: Point2, on: Point2, tol: f64) -> Option<Point2> {
    let across = |foot: f64, on: f64, axis: ParamAxis| {
        let d = net.knot_vector(axis).domain();
        let (lo, hi) = (d.min(), d.max());
        let rounding = gamma(8) * lo.abs().max(hi.abs());
        let to = if foot - lo <= rounding && hi - on < on - lo {
            hi
        } else if hi - foot <= rounding && on - lo < hi - on {
            lo
        } else {
            return None;
        };
        let shut = ends_within(net, axis, tol) && closes(net, axis, Tol::Within(tol));
        (net.period(axis).is_none() && shut).then_some(to)
    };
    let (u, v) = (
        across(foot.x, on.x, ParamAxis::U),
        across(foot.y, on.y, ParamAxis::V),
    );
    if u.is_none() && v.is_none() {
        return None;
    }
    let place = Point2::new(u.unwrap_or(foot.x), v.unwrap_or(foot.y));
    let way = |a: f64, b: f64| Ivl::new(a.min(b), a.max(b));
    let step = |a: f64, b: f64| {
        let d = Ivl::from(b) - Ivl::from(a);
        Ivl::new(d.lo.min(0.0), d.hi.max(0.0))
    };
    let (us, vs) = (way(on.x, place.x), way(on.y, place.y));
    let near = within(net, ParamAxis::U, on.x, [step(on.x, place.x), vs], tol)
        && within(net, ParamAxis::V, on.y, [step(on.y, place.y), us], tol);
    near.then_some(place)
}

/// [`normal`] on a net: at the foot `own`, or where the net's side there is one point to `tol`, at
/// the pcurve's own station on that side, straight into the net. Where more than one limit may be
/// the edge's ([`sides`]) they are one to the sine `within`, and the bound covers them all.
fn net_normal(
    net: &NurbsSurface<3>,
    leg: &Leg<'_>,
    (tol, within): (f64, f64),
    own: Option<Point2>,
) -> Option<(Vec3, f64)> {
    net_normal_to(net, leg, (tol, tol, within), None, own)
}

/// The term of a net's normal that leads beside a pole, of those `from` reads from an order on: the last
/// one before which every other leads over no more than `rounding`, a length the net's own numbers don't
/// tell from nothing, and no more than [`CEILING`] of `tol`. `None` where there is none, and where a later
/// term says otherwise than it to the sine `within` and takes over within `tol` of the pole, or within
/// `rounding`, or at a length that is not bounded: what the face does past the point is then not what it
/// does at it, or the term that leads may be rounding.
fn leading(
    from: impl Fn(usize) -> scx_nurbs_surface::Result<PoleNormal>,
    (tol, rounding, within): (f64, f64, f64),
) -> Option<PoleNormal> {
    let mut lead: Option<PoleNormal> = None;
    let mut later = Vec::new();
    let mut next = 0;
    let (nothing, near) = (rounding.min(CEILING * tol), rounding.max(tol));
    // at most a term of each order the net is read to
    while let Ok(read) = from(next) {
        next = read.order + 1;
        if read.passed <= nothing {
            lead = Some(read);
            later.clear();
        } else if read.passed <= near || !read.passed.is_finite() {
            later.push(read);
        }
    }
    let lead = lead?;
    let n = Vec3::from_array(lead.normal);
    later
        .iter()
        .all(|x| (Vec3::from_array(x.normal) - n).length() + x.error + lead.error <= within)
        .then_some(lead)
}

/// [`net_normal`], a side of the net taken as one point where it is one to `reach`. With `rounding`, the
/// length its numbers are stored to, a pole's normal is that of the term that leads there ([`leading`]);
/// without, that of the first one certified not to vanish.
fn net_normal_to(
    net: &NurbsSurface<3>,
    leg: &Leg<'_>,
    (tol, reach, within): (f64, f64, f64),
    rounding: Option<f64>,
    own: Option<Point2>,
) -> Option<(Vec3, f64)> {
    let on = net.on_range(leg.at.to_array(), leg.into);
    let on = net.domain().clamp_point(Point2::new(on[0], on[1]));
    let collapse = net.collapse(on.to_array(), reach).ok()?;
    let (along_u, along_v) = (collapse.along(ParamAxis::U), collapse.along(ParamAxis::V));
    let off = |a: f64, b: f64, axis: ParamAxis| {
        let d = (a - b).abs();
        net.period(axis).map_or(d, |p| d.min((p - d).abs()))
    };
    // the foot is the point's own; a pcurve is within a fit of it
    let foot = match own {
        Some(foot) if !(along_u || along_v) => {
            let foot = net.domain().clamp_point(foot);
            seam_foot(net, foot, on, tol).unwrap_or(foot)
        }
        _ => on,
    };
    let us = sides(
        (net, ParamAxis::U),
        (foot.x, off(foot.x, on.x, ParamAxis::U)),
        leg.into[0],
        along_v,
        |x| leg.run(net, ParamAxis::U, (x, on), tol),
    );
    let vs = sides(
        (net, ParamAxis::V),
        (foot.y, off(foot.y, on.y, ParamAxis::V)),
        leg.into[1],
        along_u,
        |y| leg.run(net, ParamAxis::V, (y, on), tol),
    );
    let side = |way: f64| {
        if way < 0.0 {
            Approach::Below
        } else {
            Approach::Above
        }
    };
    let mut found: Option<(Vec3, f64)> = None;
    for (u, a) in us.into_iter().flatten() {
        for (v, b) in vs.into_iter().flatten() {
            let mut take = |dir: [f64; 2]| {
                let from = |k| net.pole_normal_from([u, v], [side(a), side(b)], dir, reach, k);
                let read = match rounding {
                    None => from(0).ok()?,
                    Some(rounding) => leading(from, (tol, rounding, within))?,
                };
                let n = Vec3::from_array(read.normal);
                let (first, error) = match found {
                    Some((first, held)) => {
                        let gap = (n - first).length();
                        if gap > held + read.error + within {
                            return None;
                        }
                        (first, held.max(gap + read.error))
                    }
                    None => (n, read.error),
                };
                error.is_finite().then(|| found = Some((first, error)))?;
                Some(read.order)
            };
            let own = [a * leg.into[0].abs(), b * leg.into[1].abs()];
            if !(along_u || along_v) {
                // a direction is asked for even where the normal does not turn on it
                take(if own == [0.0; 2] { [a, b] } else { own })?;
                continue;
            }
            // the first term is the same along every line into the net; a later one turns with the
            // line, and is the edge's only where it does not
            let straight = if along_u { [0.0, b] } else { [a, 0.0] };
            if take(straight)? > 1 {
                take(own)?;
            }
        }
    }
    found
}

#[cfg(test)]
mod tests;
