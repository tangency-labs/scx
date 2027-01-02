// Written for solidcorex. Apache-2.0.
//! Whether one curve stays within a distance of another over an interval of each, proved:
//! the two curves are enclosed as defined, rounding included, and never sampled (research
//! 88 PT43). It is ported from the pin's `curve/proximity.rs`.
//!
//! | here | what it answers |
//! |---|---|
//! | [`Curve::proved_near`] | every point of this curve within a radius of the other |
//! | [`Curve::proved_together`] | both ways |
//! | [`Curve::proved_along`] | both within a radius along a path pairing their points |
//! | [`Curve::proved_overlap`] | where two curves run together, and whether the run is proved both ways |
//! | [`Curve::proved_disjoint`] | the two curves share no point (their boxes separate) |
//! | [`Curve::proved_apart`] | the two curves are at least a gap apart (their boxes are) |
//! | [`Curve::tangent_cone`] | a cone that holds every tangent over a piece |
//! | [`Curve::piece_tube`] | a segment and a radius that hold a piece |
//! | [`Curve::crossing_reach`], [`Curve::stray_from_line`] | how far a crossing can move, and how far an edge strays from its tangent there |
//!
//! **A tube.** Every point of a piece of a curve lies within `rho` of the segment between
//! its chord's ends. A piece is cut where its kind has a break (a NURBS curve's knots, a
//! circle or an ellipse every quarter turn). Within a break, the piece lies in the convex
//! hull of its Bezier control points, each enclosed in [`Ivl`]. Those points are:
//!
//! - **NURBS curve:** the blossoms of crate `hull`.
//! - **Line:** its two ends.
//! - **Circle or ellipse:** the exact rational quadratic over `[x, y]`. Its middle point is
//!   `centre + (C(m) - centre) / cos h`, where `m` is the middle parameter and `h` half the
//!   sweep.
//! - **Hyperbola:** the same with `cosh h`.
//! - **Parabola:** the middle point is `2 C(m) - (C(x) + C(y)) / 2`.
//!
//! The distance to a segment is convex, so `rho` is the largest distance of any of those
//! points from the chord, plus their rounding. The converse also holds: the piece is a
//! continuous path between the chord's ends, so its projection covers the chord. Every
//! point of the chord therefore lies within `rho` of the piece.
//!
//! **The bound.** A piece of `A` lies within
//! `rho_A + max(d(a_0, S_B), d(a_1, S_B)) + rho_B` of `B`, where `S_B` is the chord of a
//! piece of `B`. Any piece of `B` inside its interval gives a true bound. The feet of the
//! piece's ends on `B` only choose which piece to try.
//!
//! **The search.** `A`'s interval is cut at its breaks. A piece whose bound exceeds the
//! radius is halved, at most [`DEPTH`] times and [`MAX_PIECES`] pieces in all. Past those
//! limits nothing is proved.
//!
//! **A paired path** (the pin's `curves_stay_within`). Between two pairs of parameters, the
//! path runs piecewise straight in both parameters, monotone in each. Along a piece, the gap
//! `D(s) = A(ta(s)) - B(tb(s))`, `s` in `[0, 1]`, has `D' = A' da - B' db`, enclosed from
//! the curves' derivative hulls over the piece's stretches ([`Curve::enclose_derivs_over`]).
//! The gap is then at most the mean of its bounds at the two ends plus half of `|D'|`'s
//! bound (a tent). Where both curves are C1 over their stretches, it is also at most the
//! larger end bound plus an eighth of `|D''|`'s, `D'' = A'' da^2 - B'' db^2` (the chord's
//! error, by the Green's function of the interval). A piece neither bound proves is halved
//! at its path fraction: this curve at that fraction of its stretch, the other at the foot
//! of that point on the piece's stretch of it, which only steers the path. The gap at a
//! node is enclosed from the two points in [`Ivl`]. The pin bounded `|A'| |da| + |B'| |db|`
//! and `|A''| da^2 + |B''| db^2` from separate speed and acceleration bounds. The
//! difference is tighter: two pieces of one curve paired point for point have a gap of
//! nought and its derivatives' enclosures shrink with the piece.
//!
//! **A seam, a run and a loop** are as in the pin's module docs. Where the other curve is
//! closed within the radius, the piece of it between two feet may run either way round its
//! seam, and the least of those bounds is kept. A run is bounded by those ends of the
//! curves that lie within the radius of the other curve. When the run's two ends are one
//! point, the middle of the run tells whether it is a loop.
//!
//! Deviations from the pin:
//!
//! - **Conic hulls.** A conic takes its own exact rational quadratic, where the pin used its
//!   rational B-spline twin. scx keeps no twin; the hull is the same kind of hull, and
//!   tighter.
//! - **Every kind.** All of [`Curve`]'s kinds have a hull, so there is no
//!   `can_be_proved`.
//! - **Multiple knots.** A NURBS curve's full-multiplicity interior knot cannot occur here:
//!   `NurbsCurve::new` refuses a discontinuous curve. The pin's `spline_piece_connected`
//!   check is therefore not needed.
//! - **Point drops.** A drop is [`Curve::invert_within`] under the caller's [`Budget`] and
//!   [`Stop`], where the pin used the kernel's point drop and its cancellation.
//! - **Boxes.** [`Curve::proved_disjoint`]'s boxes are [`Curve::enclose_over`], where the
//!   pin used `native_piece_box`. Where they overlap, [`Curve::proved_apart`] also tries the
//!   hulls along a direction (`hulls_apart`, from the pin's `blend_corner::on_face::apart`).

use std::cell::OnceCell;
use std::f64::consts::{FRAC_PI_2, PI};
use std::rc::Rc;
use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::certified::{above, gamma};
use scx_num::domain::ParamDomain;
use scx_num::eft::two_sum;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::interval::{Ivl, round_down, round_up};
use scx_num::trig::Trig;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::circle_deviation::{RefCircle, hausdorff_about_circle};
use scx_nurbs::{Approach, NurbsCurve};

use crate::error::{Degenerate, Part};
use crate::hull::controls;
use crate::property::enclosure_units;
use crate::{Curve, CurveError};

/// How many times a piece is halved at most.
pub const DEPTH: usize = 32;

/// How many windows, each four times the last, [`Curve::crossing_reach`] tries.
pub const CROSSING_WINDOWS: usize = 8;

/// The most pieces tried for one bound.
pub const MAX_PIECES: usize = 4096;

/// The furthest quarter turn from parameter zero that [`hull_breaks`] cuts a conic at. Up to it a
/// quarter's number and the next one's are exact, and a parameter is known to a sixteenth of a
/// radian, so that the cuts rise and no piece between two is longer than 1.75. Past `2^53` a
/// number and the next one are the same `f64`.
pub(crate) const MAX_QUARTER: f64 = (1_u64 << 48) as f64;

/// How many roundings long a curve's end piece is made before its directions are read
/// ([`Curve::tangent_cone`]): a cubic's neighbouring control points, a third of it apart, then
/// tell a direction to `6 / 8192`, under a tenth of a degree.
const SHORT: f64 = 8192.0;

/// A piece enclosed by a segment: the piece lies within `rho` of the segment from `a` to
/// `b`, and the segment lies within `rho` of the piece (module docs).
#[derive(Clone, Copy, Debug)]
struct Tube {
    a: Point3,
    b: Point3,
    rho: f64,
}

/// Where two curves run together ([`Curve::proved_overlap`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Overlap {
    /// No run. Either fewer than two ends of the curves lie within the radius of the other,
    /// or those that do lie within the radius of each other and the curves only touch there.
    Apart,
    /// The curves run together over the run, proved: every point of each part lies within
    /// the radius of the other part.
    Proved(Run),
    /// The run's ends were found within the radius, but the run is not proved. The curves may
    /// part between its ends, or be closer than the pieces tried could show.
    Unproved(Run),
}

/// How [`Curve::proved_near_by`] proved a curve near another.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum NearBy {
    /// Every piece was proved within the radius of the other curve; no ball was read.
    Radius,
    /// At least one piece was cleared by lying in one of the balls given, so the bound on how
    /// far the curve lies from the other is the larger of the radius and whatever bound the
    /// caller holds for the balls' points.
    Ball,
}

/// The run of two curves ([`Overlap`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Run {
    /// The run's part of this curve's interval, then of the other's.
    pub intervals: [Extent1d; 2],
    /// The same as fractions of the intervals given, this curve's then the other's, each
    /// `[low, high]` (0 at the start, 1 at the end).
    pub fractions: [[f64; 2]; 2],
    /// Whether the other curve runs along the run in this curve's sense.
    pub same_sense: bool,
}

/// A cone that holds every tangent direction of a curve piece, and the piece's two ends
/// ([`Curve::tangent_cone`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TangentCone {
    /// The cone's unit axis: the direction of the piece's chord.
    pub axis: Vec3,
    /// Its half angle in radians, rounding included.
    pub half_angle: f64,
    /// The piece's ends, each within `rounding` of the exact one.
    pub ends: [Point3; 2],
    /// The bound on the ends' rounding, a length.
    pub rounding: f64,
}

/// An upper bound of the distance from `p` to the segment from `a` to `b`.
pub(crate) fn segment_distance(p: Point3, a: Point3, b: Point3) -> f64 {
    let (along, w) = (b - a, p - a);
    let (_, t) = scx_num::line::nearest_on_segment(p, a, b);
    // taken from `a`, not from the nearest point itself: the rounding below is that of two
    // differences, whatever the size of the coordinates
    ((w - along * t).length() + gamma(4) * (w.length() + along.length())) * (1.0 + gamma(2))
}

/// An upper bound on how far the hull of `points`, each within `rounding` of its true place
/// along each coordinate, reaches from the segment from `p` to `q`.
pub(crate) fn farthest(points: &[Point3], rounding: f64, p: Point3, q: Point3) -> f64 {
    let far = points
        .iter()
        .map(|&x| segment_distance(x, p, q))
        .fold(0.0_f64, f64::max);
    (far + rounding * 3.0_f64.sqrt()) * (1.0 + gamma(1))
}

/// The angle between `a` and `b`: `atan2` of the cross product's length and the dot product.
pub(crate) fn angle(a: Vec3, b: Vec3) -> f64 {
    fmath::atan2(a.cross(b).length(), a.dot(b))
}

/// A box's middle, and an upper bound of the distance from the middle to the box's edge
/// along any one coordinate.
pub(crate) fn mid_and_rounding(b: Point3<Ivl>) -> Option<(Point3, f64)> {
    let mut e = 0.0_f64;
    let mut m = [0.0; 3];
    for (out, c) in m.iter_mut().zip([b.x, b.y, b.z]) {
        if !c.is_finite() {
            return None;
        }
        let mid = c.mid();
        *out = mid;
        e = e.max(round_up(c.hi - mid)).max(round_up(mid - c.lo));
    }
    Some((Point3::new(m[0], m[1], m[2]), e))
}

/// The points between which `curve` over `[a, b]` is cut so that each piece has one hull
/// (module docs), each past the one before it. Returns `None` when the interval is not finite or
/// not ordered, when it would need more than [`MAX_PIECES`] cuts, or when it is on a circle or an
/// ellipse further than [`MAX_QUARTER`] quarter turns from zero.
pub(crate) fn hull_breaks(curve: &Curve, a: f64, b: f64) -> Option<Vec<f64>> {
    if !(a.is_finite() && b.is_finite() && a <= b) {
        return None;
    }
    let mut cuts = Vec::with_capacity(2);
    cuts.push(a);
    match curve {
        Curve::Circle(_) | Curve::Ellipse(_) => {
            let first = (a / FRAC_PI_2).floor() + 1.0;
            let last = (b / FRAC_PI_2).ceil() - 1.0;
            if first.abs().max(last.abs()) > MAX_QUARTER || last - first > MAX_PIECES as f64 {
                return None;
            }
            // Counted, not stepped to `last`: at most `MAX_PIECES + 1` of them, all exact.
            let quarters = (0..=MAX_PIECES).map(|i| first + i as f64);
            for k in quarters.take_while(|&k| k <= last) {
                let t = k * FRAC_PI_2;
                if a < t && t < b {
                    cuts.push(t);
                }
            }
        }
        Curve::Nurbs(n) => {
            // Only the knots inside, found by halving: a traced curve holds a million
            // knots, and a piece of it a few (row PF5215).
            let ks = n.knots();
            let inside = ks
                .get(ks.partition_point(|&u| u <= a)..ks.partition_point(|&u| u < b))
                .unwrap_or_default();
            for &u in inside {
                if a < u && u < b && cuts.last() != Some(&u) {
                    cuts.push(u);
                }
            }
        }
        _ => {}
    }
    if b > a {
        cuts.push(b);
    }
    Some(cuts)
}

/// How many knots [`proof_breaks`] reads between two looks at the stop flag.
const KNOTS_AT_ONCE: usize = 256;

/// [`hull_breaks`] for a proof over at most [`MAX_PIECES`] pieces: `None` too as soon as a curve
/// is found to need more, which nothing can be proved of, without its other knots being read. `poll`
/// is asked before every [`KNOTS_AT_ONCE`] knots.
pub(crate) fn proof_breaks<E>(
    curve: &Curve,
    a: f64,
    b: f64,
    mut poll: impl FnMut() -> Result<(), E>,
) -> Result<Option<Vec<f64>>, E> {
    poll()?;
    let Curve::Nurbs(n) = curve else {
        return Ok(hull_breaks(curve, a, b));
    };
    if !(a.is_finite() && b.is_finite() && a <= b) {
        return Ok(None);
    }
    let ks = n.knots();
    let inside = ks
        .get(ks.partition_point(|&u| u <= a)..ks.partition_point(|&u| u < b))
        .unwrap_or_default();
    let mut cuts = vec![a];
    for (i, block) in inside.chunks(KNOTS_AT_ONCE).enumerate() {
        if i > 0 {
            poll()?;
        }
        for &u in block {
            if cuts.last() != Some(&u) {
                // a piece ends at each cut but the first, and at `b`
                if cuts.len() == MAX_PIECES {
                    return Ok(None);
                }
                cuts.push(u);
            }
        }
    }
    if b > a {
        cuts.push(b);
    }
    Ok(Some(cuts))
}

/// [`hull_breaks`], one unit charged for each cut there may be, and the stop polled, before any
/// is listed.
pub(crate) fn charged_breaks(
    curve: &Curve,
    a: f64,
    b: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<f64>>, CurveError> {
    let inside = match curve {
        Curve::Nurbs(n) => {
            let ks = n.knots();
            ks.partition_point(|&u| u < b)
                .saturating_sub(ks.partition_point(|&u| u <= a))
        }
        // At most [`MAX_PIECES`] are listed; a range not finite lists none.
        Curve::Circle(_) | Curve::Ellipse(_) => {
            ((b - a) / FRAC_PI_2).clamp(0.0, MAX_PIECES as f64) as usize + 1
        }
        _ => 0,
    };
    budget.charge(inside as u64 + 2)?;
    stop.check()?;
    Ok(hull_breaks(curve, a, b))
}

/// Where the end tangents of a conic's piece over `[x, y]` meet, and the weight of that point beside
/// ends of weight one: the cosine (a hyperbola's `cosh`) of half the piece, one for a parabola.
/// `None` for a weight not above zero, and for any other kind.
fn conic_corner(curve: &Curve, x: Ivl, y: Ivl) -> Option<(Point3<Ivl>, Ivl)> {
    let half = Ivl::from(0.5);
    let m = (x + y) * half;
    let h = (y - x) * half;
    let over = |centre: Point3, w: Ivl| {
        if !above(w.lo, 0.0) {
            return None;
        }
        let pm = curve.point_over(m);
        let o = centre;
        let f = |p: Ivl, c: f64| Ivl::from(c) + (p - Ivl::from(c)) / w;
        Some((Point3::new(f(pm.x, o.x), f(pm.y, o.y), f(pm.z, o.z)), w))
    };
    match curve {
        Curve::Circle(c) => over(c.frame().origin(), h.sin_cos().1),
        Curve::Ellipse(c) => over(c.frame().origin(), h.sin_cos().1),
        Curve::Hyperbola(c) => over(c.frame().origin(), h.sinh_cosh().1),
        Curve::Parabola(_) => {
            let (pa, pb, pm) = (
                curve.point_over(x),
                curve.point_over(y),
                curve.point_over(m),
            );
            let two = Ivl::from(2.0);
            let f = |m: Ivl, a: Ivl, b: Ivl| two * m - (a + b) * half;
            let p = Point3::new(
                f(pm.x, pa.x, pb.x),
                f(pm.y, pa.y, pb.y),
                f(pm.z, pa.z, pb.z),
            );
            Some((p, Ivl::from(1.0)))
        }
        Curve::Line(_) | Curve::Nurbs(_) => None,
    }
}

/// Append the middles of the control boxes of one piece inside a break, and
/// return the largest rounding along any coordinate. Keep a single list even
/// across breaks, with both copies of each shared end.
fn append_piece(out: &mut Vec<Point3>, curve: &Curve, x: f64, y: f64) -> Option<f64> {
    let mut e = 0.0_f64;
    let mut push = |b| {
        let (p, r) = mid_and_rounding(b)?;
        out.push(p);
        e = e.max(r);
        Some(())
    };
    let (xi, yi) = (Ivl::from(x), Ivl::from(y));
    if x == y {
        push(curve.point_over(xi))?;
        return Some(e);
    }
    let middle = match curve {
        Curve::Line(_) => None,
        Curve::Nurbs(n) => {
            let s = n.knot_vector().span(x, Approach::Above).ok()?;
            let pts = controls(n, s, x, y, None)?;
            for c in pts {
                if !above(c.w.lo, 0.0) {
                    return None;
                }
                let [px, py, pz] = c.p;
                push(Point3::new(px / c.w, py / c.w, pz / c.w))?;
            }
            return Some(e);
        }
        _ => Some(conic_corner(curve, xi, yi)?.0),
    };
    push(curve.point_over(xi))?;
    if let Some(p) = middle {
        push(p)?;
    }
    push(curve.point_over(yi))?;
    Some(e)
}

/// The hull points and rounding of one piece inside a break.
pub(crate) fn piece_points(curve: &Curve, x: f64, y: f64) -> Option<(Vec<Point3>, f64)> {
    let mut points = Vec::new();
    let rounding = append_piece(&mut points, curve, x, y)?;
    Some((points, rounding))
}

/// The hull points of `curve` over `[a, b]`, collected break by break, with their rounding.
pub(crate) fn hull_points(curve: &Curve, a: f64, b: f64) -> Option<(Vec<Point3>, f64)> {
    let cuts = hull_breaks(curve, a, b)?;
    if cuts.len() == 1 {
        return piece_points(curve, a, a);
    }
    let mut points = Vec::new();
    let mut rounding = 0.0_f64;
    for (&x, &y) in cuts.iter().zip(cuts.iter().skip(1)) {
        rounding = rounding.max(append_piece(&mut points, curve, x, y)?);
    }
    Some((points, rounding))
}

/// A piece of a curve in [`Curve::proved_apart`]'s search: its box, and its hull points
/// once asked. A pair splits one piece, so the other is the parent's, shared rather than
/// enclosed again: the same function of the same piece, so the same bits.
struct Held {
    boxed: Point3<Ivl>,
    hull: OnceCell<Option<(Vec<Point3>, f64)>>,
}

impl Held {
    fn of(curve: &Curve, over: Extent1d) -> Rc<Self> {
        Rc::new(Self {
            boxed: curve.enclose_over(over.min(), over.max()),
            hull: OnceCell::new(),
        })
    }

    /// [`hull_points`] over `over`, the range this was made over.
    fn hull(&self, curve: &Curve, over: Extent1d) -> Option<&(Vec<Point3>, f64)> {
        self.hull
            .get_or_init(|| hull_points(curve, over.min(), over.max()))
            .as_ref()
    }
}

/// A lower bound of the distance between two pieces of curves, from their hull
/// points ([`hull_points`]; the pin's `blend_corner::on_face::apart`, solidcore#2343 (d)):
/// the gap between the hulls along a direction `u`, `min u . q - max u . p` over `b`'s points
/// `q` and `a`'s `p` (each hull with its rounding), for `u` the line between their centroids
/// and its parts square to each curve's chord. Those close on the hulls' distance as
/// near-parallel pieces shrink, where an axis box's thickness does not. Each hull point is within `sqrt 3` of its rounding of its
/// box's true point; each projection is rounded by `gamma(3) sqrt 3` of the largest
/// coordinate, the quotient by the length by `gamma(4)`. `None` where no direction has a
/// length.
fn hulls_apart((pa, ea): &(Vec<Point3>, f64), (pb, eb): &(Vec<Point3>, f64)) -> Option<f64> {
    let (pa, pb, ea, eb) = (pa.as_slice(), pb.as_slice(), *ea, *eb);
    if pa.is_empty() || pb.is_empty() {
        return None;
    }
    let size = pa.iter().chain(pb).fold(0.0_f64, |m, p| {
        m.max(p.x.abs()).max(p.y.abs()).max(p.z.abs())
    });
    let centroid = |p: &[Point3]| {
        let sum = p.iter().fold(Vec3::ZERO, |s, q| s + q.to_vec());
        sum / p.len() as f64
    };
    let w = centroid(pb) - centroid(pa);
    let square_to = |p: &[Point3]| match (p.first(), p.last()) {
        (Some(&first), Some(&last)) => {
            let t = last - first;
            let tt = t.dot(t);
            if tt > 0.0 { w - t * (w.dot(t) / tt) } else { w }
        }
        _ => w,
    };
    let root3 = 3.0_f64.sqrt();
    let slack = ((ea + eb) * root3 + 2.0 * gamma(3) * root3 * size) * (1.0 + gamma(4));
    let mut best = None::<f64>;
    for u in [w, square_to(pa), square_to(pb)] {
        let length = u.length();
        if !(length > 0.0 && length.is_finite()) {
            continue;
        }
        let reach_a = pa
            .iter()
            .fold(f64::NEG_INFINITY, |m, p| m.max(u.dot(p.to_vec())));
        let reach_b = pb
            .iter()
            .fold(f64::INFINITY, |m, p| m.min(u.dot(p.to_vec())));
        let along = (reach_b - reach_a) / length * (1.0 - gamma(4)) - slack;
        if along.is_finite() {
            best = Some(best.map_or(along, |d| d.max(along)));
        }
    }
    best
}

/// How often [`Curve::stays_within`] halves a piece. A piece's hull overshoots its curve by
/// a quarter at each halving, so this resolves a millionth of the piece's own size.
const BALL_HALVINGS: u32 = 10;

/// [`Curve::stays_within`] over `[a, b]`, whose ends are `near`.
fn stays(
    curve: &Curve,
    (a, b): (f64, f64),
    p: Point3,
    reach: f64,
    halvings: u32,
    near: &impl Fn(f64) -> bool,
) -> bool {
    let mid = 0.5 * (a + b);
    // The middle first: it decides most curves that leave without reading their hull.
    if !near(mid) {
        return false;
    }
    let Some((points, _)) = hull_points(curve, a, b) else {
        return false;
    };
    if points.iter().all(|q| q.distance(p) <= reach) {
        return true;
    }
    halvings > 0
        && a < mid
        && mid < b
        && stays(curve, (a, mid), p, reach, halvings - 1, near)
        && stays(curve, (mid, b), p, reach, halvings - 1, near)
}

/// The tube of `curve`'s piece over `[a, b]`.
fn tube(curve: &Curve, a: f64, b: f64) -> Option<Tube> {
    let (points, rounding) = hull_points(curve, a, b)?;
    let (&first, &last) = (points.first()?, points.last()?);
    let reach = points
        .iter()
        .fold(0.0_f64, |m, &p| m.max(segment_distance(p, first, last)));
    let rho = reach + 2.0 * 3.0_f64.sqrt() * rounding;
    rho.is_finite().then_some(Tube {
        a: first,
        b: last,
        rho,
    })
}

/// The widest angle from `axis`, a chord's direction, to a tangent of the circle or ellipse
/// over `[a, b]`. Over less than half a turn the tangent turns one way, and the chord's
/// direction is among those it passes, so it is widest at an end. At half a turn and over that
/// fails, so the rule stops short of it, at 3 radians. `None` for another curve or a longer
/// piece.
fn conic_half_angle(curve: &Curve, a: f64, b: f64, axis: Vec3) -> Option<f64> {
    let size = match curve {
        Curve::Circle(c) => c.radius().mm(),
        Curve::Ellipse(e) => e.semi_x().mm().max(e.semi_y().mm()),
        _ => return None,
    };
    if b - a >= 3.0 {
        return None;
    }
    let mut widest = 0.0_f64;
    for t in [a, b] {
        let d = curve.jet::<1>(t, Approach::Above).d[0];
        // the tangent's own rounding: the sines, the frame's and the sums'
        let wide = angle(axis, d) + fmath::asin((gamma(32) * size / d.length()).min(1.0));
        if wide.is_nan() {
            return None;
        }
        widest = widest.max(wide * (1.0 + gamma(8)));
    }
    Some(widest)
}

/// A point of the path of [`Curve::proved_along`]: the path's fraction, the two parameters,
/// and bounds above and below on the distance of the two curves' points there.
#[derive(Clone, Copy, Debug)]
struct PathNode {
    l: f64,
    t: [f64; 2],
    above: f64,
    below: f64,
}

/// `b`'s basis as `a`'s reparametrised, `b`'s knots `beta + t` (`reversed`: `beta - t`, read
/// backwards) for `a`'s knots `t`, exactly, with the same degree and the same weights (in
/// reverse order for a reversal). The rational basis functions of `b` at `beta ± t` are then
/// those of `a` at `t`, so `a(t) - b(beta ± t)` is the NURBS of the paired control points'
/// differences.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Reparam {
    beta: f64,
    reversed: bool,
}

impl Reparam {
    /// The map taking `a`'s parameter to `b`'s, where `b`'s basis is `a`'s shifted or
    /// reversed and the map takes `from` and `to`'s first parameters to their second;
    /// `None` otherwise.
    fn between(a: &NurbsCurve<3>, b: &NurbsCurve<3>, from: [f64; 2], to: [f64; 2]) -> Option<Self> {
        Self::maps(a, b).find(|map| {
            [from, to]
                .iter()
                .all(|&[t, u]| map.at(t).is_some_and(|m| m == u))
        })
    }

    /// The maps, the shift then the reversal, under which `b`'s basis is `a`'s exactly.
    fn maps<'c>(a: &'c NurbsCurve<3>, b: &'c NurbsCurve<3>) -> impl Iterator<Item = Self> + 'c {
        let (ka, kb) = (a.knots(), b.knots());
        let alike = a.degree() == b.degree() && a.points().len() == b.points().len();
        let bits = |x: &f64, y: &f64| x.to_bits() == y.to_bits();
        let weights = move |reversed: bool| match (a.weights(), b.weights()) {
            (None, None) => true,
            (Some(x), Some(y)) => paired(x, y, reversed, bits),
            _ => false,
        };
        [false, true]
            .into_iter()
            .filter(move |_| alike)
            .filter_map(move |reversed| {
                let beta = if reversed {
                    exact_sum(*kb.first()?, *ka.last()?)?
                } else {
                    exact_sum(*kb.first()?, -*ka.first()?)?
                };
                let map = Self { beta, reversed };
                let knot = |k: &f64, m: &f64| map.at(*k).is_some_and(|t| bits(&t, m));
                (paired(ka, kb, reversed, knot) && weights(reversed)).then_some(map)
            })
    }

    /// An upper bound on the largest distance between `a`'s control points and `b`'s paired
    /// with them by the map, each a rational curve's stored numerator over its weight, as a point
    /// is read (row PF8573); infinite where a coordinate is not finite.
    fn control_gap<'a>(self, a: &'a NurbsCurve<3>, b: &'a NurbsCurve<3>) -> f64 {
        let gap = |&[px, py, pz]: &[f64; 3], &[qx, qy, qz]: &[f64; 3], w: Option<&f64>| {
            // one point written twice is nought apart (the bound below rounds up past it)
            if [px, py, pz] == [qx, qy, qz] {
                return 0.0;
            }
            let d = |x: f64, y: f64| Ivl::from(x).sub_ulp(Ivl::from(y));
            let (above, _) = length_bounds([d(px, qx), d(py, qy), d(pz, qz)]);
            let above = match w {
                Some(&w) => Ivl::from(above).div_ulp(Ivl::from(w)).hi,
                None => above,
            };
            if above.is_finite() {
                above
            } else {
                f64::INFINITY
            }
        };
        let stored = |c: &'a NurbsCurve<3>| c.weighted_points().unwrap_or_else(|| c.points());
        let (pa, pb) = (stored(a), stored(b));
        let last = pb.len().saturating_sub(1);
        // the two curves' weights are the same in the pairs' order
        let weight = |k: usize| a.weights().and_then(|w| w.get(k));
        (pa.iter().enumerate())
            .filter_map(|(k, p)| {
                let q = pb.get(if self.reversed { last - k } else { k })?;
                Some(gap(p, q, weight(k)))
            })
            .fold(0.0, f64::max)
    }

    /// `b`'s parameter for `a`'s `t`, enclosed.
    pub(crate) fn enclose(self, t: f64) -> Ivl {
        let t = Ivl::from(t);
        if self.reversed {
            Ivl::from(self.beta).sub_ulp(t)
        } else {
            Ivl::from(self.beta).add_ulp(t)
        }
    }

    /// `b`'s parameter for `a`'s `t`, where it is a float exactly; `None` where it is not.
    fn at(self, t: f64) -> Option<f64> {
        exact_sum(self.beta, if self.reversed { -t } else { t })
    }
}

impl Reparam {
    /// For any two NURBS curves of one degree with positive weights, each map, the shift then
    /// the reversal, that takes `a`'s knot range onto `b`'s exactly, with an upper bound on how
    /// far `b`'s point at the mapped parameter strays from `a`'s point at `t`, for every `t` of
    /// `a`'s range. Their bases need not be one: both are written on the union of their knots
    /// (Boehm's insertion, which changes neither curve, in interval arithmetic), so that one
    /// basis `N_i` holds both, with homogeneous points `(w_i P_i, w_i)` and `(v_i Q_i, v_i)`.
    /// Then `a(t) - b(t) = sum N_i ((w_i P_i - v_i Q_i) - b(t) (w_i - v_i)) / sum N_i w_i`,
    /// and as the `N_i` are a partition of unity and not negative, it is at most the largest
    /// `|w_i P_i - v_i Q_i| + |b(t)| |w_i - v_i|` over the least `w_i`, `|b(t)|` being at most
    /// `b`'s farthest control point from the origin (its hull holds it). Shared bases, the one
    /// written twice or backwards, need no insertion. A map whose knots are not floats exactly,
    /// or a knot range a union knot falls outside, gives no bound.
    pub(crate) fn stray_bounds<'c>(
        a: &'c NurbsCurve<3>,
        b: &'c NurbsCurve<3>,
    ) -> impl Iterator<Item = (Self, f64)> + 'c {
        let p = a.degree();
        [false, true]
            .into_iter()
            .filter(move |_| p == b.degree())
            .filter_map(move |reversed| {
                let (ka, kb) = (a.knots(), b.knots());
                let beta = if reversed {
                    exact_sum(*kb.first()?, *ka.last()?)?
                } else {
                    exact_sum(*kb.first()?, -*ka.first()?)?
                };
                let map = Self { beta, reversed };
                // b's knots in a's parameter
                let mut kt = kb
                    .iter()
                    .map(|&u| exact_sum(u, -beta).map(|t| if reversed { -t } else { t }))
                    .collect::<Option<Vec<f64>>>()?;
                if reversed {
                    kt.reverse();
                }
                if kt.first() != ka.first() || kt.last() != ka.last() {
                    return None;
                }
                let (mut xa, mut pa) = (ka.to_vec(), homogeneous(a, false)?);
                let (mut xb, mut pb) = (kt.clone(), homogeneous(b, reversed)?);
                for u in missing(ka, &kt) {
                    insert(&mut xa, &mut pa, p, u)?;
                }
                for u in missing(&kt, ka) {
                    insert(&mut xb, &mut pb, p, u)?;
                }
                (xa == xb && pa.len() == pb.len()).then_some(())?;
                Some((map, refined_gap(&pa, &pb)))
            })
    }
}

/// A NURBS curve's homogeneous control points, enclosed: the stored numerators and weights a
/// point is read from (a product that underflowed is not `w P`, row PF8573), read backwards where
/// `reversed`; `None` where a weight is not positive.
fn homogeneous(c: &NurbsCurve<3>, reversed: bool) -> Option<Vec<[Ivl; 4]>> {
    let one = vec![1.0; c.points().len()];
    let weights = c.weights().unwrap_or(&one);
    let mut out = c
        .weighted_points()
        .unwrap_or_else(|| c.points())
        .iter()
        .zip(weights)
        .map(|(&[x, y, z], &w)| {
            let v = Ivl::from(w);
            (w > 0.0).then(|| [Ivl::from(x), Ivl::from(y), Ivl::from(z), v])
        })
        .collect::<Option<Vec<_>>>()?;
    if reversed {
        out.reverse();
    }
    Some(out)
}

/// The knots of `y` not in `x`, each as many times more as it is in `y` than in `x`; both
/// sorted.
fn missing(x: &[f64], y: &[f64]) -> Vec<f64> {
    let mut out = Vec::new();
    let mut rest = y;
    while let Some(&v) = rest.first() {
        let many = rest.iter().take_while(|&&k| k == v).count();
        let have = x.iter().filter(|&&k| k == v).count();
        out.extend(std::iter::repeat_n(v, many.saturating_sub(have)));
        rest = rest.get(many..).unwrap_or_default();
    }
    out
}

/// Boehm's insertion of the knot `u` once into a curve of degree `p` with these knots and
/// homogeneous points, enclosed; `None` where `u` is not inside the knot range.
fn insert(knots: &mut Vec<f64>, points: &mut Vec<[Ivl; 4]>, p: usize, u: f64) -> Option<()> {
    let n = points.len();
    if !(*knots.get(p)? < u && u < *knots.get(n)?) {
        return None;
    }
    let k = knots.iter().rposition(|&x| x <= u)?;
    let mut out = Vec::with_capacity(n + 1);
    for i in 0..=n {
        out.push(if i + p <= k {
            *points.get(i)?
        } else if i > k {
            *points.get(i - 1)?
        } else {
            let (ui, up) = (Ivl::from(*knots.get(i)?), Ivl::from(*knots.get(i + p)?));
            let alpha = Ivl::from(u).sub_ulp(ui).div_ulp(up.sub_ulp(ui));
            let beta = Ivl::from(1.0).sub_ulp(alpha);
            let mix = |x: Ivl, y: Ivl| alpha.mul_ulp(x).add_ulp(beta.mul_ulp(y));
            let ([x0, x1, x2, x3], [y0, y1, y2, y3]) = (*points.get(i)?, *points.get(i - 1)?);
            [mix(x0, y0), mix(x1, y1), mix(x2, y2), mix(x3, y3)]
        });
    }
    knots.insert(k + 1, u);
    *points = out;
    Some(())
}

/// [`Reparam::stray_bounds`]' bound from the two curves' homogeneous points on one basis:
/// infinite where a figure is not finite or a weight not proved positive.
fn refined_gap(pa: &[[Ivl; 4]], pb: &[[Ivl; 4]]) -> f64 {
    let far = pb
        .iter()
        .map(|&[x, y, z, w]| Ivl::from(length_bounds([x, y, z]).0).div_ulp(w).hi)
        .fold(0.0, f64::max);
    let least = pa
        .iter()
        .chain(pb)
        .map(|&[_, _, _, w]| w.lo)
        .fold(f64::INFINITY, f64::min);
    let most = pa
        .iter()
        .zip(pb)
        .map(|(&[x0, x1, x2, x3], &[y0, y1, y2, y3])| {
            let (d, _) = length_bounds([x0.sub_ulp(y0), x1.sub_ulp(y1), x2.sub_ulp(y2)]);
            Ivl::from(d)
                .add_ulp(Ivl::from(far).mul_ulp(Ivl::from(x3.sub_ulp(y3).mag())))
                .hi
        })
        .fold(0.0, f64::max);
    let gap = Ivl::from(most).div_ulp(Ivl::from(least)).hi;
    if least > 0.0 && gap.is_finite() {
        gap
    } else {
        f64::INFINITY
    }
}

/// An upper bound on how far the NURBS curve `b` strays from `a` over all of their ranges,
/// where `b`'s basis is `a`'s exactly, shifted or reversed: `b`'s knots `beta + t` (or
/// `beta - t`, read backwards) for `a`'s knots `t`, with the same degree and the same weights
/// to the bit (in reverse order for a reversal). The rational basis functions of `b` at the
/// mapped parameter are then `a`'s at `t`, so `a(t) - b(beta ± t)` is the NURBS of the paired
/// control points' differences and lies in their convex hull: every point of each curve is
/// within the largest of them (bounded above in interval arithmetic) of the other's point at
/// the mapped parameter. The lesser of the two maps' bounds where both hold; `None` where
/// neither does. One curve written twice, or once more backwards, or with its points rounded
/// apart (a wall's rim and its copy on the next face), is read with no search.
#[must_use]
pub fn shared_basis_gap(a: &NurbsCurve<3>, b: &NurbsCurve<3>) -> Option<f64> {
    Reparam::maps(a, b)
        .map(|map| map.control_gap(a, b))
        .reduce(f64::min)
}

/// Whether `x` and `y` have one length and `eq` holds of each pair, `y` read backwards where
/// `reversed`.
fn paired<T>(x: &[T], y: &[T], reversed: bool, eq: impl Fn(&T, &T) -> bool) -> bool {
    x.len() == y.len()
        && if reversed {
            x.iter().zip(y.iter().rev()).all(|(p, q)| eq(p, q))
        } else {
            x.iter().zip(y).all(|(p, q)| eq(p, q))
        }
}

/// `x + y` where it is a finite float exactly (`two_sum`'s error is nought); `None` otherwise.
fn exact_sum(x: f64, y: f64) -> Option<f64> {
    let (s, e) = if x.abs() >= y.abs() {
        two_sum(x, y)
    } else {
        two_sum(y, x)
    };
    (s.is_finite() && e == 0.0).then_some(s)
}

/// Bounds above and below on the length of a vector enclosed by `v`.
fn length_bounds(v: [Ivl; 3]) -> (f64, f64) {
    let sum = |m: [f64; 3]| {
        m.iter()
            .map(|&x| Ivl::from(x).mul_ulp(Ivl::from(x)))
            .fold(Ivl::from(0.0), Ivl::add_ulp)
            .sqrt()
    };
    (
        round_up(sum(v.map(Ivl::mag)).hi),
        round_down(sum(v.map(Ivl::mig)).lo).max(0.0),
    )
}

/// A curve's first two derivatives over a stretch of a path piece, enclosed, and whether
/// the first is continuous there.
struct Derivs {
    d: [[Ivl; 3]; 2],
    c1: bool,
}

/// [`Derivs`] of `curve` over `[x, y]`, by [`Curve::enclose_derivs_over`] (both sides at a
/// knot); nought over no length, where the path does not move along the curve. A NURBS
/// curve is not C1 across a knot inside `(x, y)` as many times as its degree.
fn derivs(curve: &Curve, (x, y): (f64, f64)) -> Derivs {
    if x >= y {
        return Derivs {
            d: [[Ivl::from(0.0); 3]; 2],
            c1: true,
        };
    }
    let j = curve.enclose_derivs_over::<2>(Ivl::new(x, y));
    let c1 = match curve {
        Curve::Nurbs(n) => !n
            .knots()
            .iter()
            .any(|&k| x < k && k < y && n.knot_vector().multiplicity(k) >= n.degree()),
        _ => true,
    };
    Derivs {
        d: j.d.map(|v| [v.x, v.y, v.z]),
        c1,
    }
}

/// The foot of `p` on `curve` over `interval`: its parameter, and its distance. A foot
/// outside the interval gives the interval's end nearer `p`: a closed curve's foot just
/// before the interval may be read a turn on, past its far end. This only chooses where to
/// look and is never part of a proof. Returns `None` where the drop finds no foot.
pub(crate) fn foot_on(
    curve: &Curve,
    interval: &Extent1d,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, f64)>, CurveError> {
    match curve.invert_within(p, Some(interval), budget, stop) {
        Ok(inv) => {
            let f = inv.foot();
            if !f.at.is_finite() {
                return Ok(None);
            }
            if interval.clamp_value(f.at) == f.at {
                return Ok(Some((f.at, curve.point(f.at).distance(p))));
            }
            Ok([interval.min(), interval.max()]
                .into_iter()
                .filter(|t| t.is_finite())
                .map(|t| (t, curve.point(t).distance(p)))
                .min_by(|x, y| x.1.total_cmp(&y.1)))
        }
        Err(e @ (CurveError::Exhausted(_) | CurveError::Stopped)) => Err(e),
        Err(_) => Ok(None),
    }
}

/// Where [`Curve::proved_along`] takes `curve` for its new node: the local foot of `p` on
/// `curve` over `[lo, hi]`, by Newton steps on the foot condition `(C - p) . C' = 0` from
/// `start` (the path's straight guess, as the pin's `curves_stay_within` seeds its
/// `drop_point`), each step kept in `[lo, hi]`, stopping where the condition's slope is not
/// positive (no nearest point ahead) or the step no longer moves; the foot where it is no
/// farther from `p` than `start`, else `start` (the pin's "a failed solve takes the straight
/// path's"). Any parameter in `[lo, hi]` keeps the path monotone, and the proof is the nodes'
/// enclosures and the piece bounds, so this only steers the path. It replaces a certified
/// global drop ([`foot_on`]) that cost up to a tenth of a cone-wall round's op (SD8,
/// PF1231).
pub(crate) fn steer_foot(curve: &Curve, (lo, hi): (f64, f64), p: Point3, start: f64) -> f64 {
    let start = start.clamp(lo, hi);
    let mut t = start;
    for _ in 0..crate::invert::POLISH_STEPS {
        let j = curve.jet::<2>(t, Approach::Above);
        let r = j.point - p;
        let [d1, d2] = j.d;
        let (g, slope) = (r.dot(d1), d1.dot(d1) + r.dot(d2));
        if slope.is_nan() || slope <= 0.0 {
            break;
        }
        let next = (t - g / slope).clamp(lo, hi);
        if !next.is_finite() || next == t {
            break;
        }
        t = next;
    }
    if curve.point(t).distance(p) <= curve.point(start).distance(p) {
        t
    } else {
        start
    }
}

/// The curve's own parameter bounds: a bounded domain's, else infinite.
fn natural(curve: &Curve) -> (f64, f64) {
    match curve.domain() {
        ParamDomain::Bounded(e) => (e.min(), e.max()),
        _ => (f64::NEG_INFINITY, f64::INFINITY),
    }
}

/// The circle a curve runs along, for the circle certificate: a circle's own.
fn circle_of(c: &Curve) -> Option<RefCircle> {
    match c {
        Curve::Circle(k) => {
            let f = k.frame();
            Some(RefCircle {
                center: f.origin().to_vec(),
                x_axis: *f.x(),
                y_axis: *f.y(),
                radius: k.radius().mm(),
            })
        }
        _ => None,
    }
}

/// A curve over `[a, b]` as a NURBS curve and its range there: a NURBS curve's own, a
/// circle's NURBS form.
fn as_nurbs(c: &Curve, (a, b): (f64, f64)) -> Option<(Arc<NurbsCurve<3>>, Extent1d)> {
    let over = Extent1d::new(a, b)?;
    match c {
        Curve::Nurbs(n) => Some((Arc::clone(n), over)),
        Curve::Circle(_) => {
            let form = c.nurbs_form(over).ok()?;
            let domain = form.curve.domain();
            Some((form.curve, domain))
        }
        _ => None,
    }
}

/// The circle certificate between a piece of each curve (the pin's
/// `hausdorff_about_circle` in `proved_near`): where one of them is a circle and both are
/// circles or NURBS curves, a bound of their Hausdorff distance through that circle. `None`
/// where it gives none.
pub(crate) fn about_circle(a: &Curve, ia: (f64, f64), b: &Curve, ib: (f64, f64)) -> Option<f64> {
    let circle = circle_of(a).or_else(|| circle_of(b))?;
    let (na, ra) = as_nurbs(a, ia)?;
    let (nb, rb) = as_nurbs(b, ib)?;
    hausdorff_about_circle(&na, ra, &nb, rb, &circle)
        .ok()
        .flatten()
}

/// The length of the first derivative at `t`, when it is finite and above zero.
fn speed(curve: &Curve, t: f64) -> Option<f64> {
    let v = curve.jet::<1>(t, Approach::Above).d[0].length();
    (v.is_finite() && v > 0.0).then_some(v)
}

impl Curve {
    /// Whether every point of this curve over `interval` is proved to lie within `radius` of
    /// `other` over `other_interval`, or within one of the balls `ends`. Each ball is a
    /// centre and a radius, such as the vertices `other` runs between with their
    /// tolerances. `false` proves nothing: the curves may be farther apart, or closer than
    /// the pieces tried could show (module docs).
    ///
    /// # Errors
    ///
    /// [`CurveError::Exhausted`] or [`CurveError::Stopped`] from a point drop on a NURBS
    /// curve. Any other failed drop proves nothing.
    pub fn proved_near(
        &self,
        interval: &Extent1d,
        other: &Self,
        other_interval: &Extent1d,
        radius: f64,
        ends: &[(Point3, f64)],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, CurveError> {
        Ok(self
            .proved_near_by(interval, other, other_interval, radius, ends, budget, stop)?
            .is_some())
    }

    /// [`Curve::proved_near`], saying how: [`NearBy::Ball`] where a ball of `ends` cleared at
    /// least one piece, [`NearBy::Radius`] where none did (every piece within `radius` of
    /// `other`); `None` where nothing is proved. A caller recording a bound records the
    /// balls' only where they were read.
    ///
    /// # Errors
    ///
    /// Those of [`Curve::proved_near`].
    pub fn proved_near_by(
        &self,
        interval: &Extent1d,
        other: &Self,
        other_interval: &Extent1d,
        radius: f64,
        ends: &[(Point3, f64)],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<NearBy>, CurveError> {
        let (a, b) = (interval.min(), interval.max());
        let (lo, hi) = (other_interval.min(), other_interval.max());
        if !([a, b, lo, hi, radius].iter().all(|v| v.is_finite()) && radius >= 0.0) {
            return Ok(None);
        }
        let Some(mut cuts) = proof_breaks(self, a, b, || stop.check())? else {
            return Ok(None);
        };
        if cuts.len() == 1 {
            cuts.push(b);
        }
        // the other curve closed within the radius: this one is cut where its seam drops
        let closed = other.point(lo).distance(other.point(hi)) <= radius;
        if closed
            && let Some((t, _)) = foot_on(self, interval, other.point(lo), budget, stop)?
            && a < t
            && t < b
            && !cuts.contains(&t)
        {
            cuts.push(t);
            cuts.sort_by(f64::total_cmp);
        }
        let mut stack: Vec<(f64, f64, usize)> = cuts
            .iter()
            .zip(cuts.iter().skip(1))
            .map(|(&x, &y)| (x, y, DEPTH))
            .collect();
        let mut tried = 0_usize;
        let mut by = NearBy::Radius;
        while let Some((x, y, depth)) = stack.pop() {
            stop.check()?;
            tried += 1;
            if tried > MAX_PIECES {
                return Ok(None);
            }
            let Some(piece) = tube(self, x, y) else {
                return Ok(None);
            };
            // in a ball: the tube's segment is no farther from the centre than its ends
            let in_ball = |&(centre, reach): &(Point3, f64)| {
                let far = (piece.a - centre).length().max((piece.b - centre).length());
                let far = far * (1.0 + gamma(4)) + gamma(4) * centre.to_vec().length();
                (piece.rho + far) * (1.0 + gamma(1)) <= reach
            };
            if ends.iter().any(in_ball) {
                by = NearBy::Ball;
                continue;
            }
            let (Some((s, _)), Some((t, _))) = (
                foot_on(other, other_interval, piece.a, budget, stop)?,
                foot_on(other, other_interval, piece.b, budget, stop)?,
            ) else {
                return Ok(None);
            };
            let against = |u: f64, v: f64| {
                let tubes = tube(other, u, v).map(|facing| {
                    let reach = segment_distance(piece.a, facing.a, facing.b)
                        .max(segment_distance(piece.b, facing.a, facing.b));
                    (piece.rho + reach + facing.rho) * (1.0 + gamma(3))
                });
                // two pieces along one circle, parameterised apart: the circle certificate,
                // where the tubes do not reach (the pin's order: either bound is true)
                match tubes {
                    Some(t) if t <= radius => Some(t),
                    _ => about_circle(self, (x, y), other, (u, v))
                        .filter(|&d| d <= radius)
                        .or(tubes),
                }
            };
            let (low, high) = (s.min(t), s.max(t));
            let Some(mut bound) = against(low, high) else {
                return Ok(None);
            };
            if closed && bound > radius {
                // the other curve's piece round its seam
                for (u, v) in [(lo, low), (high, hi)] {
                    if let Some(round) = against(u, v) {
                        bound = bound.min(round);
                    }
                }
            }
            if bound <= radius {
                continue;
            }
            let mid = 0.5 * (x + y);
            if depth == 0 || !(x < mid && mid < y) {
                return Ok(None);
            }
            stack.push((mid, y, depth - 1));
            stack.push((x, mid, depth - 1));
        }
        Ok(Some(by))
    }

    /// Whether the two curves are proved to stay within `radius` of each other over their
    /// intervals: [`Curve::proved_near`] both ways.
    ///
    /// # Errors
    ///
    /// Those of [`Curve::proved_near`].
    pub fn proved_together(
        &self,
        interval: &Extent1d,
        other: &Self,
        other_interval: &Extent1d,
        radius: f64,
        ends: &[(Point3, f64)],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, CurveError> {
        Ok(
            self.proved_near(interval, other, other_interval, radius, ends, budget, stop)?
                && other.proved_near(other_interval, self, interval, radius, ends, budget, stop)?,
        )
    }

    /// Whether this curve and `other` are proved to stay within `radius` of each other along
    /// a path of parameter pairs from `from` to `to` (this curve's parameter first) that is
    /// continuous and monotone in both (module docs, "A paired path"; the pin's
    /// `curves_stay_within`). Each curve's stretch between the two ends is then within
    /// `radius` of the other's, both ways. `false` proves nothing.
    ///
    /// Each new node takes `other` at the local foot of this curve's point on the piece's
    /// stretch, solved from the straight path's parameter (`steer_foot`, the pin's
    /// `drop_point` from that guess): it only steers which path is bounded, so it is neither
    /// certified nor charged, and `_budget` is not drawn on.
    ///
    /// # Errors
    ///
    /// [`CurveError::Stopped`] between pieces.
    pub fn proved_along(
        &self,
        other: &Self,
        from: [f64; 2],
        to: [f64; 2],
        radius: f64,
        _budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, CurveError> {
        self.path_within(other, from, to, radius, &mut || Ok(stop.check()?))
    }

    /// [`Self::proved_along`] with its work paid before it is done: the first read of both curves,
    /// of all their points, weights and knots where they are NURBS, then for every piece one
    /// enclosure of each ([`enclosure_units`](crate::enclosure_units)). For a caller whose budget
    /// must end it; the answer is the same.
    ///
    /// # Errors
    ///
    /// [`CurveError::Exhausted`] and [`CurveError::Stopped`] before that read and between pieces.
    pub fn proved_along_paid(
        &self,
        other: &Self,
        from: [f64; 2],
        to: [f64; 2],
        radius: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, CurveError> {
        let units = enclosure_units(self) + enclosure_units(other);
        let stored = |c: &Self| match c {
            Self::Nurbs(n) => (n.points().len() + n.knots().len()) as u64 / 16,
            _ => 0,
        };
        // two curves on one basis are compared whole before the first piece, and may be proved so
        stop.check()?;
        budget.charge(units + stored(self) + stored(other))?;
        self.path_within(other, from, to, radius, &mut || {
            stop.check()?;
            Ok(budget.charge(units)?)
        })
    }

    /// The proof of [`Self::proved_along`], `each` asked before every piece.
    fn path_within(
        &self,
        other: &Self,
        from: [f64; 2],
        to: [f64; 2],
        radius: f64,
        each: &mut impl FnMut() -> Result<(), CurveError>,
    ) -> Result<bool, CurveError> {
        let [s0, s1] = from;
        let [e0, e1] = to;
        if !([s0, s1, e0, e1, radius].iter().all(|v| v.is_finite()) && radius >= 0.0) {
            return Ok(false);
        }
        // The first piece is the straight path from `from` to `to`. Where the two curves are
        // NURBS on one basis, the second's knots a shift or a reversal of the first's and its
        // weights the same (`Reparam`), and that map pairs the path's ends, the gap along the
        // straight path is the NURBS of the control points' differences on that basis, so
        // within the largest of them (the convex hull). A third bound on that first piece,
        // read before any is halved: one curve written twice, or once more with its points
        // rounded apart, is proved without bounding pieces (SD36: a plate's rim against the
        // same ellipse traced back by a ring round it took ~2000 pieces each time).
        if let (Self::Nurbs(a), Self::Nurbs(b)) = (self, other)
            && let Some(map) = Reparam::between(a, b, from, to)
            && map.control_gap(a, b) <= radius
        {
            return Ok(true);
        }
        let node = |l: f64, t: [f64; 2]| {
            let [ta, tb] = t;
            let (p, q) = (
                self.point_over(Ivl::from(ta)),
                other.point_over(Ivl::from(tb)),
            );
            let gap = [p.x.sub_ulp(q.x), p.y.sub_ulp(q.y), p.z.sub_ulp(q.z)];
            let (above, below) = length_bounds(gap);
            PathNode { l, t, above, below }
        };
        let along = |l: f64, s: f64, e: f64| {
            if l >= 1.0 {
                e
            } else {
                (s + l * (e - s)).clamp(s.min(e), s.max(e))
            }
        };
        let mut stack = vec![(node(0.0, from), node(1.0, to))];
        let mut pieces = 0_usize;
        while let Some((n0, n1)) = stack.pop() {
            each()?;
            if !(n0.below <= radius && n1.below <= radius) {
                return Ok(false);
            }
            let ([a0, b0], [a1, b1]) = (n0.t, n1.t);
            let stretch = |u: f64, v: f64| (u.min(v), u.max(v));
            let [sa, sb] = [stretch(a0, a1), stretch(b0, b1)];
            // the gap along the piece, `D(s) = A(ta(s)) - B(tb(s))` for `s` in `[0, 1]`:
            // `D' = A' da - B' db` and `D'' = A'' da^2 - B'' db^2`, each enclosed
            let step = |u: f64, v: f64| Ivl::from(v).sub_ulp(Ivl::from(u));
            let [da, db] = [step(a0, a1), step(b0, b1)];
            let [ja, jb] = [derivs(self, sa), derivs(other, sb)];
            let gap = |x: [Ivl; 3], y: [Ivl; 3], fa: Ivl, fb: Ivl| {
                let [x0, x1, x2] = x;
                let [y0, y1, y2] = y;
                [
                    x0.mul_ulp(fa).sub_ulp(y0.mul_ulp(fb)),
                    x1.mul_ulp(fa).sub_ulp(y1.mul_ulp(fb)),
                    x2.mul_ulp(fa).sub_ulp(y2.mul_ulp(fb)),
                ]
            };
            let ([va, aa], [vb, ab]) = (ja.d, jb.d);
            // first order: the tent of the end bounds and the gap's Lipschitz bound
            let (lip, _) = length_bounds(gap(va, vb, da, db));
            let first = Ivl::from(n0.above)
                .add_ulp(Ivl::from(n1.above))
                .add_ulp(Ivl::from(lip))
                .mul_ulp(Ivl::from(0.5))
                .hi;
            if first <= radius {
                continue;
            }
            // second order, where both curves are C1 over their stretches: the gap's chord
            // between the ends, and its second derivative over the piece
            if ja.c1 && jb.c1 {
                let (m2, _) = length_bounds(gap(aa, ab, da.mul_ulp(da), db.mul_ulp(db)));
                let second = Ivl::from(n0.above.max(n1.above))
                    .add_ulp(Ivl::from(m2).mul_ulp(Ivl::from(0.125)))
                    .hi;
                if second <= radius {
                    continue;
                }
            }
            pieces += 1;
            let mid = 0.5 * (n0.l + n1.l);
            if pieces > MAX_PIECES || !(n0.l < mid && mid < n1.l) {
                return Ok(false);
            }
            // the new node: this curve at the path's fraction, the other at the foot of
            // that point on its piece's stretch, which only steers the path
            let ta = along(mid, s0, e0);
            let straight = along(mid, s1, e1).clamp(sb.0, sb.1);
            let tb = if sb.0 < sb.1 {
                steer_foot(other, sb, self.point(ta), straight)
            } else {
                straight
            };
            let nm = node(mid, [ta, tb]);
            stack.push((nm, n1));
            stack.push((n0, nm));
        }
        Ok(true)
    }

    /// Where this curve over `interval` and `other` over `other_interval` run together
    /// within `radius` (module docs, "A seam, a run and a loop"). Each curve's two ends are
    /// dropped on the other, and those within `radius` bound the run. The run is then tried
    /// with [`Curve::proved_together`]. An infinite end of an interval has no point, so it
    /// bounds no run.
    ///
    /// # Errors
    ///
    /// [`Degenerate::Radius`] for a radius not above zero, and [`CurveError::NotFinite`]
    /// for one not finite. Also those of [`Curve::proved_near`].
    pub fn proved_overlap(
        &self,
        interval: &Extent1d,
        other: &Self,
        other_interval: &Extent1d,
        radius: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Overlap, CurveError> {
        if !radius.is_finite() {
            return Err(CurveError::NotFinite(Part::Radius));
        }
        if radius <= 0.0 {
            return Err(CurveError::Degenerate(Degenerate::Radius { radius }));
        }
        let ends = self.end_drops(interval, other, other_interval, radius, budget, stop)?;
        let first = ends.iter().min_by(|a, b| a.0.total_cmp(&b.0));
        let last = ends.iter().max_by(|a, b| a.0.total_cmp(&b.0));
        let (Some(&(t0, s0, p0)), Some(&(t1, s1, p1))) = (first, last) else {
            return Ok(Overlap::Apart);
        };
        let spanning = |x: f64, y: f64| Extent1d::new(x.min(y), x.max(y));
        let (mine, theirs, same_sense) = if (p1 - p0).length() > radius {
            // the run lies between its two ends
            let (Some(mine), Some(theirs)) = (spanning(t0, t1), spanning(s0, s1)) else {
                return Ok(Overlap::Apart);
            };
            (mine, theirs, s0 <= s1)
        } else {
            // its ends are one point: a point of contact, or a loop through it
            let (Some(mine), Some(theirs)) = (
                Extent1d::hull(ends.iter().map(|e| e.0)),
                Extent1d::hull(ends.iter().map(|e| e.1)),
            ) else {
                return Ok(Overlap::Apart);
            };
            match self.loop_along(&mine, other, &theirs, p0, radius, budget, stop)? {
                Some(same_sense) => (mine, theirs, same_sense),
                None => return Ok(Overlap::Apart),
            }
        };
        let fraction = |ivl: &Extent1d, v: f64| {
            let len = ivl.length();
            if len > 0.0 {
                (v - ivl.min()) / len
            } else {
                0.0
            }
        };
        let run = Run {
            intervals: [mine, theirs],
            fractions: [
                [
                    fraction(interval, mine.min()),
                    fraction(interval, mine.max()),
                ],
                [
                    fraction(other_interval, theirs.min()),
                    fraction(other_interval, theirs.max()),
                ],
            ],
            same_sense,
        };
        Ok(
            if self.proved_together(&mine, other, &theirs, radius, &[], budget, stop)? {
                Overlap::Proved(run)
            } else {
                Overlap::Unproved(run)
            },
        )
    }

    /// Each end of this curve over `interval` and of `other` over `other_interval` that lies
    /// within `radius` of the other curve: (this curve's parameter, the other's, the end).
    /// An infinite end has no point and is left out.
    fn end_drops(
        &self,
        interval: &Extent1d,
        other: &Self,
        other_interval: &Extent1d,
        radius: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<(f64, f64, Point3)>, CurveError> {
        let mut ends: Vec<(f64, f64, Point3)> = Vec::new();
        for t in [interval.min(), interval.max()] {
            let p = self.point(t);
            if t.is_finite()
                && let Some((s, d)) = foot_on(other, other_interval, p, budget, stop)?
                && d <= radius
            {
                ends.push((t, s, p));
            }
        }
        for s in [other_interval.min(), other_interval.max()] {
            let q = other.point(s);
            if s.is_finite()
                && let Some((t, d)) = foot_on(self, interval, q, budget, stop)?
                && d <= radius
            {
                ends.push((t, s, q));
            }
        }
        Ok(ends)
    }

    /// Whether this curve over `mine`, whose ends both lie at `at` to `radius`, is a loop
    /// along `other` over `theirs`. Its middle must leave the ball of `radius` about `at`
    /// and lie within `radius` of `other`. Returns `Some` with whether `other` runs the
    /// loop's way there (by their tangents at the middle and its foot), and `None` for a
    /// point of contact, a loop away from `other`, or a failed drop.
    #[allow(clippy::too_many_arguments)]
    fn loop_along(
        &self,
        mine: &Extent1d,
        other: &Self,
        theirs: &Extent1d,
        at: Point3,
        radius: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<bool>, CurveError> {
        let middle = mine.mid();
        let j = self.jet::<1>(middle, Approach::Above);
        if (j.point - at).length() <= radius {
            return Ok(None);
        }
        let Some((s, d)) = foot_on(other, theirs, j.point, budget, stop)? else {
            return Ok(None);
        };
        if d.is_nan() || d > radius {
            return Ok(None);
        }
        let dq = other.jet::<1>(s, Approach::Above).d[0];
        Ok(Some(j.d[0].dot(dq) > 0.0))
    }

    /// Whether the two curves are proved to share no point. A pair of parameter ranges is
    /// set aside only when the boxes of [`Curve::enclose_over`] separate on a coordinate
    /// axis. Otherwise the range with the larger box is halved, to a depth of `2 DEPTH` and
    /// [`MAX_PIECES`] pairs in all. `false` proves nothing. An interval past a bounded
    /// domain, or one not finite, is not tried.
    ///
    /// # Errors
    ///
    /// [`CurveError::Stopped`] when `stop` is set.
    pub fn proved_disjoint(
        &self,
        interval: Extent1d,
        other: &Self,
        other_interval: Extent1d,
        stop: &Stop,
    ) -> Result<bool, CurveError> {
        self.proved_apart(interval, other, other_interval, Length::ZERO, stop)
    }

    /// Whether the two curves are proved to share no point and to be at least `gap` apart
    /// everywhere: as [`Curve::proved_disjoint`], a pair of ranges set aside only when its
    /// boxes are `gap` apart along a coordinate axis, or its hulls along the line between
    /// their centroids or its parts square to their chords (`hulls_apart`, the pin's
    /// `on_face::apart`). `false` proves nothing, a NaN `gap` included.
    ///
    /// # Errors
    ///
    /// [`CurveError::Stopped`] when `stop` is set.
    pub fn proved_apart(
        &self,
        interval: Extent1d,
        other: &Self,
        other_interval: Extent1d,
        gap: Length,
        stop: &Stop,
    ) -> Result<bool, CurveError> {
        let free = &mut Budget::unlimited();
        self.proved_apart_within(interval, other, other_interval, gap, free, stop)
    }

    /// [`Curve::proved_apart`] on `budget`: each pair of ranges is paid for, by the enclosures it
    /// makes, and the stop heard, before it is read.
    ///
    /// # Errors
    ///
    /// [`CurveError::Exhausted`] when `budget` runs out, [`CurveError::Stopped`] when `stop` is
    /// set: neither says anything of the curves.
    pub fn proved_apart_within(
        &self,
        interval: Extent1d,
        other: &Self,
        other_interval: Extent1d,
        gap: Length,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, CurveError> {
        let units = |c: &Self| match c {
            Self::Nurbs(n) => enclosure_units(c) + n.points().len() as u64 / 16,
            _ => 1,
        };
        let units = [units(self), units(other)];
        let gap = gap.mm();
        let clear = |p: &Ivl, q: &Ivl| p.hi < q.lo && round_down(q.lo - p.hi) >= gap;
        for (curve, d) in [(self, interval), (other, other_interval)] {
            let (lo, hi) = natural(curve);
            if !(d.min().is_finite() && d.max().is_finite())
                || d.min() < lo
                || d.max() > hi
                || d.min() >= d.max()
            {
                return Ok(false);
            }
        }
        let mut work = vec![(interval, other_interval, 0_usize, [None, None])];
        let mut visits = 0;
        while let Some((a, b, depth, [ha, hb])) = work.pop() {
            stop.check()?;
            visits += 1;
            if visits > MAX_PIECES {
                return Ok(false);
            }
            let made = |h: &Option<Rc<Held>>, u: u64| if h.is_some() { 0 } else { u };
            budget.charge(made(&ha, units[0]) + made(&hb, units[1]))?;
            let ha = ha.unwrap_or_else(|| Held::of(self, a));
            let hb = hb.unwrap_or_else(|| Held::of(other, b));
            let (x, y) = (ha.boxed, hb.boxed);
            let axes = [(x.x, y.x), (x.y, y.y), (x.z, y.z)];
            if axes.iter().any(|(p, q)| !p.is_finite() || !q.is_finite()) {
                return Ok(false);
            }
            if axes.iter().any(|(p, q)| clear(p, q) || clear(q, p)) {
                continue;
            }
            // the hulls apart along a direction the boxes do not see: near-parallel pieces
            // side by side, whose boxes overlap however short they are
            if let (Some(pa), Some(pb)) = (ha.hull(self, a), hb.hull(other, b))
                && hulls_apart(pa, pb).is_some_and(|d| d >= gap)
            {
                continue;
            }
            // twice the one-parameter depth allows alternating splits of both curves
            if depth >= 2 * DEPTH {
                return Ok(false);
            }
            let size2 = |c: [Ivl; 3]| c.iter().map(|v| (v.hi - v.lo) * (v.hi - v.lo)).sum::<f64>();
            let split_first = size2([x.x, x.y, x.z]) >= size2([y.x, y.y, y.z]);
            let domain = if split_first { a } else { b };
            let mid = domain.mid();
            if !(domain.min() < mid && mid < domain.max()) {
                return Ok(false);
            }
            for (u, v) in [(domain.min(), mid), (mid, domain.max())] {
                let Some(piece) = Extent1d::new(u, v) else {
                    return Ok(false);
                };
                work.push(if split_first {
                    (piece, b, depth + 1, [None, Some(Rc::clone(&hb))])
                } else {
                    (a, piece, depth + 1, [Some(Rc::clone(&ha)), None])
                });
            }
        }
        Ok(true)
    }

    /// A cone that holds every tangent direction of this curve over `[a, b]` (`a < b`),
    /// from its hull points. The tangent of a Bezier piece with positive weights is a
    /// combination, with non-negative coefficients, of the differences `P_j - P_i`
    /// (`i < j`) of its control points (Floater, "Derivatives of rational Bezier curves",
    /// CAGD 9, 1992). So the cone about the chord that holds those differences holds the
    /// tangent. Each difference is widened by the `asin` of its points' rounding over its
    /// length. A difference no longer than its rounding has no direction known (a circle's
    /// piece that ends one rounding past a quarter turn): a circle or ellipse takes its end
    /// tangents then. A NURBS curve's end piece all of whose differences are that short
    /// (`[a, b]` ends within the rounding of a knot, row `PF2521`) is one point with the
    /// knot: it is left out, and its points' spread is added to the rounding, so the ends
    /// and every chord from its points are held as a rounded point's are. Its own tangent
    /// (across a knot the curve may turn at) is not held: it matters only to two points
    /// closer than the rounding, which are one point. An end piece longer than that but still
    /// too short to tell its directions is read on a longer piece of its own knot span
    /// ([`Self::lengthen_ends`], row `PF6126`). Returns `None` for a piece of no
    /// length, such a difference on another curve, or a cone of a quarter turn or more.
    #[must_use]
    pub fn tangent_cone(&self, a: f64, b: f64) -> Option<TangentCone> {
        if !(a.is_finite() && b.is_finite() && a < b) {
            return None;
        }
        let cuts = hull_breaks(self, a, b)?;
        let mut pieces = Vec::with_capacity(cuts.len());
        for (&x, &y) in cuts.iter().zip(cuts.iter().skip(1)) {
            pieces.push(piece_points(self, x, y)?);
        }
        let mut rounding = pieces.iter().fold(0.0_f64, |m, (_, e)| m.max(*e)) * 3.0_f64.sqrt();
        // whether the piece at each end is still the one a knot cut off there
        let mut cut_off = [pieces.len() > 1; 2];
        if matches!(self, Self::Nurbs(_)) {
            let spread = |points: &[Point3]| {
                points
                    .iter()
                    .flat_map(|p| points.iter().map(move |q| (*q - *p).length()))
                    .fold(0.0_f64, f64::max)
            };
            let mut extra = 0.0_f64;
            for at_end in [false, true] {
                let end = if at_end {
                    pieces.len().wrapping_sub(1)
                } else {
                    0
                };
                let s = pieces.get(end).map_or(f64::INFINITY, |(p, _)| spread(p));
                if pieces.len() > 1 && s <= 2.0 * rounding {
                    extra = extra.max(s + 2.0 * rounding);
                    pieces.remove(end);
                    if let Some(c) = cut_off.get_mut(usize::from(at_end)) {
                        *c = false;
                    }
                }
            }
            rounding += extra;
        }
        let first = *pieces.first()?.0.first()?;
        let last = *pieces.last()?.0.last()?;
        rounding = self.lengthen_ends(&mut pieces, [a, b], cut_off, rounding)?;
        let chord = last - first;
        let length = chord.length();
        if length.is_nan() || length <= 2.0 * rounding {
            return None;
        }
        let axis = chord * (1.0 / length);
        // the chord's own direction, to its rounding
        let own = fmath::asin((2.0 * rounding / length).min(1.0));
        let mut half_angle = own;
        for (points, _) in &pieces {
            for (i, &p) in points.iter().enumerate() {
                for &q in points.iter().skip(i + 1) {
                    let d = q - p;
                    let len = d.length();
                    if len.is_nan() || len <= 2.0 * rounding {
                        let half_angle = conic_half_angle(self, a, b, axis)? + own;
                        return (half_angle < FRAC_PI_2).then_some(TangentCone {
                            axis,
                            half_angle,
                            ends: [first, last],
                            rounding,
                        });
                    }
                    let wide = angle(axis, d) + fmath::asin((2.0 * rounding / len).min(1.0)) + own;
                    half_angle = half_angle.max(wide * (1.0 + gamma(8)));
                }
            }
        }
        if half_angle.is_nan() || half_angle >= FRAC_PI_2 {
            return None;
        }
        Some(TangentCone {
            axis,
            half_angle,
            ends: [first, last],
            rounding,
        })
    }

    /// The end pieces of a NURBS curve over `[a, b]`, each cut off by a knot, that are shorter
    /// than [`SHORT`] roundings, read again on a longer piece of the same knot span: the knot
    /// stays, the other end moves out towards the span's other knot. The longer piece holds the
    /// short one, so a cone of its differences holds the short one's tangents, and its
    /// differences' directions are not lost to their rounding. Without it a rail whose interval
    /// started `1e-14` before its joint's knot had no cone, and two rails that meet at their
    /// ends alone were not proved to (row `PF6126`). `cut_off`: which ends' pieces a knot cut off
    /// and are still there. The rounding of all the pieces.
    fn lengthen_ends(
        &self,
        pieces: &mut [(Vec<Point3>, f64)],
        [a, b]: [f64; 2],
        cut_off: [bool; 2],
        rounding: f64,
    ) -> Option<f64> {
        let Self::Nurbs(n) = self else {
            return Some(rounding);
        };
        let ks = n.knots();
        let mut widest = rounding;
        let [at_a, at_b] = cut_off;
        // the knot that cuts each end's piece off, and its span's other knot
        let above = ks.partition_point(|&u| u <= a);
        let below = ks.partition_point(|&u| u < b);
        let at = |i: Option<usize>| i.and_then(|i| ks.get(i)).copied();
        let ends = [
            (at_a, 0, a, at(Some(above)), at(above.checked_sub(1))),
            (
                at_b,
                pieces.len().saturating_sub(1),
                b,
                at(below.checked_sub(1)),
                at(Some(below)),
            ),
        ];
        for (cut_off, i, end, knot, far) in ends {
            let (Some(piece), Some(knot), Some(far)) = (pieces.get_mut(i), knot, far) else {
                continue;
            };
            let length = match (piece.0.first(), piece.0.last()) {
                (Some(&p), Some(&q)) => (q - p).length(),
                _ => continue,
            };
            let enough = SHORT * rounding;
            if !(cut_off && length > 0.0 && length < enough) || far == end {
                continue;
            }
            let out = knot + (end - knot) * (enough / length);
            let out = if far < knot {
                out.max(far)
            } else {
                out.min(far)
            };
            // taken only where the longer piece holds the short one and stays in its span
            let holds = if far < knot {
                far <= out && out <= end && end < knot
            } else {
                knot < end && end <= out && out <= far
            };
            if !holds {
                continue;
            }
            let (points, e) = piece_points(self, out.min(knot), out.max(knot))?;
            widest = widest.max(e * 3.0_f64.sqrt());
            *piece = (points, e);
        }
        Some(widest)
    }

    /// The parameters that cut `[a, b]` so that each piece has one hull: a NURBS curve's
    /// knots, a circle or ellipse every quarter turn. Returns `None` for an interval not
    /// finite or reversed, and on a circle or ellipse for one of thousands of quarter turns or
    /// so far from zero (`2^48` of them) that its quarters are not told apart.
    #[must_use]
    pub fn hull_breaks(&self, a: f64, b: f64) -> Option<Vec<f64>> {
        hull_breaks(self, a, b)
    }

    /// Points whose convex hull holds this curve over `[a, b]`, break by break ([`Self::hull_breaks`]):
    /// a NURBS curve's enclosed control points, a conic piece's ends and its tangent corner.
    /// The second value bounds, per coordinate, how far each returned point may lie from the
    /// exact hull point. Returns `None` where the interval is not finite or ordered, or a
    /// piece has no hull.
    #[must_use]
    pub fn hull_points(&self, a: f64, b: f64) -> Option<(Vec<Point3>, f64)> {
        hull_points(self, a, b)
    }

    /// The control points `(w (p - about), w)` of this curve over `[a, b]`, a piece between two of its
    /// hull breaks ([`Self::hull_breaks`]), each enclosed: a NURBS curve's Bezier points there, a
    /// conic's ends and its tangent corner, a line's ends. The piece is their Bezier curve and can be
    /// halved as one by de Casteljau, with no parameter of this curve read. The parameter along it need
    /// not be this curve's.
    ///
    /// Costs what [`enclosure_units`](crate::enclosure_units) says, and is not charged here. `None` for
    /// `a` not below `b`, a range past the knot span `a` starts, a piece with no hull, and a weight that may not be above zero.
    #[must_use]
    pub fn hull_controls(&self, a: f64, b: f64, about: Point3) -> Option<Vec<([Ivl; 3], Ivl)>> {
        // both comparisons are false for a NaN
        if !(a < b && a.is_finite() && b.is_finite()) {
            return None;
        }
        if let Self::Nurbs(n) = self {
            let s = n.knot_vector().span(a, Approach::Above).ok()?;
            // the span's own points say nothing past its end
            if n.knots().get(s + 1).is_none_or(|&end| end < b) {
                return None;
            }
            let held = controls(n, s, a, b, Some(about.to_array()))?;
            let all = held.into_iter();
            return all
                .map(|c| above(c.w.lo, 0.0).then_some((c.p, c.w)))
                .collect();
        }
        let one = Ivl::from(1.0);
        let (x, y) = (Ivl::from(a), Ivl::from(b));
        let mut held = vec![(self.point_over(x), one)];
        if !matches!(self, Self::Line(_)) {
            held.push(conic_corner(self, x, y)?);
        }
        held.push((self.point_over(y), one));
        let from = |p: Point3<Ivl>, w: Ivl| {
            let d = [
                p.x - Ivl::from(about.x),
                p.y - Ivl::from(about.y),
                p.z - Ivl::from(about.z),
            ];
            (d.map(|x| x * w), w)
        };
        Some(held.into_iter().map(|(p, w)| from(p, w)).collect())
    }

    /// [`Self::hull_points`] piece by piece, each given to `piece` with its rounding as it is made and
    /// charged before: one unit for each cut there may be before any is listed, and
    /// [`enclosure_units`](crate::enclosure_units) for each piece, whether it has a hull or not. The stop is
    /// asked for before each piece. So a trim over many knots never holds more than one piece's points, and
    /// once the cuts are listed, which is one block, it ends within one piece of its budget or a stop. `piece`
    /// answers whether to go on; `Some(false)` says it
    /// ended the walk. `None` where the interval is not finite or ordered, or a piece has no hull: pieces
    /// before that one were given.
    ///
    /// # Errors
    ///
    /// [`CurveError::Exhausted`] and [`CurveError::Stopped`], and no other.
    pub fn walk_hull(
        &self,
        a: f64,
        b: f64,
        budget: &mut Budget,
        stop: &Stop,
        mut piece: impl FnMut(&[Point3], f64) -> bool,
    ) -> Result<Option<bool>, CurveError> {
        let Some(cuts) = charged_breaks(self, a, b, budget, stop)? else {
            return Ok(None);
        };
        let units = enclosure_units(self);
        let mut points = Vec::new();
        // one point where the interval is one
        let nexts = cuts.iter().skip(1).chain((cuts.len() == 1).then_some(&a));
        for (&x, &y) in cuts.iter().zip(nexts) {
            budget.charge(units)?;
            stop.check()?;
            points.clear();
            let Some(rounding) = append_piece(&mut points, self, x, y) else {
                return Ok(None);
            };
            if !piece(&points, rounding) {
                return Ok(Some(false));
            }
        }
        Ok(Some(true))
    }

    /// An upper bound on how far any point of this curve over `[a, b]` lies from the segment
    /// from `p` to `q`: the largest distance from the segment of its hull points
    /// ([`Self::hull_points`]), each widened by its rounding. The distance to a segment is
    /// convex, so its largest over the hull is at least its largest over the piece; for a
    /// line it is the larger of its two ends'. Returns `None` where the piece has no hull or
    /// the bound is not finite.
    #[must_use]
    pub fn farthest_from_segment(&self, a: f64, b: f64, p: Point3, q: Point3) -> Option<f64> {
        // A clamped span can now have much smaller rounding than its
        // clipped neighbour. As in near_segment, apply each piece's
        // rounding only to its own hull, then take the maximum.
        let cuts = hull_breaks(self, a, b)?;
        let nexts = cuts.iter().skip(1).chain((cuts.len() == 1).then_some(&a));
        let mut points = Vec::new();
        let mut bound = 0.0_f64;
        for (&x, &y) in cuts.iter().zip(nexts) {
            points.clear();
            let rounding = append_piece(&mut points, self, x, y)?;
            let d = farthest(&points, rounding, p, q);
            if !d.is_finite() {
                return None;
            }
            bound = bound.max(d);
        }
        Some(bound)
    }

    /// [`Self::farthest_from_segment`] where that is at most `radius`, a piece whose hull reaches
    /// farther halved until its halves' hulls do not: the largest of the pieces' bounds. `None`
    /// where the curve is not proved that near: a point of it stands farther, or
    /// [`DEPTH`] halvings of a piece or [`MAX_PIECES`] in all do not tell. Charged as [`Self::walk_hull`]
    /// is: the cuts before any is listed, then each piece before its hull is made, the stop
    /// asked for each time.
    ///
    /// # Errors
    ///
    /// [`CurveError::Exhausted`] and [`CurveError::Stopped`], and no other.
    pub fn near_segment(
        &self,
        interval: &Extent1d,
        [p, q]: [Point3; 2],
        radius: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, CurveError> {
        let (a, b) = (interval.min(), interval.max());
        let Some(cuts) = charged_breaks(self, a, b, budget, stop)? else {
            return Ok(None);
        };
        let units = enclosure_units(self);
        // one point where the interval is one
        let nexts = cuts.iter().skip(1).chain((cuts.len() == 1).then_some(&a));
        let (mut points, mut halves) = (Vec::new(), Vec::new());
        let (mut far, mut halved) = (0.0_f64, 0_usize);
        for (&x, &y) in cuts.iter().zip(nexts) {
            halves.push((x, y, DEPTH));
            while let Some((x, y, depth)) = halves.pop() {
                budget.charge(units)?;
                stop.check()?;
                points.clear();
                let Some(rounding) = append_piece(&mut points, self, x, y) else {
                    return Ok(None);
                };
                let d = farthest(&points, rounding, p, q);
                if d <= radius {
                    far = far.max(d);
                    continue;
                }
                let mid = 0.5 * (x + y);
                halved += 1;
                // no halving brings a point of the curve nearer
                if depth == 0
                    || halved > MAX_PIECES
                    || !(x < mid && mid < y)
                    || segment_distance(self.point(mid), p, q) > radius
                {
                    return Ok(None);
                }
                halves.push((mid, y, depth - 1));
                halves.push((x, mid, depth - 1));
            }
        }
        Ok(Some(far))
    }

    /// A segment and a radius that enclose the piece of this curve over `[a, b]`: every
    /// point of the piece lies within the radius of the segment between the returned points
    /// (module docs, "A tube"), rounding included (the pin's `Curve::piece_tube`, #19680, read
    /// by its seam-strip proof). Returns `None` where the interval is not finite or ordered,
    /// or the piece has no hull.
    #[must_use]
    pub fn piece_tube(&self, a: f64, b: f64) -> Option<([Point3; 2], f64)> {
        tube(self, a, b).map(|t| ([t.a, t.b], t.rho))
    }

    /// A ball that holds the piece of this curve over `[a, b]`. Its centre is the middle of
    /// the piece's chord. Its radius is half the chord plus the piece's tube radius, with
    /// the rounding of the middle and of the length. Returns `None` where the piece has no
    /// hull.
    #[must_use]
    pub fn piece_ball(&self, a: f64, b: f64) -> Option<(Point3, f64)> {
        let t = tube(self, a, b)?;
        let centre = t.a.midpoint(t.b);
        let half = 0.5 * (t.b - t.a).length();
        let size = t.a.to_vec().length() + t.b.to_vec().length();
        let radius = (half + t.rho + gamma(4) * size) * (1.0 + gamma(4));
        radius.is_finite().then_some((centre, radius))
    }

    /// Whether the whole piece between `a` and `b` (either order) is proved within `reach` of
    /// `p`: it lies in the hull of its control points, and the distance from `p` is convex,
    /// so its largest over those points is its largest over the piece. A piece whose hull
    /// passes `reach` is halved, up to [`BALL_HALVINGS`] deep; one with a point past `reach`,
    /// with no hull or not decided by then is not proved. The comparison is on the computed
    /// distance, as a vertex captures an end. The pin's `speck_on_vertex`, which does not
    /// halve and has no hull for a conic.
    #[must_use]
    pub fn stays_within(&self, a: f64, b: f64, p: Point3, reach: f64) -> bool {
        // A NaN distance is past it.
        let near = |t: f64| self.point(t).distance(p) <= reach;
        if !(near(a) && near(b)) {
            return false;
        }
        let over = (a.min(b), a.max(b));
        a == b || stays(self, over, p, reach, BALL_HALVINGS, &near)
    }

    /// How far along `edge` the crossing of this curve with it is known, enclosed. This
    /// curve at `t` and `edge` at `s` meet at `p`, each known to `tolerance` across itself.
    /// Over a stretch about `p` on which every tangent of this curve makes at least the
    /// angle `theta` with every tangent of `edge`, a curve moved by `tolerance` moves the
    /// crossing by at most `tolerance / sin theta` along the edge. The stretch is a
    /// parameter window about `t` and `s`, widened by fours until that reach lies inside
    /// what both windows cover, at most [`CROSSING_WINDOWS`] times. Returns `None` where no
    /// window proves a reach: the curves may run along each other.
    ///
    /// # Errors
    ///
    /// [`CurveError::Stopped`] when `stop` is set.
    pub fn crossing_reach(
        &self,
        t: f64,
        edge: &Self,
        s: f64,
        p: Point3,
        tolerance: f64,
        stop: &Stop,
    ) -> Result<Option<f64>, CurveError> {
        if !(tolerance > 0.0 && tolerance.is_finite() && t.is_finite() && s.is_finite()) {
            return Ok(None);
        }
        let (Some(v_c), Some(v_e)) = (speed(self, t), speed(edge, s)) else {
            return Ok(None);
        };
        let mut width = 4.0 * tolerance;
        for _ in 0..CROSSING_WINDOWS {
            stop.check()?;
            let mut cones = Vec::with_capacity(2);
            for (c, at, v) in [(self, t, v_c), (edge, s, v_e)] {
                let (dlo, dhi) = natural(c);
                let h = width / v;
                let (lo, hi) = ((at - h).max(dlo), (at + h).min(dhi));
                let Some(cone) = c.tangent_cone(lo, hi) else {
                    return Ok(None);
                };
                // how far from `p` the window is sure to hold the curve
                let cos = fmath::cos(cone.half_angle);
                let mut covered = f64::INFINITY;
                for (end, limit, bound) in [(cone.ends[0], lo, dlo), (cone.ends[1], hi, dhi)] {
                    if (limit - bound).abs() > 0.0 {
                        let reach = ((end - p).length() - cone.rounding) * cos * (1.0 - gamma(8));
                        covered = covered.min(reach);
                    }
                }
                cones.push((cone, covered));
            }
            let [(cone_c, covered_c), (cone_e, covered_e)] = cones.as_slice() else {
                return Ok(None);
            };
            // the angle between the two axes as lines, less both cones
            let between = angle(cone_c.axis, cone_e.axis);
            let acute = between.min(PI - between);
            let theta = acute * (1.0 - gamma(8)) - cone_c.half_angle - cone_e.half_angle;
            if theta > 0.0 {
                let reach = tolerance / fmath::sin(theta) * (1.0 + gamma(8));
                if reach <= covered_c.min(*covered_e) {
                    return Ok(Some(reach));
                }
            }
            width *= 4.0;
        }
        Ok(None)
    }

    /// How far this curve strays from the line through `p` along `along`, enclosed over the
    /// curve from `s` out to `reach` from `p` either way. `along` is a tangent of the curve
    /// at `s`, and `p` a point near the curve there. On each side of `s` a parameter window
    /// is widened until it is sure to hold the curve out to `reach` from `p`, or until it
    /// ends at the end of the domain. Every point `q` of the window lies in the window's
    /// tangent cone from the curve's point `c` at `s`. So `q - c` makes at most `phi` with
    /// the line, where `phi` is the angle between the axis and `along` (as lines) plus the
    /// cone's half angle. A point within `reach` of `p` is then within
    /// `|c - p| + (reach + |c - p|) sin phi` of the line. Returns `None` where a window has
    /// no cone, none holds the reach, or `phi` reaches a quarter turn.
    ///
    /// # Errors
    ///
    /// [`CurveError::Stopped`] when `stop` is set.
    pub fn stray_from_line(
        &self,
        s: f64,
        along: Vec3,
        p: Point3,
        reach: f64,
        stop: &Stop,
    ) -> Result<Option<f64>, CurveError> {
        let finite = [s, reach, along.x, along.y, along.z, p.x, p.y, p.z]
            .iter()
            .all(|v| v.is_finite());
        if !(finite && reach > 0.0 && along.length() > 0.0) {
            return Ok(None);
        }
        let (dlo, dhi) = natural(self);
        let Some(speed) = speed(self, s) else {
            return Ok(None);
        };
        let mut stray = 0.0_f64;
        for upper in [false, true] {
            let mut width = 1.25 * reach;
            let mut held = None;
            for _ in 0..CROSSING_WINDOWS {
                stop.check()?;
                let h = width / speed;
                let (lo, hi) = if upper {
                    (s, (s + h).min(dhi))
                } else {
                    ((s - h).max(dlo), s)
                };
                if lo >= hi {
                    if (upper && s >= dhi) || (!upper && s <= dlo) {
                        // `s` is the domain's end on this side: no curve beyond it
                        held = Some(None);
                        break;
                    }
                    width *= 4.0;
                    continue;
                }
                let Some(cone) = self.tangent_cone(lo, hi) else {
                    return Ok(None);
                };
                let (near, far, far_t, bound) = if upper {
                    (cone.ends[0], cone.ends[1], hi, dhi)
                } else {
                    (cone.ends[1], cone.ends[0], lo, dlo)
                };
                let covered = if (far_t - bound).abs() > 0.0 {
                    ((far - p).length() - cone.rounding)
                        * fmath::cos(cone.half_angle)
                        * (1.0 - gamma(8))
                } else {
                    f64::INFINITY
                };
                if covered >= reach {
                    held = Some(Some((cone, near)));
                    break;
                }
                width *= 4.0;
            }
            let Some(window) = held else {
                return Ok(None);
            };
            let Some((cone, near)) = window else {
                continue;
            };
            let between = angle(cone.axis, along);
            let acute = between.min(PI - between);
            let phi = (acute + cone.half_angle) * (1.0 + gamma(8)) + gamma(8);
            if phi.is_nan() || phi >= FRAC_PI_2 {
                return Ok(None);
            }
            let off = ((near - p).length() + cone.rounding) * (1.0 + gamma(4));
            let side =
                (off + (reach + off) * fmath::sin(phi)) * (1.0 + gamma(4)) + gamma(4) * reach;
            stray = stray.max(side);
        }
        Ok((!stray.is_nan()).then_some(stray))
    }
}

#[cfg(test)]
#[path = "proximity_tests.rs"]
mod tests;
