// Written for solidcorex. Apache-2.0.
//! The one curve two edges on different curves become when the vertex between them goes
//! ([`Draft::join_curves_at`](super::Draft::join_curves_at)): the pin's
//! `DeleteTopologicalVertex` (`topology/brep/p5.rs`, `prepare_vertex_join` with
//! `join_copied_curves`, `exact_bspline_of_edge` and `remove_join_knot`).
//!
//! The pin keeps the longer edge (its five-step polygon length, `approximate_length(.., 5,
//! ..)`) and joins the shorter one's curve onto the longer one's by the longer one's kind:
//!
//! - **a line** takes a straight curve on it: the line is kept, run on to the far end of
//!   the other (`Line::join_with`: the common point within the gap of the chord between
//!   the two far ends); any other curve is not joined;
//! - **a circle or ellipse** takes an arc of the same conic: the conic is kept, run on to
//!   the other's far end (`Ellipse::join_with`: radii, centre, normal and, for an ellipse,
//!   axes within the gap); any other curve is not joined;
//! - **a parabola** takes a piece of the same parabola on another record, a rounding apart: the
//!   pieces a tapered extrusion's stages write (scx's own, row `PF13947`: on a cone or a plane the
//!   kept parabola has exact pcurves, and a spline of it has none). Any other curve goes on as next;
//! - **any other kind** (a NURBS curve, and the open conics, which are B-spline kinds
//!   there) is joined as B-splines: both curves' exact nets over their edges joined end to
//!   start, the joint knot taken out where the two pieces are one span, and a joined curve
//!   that is a line or a circular arc read back as one (`create_analytic_curve`: the arc
//!   proved within the pin's scaled zero, [`Curve::as_arc`]).
//!
//! Where the two edges are on one curve value the pin's coincidence branch extends the
//! interval; here that is [`Draft::join_edges_at`](super::Draft::join_edges_at)'s run-on,
//! used first. The line route takes another curve only when it is exactly straight (a
//! line, or a NURBS curve that is one, [`Curve::as_line`]); the pin's five-sample
//! straightness test of a curved kind is not repeated (no sampled bound is recorded).
//!
//! Each route returns how far the kept curve may lie from the edges it replaces, which
//! grows the joined edge's recorded accuracy.

use std::sync::Arc;

use scx_curve::{Curve, Line, Parabola, enclosure_units};
use scx_num::cert::Method;
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::math::EFF_ZERO;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;

use super::heal::{RUN_ON, Why};

/// The pin's sample count for the edges' lengths (`approximate_length(.., 5, ..)`).
const LENGTH_STEPS: u32 = 5;

/// The share of the join's gap that two edges with no recorded accuracy may be moved by, on a
/// certified bound alone (the pin's `remove_join_knot` constant, `1e-3 * max_gap`). It is asked of
/// the bound, never of two evaluated points: those can round to one far from the origin.
pub(super) const JOINT: f64 = 1e-3;

/// The share of the join's gap that moving one end of a piece onto a knot may take ([`at_knots`]):
/// the four ends of a pair together take half of [`JOINT`], and leave the rest to the joint knot.
const CUT: f64 = JOINT / 8.0;

/// One edge of the pair: its curve and interval.
#[derive(Clone, Copy)]
pub(super) struct Piece<'a> {
    pub curve: &'a Curve,
    pub interval: Extent1d,
}

/// The joined curve, its interval, and a bound on how far it lies from the two curves it
/// replaces.
pub(super) struct Joined {
    pub curve: Curve,
    pub interval: Extent1d,
    pub grown: f64,
    /// The part of `grown` that is a certified bound: the joint knot's removal
    /// ([`NurbsCurve::remove_knot`]), or the whole move of a line or conic.
    pub removed: f64,
    /// What certifies `removed`.
    pub method: Method,
}

/// The curve `first` (running into the vertex) and `second` (running out of it) become,
/// within `gap` (the larger of the edges' and the vertex's accuracies). `recorded` says
/// whether the joined edge keeps a recorded accuracy: without one, no arc is read back.
/// `closes` says the two edges' far ends are one vertex, so the joined edge is a ring.
///
/// # Errors
///
/// [`Why::Curves`] where the longer edge's kind does not take the other's curve (module
/// docs) or the curves are not one conic; [`Why::Interval`] where the ends are further
/// apart than `gap` or the run-on interval is not one.
pub(super) fn join(
    first: Piece,
    second: Piece,
    gap: f64,
    recorded: bool,
    closes: bool,
) -> Result<Joined, Why> {
    let into = length(first) >= length(second);
    let (keep, other) = if into {
        (first, second)
    } else {
        (second, first)
    };
    match keep.curve {
        Curve::Line(l) => onto_line(l, keep.interval, other, into, gap),
        Curve::Circle(_) | Curve::Ellipse(_) => {
            onto_conic(keep, other, into, gap, recorded, closes)
        }
        Curve::Parabola(k) => match onto_parabola((k, keep), other, into, gap, recorded) {
            Some(joined) => Ok(joined),
            None => as_splines(first, second, gap, recorded),
        },
        _ => as_splines(first, second, gap, recorded),
    }
}

/// The polygon length of a piece over [`LENGTH_STEPS`] steps, the pin's estimate.
fn length(p: Piece) -> f64 {
    let (a, b) = (p.interval.min(), p.interval.max());
    let at = |i: u32| {
        p.curve
            .point(a + (b - a) * f64::from(i) / f64::from(LENGTH_STEPS))
    };
    (0..LENGTH_STEPS)
        .map(|i| (at(i + 1) - at(i)).length())
        .sum()
}

/// The ends of `p`: at the vertex, and away from it. `into` says it runs into the vertex.
fn ends(p: Piece, into: bool) -> (Point3, Point3) {
    let (s, e) = (
        p.curve.point(p.interval.min()),
        p.curve.point(p.interval.max()),
    );
    if into { (e, s) } else { (s, e) }
}

/// A bound on the distance between `a` at `s` and `b` at `t`, the points taken exactly: `0`
/// only where they are one.
fn between((a, s): (&Line, f64), (b, t): (&Line, f64)) -> f64 {
    let at =
        |o: f64, d: f64, t: f64| Expansion::of(o).add(&Expansion::of(d).mul(&Expansion::of(t)));
    let [o, d, q, e] = [
        a.origin() - Point3::new(0.0, 0.0, 0.0),
        a.direction(),
        b.origin() - Point3::new(0.0, 0.0, 0.0),
        b.direction(),
    ]
    .map(|v| [v.x, v.y, v.z]);
    let apart: [f64; 3] = core::array::from_fn(|i| {
        let [o, d, q, e] = [&o, &d, &q, &e].map(|v| v.get(i).copied().unwrap_or(f64::NAN));
        let off = at(o, d, s).sub(&at(q, e, t));
        if off.sign() == 0 {
            0.0
        } else {
            off.enclosure().mag()
        }
    });
    norm3_upper(apart)
}

/// The distance from `q` to the line through `a` along `d`.
fn off_line(q: Point3, a: Point3, d: Vec3) -> f64 {
    let n = d.dot(d);
    if n == 0.0 {
        return (q - a).length();
    }
    let w = q - a;
    (w - d * (w.dot(d) / n)).length()
}

/// A bound on how far `other`'s point at `t` stands from `l`'s at `s`: exact between two lines
/// ([`between`]), else enclosed.
fn off_end((l, s): (&Line, f64), other: Piece, t: f64) -> f64 {
    if let Curve::Line(o) = other.curve {
        return between((l, s), (o, t));
    }
    let [p, q] = [(&Curve::Line(*l), s), (other.curve, t)].map(|(c, t)| c.point_over(Ivl::from(t)));
    (p - q).norm().hi
}

/// The line `l` over `interval` run on over a straight `other` (`Line::join_with`). `into`
/// says the kept line runs into the vertex.
fn onto_line(
    l: &Line,
    interval: Extent1d,
    other: Piece,
    into: bool,
    gap: f64,
) -> Result<Joined, Why> {
    if other.curve.as_line().is_none() {
        return Err(Why::Curves);
    }
    let keep = Piece {
        curve: &Curve::Line(*l),
        interval,
    };
    let (common, far_keep) = ends(keep, into);
    let (common_other, far) = ends(other, !into);
    if (common - common_other).length() > gap {
        return Err(Why::Interval);
    }
    // collinear: the common point within the gap of the chord between the far ends
    if off_line(common, far_keep, far - far_keep) > gap {
        return Err(Why::Curves);
    }
    let d = l.direction();
    let t = (far - l.origin()).dot(d) / d.dot(d);
    let run = if into {
        (t > interval.max()).then(|| Extent1d::new(interval.min(), t))
    } else {
        (t < interval.min()).then(|| Extent1d::new(t, interval.max()))
    };
    let over = run.flatten().ok_or(Why::Interval)?;
    // the kept piece stays. The other's segment is laid on the run-on, end to end: two segments
    // stand no further apart than the farther of their ends
    let (from, to) = if into {
        (interval.max(), over.max())
    } else {
        (interval.min(), over.min())
    };
    let (s, e) = (other.interval.min(), other.interval.max());
    let (near, end) = if into { (s, e) } else { (e, s) };
    let grown = off_end((l, from), other, near).max(off_end((l, to), other, end));
    Ok(Joined {
        curve: Curve::Line(*l),
        interval: over,
        grown,
        removed: grown,
        method: Method::Interval,
    })
}

/// A circle or ellipse as `centre + a cos t x + b sin t y`, `y` carrying its sense.
struct Conic {
    centre: Point3,
    x: Vec3,
    y: Vec3,
    z: Vec3,
    a: f64,
    b: f64,
}

fn conic(c: &Curve) -> Option<Conic> {
    let (frame, a, b, sense) = match c {
        Curve::Circle(k) => (k.frame(), k.radius().mm(), k.radius().mm(), k.sense()),
        Curve::Ellipse(k) => (k.frame(), k.semi_x().mm(), k.semi_y().mm(), k.sense()),
        _ => return None,
    };
    let s = if sense == Sense::Forward { 1.0 } else { -1.0 };
    Some(Conic {
        centre: frame.origin(),
        x: *frame.x(),
        y: *frame.y() * s,
        z: *frame.z() * s,
        a,
        b,
    })
}

/// The conic of `keep` run on over an arc of the same conic, `other`
/// (`Ellipse::join_with`). `into` says `keep` runs into the vertex.
///
/// Two exact arcs (not `recorded`) of one conic on two records, a rounding apart, join too
/// (row `PF7072`): the whole move is bounded ([`run_gap`]), so the splice records it, as it does
/// a joint knot's removal (PF2139) and under the same share of the gap ([`JOINT`]).
///
/// The run is a whole turn only where the edge `closes` on one vertex. Two far ends that
/// nearly meet are two vertices, and the run stops at its own.
fn onto_conic(
    keep: Piece,
    other: Piece,
    into: bool,
    gap: f64,
    recorded: bool,
    closes: bool,
) -> Result<Joined, Why> {
    let (Some(k), Some(o)) = (conic(keep.curve), conic(other.curve)) else {
        return Err(Why::Curves);
    };
    let radii = (k.a - o.a).abs().max((k.b - o.b).abs());
    let centre = (k.centre - o.centre).length();
    // the same plane, either way round
    let normal = k.z.cross(o.z).length();
    let circular = (k.b - k.a).abs() <= gap;
    let axes = if circular {
        0.0
    } else {
        k.x.cross(o.x).length().max(k.y.cross(o.y).length())
    };
    if radii > gap || centre > gap || normal > gap || axes > gap {
        return Err(Why::Curves);
    }
    let (common, _) = ends(keep, into);
    let (common_other, far) = ends(other, !into);
    if (common - common_other).length() > gap {
        return Err(Why::Interval);
    }
    // the far end's angle on the kept conic, past the kept arc's end at the vertex
    let w = far - k.centre;
    let t = fmath::atan2(w.dot(k.y) / k.b, w.dot(k.x) / k.a);
    let turn = core::f64::consts::TAU;
    let iv = keep.interval;
    // an edge that closes on one vertex runs one whole turn. An exact pair's bound counts what
    // that moves; a recorded pair's run is taken for one only where the far end's angle is one
    // to its rounding
    let whole = |run: f64| closes && (!recorded || (run - turn).abs() <= RUN_ON * turn);
    let run = if into {
        let t = iv.max() + (t - iv.max()).rem_euclid(turn);
        if whole(t - iv.min()) {
            Some(Extent1d::new(iv.min(), iv.min() + turn))
        } else {
            (t > iv.max() && t - iv.min() <= turn).then(|| Extent1d::new(iv.min(), t))
        }
    } else {
        let t = iv.min() - (iv.min() - t).rem_euclid(turn);
        if whole(iv.max() - t) {
            Some(Extent1d::new(iv.max() - turn, iv.max()))
        } else {
            (t < iv.min() && iv.max() - t <= turn).then(|| Extent1d::new(t, iv.max()))
        }
    };
    let interval = run.flatten().ok_or(Why::Interval)?;
    // the kept arc stays; the other's is laid on the run-on, end to end
    let over = if into {
        Extent1d::new(iv.max(), interval.max())
    } else {
        Extent1d::new(interval.min(), iv.min())
    };
    let (grown, missed) = run_gap(&k, over.ok_or(Why::Interval)?, &o, other.interval, into);
    // two ends near each other in space may have a long arc between them (round the tip of a
    // flat ellipse): the arc itself is held to the gap
    if missed > gap || !missed.is_finite() || !grown.is_finite() {
        return Err(Why::Interval);
    }
    Ok(Joined {
        curve: keep.curve.clone(),
        interval,
        grown,
        removed: grown,
        method: Method::Interval,
    })
}

/// The parabola `k` of `keep` run on over a piece of the same parabola, `other`. `into` says `keep`
/// runs into the vertex. `None` where the two are not shown to be one: within `gap`, or without a
/// recorded accuracy within the share of it a joint may take ([`JOINT`]).
///
/// A parabola's point is `o + t^2 u + t w`. At one `t` of `other`'s run, `|t| <= m`, the two are at
/// most `|o - o'| + m^2 |u - u'| + m |w - w'|` apart. Where the pieces meet their parameters differ by
/// a little, and that stretch moves by the greatest speed there, `2 m |u| + |w|`, times it. The
/// origins are taken off each other, so the rounding is of the arms, wherever the curves stand.
fn onto_parabola(
    (k, keep): (&Parabola, Piece),
    other: Piece,
    into: bool,
    gap: f64,
    recorded: bool,
) -> Option<Joined> {
    const U: f64 = f64::EPSILON / 2.0;
    let Curve::Parabola(o) = other.curve else {
        return None;
    };
    let arms = |p: &Parabola| {
        let f = p.focal().mm();
        let side = if p.sense() == Sense::Forward {
            1.0
        } else {
            -1.0
        };
        (*p.frame().x() * f, *p.frame().y() * (2.0 * f * side))
    };
    let ((u, w), (v, z)) = (arms(k), arms(o));
    let (kept, was) = (keep.interval, other.interval);
    let (interval, apart) = if into {
        (
            Extent1d::new(kept.min(), was.max())?,
            was.min() - kept.max(),
        )
    } else {
        (
            Extent1d::new(was.min(), kept.max())?,
            kept.min() - was.max(),
        )
    };
    let runs_on = if into {
        was.max() > kept.max()
    } else {
        was.min() < kept.min()
    };
    let most = [kept, was]
        .iter()
        .flat_map(|i| [i.min().abs(), i.max().abs()])
        .fold(0.0, f64::max);
    let reach = |a: Vec3, b: Vec3| most * most * a.length() + most * b.length();
    let speed = 2.0 * most * u.length().max(v.length()) + w.length().max(z.length());
    let still = (k.frame().origin() - o.frame().origin()).length() + reach(u - v, w - z);
    let rounding = 16.0 * U * (reach(u, w) + reach(v, z) + speed * most);
    let grown = (still + speed * apart.abs() + rounding) * (1.0 + 16.0 * U);
    let allowed = if recorded { gap } else { JOINT * gap };
    // not `>`: a bound that is no number shows nothing
    (runs_on && grown <= allowed).then(|| Joined {
        curve: keep.curve.clone(),
        interval,
        grown,
        removed: grown,
        method: Method::Interval,
    })
}

/// How far conic `a` over `over` and conic `b` over `was` stand apart, run together from start to
/// end, and how much of that is the arc between their ends at the vertex, at `over`'s start where
/// `into`, else its end.
///
/// `b`'s point at `phi + t` is `cb + c' cos t + d' sin t`, its arms turned by the angle `phi` of
/// `a`'s x axis on it, so at one `t` the two are at most `|ca - cb| + hypot(|a1 - c'|, |a2 - d'|)`
/// apart, whatever their radii, planes and axes. Each `t` of `over` is matched to the place on
/// `was` the same share of the way along it, `psi(t)` past `phi + t`, which adds `|psi|` times
/// `b`'s greatest speed at most. `psi` is affine in `t`, so it is largest at an end: at the start
/// it is the angle between the starts (to the nearest turn), and at the end that plus the
/// difference of the two arcs' lengths, no turn taken off. So a gap or an overlap at either end,
/// a run too long or short and a turn too many are each in the bound, by the arc and not by
/// its chord. The centres are taken off each other, so the bound's own rounding is of the radii and
/// angles, wherever the conics stand.
fn run_gap(a: &Conic, over: Extent1d, b: &Conic, was: Extent1d, into: bool) -> (f64, f64) {
    const U: f64 = f64::EPSILON / 2.0;
    let turn = core::f64::consts::TAU;
    let arms = |k: &Conic| (k.x * k.a, k.y * k.b);
    let ((a1, a2), (b1, b2)) = (arms(a), arms(b));
    let phi = fmath::atan2(a1.dot(b2), a1.dot(b1));
    let (sin, cos) = fmath::sin_cos(phi);
    let (c, d) = (b1 * cos + b2 * sin, b2 * cos - b1 * sin);
    let still = (a.centre - b.centre).length() + fmath::hypot((a1 - c).length(), (a2 - d).length());
    let start = was.min() - over.min() - phi;
    let start = start - turn * (start / turn).round();
    let end = start + (was.length() - over.length());
    // the most `b`'s point moves for its angle: its arms' largest stretch
    let speed = (b1.dot(b1).max(b2.dot(b2)) + b1.dot(b2).abs()).sqrt();
    let angles = [over.min(), over.max(), was.min(), was.max()]
        .iter()
        .fold(turn, |s, t| s + t.abs());
    // the angles' few subtractions and turns, and the arms' products
    let rounding = 8.0 * U * (speed * angles + speed + a.a.max(a.b));
    let up = 1.0 + 16.0 * U;
    let joint = if into { start } else { end };
    (
        (still + speed * start.abs().max(end.abs()) + rounding) * up,
        speed * joint.abs() * up,
    )
}

/// A bound on how far an edge on `curve` over both `i0` and `i1`, which runs on from it, stands
/// from the two: the arc between `i0`'s end and `i1`'s start, uncovered or covered twice, by the
/// curve's greatest speed there. `0` only where the two are one parameter.
pub(super) fn run_on_gap(curve: &Curve, i0: Extent1d, i1: Extent1d) -> f64 {
    let (s, t) = (i0.max(), i1.min());
    if s == t {
        return 0.0;
    }
    let shift = s - t;
    if let Some(k) = conic(curve) {
        let turn = core::f64::consts::TAU;
        let whole = (shift / turn).round() * turn;
        // over a turn, the shift, the turn (no double) and the moved end are each rounded
        let rounding = if whole == 0.0 {
            0.0
        } else {
            2.0 * f64::EPSILON * (shift.abs() + whole.abs() + (i1.max() + shift).abs())
        };
        let arc = ((shift - whole).abs() + rounding) * k.a.max(k.b);
        return arc * (1.0 + 4.0 * f64::EPSILON);
    }
    let speed = curve.enclose_jet_over(s.min(t), s.max(t)).d[0].norm().hi;
    shift.abs() * speed * (1.0 + 4.0 * f64::EPSILON)
}

/// Both curves' exact nets joined end to start (`NurbsCurve::joined`), the joint knot taken
/// out where it can be, and a line or a circular arc read back as one (the pin's
/// `create_analytic_curve`, its arc within the scaled zero `EFF_ZERO (1 + |C|∞)` of the
/// point at `0.456789` of the interval, the pin's constants). The arc is read back only
/// onto an edge with a recorded accuracy, which grows by the scaled zero: an exact edge
/// has nowhere to record that the circle is not its curve to the bit, so it keeps the
/// joined B-spline.
///
/// Each piece is cut at its curve's own knot where the joint is within a rounding of one and the
/// cut moves the end by less than a small share of `gap` ([`at_knots`]).
fn as_splines(first: Piece, second: Piece, gap: f64, recorded: bool) -> Result<Joined, Why> {
    let ((first, cut0), (second, cut1)) =
        (at_knots(first, true, gap), at_knots(second, false, gap));
    let cut = cut0 + cut1;
    let (Ok(a), Ok(b)) = (
        first.curve.nurbs_over(first.interval),
        second.curve.nurbs_over(second.interval),
    ) else {
        return Err(Why::Interval);
    };
    let moved = (first.curve.point(first.interval.max())
        - second.curve.point(second.interval.min()))
    .length();
    let joined = a.joined(&b, gap).map_err(|_| Why::Interval)?;
    let (joined, merged) = merge_joint(joined, a.domain().max(), gap);
    let interval = joined.domain();
    let curve = Curve::Nurbs(Arc::new(joined));
    if let Some(line) = curve.as_line() {
        return Ok(Joined {
            curve: Curve::Line(line),
            interval,
            grown: 0.5 * moved + merged + cut,
            removed: merged + cut,
            method: Method::Bernstein,
        });
    }
    let probe = curve.point(interval.min() + 0.456_789 * interval.length());
    let scaled_zero = EFF_ZERO * (1.0 + probe.max_dimension());
    if recorded && let Some((circle, angles)) = curve.as_arc(interval, scaled_zero) {
        return Ok(Joined {
            curve: Curve::Circle(circle),
            interval: angles,
            grown: 0.5 * moved + merged + cut + scaled_zero,
            removed: merged + cut,
            method: Method::Bernstein,
        });
    }
    Ok(Joined {
        curve,
        interval,
        grown: 0.5 * moved + merged + cut,
        removed: merged + cut,
        method: Method::Bernstein,
    })
}

/// The work of [`join`]'s cuts at knots ([`at_knots`]) at most, charged before it: one enclosure
/// over part of one span at each end of a spline's piece.
pub(super) fn knot_units(first: Piece, second: Piece) -> u64 {
    [first, second]
        .iter()
        .filter(|p| matches!(p.curve, Curve::Nurbs(_)))
        .map(|p| 2 * enclosure_units(p.curve))
        .sum()
}

/// The piece of a spline whose end at the joint (its high end where `high`) lies within a rounding
/// of a knot, moved onto that knot, and a bound on the arc that adds or takes off; any other piece
/// as it is. Its far end is the joined edge's, and stays, but where a knot lies that near inside
/// it, which would leave the span.
///
/// An edge's interval can end some units in the last place off the knot its curve ends at. The
/// curve run on past that knot and cut there kept a span of `1e-15`, its control points rounded to
/// one: the joined curve had no tangent at the vertex or a kink, and its joint could not be taken
/// out (row PF11522: a torus's cut curve run on to a round).
///
/// Each end is moved only where the parameter is off by a rounding ([`RUN_ON`], as two intervals
/// run on) that is also a small part of the knot span it lies in, **and** the arc between is
/// bounded by [`CUT`] of the `gap`. The rounding alone grows with the parameter: at knots from
/// `2^39` on it took a quarter of a millimetre off an edge. An end that fails either stays.
fn at_knots(p: Piece, high: bool, gap: f64) -> (Piece, f64) {
    let Curve::Nurbs(n) = p.curve else {
        return (p, 0.0);
    };
    let (domain, knots, was) = (n.domain(), n.knots(), p.interval);
    // the knot the end at `t` moves onto, and the arc's bound
    let onto = |t: f64, joint: bool| {
        let i = knots.partition_point(|&k| k < t);
        let sides = [
            i.checked_sub(1).and_then(|i| knots.get(i)).copied(),
            knots.get(i).copied(),
        ];
        let near = |k: f64| (k - t).abs();
        let span = match sides {
            [Some(a), Some(b)] => b - a,
            _ => was.length(),
        };
        let k = sides
            .into_iter()
            .flatten()
            .filter(|&k| domain.min() <= k && k <= domain.max())
            .min_by(|&a, &b| near(a).total_cmp(&near(b)))
            .filter(|&k| k != t && (joint || (was.min() < k && k < was.max())))
            .filter(|&k| near(k) <= (RUN_ON * (1.0 + t.abs())).min(JOINT * span))?;
        let speed = p.curve.enclose_jet_over(k.min(t), k.max(t)).d[0].norm().hi;
        let arc = near(k) * speed * (1.0 + 4.0 * f64::EPSILON);
        // no bound (infinite or no number) is none within the share
        (arc <= CUT * gap).then_some((k, arc))
    };
    let (lo, cut_lo) = onto(was.min(), !high).unwrap_or_else(|| (was.min(), 0.0));
    let (hi, cut_hi) = onto(was.max(), high).unwrap_or_else(|| (was.max(), 0.0));
    let Some(interval) = Extent1d::new(lo, hi).filter(|i| i.length() > 0.0) else {
        return (p, 0.0);
    };
    let to = Piece {
        curve: p.curve,
        interval,
    };
    (to, cut_lo + cut_hi)
}

/// The joined curve with the joint at `u` taken out where its two pieces are one polynomial
/// (or rational) piece, and how far that moved it: the pin's `remove_join_knot`, which
/// merges the two Bezier spans of a join when the shorter is a piece of the longer
/// continued, to a thousandth of the join's gap (its constant, `1e-3 * max_gap`). Here
/// every copy of the joint knot must come out within that ([`NurbsCurve::remove_knot`],
/// whose bound is the moved distance), or the joint is kept. The bound is certified, so an
/// edge with no recorded accuracy takes it as its record (the splice's, PF2139): a joint
/// of two exact pieces of one conic moves by rounding alone.
fn merge_joint(joined: NurbsCurve<3>, u: f64, gap: f64) -> (NurbsCurve<3>, f64) {
    let p = joined.degree();
    match joined.remove_knot(u, p, JOINT * gap) {
        Ok(r) if r.removed == p => (r.curve, r.bound),
        _ => (joined, 0.0),
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use scx_curve::{Circle, Ellipse};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_nurbs::{Approach, KnotVector};

    use super::*;

    const GAP: f64 = 1e-5;

    fn over(a: f64, b: f64) -> Extent1d {
        Extent1d::new(a, b).unwrap()
    }

    /// `curve` from `a` to `b`.
    fn run_of(curve: &Curve, a: f64, b: f64) -> Piece<'_> {
        Piece {
            curve,
            interval: over(a, b),
        }
    }

    /// Two pieces of a parabola written a rounding apart, either piece the longer: one parabola runs
    /// over both, and its bound covers where it stands. One moved, turned, of another focal distance or
    /// run the other way is not taken for it, nor are pieces that stand apart along it.
    #[test]
    fn a_parabola_runs_on_over_the_same_parabola_on_another_record() {
        let at = |x: f64, lean: f64, focal: f64, sense: Sense| {
            let o = Point3::new(31.0 + x, -12.0, 7.0);
            let axis = Vec3::new(0.3 + lean, -0.5, 0.8);
            let frame = Frame::new(o, axis, Vec3::new(0.7, 0.6, 0.1)).unwrap();
            let focal = Length::from_mm(focal);
            Curve::Parabola(Parabola::new(frame, focal, sense).unwrap())
        };
        let first = at(0.0, 0.0, 2.736, Sense::Forward);
        for (a, m, b) in [(0.0, 1.27, 1.58), (-0.2, 0.1, 1.5), (-3.0, -2.5, -0.5)] {
            let same = at(4e-15, 1e-16, 2.736, Sense::Forward);
            let (one, two) = (run_of(&first, a, m), run_of(&same, m + 2e-16, b));
            let j = join(one, two, GAP, false, false).ok().unwrap();
            assert!(matches!(j.curve, Curve::Parabola(_)), "{a} {m} {b}");
            assert_eq!([j.interval.min(), j.interval.max()], [a, b]);
            assert!(j.grown < 1e-12, "{a} {m} {b}: {}", j.grown);
            // the points are written to a rounding of their place, 36 from the origin
            assert!(truth(one, two, &j) <= j.grown + 1e-13, "{a} {m} {b}");
            for unlike in [
                at(1e-7, 0.0, 2.736, Sense::Forward),
                at(0.0, 1e-7, 2.736, Sense::Forward),
                at(0.0, 0.0, 2.736 + 1e-7, Sense::Forward),
                at(0.0, 0.0, 2.736, Sense::Reversed),
            ] {
                let two = run_of(&unlike, m, b);
                let Curve::Parabola(k) = &first else {
                    panic!("a parabola")
                };
                assert!(onto_parabola((k, one), two, true, GAP, false).is_none());
            }
            let Curve::Parabola(k) = &first else {
                panic!("a parabola")
            };
            let later = run_of(&same, m + 1e-7, b);
            assert!(onto_parabola((k, one), later, true, GAP, false).is_none());
        }
    }

    /// The most a point of the joined curve stands from the nearer piece, and a point of the
    /// pieces from the joined curve, by dense points with the ends of each.
    fn truth(first: Piece, second: Piece, j: &Joined) -> f64 {
        let near = |q: Point3, c: &Curve, i: Extent1d| {
            let at = |t: f64| (c.point(t) - q).length();
            // the nearest of a grid, then its neighbourhood closed on by thirds
            let n = 256;
            let step = i.length() / f64::from(n);
            let best = (0..=n)
                .map(|k| i.min() + step * f64::from(k))
                .min_by(|a, b| at(*a).total_cmp(&at(*b)))
                .unwrap();
            let (mut lo, mut hi) = ((best - step).max(i.min()), (best + step).min(i.max()));
            for _ in 0..80 {
                let (a, b) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
                if at(a) <= at(b) { hi = b } else { lo = a }
            }
            at(lo).min(at(hi)).min(at(i.min())).min(at(i.max()))
        };
        let grid =
            |i: Extent1d| (0..=200).map(move |k| i.min() + i.length() * f64::from(k) / 200.0);
        let mut most = 0.0_f64;
        // where the two pieces meet, too short for the grid to land in
        let joint = if first.curve == &j.curve {
            first.interval.max()
        } else {
            second.interval.min()
        };
        let fine = (-200..=200).map(|k| joint + 0.0025 * GAP * f64::from(k));
        for t in grid(j.interval).chain(fine) {
            let q = j.curve.point(t.clamp(j.interval.min(), j.interval.max()));
            let d =
                near(q, first.curve, first.interval).min(near(q, second.curve, second.interval));
            most = most.max(d);
        }
        for p in [first, second] {
            for t in grid(p.interval) {
                most = most.max(near(p.curve.point(t), &j.curve, j.interval));
            }
        }
        most
    }

    /// Joins the two, whichever is the longer, and asks that `grown` bounds the change and is
    /// at most `loose` times it.
    fn bounded(first: (&Curve, Extent1d), second: (&Curve, Extent1d), least: f64, loose: f64) {
        let p = |(curve, interval)| Piece { curve, interval };
        let (first, second) = (p(first), p(second));
        let j = join(first, second, GAP, true, false).unwrap();
        let most = truth(first, second, &j);
        assert!(most >= least, "{most} moved, {least} meant");
        assert!(
            j.grown >= most - 1e-14,
            "{} states less than {most}",
            j.grown
        );
        assert!(j.grown <= loose * most + 1e-14, "{} for {most}", j.grown);
    }

    fn circle(turn: f64) -> Curve {
        let x = Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0);
        let f = Frame::new(Point3::new(3.0, -2.0, 0.0), Vec3::new(0.0, 0.0, 1.0), x).unwrap();
        Curve::Circle(Circle::new(f, Length::from_mm(5.0), Sense::Forward).unwrap())
    }

    fn ellipse(a: f64, b: f64, turn: f64) -> Curve {
        let x = Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0);
        let f = Frame::new(Point3::new(3.0, -2.0, 0.0), Vec3::new(0.0, 0.0, 1.0), x).unwrap();
        let (a, b) = (Length::from_mm(a), Length::from_mm(b));
        Curve::Ellipse(Ellipse::new(f, a, b, Sense::Forward).unwrap())
    }

    #[test]
    fn a_conic_run_on_over_a_gap_states_the_gap() {
        // Two arcs of one circle of radius 5 whose ends at the vertex stand 8e-6 apart along
        // it: the joined arc covers the gap, its middle 4e-6 from either piece. The kept arc
        // runs into the vertex, then out of it.
        let g = 8e-6 / 5.0;
        let (c, d) = (circle(0.0), circle(0.5));
        bounded((&c, over(0.0, 3.0)), (&d, over(2.5 + g, 4.0)), 3.9e-6, 2.1);
        bounded((&d, over(0.5, 1.5 - g)), (&c, over(2.0, 5.0)), 3.9e-6, 2.1);
        // and an ellipse's, at the end of its long axis, where it moves 3 mm for its
        // angle and the bound counts 5
        let (e, h) = (ellipse(5.0, 3.0, 0.0), 4e-6 / 3.0);
        bounded((&e, over(-3.0, 0.0)), (&e, over(h, 2.0)), 1.9e-6, 3.5);
    }

    #[test]
    fn a_nearly_round_ellipse_on_turned_axes_states_its_flatness() {
        // The same semi-axes, 5 and 5 less 8e-6, the second's a quarter turn round: taken as
        // round, the two still stand up to 8e-6 apart.
        let q = core::f64::consts::FRAC_PI_2;
        let (a, b) = (ellipse(5.0, 5.0 - 8e-6, 0.0), ellipse(5.0, 5.0 - 8e-6, q));
        bounded(
            (&a, over(0.25, 3.0)),
            (&b, over(3.0 - q, 5.0 - q)),
            7e-6,
            4.0,
        );
    }

    #[test]
    fn a_line_run_on_over_a_gap_states_the_gap() {
        let line = |x: f64| {
            Curve::Line(Line::new(Point3::new(x, 1.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap())
        };
        let (a, b) = (line(0.0), line(7.0));
        bounded((&a, over(0.0, 7.0)), (&b, over(8e-6, 2.0)), 3.9e-6, 2.1);
        // one point read off two records of the line, apart by rounding
        let j = join(
            Piece {
                curve: &line(0.1),
                interval: over(0.0, 0.7),
            },
            Piece {
                curve: &line(0.8),
                interval: over(0.0, 0.2),
            },
            GAP,
            false,
            false,
        )
        .unwrap();
        // a pair with no record takes the rounding as its own
        assert!(j.grown > 0.0 && j.grown < 1e-15, "{}", j.grown);
        assert_eq!(j.grown.to_bits(), j.removed.to_bits());
    }

    #[test]
    fn an_edge_run_on_along_its_own_curve_states_the_arc_between() {
        // an angle too small to tell apart is a length at a radius of 1e6
        let f = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        );
        let far = Circle::new(f.unwrap(), Length::from_mm(1e6), Sense::Forward).unwrap();
        let far = Curve::Circle(far);
        let step = 2048.0 * f64::EPSILON;
        let turn = core::f64::consts::TAU;
        for (from, moved) in [(1.0, 0.0), (1.0 + step, step), (1.0 - step, step)] {
            let got = run_on_gap(&far, over(0.0, 1.0), over(from, 2.0));
            let want = 1e6 * moved;
            assert!(
                got >= want && got <= want * (1.0 + 1e-12),
                "{got} for {want}"
            );
        }
        // a turn on, the joint is one point to the rounding of the turn alone
        let got = run_on_gap(&far, over(turn, turn + 1.0), over(1.0, 2.0));
        assert!(got > 0.0 && got < 2e-8, "{got}");
        let line = Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 3.0, 4.0)).unwrap();
        let got = run_on_gap(&Curve::Line(line), over(0.0, 1.0), over(1.0 + step, 2.0));
        assert!(got >= 5.0 * step && got < 5.001 * step, "{got}");
    }

    /// Where the torus (20, 5) meets the wall `x = 16`: `z = sqrt(25 - (hypot(16, y) - 20)^2)` for
    /// `y` in `[a, b]`, as a cubic through points and slopes on spans of a quarter.
    fn wall_cut(a: f64, b: f64) -> NurbsCurve<3> {
        let at = |y: f64| {
            let rho = fmath::hypot(16.0, y);
            let z = (25.0 - (rho - 20.0) * (rho - 20.0)).sqrt();
            ([16.0, y, z], -(rho - 20.0) * y / (rho * z))
        };
        let n = ((b - a) * 4.0).round() as usize;
        let h = (b - a) / n as f64;
        let mut knots = vec![a; 4];
        let mut points = vec![at(a).0];
        for i in 0..n {
            let (lo, hi) = (a + h * i as f64, a + h * (i + 1) as f64);
            let ((p, s), (q, t)) = (at(lo), at(hi));
            points.push([16.0, p[1] + h / 3.0, p[2] + s * h / 3.0]);
            points.push([16.0, q[1] - h / 3.0, q[2] - t * h / 3.0]);
            if i + 1 < n {
                knots.extend([hi; 2]);
            } else {
                points.push(q);
            }
        }
        knots.extend([b; 4]);
        NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap()
    }

    /// A quarter of a circle of radius 5, a rational quadratic over `[1, 2]`.
    fn quarter() -> NurbsCurve<3> {
        NurbsCurve::new(
            KnotVector::new(2, vec![1.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap(),
            vec![[5.0, 0.0, 0.0], [5.0, 5.0, 0.0], [0.0, 5.0, 0.0]],
            Some(vec![1.0, core::f64::consts::FRAC_1_SQRT_2, 1.0]),
        )
        .unwrap()
    }

    /// The joined curve of a curve and itself run on past its end `end`: no span of a rounding's
    /// length, one tangent across the vertex, and what it moved stated.
    fn smooth_at(end: f64, first: (&Curve, Extent1d), second: (&Curve, Extent1d), tag: &str) {
        let p = |(curve, interval)| Piece { curve, interval };
        let (first, second) = (p(first), p(second));
        for recorded in [false, true] {
            let j = join(first, second, GAP, recorded, false).unwrap();
            if !recorded {
                let most = truth(first, second, &j);
                assert!(j.grown >= most - 1e-14, "{tag}: {} for {most}", j.grown);
            }
            assert!(j.grown <= JOINT * GAP, "{tag}: {}", j.grown);
            let Curve::Nurbs(n) = &j.curve else {
                assert!(recorded && matches!(j.curve, Curve::Circle(_)), "{tag}");
                continue;
            };
            let ends = [first.interval.min(), second.interval.max()];
            assert_eq!([j.interval.min(), j.interval.max()], ends, "{tag}");
            let spans = n
                .knots()
                .iter()
                .zip(n.knots().iter().skip(1))
                .map(|(a, b)| b - a);
            let least = spans.filter(|&w| w > 0.0).fold(f64::INFINITY, f64::min);
            assert!(least > 0.05, "{tag}: a span of {least:e}");
            let way = |side| {
                let d = j.curve.jet::<1>(end, side).d[0];
                assert!(d.length() > 0.5, "{tag}: speed {}", d.length());
                d * (1.0 / d.length())
            };
            let turn = way(Approach::Below).cross(way(Approach::Above)).length();
            assert!(turn < 1e-9, "{tag}: a turn of {turn:e}");
        }
    }

    /// Row PF11522: the two edges meet some units in the last place off the curve's end knot, to
    /// either side of it, at either end of the curve and both ways along it. The far ends, as near
    /// a knot, stay where they are.
    #[test]
    fn a_curve_run_on_past_a_knot_its_edge_ends_just_off_joins_smoothly() {
        for (own, by) in [(wall_cut(12.0, 16.0), 0.35), (quarter(), 0.3)] {
            for (own, high) in [
                (own.clone(), true),
                (own.clone(), false),
                (own.reversed(), true),
                (own.reversed(), false),
            ] {
                let (lo, hi) = (own.domain().min(), own.domain().max());
                let (end, far) = if high { (hi, hi + by) } else { (lo, lo - by) };
                let longer = own.extended(over(lo.min(far), hi.max(far))).unwrap();
                let own = Curve::Nurbs(Arc::new(own));
                let longer = Curve::Nurbs(Arc::new(longer));
                for ulps in [-6.0, 0.0, 6.0] {
                    let tag = format!("at {end}, high {high}, {ulps} units");
                    let t = end + ulps * end.abs() * f64::EPSILON;
                    let inside = t.clamp(lo, hi);
                    if high {
                        let first = (&own, over(lo + 6.0 * lo.abs() * f64::EPSILON, inside));
                        smooth_at(end, first, (&longer, over(t, far)), &tag);
                    } else {
                        let second = (&own, over(inside, hi - 6.0 * hi.abs() * f64::EPSILON));
                        smooth_at(end, (&longer, over(far, t)), second, &tag);
                    }
                }
            }
        }
    }

    /// `2^39`, where a quarter is a rounding of the parameter.
    const FAR: f64 = 549_755_813_888.0;
    /// `2^-30`, a span's length.
    const FAST: f64 = 1.0 / 1_073_741_824.0;
    /// `2^-41`, how far an end is off its knot.
    const OFF: f64 = 1.0 / 2_199_023_255_552.0;

    /// A degree-one spline through `points`, its knots `from + at`.
    fn chain(from: f64, at: &[f64], points: &[[f64; 3]]) -> NurbsCurve<3> {
        let ends = |i: usize| from + at[i.saturating_sub(1).min(at.len() - 1)];
        let knots = (0..at.len() + 2).map(ends).collect();
        NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points.to_vec(), None).unwrap()
    }

    /// Joins `a` over `over_a`, running into the vertex, to `b` over the whole of it, and the same
    /// two run the other way: the joined edge keeps both far ends and the joint, and nothing is
    /// said to have moved but by rounding.
    fn kept_whole(a: &NurbsCurve<3>, over_a: Extent1d, b: &NurbsCurve<3>, tag: &str) {
        let spline = |c: &NurbsCurve<3>| Curve::Nurbs(Arc::new(c.clone()));
        let of = |curve, interval| Piece { curve, interval };
        let (there, back) = (
            [spline(a), spline(b)],
            [spline(&a.reversed()), spline(&b.reversed())],
        );
        let ways = [
            (of(&there[0], over_a), of(&there[1], b.domain())),
            (
                of(&back[1], b.domain().negated()),
                of(&back[0], over_a.negated()),
            ),
        ];
        for (first, second) in ways {
            let j = join(first, second, GAP, false, false).unwrap();
            assert!(j.grown <= 1e-14, "{tag}: grown by {}", j.grown);
            let at = |p: Piece, t: f64| p.curve.point(t);
            let ends = [
                at(first, first.interval.min()),
                at(second, second.interval.max()),
            ];
            let got = [j.interval.min(), j.interval.max()].map(|t| j.curve.point(t));
            let off = got.iter().zip(ends).map(|(p, q)| (*p - q).length());
            assert!(off.fold(0.0, f64::max) <= 1e-14, "{tag}: {got:?}, {ends:?}");
            let joint = at(first, first.interval.max());
            let Curve::Nurbs(n) = &j.curve else {
                panic!("{tag}: no spline")
            };
            let held = |q: &[f64; 3]| (Point3::new(q[0], q[1], q[2]) - joint).length() <= 1e-14;
            assert!(n.points().iter().any(held), "{tag}: the joint moved");
        }
    }

    /// Row PF11522: the rounding of a parameter grows with it, and a quarter of a unit past a knot
    /// is within it at `2^39`. The quarter of a millimetre there stays on the edge, at its far end
    /// and at the joint, as it does from an origin of 0.
    #[test]
    fn an_edge_on_knots_far_from_zero_keeps_its_ends() {
        let corner = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 1.0, 0.0]];
        for from in [0.0, FAR, -FAR] {
            let a = chain(from, &[0.0, 1.0, 2.0], &corner);
            let on = |t: f64, p: [f64; 3], q: [f64; 3]| chain(from + t, &[0.0, 1.0], &[p, q]);
            let far = on(2.0, corner[2], [3.0, 1.0, 0.0]);
            let near = on(0.75, [0.75, 0.0, 0.0], [0.75, 2.0, 0.0]);
            kept_whole(&a, over(from + 0.75, from + 2.0), &far, "the far end");
            kept_whole(&a, over(from, from + 0.75), &near, "the joint");
        }
    }

    /// Row PF11522: a span of `1e-9` that runs a millimetre. An end `2^-41` off its knot is within
    /// a rounding and a small part of the span, and 4.5e-4 mm from it: it stays.
    #[test]
    fn an_end_a_rounding_off_a_knot_on_a_fast_span_stays() {
        let (fast, off) = (FAST, OFF);
        let corner = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 1.0, 0.0]];
        let a = chain(0.0, &[0.0, fast, 1.0], &corner);
        let far = chain(1.0, &[0.0, 1.0], &[corner[2], [3.0, 1.0, 0.0]]);
        kept_whole(&a, over(fast - off, 1.0), &far, "the far end");
        let x = 1.0 - off / fast;
        let near = chain(0.0, &[0.0, 1.0], &[[x, 0.0, 0.0], [x, 2.0, 0.0]]);
        kept_whole(&a, over(0.0, fast - off), &near, "the joint");
    }

    /// Row PF11522: each end is moved or not on its own. The low end of the curve's first span
    /// lies a rounding inside a slow one's knot and goes onto it, the high end a rounding off a
    /// fast one's and stays, whichever is the joint; an end on its knot costs nothing.
    #[test]
    fn each_end_goes_onto_its_knot_by_its_own_arc() {
        let (fast, off) = (FAST, OFF);
        let points = [
            [-1.0, 0.0, 0.0],
            [0.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [2.0, 1.0, 0.0],
        ];
        let c = Curve::Nurbs(Arc::new(chain(0.0, &[0.0, 1.0, 2.0, 2.0 + fast], &points)));
        let slow = off / 8.0;
        let was = over(1.0 - slow, 2.0 + fast - off);
        for high in [false, true] {
            let p = Piece {
                curve: &c,
                interval: was,
            };
            let (to, cut) = at_knots(p, high, GAP);
            assert_eq!(to.interval, over(1.0, was.max()), "{high}");
            assert!(cut >= slow && cut <= 3.0 * slow, "{high}: {cut}");
        }
        let p = Piece {
            curve: &c,
            interval: over(1.0, 2.0),
        };
        assert_eq!(at_knots(p, true, GAP).1, 0.0);
        assert_eq!(knot_units(p, p), 4);
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod arcs_on_two_records {
    use core::f64::consts::TAU;

    use scx_curve::{Circle, Curve};
    use scx_num::extent1d::Extent1d;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};

    use super::{JOINT, Piece, conic, join};

    /// A circle of radius 50 about the origin, its x axis at `turn`.
    fn rim(turn: f64) -> Curve {
        let (s, c) = fmath::sin_cos(turn);
        let at = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
        Curve::Circle(Circle::new(at, Length::from_mm(50.0), Sense::Forward).unwrap())
    }

    /// The farthest any point of `new` is from the nearer of the two arcs it replaces, by
    /// 200 thousand stations, those near the arcs' ends as close as their gaps.
    fn strays(new: Piece, old: [(f64, f64); 2]) -> f64 {
        let r = 50.0;
        let (a, b) = (new.interval.min(), new.interval.max());
        let ends = old.iter().flat_map(|&(p, q)| [p, q]);
        let near = ends.flat_map(|e| (-200..=200).map(move |k| e + 1e-9 * f64::from(k)));
        let near = near.chain((-200..=200).map(|k| TAU + 1e-13 * f64::from(k)));
        let all = (0..=200_000).map(|k| a + (b - a) * f64::from(k) / 200_000.0);
        all.chain(near)
            .filter(|t| (a..=b).contains(t))
            .map(|t| {
                let p = new.curve.point(t);
                let angle = fmath::atan2(p.y, p.x).rem_euclid(TAU);
                old.iter()
                    .map(|&(lo, hi)| {
                        let off = [angle - TAU, angle, angle + TAU]
                            .iter()
                            .map(|x| (lo - x).max(x - hi).max(0.0))
                            .fold(f64::INFINITY, f64::min);
                        2.0 * r * fmath::sin(off / 2.0)
                    })
                    .fold(f64::INFINITY, f64::min)
            })
            .fold(0.0, f64::max)
    }

    /// Two exact arcs whose ends at the vertex stand 5e-6 apart, within the gap (review
    /// 1222xO): the bridge between them is part of the move, which is past the share of the gap
    /// an exact pair may take, so the splice leaves it. In either order the bound never says 1e-13.
    #[test]
    fn a_gap_at_the_vertex_is_part_of_the_move() {
        let (one, two) = (rim(0.0), rim(0.5));
        for (gap, joins) in [(1e-7, false), (1e-11, true)] {
            let first = Piece {
                curve: &one,
                interval: Extent1d::new(0.0, 4.0).unwrap(),
            };
            let second = Piece {
                curve: &two,
                interval: Extent1d::new(3.5 + gap, 4.5).unwrap(),
            };
            // the same pair with the longer arc second
            let (long, short) = (
                Piece {
                    curve: &one,
                    interval: Extent1d::new(1.0, 5.0).unwrap(),
                },
                Piece {
                    curve: &two,
                    interval: Extent1d::new(-0.5, 0.5 - gap).unwrap(),
                },
            );
            let old = [
                [(0.0, 4.0), (4.0 + gap, 5.0)],
                [(1.0, 5.0), (0.0, 1.0 - gap)],
            ];
            for ((a, b), old) in [(first, second), (short, long)].into_iter().zip(old) {
                let j = join(a, b, 1e-5, false, false).unwrap();
                assert!((j.interval.length() - 5.0).abs() < 1e-12);
                assert_eq!(j.grown, j.removed);
                let off = strays(
                    Piece {
                        curve: &j.curve,
                        interval: j.interval,
                    },
                    old,
                );
                // the bridge's middle is half the gap from either arc
                assert!(
                    j.removed >= 50.0 * gap && (j.removed <= JOINT * 1e-5) == joins,
                    "{}",
                    j.removed
                );
                assert!(off <= j.removed, "{off} past {}", j.removed);
            }
        }
    }

    /// Two exact arcs whose far ends stop 4e-12 of a turn short of each other (review 1222xO):
    /// two vertices leave the gap open; one vertex closes the ring, and the closing gap is in
    /// the move.
    #[test]
    fn a_ring_closes_only_on_one_vertex_and_its_closing_gap_is_part_of_the_move() {
        let (one, two) = (rim(0.0), rim(0.5));
        let short = 4e-12;
        let first = Piece {
            curve: &one,
            interval: Extent1d::new(0.0, 4.0).unwrap(),
        };
        let second = Piece {
            curve: &two,
            interval: Extent1d::new(3.5, TAU - 0.5 - short).unwrap(),
        };
        let (before, long) = (
            Piece {
                curve: &two,
                interval: Extent1d::new(short - 0.5, 1.5).unwrap(),
            },
            Piece {
                curve: &one,
                interval: Extent1d::new(2.0, TAU).unwrap(),
            },
        );
        let old = [[(0.0, 4.0), (4.0, TAU - short)], [(2.0, TAU), (short, 2.0)]];
        for ((a, b), old) in [(first, second), (before, long)].into_iter().zip(old) {
            for closes in [false, true] {
                let j = join(a, b, 1e-5, false, closes).unwrap();
                let run = j.interval.length();
                let want = if closes { TAU } else { TAU - short };
                assert!((run - want).abs() < 4e-15, "{closes}: {run}");
                assert_eq!(j.grown, j.removed);
                let off = strays(
                    Piece {
                        curve: &j.curve,
                        interval: j.interval,
                    },
                    old,
                );
                assert!(off <= j.removed, "{closes}: {off} past {}", j.removed);
                let gap = 50.0 * short;
                assert_eq!(j.removed >= 0.99 * gap, closes, "{}", j.removed);
                assert!(j.removed < 1e-8);
            }
        }
        // a closing gap past the share a certified move may take says so, and the splice leaves it
        let wide = Piece {
            curve: &two,
            interval: Extent1d::new(3.5, TAU - 0.5 - 1e-7).unwrap(),
        };
        assert!(join(first, wide, 1e-5, false, true).unwrap().removed > JOINT * 1e-5);
        assert!(join(first, wide, 1e-5, false, false).is_ok());
    }

    /// Arcs that run opposite ways, or whose lengths are a turn apart, are not the one run.
    #[test]
    fn a_turn_too_many_or_the_other_way_round_is_in_the_bound() {
        let gap = |a, over, b, was| {
            super::run_gap(&conic(a).unwrap(), over, &conic(b).unwrap(), was, true).0
        };
        let (a, b) = (rim(0.0), rim(0.5));
        let iv = |lo, hi| Extent1d::new(lo, hi).unwrap();
        assert!(gap(&a, iv(4.0, 5.0), &b, iv(3.5, 4.5)) < 2e-12);
        assert!(gap(&a, iv(4.0, 5.0), &b, iv(3.5 + TAU, 4.5 + TAU)) < 2e-12);
        assert!(gap(&a, iv(4.0, 5.0), &b, iv(3.5, 4.5 + TAU)) > 300.0);
        let radius = Length::from_mm(50.0);
        let back = Curve::Circle(Circle::new(Frame::WORLD, radius, Sense::Reversed).unwrap());
        assert!(gap(&a, iv(4.0, 5.0), &back, iv(-5.0, -4.0)) > 10.0);
    }

    /// The rim of a disc parted at 0 and at `at` degrees, the short arc read from another
    /// frame of the circle (as a Boolean's arc is): the last join closes the ring, one whole
    /// turn whatever side of it the far end's angle rounds to (row `PF7072`: refused at some
    /// angles and not at others).
    #[test]
    fn two_arcs_of_one_circle_close_its_ring_at_every_angle() {
        let circle = |turn: f64| {
            let (s, c) = fmath::sin_cos(turn);
            let x = Vec3::new(c, s, 0.0);
            let at = Frame::new(Point3::new(0.0, 0.0, 20.0), Vec3::Z, x).unwrap();
            Curve::Circle(Circle::new(at, Length::from_mm(50.0), Sense::Forward).unwrap())
        };
        for k in 1..720 {
            let at = TAU * f64::from(k) / 720.0;
            let turn = (0.37 * f64::from(k)) % TAU;
            let (long, short) = (circle(0.0), circle(turn));
            let arc = |curve, a, b| Piece {
                curve,
                interval: Extent1d::new(a, b).unwrap(),
            };
            let first = arc(&long, 0.0, at);
            let second = arc(&short, at - turn, TAU - turn);
            for (a, b) in [(first, second), (second, first)] {
                for recorded in [true, false] {
                    let j =
                        join(a, b, 1e-5, recorded, true).unwrap_or_else(|e| panic!("{k}: {e:?}"));
                    let run = j.interval.length();
                    assert!((run - TAU).abs() <= 8.0 * f64::EPSILON * TAU, "{k}: {run}");
                    assert!(j.grown < 1e-11, "{k}: {}", j.grown);
                    // two far ends that are not one vertex make no ring: the run stops at its own
                    if let Ok(open) = join(a, b, 1e-5, recorded, false) {
                        assert!(open.interval.length() <= TAU, "{k}");
                    }
                    // an exact pair's move is certified whole, so the splice can record it
                    assert!(recorded || j.grown == j.removed, "{k}: {}", j.grown);
                }
            }
        }
    }
}
