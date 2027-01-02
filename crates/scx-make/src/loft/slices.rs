// Written for solidcorex. Apache-2.0.
//! What the closed slices of a loft's skin across its sections do between them (row PF6872):
//! the rows `S(., v)`, each through as many control points as a section, `P_j(v)`.
//!
//! - **Pinched.** A slice no wider than the zone across some line, all of it within half the zone
//!   of that line, between the ends and clear of both, is a place where the loft has no thickness
//!   ([`faulty`]). Where the slice is longer than that it is
//!   a segment, which the closed curve runs along there and back: two parts of the wall meet all
//!   along it ([`Pinch::along`]), whichever way round the slices beside it run. Between level
//!   sections it is a point instead where it is scaled through 0 both ways: a neck, with the wall
//!   facing out on both sides.
//! - **Sinks into itself.** Between level sections every slice is level. Where the height turns
//!   back, a slice before the turn and one after it are two closed curves at one height; where
//!   one of them is both inside and outside the other, and all of it at that height, the wall
//!   crosses itself ([`sinks`]).
//! - **Turned over.** Between level sections every slice is one closed curve in its level, as the
//!   skin is one closed net, and it changes continuously with the parameter across, so the area it
//!   goes round does too. Where that is proved positive at one parameter and negative at another,
//!   some slice between the two goes round none, so it is no simple closed curve: the wall crosses
//!   itself there or has no thickness, however wide the slice is ([`turned_over`]). Level rows of
//!   control points are not enough under uneven weights: how far the slices are from level is
//!   bounded ([`thickness`]). A neck of one
//!   point keeps its sign.
//! - **Rises.** Where every control point of a piece across the sections is above all those of the row
//!   before it, positive weights or none, each line across rises all the way ([`rises`]). That says
//!   nothing of a slice's own shape.
//! - **Apart.** Where one coordinate is a height that every slice has whole, and it rises from the
//!   first slice to the last, no two share a point, and one whose points turn one way, once, about a
//!   point inside it does not cross itself ([`apart`]). Then the wall is embedded. The height is read
//!   on the stored coefficients, exactly ([`ordered`]): slices that lean are not read, however
//!   little, nor those that are level but for rounding, since two of them can meet beside each other
//!   though each line across them rises. With `c` the mean of the control points and `G_j = P_j - c`, a piece
//!   of the slice turns as `C x C' = sum over i < k of (N_i N_k' - N_k N_i') G_i x G_k`, whose
//!   first factor is not negative for the basis functions, rational of positive weights or not:
//!   so `G_i x G_k > 0` for every two control points of a piece is enough. On a loft to a
//!   point each `G_j` holds the factor `1 - v`, which is divided out.
//!
//! Each answer is a proof, up to rounding a margin allows for; `None` or `false` is no answer.
//! Samples only say where to look.

use core::cmp::Ordering;

use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::predicates::orient2d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::bezier::{bezier_spans, bezier_spans_paid, split};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{About, Net, NurbsSurface, ParamAxis};

use super::LoftError;
use super::crossing::{cross, dot, length, less, line, parts};
use super::grid::mean;
use super::lies_back::CapPlane;
use super::slab::around;
use super::stack::{A_POINT, Meter};
use super::touches::{Meets, meets, turns};

/// How many parts of each span across the sections the slices are looked at in.
const PARTS: u32 = 16;
/// How many places of each span along the sections a slice is looked at in.
const ROUND: u32 = 8;
/// How often a stretch is halved toward the place looked for.
const NEARER: usize = 12;
/// How often a span across the sections is halved to prove its slices apart.
const HALVED: usize = 6;
/// The rounding of a control point's reading, over the net's reach, with room to spare.
const ROUNDING: f64 = 1.0e-12;
/// How far the weights of one line may differ by rounding, over the least: a part of
/// [`ROUNDING`] that moves a slice by less than its margin.
const WEIGHTS: f64 = 1.0e-14;

/// The control lines of `skin` across the sections, where its weights are positive.
fn lines(skin: &NurbsSurface<3>) -> Option<Vec<NurbsCurve<3>>> {
    let positive = skin
        .weights()
        .is_none_or(|w| w.points().iter().all(|&w| w > 0.0));
    let across = skin.knot_vector(ParamAxis::V);
    let count = positive.then(|| skin.points().nrows())?;
    (0..count).map(|c| line(skin, across, c)).collect()
}

/// A slice with no width ([`faulty`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Pinch {
    /// Where across the sections it is, in the skin's parameter.
    pub(super) at: f64,
    /// Whether the slice is proved longer than a point, a segment along which the wall meets
    /// itself.
    pub(super) along: bool,
}

/// What is proved wrong with the slices of a skin between its ends ([`faulty`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Fault {
    /// One has no width.
    Pinched(Pinch),
    /// They turn over, about at this parameter across the sections ([`turned_over`]).
    TurnsOver(f64),
}

/// What is proved wrong with the slices of `skin` between its ends: a pinch along a segment before
/// all else, then slices that turn over, where `level` is the unit normal of level sections, then a
/// neck of one point.
///
/// A pinch is a whole slice proved within half of
/// `zone` of a line, so no wider than `zone` across it, with a gap wider than that between it and
/// all of either end.
// perf: the control lines read at `PARTS` places a span; the halving only where the slices
// change sides (PF6872).
pub(super) fn faulty(skin: &NurbsSurface<3>, level: Option<Vec3>, zone: f64) -> Option<Fault> {
    let lines = lines(skin)?;
    let dom = skin.domain();
    let ring = |v: f64| -> Option<Vec<Point3>> {
        let at = |c: &NurbsCurve<3>| c.point(v, Approach::Above).ok().map(Point3::from_array);
        lines.iter().map(at).collect()
    };
    // The slice has turned over, about a point or a line, from the one to the other.
    let turned = |a: &[Point3], b: &[Point3]| {
        let edges = a.windows(2).zip(b.windows(2));
        let along: f64 = edges
            .map(|(a, b)| match (a, b) {
                (&[p, q], &[r, s]) => (q - p).dot(s - r),
                _ => 0.0,
            })
            .sum();
        along < 0.0 || area(a).dot(area(b)) < 0.0
    };
    let ends: Vec<f64> = skin
        .knot_vector(ParamAxis::V)
        .breakpoints()
        .map(|(t, _)| t)
        .collect();
    let mut places = ends.windows(2).flat_map(|w| parts(w, PARTS));
    let at = |v: f64| -> Vec<[Ivl; 3]> {
        let v = Ivl::from(v);
        let one = |c: &NurbsCurve<3>| c.point_over(v, Approach::Above);
        lines.iter().map(one).collect()
    };
    let mut from = places.next()?;
    let mut before = ring(from)?;
    let (mut over, mut neck) = (false, None);
    for v in places {
        let here = ring(v)?;
        if turned(&before, &here) {
            over = true;
            let mut to = v;
            loop {
                let mid = f64::midpoint(from, to);
                if mid <= from || mid >= to {
                    break;
                }
                if turned(&before, &ring(mid)?) {
                    to = mid;
                } else {
                    from = mid;
                }
            }
            let slice = at(from);
            let ends = [dom.y_min(), dom.y_max()];
            if thin(&slice, 0.5 * zone) && ends.into_iter().all(|end| gap(&slice, &at(end), zone)) {
                let pinch = Fault::Pinched(Pinch {
                    at: from,
                    along: long(skin, from, zone),
                });
                if matches!(pinch, Fault::Pinched(p) if p.along) {
                    return Some(pinch);
                }
                neck = neck.or(Some(pinch));
            }
        }
        (from, before) = (v, here);
    }
    let n = level.filter(|_| over);
    n.and_then(|n| turned_over(skin, n, zone))
        .map(Fault::TurnsOver)
        .or(neck)
}

/// Where between level sections of unit normal `n` the slices of `s` are proved to turn over: the
/// area one goes round is positive about `n` at one height and negative at another, so between them
/// is one that goes round none (the [module](self)'s rule). `None` where the slices are not closed
/// exactly, or one may be thicker along `n` than `zone` ([`thickness`]): two of its points that lie
/// over each other seen along `n` need not be one then.
// perf: the control lines read at `PARTS` places a span; the partials along the sections, at
// `4 ROUND` parts of each span, of two slices only where the control lines' areas change sign.
fn turned_over(s: &NurbsSurface<3>, n: Vec3, zone: f64) -> Option<f64> {
    let lines = lines(s)?;
    if !(closed(s)? && thickness(s, n)? <= zone) {
        return None;
    }
    let round = |v: f64| -> Option<f64> {
        let at = |c: &NurbsCurve<3>| c.point(v, Approach::Above).ok().map(Point3::from_array);
        let ring: Option<Vec<Point3>> = lines.iter().map(at).collect();
        ring.map(|r| area(&r).dot(n))
    };
    let mut ends = s.knots(ParamAxis::V).to_vec();
    ends.dedup();
    let places: Vec<(f64, f64)> = ends
        .windows(2)
        .flat_map(|w| parts(w, PARTS))
        .map(|v| round(v).map(|a| (v, a)))
        .collect::<Option<_>>()?;
    let most = places.iter().max_by(|a, b| a.1.total_cmp(&b.1))?;
    let least = places.iter().min_by(|a, b| a.1.total_cmp(&b.1))?;
    if !(most.1 > 0.0 && least.1 < 0.0) {
        return None;
    }
    if !(enclosed(s, most.0, n)?.lo > 0.0 && enclosed(s, least.0, n)?.hi < 0.0) {
        return None;
    }
    // About where, for the refusal.
    let (mut from, mut to) = (most.0, least.0);
    loop {
        let mid = f64::midpoint(from, to);
        if mid <= from.min(to) || mid >= from.max(to) {
            return Some(from);
        }
        if round(mid)? > 0.0 {
            from = mid;
        } else {
            to = mid;
        }
    }
}

/// Twice the area the closed slice of `s` at `v` goes round about `n`, enclosed: the integral of
/// `(S - c) x Su . n` along all of it, `c` its first point, each part's length times its values
/// there. A closed slice's chord goes through `c` and adds nothing.
fn enclosed(s: &NurbsSurface<3>, v: f64, n: Vec3) -> Option<Ivl> {
    let at = Ivl::from(v);
    let c = s.point_over([Ivl::from(s.domain().x_min()), at], [Approach::Above; 2]);
    let way = n.to_array().map(Ivl::from);
    let dom = s.domain();
    partition(s.knots(ParamAxis::U), [dom.x_min(), dom.x_max()])?
        .windows(2)
        .try_fold(Ivl::from(0.0), |sum, w| {
            let &[lo, hi] = w else { return None };
            let jet = s
                .partials_over::<1>([Ivl::new(lo, hi), at], 0, About::Middle)
                .ok()?;
            let turn = dot(cross(less(jet.point(), c), jet.get(1, 0)?), way);
            Some(sum + turn * (Ivl::from(hi) - Ivl::from(lo)))
        })
}

/// The ends of the parts, `4 ROUND` of each stretch between two of `knots`, that a sum over all of
/// `of` is taken in: each part begins where the one before ends, the first at the start of `of` and
/// the last at its end. `None` where the knots do not make such parts.
fn partition(knots: &[f64], of: [f64; 2]) -> Option<Vec<f64>> {
    let mut knots = knots.to_vec();
    knots.dedup();
    let mut ends: Vec<f64> = knots
        .windows(2)
        .flat_map(|w| parts(w, 4 * ROUND))
        .chain(knots.last().copied())
        .collect();
    // Parts of a stretch too short for them share their ends.
    ends.dedup();
    let whole = ends.first() == of.first() && ends.last() == of.last();
    (whole && ends.is_sorted()).then_some(ends)
}

/// Whether every slice of `s` across its sections ends where it began, read exactly on the stored
/// homogeneous coefficients: the last control line is the first but for one factor of its weights.
fn closed(s: &NurbsSurface<3>) -> Option<bool> {
    if !s.knot_vector(ParamAxis::U).is_clamped() {
        return Some(false);
    }
    let (points, weights) = stored(s);
    let weight = |i: usize, j: usize| weights.map_or(Some(1.0), |w| w.get(i, j).copied());
    let end = points.nrows().checked_sub(1)?;
    let (first, last) = (weight(0, 0)?, weight(end, 0)?);
    for j in 0..points.ncols() {
        let (p, q) = (points.get(0, j)?, points.get(end, j)?);
        let same = |x: f64, y: f64| products(x, last, y, first).is_eq();
        if !(same(weight(0, j)?, weight(end, j)?) && p.iter().zip(q).all(|(&x, &y)| same(x, y))) {
            return Some(false);
        }
    }
    Some(true)
}

/// More than any slice of `s` across its sections measures along the unit normal `n`, for positive
/// weights.
///
/// Let `h_ij` be the height of the control point `j` of line `i`, and `w_ij = a_i b_j r_ij` its
/// weight, by the profile of line 0 and `r_i0 = 1`. At one parameter line `i` is the mean of its
/// `h_ij` by the shares `l_ij = M_j b_j r_ij / sum over k of M_k b_k r_ik`, `M_j` the basis across,
/// and so it is above line 0 by
///
/// `sum over j of l_ij (h_ij - h_0j) + sum over j of (l_ij - l_0j)(h_0j - h_00)`.
///
/// The first sum is between the least and the greatest `h_ij - h_0j`. In the second `l_ij / l_0j`
/// is within `q = max r / min r - 1` of 1 and the `l_0j` add up to 1, so it is no more than `q`
/// times the greatest `|h_0j - h_00|`. A slice is in the hull of its lines' points. Rows level and
/// weights of one profile give 0; one line whose weights go another way is off by what `q` says.
/// Differences are taken before the heights, so the model's place in the world adds only the
/// rounding of its coordinates.
fn thickness(s: &NurbsSurface<3>, n: Vec3) -> Option<f64> {
    let (points, weights) = stored(s);
    let way = n.to_array().map(Ivl::from);
    let weight = |i: usize, j: usize| {
        weights
            .map_or(Some(1.0), |w| w.get(i, j).copied())
            .map(Ivl::from)
    };
    let at = |i: usize, j: usize| -> Option<[Ivl; 3]> {
        let (p, w) = (points.get(i, j)?, weight(i, j)?);
        Some(p.map(|x| {
            let x = Ivl::from(x);
            if weights.is_some() { x / w } else { x }
        }))
    };
    let (base, w00) = (at(0, 0)?, weight(0, 0)?);
    let (mut off, mut ratio, mut reach) = (Ivl::from(0.0), Ivl::from(1.0), 0.0_f64);
    for j in 0..points.ncols() {
        let (p0, w0) = (at(0, j)?, weight(0, j)?);
        reach = reach.max(dot(less(p0, base), way).mag());
        for i in 1..points.nrows() {
            off = off.hull(dot(less(at(i, j)?, p0), way));
            if weights.is_some() {
                ratio = ratio.hull(weight(i, j)? * w00 / (weight(i, 0)? * w0));
            }
        }
    }
    let end = |x: f64| Ivl::from(x);
    let uneven = end(ratio.hi) / end(ratio.lo) - end(1.0);
    let most = end(off.hi) - end(off.lo) + end(2.0) * uneven * end(reach);
    // A ratio that is not bounded away from 0 bounds nothing.
    (ratio.lo > 0.0 && most.hi.is_finite()).then_some(most.hi)
}

/// The stored coefficients of `s`: `w P` and `w`, or its points and no weights.
pub(super) fn stored(s: &NurbsSurface<3>) -> (&Net<[f64; 3]>, Option<&Net<f64>>) {
    (
        s.weighted_points().unwrap_or_else(|| s.points()),
        s.weights(),
    )
}

/// Twice the area vector of the closed polygon `ring`.
fn area(ring: &[Point3]) -> Vec3 {
    let from = ring.first().copied().unwrap_or(Point3::ORIGIN);
    ring.windows(2)
        .fold(Vec3::new(0.0, 0.0, 0.0), |s, w| match w {
            &[p, q] => s + (p - from).cross(q - from),
            _ => s,
        })
}

/// Whether a plane is proved to keep all of `a` farther than `zone` from all of `b`, each in the
/// hull of its points: one square to the way from the middle of the one to that of the other, or to
/// as much of that way as is square to the length of `a`, or one along the closed polygon `b`.
fn gap(a: &[[Ivl; 3]], b: &[[Ivl; 3]], zone: f64) -> bool {
    let mid = |ring: &[[Ivl; 3]]| -> Vec<Point3> {
        ring.iter()
            .map(|p| Point3::from_array(p.map(Ivl::mid)))
            .collect()
    };
    let (p, q) = (mid(a), mid(b));
    let apart = mean(&p) - mean(&q);
    let first = p.first().copied().unwrap_or(Point3::ORIGIN);
    let aside = p
        .iter()
        .map(|&r| r - first)
        .max_by(|r, s| r.length_squared().total_cmp(&s.length_squared()))
        .and_then(Vec3::normalized)
        .map_or(apart, |long| {
            let long = Vec3::from(long);
            apart - long * apart.dot(long)
        });
    [apart, aside, area(&q)]
        .into_iter()
        .filter_map(Vec3::normalized)
        .any(|way| {
            let way = Vec3::from(way).to_array().map(Ivl::from);
            let span = |ring: &[[Ivl; 3]]| {
                ring.iter()
                    .map(|&p| dot(p, way))
                    .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], h| {
                        [lo.min(h.lo), hi.max(h.hi)]
                    })
            };
            let ([a0, a1], [b0, b1]) = (span(a), span(b));
            // Twice, as the way is a unit vector but for rounding.
            (a0 - b1).max(b0 - a1) > 2.0 * zone
        })
}

/// Whether two points of the slice of `skin` at `v` are proved farther apart than two parts of a
/// curve within `zone` of a line can be across it, with as much again to spare.
fn long(skin: &NurbsSurface<3>, v: f64, zone: f64) -> bool {
    let at = |u: f64| skin.point_over([u, v].map(Ivl::from), [Approach::Above; 2]);
    let first = at(skin.domain().x_min());
    let mut ends = skin.knots(ParamAxis::U).to_vec();
    ends.dedup();
    ends.windows(2)
        .flat_map(|w| parts(w, 2))
        .any(|u| length(less(at(u), first)).lo > 4.0 * zone)
}

/// Whether all of `points` are proved within `radius` of one line.
fn thin(points: &[[Ivl; 3]], radius: f64) -> bool {
    let Some(&first) = points.first() else {
        return false;
    };
    let mid = |p: [Ivl; 3]| Vec3::from(p.map(Ivl::mid));
    let way = points
        .iter()
        .map(|&p| mid(p) - mid(first))
        .max_by(|p, q| p.length_squared().total_cmp(&q.length_squared()))
        .and_then(Vec3::normalized)
        .map(|w| Vec3::from(w).to_array().map(Ivl::from));
    points.iter().all(|&p| {
        let by = less(p, first);
        length(by).hi <= radius
            || way.is_some_and(|w| (length(cross(by, w)) / length(w)).hi <= radius)
    })
}

/// Whether the level slices of `s`, over the plane through `on`'s point of its unit normal, are
/// proved to cross one another where the height turns back between the ends: one is inside the
/// other at one place and outside it at another, by more than `zone`.
// perf: one root search, and at a turn the winding about up to `ROUND` places a span, for each
// halving until the slices are clear of each other; only for a loft to a point whose skin
// leaves the slab and is not placed closer (PF6872).
pub(super) fn sinks(s: &NurbsSurface<3>, on: (Point3, Vec3), zone: f64) -> bool {
    let (dom, n) = (s.domain(), on.1);
    let Ok(line) = s.iso(ParamAxis::U, dom.x_min()) else {
        return false;
    };
    let row = Meets::new(&line);
    let point = |v: f64| line.point(v, Approach::Above).ok().map(Point3::from_array);
    let mut ends = s.knots(ParamAxis::U).to_vec();
    ends.dedup();
    let us: Vec<f64> = ends.windows(2).flat_map(|w| parts(w, ROUND)).collect();
    turns(&row, on)
        .into_iter()
        .filter(|&v| dom.y_min() < v && v < dom.y_max())
        .any(|turn| {
            let before = core::iter::successors(Some(0.5), |&part| Some(part * 0.5))
                .take(NEARER)
                .map(|part| turn - (turn - dom.y_min()) * part);
            before.into_iter().any(|v| {
                let Some(p) = point(v) else { return false };
                let level = |t: &f64| point(*t).is_some_and(|q| (q - p).dot(n).abs() <= zone);
                meets(&row, (p, n), zone)
                    .into_iter()
                    .filter(|&t| t > turn)
                    .filter(level)
                    .min_by(f64::total_cmp)
                    .is_some_and(|after| cross_at(s, [v, after], n, &us, zone))
            })
        })
}

/// Whether the second of the slices of `s` at `v` is proved inside the first at one of the places
/// `us` and outside it at another, farther than `zone` from it at both, and all of it within `zone`
/// of the first's plane of normal `n`: on its way from the one to the other it then crosses the
/// first at that height.
fn cross_at(s: &NurbsSurface<3>, v: [f64; 2], n: Vec3, us: &[f64], zone: f64) -> bool {
    let [first, second] = v;
    let Ok(slice) = s.iso(ParamAxis::V, first) else {
        return false;
    };
    let (Some(plane), Ok(other)) = (CapPlane::new(&slice, n), s.iso(ParamAxis::V, second)) else {
        return false;
    };
    // Half the zone for its control points, whose rounding the other half has room for.
    let level = |&p: &[f64; 3]| plane.holds(p.map(Ivl::from), 0.5 * zone).is_some();
    if !other.points().iter().all(level) {
        return false;
    }
    let mut seen = [false; 2];
    for &u in us {
        let p = s.point_over([u, second].map(Ivl::from), [Approach::Above; 2]);
        if let Some((p, off)) = plane.holds(p, zone)
            && let Some(within) = around(&slice, p, n, zone + off)
        {
            seen = [seen[0] || within, seen[1] || !within];
            if seen == [true, true] {
                return true;
            }
        }
    }
    false
}

/// Whether the slices of `s` between level sections of unit normal `n` are proved apart from one
/// another and each clear of itself (the [module](self)'s rule), the last a point or not.
// perf: every two control points of a piece along the sections, times the coefficients across
// squared, on up to 2^`HALVED` parts of a span; asked as `sinks` is (PF6872).
pub(super) fn apart(s: &NurbsSurface<3>, n: Vec3) -> bool {
    embedded(s, n).unwrap_or(false)
}

/// Whether every line of `s` across its sections is proved to rise along `n` all the way, each slice
/// wholly in order. Level sections or not, weights of one profile or not: at one place along the
/// sections the height across them is that of a rational Bezier piece. Its weights are mixes of the
/// lines' positive ones and its `j`th height is a mean of theirs, so where every line's `j + 1`th is above
/// every line's `j`th, the heights rise and so does the piece. Pieces not in order so are halved.
/// `false` is no proof that one falls: a height that stands still at one place is not proved to rise.
///
/// Its pieces are halved in `(w h, w)`, where a sum rounds by a part of itself only above the least
/// normal number. So weights that are not [`wide_enough`] prove nothing.
///
/// # Errors
///
/// What `meter` answers, before the work it is asked for.
pub(super) fn rises(
    s: &NurbsSurface<3>,
    n: Vec3,
    meter: &mut Meter<'_>,
) -> Result<bool, LoftError> {
    let points = s.points().points();
    meter.step(A_POINT * points.len())?;
    let way = n.to_array();
    let height = |p: [f64; 3]| -> f64 { p.iter().zip(way).map(|(x, n)| x * n).sum() };
    let reach = points.iter().flatten().fold(0.0_f64, |r, x| r.max(x.abs()));
    let weights = s.weights().map_or(&[1.0][..], Net::points);
    meter.step(weights.len())?;
    if !wide_enough(weights, reach) {
        return Ok(false);
    }
    let Some(lines) = lines(s) else {
        return Ok(false);
    };
    // Each line's spans, `[w h, w]` at a control point.
    let mut nets: Vec<Vec<Vec<[f64; 2]>>> = Vec::with_capacity(lines.len());
    for line in &lines {
        let Some(spans) = bezier_spans_paid(line, &mut |n| meter.step(n))? else {
            return Ok(false);
        };
        let of = |span: Vec<([f64; 3], f64)>| span.into_iter().map(|(p, w)| [height(p), w]);
        nets.push(spans.into_iter().map(|span| of(span).collect()).collect());
    }
    let spans = nets.first().map_or(0, Vec::len);
    for k in 0..spans {
        let part: Option<Vec<_>> = nets.iter().map(|c| c.get(k).cloned()).collect();
        let Some(part) = part else {
            return Ok(false);
        };
        if !in_order(&part, ROUNDING * reach, HALVED, meter)? {
            return Ok(false);
        }
    }
    Ok(spans > 0)
}

/// Whether means of `weights`, and of their products with coordinates up to `reach`, round by less than
/// [`rises`] leaves room for: nothing overflows, and the least weight times that room is a normal number,
/// so what underflow loses in a step, half the least subnormal number at most, is less than a part in
/// 2^53 of it. A mean of weights is no less than the least of them, so this holds for every half too.
fn wide_enough(weights: &[f64], reach: f64) -> bool {
    let of = |(a, b): (f64, f64), &w: &f64| (a.min(w), b.max(w));
    let (least, most) = weights.iter().fold((f64::INFINITY, 0.0), of);
    let room = (ROUNDING * reach).min(1.0);
    // (a height is a sum of three products)
    least * room >= f64::MIN_POSITIVE && most * reach.max(1.0) <= f64::MAX / 8.0
}

/// [`rises`] for one piece of each line, `[w h, w]` at a control point, more than `slack` a step.
fn in_order(
    part: &[Vec<[f64; 2]>],
    slack: f64,
    halvings: usize,
    meter: &mut Meter<'_>,
) -> Result<bool, LoftError> {
    let across = part.first().map_or(0, Vec::len);
    meter.step(A_POINT * across * part.len())?;
    // The least and the greatest height of every line's `j`th control point.
    let mut rows = vec![[f64::INFINITY, f64::NEG_INFINITY]; across];
    for line in part {
        for (row, [h, w]) in rows.iter_mut().zip(line) {
            let h = h / w;
            // (`min` and `max` would pass over a NaN)
            if !h.is_finite() {
                return Ok(false);
            }
            *row = [row[0].min(h), row[1].max(h)];
        }
    }
    let mut steps = rows.iter().zip(rows.iter().skip(1));
    let (Some(first), Some(last)) = (rows.first(), rows.last()) else {
        return Ok(false);
    };
    if steps.all(|(a, b)| b[0] - a[1] > slack) {
        return Ok(true);
    }
    // Halved, a piece keeps its first row and its last: these are in order, or no part will be.
    let left = halvings.checked_sub(1);
    let Some(left) = left.filter(|_| last[0] - first[1] > slack) else {
        return Ok(false);
    };
    let halves: Option<Vec<_>> = part.iter().map(|c| split(c, 0.5).ok()).collect();
    let Some((a, b)) = halves.map(|h| h.into_iter().unzip::<_, _, Vec<_>, Vec<_>>()) else {
        return Ok(false);
    };
    Ok(in_order(&a, slack, left, meter)? && in_order(&b, slack, left, meter)?)
}

/// A polynomial across the sections, by its Bernstein coefficients.
type Across = Vec<[f64; 3]>;

/// `a b` against `c d`, exactly: the sign of the determinant of `(a, d)` and `(c, b)`.
fn products(a: f64, b: f64, c: f64, d: f64) -> Ordering {
    orient2d(Point2::new(a, d), Point2::new(c, b), Point2::new(0.0, 0.0))
}

/// Whether the slices of `s` across its sections are strictly in order along one coordinate, read
/// exactly on the stored homogeneous coefficients `(w P, w)`, `w > 0`:
///
/// - the weights of every line across are one profile but for a factor of the line's own, so `S`'s
///   weight is a function of `u` times one of `v`;
/// - the coordinate over the weight is one value along each row.
///
/// The coordinate is then a function of `v` alone, whose coefficients are those values under the
/// profile. Where each is above the one before, or each below, so is every slice.
fn ordered(s: &NurbsSurface<3>) -> Option<bool> {
    let (points, weights) = stored(s);
    let (lines, across) = (points.nrows(), points.ncols());
    let weight = |i: usize, j: usize| weights.map_or(Some(1.0), |w| w.get(i, j).copied());
    let (w00, mut same) = (weight(0, 0)?, vec![true; 3]);
    let mut first = Vec::with_capacity(across);
    for j in 0..across {
        let (p0, w0) = (*points.get(0, j)?, weight(0, j)?);
        for i in 1..lines {
            let (p, w) = (points.get(i, j)?, weight(i, j)?);
            if products(w, w00, weight(i, 0)?, w0).is_ne() {
                return Some(false);
            }
            for ((same, x), x0) in same.iter_mut().zip(p).zip(p0) {
                *same &= products(*x, w0, x0, w).is_eq();
            }
        }
        first.push((p0, w0));
    }
    let mut each = same.into_iter().enumerate().filter(|(_, same)| *same);
    Some(each.any(|(k, _)| {
        let steps: Option<Vec<Ordering>> = first
            .windows(2)
            .map(|w| match w {
                [(p, w0), (q, w1)] => Some(products(*q.get(k)?, *w0, *p.get(k)?, *w1)),
                _ => None,
            })
            .collect();
        steps.is_some_and(|s| s.iter().all(|&o| o.is_gt()) || s.iter().all(|&o| o.is_lt()))
    }))
}

/// Whether the last slice of `s` is one point, read as [`ordered`] reads a height.
fn ends_on_point(s: &NurbsSurface<3>) -> Option<bool> {
    let (points, weights) = stored(s);
    let weight = |i: usize, j: usize| weights.map_or(Some(1.0), |w| w.get(i, j).copied());
    let j = points.ncols().checked_sub(1)?;
    let (p0, w0) = (points.get(0, j)?, weight(0, j)?);
    for i in 1..points.nrows() {
        let (p, w) = (points.get(i, j)?, weight(i, j)?);
        if p.iter()
            .zip(p0)
            .any(|(&x, &x0)| products(x, w0, x0, w).is_ne())
        {
            return Some(false);
        }
    }
    Some(true)
}

fn embedded(s: &NurbsSurface<3>, n: Vec3) -> Option<bool> {
    if !ordered(s)? {
        return Some(false);
    }
    let lines = lines(s)?;
    // Weights that vary only along the sections are no weights across them. A round section's come
    // out of the skin's solve equal but for its rounding, which the margin allows for.
    let plain = |c: &NurbsCurve<3>| {
        c.weights().is_none_or(|w| {
            let [lo, hi] = w
                .iter()
                .fold([f64::INFINITY, 0.0], |[lo, hi], &w| [w.min(lo), w.max(hi)]);
            hi - lo <= WEIGHTS * lo
        })
    };
    if !lines.iter().all(plain) {
        return Some(false);
    }
    // Each line's spans across the sections.
    let nets: Vec<Vec<Across>> = lines
        .iter()
        .map(|c| {
            let of = |span: Vec<([f64; 3], f64)>| -> Across {
                span.into_iter().map(|(p, w)| p.map(|x| x / w)).collect()
            };
            Some(bezier_spans(c)?.into_iter().map(of).collect())
        })
        .collect::<Option<_>>()?;
    let reach = nets
        .iter()
        .flatten()
        .flatten()
        .flatten()
        .fold(0.0_f64, |r, x| r.max(x.abs()));
    let slack = ROUNDING * reach;
    // The control points that make each piece along the sections together.
    let (knots, degree) = (s.knots(ParamAxis::U), s.degree(ParamAxis::U));
    let pieces: Vec<_> = knots
        .windows(2)
        .enumerate()
        .filter(|(_, w)| w.first() < w.last())
        .filter_map(|(i, _)| Some(i.checked_sub(degree)?..=i))
        .collect();
    let spans = nets.first()?.len();
    let point = ends_on_point(s)?;
    let mut way = 0.0;
    for k in 0..spans {
        let net: Vec<Across> = nets
            .iter()
            .map(|c| c.get(k).cloned())
            .collect::<Option<_>>()?;
        let about = about_mean(&net)?;
        if k == 0 {
            // Once round, by the first slice: none after it can go round another way without a
            // place where two neighbours do not turn.
            let first: Vec<Vec3> = about
                .iter()
                .map(|c| c.first().map(|&g| Vec3::from(g)))
                .collect::<Option<_>>()?;
            let turned: f64 = first
                .windows(2)
                .map(|w| match w {
                    &[a, b] => fmath::atan2(a.cross(b).dot(n), a.dot(b)),
                    _ => 0.0,
                })
                .sum();
            if (turned.abs() - core::f64::consts::TAU).abs() > 1.0e-6 {
                return Some(false);
            }
            way = turned.signum();
        }
        let part = Part(point_factored(about, k + 1 == spans && point));
        if !part.clear(&pieces, n * way, slack, HALVED) {
            return Some(false);
        }
    }
    Some(way != 0.0)
}

/// `net` less the mean of its lines.
fn about_mean(net: &[Across]) -> Option<Vec<Across>> {
    let across = net.first()?.len();
    let middle: Vec<Point3> = (0..across)
        .map(|i| {
            let row: Option<Vec<Point3>> = net
                .iter()
                .map(|c| c.get(i).map(|&p| Point3::from_array(p)))
                .collect();
            row.map(|r| mean(&r))
        })
        .collect::<Option<_>>()?;
    let less = |c: &Across| {
        c.iter()
            .zip(&middle)
            .map(|(&p, &m)| (Point3::from_array(p) - m).to_array())
            .collect()
    };
    Some(net.iter().map(less).collect())
}

/// `net` over `1 - v` where it ends on one `point`: the lines' last coefficients are then 0, and
/// the rest keep the factor in Bernstein form.
fn point_factored(net: Vec<Across>, point: bool) -> Vec<Across> {
    if !point {
        return net;
    }
    net.into_iter()
        .map(|c| {
            let degree = c.len().saturating_sub(1);
            c.iter()
                .take(degree)
                .enumerate()
                .map(|(i, p)| p.map(|x| x * degree as f64 / (degree - i) as f64))
                .collect()
        })
        .collect()
}

/// The control lines of a stretch across the sections, about the slices' middles.
struct Part(Vec<Across>);

impl Part {
    /// Whether each slice of the stretch is proved clear of itself: it turns about its middle the
    /// way of `n`.
    fn clear(
        &self,
        pieces: &[core::ops::RangeInclusive<usize>],
        n: Vec3,
        slack: f64,
        halvings: usize,
    ) -> bool {
        if self.turns(pieces, n, slack) {
            return true;
        }
        let Some(left) = halvings.checked_sub(1) else {
            return false;
        };
        let halves: Option<Vec<_>> = self.0.iter().map(|c| split(c, 0.5).ok()).collect();
        let Some((a, b)) = halves.map(|h| h.into_iter().unzip()) else {
            return false;
        };
        [a, b]
            .into_iter()
            .all(|half| Self(half).clear(pieces, n, slack, left))
    }

    /// Whether every two control points of a piece, in order, turn one way about the middle.
    fn turns(&self, pieces: &[core::ops::RangeInclusive<usize>], n: Vec3, slack: f64) -> bool {
        let over = |a: &Across, b: &Across| {
            a.iter().all(|&p| {
                b.iter().all(|&q| {
                    let (p, q) = (Vec3::from(p), Vec3::from(q));
                    p.cross(q).dot(n) > slack * (p.length() + q.length())
                })
            })
        };
        pieces.iter().all(|piece| {
            let Some(held) = self.0.get(piece.clone()) else {
                return false;
            };
            held.iter()
                .enumerate()
                .all(|(i, a)| held.iter().skip(i + 1).all(|b| over(a, b)))
        })
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use scx_num::budget::{Budget, Stop};
    use scx_nurbs::KnotVector;

    use super::*;

    const UP: Vec3 = Vec3::new(0.0, 0.0, 1.0);
    const ZONE: f64 = 1.0e-5;

    /// The skin of one span across that is `[sx, sy, x, z]` at `v` by the Bernstein coefficients
    /// of each: the polygon `ring` that many times as large each way, moved by `x`, at height `z`.
    fn skin<const N: usize>(ring: &[[f64; 2]], rows: [[f64; 4]; N]) -> NurbsSurface<3> {
        let closed: Vec<_> = ring.iter().chain(ring.first()).collect();
        let points = closed
            .iter()
            .flat_map(|&&[a, b]| rows.map(|[sx, sy, x, z]| [a * sx + x, b * sy, z]))
            .collect();
        let count = closed.len();
        let mut along = vec![0.0];
        along.extend((0..count).map(|i| i as f64));
        along.push((count - 1) as f64);
        let across = [[0.0; N], [1.0; N]].concat();
        NurbsSurface::new(
            KnotVector::new(1, along).unwrap(),
            KnotVector::new(N - 1, across).unwrap(),
            Net::new(count, N, points).unwrap(),
            None,
        )
        .unwrap()
    }

    const SQUARE: [[f64; 2]; 4] = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]];
    /// Seen whole from no point near its middle.
    const HOOK: [[f64; 2]; 6] = [
        [0.0, 0.0],
        [9.0, 0.0],
        [9.0, 9.0],
        [8.0, 9.0],
        [8.0, 1.0],
        [0.0, 1.0],
    ];

    #[test]
    fn a_slice_that_turns_over_is_found_however_wide() {
        // The half widths at the ends go through 0 on the way, not both at one height.
        let leaning = |e: f64| {
            let ring = [
                [-1.0, -1.0 - e],
                [1.0, -1.0 + e],
                [1.0, 1.0 - e],
                [-1.0, 1.0 + e],
            ];
            skin(
                &ring,
                [
                    [1.0, 1.0, 0.0, 0.0],
                    [1.0, -1.0, 0.0, 1.0],
                    [0.0, 0.0, 3.0, 2.0],
                ],
            )
        };
        for e in [0.0, 1.0e-6, 1.0e-2] {
            let at = turned_over(&leaning(e), UP, ZONE).unwrap();
            // (1 - v)^2 = 2 v (1 - v)
            assert!((at - 1.0 / 3.0).abs() < 1.0e-9, "{e}: {at}");
        }
        // scaled through 0 both ways: a neck, the wall facing out on both sides
        let neck = [
            [1.0, 1.0, 0.0, 0.0],
            [-1.0, -1.0, 0.0, 1.0],
            [0.0, 0.0, 3.0, 2.0],
        ];
        assert_eq!(turned_over(&skin(&SQUARE, neck), UP, ZONE), None);
        let shrinks = [
            [1.0, 1.0, 0.0, 0.0],
            [0.6, 0.7, 9.0, 1.0],
            [0.0, 0.0, 3.0, 2.0],
        ];
        assert_eq!(turned_over(&skin(&SQUARE, shrinks), UP, ZONE), None);
        // slices that lean are not read
        let across = Vec3::new(0.0, 0.6, 0.8);
        assert_eq!(turned_over(&leaning(0.0), across, ZONE), None);
    }

    /// A cubic loop from the origin back to it, of `9 u^2 (1 - u)^2` along it: 0.3. Written from its
    /// middle on instead, in two spans, it goes round the same.
    #[test]
    fn the_area_of_a_slice_is_taken_to_its_very_end() {
        let loops: [(Vec<f64>, Vec<[f64; 2]>); 2] = [
            (
                [[0.0; 4], [1.0; 4]].concat(),
                vec![[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [0.0, 0.0]],
            ),
            (
                [&[0.0; 4][..], &[0.5; 3], &[1.0; 4]].concat(),
                vec![
                    [0.375, 0.375],
                    [0.25, 0.5],
                    [0.0, 0.5],
                    [0.0, 0.0],
                    [0.5, 0.0],
                    [0.5, 0.25],
                    [0.375, 0.375],
                ],
            ),
        ];
        for (knots, ring) in loops {
            let ends = partition(&knots, [0.0, 1.0]).unwrap();
            assert_eq!((ends.first(), ends.last()), (Some(&0.0), Some(&1.0)));
            let rows = ring.iter().flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 1.0]]);
            let s = NurbsSurface::new(
                KnotVector::new(3, knots).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                Net::new(ring.len(), 2, rows.collect()).unwrap(),
                None,
            )
            .unwrap();
            let round = enclosed(&s, 0.5, UP).unwrap();
            assert!(round.lo <= 0.3 && 0.3 <= round.hi, "{round:?}");
            assert!(round.lo > 0.2 && round.hi < 0.4, "{round:?}");
        }
        // knots that stop short of the slice's end
        assert_eq!(partition(&[0.0, 0.0, 0.5, 0.5], [0.0, 1.0]), None);
    }

    /// The square that turns over on its way to a point, tilted and far out: level but for the
    /// rounding of its coordinates. With one weight off the others' profile its rows are level and
    /// its slices are not, so nothing is said of where they cross.
    #[test]
    fn slices_turn_over_only_where_they_are_level_and_closed() {
        let net = |[x, y]: [f64; 2]| [[x, y, 0.0], [x, -y, 1.0], [3.0, 0.0, 2.0]];
        let line = |i: usize| if i.is_multiple_of(2) { 1.0 } else { 0.5 };
        let one = |i: usize, _: usize| line(i);
        let profile = |i: usize, j: usize| if j == 1 { 0.7 * line(i) } else { line(i) };
        let odd = |i: usize, j: usize| if (i, j) == (2, 1) { 2.0 } else { 1.0 };
        assert!(turned_over(&to_tip(net, one), UP, ZONE).is_some());
        assert!(turned_over(&to_tip(net, profile), UP, ZONE).is_some());
        assert!(thickness(&to_tip(net, one), UP).unwrap() < 1.0e-12);
        assert_eq!(turned_over(&to_tip(net, odd), UP, ZONE), None);
        // At v = 1/4 the lines are at 1/2 and the odd one at 7/11.
        assert!(thickness(&to_tip(net, odd), UP).unwrap() >= 7.0 / 11.0 - 0.5);

        let (sin, cos) = fmath::sin_cos(0.5);
        let up = Vec3::new(0.0, -sin, cos);
        let tilted = |p: [f64; 2]| {
            net(p).map(|[x, y, z]| [x + 7000.3, y * cos - z * sin - 9000.7, y * sin + z * cos])
        };
        let s = to_tip(tilted, profile);
        assert!(thickness(&s, up).unwrap() < 1.0e-10);
        assert!(turned_over(&s, up, ZONE).is_some());

        // An open net: its slices are no closed curves.
        let open = to_tip(net, |i, j| if (i, j) == (4, 1) { 0.9 } else { 1.0 });
        assert_eq!(closed(&open), Some(false));
        assert_eq!(turned_over(&open, UP, ZONE), None);
    }

    #[test]
    fn slices_are_apart_where_they_shrink_to_the_point_alone() {
        let to_point = [
            [1.0, 1.0, 0.0, 0.0],
            [0.6, 0.7, 9.0, 1.0],
            [0.0, 0.0, 3.0, 2.0],
        ];
        let s = skin(&SQUARE, to_point);
        assert!(apart(&s, UP));
        assert_eq!(faulty(&s, Some(UP), ZONE), None);
        // the shape is not proved, and nothing is wrong with it
        let s = skin(&HOOK, to_point);
        assert!(!apart(&s, UP));
        assert_eq!(faulty(&s, Some(UP), ZONE), None);
        // back down on the way
        let s = skin(
            &SQUARE,
            [
                [1.0, 1.0, 0.0, 0.0],
                [1.0, 1.0, 0.0, 3.0],
                [0.0, 0.0, 0.0, 2.0],
            ],
        );
        assert!(!apart(&s, UP));
    }

    /// The scale `(1 - v)(1 - 141 v / 125)`, of coefficients `1, -8 / 125, 0`, is 0 at 125 / 141 too,
    /// both ways across or one way alone.
    #[test]
    fn a_slice_that_is_a_point_or_a_line_before_the_end_is_a_pinch() {
        for (rows, along) in [
            (
                [
                    [1.0, 1.0, 0.0, 0.0],
                    [-0.064, -0.064, 9.0, 1.0],
                    [0.0, 0.0, 3.0, 2.0],
                ],
                false,
            ),
            (
                [
                    [1.0, 1.0, 0.0, 0.0],
                    [0.5, -0.064, 9.0, 1.0],
                    [0.0, 0.0, 3.0, 2.0],
                ],
                true,
            ),
        ] {
            for ring in [&SQUARE[..], &HOOK] {
                let s = skin(ring, rows);
                assert!(!apart(&s, UP));
                let Some(Fault::Pinched(pinch)) = faulty(&s, Some(UP), ZONE) else {
                    panic!("not pinched")
                };
                assert!((pinch.at - 125.0 / 141.0).abs() < 1.0e-9, "{pinch:?}");
                assert_eq!(pinch.along, along, "{pinch:?}");
            }
        }
    }

    /// Every line across these slices rises, and two slices still meet: at `y = 0`, the side of `x = 1`
    /// is at the first `v` where that of `x = -1` is at the second. The slices of the first surface
    /// lean by 5e-7. Those of the second lean by 2^-20 over a way of 2^21, less than any allowance for
    /// rounding taken from its size, and they meet exactly.
    #[test]
    fn slices_that_lean_are_not_proved_apart() {
        let l = 2_097_152.0_f64;
        for (l, d, h, at) in [
            (
                400.0,
                1.0e-6,
                0.000_199_998_75,
                [399.0 / 800.0, 401.0 / 800.0],
            ),
            (
                l,
                2.0 / l,
                1.0 - 1.0 / (l * l),
                [(l - 1.0) / (2.0 * l), (l + 1.0) / (2.0 * l)],
            ),
        ] {
            let net = |d: f64| {
                move |[x, y]: [f64; 2]| {
                    [
                        [x, y, 0.0],
                        [l / 2.0 + x / 2.0, y / 2.0, h / 2.0 + d * x / 2.0],
                        [l, 0.0, h],
                    ]
                }
            };
            let s = to_tip(net(d), |_, _| 1.0);
            // The middles of the sides `x = -1` and `x = 1`.
            let [v0, v1] = at;
            let [a, b] = [[1.5, v0], [3.5, v1]]
                .map(|at| s.point_over(at.map(Ivl::from), [Approach::Above; 2]));
            // to the width of the enclosures, whose rounding grows with `l`
            assert!(length(less(a, b)).hi < 1.0e-12 * l, "{a:?} {b:?}");
            assert!(!apart(&s, UP), "{l}");
            assert!(apart(&to_tip(net(0.0), |_, _| 1.0), UP), "{l}");
        }
    }

    /// Level rows of control points are level slices only where the weights across are one profile:
    /// a line whose middle weighs more is ahead of the others at one `v`.
    #[test]
    fn level_rows_are_level_slices_under_one_weight_profile_alone() {
        let net = |[x, y]: [f64; 2]| [[x, y, 0.0], [x / 2.0, y / 2.0, 1.0], [0.0, 0.0, 2.0]];
        let line = |i: usize| if i.is_multiple_of(2) { 1.0 } else { 0.5 };
        let other = |i: usize, j: usize| if (i, j) == (2, 1) { 2.0 } else { 1.0 };
        // a profile that varies across is one all the same
        let both = |i: usize, j: usize| if j == 1 { 0.75 * line(i) } else { line(i) };
        assert!(apart(&to_tip(net, |i, _| line(i)), UP));
        assert_eq!(ordered(&to_tip(net, both)), Some(true));
        assert_eq!(ordered(&to_tip(net, other)), Some(false));
        assert!(!apart(&to_tip(net, other), UP));
    }

    /// The closed square through the three rows `net` gives each corner, of the given weights.
    fn to_tip(
        net: impl Fn([f64; 2]) -> [[f64; 3]; 3],
        weight: impl Fn(usize, usize) -> f64,
    ) -> NurbsSurface<3> {
        let closed = SQUARE.iter().chain(SQUARE.first());
        let points = closed.flat_map(|&p| net(p)).collect();
        let weights = (0..5)
            .flat_map(|i| [0, 1, 2].map(|j| weight(i, j)))
            .collect();
        NurbsSurface::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap(),
            KnotVector::new(2, [[0.0; 3], [1.0; 3]].concat()).unwrap(),
            Net::new(5, 3, points).unwrap(),
            Some(Net::new(5, 3, weights).unwrap()),
        )
        .unwrap()
    }

    /// One cubic of height 0 to 1 over the square, starting at `a` and ending at `b` times its mean
    /// rate. With `b` 1 it rises for `a` under 4, stands still once at 4 and comes back above.
    fn cubic(a: f64, b: f64, weight: impl Fn(usize, usize) -> f64) -> NurbsSurface<3> {
        let heights = [0.0, a / 3.0, 1.0 - b / 3.0, 1.0];
        let closed = SQUARE.iter().chain(SQUARE.first());
        let points = closed
            .flat_map(|&[x, y]| heights.map(|h| [x, y, 5.0 + h]))
            .collect();
        let weights = (0..5)
            .flat_map(|i| [0, 1, 2, 3].map(|j| weight(i, j)))
            .collect();
        NurbsSurface::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap(),
            KnotVector::new(3, [[0.0; 4], [1.0; 4]].concat()).unwrap(),
            Net::new(5, 4, points).unwrap(),
            Some(Net::new(5, 4, weights).unwrap()),
        )
        .unwrap()
    }

    #[test]
    fn a_wall_rises_where_its_height_never_stands_still() {
        let (mut budget, clear) = (Budget::unlimited(), Stop::new());
        let mut up =
            |s: &NurbsSurface<3>, n| rises(s, n, &mut Meter::new(&mut budget, &clear)).unwrap();
        for (a, b, expected) in [
            (1.0, 1.0, true),
            (3.4882, 1.0, true),
            (3.9, 1.0, true),
            (1.0, 3.9, true),
            (4.0, 1.0, false),
            (1.0, 4.0, false),
            (4.1, 1.0, false),
            (12.0, 1.0, false),
            (-0.1, 1.0, false),
        ] {
            let wall = cubic(a, b, |_, _| 1.0);
            assert_eq!(up(&wall, UP), expected, "{a} {b}");
            assert!(!up(&wall, UP * -1.0), "{a} {b}");
        }
        // one line of other weights than the rest
        let heavy = |i: usize, j: usize| if (i, j) == (2, 1) { 2.0 } else { 1.0 };
        assert!(up(&cubic(1.0, 1.0, heavy), UP));
        assert!(!up(
            &cubic(3.9, 1.0, |_, j| if j == 1 { 2.0 } else { 1.0 }),
            UP
        ));
    }

    /// Weights of 7 and 8 times the least number there is: every line falls by 0.002 between 0.64 and
    /// 0.65, and halves that round by a seventh of a weight hid it.
    #[test]
    fn weights_too_small_to_halve_prove_no_rise() {
        let (mut budget, clear) = (Budget::unlimited(), Stop::new());
        let mut up =
            |s: &NurbsSurface<3>| rises(s, UP, &mut Meter::new(&mut budget, &clear)).unwrap();
        for unit in [f64::from_bits(1), 1e-300, 1e-100, 1.0, 1e100] {
            let weight = |_: usize, j: usize| if j < 2 { 7.0 * unit } else { 8.0 * unit };
            assert!(!up(&cubic(4.5, 1.0, weight)), "{unit:e}");
            // one that does rise is proved wherever its halves are right
            assert_eq!(up(&cubic(3.5, 1.0, weight)), unit > 1e-200, "{unit:e}");
        }
    }

    #[test]
    fn weights_are_wide_enough_down_to_a_normal_product_with_the_rounding() {
        let least = f64::MIN_POSITIVE / (ROUNDING * 10.0);
        assert!(wide_enough(&[1.0, least * 1.001], 10.0));
        assert!(!wide_enough(&[1.0, least * 0.999], 10.0));
        // far out the weight itself must be normal
        assert!(wide_enough(&[f64::MIN_POSITIVE], 1e20));
        assert!(!wide_enough(&[f64::MIN_POSITIVE / 2.0], 1e20));
        assert!(!wide_enough(&[1.0, f64::MAX / 10.0], 10.0));
        assert!(!wide_enough(&[1.0], 0.0));
        assert!(!wide_enough(&[1.0], f64::INFINITY));
    }

    #[test]
    fn the_proof_that_a_wall_rises_is_paid_for() {
        let wall = cubic(3.9, 1.0, |_, _| 1.0);
        let paid = |limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let mut meter = Meter::new(&mut budget, stop);
            let got = rises(&wall, UP, &mut meter).and_then(|r| meter.settle().map(|()| r));
            (got, budget.used())
        };
        let (got, whole) = paid(u64::MAX, &Stop::new());
        assert!(matches!(got, Ok(true)), "{got:?}");
        assert!(matches!(paid(whole, &Stop::new()).0, Ok(true)));
        for limit in 0..whole {
            let (short, _) = paid(limit, &Stop::new());
            assert!(matches!(short, Err(LoftError::Exhausted(_))), "{limit}");
        }
        let set = Stop::new();
        set.set();
        assert!(matches!(
            paid(u64::MAX, &set),
            (Err(LoftError::Stopped(_)), 0)
        ));
    }

    /// A slice within the zone of a line but wider across it than the zone is no pinch.
    #[test]
    fn a_pinched_slice_is_no_wider_than_the_zone() {
        let slice = |half: f64| -> Vec<[Ivl; 3]> {
            [[0.0, 0.0], [1.0, half], [2.0, 0.0], [1.0, -half]]
                .iter()
                .map(|&[x, y]| [x, y, 0.0].map(Ivl::from))
                .collect()
        };
        assert!(!thin(&slice(0.9 * ZONE), 0.5 * ZONE));
        assert!(thin(&slice(0.49 * ZONE), 0.5 * ZONE));
    }

    /// Heights 0, 2, 1 on two linear spans: each span goes one way, and the second comes back over
    /// the first.
    #[test]
    fn slices_that_turn_back_at_a_knot_are_not_proved_apart() {
        let surface = |heights: [f64; 3]| {
            let closed: Vec<_> = SQUARE.iter().chain(SQUARE.first()).collect();
            let points = closed
                .iter()
                .flat_map(|&&[x, y]| heights.map(|z| [x, y, z]))
                .collect();
            let along = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
            let across = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
            NurbsSurface::new(along, across, Net::new(5, 3, points).unwrap(), None).unwrap()
        };
        assert!(!apart(&surface([0.0, 2.0, 1.0]), UP));
        assert!(apart(&surface([0.0, 1.0, 2.0]), UP));
        assert!(apart(&surface([2.0, 1.0, 0.0]), UP));
    }

    /// The gap is to all of an end, not to its corners: a short slice over the middle of a long side
    /// is far from every corner and on the end.
    #[test]
    fn a_slice_on_the_inside_of_an_end_is_not_clear_of_it() {
        let ivl = |points: &[[f64; 3]]| -> Vec<[Ivl; 3]> {
            points.iter().map(|p| p.map(Ivl::from)).collect()
        };
        let end = ivl(&[
            [-9.0, -9.0, 0.0],
            [9.0, -9.0, 0.0],
            [9.0, 9.0, 0.0],
            [-9.0, 9.0, 0.0],
            [-9.0, -9.0, 0.0],
        ]);
        let slice = |y: f64, z: f64| ivl(&[[-1.0, y, z], [1.0, y, z], [-1.0, y, z]]);
        assert!(!gap(&slice(-9.0, 0.0), &end, ZONE));
        assert!(!gap(&slice(0.0, 0.0), &end, ZONE));
        // One end of the slice on the end, the other off it.
        let leaning = ivl(&[[0.0, 0.0, 3.0], [0.0, 0.0, 0.0], [0.0, 0.0, 3.0]]);
        assert!(!gap(&leaning, &end, ZONE));
        assert!(gap(&slice(0.0, 1.0), &end, ZONE));
        // A point beside the slice, nearer one end of it than the slice is long.
        let point = |z: f64| ivl(&[[0.9, 0.0, z]; 3]);
        assert!(gap(&slice(0.0, 1.0), &point(1.1), ZONE));
        assert!(!gap(&slice(0.0, 1.0), &point(1.0), ZONE));
    }

    /// Level slices of a square, up to 2.25 at `v = 3 / 4` and back to 2. Moved sideways the slice
    /// after the turn crosses the one before it at its height; about one middle, the later is
    /// inside the earlier.
    #[test]
    fn slices_cross_where_they_come_back_down_beside_themselves() {
        let rows = |x: f64| {
            [
                [1.0, 1.0, 0.0, 0.0],
                [1.0, 1.0, 0.0, 3.0],
                [0.0, 0.0, x, 2.0],
            ]
        };
        for (x, want) in [(4.0, true), (0.0, false)] {
            assert_eq!(
                sinks(&skin(&SQUARE, rows(x)), (Point3::ORIGIN, UP), ZONE),
                want,
                "{x}"
            );
        }
    }
}
