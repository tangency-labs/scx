// Written for solidcorex. Apache-2.0.
//! The sampled arm of [`DecisionSite::MeetingsSeeded`] (row PF4563): where two curves meet,
//! found as the pin's `Curve::global_curve_intersect` finds them (`global_curve_intersect_body`
//! with `CciGlobalSolver`), not by the certified search of [`Curve::proved_places`]. Nothing
//! here is proved: a pair of leaves whose local solves find no meeting is taken to hold none.
//!
//! - **Leaves** (the pin's curve cache, `make_curve_cache`): each curve over its range is cut
//!   at its hull breaks ([`hull_breaks`]: a NURBS curve's knots, a conic's quarter turns), and
//!   a piece is halved while it turns more than [`LEAF_TURN_DEG`], down to [`MIN_RATIO`] of
//!   the range. A leaf's box is the hull of its control points ([`piece_points`]), and so is
//!   its box along the leaf ([`pseudo_box`], the pin's pseudo box).
//! - **Pairs** (`SM_SO_INTERSECTION_TEST`): a leaf of each curve whose boxes, one grown by the
//!   reach, meet, and whose boxes along them, one grown by the reach, are not apart
//!   ([`apart`]: the pin's tight check in `SmCCIGlobalSolver::LocalSolve`, row PF5054).
//! - **One pair** (the pin's easy exit): where one pair is all, and its leaves are not both
//!   whole ranges (`[B162]`), its local solve is the answer when it finds no meeting, or one
//!   that is tight (within a thousandth of the reach) or crossing at more than
//!   [`TANGENT_DEG`]. Neither curve is searched for overlaps then.
//! - **Overlaps** (`global_coincidence_checker`, row PF4563 slice 2). Otherwise the curves
//!   are checked for running together over the whole ranges: a range that is closed or turns
//!   through half a turn is split in three and the parts merged; ends of both that meet
//!   running apart are single meetings; each curve's ends are dropped on the other (from its
//!   leaves, [`steer_foot`]); and the stretch between the first and last drop is an overlap
//!   where the other curve's points over it, at the pin's samples, lie within the reach
//!   ([`sampled_curve_curve_gap`]). Where an overlap holds all of either range, that is the
//!   answer. Otherwise the ranges are trimmed of overlaps at their ends ([`trimmed`]), the
//!   check's single meetings further apart than `EFF_ZERO` dropped, and the pairs solved over
//!   what is left. The overlaps are read again by the caller (`OverlapReadSampled`).
//! - **Local solve** (`SmCCIGlobalSolver::LocalSolve`): the leaves' chords decide whether one
//!   meeting only is possible (the chords part by more than the leaves turn); ends of the
//!   curves (a range's end, a corner) that meet within the reach and whose chords' crossing
//!   lies past them are a meeting there; each end of a curve is dropped on the other leaf
//!   ([`steer_foot`], the pin's `local_point_solve`); and the meetings are polished from the
//!   pin's guesses (the chords' crossing where one is possible, else the middles and the four
//!   pairs of ends) by the pin's `local_curve_intersect` ([`newton`], row PF5054: Newton's
//!   method on the crossing equations, then the nearest approach where that is not tight),
//!   kept within the reach and by the pin's `filter_solution`.
//! - **Combining** ([`combine`]): the pin's phases after its solve, over the points and
//!   overlaps found, sorted by their first parameter. Where the one-leaf exit or the
//!   coincidence check answers, the pin returns at once and so does this route.
//!
//! Left to later slices of row PF4563: the coincidence check inside a pair
//! (`simple_coincidence_checker`), the extra tangent guess (`find_additional_cc_tangent_guess`),
//! the end test's low-degree tangent case, the analytic replacement of NURBS curves that are
//! lines or arcs (`CreateAnalyticCurve`), the coincidence check's seam test when merging split
//! parts (here equal meetings are given once; the parts are joined as the pin joins them), and
//! the passes [`combine`] leaves out.

mod combine;
mod newton;
mod polar;

use scx_algo::geom::line::line_line_closest_point;
use scx_algo::global_solve::{Accumulator, Join as Joined, Looks, Operation, SolveOptions};
use scx_algo::pseudo_box::{BoxBasis, PseudoBox};
use scx_algo::solution::{Solution, SolutionEnd, SolutionKind, SortKey};
use scx_num::cert::{Licence, Unproved};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::line::line_closest_point;
use scx_num::math::{EFF_ZERO, EFF_ZERO_SQ, EFF_ZERO_SQRT};
use scx_num::tol::are_same;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

use self::combine::{Sol, natural};
use super::{Pair, Ranged, Route, Search};
use crate::proximity::{hull_breaks, piece_points, steer_foot};
use crate::sampled_gap::{CurveGapSamples, sampled_curve_curve_gap};
use crate::shape_check::Named;
use crate::{Curve, CurveError};

/// The pin's curve-cache angular tolerance, in degrees: the most a leaf turns
/// (`make_curve_cache`, "angle tolerance 15 degrees").
const LEAF_TURN_DEG: f64 = 15.0;

/// The pin's curve cache's least parametric ratio (`make_curve_cache`, `0.0001`): a piece no
/// longer than this share of its range is not halved.
const MIN_RATIO: f64 = 1e-4;

/// The pin's angle, in degrees, within which a lone meeting's tangents are near tangency, so
/// that the curves are searched further (`global_curve_intersect_body`, "within 20 degrees").
const TANGENT_DEG: f64 = 20.0;

/// The pin's angular tolerance in degrees (`ANG_TOL_DEG`): two tangents closer than this at a
/// joint or a closed range's seam are one direction.
const ANG_TOL_DEG: f64 = 0.5;

/// How an end of a leaf's interval meets what lies past it (the pin's end continuities).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Join {
    /// The end of the range (`SM_CT_DISCONTINUOUS`).
    Gap,
    /// A corner of the curve (`C0`).
    Corner,
    /// The curve runs on smoothly.
    Smooth,
}

/// A leaf of a curve: its interval, the box of its control points and their box along the
/// leaf ([`pseudo_box`]), how far it turns, in degrees, and how its ends join on.
#[derive(Clone, Copy, Debug)]
pub(super) struct Leaf {
    over: Extent1d,
    bx: Extent3d,
    pseudo: Option<PseudoBox>,
    turn: f64,
    joins: [Join; 2],
}

/// Each curve's leaves (module docs), where the sampled arm answers: one of the curves is a
/// NURBS curve (two analytic curves are answered by the pin's exact analytic intersector,
/// whose counterpart is the certified search), both ranges have length, and both curves' hulls
/// are read. `None` leaves the call to the certified route.
pub(super) fn leaves_of(search: &Search<'_, '_>) -> Option<Leaves> {
    if !search.c.iter().any(|c| matches!(c.curve, Curve::Nurbs(_))) {
        return None;
    }
    Some([leaves(&search.c[0])?, leaves(&search.c[1])?])
}

/// Each curve's leaves, in order.
pub(super) type Leaves = [Vec<Leaf>; 2];

/// The sampled arm of `DecisionSite::MeetingsSeeded` beside the certified route (module docs),
/// on the curves' `leaves` ([`leaves_of`]).
pub(super) fn route(
    search: &mut Search<'_, '_>,
    licence: &Licence<'_>,
    leaves: Leaves,
) -> Result<Unproved<Route>, CurveError> {
    let reach = search.reach;
    let [a, b] = leaves;
    let mut pairs = Vec::new();
    for (i, x) in a.iter().enumerate() {
        let Some(grown) = x.bx.expanded(reach) else {
            continue;
        };
        for (j, y) in b.iter().enumerate() {
            search.stop.check()?;
            search.budget.charge(1)?;
            if grown.intersect(y.bx).is_some() && !apart(x, y, reach) {
                pairs.push((i, j));
            }
        }
    }
    let mut out = Route::default();
    let whole = [search.c[0].over, search.c[1].over];
    if let [(i, j)] = pairs[..]
        && let (Some(x), Some(y)) = (a.get(i), b.get(j))
    {
        // one leaf of each over the whole ranges may hold several meetings or an overlap
        let single = !(x.over == whole[0] && y.over == whole[1]);
        if single {
            let found = search.local(x, y, whole)?;
            let done = match found[..] {
                [] => true,
                [m] => m.gap <= reach / 1000.0 || !search.near_tangent(m, TANGENT_DEG),
                _ => false,
            };
            if done {
                out.points = found;
                return Ok(licence.unproved(out));
            }
        }
    } else if pairs.is_empty() {
        return Ok(licence.unproved(out));
    }
    // the pin's coincidence check over the whole ranges, then the ranges trimmed
    let leaves = [a, b];
    let found = search.coincidence(licence, &leaves, whole, false, 0)?;
    let overlaps = found.ranges;
    let within = if found.more {
        trimmed(whole, &overlaps)
    } else {
        None
    };
    let Some(within) = within else {
        out.points = found.points;
        return Ok(licence.unproved(with_overlaps(out, overlaps)));
    };
    // the general solve finds the meetings that the check's ends near only
    let mut sols: Vec<Sol> = found
        .points
        .into_iter()
        .filter(|x| x.gap <= EFF_ZERO)
        .map(Sol::bare)
        .collect();
    sols.extend(overlaps.into_iter().map(|[x, y]| Sol::Range(x, y)));
    let [a, b] = &leaves;
    for &(i, j) in &pairs {
        let (Some(x), Some(y)) = (a.get(i), b.get(j)) else {
            continue;
        };
        let at = [x.over, y.over];
        sols.extend(
            search
                .local(x, y, within)?
                .into_iter()
                .map(|m| Sol::Point(m, Some(at))),
        );
    }
    // the pin's combining phases
    let frame = combine::Frame { whole };
    let (points, overlaps) = search.combined(licence, sols, &frame)?;
    out.points = points;
    Ok(licence.unproved(with_overlaps(out, overlaps)))
}

/// `out` with the coincidence check's `overlaps`. They are read again at the pin's samples by
/// `Curve::meetings_under` (`OverlapReadSampled`), as every overlap under Sample is, and owe
/// that site's kind.
fn with_overlaps(mut out: Route, overlaps: Vec<[Pair; 2]>) -> Route {
    out.overlaps = overlaps;
    out
}

/// The leaves of a curve over its range (module docs), in order; `None` where its range has
/// no length or its hull is not read.
fn leaves(c: &Ranged<'_>) -> Option<Vec<Leaf>> {
    if c.over.length() <= 0.0 || c.over.length().is_nan() {
        return None;
    }
    let cuts = hull_breaks(c.curve, c.over.min(), c.over.max())?;
    let floor = MIN_RATIO * c.over.length();
    let mut out: Vec<Leaf> = Vec::new();
    for (&x, &y) in cuts.iter().zip(cuts.iter().skip(1)) {
        let mut todo = vec![(x, y)];
        while let Some((x, y)) = todo.pop() {
            let turn = turn_deg(c.curve, x, y);
            if turn > LEAF_TURN_DEG && y - x > floor {
                let m = 0.5 * (x + y);
                todo.push((m, y));
                todo.push((x, m));
                continue;
            }
            let (points, rounding) = piece_points(c.curve, x, y)?;
            let bx = Extent3d::hull(points.iter().copied())?.expanded(rounding)?;
            let pseudo = pseudo_box(&points, rounding);
            let over = Extent1d::new(x, y)?;
            out.push(Leaf {
                over,
                bx,
                pseudo,
                turn,
                joins: [Join::Smooth; 2],
            });
        }
    }
    // the ends of the range, its corners, and on a closed range its seam where smooth
    let seam_smooth = c.closed
        && angle_deg(
            c.curve.jet::<1>(c.over.min(), Approach::Above).d[0],
            c.curve.jet::<1>(c.over.max(), Approach::Below).d[0],
        ) < ANG_TOL_DEG;
    let corner = |t: f64| {
        angle_deg(
            c.curve.jet::<1>(t, Approach::Below).d[0],
            c.curve.jet::<1>(t, Approach::Above).d[0],
        ) >= ANG_TOL_DEG
    };
    for leaf in &mut out {
        for (k, t) in [leaf.over.min(), leaf.over.max()].into_iter().enumerate() {
            let at_end = t == c.over.min() || t == c.over.max();
            let join = match () {
                () if at_end && seam_smooth => Join::Smooth,
                () if at_end => Join::Gap,
                () if cuts.contains(&t) && corner(t) => Join::Corner,
                () => Join::Smooth,
            };
            if let Some(j) = leaf.joins.get_mut(k) {
                *j = join;
            }
        }
    }
    Some(out)
}

/// The pin's box of a leaf along it (`SmBSplineCurve::CalculateBoundingBox` with a pseudo
/// box, row PF5054): its basis from the control points' triangle of largest area (of up to
/// seven spread over them; the first and last where there are two), the longer of its sides
/// from the first point the first axis and the triangle's plane the first two; its extent
/// the control points', grown by their `rounding`. `None` where the box cannot be built.
///
/// The pin first splits a quadratic or cubic Bezier leaf's polygon at the middle and drops
/// the middle point, and boxes a leaf that is a line by its ends; here the leaf's own control
/// points are boxed, a box holding the pin's, so a pair the pin keeps is never set apart.
fn pseudo_box(points: &[Point3], rounding: f64) -> Option<PseudoBox> {
    let n = points.len();
    let (i, j, k) = match n {
        0 | 1 => return None,
        2 => (0, 0, 1),
        3 => (0, 1, 2),
        _ => {
            let count = n.min(7);
            let step = n / count;
            let mut best = (0, 1, 2);
            let mut most = 0.0;
            for i in 0..count - 2 {
                for j in i + 1..count - 1 {
                    for k in j + 1..count {
                        let [p, q, r] = [i, j, k].map(|x| points.get(x * step).copied());
                        let (Some(p), Some(q), Some(r)) = (p, q, r) else {
                            continue;
                        };
                        let area = (q - p).cross(r - p).length_squared();
                        if area > most {
                            most = area;
                            best = (i, j, k);
                        }
                    }
                }
            }
            let (i, j, k) = best;
            (i * step, j * step, k * step)
        }
    };
    let (p, q, r) = (*points.get(i)?, *points.get(j)?, *points.get(k)?);
    let (mut v0, mut v1) = (q - p, r - p);
    if v1.length_squared() > v0.length_squared() {
        core::mem::swap(&mut v0, &mut v1);
    }
    let basis = if v0.length_squared() < EFF_ZERO_SQ {
        BoxBasis::AXES
    } else {
        let [x, y, z] = v0.make_unit_ortho_vectors(Some(v1)).ok()?;
        BoxBasis::new(*x, *y, *z)?
    };
    PseudoBox::bounding(basis, points.iter().copied())?.expanded(rounding)
}

/// Whether the leaves' boxes along them ([`pseudo_box`]), the first grown by the reach, lie
/// apart (the pin's `SmCCIGlobalSolver::LocalSolve`, "tight bounding check on PseudoBoxes"):
/// such a pair is no pair. Never where either box is missing.
fn apart(x: &Leaf, y: &Leaf, reach: f64) -> bool {
    match (x.pseudo.and_then(|b| b.expanded(reach)), y.pseudo) {
        (Some(a), Some(b)) => a.are_disjoint(&b),
        _ => false,
    }
}

/// The angle between two directions, in degrees; zero where either has no length.
fn angle_deg(x: Vec3, y: Vec3) -> f64 {
    let (nx, ny) = (x.length(), y.length());
    if nx > 0.0 && ny > 0.0 {
        fmath::acos((x.dot(y) / (nx * ny)).clamp(-1.0, 1.0)).to_degrees()
    } else {
        0.0
    }
}

/// How far `curve` turns over `[x, y]`, in degrees: the angles between its tangents at the
/// ends and the middle, added (as the pin's tessellation reads a span's turn).
fn turn_deg(curve: &Curve, x: f64, y: f64) -> f64 {
    let d = |t: f64, side| curve.jet::<1>(t, side).d[0];
    let m = 0.5 * (x + y);
    let mid = d(m, Approach::Above);
    angle_deg(d(x, Approach::Above), mid) + angle_deg(mid, d(y, Approach::Below))
}

/// One leaf's interval within its range, with its chord and how its ends join on: `None`
/// where they do not meet, or meet in one value.
struct Span {
    ivl: Extent1d,
    start: Point3,
    end: Point3,
    joins: [Join; 2],
}

impl Span {
    fn of(curve: &Curve, leaf: &Leaf, within: Extent1d) -> Option<Self> {
        let mut joins = leaf.joins;
        if leaf.over.min() <= within.min() {
            joins[0] = Join::Gap;
        }
        if leaf.over.max() >= within.max() {
            joins[1] = Join::Gap;
        }
        let ivl = leaf.over.intersect(within)?;
        if are_same(ivl.min(), ivl.max()) {
            return None;
        }
        Some(Self {
            ivl,
            start: curve.point(ivl.min()),
            end: curve.point(ivl.max()),
            joins,
        })
    }

    fn chord(&self) -> Vec3 {
        self.end - self.start
    }
}

impl Search<'_, '_> {
    /// Whether the curves' tangents at `x` lie within `deg` degrees of one line.
    fn near_tangent(&self, x: Pair, deg: f64) -> bool {
        let [a, b] = &self.c;
        let u = a.curve.jet::<1>(x.t[0], Approach::Above).d[0];
        let v = b.curve.jet::<1>(x.t[1], Approach::Above).d[0];
        if u.length_squared() < EFF_ZERO_SQ || v.length_squared() < EFF_ZERO_SQ {
            return false;
        }
        let angle = angle_deg(u, v);
        angle < deg || angle > 180.0 - deg
    }

    /// `SmCCIGlobalSolver::LocalSolve` on leaves `x` and `y` within `within` (module docs).
    fn local(
        &mut self,
        x: &Leaf,
        y: &Leaf,
        within: [Extent1d; 2],
    ) -> Result<Vec<Pair>, CurveError> {
        let reach = self.reach;
        let [a, b] = [self.c[0].curve, self.c[1].curve];
        let (Some(s1), Some(s2)) = (Span::of(a, x, within[0]), Span::of(b, y, within[1])) else {
            return Ok(Vec::new());
        };
        let (v1, v2) = (s1.chord(), s2.chord());
        let short = |v: Vec3| v.length_squared() < EFF_ZERO_SQ;
        let mut ang = if short(v1) || short(v2) {
            core::f64::consts::FRAC_PI_2
        } else {
            angle_deg(v1, v2).to_radians()
        };
        if ang > core::f64::consts::FRAC_PI_2 {
            ang = core::f64::consts::PI - ang;
        }
        let turn = x.turn + y.turn;
        // whether the chords part by more than the leaves turn: one meeting at most
        let only_one = if turn < EFF_ZERO * 100.0 {
            v1.length().min(v2.length()) * ang > reach
        } else {
            let scaled = 100.0 * EFF_ZERO * (1.0 + v1.max_dimension().max(v2.max_dimension()));
            ang.to_degrees() * 0.99 > turn + scaled
        };
        let mut out = Vec::new();
        if let Some(m) = self.ends_meeting(&s1, &s2, only_one, turn) {
            out.push(m);
            return Ok(out);
        }
        // each end of a curve dropped on the other leaf
        let mut at_ends = Vec::new();
        let ends = [
            (true, false, s1.joins[0] != Join::Smooth),
            (true, true, s1.joins[1] == Join::Gap),
            (false, false, s2.joins[0] != Join::Smooth),
            (false, true, s2.joins[1] == Join::Gap),
        ];
        let boxes = [x.bx, y.bx];
        for (on_first, at_max, is_end) in ends {
            let (own, other, other_curve) = if on_first {
                (&s1, &s2, b)
            } else {
                (&s2, &s1, a)
            };
            let t = if at_max { own.ivl.max() } else { own.ivl.min() };
            let p = if at_max { own.end } else { own.start };
            let other_box = if on_first { boxes[1] } else { boxes[0] };
            let near = Extent3d::from_point(p).is_some_and(|q| q.min_distance(&other_box) < reach);
            if !(is_end && near) {
                continue;
            }
            self.budget.charge(1)?;
            let (lo, hi) = (other.ivl.min(), other.ivl.max());
            let s = steer_foot(other_curve, (lo, hi), p, other.ivl.mid());
            let gap = other_curve.point(s).distance(p);
            if gap >= reach {
                continue;
            }
            let interior = !(are_same(s, lo) || are_same(s, hi));
            if !(gap < reach / 100.0 || interior) {
                continue;
            }
            let m = Pair {
                t: if on_first { [t, s] } else { [s, t] },
                gap,
            };
            if only_one {
                let chord = own.chord();
                let q = other_curve.point(s);
                let past = line_closest_point(own.start, chord, q)
                    .is_none_or(|u| u < EFF_ZERO || u > 1.0 - EFF_ZERO);
                if past {
                    out.push(m);
                    return Ok(out);
                }
            }
            at_ends.push(m);
        }
        // the guesses: the chords' crossing where one meeting is possible, else the middles
        // and the four pairs of ends
        let guesses: Vec<[f64; 2]> = if only_one {
            let (u, w) = line_line_closest_point(s1.start, v1, s2.start, v2).unwrap_or((0.5, 0.5));
            vec![[
                s1.ivl.evaluate(u.clamp(0.0, 1.0)),
                s2.ivl.evaluate(w.clamp(0.0, 1.0)),
            ]]
        } else {
            [(0.5, 0.5), (0.0, 0.0), (0.0, 1.0), (1.0, 0.0), (1.0, 1.0)]
                .into_iter()
                .map(|(u, w)| [s1.ivl.evaluate(u), s2.ivl.evaluate(w)])
                .collect()
        };
        let at = [s1.ivl, s2.ivl];
        let found_end = !at_ends.is_empty();
        let mut added = false;
        for t in guesses {
            self.stop.check()?;
            self.budget.charge(1)?;
            let Some(m) = self.intersected(t, at) else {
                continue;
            };
            if m.gap >= reach || m.gap.is_nan() {
                continue;
            }
            let on_ends = at[0].is_value_on_boundary(m.t[0], EFF_ZERO).0
                && at[1].is_value_on_boundary(m.t[1], EFF_ZERO).0;
            // a meeting run to both ends where an end's drop found a closer one
            let nasty_end = on_ends && found_end && m.gap > reach / 100.0;
            if self.kept_by_filter(m, &s1, &s2) && !nasty_end {
                if !out
                    .iter()
                    .any(|y: &Pair| are_same(y.t[0], m.t[0]) && are_same(y.t[1], m.t[1]))
                {
                    out.push(m);
                }
                added = true;
            }
        }
        if !added || !only_one {
            out.extend(at_ends);
        }
        Ok(out)
    }

    /// The pin's quick test of a pair of leaves both ending at a gap: two such ends within the
    /// reach of each other, where one meeting only is possible (or the chords run back at a
    /// small turn), and the chords' crossing lies at or past both ends, are the meeting.
    fn ends_meeting(&self, s1: &Span, s2: &Span, only_one: bool, turn: f64) -> Option<Pair> {
        let reach = self.reach;
        let (v1, v2) = (s1.chord(), s2.chord());
        let gaps = |s: &Span| s.joins.contains(&Join::Gap);
        if v1.length_squared() < EFF_ZERO_SQ || v2.length_squared() < EFF_ZERO_SQ {
            return None;
        }
        if !(gaps(s1) && gaps(s2)) {
            return None;
        }
        for (j1, c1) in s1.joins.iter().enumerate() {
            for (j2, c2) in s2.joins.iter().enumerate() {
                if *c1 != Join::Gap || *c2 != Join::Gap {
                    continue;
                }
                let (p1, t1, d1) = if j1 == 0 {
                    (s1.start, s1.ivl.min(), v1)
                } else {
                    (s1.end, s1.ivl.max(), -v1)
                };
                let (p2, t2, d2) = if j2 == 0 {
                    (s2.start, s2.ivl.min(), v2)
                } else {
                    (s2.end, s2.ivl.max(), -v2)
                };
                let gap = p1.distance(p2);
                if gap >= reach {
                    continue;
                }
                // the pin's further test of low-degree tangent ends is not taken (module docs)
                if !(only_one || (d1.dot(d2) < -EFF_ZERO && turn < 90.0)) {
                    continue;
                }
                let m = Pair { t: [t1, t2], gap };
                let past = |u: f64| !(EFF_ZERO_SQRT..=1.0 - EFF_ZERO_SQRT).contains(&u);
                match line_line_closest_point(s1.start, v1, s2.start, v2) {
                    Some((u, w)) if past(u) && past(w) => return Some(m),
                    None if d1.dot(d2) < EFF_ZERO => {
                        let u = line_closest_point(s1.start, v1, p2).unwrap_or(0.5);
                        if !(EFF_ZERO..=1.0 - EFF_ZERO).contains(&u) {
                            return Some(m);
                        }
                    }
                    Some(_) | None => {}
                }
            }
        }
        None
    }

    /// The pin's `filter_solution`: whether meeting `m` found on spans `s1` and `s2` is kept.
    /// Exact meetings and nearest approaches (the gap square to both tangents within a degree)
    /// are kept; one at a span's end where the curve runs on is dropped where the next span
    /// comes closer; one at a curve's end or corner is kept; any other is dropped.
    fn kept_by_filter(&self, m: Pair, s1: &Span, s2: &Span) -> bool {
        if m.gap < EFF_ZERO {
            return true;
        }
        let [a, b] = [self.c[0].curve, self.c[1].curve];
        let j1 = a.jet::<1>(m.t[0], Approach::Above);
        let j2 = b.jet::<1>(m.t[1], Approach::Above);
        let ((p1, t1), (p2, t2)) = ((j1.point, j1.d[0]), (j2.point, j2.d[0]));
        let big = |v: Vec3| v.max_dimension();
        let scaled = EFF_ZERO
            * (1.0
                + big(p1.to_vec())
                    .max(big(t1))
                    .max(big(p2.to_vec()).max(big(t2)))
                    .max(m.t[0].abs())
                    .max(m.t[1].abs()));
        if m.gap < scaled {
            return true;
        }
        let place = |s: &Span, t: f64| {
            let start = are_same(s.ivl.min(), t);
            let end = are_same(s.ivl.max(), t);
            let mid = !start && !end;
            let next =
                mid || (start && s.joins[0] == Join::Smooth) || (end && s.joins[1] == Join::Smooth);
            (start, end, mid, next)
        };
        let (start1, end1, mid1, next1) = place(s1, m.t[0]);
        let (start2, end2, mid2, next2) = place(s2, m.t[1]);
        let gap = p2 - p1;
        if (!mid1 && next1) || (!mid2 && next2) {
            let unit = |t: Vec3| t.normalized().map_or(Vec3::ZERO, |u| *u);
            let mut u1 = unit(t1);
            if start1 {
                u1 = -u1;
            }
            let mut u2 = unit(t2);
            if start2 {
                u2 = -u2;
            }
            let limit = EFF_ZERO_SQRT;
            if (!mid1 && next1 && u1.dot(gap) > limit) || (!mid2 && next2 && u2.dot(gap) < -limit) {
                return false;
            }
            if !mid1 && next1 && (-u2 - u1).dot(gap) < -limit {
                return false;
            }
            if !mid1 && next1 && next2 && (u2 - u1).dot(gap) < -limit {
                return false;
            }
            if !mid2 && next2 && (u2 + u1).dot(gap) < -limit {
                return false;
            }
            if !mid2 && next2 && next1 && (u2 - u1).dot(gap) < -limit {
                return false;
            }
        }
        let square = |t: Vec3| (90.0 - angle_deg(gap, t)).abs() <= 1.0;
        if square(t1) && square(t2) {
            return true;
        }
        (s1.joins[0] != Join::Smooth && start1)
            || (s1.joins[1] != Join::Smooth && end1)
            || (s2.joins[0] != Join::Smooth && start2)
            || (s2.joins[1] != Join::Smooth && end2)
    }
}

/// What the pin's `global_coincidence_checker` found: meetings at ends, the ranges where the
/// curves run together (each as its two ends in this curve's order), and whether the curves
/// need the general solve as well (`additional_work_needed`).
#[derive(Debug, Default)]
struct Coincidence {
    points: Vec<Pair>,
    ranges: Vec<[Pair; 2]>,
    more: bool,
}

/// The pin's deepest split of its coincidence check (`MAX_COINCIDENCE_DEPTH`); deeper, the
/// check answers that more work is needed (the pin refuses the call).
const MAX_COINCIDENCE_DEPTH: usize = 200;

/// The pin's `split_in_three`: an interval cut at 0.375 and 0.625 of its length.
fn split_in_three(x: Extent1d) -> [Option<Extent1d>; 3] {
    let (p, q) = (x.evaluate(0.375), x.evaluate(0.625));
    [
        Extent1d::new(x.min(), p),
        Extent1d::new(p, q),
        Extent1d::new(q, x.max()),
    ]
}

/// The pieces the pin's coincidence check cuts `curve` over `over` into before it drops their
/// ends on the other curve: `over` cut in three ([`split_in_three`]) while a piece is closed
/// or turns half a turn or more ([`split_needed`] at `tol`), in order. `None` past the pin's
/// deepest split ([`MAX_COINCIDENCE_DEPTH`]), where the pin refuses the call.
pub(super) fn coincidence_pieces(curve: &Curve, over: Extent1d, tol: f64) -> Option<Vec<Extent1d>> {
    let mut out = Vec::new();
    let mut stack = vec![(over, 0_usize)];
    while let Some((piece, depth)) = stack.pop() {
        if depth > MAX_COINCIDENCE_DEPTH {
            return None;
        }
        match split_in_three(piece) {
            [Some(a), Some(b), Some(c)] if split_needed(curve, piece, tol) => {
                stack.extend([(c, depth + 1), (b, depth + 1), (a, depth + 1)]);
            }
            _ => out.push(piece),
        }
    }
    Some(out)
}

/// The ranges the general solve looks over once the coincident `ranges` are taken off their
/// ends (the pin's interval trim after its coincidence check); `None` where a range holds all
/// of either curve's range. The pin trims its first interval where a range ends its second
/// (`ivl1.set_min_max(ivl2.min(), ...)`); the second is trimmed here
/// (`bug:cci-trim-wrong-interval`).
fn trimmed(whole: [Extent1d; 2], ranges: &[[Pair; 2]]) -> Option<[Extent1d; 2]> {
    let [mut ivl1, mut ivl2] = whole;
    for [s, e] in ranges {
        let (s0, e0) = (s.t[0], e.t[0]);
        if are_same(ivl1.min(), s0) && e0 < ivl1.max() {
            ivl1 = Extent1d::new(e0, ivl1.max())?;
            if ivl1.length() < EFF_ZERO {
                return None;
            }
        }
        if are_same(ivl1.max(), e0) && ivl1.min() < s0 {
            ivl1 = Extent1d::new(ivl1.min(), s0)?;
            if ivl1.length() < EFF_ZERO {
                return None;
            }
        }
        let (lo, hi) = (s.t[1].min(e.t[1]), s.t[1].max(e.t[1]));
        if are_same(ivl2.min(), lo) && hi < ivl2.max() {
            ivl2 = Extent1d::new(hi, ivl2.max())?;
            if ivl2.length() < EFF_ZERO {
                return None;
            }
        }
        if are_same(ivl2.max(), hi) && ivl2.min() < lo {
            ivl2 = Extent1d::new(ivl2.min(), lo)?;
            if ivl2.length() < EFF_ZERO {
                return None;
            }
        }
    }
    Some([ivl1, ivl2])
}

/// The box of the control points of `curve` over `over`, piece by piece, rounded.
fn hull_box(curve: &Curve, over: Extent1d) -> Option<Extent3d> {
    let cuts = hull_breaks(curve, over.min(), over.max())?;
    let mut bx: Option<Extent3d> = None;
    for (&x, &y) in cuts.iter().zip(cuts.iter().skip(1)) {
        let (points, rounding) = piece_points(curve, x, y)?;
        let b = Extent3d::hull(points)?.expanded(rounding)?;
        bx = Some(bx.map_or(b, |a| a.union(b)));
    }
    bx
}

/// Whether `curve` over `over` is closed (the pin's `is_closed`: its ends within `tol`, its
/// middle further), or turns through half a turn (the pin's polar box of its tangents at the
/// middle, the ends and the quarters: [`polar::turns_half`]): the pin's `is_split_needed`.
fn split_needed(curve: &Curve, over: Extent1d, tol: f64) -> bool {
    let (p, q) = (curve.point(over.min()), curve.point(over.max()));
    if p.distance(q) < tol && p.distance(curve.point(over.mid())) > tol {
        return true;
    }
    if over.length() <= ZONE_TOL_3D / 10.0 {
        return false;
    }
    polar::turns_half(curve, over)
}

/// The pin's zone tolerance (`ZONE_TOL_3D`): an interval no longer than a tenth of it is not
/// split for turning.
const ZONE_TOL_3D: f64 = 1e-5;

impl Search<'_, '_> {
    /// The pin's `global_coincidence_checker_into` over `ivl`, snapping drops to the ends
    /// where `snap` (in the pin, a hint to its drop only; not taken here).
    fn coincidence(
        &mut self,
        licence: &Licence<'_>,
        leaves: &Leaves,
        ivl: [Extent1d; 2],
        snap: bool,
        depth: usize,
    ) -> Result<Coincidence, CurveError> {
        let _ = snap;
        self.stop.check()?;
        self.budget.charge(1)?;
        let tol = self.reach;
        let mut out = Coincidence::default();
        let [a, b] = [self.c[0].curve, self.c[1].curve];
        if depth > MAX_COINCIDENCE_DEPTH {
            out.more = true;
            return Ok(out);
        }
        let (Some(box1), Some(box2)) = (hull_box(a, ivl[0]), hull_box(b, ivl[1])) else {
            out.more = true;
            return Ok(out);
        };
        // a curve within half the tolerance of a point has no meeting (`is_degenerate`)
        if box1.size().length() < tol / 2.0 || box2.size().length() < tol / 2.0 {
            return Ok(out);
        }
        if box1.min_distance(&box2) > tol {
            return Ok(out);
        }
        for (first, curve, over) in [(true, a, ivl[0]), (false, b, ivl[1])] {
            if !split_needed(curve, over, tol) {
                continue;
            }
            let mut parts = Vec::new();
            for piece in split_in_three(over).into_iter().flatten() {
                let at = if first {
                    [piece, ivl[1]]
                } else {
                    [ivl[0], piece]
                };
                parts.push(self.coincidence(licence, leaves, at, true, depth + 1)?);
            }
            return self.merged(parts, ivl);
        }
        let ends = |c: &Curve, x: Extent1d| {
            let s = c.jet::<1>(x.min(), Approach::Above);
            let e = c.jet::<1>(x.max(), Approach::Below);
            [(x.min(), s.point, s.d[0]), (x.max(), e.point, -e.d[0])]
        };
        let (e1, e2) = (ends(a, ivl[0]), ends(b, ivl[1]));
        // ends of both that meet, running apart: single meetings
        for &(t, p, u) in &e1 {
            for &(s, q, v) in &e2 {
                let gap = p.distance(q);
                if gap < tol && u.dot(v) < 0.0 {
                    out.points.push(Pair { t: [t, s], gap });
                }
            }
        }
        // each curve's ends dropped on the other, in this curve's order
        let mut drops: Vec<Pair> = Vec::with_capacity(4);
        if let Some((s, gap)) = self.drop_on(1, &leaves[1], ivl[1], e1[0].1)? {
            drops.push(Pair {
                t: [e1[0].0, s],
                gap,
            });
        }
        if let Some((t, gap)) = self.drop_on(0, &leaves[0], ivl[0], e2[0].1)? {
            drops.push(Pair {
                t: [t, e2[0].0],
                gap,
            });
        }
        if let Some((t, gap)) = self.drop_on(0, &leaves[0], ivl[0], e2[1].1)? {
            let entry = Pair {
                t: [t, e2[1].0],
                gap,
            };
            match drops.last() {
                Some(last) if t < last.t[0] => drops.insert(drops.len() - 1, entry),
                _ => drops.push(entry),
            }
        }
        if drops.is_empty() {
            out.more = true;
            return Ok(out);
        }
        if let Some((s, gap)) = self.drop_on(1, &leaves[1], ivl[1], e1[1].1)? {
            drops.push(Pair {
                t: [e1[1].0, s],
                gap,
            });
        }
        let (Some(&first), Some(&last)) = (drops.first(), drops.last()) else {
            out.more = true;
            return Ok(out);
        };
        let scaled1 = EFF_ZERO * (1.0 + last.t[0].abs().max(first.t[0].abs()));
        let scaled2 = EFF_ZERO * (1.0 + last.t[1].abs().max(first.t[1].abs()));
        // one drop, or drops at one point: a single meeting, left to the general solve
        if drops.len() == 1
            || (last.t[0] - first.t[0]).abs() < scaled1
            || (last.t[1] - first.t[1]).abs() < scaled2
        {
            out.more = true;
            return Ok(out);
        }
        let (Some(this), Some(that)) = (
            Extent1d::new(first.t[0].min(last.t[0]), first.t[0].max(last.t[0])),
            Extent1d::new(first.t[1].min(last.t[1]), first.t[1].max(last.t[1])),
        ) else {
            out.more = true;
            return Ok(out);
        };
        // the pin's `this` is this curve; it samples `other` over the drops' range
        let gap = sampled_curve_curve_gap(
            licence,
            (b, &that),
            (a, &this),
            CurveGapSamples::coincidence(a, b),
            Some(tol),
            self.budget,
            self.stop,
        )?;
        out.more = true;
        if gap.is_none_or(|g| g.mm() > tol) {
            return Ok(out);
        }
        out.ranges.push(if first.t[0] <= last.t[0] {
            [first, last]
        } else {
            [last, first]
        });
        // a range reaching both ends of either curve's range, to within the tolerance along
        // it, holds all of that curve: no more work
        let left = |x: Extent1d, lo: f64, hi: f64, u: Vec3, v: Vec3| {
            let d0 = (lo - x.min()).abs() * u.length();
            let d1 = (hi - x.max()).abs() * v.length();
            d0 < tol && d1 < tol
        };
        if left(ivl[0], this.min(), this.max(), e1[0].2, e1[1].2)
            || left(ivl[1], that.min(), that.max(), e2[0].2, e2[1].2)
        {
            out.more = false;
        }
        Ok(out)
    }

    /// The pin's `merge_split_solutions`: the parts' answers added one by one to a sorted list
    /// as the pin's `MergeSolver` adds them (`add_sorted_solution` by all parameters, touching
    /// ranges joined: [`Accumulator::add_sorted`] with [`Joined::Touching`]), so that ranges that
    /// touch or overlap become one, a point at or inside a range is taken into it, and
    /// duplicates (parameters within a ten-thousandth of the curves' natural intervals) are
    /// given once; and more work needed unless the leading run of ranges covers all of either
    /// range of `ivl`, the second with no hole between them (the pin takes the least and the
    /// greatest parameter there, and so loses a crossing in a hole). The pin skips a point named
    /// at the wrong end of a closed seam; here a point that is one meeting with a point already
    /// taken is skipped ([`Search::same`] names seams both ways).
    ///
    /// The budget pays for the walks over the points taken and the answers held ([`Looks`]), and
    /// the stop is asked in them.
    fn merged(
        &mut self,
        parts: Vec<Coincidence>,
        ivl: [Extent1d; 2],
    ) -> Result<Coincidence, CurveError> {
        let [a, b] = [self.c[0].curve, self.c[1].curve];
        // the pin's MergeSolver reads the curves' natural intervals (`IdenticalSolutions`)
        let objects = [
            Some(Named(natural(a).unwrap_or(self.c[0].over))),
            Some(Named(natural(b).unwrap_or(self.c[1].over))),
        ];
        // an intersection with no tolerance (`tolerance_3d = 0`): no best is kept
        let mut sols = Accumulator::new(SolveOptions::new(Operation::Intersect, 0.0));
        let mut taken: Vec<Pair> = Vec::new();
        let mut looks = Looks::new();
        for part in parts {
            'points: for x in part.points {
                for y in &taken {
                    looks.take::<CurveError>(1, self.budget, self.stop)?;
                    if self.same(*y, x) {
                        continue 'points;
                    }
                }
                taken.push(x);
                let s = Solution::point(x.gap, x.t).with_objects(objects);
                self.add(&mut sols, &s, &mut looks)?;
            }
            for [s, e] in part.ranges {
                let r = Solution::range((s.gap, s.t), (e.gap, e.t)).with_objects(objects);
                self.add(&mut sols, &r, &mut looks)?;
            }
        }
        let mut out = Coincidence::default();
        let pair = |x: &SolutionEnd| Pair {
            t: [x.param(0), x.param(1)],
            gap: x.value,
        };
        for s in sols.solutions() {
            match s.kind() {
                SolutionKind::Range => out.ranges.push([pair(s.start()), pair(s.end())]),
                _ => out.points.push(pair(s.start())),
            }
        }
        // The list is in order to within its sort's band only: of a range split at a point a hair from
        // its start, the part from the point can stand first.
        looks.take::<CurveError>(out.ranges.len(), self.budget, self.stop)?;
        (out.ranges).sort_by(|[x, _], [y, _]| x.t[0].total_cmp(&y.t[0]));
        // The run's stretch of the first curve, and of the second while its ranges leave no hole there:
        // what lies in a hole is in no range, and can still cross the first curve.
        let mut run: Option<([f64; 2], Option<[f64; 2]>)> = None;
        for [s, e] in &out.ranges {
            let (lo, hi) = (s.t[1].min(e.t[1]), s.t[1].max(e.t[1]));
            match run {
                None => {
                    let on_end = ivl[1].is_value_on_boundary(s.t[1], EFF_ZERO).0
                        || ivl[1].is_value_on_boundary(e.t[1], EFF_ZERO).0;
                    if !are_same(s.t[0], ivl[0].min()) && !on_end {
                        break;
                    }
                    run = Some(([s.t[0], e.t[0]], Some([lo, hi])));
                }
                Some((r1, r2)) => {
                    if !are_same(s.t[0], r1[1]) {
                        break;
                    }
                    let meets = |r: &[f64; 2]| {
                        (lo <= r[1] || are_same(lo, r[1])) && (r[0] <= hi || are_same(r[0], hi))
                    };
                    let on_second = r2.filter(meets).map(|r| [r[0].min(lo), r[1].max(hi)]);
                    run = Some(([r1[0], e.t[0]], on_second));
                }
            }
        }
        let covers = |r: [f64; 2], over: Extent1d| ((r[1] - r[0]) - over.length()).abs() < EFF_ZERO;
        out.more = !run
            .is_some_and(|(r1, r2)| covers(r1, ivl[0]) || r2.is_some_and(|r2| covers(r2, ivl[1])));
        Ok(out)
    }

    /// One answer added to the merged ones, joined with the ranges that it touches.
    fn add(
        &mut self,
        sols: &mut Accumulator<Named>,
        s: &Solution<Named>,
        looks: &mut Looks,
    ) -> Result<(), CurveError> {
        let (key, join) = (SortKey::ByAllParameters, Joined::Touching);
        sols.add_sorted_paid(s, key, join, looks, self.budget, self.stop)
    }

    /// Point `p` dropped on curve `on` over `over` (the pin's `drop_point_cached`, its curve
    /// cache's leaves): from the middle of each leaf whose box lies within the reach of `p`,
    /// the local foot ([`steer_foot`]); the nearest within the reach, with its gap.
    fn drop_on(
        &mut self,
        on: usize,
        leaves: &[Leaf],
        over: Extent1d,
        p: Point3,
    ) -> Result<Option<(f64, f64)>, CurveError> {
        let tol = self.reach;
        let curve = if on == 0 {
            self.c[0].curve
        } else {
            self.c[1].curve
        };
        let mut best: Option<(f64, f64)> = None;
        let near = Extent3d::from_point(p);
        for leaf in leaves {
            let Some(span) = leaf.over.intersect(over) else {
                continue;
            };
            if !near.is_some_and(|q| q.min_distance(&leaf.bx) < tol) {
                continue;
            }
            self.stop.check()?;
            self.budget.charge(1)?;
            let s = steer_foot(curve, (span.min(), span.max()), p, span.mid());
            let gap = curve.point(s).distance(p);
            if gap < tol && best.is_none_or(|(_, g)| gap < g) {
                best = Some((s, gap));
            }
        }
        Ok(best)
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::extent3d::Extent3d;
    use scx_num::vector3d::Point3;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::{Coincidence, Join, Leaf, Pair, apart, pseudo_box, trimmed};
    use crate::Curve;
    use crate::meetings::{Ranged, Search};

    fn e(a: f64, b: f64) -> Extent1d {
        Extent1d::new(a, b).unwrap()
    }

    fn range(s: [f64; 2], t: [f64; 2]) -> [Pair; 2] {
        [Pair { t: s, gap: 0.0 }, Pair { t, gap: 0.0 }]
    }

    /// Row PF4563 slice 2: the general solve's ranges once coincident ranges are taken off
    /// their ends. A range ending the second curve's range trims the second range, where the
    /// pin trims its first (`bug:cci-trim-wrong-interval`); a range holding all of a range
    /// leaves nothing to solve where less than `EFF_ZERO` is left.
    #[test]
    fn coincident_ranges_trim_the_ranges_they_end() {
        let whole = [e(0.0, 4.0), e(0.0, 2.0)];
        // runs from both starts
        assert_eq!(
            trimmed(whole, &[range([0.0, 0.0], [1.0, 0.5])]),
            Some([e(1.0, 4.0), e(0.5, 2.0)])
        );
        // ends the second range inside the first: only the second is trimmed
        assert_eq!(
            trimmed(whole, &[range([2.0, 1.5], [3.0, 2.0])]),
            Some([e(0.0, 4.0), e(0.0, 1.5)])
        );
        // reversed, from the first's end
        assert_eq!(
            trimmed(whole, &[range([3.0, 2.0], [4.0, 1.0])]),
            Some([e(0.0, 3.0), e(0.0, 1.0)])
        );
        // all but a sliver of the first
        let short = 4.0 - 1e-13;
        assert_eq!(trimmed(whole, &[range([0.0, 0.5], [short, 1.5])]), None);
    }

    /// Row PF5053: the pin's `merge_split_solutions` adds the split parts' answers through
    /// `add_sorted_solution` joining touching ranges. Ranges that touch on both curves become
    /// one, a point at a range's end or inside it is taken in, a point apart stays, and a
    /// duplicate point is given once. The joined run covers the first curve's whole range, so
    /// no more work is needed; with the middle part missing, the run stops at the gap.
    #[test]
    fn split_parts_join_touching_ranges_and_take_in_their_points() {
        let line = || {
            let knots = vec![0.0, 0.0, 1.0, 1.0];
            let points = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
            let n = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap();
            Curve::Nurbs(Arc::new(n))
        };
        let (a, b) = (line(), line());
        let whole = e(0.0, 1.0);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut search = Search {
            c: [Ranged::new(&a, whole, 1e-5), Ranged::new(&b, whole, 1e-5)],
            reach: 1e-5,
            budget: &mut budget,
            stop: &stop,
        };
        let at = |t: f64| Pair {
            t: [t, t],
            gap: 0.0,
        };
        let part = |points: Vec<Pair>, ranges: Vec<[Pair; 2]>| Coincidence {
            points,
            ranges,
            more: true,
        };
        let parts = || {
            vec![
                part(vec![at(0.0), at(0.2)], vec![[at(0.0), at(0.375)]]),
                part(vec![at(0.2)], vec![[at(0.375), at(0.625)]]),
                part(vec![], vec![[at(0.625), at(1.0)]]),
            ]
        };
        let joined = search.merged(parts(), [whole, whole]).unwrap();
        assert!(joined.points.is_empty(), "{joined:?}");
        assert_eq!(joined.ranges.len(), 1, "{joined:?}");
        assert_eq!(joined.ranges[0][0].t, [0.0, 0.0]);
        assert_eq!(joined.ranges[0][1].t, [1.0, 1.0]);
        assert!(!joined.more);
        // the middle part gone: two ranges, the run stops at the gap, a point apart stays
        let mut gapped = parts();
        gapped[1] = part(vec![at(0.5)], vec![]);
        let split = search.merged(gapped, [whole, whole]).unwrap();
        assert_eq!(split.ranges.len(), 2, "{split:?}");
        assert_eq!(split.points.len(), 1, "{split:?}");
        assert_eq!(split.points[0].t, [0.5, 0.5]);
        assert!(split.more);
    }

    /// The second curve runs against the first from its end at 0, a thousand times as fast in its
    /// parameter. A tight point half a millionth from the start ties with the range's start in the first
    /// parameter and is lower in the second, so the part from the point stands first in the sorted list. The two parts cover both
    /// curves all the same, whichever of the two is added last: nothing is left to solve.
    #[test]
    fn a_range_split_near_its_start_still_covers_the_curves() {
        let line = |from: f64, to: f64| {
            let knots = vec![from, from, to, to];
            let points = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
            let n = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap();
            Curve::Nurbs(Arc::new(n))
        };
        let (a, b) = (line(0.0, 1.0), line(-1000.0, 0.0));
        let whole = [e(0.0, 1.0), e(-1000.0, 0.0)];
        let at = |t: f64, gap: f64| Pair {
            t: [t, -1000.0 * t],
            gap,
        };
        let part = |points: Vec<Pair>, ranges: Vec<[Pair; 2]>| Coincidence {
            points,
            ranges,
            more: true,
        };
        for point_last in [true, false] {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let mut search = Search {
                c: whole.map(|x| Ranged::new(if x == whole[0] { &a } else { &b }, x, 1e-5)),
                reach: 1e-5,
                budget: &mut budget,
                stop: &stop,
            };
            let mut parts = vec![
                part(vec![], vec![[at(0.0, 5e-6), at(1.0, 5e-6)]]),
                part(vec![at(5e-7, 1e-9)], vec![]),
            ];
            if !point_last {
                parts.reverse();
            }
            let out = search.merged(parts, whole).unwrap();
            assert!(!out.more, "{point_last}");
            let ends: Vec<_> = out.ranges.iter().map(|r| r.map(|p| p.t[0])).collect();
            assert_eq!(ends, [[0.0, 5e-7], [5e-7, 1.0]], "{point_last}");
        }
    }

    /// Two ranges that follow each other on the first curve cover the second only where they leave no
    /// part of it out: with a hole between them, or a part at its end, there is more to solve. Both
    /// ways along the second curve, and both orders of adding.
    #[test]
    fn ranges_with_a_hole_on_the_second_curve_do_not_cover_it() {
        let line = |to: f64| {
            let knots = vec![0.0, 0.0, to, to];
            let points = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
            let n = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap();
            Curve::Nurbs(Arc::new(n))
        };
        let (a, b) = (line(3.0), line(1.0));
        let whole = [e(0.0, 3.0), e(0.0, 1.0)];
        // the two ranges on the second curve, and whether they cover it
        let cases = [
            ([[0.625, 1.0], [0.0, 0.375]], false),
            ([[0.625, 1.0], [0.0, 0.625]], true),
            ([[0.0, 0.5], [0.5, 1.0]], true),
            ([[0.0, 0.5], [0.5, 0.9]], false),
            ([[0.0, 0.5], [0.5 + 1e-9, 1.0]], false),
        ];
        for (k, (on_b, covers)) in cases.into_iter().enumerate() {
            for mirrored in [false, true] {
                for swapped in [false, true] {
                    let at = |t: f64, s: f64| Pair {
                        t: [t, if mirrored { 1.0 - s } else { s }],
                        gap: 5e-6,
                    };
                    let [x, y] = on_b;
                    let mut parts: Vec<_> = [
                        [at(1.0, x[0]), at(1.5, x[1])],
                        [at(1.5, y[0]), at(2.0, y[1])],
                    ]
                    .into_iter()
                    .map(|r| Coincidence {
                        points: vec![],
                        ranges: vec![r],
                        more: true,
                    })
                    .collect();
                    if swapped {
                        parts.reverse();
                    }
                    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                    let mut search = Search {
                        c: [
                            Ranged::new(&a, whole[0], 1e-5),
                            Ranged::new(&b, whole[1], 1e-5),
                        ],
                        reach: 1e-5,
                        budget: &mut budget,
                        stop: &stop,
                    };
                    let out = search.merged(parts, whole).unwrap();
                    assert_eq!(out.more, !covers, "{k} {mirrored} {swapped}: {out:?}");
                }
            }
        }
    }

    /// Many ranges in three parts: 4,096 apart, one of them 65 times more, and one new. The repeats
    /// cost their scans, and the new range no walk over all the pairs. A grant that is too small and
    /// a stop are errors.
    #[test]
    fn repeated_ranges_of_split_parts_cost_their_scans_only() {
        let knots = vec![0.0, 0.0, 1.0, 1.0];
        let points = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
        let line = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap();
        let line = Curve::Nurbs(Arc::new(line));
        let whole = e(0.0, 1.0);
        let at = |t: f64| Pair {
            t: [t, t],
            gap: 0.0,
        };
        let nth = |k: u32| {
            let from = f64::from(k) / 4200.0;
            [at(from), at(from + 1e-4)]
        };
        let part = |ranges: Vec<[Pair; 2]>| Coincidence {
            points: vec![],
            ranges,
            more: true,
        };
        let merge = |repeats: usize, grant: u64, stop: &Stop| {
            let mut budget = Budget::new(grant);
            let mut search = Search {
                c: [
                    Ranged::new(&line, whole, 1e-5),
                    Ranged::new(&line, whole, 1e-5),
                ],
                reach: 1e-5,
                budget: &mut budget,
                stop,
            };
            let parts = vec![
                part((0..4096).map(nth).collect()),
                part(vec![nth(7); repeats]),
                part(vec![nth(4100)]),
            ];
            let out = search.merged(parts, [whole, whole]);
            (out.map(|c| c.ranges.len()), budget.used())
        };
        let clear = Stop::new();
        let (plain, without) = merge(0, u64::MAX, &clear);
        let (repeated, with) = merge(65, u64::MAX, &clear);
        assert_eq!((plain.unwrap(), repeated.unwrap()), (4097, 4097));
        // 65 scans of 8 ranges each, up to the held one
        assert!(with - without <= 1, "{without} {with}");
        let (short, used) = merge(65, with - 1, &clear);
        assert!(
            matches!(short, Err(crate::error::CurveError::Exhausted(_))),
            "{short:?}"
        );
        assert_eq!(used, with);
        let stop = Stop::new();
        stop.set();
        let (stopped, _) = merge(65, u64::MAX, &stop);
        assert!(
            matches!(stopped, Err(crate::error::CurveError::Stopped)),
            "{stopped:?}"
        );
    }

    /// A leaf over its control points, as `leaves` builds one.
    fn leaf(points: &[Point3]) -> Leaf {
        Leaf {
            over: e(0.0, 1.0),
            bx: Extent3d::hull(points.iter().copied()).unwrap(),
            pseudo: pseudo_box(points, 0.0),
            turn: 0.0,
            joins: [Join::Gap; 2],
        }
    }

    /// Row PF5054: a pair of leaves whose boxes meet is no pair where their boxes along them
    /// lie apart (the pin's pseudo-box check): a diagonal line past the end of a cap's leaf
    /// boxes as a square that meets the leaf's box, but runs clear of the leaf. Within the
    /// reach it is a pair again, and a leaf's box along it holds its control points.
    #[test]
    fn leaves_whose_boxes_along_them_lie_apart_are_no_pair() {
        let p = |x: f64, y: f64| Point3::new(x, y, 0.0);
        let line = leaf(&[p(0.0, 0.0), p(2.0, 2.0)]);
        let cap = leaf(&[p(1.5, 0.0), p(1.75, 0.5), p(2.0, 0.6), p(2.0, 1.0)]);
        assert!(line.bx.intersect(cap.bx).is_some());
        assert!(apart(&line, &cap, 1e-6));
        assert!(apart(&cap, &line, 1e-6));
        // the corner (2, 1) is 1/sqrt 2 from the line
        assert!(!apart(&line, &cap, 0.75));
        let b = cap.pseudo.unwrap();
        for q in [p(1.5, 0.0), p(1.75, 0.5), p(2.0, 0.6), p(2.0, 1.0)] {
            assert!(b.contains_point(q, 1e-12), "{q:?}");
        }
    }

    #[test]
    fn kept_by_filter_scales_tolerance_symmetrically_for_negative_parameters() {
        let make = |k0: f64, k1: f64| {
            let a = Curve::Nurbs(Arc::new(
                NurbsCurve::new(
                    KnotVector::new(1, vec![k0, k0, k1, k1]).unwrap(),
                    vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
                    None,
                )
                .unwrap(),
            ));
            let b = Curve::Nurbs(Arc::new(
                NurbsCurve::new(
                    KnotVector::new(1, vec![k0, k0, k1, k1]).unwrap(),
                    vec![[1.0 + 5e-8, 0.0, 0.0], [2.0 + 5e-8, 0.0, 0.0]],
                    None,
                )
                .unwrap(),
            ));
            (a, b)
        };
        let check = |k0: f64, k1: f64| {
            let (a, b) = make(k0, k1);
            let dom = e(k0, k1);
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let search = Search {
                c: [Ranged::new(&a, dom, 1e-5), Ranged::new(&b, dom, 1e-5)],
                reach: 1e-5,
                budget: &mut budget,
                stop: &stop,
            };
            let s1 = super::Span {
                ivl: dom,
                start: a.point(k0),
                end: a.point(k1),
                joins: [Join::Smooth, Join::Smooth],
            };
            let s2 = super::Span {
                ivl: dom,
                start: b.point(k0),
                end: b.point(k1),
                joins: [Join::Smooth, Join::Smooth],
            };
            // gap = 5e-8 along +x (not orthogonal to tangents, smooth ends): kept iff m.gap < scaled
            search.kept_by_filter(
                Pair {
                    t: [k1, k0],
                    gap: 5e-8,
                },
                &s1,
                &s2,
            )
        };
        assert!(check(1e5, 1e5 + 1.0));
        assert!(check(-1e5 - 1.0, -1e5));
    }

    #[test]
    fn kept_by_filter_handles_smooth_ends_orthogonal_misses_and_corners() {
        let seg = |p0: [f64; 3], p1: [f64; 3]| {
            Curve::Nurbs(Arc::new(
                NurbsCurve::new(
                    KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                    vec![p0, p1],
                    None,
                )
                .unwrap(),
            ))
        };
        let dom = e(0.0, 1.0);
        let span = |c: &Curve, joins: [Join; 2]| super::Span {
            ivl: dom,
            start: c.point(0.0),
            end: c.point(1.0),
            joins,
        };
        let eval = |a: &Curve, b: &Curve, t: [f64; 2], j1: [Join; 2], j2: [Join; 2]| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let search = Search {
                c: [Ranged::new(a, dom, 1e-3), Ranged::new(b, dom, 1e-3)],
                reach: 1e-3,
                budget: &mut budget,
                stop: &stop,
            };
            let gap = a.point(t[0]).distance(b.point(t[1]));
            search.kept_by_filter(Pair { t, gap }, &span(a, j1), &span(b, j2))
        };

        // 1. Orthogonal skew nearest approach in interior of both spans -> kept
        let x_line = seg([0.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
        let y_line = seg([0.5, -0.5, 1e-4], [0.5, 0.5, 1e-4]);
        assert!(eval(
            &x_line,
            &y_line,
            [0.5, 0.5],
            [Join::Smooth; 2],
            [Join::Smooth; 2]
        ));

        // 2. Non-orthogonal miss in interior of both spans -> dropped
        assert!(!eval(
            &x_line,
            &y_line,
            [0.2, 0.5],
            [Join::Smooth; 2],
            [Join::Smooth; 2]
        ));

        // 3. Smooth end of span 1 where next span approaches closer (u1.dot(gap) > limit) -> dropped
        let ahead = seg([1.0 + 1e-4, 0.0, 0.0], [1.0 + 1e-4, 1.0, 0.0]);
        assert!(!eval(
            &x_line,
            &ahead,
            [1.0, 0.0],
            [Join::Gap, Join::Smooth],
            [Join::Gap; 2]
        ));
        // Same geometry at a real curve end (Join::Gap) -> kept
        assert!(eval(
            &x_line,
            &ahead,
            [1.0, 0.0],
            [Join::Gap, Join::Gap],
            [Join::Gap; 2]
        ));

        // 4. Smooth start of span 2 where previous span approaches closer (u2.dot(gap) < -limit) -> dropped
        let before = seg([0.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let past = seg([1e-4, 0.5, 0.0], [1.0 + 1e-4, 0.5, 0.0]);
        assert!(!eval(
            &before,
            &past,
            [0.5, 0.0],
            [Join::Gap; 2],
            [Join::Smooth, Join::Gap]
        ));
        // Same at a Corner join -> kept
        assert!(eval(
            &before,
            &past,
            [0.5, 0.0],
            [Join::Gap; 2],
            [Join::Corner, Join::Gap]
        ));

        // 5. Diagonal combined-direction drops when gap is nearly orthogonal to u1 (u1.dot(gap) = 0)
        // but (-u2 - u1).dot(gap) < -limit: span 1 at smooth end (u1 = +x), span 2 at end (u2 = +y),
        // gap = (0, +1e-4, 0) -> u1.dot(gap) = 0, (-u2 - u1).dot(gap) = -1e-4 < -1e-6 -> dropped
        let vert = seg([1.0, -1.0, 0.0], [1.0, 1e-4, 0.0]);
        assert!(!eval(
            &x_line,
            &vert,
            [1.0, 1.0],
            [Join::Gap, Join::Smooth],
            [Join::Gap, Join::Gap]
        ));
        // Smooth start of span 2 (u2 = -y) with gap = (0, +1e-4, 0) -> (u2 - u1).dot(gap) = -1e-4 -> dropped
        let vert_up = seg([1.0, 1e-4, 0.0], [1.0, 1.0, 0.0]);
        assert!(!eval(
            &x_line,
            &vert_up,
            [1.0, 0.0],
            [Join::Gap, Join::Smooth],
            [Join::Smooth, Join::Gap]
        ));
        // Symmetric on span 2 smooth end (u2 = +x), span 1 at end (u1 = +y), gap = (0, -1e-4, 0)
        // -> u2.dot(gap) = 0, (u2 + u1).dot(gap) = -1e-4 < -1e-6 -> dropped
        let up_end = seg([1.0, -1.0, 0.0], [1.0, 1e-4, 0.0]);
        let right_end = seg([0.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
        assert!(!eval(
            &up_end,
            &right_end,
            [1.0, 1.0],
            [Join::Gap; 2],
            [Join::Gap, Join::Smooth]
        ));
    }
}
