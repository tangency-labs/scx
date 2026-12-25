// Written for solidcorex. Apache-2.0.
//! Whether the walls a leaning profile sweeps by guide rails are shown clear of each other
//! (PF7963), loop by loop, read at the stations as the skin is (module `skin`).
//!
//! Sized as fast as it goes along the path, a leaning section passes the one before it, and two
//! walls that are no neighbours can then cross: an open chain from `(-1, 1)` by `(1, 1)` and
//! `(1, 2)` to `(-1, 2)`, leaning 30 degrees and sized by `1 + 4 s`, has its first line at `s =
//! 3/4` and its last at `s = 1/4` in one place. One of these shows a loop clear:
//!
//! - **One way** ([`passed_at`]). Every station carries every point of the loop past the plane of
//!   the station before and from behind its own, so the sections stack.
//! - **Seen once** ([`seen_once`]). Along a line, the profile sized evenly
//!   about it and not turned, its outline goes round the line one way and at most once. Seen along
//!   the line, a point of the walls lies on the ray of the one profile point it comes from. So two
//!   that are one place come from one profile point, at one size, and its height then tells its
//!   section. A square round the line may be sized as fast as asked. An open chain keeps short of the
//!   whole turn, clear of the zone at its least size: its two ends are two points, and on one ray
//!   their walls can cross.
//!
//! - **Nested or stacked** ([`apart`]). Seen along the path's start, every tangent line of a section's
//!   outline leaves another section strictly on its inner side, an open chain closed by the line between
//!   its ends; or the later of the two lies wholly past the earlier's plane, or the earlier behind the
//!   later's. One of these for every two sections, and nesting for the neighbours of one whose walls run
//!   back through it: this loop's walls, whatever another loop's do. The path may bend, as long as it goes on in that view and every section is seen
//!   from one side.
//!
//! None shows that the walls cross, so a profile refused may be a sound one. None reads a
//! path that comes back near itself, nor a wall against the end caps (the loft's own check).

use core::f64::consts::{PI, TAU};

use scx_num::certified::gamma;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::Segment;

use super::walls::{Profile, arc2, extent_along, farthest};
use super::{LawFault, Placement, refused};
use crate::error::MakeError;
use crate::frames::Stop;

/// The module's check of `profile` in `plane`, carried from the path's start `s0`, `t0` to the
/// stations `placed` at the fractions `at`.
///
/// # Errors
///
/// [`LawFault::SizedPast`] at the first station a loop none of the rules shows clear is passed at.
pub(super) fn clear(
    profile: Profile<'_>,
    plane: &Frame,
    (s0, t0): (Point3, UnitVec3),
    (at, placed): (&[f64], &[Placement]),
    zone: f64,
) -> Result<(), MakeError> {
    for l in profile.loops() {
        let outline = (l.0, profile.open());
        if let Some(stop) = passed_at(l.0, plane, t0, (at, placed))
            && !seen_once(outline, plane, (s0, t0), placed, zone)
            && !apart(outline, plane, (s0, t0), (placed, &[]))
        {
            return Err(refused(LawFault::SizedPast { stop }));
        }
    }
    Ok(())
}

/// Whether each loop of a leaning profile whose sections pass one another is shown clear by one of the
/// module's rules: `loops` in `plane`, `open` for a chain whose two ends are apart, each loop's walls
/// clear of themselves (a hole is cut from the solid of the outer loop, wherever the two walls meet),
/// carried from the path's start `s0`, `t0` to the stations `placed`. `back` holds for each loop, by
/// place, the stations whose own rates run that loop's walls back through the plane there: one with none
/// may be shown by the first rule too. A loop `back` does not name is not shown.
#[must_use]
pub fn shown_clear(
    (loops, open): (&[&[Segment]], bool),
    plane: &Frame,
    (s0, t0): (Point3, UnitVec3),
    (placed, back): (&[Placement], &[Vec<usize>]),
    zone: f64,
) -> bool {
    // only whether a station is passed is asked here, not where
    let at = vec![0.0; placed.len()];
    loops.iter().enumerate().all(|(i, l)| {
        back.get(i).is_some_and(|back| {
            (back.is_empty() && passed_at(l, plane, t0, (&at, placed)).is_none())
                || seen_once((l, open), plane, (s0, t0), placed, zone)
                || apart((l, open), plane, (s0, t0), (placed, back))
        })
    })
}

/// Whether the module's second rule shows the walls of `outline` clear of each other: the profile in
/// `plane` only slides along the line through the path's start `s0` along `t0` and is sized evenly
/// about it, at every station of `placed`, and the outline goes round the line one way and at most
/// once. `open` for a chain whose two ends are apart. Read at the stations: nothing is said of the
/// sections between them.
fn seen_once(
    (outline, open): (&[Segment], bool),
    plane: &Frame,
    (s0, t0): (Point3, UnitVec3),
    placed: &[Placement],
    zone: f64,
) -> bool {
    // a zone square to the line is up to this far in the leaning plane, seen along the line
    let across = zone / plane.z().dot(*t0).abs();
    sized_about(plane, (s0, t0), placed, (zone, farthest(outline)))
        .is_some_and(|k| goes_round_once((outline, open), k, across))
}

/// The first station whose next does not carry every point of `outline` one way past it; `None`
/// where every one does. The way of a point between two stations, along either's normal, is
/// linear over the profile: its least is read from the outline's extent (a bound, for a
/// free-form segment).
fn passed_at(
    outline: &[Segment],
    plane: &Frame,
    t0: UnitVec3,
    (at, placed): (&[f64], &[Placement]),
) -> Option<Stop> {
    let (x, y) = (plane.x().as_vec(), plane.y().as_vec());
    // the sections' normals face along the path, as the profile's does or the other way
    let facing = if plane.z().dot(*t0) < 0.0 { -1.0 } else { 1.0 };
    let section = |p: &Placement| (p.place(plane.origin()), p.apply(x), p.apply(y));
    for (pair, &u) in placed.windows(2).zip(at) {
        let [a, b] = pair else { continue };
        let ((oa, xa, ya), (ob, xb, yb)) = (section(a), section(b));
        for normal in [xa.cross(ya) * facing, xb.cross(yb) * facing] {
            let over = Vec2::new(normal.dot(xb - xa), normal.dot(yb - ya));
            let (least, _) = extent_along(outline, over);
            let ahead = normal.dot(ob - oa) + least;
            if ahead.is_nan() || ahead <= 0.0 {
                return Some(Stop::At(u));
            }
        }
    }
    None
}

/// The least size any of `placed` gives the profile, where every one only slides it along the line
/// through `s0` along `t0` and sizes its part square to the line evenly about it. It may turn, or be
/// sized across alone, by no more than leaves every point of a profile reaching `reach` within half
/// the zone of its ray from the line, where the line's own slide is counted in, and as near its height
/// along it: roundings, larger where the path lies far out. `None` otherwise.
fn sized_about(
    plane: &Frame,
    (s0, t0): (Point3, UnitVec3),
    placed: &[Placement],
    (zone, reach): (f64, f64),
) -> Option<f64> {
    let t = t0.as_vec();
    let square = |v: Vec3| v - t * v.dot(t);
    let axes = [plane.x().as_vec(), plane.y().as_vec()];
    placed.iter().try_fold(f64::INFINITY, |least, p| {
        let pairs = axes.map(|e| (square(e), square(p.apply(e))));
        let along = |f: fn(&(Vec3, Vec3)) -> f64| pairs.iter().map(f).sum::<f64>();
        let k = along(|(e, g)| e.dot(*g)) / along(|(e, _)| e.dot(*e));
        let off: f64 = pairs.iter().map(|(e, g)| (*g - *e * k).length()).sum();
        let ahead: f64 = axes
            .iter()
            .map(|e| (p.apply(*e).dot(t) - e.dot(t)).abs())
            .sum();
        let slid = square(p.place(s0) - s0).length();
        let even = k > 0.0 && slid + off * reach <= 0.5 * zone && ahead * reach <= 0.5 * zone;
        even.then_some(least.min(k))
    })
}

/// Whether `outline` goes round its plane's origin one way, and at most once: at every point the
/// origin lies on one side of the tangent line, by more than twice `zone` (the origin is within
/// one of the path's start), and the angles its segments take add up to no more than a turn.
/// Lines, arcs and circles; `false` for any other segment.
///
/// Only a closed outline, whose last end is its first start, may take the whole turn. An `open` one
/// leaves a gap between the rays of its ends. With `r` the least distance of a tangent line and `k`
/// the least size (1 at most), its points are `r` or more from the origin. Seen from the path's start,
/// within a zone of the origin, the gap is less by `PI zone / r` at most. Two sections' points across
/// it are `k r / 2` or more from the start, and each half a zone off its ray at most, so they are one
/// place only across `PI zone / (k r)` or less. A gap past twice the larger is clear.
fn goes_round_once((outline, open): (&[Segment], bool), k: f64, zone: f64) -> bool {
    let mut turned = 0.0;
    let mut near = f64::INFINITY;
    let mut way = None;
    for s in outline {
        let (a, b) = (s.start(), s.end());
        // the least and the most, over the segment, of `q x t`: the origin's distance to the
        // left of the tangent `t` at `q`
        let (lo, hi) = if let Some(g) = arc2(s) {
            // `r + c . e` counter-clockwise about `c`, `q = c + r e`
            let c = Vec2::new(g.centre.x, g.centre.y);
            let own = c.x * c.x + c.y * c.y;
            let (lo, hi) = extent_along(core::slice::from_ref(s), c);
            let left = |v: f64| g.radius + (v - own) / g.radius;
            match g.sense {
                Sense::Forward => (left(lo), left(hi)),
                Sense::Reversed => (-left(hi), -left(lo)),
            }
        } else if matches!(s, Segment::Line { .. }) {
            let d = b - a;
            let left = (a.x * d.y - a.y * d.x) / fmath::hypot(d.x, d.y);
            (left, left)
        } else {
            return false;
        };
        let sign = if lo > 2.0 * zone {
            1.0
        } else if hi < -2.0 * zone {
            -1.0
        } else {
            return false;
        };
        if *way.get_or_insert(sign) != sign {
            return false;
        }
        near = near.min(lo.abs().min(hi.abs()));
        turned += if matches!(s, Segment::Circle { .. }) {
            TAU
        } else {
            let by = sign * fmath::atan2(a.x * b.y - a.y * b.x, a.x * b.x + a.y * b.y);
            if by < 0.0 { by + TAU } else { by }
        };
    }
    if open {
        // `PI` at most: from half a turn on, what parts the rays is their length
        let room = TAU * (zone / (near * k.min(1.0)) + gamma(16 * outline.len()));
        (TAU - turned).min(PI) > room
    } else {
        turned <= TAU * (1.0 + gamma(64))
    }
}

/// The most comparisons of a tangent line with a segment [`apart`] makes for one loop: past it the loop is
/// not shown clear. Its scans of the planes ([`beyond`]) over all earlier stations are not counted.
const MOST_TESTS: usize = 20_000_000;
/// The most times the part of an arc between two tangents is halved ([`leaves_inside`]).
const HALVINGS: u32 = 10;

/// A station's section: its origin, its axes, and `T . (x cross y)`, `T` the direction it is seen along.
#[derive(Clone, Copy)]
struct Seen {
    o: Point3,
    x: Vec3,
    y: Vec3,
    turn: f64,
}

impl Seen {
    fn at(&self, q: Point2) -> Vec3 {
        self.o.to_vec() + self.along(Vec2::new(q.x, q.y))
    }

    fn along(&self, d: Vec2) -> Vec3 {
        self.x * d.x + self.y * d.y
    }

    /// How large its points' coordinates are at most, for a profile reaching `reach`.
    fn size(&self, reach: f64) -> f64 {
        self.o.to_vec().length() + (self.x.length() + self.y.length()) * reach
    }
}

/// Whether the module's third rule shows the walls of `outline` clear of each other: no two of the
/// sections `placed` have a point in common.
///
/// `T` is the path's direction at its start. It is a view of the whole path only where the path goes on
/// along it from every station to the next and every section is seen from the side the first is, neither
/// edge on; a path that turns back in it, or a section that does, is not shown.
///
/// For any two sections, every rounding taken against it, one of:
///
/// - **Nested.** In the view every tangent line of the one has the other strictly on the inner side
///   ([`leaves_inside`]): a point of the outer lies on a tangent line of its own, so it is no point of the
///   inner. An open chain is closed by the line between its ends, also a tangent line then: without it two
///   ends on one ray meet between two stations unseen. Nesting carries on: the inner's hull lies where every
///   tangent of the outer goes round it, inside the outer's hull, so over a stretch where each section
///   holds the one before it, it holds them all.
/// - **Stacked** ([`beyond`]). The later lies past the earlier's plane, or the earlier behind the later's.
///
/// Two neighbours that only stack at their stations can fold between them where one's walls run back
/// through its own plane, so the neighbours of a station of `back` have to nest, and any others that do not
/// nest stack both ways, as [`passed_at`] asks.
///
/// Lines, arcs and circles; an outline with any other segment is not shown.
///
/// perf: every pair of stations is read, but for those within one stretch, asked only of a leaning profile
/// whose sections pass one another; the comparisons with tangent lines are capped ([`MOST_TESTS`]), the
/// scans of the planes are not.
fn apart(
    (outline, open): (&[Segment], bool),
    plane: &Frame,
    (s0, t0): (Point3, UnitVec3),
    (placed, back): (&[Placement], &[usize]),
) -> bool {
    let read = |s: &Segment| matches!(s, Segment::Line { .. }) || arc2(s).is_some();
    let (Some(first), Some(last)) = (outline.first(), outline.last()) else {
        return false;
    };
    if !outline.iter().all(read) {
        return false;
    }
    let mut closed = outline.to_vec();
    if open {
        closed.push(Segment::line(last.end(), first.start()));
    }
    let t = t0.as_vec();
    let on_path: Vec<Vec3> = placed.iter().map(|p| p.place(s0).to_vec()).collect();
    let goes_on = on_path
        .windows(2)
        .all(|w| matches!(w, [a, b] if t.dot(*b - *a) > gamma(16) * (a.length() + b.length())));
    let seen: Vec<Seen> = placed
        .iter()
        .map(|p| {
            let (x, y) = (p.apply(plane.x().as_vec()), p.apply(plane.y().as_vec()));
            Seen {
                o: p.place(plane.origin()),
                x,
                y,
                turn: t.dot(x.cross(y)),
            }
        })
        .collect();
    let facing = if plane.z().dot(t) < 0.0 { -1.0 } else { 1.0 };
    let one_side = seen
        .iter()
        .all(|s| s.turn * facing > gamma(64) * s.x.length() * s.y.length());
    if !(goes_on && one_side) {
        return false;
    }
    let l = closed.as_slice();
    let mut left = MOST_TESTS;
    // the first station from which on each section holds the one before it, or is held by it
    let mut runs = [0, 0];
    (1..seen.len()).all(|b| {
        let (Some(before), Some(here)) = (seen.get(b - 1), seen.get(b)) else {
            return false;
        };
        for (since, (outer, inner)) in runs.iter_mut().zip([(here, before), (before, here)]) {
            if !leaves_inside((l, outer), (l, inner), t, &mut left) {
                *since = b;
            }
        }
        let nested = |a: usize| runs.iter().any(|&since| a >= since);
        let runs_back = back.iter().any(|&k| k == b || k + 1 == b);
        let stack = beyond((l, here), before, facing) && beyond((l, before), here, -facing);
        if !nested(b - 1) && (runs_back || !stack) {
            return false;
        }
        seen.iter().take(b).enumerate().all(|(a, earlier)| {
            nested(a)
                || beyond((l, here), earlier, facing)
                || beyond((l, earlier), here, -facing)
                || leaves_inside((l, here), (l, earlier), t, &mut left)
                || leaves_inside((l, earlier), (l, here), t, &mut left)
        })
    })
}

/// Whether every point of `outline` at the section `at` lies strictly past the plane of `of`, on the side
/// its normal `x cross y` times `way` faces.
fn beyond((outline, at): (&[Segment], &Seen), of: &Seen, way: f64) -> bool {
    let n = of.x.cross(of.y) * way;
    let (least, _) = extent_along(outline, Vec2::new(n.dot(at.x), n.dot(at.y)));
    let reach = farthest(outline);
    n.dot(at.o - of.o) + least
        > gamma(64) * of.x.length() * of.y.length() * (at.size(reach) + of.size(0.0))
}

/// Whether, seen along `t`, every tangent line of the first outline at its section has the whole second
/// one at its own strictly on one side, the same all round. Lines, arcs and circles.
///
/// With `D` the image of the tangent's direction and `Q` that of its point, the side of the second's point
/// `P` is the sign of `t . (D cross (P - Q))`, linear over the second outline: its least is read from the
/// extent. Along an arc of angle `2 h` between two tangents, the tangent's direction is `u D0 + v D1`,
/// `1 <= u + v <= 1 / cos h`, and the side is `u f0 + v f1 - (u + v - 1) r T`, `T = t . (x cross y)` of the
/// section and `r` the radius, both signed as the arc turns: so no less than the lesser of `f0` and `f1`,
/// less `(1 / cos h - 1) r T` where that is positive. The arc is halved until that tells.
fn leaves_inside(
    (outer, at): (&[Segment], &Seen),
    (inner, from): (&[Segment], &Seen),
    t: Vec3,
    left: &mut usize,
) -> bool {
    let (far_in, far_out) = (farthest(inner), farthest(outer));
    let size = at.size(far_out) + from.size(far_in);
    // the least of the second outline to the left of the tangent along `d` at `q`, then to the right,
    // the rounding taken off both
    let mut sides = |d: Vec2, q: Point2| -> Option<[f64; 2]> {
        *left = left.checked_sub(inner.len())?;
        let d3 = at.along(d);
        let normal = t.cross(d3);
        let over = Vec2::new(normal.dot(from.x), normal.dot(from.y));
        let (lo, hi) = extent_along(inner, over);
        let off = normal.dot(from.o.to_vec() - at.at(q));
        let slack = gamma(128)
            * d3.length()
                .max((at.x.length() + at.y.length()) * d.length())
            * size;
        Some([off + lo - slack, -(off + hi) - slack])
    };
    let mut way: Option<usize> = None;
    for s in outer {
        let Some(g) = arc2(s) else {
            let Some(two) = sides(s.end() - s.start(), s.start()) else {
                return false;
            };
            let w = *way.get_or_insert_with(|| usize::from(two[0] <= 0.0));
            if two.get(w).is_none_or(|v| v.is_nan() || *v <= 0.0) {
                return false;
            }
            continue;
        };
        let turns = if g.sense == Sense::Forward { 1.0 } else { -1.0 };
        let mut tangent = |angle: f64| {
            let (sin, cos) = fmath::sin_cos(angle);
            sides(
                Vec2::new(-sin * turns, cos * turns),
                Point2::new(g.centre.x + g.radius * cos, g.centre.y + g.radius * sin),
            )
        };
        // arcs under half a turn, so that the tangent between two is of their span
        let parts = 4;
        let step = g.sweep / f64::from(parts);
        let mut todo: Vec<(f64, f64, u32)> = (0..parts)
            .map(|k| (g.a0 + step * f64::from(k), step, 0))
            .collect();
        while let Some((a0, wide, depth)) = todo.pop() {
            let (Some(two), Some(on)) = (tangent(a0), tangent(a0 + wide)) else {
                return false;
            };
            let w = *way.get_or_insert_with(|| usize::from(two[0] <= 0.0));
            let (Some(f0), Some(f1)) = (two.get(w), on.get(w)) else {
                return false;
            };
            let least = f0.min(*f1);
            if least.is_nan() || least <= 0.0 {
                return false;
            }
            let side = if w == 0 { turns } else { -turns };
            let round = (side * g.radius * at.turn).max(0.0);
            let over = (1.0 / fmath::cos(0.5 * wide) - 1.0) * (1.0 + gamma(8)) + gamma(8);
            if least > over * round * (1.0 + gamma(8)) {
                continue;
            }
            if depth == HALVINGS {
                return false;
            }
            let half = 0.5 * wide;
            todo.push((a0, half, depth + 1));
            todo.push((a0 + half, half, depth + 1));
        }
    }
    true
}
