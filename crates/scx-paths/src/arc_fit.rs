// Written for solidcorex. Apache-2.0.
//! Tangent circular arcs in space, as path segments ([`PathSeg`]): the arc that leaves a point
//! along a direction and passes through another ([`arc_leaving`]); the biarc, two such arcs joined
//! tangent, from a point and direction to another point and direction ([`biarc`]); and the arcs
//! that follow a free span within a tolerance ([`fit_arcs`]). A cable or a hose laid through
//! points it must pass, each with its direction there, is swept along these: they keep its
//! tangent continuous, and a sweep along arcs and lines builds where it bends a few radii tight.
//!
//! # The bound of a fit
//!
//! In the frame of an arc (origin at its start, `u` outward from its centre, `v` along it, `h`
//! along its axis) the span's homogeneous Bernstein coefficients `U, V, H, W` give polynomials
//! whose coefficients bound them over a whole stretch:
//!
//! - `H / W`, how far it lies off the arc's plane;
//! - `(U^2 + V^2 + 2 r U W) / W^2`, which is `rho^2 - r^2` for its distance `rho` from the axis:
//!   how far it lies off the arc's cylinder;
//! - `V`, and the same for the arc's end: how far it strays past either end;
//! - `P V' - V P'` with `P = U + r W`, the sign of its turn about the axis: never negative, the
//!   span runs along the arc from end to end without turning back.
//!
//! So each point of the span lies near the arc, and, the span's angle about the axis running from
//! the arc's one end to its other, each point of the arc has a point of the span near it.
//! The bounds hold over the whole stretch, with no sampling; the coefficients are plain doubles,
//! their rounding allowed for by a share of the size of the terms (`SLACK`, the pin's figure:
//! 2^-40, against a few hundred roundings of 2^-53 in a product of degree 18). That share is an
//! allowance, not outward rounding: a turn back smaller than it passes, so that the span never
//! turns back is not certified.
//!
//! | pin (`cad_geom::arc_fit`) | here |
//! |---|---|
//! | `arc_leaving`, `biarc`, `fit_arcs`, `corner_setback`, `MIN_ARC_TURN` | the same names; a direction is a [`UnitVec3`] |
//!
//! `scx_planar::fit` is the same for a piece of a sketch, by angles in its plane; it has no form
//! for a span that leaves every plane.

use core::f64::consts::PI;

use scx_num::fmath;
use scx_num::vector3d::{Point3, UnitVec3, Vec3, sqrt};
use scx_nurbs::bezier::binomial;

use crate::space_path::{H, PathSeg, SpaceBezier, split_at};

/// The least turn (radians) [`arc_leaving`] makes an arc of: less is a line (the pin's figure).
pub const MIN_ARC_TURN: f64 = 1e-9;

// The pin's figures.
/// The largest radius (mm) of an arc [`fit_arcs`] gives: a wider one is its chord.
const MAX_ARC_RADIUS: f64 = 1e7;
/// Deepest halving of a span while it is fitted.
const MAX_FIT_DEPTH: u32 = 30;
/// Most stretches of a span tried before it is given up.
const MAX_FIT_STEPS: usize = 1 << 16;
/// Deepest halving of a stretch while one piece is proved to follow it.
const MAX_CELL_DEPTH: u32 = 12;
/// A stretch no larger than this (mm) is a point.
const POINT: f64 = 1e-9;
/// The rounding allowed for, as a share of the size of the terms a bound is formed from.
const SLACK: f64 = 1.0 / (1_u64 << 40) as f64;
/// How near a piece's ends the stretch must start and end along it, as a share of the tolerance.
const ENDS_HELD: f64 = 1e-3;
/// The share of the tolerance the span may use; the rest covers the ends ([`ENDS_HELD`]).
const ROOM: f64 = 0.99;

/// How many times the rounding of its joint a leg of a [`biarc`] is at least.
const LEG: f64 = 1e5;
/// The most a [`biarc`]'s stored pieces turn from the directions asked or from each other: the
/// distance of the unit vectors, about the angle in radians.
const TURNED: f64 = 1e-4;

/// The segment from `a` leaving along `t` to `b`: the circular arc tangent to `t` at `a` through
/// `b`, turning by twice the angle between `t` and the chord. The line from `a` to `b` where `b`
/// is straight ahead (the arc would turn by less than [`MIN_ARC_TURN`]), where it is straight
/// behind (no one circle), or where the points coincide.
#[must_use]
pub fn arc_leaving(a: Point3, t: UnitVec3, b: Point3) -> PathSeg {
    let line = PathSeg::Line { a, b };
    let chord = b - a;
    let ahead = t.dot(chord);
    // Taken square to the tangent twice: once leaves a rounding of the chord along it, which for a
    // point almost straight ahead is more than the side itself.
    let side = chord - t * ahead;
    let side = side - t * t.dot(side);
    let off = side.length();
    // (the pin's share: a side no more than the rounding of the chord is straight on)
    if off <= 1e-9 * chord.length() && ahead >= 0.0 {
        return line;
    }
    let Some(normal) = side.normalized() else {
        return line;
    };
    let Some(axis) = t.cross(*normal).normalized() else {
        return line;
    };
    // The angle between the tangent and the chord, doubled.
    let angle = 2.0 * fmath::atan2(off, ahead);
    if angle.is_nan() || angle < MIN_ARC_TURN {
        return line;
    }
    let radius = chord.dot(chord) / (2.0 * off);
    PathSeg::Arc {
        a,
        centre: a + normal * radius,
        axis: *axis,
        angle,
    }
}

/// The direction at `b` of the arc from `a` leaving along `t` through `b`: `t` mirrored in the
/// chord's normal plane (`t` itself where the points coincide).
fn arriving(a: Point3, t: UnitVec3, b: Point3) -> UnitVec3 {
    (b - a)
        .normalized()
        .and_then(|c| (c * (2.0 * t.dot(*c)) - *t).normalized())
        .unwrap_or(t)
}

/// The biarc from `p0` leaving along `t0` to `p1` arriving along `t1`: two arcs
/// ([`arc_leaving`], so a line where one is straight) meeting tangent at the joint, their tangent
/// lengths equal. Directions alike give a line or an S where they lead to `p1` (or across the
/// chord). `None` where the points coincide, where alike directions lead back from `p1` (no biarc
/// joins them), where the joint falls on one of the points (directions opposite along the chord, or
/// `t0 - t1` along it: one arc would have no length) or so near one that the rounding of its
/// coordinates would turn the arc between them, or for a point that is not finite.
#[must_use]
pub fn biarc(p0: Point3, t0: UnitVec3, p1: Point3, t1: UnitVec3) -> Option<[PathSeg; 2]> {
    let v = p1 - p0;
    let vv = v.dot(v);
    if !(vv > 0.0 && vv.is_finite()) {
        return None;
    }
    // The tangent length d: 2 (1 - t0.t1) d^2 + 2 v.(t0 + t1) d - v.v = 0, its positive root.
    let leading = 2.0 * (1.0 - t0.dot(*t1));
    let d = if leading.abs() < 1e-12 {
        // Alike directions: a line or an S where they lead to the next point (or across it).
        let along = v.dot(*t1);
        if along.abs() < 1e-12 * sqrt(vv) {
            sqrt(vv) / 2.0
        } else if along > 0.0 {
            vv / (4.0 * along)
        } else {
            return None;
        }
    } else {
        let b = v.dot(*t0 + *t1);
        let root = sqrt(b * b + leading * vv);
        // (the form whose sum does not cancel)
        if b > 0.0 {
            vv / (b + root)
        } else {
            (root - b) / leading
        }
    };
    if !(d.is_finite() && d > 0.0) {
        return None;
    }
    let joint = (p0 + t0 * d).midpoint(p1 - t1 * d);
    // The joint is stored to within `4 EPSILON (size + d)`: `u = EPSILON / 2` a coordinate for each
    // of the sums, twice for the midpoint, over three coordinates. An arc is none below the pin's
    // share of the chord, nor where that rounding could turn it by more than `1 / LEG`.
    let size = p0.to_vec().length().max(p1.to_vec().length());
    let least = (MIN_ARC_TURN * sqrt(vv)).max(LEG * 4.0 * f64::EPSILON * (size + d));
    let long = |leg: Vec3| leg.length() > least;
    if !(long(joint - p0) && long(p1 - joint)) {
        return None;
    }
    // The second arc leaves the joint as the first arrives there.
    let on = arriving(p0, t0, joint);
    let pieces = [arc_leaving(p0, t0, joint), arc_leaving(joint, on, p1)];
    // The pieces as stored run as asked, or there is no answer.
    let [first, second] = &pieces;
    let ((leaves, meets), (parts, arrives)) = (first.tangents()?, second.tangents()?);
    [(leaves, *t0), (meets, parts), (arrives, *t1)]
        .iter()
        .all(|&(is, asked)| (is - asked).length() <= TURNED)
        .then_some(pieces)
}

/// How far a circular arc rounding the corner at `at`, between the straights from `prev` and to
/// `next`, sets back from the corner along each straight, for each unit of its radius: the
/// tangent of half the turn, in a form that keeps its digits on both sides of a right angle.
/// `None` where the path runs straight on (a turn of no more than [`MIN_ARC_TURN`]) or `at` lies
/// on a neighbour; infinite where the path folds back, which no arc rounds.
#[must_use]
pub fn corner_setback(prev: Point3, at: Point3, next: Point3) -> Option<f64> {
    let (u, v) = ((at - prev).normalized()?, (next - at).normalized()?);
    let (sin, cos) = (u.cross(*v).length(), u.dot(*v));
    if fmath::atan2(sin, cos) <= MIN_ARC_TURN {
        return None;
    }
    Some(if sin == 0.0 {
        f64::INFINITY
    } else if cos >= 0.0 {
        sin / (1.0 + cos)
    } else {
        (1.0 - cos) / sin
    })
}

/// The lines and circular arcs (each of at most half a turn), end to end, that follow `span`
/// within `tol`, both ways: every point of the span lies within `tol` of them, and every point of
/// theirs within `tol` of the span, over the whole of it (see the module). The first starts where
/// the span does and the last ends where it does. They join tangent, but where the span itself
/// turns back (a cusp) or an arc wider than 1e7 mm is taken as its chord. Stretches of the span
/// no larger than 1e-9 mm are passed over.
///
/// `None` for a tolerance that is not finite and above zero, a span of no length, or one no
/// pieces were proved to follow.
#[must_use]
pub fn fit_arcs(span: &SpaceBezier, tol: f64) -> Option<Vec<PathSeg>> {
    if !(tol.is_finite() && tol > 0.0) {
        return None;
    }
    let mut out = Vec::new();
    // The stretches still to fit, the next one last.
    let mut todo = vec![(span.ctrl().to_vec(), 0_u32)];
    for _ in 0..MAX_FIT_STEPS {
        let Some((ctrl, depth)) = todo.pop() else {
            return (!out.is_empty()).then_some(out);
        };
        let points: Vec<Point3> = ctrl.iter().map(|q| point_of(*q)).collect();
        let (&p0, &p1) = (points.first()?, points.last()?);
        if points.iter().all(|p| p.distance(p0) <= POINT) {
            continue;
        }
        let pieces = leaving(points.iter())
            .zip(leaving(points.iter().rev()))
            .and_then(|(t0, back)| match biarc(p0, t0, p1, -back) {
                // a stretch that turns back on its own line has no biarc: its chord is tried
                None if t0.dot(*back) > 0.0 && p0.distance(p1) > POINT => Some([
                    PathSeg::Line { a: p0, b: p1 },
                    PathSeg::Line { a: p1, b: p1 },
                ]),
                pieces => pieces,
            })
            .map(|[first, second]| {
                let joint = second.start();
                match (chord_if_wide(&first, joint), chord_if_wide(&second, p1)) {
                    (PathSeg::Line { a, .. }, PathSeg::Line { b, .. }) => {
                        vec![PathSeg::Line { a, b }]
                    }
                    (first, second) => vec![first, second],
                }
            });
        match pieces.filter(|pieces| followed(&ctrl, pieces, tol)) {
            Some(pieces) => out.extend(pieces),
            None if depth < MAX_FIT_DEPTH => {
                let (left, right) = split_at(&ctrl, 0.5);
                todo.push((right, depth + 1));
                todo.push((left, depth + 1));
            }
            None => return None,
        }
    }
    None
}

/// The homogeneous control's own coordinates `(x w, y w, z w)`.
fn weighted(q: H) -> Vec3 {
    Vec3::new(q[0], q[1], q[2])
}

/// The control point (its weight is above zero: a [`SpaceBezier`]'s, or a mean of them).
fn point_of(q: H) -> Point3 {
    (weighted(q) * (1.0 / q[3])).to_point()
}

/// The direction a Bezier over these points leaves its first one in: to the first that is not
/// that point ([`POINT`]).
fn leaving<'a>(mut points: impl Iterator<Item = &'a Point3>) -> Option<UnitVec3> {
    let from = *points.next()?;
    points
        .find(|p| p.distance(from) > POINT)
        .and_then(|p| (*p - from).normalized())
}

/// `piece`, or its chord to `end` (where it ends) for an arc wider than [`MAX_ARC_RADIUS`].
fn chord_if_wide(piece: &PathSeg, end: Point3) -> PathSeg {
    match *piece {
        PathSeg::Arc { a, centre, .. } if a.distance(centre) > MAX_ARC_RADIUS => {
            PathSeg::Line { a, b: end }
        }
        _ => *piece,
    }
}

/// Whether `pieces` (one, or two joined tangent) are proved to follow the stretch `ctrl` within
/// `tol`, both ways. The stretch is cut where it crosses the plane square to two pieces at their
/// joint, and each part proved against its own piece.
fn followed(ctrl: &[H], pieces: &[PathSeg], tol: f64) -> bool {
    match pieces {
        [only] => follows(ctrl, only, tol),
        [first, second] => first
            .tangents()
            .and_then(|(_, along)| crossing(ctrl, second.start(), along))
            .is_some_and(|t| {
                let (before, after) = split_at(ctrl, t);
                follows(&before, first, tol) && follows(&after, second, tol)
            }),
        _ => false,
    }
}

/// Where the stretch `ctrl` crosses the plane through `joint` square to `along`, from behind it to
/// ahead of it; `None` where it does not start behind and end ahead.
fn crossing(ctrl: &[H], joint: Point3, along: Vec3) -> Option<f64> {
    let ahead: Vec<f64> = ctrl
        .iter()
        .map(|q| (weighted(*q) - joint.to_vec() * q[3]).dot(along))
        .collect();
    if !(*ahead.first()? < 0.0 && *ahead.last()? > 0.0) {
        return None;
    }
    let (mut low, mut high) = (0.0, 1.0);
    for _ in 0..50 {
        let t = 0.5 * (low + high);
        if *cut(&ahead, t).1.first()? < 0.0 {
            low = t;
        } else {
            high = t;
        }
    }
    Some(0.5 * (low + high))
}

/// Whether the one `piece` is proved to follow the stretch `ctrl` within `tol`, both ways. The
/// stretch must start and end at the piece's ends, within [`ENDS_HELD`] of `tol` along it; what of
/// the piece is past the stretch's own ends is that short, and the room left for it ([`ROOM`]) ten
/// times that.
fn follows(ctrl: &[H], piece: &PathSeg, tol: f64) -> bool {
    let Some(track) = Track::of(piece) else {
        return false;
    };
    let points: Vec<Point3> = ctrl.iter().map(|q| point_of(*q)).collect();
    let (Some(first), Some(last)) = (points.first(), points.last()) else {
        return false;
    };
    let size = points
        .iter()
        .chain([&track.a])
        .fold(0.0, |m: f64, p| m.max(p.to_vec().length()));
    let room = ROOM * tol - SLACK * size;
    let cell = track.cell(ctrl);
    let ends = |at: Option<[f64; 3]>, short: Short| {
        at.is_some_and(|[u, v, _]| short.of(u, v, 1.0).abs() <= ENDS_HELD * tol)
    };
    first.distance(piece.start()) <= room
        && last.distance(piece.end()) <= room
        && ends(cell.start(), Short::AT_START)
        && ends(cell.end(), track.end)
        && track.holds(&cell, room, 0)
}

/// How far a point `(u, v)` lies short of a line across a [`Track`], as `u u' + v v' + c`.
#[derive(Clone, Copy)]
struct Short {
    u: f64,
    v: f64,
    c: f64,
}

impl Short {
    /// Past the piece's start: `v` itself.
    const AT_START: Self = Self {
        u: 0.0,
        v: 1.0,
        c: 0.0,
    };

    /// Of the point `(u, v) / w`, times `w`.
    fn of(self, u: f64, v: f64, w: f64) -> f64 {
        self.u * u + self.v * v + self.c * w
    }
}

/// The frame a piece is compared in: origin at its start, `y` along its direction there, `x` away
/// from its centre (any direction square to a line), `k` square to both.
struct Track {
    a: Point3,
    x: UnitVec3,
    y: UnitVec3,
    k: UnitVec3,
    /// An arc's radius; none for a line.
    radius: Option<f64>,
    /// How far a point lies short of the piece's end: off the line from an arc's centre through
    /// its end, or along a line.
    end: Short,
}

impl Track {
    /// Of a line, or an arc of at most half a turn (what lies between its two end rays is then
    /// what lies on the right side of both).
    fn of(piece: &PathSeg) -> Option<Self> {
        match *piece {
            PathSeg::Line { a, b } => {
                let [y, k, x] = (b - a).make_unit_ortho_vectors(None).ok()?;
                Some(Self {
                    a,
                    x,
                    y,
                    k,
                    radius: None,
                    end: Short {
                        u: 0.0,
                        v: -1.0,
                        c: a.distance(b),
                    },
                })
            }
            PathSeg::Arc {
                a,
                centre,
                axis,
                angle,
            } if angle > 0.0 && angle <= PI => {
                let (x, k) = ((a - centre).normalized()?, axis.normalized()?);
                let radius = a.distance(centre);
                let (sin, cos) = fmath::sin_cos(angle);
                Some(Self {
                    a,
                    x,
                    y: k.cross(*x).normalized()?,
                    k,
                    radius: Some(radius),
                    end: Short {
                        u: sin,
                        v: -cos,
                        c: radius * sin,
                    },
                })
            }
            _ => None,
        }
    }

    /// The stretch `ctrl` in this frame.
    fn cell(&self, ctrl: &[H]) -> Cell {
        let along = |d: UnitVec3| -> Vec<f64> {
            ctrl.iter()
                .map(|q| (weighted(*q) - self.a.to_vec() * q[3]).dot(*d))
                .collect()
        };
        Cell {
            u: along(self.x),
            v: along(self.y),
            h: along(self.k),
            w: ctrl.iter().map(|q| q[3]).collect(),
        }
    }

    /// Whether `cell` is held within `room` of the piece and to running along it without
    /// turning back, but for [`SLACK`], halved as often as it takes; not once a point of it lies further off.
    fn holds(&self, cell: &Cell, room: f64, depth: u32) -> bool {
        if self.bound(cell) <= room && self.advances(cell) {
            return true;
        }
        if depth >= MAX_CELL_DEPTH {
            return false;
        }
        let (left, right) = cell.halves();
        left.end().is_some_and(|p| self.off(p) <= room)
            && self.holds(&left, room, depth + 1)
            && self.holds(&right, room, depth + 1)
    }

    /// How far the point `(u, v, h)` lies off the piece's whole circle or line.
    fn off(&self, [u, v, h]: [f64; 3]) -> f64 {
        let across = match self.radius {
            Some(r) => {
                let f = u * u + v * v + 2.0 * r * u;
                f.abs() / (r + sqrt((r * r + f).max(0.0)))
            }
            None => u.abs(),
        };
        fmath::hypot(across, h)
    }

    /// A bound on how far any point of `cell` lies from the piece: its distance off the circle (or
    /// line) in the piece's plane, how far it strays past an end (and that stray squared over the
    /// radius left, what the circle falls away over it), and its height off the plane.
    fn bound(&self, cell: &Cell) -> f64 {
        let w_min = least(&cell.w);
        if !(w_min.is_finite() && w_min > 0.0) {
            return f64::INFINITY;
        }
        let (mu, mv, mw) = (most(&cell.u), most(&cell.v), most(&cell.w));
        let end = self.end;
        let short = zip3(&cell.u, &cell.v, &cell.w, |u, v, w| end.of(u, v, w));
        let terms = end.u.abs() * mu + end.v.abs() * mv + end.c.abs() * mw + mv;
        let stray = ((-least(&cell.v)).max(-least(&short)).max(0.0) + SLACK * terms) / w_min;
        let across = match self.radius {
            Some(r) => {
                let f = zip3(
                    &product(&cell.u, &cell.u),
                    &product(&cell.v, &cell.v),
                    &product(&cell.u, &cell.w),
                    |uu, vv, uw| uu + vv + 2.0 * r * uw,
                );
                // |rho^2 - r^2| <= gap, so rho is at least the root of r^2 - gap, and |rho - r| =
                // |rho^2 - r^2| / (rho + r) at most this.
                let gap =
                    (most(&f) + SLACK * (mu * mu + mv * mv + 2.0 * r * mu * mw)) / (w_min * w_min);
                let radial = gap / (r + sqrt((r * r - gap).max(0.0)));
                radial + stray + stray * stray / (r - radial).max(0.5 * r)
            }
            None => mu / w_min + stray,
        };
        fmath::hypot(across, most(&cell.h) / w_min)
    }

    /// Whether `cell` never turns back along the piece: the numerator of its turn about the arc's
    /// axis (of its speed along a line) has no coefficient below zero but for rounding.
    fn advances(&self, cell: &Cell) -> bool {
        let p: Vec<f64> = match self.radius {
            Some(r) => cell.u.iter().zip(&cell.w).map(|(u, w)| u + r * w).collect(),
            None => cell.w.clone(),
        };
        let (dp, dv) = (steps(&p), steps(&cell.v));
        let (ahead, back) = (product(&p, &dv), product(&cell.v, &dp));
        let turn: Vec<f64> = ahead.iter().zip(&back).map(|(a, b)| a - b).collect();
        least(&turn) >= -SLACK * (most(&p) * most(&dv) + most(&cell.v) * most(&dp))
    }
}

/// A stretch of a span in a [`Track`]'s frame: the Bernstein coefficients of its homogeneous
/// coordinates and its weight.
struct Cell {
    u: Vec<f64>,
    v: Vec<f64>,
    h: Vec<f64>,
    w: Vec<f64>,
}

impl Cell {
    fn start(&self) -> Option<[f64; 3]> {
        let w = self.w.first()?;
        Some([
            self.u.first()? / w,
            self.v.first()? / w,
            self.h.first()? / w,
        ])
    }

    fn end(&self) -> Option<[f64; 3]> {
        let w = self.w.last()?;
        Some([self.u.last()? / w, self.v.last()? / w, self.h.last()? / w])
    }

    fn halves(&self) -> (Self, Self) {
        let [(u0, u1), (v0, v1), (h0, h1), (w0, w1)] =
            [&self.u, &self.v, &self.h, &self.w].map(|c| cut(c, 0.5));
        let half = |u, v, h, w| Self { u, v, h, w };
        (half(u0, v0, h0, w0), half(u1, v1, h1, w1))
    }
}

/// De Casteljau on Bernstein coefficients: those of the parts before and after `t`.
fn cut(c: &[f64], t: f64) -> (Vec<f64>, Vec<f64>) {
    let (mut left, mut right) = (Vec::with_capacity(c.len()), Vec::with_capacity(c.len()));
    let mut rest = c.to_vec();
    while let (Some(&first), Some(&last)) = (rest.first(), rest.last()) {
        left.push(first);
        right.push(last);
        rest = rest
            .iter()
            .zip(rest.iter().skip(1))
            .map(|(a, b)| a + (b - a) * t)
            .collect();
    }
    right.reverse();
    (left, right)
}

/// The Bernstein coefficients of the product of two Bernstein polynomials (Farouki and Rajan,
/// "Algorithms for polynomials in Bernstein form", CAGD 5, 1988). A span's degree is at most 9,
/// so every binomial here is exact.
fn product(a: &[f64], b: &[f64]) -> Vec<f64> {
    let (m, n) = (a.len().saturating_sub(1), b.len().saturating_sub(1));
    let c = |n: usize, k: usize| binomial(n, k).unwrap_or(f64::NAN);
    (0..=m + n)
        .map(|l| {
            let sum: f64 = a
                .iter()
                .enumerate()
                .filter_map(|(i, p)| {
                    let j = l.checked_sub(i)?;
                    Some(c(m, i) * c(n, j) * p * b.get(j)?)
                })
                .sum();
            sum / c(m + n, l)
        })
        .collect()
}

/// `f` of the coefficients of three polynomials of one degree, one by one.
fn zip3(a: &[f64], b: &[f64], c: &[f64], f: impl Fn(f64, f64, f64) -> f64) -> Vec<f64> {
    a.iter()
        .zip(b)
        .zip(c)
        .map(|((a, b), c)| f(*a, *b, *c))
        .collect()
}

/// The derivative's Bernstein coefficients, over the degree.
fn steps(c: &[f64]) -> Vec<f64> {
    c.iter().zip(c.iter().skip(1)).map(|(a, b)| b - a).collect()
}

/// The largest coefficient size (a bound on the polynomial's).
fn most(c: &[f64]) -> f64 {
    c.iter().fold(0.0, |m, v| m.max(v.abs()))
}

/// The least coefficient (the polynomial is never below it).
fn least(c: &[f64]) -> f64 {
    c.iter().copied().fold(f64::INFINITY, f64::min)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn p(x: f64, y: f64, z: f64) -> Point3 {
        Point3::new(x, y, z)
    }

    fn h(q: Point3, w: f64) -> H {
        [q.x * w, q.y * w, q.z * w, w]
    }

    /// The proof refuses an arc that does not follow the curve: bulged by twice the tolerance,
    /// turned out of the curve's plane about its chord, run on past the curve's end or stopped
    /// short of it, and one turning the other way; it takes the arc itself, and one off by half
    /// the tolerance. A line is refused for a curve that lies on it but turns back on the way.
    #[test]
    fn the_proof_refuses_an_arc_that_is_off() {
        let tol = 1e-3;
        // A 0.4 rad arc of radius 50 as a rational quadratic, and the arcs through its ends whose
        // middle is `bulge` further out, their plane turned by `tilt` about the chord.
        let (sin, cos) = fmath::sin_cos(0.2);
        let (from, to) = (
            p(50.0 * cos, -50.0 * sin, 0.0),
            p(50.0 * cos, 50.0 * sin, 0.0),
        );
        let curve = [h(from, 1.0), h(p(50.0 / cos, 0.0, 0.0), cos), h(to, 1.0)];
        let arc = |bulge: f64, tilt: f64| {
            let sagitta = 50.0 * (1.0 - cos) + bulge;
            let reach = 50.0 * sin;
            let radius = (reach * reach + sagitta * sagitta) / (2.0 * sagitta);
            let (s, c) = fmath::sin_cos(tilt);
            PathSeg::Arc {
                a: from,
                centre: from.midpoint(to) + Vec3::new(c, 0.0, s) * (sagitta - radius),
                axis: Vec3::new(-s, 0.0, c),
                angle: 2.0 * fmath::asin(reach / radius),
            }
        };
        let turned = |z: f64, angle: f64| PathSeg::Arc {
            a: from,
            centre: Point3::ORIGIN,
            axis: Vec3::new(0.0, 0.0, z),
            angle,
        };
        for (piece, held, what) in [
            (arc(0.0, 0.0), true, "the arc itself"),
            (arc(0.5 * tol, 0.0), true, "half the tolerance off"),
            (arc(2.0 * tol, 0.0), false, "bulged"),
            (arc(-2.0 * tol, 0.0), false, "flattened"),
            // its middle stands 0.997 out from its chord: 5e-4 of that is half the tolerance
            (arc(0.0, 5e-4), true, "tilted a little"),
            (arc(0.0, 3e-3), false, "tilted"),
            (turned(1.0, 0.41), false, "past its end"),
            (turned(1.0, 0.39), false, "short of its end"),
            (turned(-1.0, 0.4), false, "the other way round"),
        ] {
            assert_eq!(follows(&curve, &piece, tol), held, "{what}");
        }
        let line = PathSeg::Line {
            a: Point3::ORIGIN,
            b: p(10.0, 0.0, 0.0),
        };
        let along = |xs: [f64; 4]| xs.map(|x| h(p(x, 0.0, 0.0), 1.0));
        assert!(!follows(&along([0.0, 20.0, -10.0, 10.0]), &line, tol));
        assert!(follows(&along([0.0, 2.0, 3.0, 10.0]), &line, tol));
    }
}
