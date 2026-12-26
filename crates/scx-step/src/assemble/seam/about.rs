// Written for solidcorex. Apache-2.0.
//! Angles about the axis of a cylinder, a cone or a sphere, read from the Bezier pieces of the
//! NURBS forms of a face's edges (the pin's `Perpendicular`, `Piece`, `padded`,
//! `angular_sign`, `overlapping_pairs`, `overlap`, `Blocked` and the kernel's
//! `ruling::angle_crossing`).
//!
//! A seam on such a face runs along the line at one angle about the axis (a ruling or a
//! meridian), and the angles a face's loops can reach are those of their pieces' control
//! hulls: a Bezier piece lies in the wedge of its control points' angles, widened by their
//! rounding and by the tolerance at the least radius the hull reaches. A piece whose angular
//! speed has one strict sign over its whole parameter (a Bernstein certificate of `A x A'`)
//! passes each angle of its arc once. So an angle no blocked arc reaches is certified clear,
//! with no sampling.
//!
//! Deviation from the pin: the pin measures angles from a direction it picks square to the
//! axis and offsets them by a vertex's surface parameter; here they are measured from the
//! surface's own frame, where an angle and the surface's `u` map one to the other by the
//! surface's quarter arcs ([`Arcs`]), so no offset is needed. The frame's angle 0 (a band with
//! nothing blocked) is then the surface's `u = 0`, where its form starts, instead of an
//! arbitrary direction.
use core::f64::consts::{FRAC_PI_2, PI, TAU};
use scx_curve::arcs::Arcs;
use scx_num::certified::gamma;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve, bezier};
use scx_surface::Surface;

/// How many times a piece that reaches half a turn is halved for an arc of its own (the pin's
/// `MAX_HALVINGS`).
const MAX_HALVINGS: u32 = 4;

/// Rounding room on a turn, as a fraction of it (the pin's `TURN_ROUNDING`).
const TURN_ROUNDING: f64 = 1e-9;

/// `x` wrapped into `(-pi, pi]`.
fn wrap(x: f64) -> f64 {
    x - (x / TAU).round() * TAU
}

/// Directions square to an axis, to measure angles about it.
#[derive(Debug, Clone, Copy)]
pub(super) struct Perpendicular {
    origin: Point3,
    x: Vec3,
    y: Vec3,
    /// The surface's `u` round the turn: an angle's parameter and back.
    turn: Arcs,
}

/// A Bezier piece of an edge's NURBS form: the arc of angles about the axis it lies within, and
/// the way its angle runs along the edge (1 up, -1 down; `None` where it is not certainly one
/// way).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Piece {
    pub(super) arc: [f64; 2],
    /// How far its arc is widened where it blocks a seam ([`Perpendicular::span`]).
    pub(super) pad: f64,
    pub(super) runs: Option<i8>,
    /// Its parameters on the form, lowest first.
    pub(super) on: [f64; 2],
    /// The heights along the axis its control points reach (its hull's), lowest first.
    pub(super) heights: [f64; 2],
    /// The angles of its ends (the first and last control points, on the curve) in the order
    /// the loop runs through it.
    pub(super) ends: [f64; 2],
    /// The heights of its ends along the axis, in the same order.
    pub(super) levels: [f64; 2],
    /// How far its control polygon's angle runs to and fro, at least as far as the piece's own
    /// (its weights are positive, so no half plane from the axis meets the piece more often
    /// than the polygon).
    pub(super) travel: f64,
}

/// What a loop sweeps about an axis, followed once round ([`sweep`]).
#[derive(Debug, Clone, Copy)]
pub(super) struct Sweep {
    /// Whole turns about the axis, anticlockwise.
    pub(super) turns: i64,
    /// The area it encloses in the angle about the axis and the height along it.
    pub(super) area: f64,
    /// The most `area` is off by.
    pub(super) error: f64,
}

impl Sweep {
    /// Which ends of the axis, first the one it points to, the region of a sphere about a point of
    /// it on the left of the loop (about the outward normal) certainly holds. A loop that runs
    /// round the axis has one end on its left; one that does not has both there or neither, both
    /// where it runs clockwise. `None` where the area it encloses does not tell.
    pub(super) fn ends_held(&self) -> Option<[bool; 2]> {
        match self.turns {
            0 => (self.area.abs() > self.error).then_some([self.area < 0.0; 2]),
            1 => Some([true, false]),
            -1 => Some([false, true]),
            _ => None,
        }
    }
}

/// How a monotone piece's angle meets the angle of a seam ([`Perpendicular::meet`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Meet {
    /// The piece's angle reaches it at the form's parameter `t`, at `point`.
    At { point: Point3, t: f64 },
    /// It does not between the piece's ends: the end whose angle is nearer, at the form's
    /// parameter `t`.
    Nearer { point: Point3, t: f64 },
}

/// How a Bezier piece of a loop meets the ruling at angle `theta` that a seam would run along
/// (the pin's `Meets`, [`meets`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Meets {
    /// Not at all: the ruling's angle is clear of the piece's, padded.
    Clear,
    /// At one point, `d` along the ruling from the vertex: `point`, at the form's parameter `t`.
    Once { d: f64, point: Point3, t: f64 },
    /// Anywhere over the heights of the piece's hull, or of the hull of the part of it that
    /// comes within its pad of the ruling's angle, from this far along the ruling (none where
    /// that hull lies behind the vertex by more than the tolerance).
    Hull(Option<f64>),
}

impl Perpendicular {
    /// The frame of a cylinder's, a cone's or a sphere's axis, its angles the surface's `u`
    /// through its quarter arcs over its period in `u`.
    pub(super) fn of(surface: &Surface) -> Option<Self> {
        let frame = match surface {
            Surface::Cylinder(c) => c.frame(),
            Surface::Cone(c) => c.frame(),
            Surface::Sphere(s) => s.frame(),
            _ => return None,
        };
        let period = surface.domain().u.period()?;
        Some(Self::from_frame(frame, Arcs::turn(period)))
    }

    /// Angles about `frame`'s `z` from its `x` towards its `y`, `turn` their parameter.
    pub(super) fn from_frame(frame: &Frame, turn: Arcs) -> Self {
        Self {
            origin: frame.origin(),
            x: *frame.x(),
            y: *frame.y(),
            turn,
        }
    }

    /// The angle at the surface's `u`.
    pub(super) fn angle_at(&self, u: f64) -> f64 {
        self.turn.angle(u)
    }

    /// The surface's `u` at `angle`.
    pub(super) fn u_at(&self, angle: f64) -> f64 {
        self.turn.parameter(angle)
    }

    /// `p`'s height along the axis.
    pub(super) fn height(&self, p: Point3) -> f64 {
        (p - self.origin).dot(self.x.cross(self.y))
    }

    /// `p` from its foot on the axis.
    pub(super) fn radial(&self, p: Point3) -> Vec3 {
        let d = p - self.origin;
        self.x * d.dot(self.x) + self.y * d.dot(self.y)
    }

    /// `p`'s distance from the axis.
    pub(super) fn off_axis(&self, p: Point3) -> f64 {
        let d = p - self.origin;
        fmath::hypot(d.dot(self.x), d.dot(self.y))
    }

    /// `p`'s angle about the axis.
    pub(super) fn angle(&self, p: Point3) -> f64 {
        let d = p - self.origin;
        fmath::atan2(d.dot(self.y), d.dot(self.x))
    }

    /// The Bezier pieces of an edge's NURBS `form` (none: the curve has no form): each piece's
    /// arc of angles and the way its angle runs, a piece that reaches half a turn in halves
    /// ([`MAX_HALVINGS`]); the whole turn where a hull is still not clear of the axis.
    pub(super) fn pieces(&self, form: Option<&NurbsCurve<3>>, tol: f64) -> Vec<Piece> {
        let whole = |on: [f64; 2]| {
            vec![Piece {
                arc: [0.0, TAU],
                pad: 0.0,
                runs: None,
                on,
                heights: [f64::NEG_INFINITY, f64::INFINITY],
                ends: [0.0, TAU],
                levels: [f64::NEG_INFINITY, f64::INFINITY],
                travel: f64::INFINITY,
            }]
        };
        let Some(form) = form else {
            return whole([0.0, 0.0]);
        };
        let d = form.domain();
        let Some(spans) = bezier_spans(form) else {
            return whole([d.min(), d.max()]);
        };
        let mut todo: Vec<([f64; 2], Vec<[f64; 4]>, u32)> =
            spans.into_iter().rev().map(|(on, h)| (on, h, 0)).collect();
        let mut out = Vec::new();
        while let Some(([s, t], piece, halvings)) = todo.pop() {
            if piece.iter().any(|h| h[3].is_nan() || h[3] <= 0.0) {
                return whole([d.min(), d.max()]);
            }
            let points: Vec<Point3> = piece
                .iter()
                .map(|h| Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]))
                .collect();
            let Some((arc, pad)) = self.span(&points, tol) else {
                // A piece that reaches half a turn about the axis, or comes within the
                // tolerance of it (a closed spline of two pieces, each half way round), has no
                // arc of its own: halved until each part has.
                let middle = 0.5 * (s + t);
                let halves = bezier::split(&piece, 0.5);
                let (Ok((lo, hi)), true) =
                    (halves, halvings < MAX_HALVINGS && s < middle && middle < t)
                else {
                    return whole([d.min(), d.max()]);
                };
                todo.push(([middle, t], hi, halvings + 1));
                todo.push(([s, middle], lo, halvings + 1));
                continue;
            };
            // The homogeneous coordinates square to the axis: the angle of the piece's points.
            let flat: Vec<[f64; 2]> = piece
                .iter()
                .map(|h| {
                    let v = Vec3::new(
                        h[0] - self.origin.x * h[3],
                        h[1] - self.origin.y * h[3],
                        h[2] - self.origin.z * h[3],
                    );
                    [v.dot(self.x), v.dot(self.y)]
                })
                .collect();
            let heights = points
                .iter()
                .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], &p| {
                    let z = self.height(p);
                    [lo.min(z), hi.max(z)]
                });
            let (Some(&first), Some(&last)) = (points.first(), points.last()) else {
                return whole([d.min(), d.max()]);
            };
            let angles: Vec<f64> = points.iter().map(|&p| self.angle(p)).collect();
            out.push(Piece {
                arc,
                pad,
                runs: angular_sign(&flat),
                on: [s, t],
                heights,
                ends: [self.angle(first), self.angle(last)],
                levels: [self.height(first), self.height(last)],
                travel: angles
                    .iter()
                    .zip(angles.iter().skip(1))
                    .map(|(a, b)| wrap(b - a).abs())
                    .sum(),
            });
        }
        out
    }

    /// The arc of angles `[from, to]` (`to - from` under pi) that points spanning less than
    /// half a turn reach, measured from the first, and how far to widen it where it blocks a
    /// seam: its rounding (each angle's `atan2` and coordinates, `gamma` of the operations at
    /// the points' distance over their radius) and `tol` at the smallest radius the points'
    /// hull reaches (the least radius times the cosine of half the arc, as their convex hull
    /// lies within the wedge). `None` when a point is not finite or on the axis, or they reach
    /// half a turn, or their hull comes within `tol` of the axis: there `tol` is every angle,
    /// so the points have no arc (a piece going half way round whose end angle is a rounding
    /// short of it would get its arc widened to the whole turn; the pin's #29426).
    pub(super) fn span(&self, points: &[Point3], tol: f64) -> Option<([f64; 2], f64)> {
        let first = *points.first()?;
        let a0 = self.angle(first);
        let (mut lo, mut hi, mut least, mut far) = (0.0f64, 0.0f64, f64::INFINITY, 0.0f64);
        for &p in points {
            if !p.is_finite() {
                return None;
            }
            let d = p - self.origin;
            let r = fmath::hypot(d.dot(self.x), d.dot(self.y));
            if r.is_nan() || r <= 0.0 {
                return None;
            }
            let t = wrap(self.angle(p) - a0);
            if !t.is_finite() {
                return None;
            }
            (lo, hi, least, far) = (lo.min(t), hi.max(t), least.min(r), far.max(d.length() / r));
        }
        if (hi - lo).is_nan() || hi - lo >= PI {
            return None;
        }
        let r = least * fmath::cos(0.5 * (hi - lo));
        let pad = gamma(16) * (PI + far) + if tol > 0.0 { tol / r } else { 0.0 };
        (pad.is_finite() && r > tol.max(0.0)).then_some(([a0 + lo, a0 + hi], pad))
    }

    /// A vertex loop's point as a blocked arc: its angle, widened as [`Self::span`] widens one.
    pub(super) fn point_arc(&self, p: Point3, tol: f64) -> [f64; 2] {
        match self.span(&[p], tol) {
            Some((arc, pad)) => padded(arc, pad),
            None => [0.0, TAU],
        }
    }

    /// Where the piece `[start, end]` of `form`, its angle monotone and under half a turn,
    /// reaches angle `theta`: bisected on the form's parameter until the interval stops
    /// shrinking (the kernel's `angle_crossing`). `None` where the form cannot be evaluated.
    pub(super) fn meet(
        &self,
        form: &NurbsCurve<3>,
        [start, end]: [f64; 2],
        theta: f64,
    ) -> Option<Meet> {
        let off = |at: f64| -> Option<(f64, Point3)> {
            let [x, y, z] = form.point(at, Approach::Above).ok()?;
            let point = Point3::new(x, y, z);
            Some((wrap(self.angle(point) - theta), point))
        };
        let ((off_start, at_start), (off_end, at_end)) = (off(start)?, off(end)?);
        if off_start == 0.0 {
            return Some(Meet::At {
                point: at_start,
                t: start,
            });
        }
        if off_end == 0.0 {
            return Some(Meet::At {
                point: at_end,
                t: end,
            });
        }
        // The wrap is at pi: a piece under half a turn whose offsets differ in sign across it
        // does not reach theta (its angle passes theta + pi instead).
        if off_start.signum() == off_end.signum() || (off_end - off_start).abs() >= PI {
            return Some(if off_start.abs() <= off_end.abs() {
                Meet::Nearer {
                    point: at_start,
                    t: start,
                }
            } else {
                Meet::Nearer {
                    point: at_end,
                    t: end,
                }
            });
        }
        let (mut lo, mut hi, mut off_lo) = (start, end, off_start);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if !(lo < mid && mid < hi) {
                break;
            }
            let (off_mid, _) = off(mid)?;
            if off_mid == 0.0 {
                (lo, hi) = (mid, mid);
                break;
            }
            if off_mid.signum() == off_lo.signum() {
                (lo, off_lo) = (mid, off_mid);
            } else {
                hi = mid;
            }
        }
        let mid = 0.5 * (lo + hi);
        off(mid).map(|(_, point)| Meet::At { point, t: mid })
    }
}

/// A Bezier piece's parameters on its form and its homogeneous control points.
type Span = ([f64; 2], Vec<[f64; 4]>);

/// The Bezier pieces of a clamped form, one a knot span: each span's parameters and its
/// homogeneous control points, cut out exactly by knot insertion ([`NurbsCurve::split`]).
fn bezier_spans(form: &NurbsCurve<3>) -> Option<Vec<Span>> {
    let homogeneous = |c: &NurbsCurve<3>| -> Vec<[f64; 4]> {
        match (c.weighted_points(), c.weights()) {
            (Some(wp), Some(w)) => wp
                .iter()
                .zip(w)
                .map(|(p, &w)| [p[0], p[1], p[2], w])
                .collect(),
            _ => c.points().iter().map(|p| [p[0], p[1], p[2], 1.0]).collect(),
        }
    };
    let degree = form.degree();
    if degree == 0 {
        return None;
    }
    let mut out = Vec::new();
    let mut rest = form.clone();
    loop {
        let d = rest.domain();
        let (lo, hi) = (d.min(), d.max());
        if lo.is_nan() || hi.is_nan() || lo >= hi {
            return None;
        }
        let cut = rest.knots().iter().copied().find(|&k| k > lo && k < hi);
        let Some(cut) = cut else {
            let h = homogeneous(&rest);
            if h.len() != degree + 1 {
                return None;
            }
            out.push(([lo, hi], h));
            return Some(out);
        };
        let (left, right) = rest.split(cut).ok()?;
        let h = homogeneous(&left);
        if h.len() != degree + 1 {
            return None;
        }
        out.push(([lo, cut], h));
        rest = right;
    }
}

/// `arc` widened by `pad` at both ends; the whole turn where that reaches round.
pub(super) fn padded([a, b]: [f64; 2], pad: f64) -> [f64; 2] {
    if (b - a + 2.0 * pad).is_nan() || b - a + 2.0 * pad >= TAU {
        return [0.0, TAU];
    }
    [a - pad, b + pad]
}

impl Piece {
    /// The arc the piece blocks: its own, widened by its pad.
    pub(super) fn blocked(&self) -> [f64; 2] {
        padded(self.arc, self.pad)
    }

    /// The arc it blocks at every tolerance from the one it was taken at to `times` that. `None`
    /// where the larger might halve it: the halves' hulls are tighter, so that a search at the
    /// larger tolerance may find room where one at the smaller finds none.
    ///
    /// A piece is halved where `tol` reaches its hull's least radius `r` ([`Perpendicular::span`]),
    /// and its pad is `tol / r` and rounding: `times` the pad under 1 has `times * tol < r`.
    pub(super) fn blocked_up_to(&self, times: f64) -> Option<[f64; 2]> {
        let pad = self.pad * times;
        (pad < 1.0).then(|| padded(self.arc, pad))
    }

    /// The piece run the other way along its loop (a use against its edge).
    pub(super) fn reversed(self) -> Self {
        let ([a, b], [from, to]) = (self.ends, self.levels);
        Self {
            runs: self.runs.map(|r| -r),
            ends: [b, a],
            levels: [to, from],
            ..self
        }
    }

    /// The heights along `frame`'s axis the part of the piece between parameters `a` and `b`
    /// of its `form` reaches: those of that part's own control points, cut out of the form by
    /// knot insertion ([`NurbsCurve::split`]; within the piece's knot span the part is the
    /// piece's Bezier curve cut there, as the pin cuts it). `None` where the part is empty or
    /// cannot be cut out.
    pub(super) fn heights_between(
        &self,
        frame: &Perpendicular,
        form: &NurbsCurve<3>,
        a: f64,
        b: f64,
    ) -> Option<[f64; 2]> {
        let [s, t] = self.on;
        let (a, b) = (a.min(b).max(s), a.max(b).min(t));
        if a.is_nan() || b.is_nan() || a >= b {
            return None;
        }
        let d = form.domain();
        let mut part = form.clone();
        if a > d.min() {
            part = part.split(a).ok()?.1;
        }
        if b < d.max() {
            part = part.split(b).ok()?.0;
        }
        let points: Vec<Point3> = match (part.weighted_points(), part.weights()) {
            (Some(wp), Some(w)) => {
                if w.iter().any(|w| w.is_nan() || *w <= 0.0) {
                    return None;
                }
                wp.iter()
                    .zip(w)
                    .map(|(p, &w)| Point3::new(p[0] / w, p[1] / w, p[2] / w))
                    .collect()
            }
            _ => part
                .points()
                .iter()
                .map(|p| Point3::new(p[0], p[1], p[2]))
                .collect(),
        };
        let heights = points
            .iter()
            .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], &p| {
                let z = frame.height(p);
                [lo.min(z), hi.max(z)]
            });
        heights.iter().all(|z| z.is_finite()).then_some(heights)
    }
}

/// How `piece` of the NURBS `form` (none: the edge has none) meets the ruling at angle
/// `theta`, `along` giving a height's distance along the ruling from the seam's vertex (the
/// pin's `meets`). A monotone piece under half a turn meets it once where its angle reaches
/// `theta` between its ends. One within its pad of the ruling's angle without crossing it
/// between its ends (a near miss), and one whose angle is not monotone, may meet it anywhere
/// over the heights of their hull: the angle of the nearer end says nothing of where in between
/// the piece comes near. A near miss whose angle is monotone comes within its pad only between
/// its nearer end and where its angle is the pad away, past which it runs farther off: it may
/// meet the ruling over the heights of that part's hull alone ([`Piece::heights_between`]), the
/// whole piece's where the part cannot be cut out or the piece stays within its pad.
pub(super) fn meets(
    frame: &Perpendicular,
    form: Option<&NurbsCurve<3>>,
    piece: &Piece,
    theta: f64,
    along: impl Fn(f64) -> f64,
    tol: f64,
) -> Meets {
    if (Blocked {
        arcs: vec![piece.blocked()],
    })
    .clear(theta)
    {
        return Meets::Clear;
    }
    let crossing = match (piece.runs, form) {
        (Some(_), Some(c)) => frame.meet(c, piece.on, theta),
        _ => None,
    };
    if let Some(Meet::At { point, t }) = crossing {
        return Meets::Once {
            d: along(frame.height(point)),
            point,
            t,
        };
    }
    let within = match (crossing, form) {
        (Some(Meet::Nearer { point, t }), Some(c)) => {
            // Where the angle is the pad away from the ruling's, on the nearer end's side.
            let side = wrap(frame.angle(point) - theta);
            match frame.meet(c, piece.on, theta + piece.pad.copysign(side)) {
                Some(Meet::At { t: leaves, .. }) => piece.heights_between(frame, c, t, leaves),
                _ => None,
            }
        }
        _ => None,
    };
    let [lo, hi] = within.unwrap_or(piece.heights).map(along);
    let (lo, hi) = (lo.min(hi), lo.max(hi));
    Meets::Hull((hi > -tol).then_some(lo.max(0.0)))
}

/// Whether a loop of `pieces` (in its order) winds round the axis more than a turn (the pin's
/// `winds` of the loop's extent): followed from its first piece, the angles of its pieces'
/// ends (points on it) reach more than a turn apart, past the pin's rounding room on a turn.
/// Where a piece's angle is not certainly monotone a point inside it may reach farther than
/// its ends; such a loop is taken to wind only on its ends' evidence.
pub(super) fn winds(pieces: &[Piece]) -> bool {
    let (mut at, mut lo, mut hi) = (0.0f64, 0.0f64, 0.0f64);
    for p in pieces {
        let [a, b] = p.ends;
        at += wrap(b - a);
        (lo, hi) = (lo.min(at), hi.max(at));
    }
    hi - lo > TAU * (1.0 + TURN_ROUNDING)
}

/// What a closed loop of `pieces` (in its order) sweeps about the axis: its whole turns, and the
/// area `-∮ h dθ` it encloses in the angle `θ` about the axis and the height `h` along it, with
/// the most that can be off by (the pin's `Assembly::sweep`). On a surface whose normal points
/// away from the axis the area is positive for a loop that runs anticlockwise about that normal.
///
/// A piece's angle changes by what its ends' does (it is under half a turn wide), it runs to and
/// fro no farther than [`Piece::travel`], and `h` strays from the middle of its hull's heights
/// by half their range at most: `∮ h dθ` over it is that middle times the change, to within half
/// the range times the travel. A join from one piece to the next (a gap within the tolerance, or
/// a seam passed over) is a piece of two points. `tol` along the loop is part of the error, as
/// is rounding.
///
/// `None` for no pieces, a piece with no arc of its own, or a join of more than a quarter turn:
/// half a turn could be either way round.
pub(super) fn sweep(pieces: &[Piece], tol: f64) -> Option<Sweep> {
    let last = pieces.last()?;
    follow(pieces, [last.ends[1], last.levels[1]], tol)
}

/// What a run of `pieces` that does not close adds to the area [`sweep`] reads of a loop, and
/// the most it is off by.
pub(super) fn open_area(pieces: &[Piece], tol: f64) -> Option<[f64; 2]> {
    let first = pieces.first()?;
    let s = follow(pieces, [first.ends[0], first.levels[0]], tol)?;
    Some([s.area, s.error])
}

/// [`sweep`] of `pieces` from an angle and a height.
fn follow(pieces: &[Piece], [mut angle, mut level]: [f64; 2], tol: f64) -> Option<Sweep> {
    let (mut turned, mut area, mut error) = (0.0f64, 0.0f64, 0.0f64);
    let mut add = |change: f64, travel: f64, [lo, hi]: [f64; 2]| {
        turned += change;
        area -= 0.5 * (lo + hi) * change;
        error +=
            (0.5 * (hi - lo) + tol) * travel + gamma(16) * lo.abs().max(hi.abs()) * (PI + travel);
    };
    for p in pieces {
        let ([a, b], [from, to]) = (p.ends, p.levels);
        let join = wrap(a - angle);
        let own = p.arc[1] - p.arc[0] < PI;
        if !own || join.is_nan() || join.abs() > FRAC_PI_2 {
            return None;
        }
        add(join, join.abs(), [level.min(from), level.max(from)]);
        add(wrap(b - a), p.travel, p.heights);
        (angle, level) = (b, to);
    }
    #[allow(clippy::cast_possible_truncation)]
    (turned.is_finite() && area.is_finite() && error.is_finite()).then_some(Sweep {
        turns: (turned / TAU).round() as i64,
        area,
        error,
    })
}

/// How many whole turns a closed loop of `pieces` (in its order) makes round the axis,
/// positive anticlockwise about it: each piece lies within its arc, under half a turn
/// ([`Perpendicular::span`]), so the angle runs from its first end to its last by their
/// difference wrapped into a half turn, and each join (a vertex, or a gap within the
/// tolerance) is wrapped the same way, the last piece joining the first. The sum of a
/// closed loop is a whole number of turns up to its pieces' pads (each end's angle rounding
/// and the tolerance at its radius), counted twice per piece for its two ends.
///
/// `None` for a loop of no pieces, where a piece has no arc of its own (a use with no form, a
/// hull reaching the axis, or half a turn after its halvings: [`Perpendicular::pieces`] gives
/// it the whole turn), or where the sum misses a whole number of turns by more than its pads
/// or the pads reach half a turn: a turn not resolved.
pub(crate) fn turns(pieces: &[Piece]) -> Option<i32> {
    let mut at = pieces.last()?.ends[1];
    let (mut turn, mut pads) = (0.0f64, 0.0f64);
    for p in pieces {
        let [a, b] = p.ends;
        if p.arc[1] - p.arc[0] >= PI {
            return None;
        }
        turn += wrap(a - at) + wrap(b - a);
        pads += 2.0 * p.pad;
        at = b;
    }
    let whole = (turn / TAU).round();
    let off = (turn - whole * TAU).abs();
    #[allow(clippy::cast_possible_truncation)]
    (off <= pads && pads < PI && whole.abs() <= f64::from(i32::MAX)).then_some(whole as i32)
}

/// The sign of the angular speed of the planar Bezier curve with homogeneous control points
/// `a` (`x w`, `y w` about the axis; the angle of the point is the angle of these): `A x A'`,
/// a polynomial of degree `2n - 1` whose Bernstein coefficients are
/// `sum_{i+j=k} C(n,i) C(n-1,j) / C(2n-1,k) n (a_i x (a_{j+1} - a_j))`. All of one strict sign:
/// the angle runs that way over the whole piece. A coefficient's sign counts only where it
/// exceeds its rounding, `gamma` of the sum of its terms' magnitudes (a ruling's coefficients
/// are 0, computed as a rounding either way): otherwise `None`.
pub(super) fn angular_sign(a: &[[f64; 2]]) -> Option<i8> {
    let n = a.len().checked_sub(1).filter(|n| *n > 0)?;
    #[allow(clippy::cast_precision_loss)]
    let binomial = |n: usize, k: usize| -> f64 {
        (0..k).fold(1.0, |acc, i| acc * (n - i) as f64 / (i + 1) as f64)
    };
    // Each coefficient: n + 1 terms of a binomial ratio (3n operations at most), a difference,
    // a cross product and the sum.
    let bound = gamma(6 * n + 8);
    let mut sign = 0i8;
    for k in 0..2 * n {
        let (mut c, mut size) = (0.0, 0.0);
        for i in 0..=n.min(k) {
            let j = k - i;
            if j > n - 1 {
                continue;
            }
            let (Some(&ai), Some(&aj), Some(&aj1)) = (a.get(i), a.get(j), a.get(j + 1)) else {
                return None;
            };
            #[allow(clippy::cast_precision_loss)]
            let f = binomial(n, i) * binomial(n - 1, j) / binomial(2 * n - 1, k) * n as f64;
            let (d0, d1) = (aj1[0] - aj[0], aj1[1] - aj[1]);
            c += f * (ai[0] * d1 - ai[1] * d0);
            size += f
                * (ai[0].abs() * (aj1[1].abs() + aj[1].abs())
                    + ai[1].abs() * (aj1[0].abs() + aj[0].abs()));
        }
        if !(c.is_finite() && size.is_finite()) {
            return None;
        }
        let s = if c > bound * size {
            1
        } else if c < -bound * size {
            -1
        } else {
            return None;
        };
        if sign != 0 && s != sign {
            return None;
        }
        sign = s;
    }
    Some(sign)
}

/// The pairs `(i, j)`, `i < j`, of pieces whose arcs may share an angle ([`overlap`]), found by
/// a sweep over the arcs' starts instead of every pair: each arc (under half a turn) is laid on
/// the line from its start taken in `[0, 2 pi)`, and once more a turn before and after, so two
/// arcs that meet across a whole turn meet there too; sorted by start, an arc meets those
/// still open when it starts (an end at its start included).
pub(super) fn overlapping_pairs(pieces: &[Piece]) -> Vec<(usize, usize)> {
    let mut laid: Vec<(f64, f64, usize)> = Vec::new();
    for (i, p) in pieces.iter().enumerate() {
        let [a, b] = p.arc;
        let start = a.rem_euclid(TAU);
        if !(start.is_finite() && (b - a).is_finite()) {
            continue;
        }
        for shift in [-TAU, 0.0, TAU] {
            laid.push((start + shift, start + shift + (b - a), i));
        }
    }
    laid.sort_by(|x, y| x.0.total_cmp(&y.0));
    let mut open: Vec<(f64, usize)> = Vec::new();
    let mut pairs = std::collections::BTreeSet::new();
    for (start, end, i) in laid {
        open.retain(|(e, _)| *e >= start);
        for &(_, j) in &open {
            if i != j {
                pairs.insert((i.min(j), i.max(j)));
            }
        }
        open.push((end, i));
    }
    pairs.into_iter().collect()
}

/// The angles two arcs both reach (none, one arc, or two where they meet round both ends).
pub(super) fn overlap(p: [f64; 2], q: [f64; 2]) -> Vec<[f64; 2]> {
    let w1 = p[1] - p[0];
    let s = (q[0] - p[0]).rem_euclid(TAU);
    let e = s + (q[1] - q[0]);
    let mut out = Vec::new();
    for shift in [0.0, -TAU] {
        let (lo, hi) = ((s + shift).max(0.0), (e + shift).min(w1));
        if lo <= hi {
            out.push([p[0] + lo, p[0] + hi]);
        }
    }
    out
}

/// Arcs of angle about an axis that a seam must keep clear of ([`super::Assembler`]'s
/// `blocked_angles`).
#[derive(Debug, Clone, Default, PartialEq)]
pub(super) struct Blocked {
    pub(super) arcs: Vec<[f64; 2]>,
}

impl Blocked {
    /// `angle` is outside every arc.
    pub(super) fn clear(&self, angle: f64) -> bool {
        self.arcs
            .iter()
            .all(|[a, b]| (angle - a).rem_euclid(TAU) > b - a)
    }

    /// The middle of the widest range of angles no arc reaches, if any is left (with no arcs,
    /// the frame's angle 0), by [`super::widest_free`] on the arcs as fractions of a turn.
    pub(super) fn widest_clear(&self) -> Option<f64> {
        if self.arcs.is_empty() {
            return Some(0.0);
        }
        let spans: Vec<(f64, f64)> = self
            .arcs
            .iter()
            .map(|[a, b]| {
                let s = a.rem_euclid(TAU) / TAU;
                (s, s + (b - a) / TAU)
            })
            .collect();
        super::widest_free(&spans, 0.0).map(|m| m * TAU)
    }
}

#[cfg(test)]
mod tests;
