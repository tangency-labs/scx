// Written for solidcorex. Apache-2.0.
//! Where a general piece of a drawing (an ellipse arc, a conic, a cubic or a Bézier) touches a
//! line, an arc or a circle part way along it: the tangent point, so that
//! [`crate::find_profiles`] cuts the piece's chords there and the two curves meet at a vertex
//! of the arrangement.
//!
//! The pin's sketch (`profiles.rs`, then `p2::join_touching_loops`) finds such a touch only
//! where one of its chord points happens to fall on the other curve (an ellipse's axis end, a
//! conic's middle) and joins the loops there; elsewhere it misses the touch. Here the touch
//! is found wherever it is: the signed gap `g(s)` of the piece to the other curve (along a
//! line's normal, or `|P(s) - c| - r` about a circle's centre) is stationary there. Pieces of
//! the parameter whose enclosure is proved farther than the zone from the other curve, or on
//! which `g'` is proved of one sign, hold no touch and are dropped; in the rest the root of
//! `g'` is bracketed and narrowed by bisection on its sign to the float. The point there is
//! kept only where it lies within rounding of the other curve, read in closed form
//! ([`crate::pinch::closed_gap`]): the touch the pinch then builds on is proved to rounding
//! again by [`crate::pinch::touches_to_rounding`], so a point found here never builds by
//! itself, and a touch not found here is refused as before (`Pinched`).

use scx_num::certified::gamma;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;

use crate::cert::{IP, Iv};
use crate::general::Param;
use crate::segment::Segment;

/// The most parameter pieces one piece-and-curve pair is split into before the search stops.
const MAX_PIECES: usize = 4096;

/// The signed gap of a point to the other curve and its rate along the piece.
#[derive(Clone, Copy)]
enum Other {
    /// A line through `a` with unit normal `n`.
    Line { a: Point2, n: (f64, f64) },
    /// A circle (or an arc's) about `c`.
    Round { c: Point2 },
}

impl Other {
    fn of(s: &Segment) -> Option<Self> {
        match *s {
            Segment::Line { start, end } => {
                let (dx, dy) = (end.x - start.x, end.y - start.y);
                let len = scx_num::fmath::hypot(dx, dy);
                (len > 0.0 && len.is_finite()).then_some(Self::Line {
                    a: start,
                    n: (-dy / len, dx / len),
                })
            }
            Segment::Arc { centre, .. } | Segment::Circle { centre, .. } => {
                Some(Self::Round { c: centre })
            }
            _ => None,
        }
    }

    /// The sign-carrying rate of the gap along the piece, from its point `p` and derivative
    /// `d`: `n . d` for a line, `(p - c) . d` for a circle (the gap's rate times `|p - c|`).
    fn rate(self, p: Point2, d: (f64, f64)) -> f64 {
        match self {
            Self::Line { n, .. } => n.0 * d.0 + n.1 * d.1,
            Self::Round { c } => (p.x - c.x) * d.0 + (p.y - c.y) * d.1,
        }
    }

    /// The same rate enclosed over a parameter piece with point box `b` and derivative box
    /// `d`.
    fn rate_enclosed(self, b: &IP, d: &IP) -> Iv {
        match self {
            Self::Line { n, .. } => Iv::exact(n.0) * d.x + Iv::exact(n.1) * d.y,
            Self::Round { c } => b.sub(IP::exact(c)).dot(*d),
        }
    }
}

/// The parameters in `(0, 1)` of `seg`, a general piece, where it touches one of `others` (the
/// drawing's lines, arcs and circles; other kinds are skipped) part way along both: ascending,
/// each a stationary point of its gap to that curve whose point lies within rounding of it.
/// Empty where `seg` is not general.
pub(crate) fn touch_params(seg: &Segment, others: &[Segment], zone: f64) -> Vec<f64> {
    if !seg.is_general() {
        return Vec::new();
    }
    let b = crate::general::bbox(seg);
    let par = Param::of(seg);
    let mut out: Vec<f64> = Vec::new();
    for o in others {
        let Some(kind) = Other::of(o) else {
            continue;
        };
        let Some(ob) = o.bounds() else {
            continue;
        };
        let (lo, hi) = (ob.min(), ob.max());
        if lo.x > b[1] + zone || hi.x < b[0] - zone || lo.y > b[3] + zone || hi.y < b[2] - zone {
            continue;
        }
        // perf: a parameter search only for a general piece whose box comes within the zone
        // of a line, an arc or a circle; drawings without such a pair do none of it. A built
        // mid-curve touch costs 1.60x the pin (SD210).
        for t in stationary(seg, &par, o, kind, zone, &mut { MAX_PIECES }) {
            let q = seg.point_at(t);
            if let Some((gap, scale)) = crate::pinch::closed_gap(q, o) {
                let mag = q.x.abs().max(q.y.abs());
                if gap <= gamma(16) * (mag + scale) {
                    out.push(t);
                }
            }
        }
    }
    out.sort_by(f64::total_cmp);
    out.dedup();
    out
}

/// The parameters of `seg`, a general piece, where its gap to the curve `o` is a piece of is
/// stationary, on the stretches not proved farther than `zone` from it. Empty where `o` is
/// general too. Each stretch looked at is taken from `left`, and none is once that is used up.
pub(crate) fn beside(seg: &Segment, o: &Segment, zone: f64, left: &mut usize) -> Vec<f64> {
    let Some(kind) = Other::of(o) else {
        return Vec::new();
    };
    let most = MAX_PIECES.min(*left);
    let mut pieces = most;
    let mut at = stationary(seg, &Param::of(seg), o, kind, zone, &mut pieces);
    *left -= most - pieces;
    at.sort_by(f64::total_cmp);
    at
}

/// The most the gap of `seg` to the line or circle `o` is a piece of can be about its stationary
/// parameter `t` ([`beside`]), whichever side of it: a bound over a stretch about `t` at whose
/// ends the gap is proved to rise and to fall, so that the extreme itself is in it. `None` where
/// no such stretch up to a millionth of the curve is found: nothing is proved then.
pub(crate) fn most_gap(seg: &Segment, o: &Segment, t: f64) -> Option<f64> {
    let kind = Other::of(o)?;
    let par = Param::of(seg);
    let at = par.enclose(t, t);
    let mut half = 4.0 * f64::EPSILON;
    while half < 1e-6 {
        let (s0, s1) = (t - half, t + half);
        if s0 <= 0.0 || s1 >= 1.0 {
            return None;
        }
        let rate = |s: f64| {
            let s = Iv(Ivl::new(s, s));
            kind.rate_enclosed(&par.enclose(s.0.lo, s.0.hi), &par.deriv(s))
                .0
        };
        let (r0, r1) = (rate(s0), rate(s1));
        if (r0.hi < 0.0 && r1.lo > 0.0) || (r0.lo > 0.0 && r1.hi < 0.0) {
            let over = Iv(Ivl::new(s0, s1));
            let (stretch, d) = (par.enclose(s0, s1), par.deriv(over));
            // By the mean value: the gap at `t`, and its rate over the stretch times the way.
            let gap = match kind {
                Other::Line { a, .. } => {
                    let along = IP::exact(o.end()).sub(IP::exact(a));
                    let len = along.norm2().sqrt();
                    let way = along.cross(d).div(len) * (over - Iv::exact(t));
                    along.cross(at.sub(IP::exact(a))).div(len) + way
                }
                Other::Round { c } => {
                    let r = match *o {
                        Segment::Circle { radius, .. } => Iv::exact(radius),
                        _ => IP::exact(o.start()).sub(IP::exact(c)).norm2().sqrt(),
                    };
                    let away = stretch.sub(IP::exact(c));
                    let way = away.dot(d).div(away.norm2().sqrt()) * (over - Iv::exact(t));
                    at.sub(IP::exact(c)).norm2().sqrt() - r + way
                }
            };
            return Some(gap.0.mag());
        }
        half *= 8.0;
    }
    None
}

/// The stationary points of the gap of `seg` to the carrier of `o` (its line or circle) in
/// `(0, 1)` on pieces not proved farther than `zone` from it, each where the float rate
/// changes sign across a piece, narrowed by bisection on that sign. Each piece looked at is taken from `left`; the search stops where that is used up.
fn stationary(
    seg: &Segment,
    par: &Param,
    o: &Segment,
    kind: Other,
    zone: f64,
    left: &mut usize,
) -> Vec<f64> {
    let rate = |s: f64| {
        let d = seg.derivative_at(s);
        kind.rate(seg.point_at(s), (d.x, d.y))
    };
    let far = |b: &IP| match kind {
        Other::Line { a, n } => {
            let g =
                Iv::exact(n.0) * (b.x - Iv::exact(a.x)) + Iv::exact(n.1) * (b.y - Iv::exact(a.y));
            g.0.lo > zone || g.0.hi < -zone
        }
        Other::Round { c } => {
            let r = match *o {
                Segment::Circle { radius, .. } => radius,
                Segment::Arc {
                    centre, start, end, ..
                } => 0.5 * (centre.distance(start) + centre.distance(end)),
                _ => return false,
            };
            let d = b.sub(IP::exact(c)).norm2().sqrt();
            d.0.lo - r > zone || r - d.0.hi > zone
        }
    };
    let mut found = Vec::new();
    let mut stack = vec![(0.0_f64, 1.0_f64)];
    while let Some((s0, s1)) = stack.pop() {
        let Some(rest) = left.checked_sub(1) else {
            break;
        };
        *left = rest;
        let b = par.enclose(s0, s1);
        if far(&b) {
            continue;
        }
        let d = par.deriv(Iv(Ivl::new(s0, s1)));
        let r = kind.rate_enclosed(&b, &d);
        if r.0.lo > 0.0 || r.0.hi < 0.0 {
            continue;
        }
        let (r0, r1) = (rate(s0), rate(s1));
        if r0 * r1 < 0.0 {
            found.push(bisect(&rate, s0, s1, r0));
            continue;
        }
        let m = s0 + 0.5 * (s1 - s0);
        if m <= s0 || m >= s1 {
            continue;
        }
        stack.push((s0, m));
        stack.push((m, s1));
    }
    found.retain(|&t| t > 0.0 && t < 1.0);
    found
}

/// The parameter in `[a, b]` where `rate` changes sign, `rate(a)` being `ra`, to the float.
fn bisect(rate: &dyn Fn(f64) -> f64, mut a: f64, mut b: f64, ra: f64) -> f64 {
    loop {
        let m = a + 0.5 * (b - a);
        if m <= a || m >= b {
            return m;
        }
        let rm = rate(m);
        if rm == 0.0 {
            return m;
        }
        if (rm < 0.0) == (ra < 0.0) {
            a = m;
        } else {
            b = m;
        }
    }
}
