// Written for solidcorex. Apache-2.0.
//! A side of a loop as it goes on past a pinch ([`crate::pinch`]), whatever joints lie on it: the
//! pieces of one line, or of one circle, from the pinch on, taken as the one segment they are.
//!
//! A joint a short way along a side from a touch says nothing about the touch, but the piece past it
//! does not end at the pinch: held against the other loop on its own it is within the resolution of
//! it, and the piece before it is too short to say which way the side goes on. The run of both is a
//! side that ends at the pinch, as if the joint were not drawn.
//!
//! The pieces of a drawing are one line or circle to the rounding of their numbers only: of what the
//! coordinates of a joint can be out by across the side, not along it. How far the pieces can lie from
//! the run is kept with it ([`Run::off`]), and every answer read from the run allows for it. A side that
//! goes on past a joint in another line, circle or curve is not followed.
//!
//! The run says that two sides are apart once they have left the pinch. That they do not meet again
//! before is asked of the pieces themselves, as a bend within the rounding can still shut in an
//! overlap: those that do not end at the pinch have to be clear of the other loop ([`clear`]), and two
//! that do have to meet there alone ([`meet_once`]).

use core::f64::consts::{PI, TAU};

use scx_num::certified::{Verdict, gamma};
use scx_num::vector2d::{Point2, Vec2};

use crate::cert::{IP, Iv, greater};
use crate::contact::{Contact, Shape, Zone, contact};
use crate::pinch::position;
use crate::segment::Segment;
use crate::winding::arc_sweep;

/// Pieces of one line or circle from a pinch on, as one segment.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Run {
    /// The pinch it leaves, or arrives at.
    pub(crate) at: Point2,
    pub(crate) whole: Segment,
    /// No point of a piece is farther than this from `whole`; 0 for one piece.
    pub(crate) off: f64,
    /// How far it turns, 0 for a line.
    turned: f64,
}

/// What the two coordinates of `p`, each rounded once or twice, can put it off across a side with the
/// normal `n` there.
fn rounding_across(n: Vec2, p: Point2) -> f64 {
    let l = n.length();
    if l > 0.0 {
        gamma(2) * (n.x.abs() * p.x.abs() + n.y.abs() * p.y.abs()) / l
    } else {
        0.0
    }
}

impl Run {
    pub(crate) const fn one(at: Point2, whole: Segment) -> Self {
        Self {
            at,
            whole,
            off: 0.0,
            turned: 0.0,
        }
    }

    /// This run and `next`, the piece past its far end: after it where it leaves the pinch, before
    /// it where it arrives. `None` where `next` is not on its line or circle to rounding, turns
    /// back, or comes round to the pinch.
    pub(crate) fn with(&self, next: &Segment, leaving: bool) -> Option<Self> {
        let (joint, far) = if leaving {
            (next.start(), next.end())
        } else {
            (next.end(), next.start())
        };
        if far == self.at {
            return None;
        }
        let ends = if leaving {
            [self.at, far]
        } else {
            [far, self.at]
        };
        // the run, how far off it this joint and piece put a point, what rounding the joint across it
        // can do, and the size of the two themselves
        let (whole, new, joints, local, turned) = match (self.whole, *next) {
            (Segment::Line { .. }, Segment::Line { .. }) => {
                let on = joint - self.at;
                if on.dot(far - joint) <= 0.0 {
                    return None;
                }
                // The run so far is nowhere farther from this one than at the joint, its end.
                let new = crate::touch_gap::line_to_point(ends, joint);
                let across = (far - self.at).perp();
                let joints = [self.at, joint, far].map(|p| rounding_across(across, p));
                let local = self.at.distance(joint) + joint.distance(far);
                let whole = Segment::line(ends[0], ends[1]);
                (whole, new, joints.iter().sum::<f64>(), local, 0.0)
            }
            (
                Segment::Arc {
                    centre,
                    start,
                    end,
                    sense,
                },
                Segment::Arc {
                    centre: c,
                    start: s,
                    end: e,
                    sense: way,
                },
            ) => {
                let turned =
                    arc_sweep(centre, start, end, sense).abs() + arc_sweep(c, s, e, way).abs();
                if way != sense || turned >= TAU {
                    return None;
                }
                let r = centre.distance(self.at);
                let beside = |q: Point2| (centre.distance(q) - r).abs();
                // Between its ends a piece is about its own centre, at the radius of either.
                let new = beside(joint).max(beside(far)) + 2.0 * centre.distance(c);
                let whole = Segment::arc(centre, ends[0], ends[1], sense);
                let across = |p: Point2| {
                    let n = p - centre;
                    rounding_across(n, p) + rounding_across(n, centre)
                };
                let joints = across(self.at) + across(joint).max(across(far));
                (whole, new, joints, r, turned)
            }
            _ => return None,
        };
        // The differences above are of points near each other: what they are out by goes with those.
        let rounding = gamma(16) * local;
        (new <= joints + rounding).then_some(Self {
            at: self.at,
            whole,
            // on circles about one centre the two do add up to less
            off: self.off + new + rounding,
            turned,
        })
    }
}

/// For each segment of `loops`, one after another, the runs that hold it: of the side that leaves a
/// pinch and of the one that arrives at one. A run goes on past the segment to half a turn, or to the
/// end of the line, so that its far end is no nearer the pinch than it has to be: an end of it beside
/// the touch says nothing. It stops at the next pinch, so each segment is gone through at most twice
/// for each way; `pay` is asked before each time.
pub(crate) fn runs<E>(
    loops: &[&[Segment]],
    pinches: &[Point2],
    pay: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<Vec<[Option<Run>; 2]>, E> {
    let mut out: Vec<[Option<Run>; 2]> = Vec::new();
    for l in loops {
        let (first, n) = (out.len(), l.len());
        out.resize(first + n, [None; 2]);
        for (k, s) in l.iter().enumerate() {
            pay(1)?;
            let p = s.start();
            if position(pinches, p).is_none() {
                continue;
            }
            for (way, leaving) in [true, false].into_iter().enumerate() {
                let mut along: Vec<(usize, Run)> = Vec::new();
                for i in (0..n).map(|j| nth(k, j, n, leaving)) {
                    pay(1)?;
                    let Some(s) = l.get(i) else { break };
                    let from = if leaving { s.start() } else { s.end() };
                    let run = match along.last() {
                        None => Some(Run::one(p, *s)),
                        Some(_) if position(pinches, from).is_some() => None,
                        Some((_, r)) => r.with(s, leaving),
                    };
                    let Some(run) = run else { break };
                    along.push((i, run));
                }
                // the first past half a turn holds those before it
                let half = along.iter().position(|(_, r)| r.turned >= PI);
                let half = half.unwrap_or_else(|| along.len().saturating_sub(1));
                for (j, &(i, _)) in along.iter().enumerate() {
                    pay(1)?;
                    let run = along.get(j.max(half)).map(|&(_, r)| r);
                    if let Some(slot) = out.get_mut(first + i).and_then(|r| r.get_mut(way)) {
                        *slot = run;
                    }
                }
            }
        }
    }
    Ok(out)
}

/// The `j`th of the `n` segments of a loop from the joint its segment `k` starts at, on from there or
/// back.
const fn nth(k: usize, j: usize, n: usize, leaving: bool) -> usize {
    if leaving {
        (k + j) % n
    } else {
        (k + n - 1 - j) % n
    }
}

/// Whether two pieces of two loops, not both ending at the pinch, are proved to have no point in
/// common. Asked of lines, arcs and circles only.
pub(crate) fn clear(a: &Shape, b: &Shape) -> bool {
    let known = |s: &Shape| !matches!(s, Shape::General(_));
    known(a) && known(b) && contact(a, b, &[], &Zone::sharp(0.0)) == Contact::Apart
}

/// How deep a meeting beside its end `p` the arc `s` leaves open: its two ends, each rounded, can be
/// at two distances from its centre, and at the other one it may only touch there. No more than
/// rounding puts the numbers off across it, so an arc drawn wide of its circle gets no more.
fn slack(s: &Segment, p: Point2) -> f64 {
    let Segment::Arc {
        centre, start, end, ..
    } = *s
    else {
        return 0.0;
    };
    let n = p - centre;
    let open = (centre.distance(start) - centre.distance(end)).abs();
    (2.0 * open).min(rounding_across(n, p) + rounding_across(n, centre))
}

/// Whether [`meet_once`] can tell of `s`: a line, an arc or a circle.
pub(crate) const fn known(s: &Segment) -> bool {
    matches!(
        s,
        Segment::Line { .. } | Segment::Arc { .. } | Segment::Circle { .. }
    )
}

/// Whether two pieces that end at `p` meet there alone, or at another end they share, a pinch of its
/// own: the other point that the two lines or circles through `p` have in common is proved off one of
/// the pieces, or so near `p` that what they shut in between is no deeper than the rounding of the
/// smaller circle, or than an arc leaves its radius open ([`slack`]), as a touch may be. Two lines
/// meet once, and of two arcs of one circle the wedges tell. `false` for the other curves.
pub(crate) fn meet_once(a: &Segment, b: &Segment, p: Point2) -> bool {
    // Two lines or circles have no third point in common.
    let other = |s: &Segment| if s.start() == p { s.end() } else { s.start() };
    if known(a) && known(b) && other(a) != p && other(a) == other(b) {
        return true;
    }
    let ip = IP::exact(p);
    // the centre, or the direction of a line
    let centre = |s: &Segment| match *s {
        Segment::Arc { centre, .. } | Segment::Circle { centre, .. } => Some(centre),
        _ => None,
    };
    let line = |s: &Segment| match *s {
        Segment::Line { start, end } => Some(IP::exact(end).sub(IP::exact(start))),
        _ => None,
    };
    // from `p` to the other point
    let (by, bends) = match (line(a), line(b), centre(a), centre(b)) {
        (Some(_), Some(_), ..) => return true,
        (Some(d), _, _, Some(c)) | (_, Some(d), Some(c), _) => {
            let w = ip.sub(IP::exact(c));
            let along = (w.dot(d) * Iv::exact(-2.0)).div(d.norm2());
            (d.scale(along), [Some(w), None])
        }
        (_, _, Some(c), Some(e)) if c == e => return true,
        (_, _, Some(c), Some(e)) => {
            // `p` mirrored in the line of the centres
            let (w, v) = (ip.sub(IP::exact(c)), IP::exact(e).sub(IP::exact(c)));
            let n = v.perp();
            let across = (w.dot(n) * Iv::exact(-2.0)).div(n.norm2());
            (n.scale(across), [Some(w), Some(ip.sub(IP::exact(e)))])
        }
        _ => return false,
    };
    let radii = bends.into_iter().flatten().map(|w| w.norm2().sqrt());
    let (mut least, mut bend) = (f64::INFINITY, Iv::exact(0.0));
    for r in radii {
        least = least.min(r.hi());
        bend = bend + Iv::exact(1.0).div(r);
    }
    // a chord `l` stands `l^2 / 8 r` off its circle
    let deep = by.norm2() * bend * Iv::exact(0.125);
    if deep.hi() <= gamma(16) * 2.0 * least + slack(a, p) + slack(b, p) {
        return true;
    }
    let at = ip.add(by);
    let off = |s: &Segment| match Shape::new(s) {
        Shape::Arc(g) => g.contains_dir(at.sub(IP::exact(g.c))) == Verdict::No,
        Shape::Line(l) => {
            let (o, d) = (IP::exact(l.a), IP::exact(l.b).sub(IP::exact(l.a)));
            let t = at.sub(o).dot(d);
            t.neg_sign() == Verdict::Yes || greater(t, d.norm2()) == Verdict::Yes
        }
        Shape::General(_) => false,
    };
    off(a) || off(b)
}

/// The side of the loop `segs` that leaves `p`, where its segment `k` starts, or arrives there:
/// followed until its far end is more than `far` from `p`. `pay` is asked before each piece.
pub(crate) fn from<E>(
    segs: &[Segment],
    k: usize,
    leaving: bool,
    far: f64,
    pay: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<Option<Run>, E> {
    let n = segs.len();
    let Some(p) = segs.get(k).map(Segment::start) else {
        return Ok(None);
    };
    let mut run: Option<Run> = None;
    for i in (0..n).map(|j| nth(k, j, n, leaving)) {
        let Some(s) = segs.get(i) else { break };
        let next = match run {
            None => Some(Run::one(p, *s)),
            Some(r) => r.with(s, leaving),
        };
        if next.is_none() {
            break;
        }
        run = next;
        let end = if leaving { s.end() } else { s.start() };
        // One segment answers for itself; a circle ends where it starts.
        if end == p || end.distance(p) > far {
            break;
        }
        pay(1)?;
    }
    Ok(run)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;
    use scx_num::frame::Sense;

    /// The circle of radius 5 about the origin in `n` arcs, the first starting at (5, 0).
    fn round(n: u32) -> Vec<Segment> {
        let on = |k: u32| {
            let (s, c) = scx_num::fmath::sin_cos(TAU * f64::from(k % n) / f64::from(n));
            Point2::new(5.0 * c, 5.0 * s)
        };
        (0..n)
            .map(|k| Segment::arc(Point2::ORIGIN, on(k), on(k + 1), Sense::Forward))
            .collect()
    }

    /// Each piece of a circle is held from the pinch on past half a turn, one way or the other; the
    /// work grows with the pieces, and is paid before it is done.
    #[test]
    fn runs_hold_every_piece_and_pay_for_it() {
        let pinch = [Point2::new(5.0, 0.0)];
        let paid = |n: u32, most: u64| {
            let l = round(n);
            let mut left = most;
            let got = runs(&[&l], &pinch, &mut |k| {
                left = left.checked_sub(k).ok_or("out of work")?;
                Ok::<_, &str>(())
            });
            (got, most - left)
        };
        let mut costs = Vec::new();
        for n in [8, 32] {
            let (got, cost) = paid(n, u64::MAX);
            for of in got.unwrap() {
                let far = of.iter().flatten().map(|r| {
                    let ends = [r.whole.start(), r.whole.end()];
                    assert!(ends.contains(&pinch[0]) && r.off < 1e-12);
                    ends[0].distance(ends[1])
                });
                assert!(far.fold(0.0, f64::max) > 9.0);
            }
            assert!(paid(n, cost).0.is_ok());
            assert_eq!(paid(n, cost - 1).0.unwrap_err(), "out of work");
            assert_eq!(paid(n, 0).0.unwrap_err(), "out of work");
            costs.push(cost);
        }
        assert!(costs[1] <= 4 * costs[0] + 8, "{costs:?}");
    }

    /// A side and an arc over it that share both ends meet nowhere else; one that ends short of the
    /// second point they have in common does not reach it, one that goes past it does.
    #[test]
    fn a_second_meeting_is_told_from_a_shared_end() {
        let p = Point2::new;
        let (at, far) = (p(-3.0, 0.0), p(3.0, 0.0));
        let arc = Segment::arc(p(0.0, -4.0), at, p(4.0, -1.0), Sense::Reversed);
        let over = Segment::arc(p(0.0, -4.0), at, far, Sense::Reversed);
        let side = |x: f64| Segment::line(at, p(x, 0.0));
        assert!(meet_once(&side(3.0), &over, at));
        assert!(meet_once(&side(2.0), &arc, at));
        assert!(!meet_once(&side(4.0), &arc, at));
    }

    /// A line goes on past a joint on it, and not past a bend or back over itself.
    #[test]
    fn a_line_is_followed_as_far_as_it_is_one() {
        let p = Point2::new;
        let run = Run::one(p(0.0, 0.0), Segment::line(p(0.0, 0.0), p(1e-3, 0.0)));
        let on = |x: f64, y: f64| run.with(&Segment::line(p(1e-3, 0.0), p(x, y)), true);
        assert_eq!(on(4.0, 0.0).unwrap().whole.end(), p(4.0, 0.0));
        assert!(on(4.0, 1e-9).is_none() && on(-4.0, 0.0).is_none());
    }
}
