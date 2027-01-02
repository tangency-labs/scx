// Written for solidcorex. Apache-2.0.
//! Pinches: an exact point where two or more loops of a region meet, each passing it once
//! at one of its joints ([`Region::with_pinches`](crate::Region::with_pinches), PF1656).
//!
//! A hole may touch the outer loop, or another hole, at one point: a circle cut out of a
//! frame that touches the frame's side from inside, three slots that meet at one point. The
//! region keeps the loops apart, each simple, and records the point they share. The B-rep
//! holds the same shape: a face whose loops share a vertex (as `scx-boolean`'s imprint splits
//! a boundary passing a vertex twice), and a solid made from it an edge of more than two fins
//! there.
//!
//! The pin (WR-405, `p2::join_touching_loops`) joins such a hole into the loop it touches,
//! so the face's boundary passes the vertex twice in one loop. Here the touch is not hidden
//! in a joined loop; it is proved to be a single point:
//!
//! - **The only contact.** Two segments of different loops that both end at the pinch share
//!   it as a joint ([`shared`]), so the contact test ([`crate::contact`]) proves them apart
//!   everywhere past the joint's reach, as it proves two neighbours in a loop; every other
//!   pair of the two loops must be apart outright. A side cut by joints on its own line or
//!   circle counts as one segment from the pinch on ([`crate::run`]).
//! - **The wedges.** Near the pinch each loop is two rays: the segment leaving it and the
//!   segment arriving, run back. Each ray is followed to the circle of radius `s` about the
//!   pinch, `s` twice the joint's reach at the largest radius among the rays, where the
//!   contact test has proved the rays apart; the point where it crosses that circle is
//!   enclosed exactly ([`ray_point`]). Two loops whose rays interleave round the pinch cross
//!   there; rays that do not interleave keep each loop's wedge clear of the other's (or, for
//!   a hole in the outer loop, inside it, which nesting settles). The order is read past the
//!   joint's reach because within it the resolution makes the rays one: pieces leaving a
//!   vertex are ordered by where they go past it, as the trace orders them
//!   (`boolean::leave_same_way`).
//!
//! A ray that is an ellipse arc, a conic, a cubic or a Bézier is read the same way, its
//! crossing of the circle enclosed by bisection on its parameter
//! ([`crate::general::first_crossing`]), the circle's radius from the reach the contact
//! test gives the curve ([`crate::general::reach`]: its largest radius of curvature, or its
//! box's). A ray that ends before the circle, or whose crossing is not proved, leaves the
//! order undecided: the pinch is refused as a touch.

use scx_base::union_find::{join, root};
use scx_num::certified::{Verdict, gamma};
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;

use crate::cert::{IP, Iv, greater, or};
use crate::contact::{Shape, joint_reach};
use crate::error::{LoopId, PlanarError, SegmentRef};
use crate::region::{Halt, scan};
use crate::segment::Segment;

/// The points that segments of two or more loops start at, each passed once by every loop
/// that passes it (a loop passing a point twice is not pinched there: its contact test
/// refuses it as a touch), in `(x, y)` order.
pub(crate) fn points(loops: &[&[Segment]]) -> Vec<Point2> {
    // perf: one sort of the starts; the equal ones then stand together, in the loops' order
    let mut starts: Vec<(Point2, usize)> = Vec::new();
    for (k, l) in loops.iter().enumerate() {
        starts.extend(l.iter().map(|s| (s.start(), k)));
    }
    starts.sort_by(|a, b| a.0.value_cmp(b.0));
    starts
        .chunk_by(|a, b| a.0 == b.0)
        .filter(|at| at.len() >= 2 && at.is_sorted_by(|a, b| a.1 < b.1))
        .filter_map(|at| at.first().map(|(p, _)| *p))
        .collect()
}

/// Where a point equal to `p` stands in `pinches`, which are in the order of [`points`]
/// ([`Point2::value_cmp`]).
pub(crate) fn position(pinches: &[Point2], p: Point2) -> Option<usize> {
    pinches.binary_search_by(|q| q.value_cmp(p)).ok()
}

/// The pinches two segments of different loops share: each one an end of both.
pub(crate) fn shared(pinches: &[Point2], a: &Segment, b: &Segment) -> Vec<Point2> {
    let ends = |s: &Segment| [s.start(), s.end()];
    // perf: asked for each pair of segments; there may be as many pinches as segments
    let mut at: Vec<usize> = ends(a)
        .into_iter()
        .filter(|p| ends(b).contains(p))
        .filter_map(|p| position(pinches, p))
        .collect();
    at.sort_unstable();
    at.dedup();
    at.into_iter()
        .filter_map(|k| pinches.get(k).copied())
        .collect()
}

/// One loop's rays at a pinch: its leaving segment, and where both rays cross the circle.
struct Rays {
    out: SegmentRef,
    /// Where each crosses the circle about the pinch, the leaving one first.
    at: [IP; 2],
    /// The two segments that end at the pinch, the leaving one first, and whether one of them ends
    /// short of that circle.
    ends: [Segment; 2],
    short: bool,
}

/// Checks the wedges of the loops at each pinch: every two loops' rays proved not to
/// interleave round it. Of loops as somebody has `drawn` them every two lines or circles that
/// share a pinch are asked whether they meet again beside it, of others only those that were
/// followed past a joint.
///
/// # Errors
///
/// [`PlanarError::Crossing`] for two loops whose rays are proved to interleave (they cross
/// at the pinch), [`PlanarError::Touching`] where the order is not decided; what `pay` gives,
/// which is asked before the loops are gone through for a pinch and before its rays are held
/// against each other.
pub(crate) fn check_wedges<E>(
    loops: &[(LoopId, &[Segment])],
    pinches: &[Point2],
    res: f64,
    drawn: bool,
    pay: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<(), Halt<E>> {
    let all = loops.iter().map(|(_, l)| l.len()).sum();
    for &p in pinches {
        pay(scan(all)).map_err(Halt::Ended)?;
        // the loops through p: the segment leaving it and the one arriving
        let mut through: Vec<(SegmentRef, SegmentRef, Segment, Segment)> = Vec::new();
        let mut sides: Vec<(&[Segment], usize)> = Vec::new();
        for &(in_loop, segs) in loops {
            let n = segs.len();
            let Some(i) = segs.iter().position(|s| s.start() == p) else {
                continue;
            };
            let j = (i + n - 1) % n;
            let (Some(&out), Some(&back)) = (segs.get(i), segs.get(j)) else {
                continue;
            };
            let at = |segment: usize| SegmentRef { in_loop, segment };
            through.push((at(i), at(j), out, back));
            sides.push((segs, i));
        }
        let rmax = through
            .iter()
            .flat_map(|(_, _, o, b)| [reach(o, res), reach(b, res)])
            .fold(0.0_f64, f64::max);
        // perf: two ray points per loop at each pinch and a pair test per two loops there;
        // regions with no pinch do none of it
        let s = Iv::exact(2.0 * joint_reach(rmax, res));
        let mut rays = Vec::with_capacity(through.len());
        for ((out_ref, back_ref, out, back), (segs, i)) in through.iter().zip(&sides) {
            let mut ray = |leaving| run_point(segs, *i, leaving, s, res, pay);
            let (Some((a, more)), Some((b, before))) = (
                ray(true).map_err(Halt::Ended)?,
                ray(false).map_err(Halt::Ended)?,
            ) else {
                return Err(touching(*out_ref, *back_ref, &through).into());
            };
            rays.push(Rays {
                out: *out_ref,
                at: [a, b],
                ends: [*out, *back],
                short: more || before,
            });
        }
        let ip = IP::exact(p);
        for (k, a) in rays.iter().enumerate() {
            pay((rays.len() - k) as u64).map_err(Halt::Ended)?;
            for b in rays.iter().skip(k + 1) {
                let dir = |q: IP| q.sub(ip);
                let [a1, a2] = a.at.map(dir);
                let [b1, b2] = b.at.map(dir);
                let first = between(a1, a2, b1);
                let second = between(a1, a2, b2);
                let pair = if a.out <= b.out {
                    (a.out, b.out)
                } else {
                    (b.out, a.out)
                };
                // Nearer the pinch than its reach the contact test takes a second meeting for the joint,
                // and the order past the circle does not see it: it is asked of the pieces themselves.
                // Of the kinds with no proof, and where the loops are not `drawn`, only where a side was
                // followed past its piece.
                let followed = a.short || b.short;
                let once = |s: &Segment| {
                    let alone = |t: &Segment| {
                        let told = drawn && crate::run::known(s) && crate::run::known(t);
                        if followed || told {
                            crate::run::meet_once(s, t, p)
                        } else {
                            true
                        }
                    };
                    b.ends.iter().all(alone)
                };
                if !a.ends.iter().all(once) {
                    return Err(PlanarError::Touching {
                        a: pair.0,
                        b: pair.1,
                    }
                    .into());
                }
                match (first, second) {
                    (Verdict::Yes, Verdict::Yes) | (Verdict::No, Verdict::No) => {}
                    (Verdict::Yes, Verdict::No) | (Verdict::No, Verdict::Yes) => {
                        return Err(PlanarError::Crossing {
                            a: pair.0,
                            b: pair.1,
                        }
                        .into());
                    }
                    _ => {
                        return Err(PlanarError::Touching {
                            a: pair.0,
                            b: pair.1,
                        }
                        .into());
                    }
                }
            }
        }
    }
    Ok(())
}

/// A touch naming the least ray of `through` other than this loop's, and this loop's
/// leaving ray: the pinch whose order is not decided.
fn touching(
    out: SegmentRef,
    back: SegmentRef,
    through: &[(SegmentRef, SegmentRef, Segment, Segment)],
) -> PlanarError {
    let other = through
        .iter()
        .map(|t| t.0)
        .filter(|r| r.in_loop != out.in_loop)
        .min()
        .unwrap_or(back);
    let (a, b) = if out <= other {
        (out, other)
    } else {
        (other, out)
    };
    PlanarError::Touching { a, b }
}

/// Whether direction `x` lies strictly inside the counter-clockwise turn from `a` to `b`.
fn between(a: IP, b: IP, x: IP) -> Verdict {
    let ab = a.cross(b);
    let after = a.cross(x).pos();
    let before = x.cross(b).pos();
    let minor = after.and(before);
    let major = or(after, before);
    match ab.pos() {
        Verdict::Yes => minor,
        _ if ab.neg_sign() == Verdict::Yes => major,
        _ if minor == major => minor,
        _ => Verdict::Undecided,
    }
}

/// How far from a pinch the rays of `seg` stay within the resolution of their tangents,
/// squared over it: the radius the contact test reads for the joint's reach
/// ([`crate::general::reach`]: 0 for a line, an arc's radius band, a general curve's bound).
fn reach(seg: &Segment, res: f64) -> f64 {
    crate::general::reach(&Shape::new(seg), res)
}

/// [`ray_point`] of the side of the loop `segs` that leaves the pinch its segment `k` starts at, or
/// arrives there: past the joints that lie on its line or circle ([`crate::run`]), which can be
/// nearer the pinch than the circle of radius `s` is; and whether they are.
fn run_point<E>(
    segs: &[Segment],
    k: usize,
    leaving: bool,
    s: Iv,
    res: f64,
    pay: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<Option<(IP, bool)>, E> {
    // perf: one piece, and no more work than before, where the first ends past the circle
    let run = crate::run::from(segs, k, leaving, s.hi(), pay)?;
    Ok(run.and_then(|r| {
        let at = ray_point(&r.whole, r.at, leaving, s, res)?;
        if r.off == 0.0 {
            return Some((at, false));
        }
        // A line crosses the circle about the pinch square to it, an arc of a radius over `s` within
        // 30 degrees of that: its pieces cross within twice what they are off it.
        let radius = match r.whole {
            Segment::Arc { centre, start, .. } => centre.distance(start),
            _ => f64::INFINITY,
        };
        (radius > s.hi()).then(|| (at.widened(2.0 * r.off), true))
    }))
}

/// Where the ray along `seg` from the pinch `p` (its start when `leaving`, else its end, run
/// back) crosses the circle of radius `s` about `p`, enclosed: in closed form for a line, an
/// arc or a circle, by bisection to an eighth of `res` for the other kinds
/// ([`crate::general::first_crossing`]); `None` where the segment ends before the circle or
/// the crossing is not proved.
fn ray_point(seg: &Segment, p: Point2, leaving: bool, s: Iv, res: f64) -> Option<IP> {
    let ip = IP::exact(p);
    match *seg {
        Segment::Line { start, end } => {
            let other = if leaving { end } else { start };
            let d = IP::exact(other).sub(ip);
            let len2 = d.norm2();
            if greater(len2, s.sq()) != Verdict::Yes {
                return None;
            }
            Some(ip.add(d.scale(s.div(len2.sqrt()))))
        }
        Segment::Arc { centre, sense, .. } | Segment::Circle { centre, sense, .. } => {
            let ic = IP::exact(centre);
            let u = ip.sub(ic);
            let r2 = u.norm2();
            // the chord s reaches before the far side of the circle: one crossing
            if greater(Iv::exact(4.0) * r2, s.sq()) != Verdict::Yes {
                return None;
            }
            let one = Iv::exact(1.0);
            let cos = one - s.sq().div(Iv::exact(2.0) * r2);
            let sin = (one - cos.sq()).sqrt();
            // counter-clockwise when leaving a counter-clockwise arc or arriving on a
            // clockwise one
            let ccw = leaving == (sense == Sense::Forward);
            let sin = if ccw { sin } else { -sin };
            let turned = IP {
                x: u.x * cos - u.y * sin,
                y: u.x * sin + u.y * cos,
            };
            let Shape::Arc(g) = Shape::new(seg) else {
                return None;
            };
            if g.contains_dir(turned) != Verdict::Yes {
                return None;
            }
            Some(ic.add(turned))
        }
        Segment::Ellipse { .. }
        | Segment::Cubic { .. }
        | Segment::Conic { .. }
        | Segment::Bezier(_) => crate::general::first_crossing(seg, p, leaving, s, res),
    }
}

/// One ray at a pinch: a loop (its index in the region, the outer loop 0), the segment, and
/// whether it leaves the pinch (else it arrives there).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Ray {
    pub(crate) in_loop: usize,
    pub(crate) segment: usize,
    pub(crate) leaving: bool,
}

/// The rays of `loops` at `p`, counter-clockwise round it from the first loop's leaving ray,
/// read where they cross the circle of [`check_wedges`].
///
/// # Errors
///
/// [`PlanarError::Touching`] where two rays' order is not decided; what `pay` gives, which is
/// asked before each ray is held against those before it.
pub(crate) fn order<E>(
    loops: &[&[Segment]],
    p: Point2,
    res: f64,
    pay: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<Vec<Ray>, Halt<E>> {
    let undecided = || PlanarError::Touching {
        a: SegmentRef {
            in_loop: LoopId::Outer,
            segment: 0,
        },
        b: SegmentRef {
            in_loop: LoopId::Outer,
            segment: 0,
        },
    };
    let mut rays: Vec<(Ray, Segment)> = Vec::new();
    let mut sides: Vec<(&[Segment], usize)> = Vec::new();
    for (l, segs) in loops.iter().enumerate() {
        let n = segs.len();
        let Some(i) = segs.iter().position(|s| s.start() == p) else {
            continue;
        };
        let j = (i + n - 1) % n;
        let (Some(&out), Some(&back)) = (segs.get(i), segs.get(j)) else {
            continue;
        };
        rays.push((
            Ray {
                in_loop: l,
                segment: i,
                leaving: true,
            },
            out,
        ));
        rays.push((
            Ray {
                in_loop: l,
                segment: j,
                leaving: false,
            },
            back,
        ));
        sides.extend([(*segs, i), (*segs, i)]);
    }
    let rmax = rays
        .iter()
        .map(|(_, s)| reach(s, res))
        .fold(0.0_f64, f64::max);
    let s = Iv::exact(2.0 * joint_reach(rmax, res));
    let ip = IP::exact(p);
    let mut dirs: Vec<(Ray, IP)> = Vec::with_capacity(rays.len());
    for ((ray, _), (segs, i)) in rays.iter().zip(&sides) {
        let q = run_point(segs, *i, ray.leaving, s, res, pay).map_err(Halt::Ended)?;
        let (q, _) = q.ok_or_else(undecided)?;
        dirs.push((*ray, q.sub(ip)));
    }
    let Some(&(_, r0)) = dirs.first() else {
        return Ok(Vec::new());
    };
    // counter-clockwise from r0: the half turn a direction lies in (the opposite direction
    // starts the second), then the cross product within a half
    let half = |d: IP| -> Option<u8> {
        let c = r0.cross(d);
        if c.pos() == Verdict::Yes {
            Some(0)
        } else if c.neg_sign() == Verdict::Yes {
            Some(1)
        } else if r0.dot(d).pos() == Verdict::Yes {
            Some(0)
        } else if r0.dot(d).neg_sign() == Verdict::Yes {
            Some(1)
        } else {
            None
        }
    };
    let mut keyed: Vec<(u8, Ray, IP)> = Vec::with_capacity(dirs.len());
    for (k, (ray, d)) in dirs.into_iter().enumerate() {
        let h = if k == 0 {
            0
        } else {
            half(d).ok_or_else(undecided)?
        };
        keyed.push((h, ray, d));
    }
    // insertion by certified comparison: a before b in one half when b is counter-clockwise
    // of a; r0 first
    let mut sorted: Vec<(u8, Ray, IP)> = Vec::with_capacity(keyed.len());
    for (k, item) in keyed.into_iter().enumerate() {
        pay(k as u64).map_err(Halt::Ended)?;
        let mut at = sorted.len();
        if k > 0 {
            for (i, other) in sorted.iter().enumerate().skip(1) {
                let before = if item.0 == other.0 {
                    match item.2.cross(other.2) {
                        c if c.pos() == Verdict::Yes => true,
                        c if c.neg_sign() == Verdict::Yes => false,
                        _ => return Err(undecided().into()),
                    }
                } else {
                    item.0 < other.0
                };
                if before {
                    at = i;
                    break;
                }
            }
        }
        sorted.insert(at, item);
    }
    Ok(sorted.into_iter().map(|(_, r, _)| r).collect())
}

/// Whether the loops through `pinches` touch as a tree: no two loops are joined by more than
/// one chain of pinches (a ring of touching loops, or two loops touching twice, cuts the
/// region in two). Returns the first pinch that closes a ring; an error is `pay`'s, which is
/// asked before the loops are gone through for a pinch.
pub(crate) fn ring<E>(
    loops: &[&[Segment]],
    pinches: &[Point2],
    pay: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<Option<Point2>, E> {
    let all = loops.iter().map(|l| l.len()).sum();
    let mut parent: Vec<usize> = (0..loops.len()).collect();
    for &p in pinches {
        pay(scan(all))?;
        let through: Vec<usize> = loops
            .iter()
            .enumerate()
            .filter(|(_, l)| l.iter().any(|s| s.start() == p))
            .map(|(i, _)| i)
            .collect();
        let Some((&first, rest)) = through.split_first() else {
            continue;
        };
        for &other in rest {
            if root(&mut parent, first) == root(&mut parent, other) {
                return Ok(Some(p));
            }
            join(&mut parent, first, other);
        }
    }
    Ok(None)
}

/// Whether every piece of `pieces` that comes within `zone` of `p` passes through `p` to
/// rounding: a touch at a pinch proved in closed form (PF1155 ruling 4, as `PF506b` reads a
/// flush wall), so a gap above rounding but under the zone, which the arrangement decides as
/// a touch, is refused by name where a pinch would build on it.
///
/// Each distance is read in closed form: a line's from its foot (or nearer end), a circle's
/// `| |p - c| - r |`, an arc's the same where `p` lies within its turn, else its nearer end's.
/// Rounding is [`gamma`]`(16)` of the magnitudes involved (`p`'s and the piece's coordinates
/// and radius): the point and the distance are each a chain of fewer than eight rounded
/// operations (a circle's seam, a foot, a hypot, a difference). An ellipse arc, a conic, a
/// cubic or a Bézier whose control box comes within the zone of `p` is read by enclosures
/// ([`crate::general::apart_or_touching`]): `p` one of its ends, proved farther than the
/// zone, or a piece of it proved within the same rounding (its box's farthest corner, the
/// box's magnitude its own); otherwise `false`.
pub(crate) fn touches_to_rounding(p: Point2, pieces: &[Segment], zone: f64) -> bool {
    let mag = |q: Point2| q.x.abs().max(q.y.abs());
    pieces.iter().all(|s| {
        let Some((gap, scale)) = closed_gap(p, s) else {
            if crate::bounds::segment_control_box_dist2(s, p) > zone * zone {
                return true;
            }
            let b = crate::general::bbox(s);
            let scale = b.iter().fold(0.0_f64, |m, c| m.max(c.abs()));
            let rounding = gamma(16) * (mag(p) + scale);
            return crate::general::apart_or_touching(s, p, zone, rounding);
        };
        gap > zone || gap <= gamma(16) * (mag(p) + scale)
    })
}

/// The distance from `p` to a line, a circle or an arc, in closed form, with the magnitude its
/// rounding is read against (as [`touches_to_rounding`] reads them): a line's from its foot
/// (or nearer end), a circle's `| |p - c| - r |`, an arc's the same where `p` lies within its
/// turn, else its nearer end's. `None` for the general kinds.
pub(crate) fn closed_gap(p: Point2, s: &Segment) -> Option<(f64, f64)> {
    let mag = |q: Point2| q.x.abs().max(q.y.abs());
    let d = |a: Point2, b: Point2| scx_num::fmath::hypot(b.x - a.x, b.y - a.y);
    match *s {
        Segment::Line { start, end } => {
            let gap = scx_num::line::distance_to_segment_2d(p, start, end);
            Some((gap, mag(start).max(mag(end))))
        }
        Segment::Circle { centre, radius, .. } => {
            Some(((d(centre, p) - radius).abs(), mag(centre) + radius))
        }
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let r = 0.5 * (d(centre, start) + d(centre, end));
            let (from, to) = if sense == Sense::Forward {
                (start, end)
            } else {
                (end, start)
            };
            let within =
                crate::boolean::turn(centre, from, p) <= crate::boolean::turn(centre, from, to);
            let gap = if within {
                (d(centre, p) - r).abs()
            } else {
                d(start, p).min(d(end, p))
            };
            Some((gap, mag(centre) + r))
        }
        Segment::Ellipse { .. }
        | Segment::Cubic { .. }
        | Segment::Conic { .. }
        | Segment::Bezier(_) => None,
    }
}
