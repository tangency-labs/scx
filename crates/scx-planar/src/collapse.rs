// Written for solidcorex. Apache-2.0.
//! Reading a loop whose boundary holds a segment no longer than the resolution (the pin's
//! `prism::sheet` `short_seg` and `short_runs`, SolidCraft #24489).
//!
//! A [`Region`] keeps its rule: no segment is no longer than the resolution
//! ([`Degenerate::Short`](crate::Degenerate)). The pin's loose profile keeps such a segment: a
//! sheet whose strip is no wider than the tolerance has one across the strip's end. A reader
//! of such a profile ([`Region::new_collapsing`]) merges its two ends instead: the segment
//! goes, and its neighbours meet where it was, within the resolution, so the strip reads back
//! within the resolution of the pin's answer.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `short_seg(s, near)`: every point of `s` within `near` of its start, by a bound for the whole segment | [`is_short`]: a line's end; an arc's end where it turns at most half a turn, its diameter where it turns more; a cubic's control points; an ellipse arc and a whole circle never (a circle has no ends, and the ellipse's bound is its box) |
//! | `short_runs`: a chain of short segments is one run | a chain of short segments is removed whole; the joint it leaves must close within the resolution, as every joint of a [`Region`] (`PlanarError::Open` where the chain is longer) |
//! | the loop kept with the short segment, its starts not split as one point | the loop without it |
//! | `region_loops_with_data`, `sheet_regions_with_data`, `planar_face_regions_with_data`: data per segment | the data of the piece a boundary came from is the arrangement's own (`Kept`, [`Profile::outer_pieces`](crate::Profile)) |

use scx_num::frame::Sense;
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};

use crate::{PlanarError, Region, Segment};

/// Whether every point of `s` lies within `near` of its start, by a bound that holds for the
/// whole segment.
#[must_use]
pub fn is_short(s: &Segment, near: f64) -> bool {
    let start = s.start();
    let within = |q: Point2| q.distance(start) <= near;
    match *s {
        Segment::Line { end, .. } => within(end),
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            if !within(end) {
                return false;
            }
            // within half a turn the end is the farthest point; past it, the diameter bounds
            let turn = {
                let a = scx_num::fmath::atan2(start.y - centre.y, start.x - centre.x);
                let b = scx_num::fmath::atan2(end.y - centre.y, end.x - centre.x);
                let d = match sense {
                    Sense::Forward => b - a,
                    Sense::Reversed => a - b,
                };
                d.rem_euclid(core::f64::consts::TAU)
            };
            turn <= core::f64::consts::PI || 2.0 * centre.distance(start) <= near
        }
        Segment::Cubic { c1, c2, end, .. } => [c1, c2, end].into_iter().all(within),
        // within the hull of its control points (positive weights)
        Segment::Conic { apex, end, .. } => [apex, end].into_iter().all(within),
        Segment::Bezier(b) => b.controls().iter().skip(1).copied().all(within),
        Segment::Circle { .. } | Segment::Ellipse { .. } => false,
    }
}

/// `loop_`'s segments less those no longer than `near` (the chains of them whole), and less the
/// sliver such a removal leaves: where the two lines either side of what was removed run back
/// along each other within `near`, the shorter is gone and the longer is cut where the shorter
/// began (a strip no wider than `near` and its short end are both within the resolution, and
/// a region could not hold the two sides touching). A loop of no short segment comes back as
/// it is.
#[must_use]
pub fn without_short(loop_: Vec<Segment>, near: f64) -> Vec<Segment> {
    if !loop_.iter().any(|s| is_short(s, near)) {
        return loop_;
    }
    // (segment, whether a removed run follows it)
    let mut kept: Vec<(Segment, bool)> = Vec::new();
    let loop_first_short = loop_.first().is_some_and(|s| is_short(s, near));
    for s in loop_ {
        if is_short(&s, near) {
            if let Some(last) = kept.last_mut() {
                last.1 = true;
            }
        } else {
            kept.push((s, false));
        }
    }
    // The loop is cyclic: a run removed before the first kept segment follows the last.
    if loop_first_short && let Some(last) = kept.last_mut() {
        last.1 = true;
    }
    while let Some(k) = kept.iter().position(|x| x.1) {
        // turned so that the joint's two segments are the last and the first
        kept.rotate_left(k + 1);
        let (Some(&(a, _)), Some(&(b, _))) = (kept.last(), kept.first()) else {
            break;
        };
        let found = (kept.len() > 2).then(|| sliver(&a, &b, near)).flatten();
        match found {
            Some(Sliver::A(cut)) => {
                // `a` goes and `b` starts where it began; the joint before `a` is one now
                kept.pop();
                if let Some(first) = kept.first_mut() {
                    first.0 = cut;
                }
                if let Some((before, _)) = kept.pop() {
                    // the joint, made to meet where `b` now starts
                    let moved = before.moved_to([before.start(), cut.start()]);
                    kept.extend(moved.segments().iter().map(|&s| (s, false)));
                }
                if let Some(before) = kept.last_mut() {
                    before.1 = true;
                }
            }
            Some(Sliver::B(mut cut)) => {
                kept.remove(0);
                if let Some(first) = kept.first_mut() {
                    if let Segment::Line { end, .. } = first.0 {
                        first.0 = Segment::line(cut.end(), end);
                    } else {
                        // A curved neighbour keeps its own geometry; the line `cut` meets its start.
                        cut = Segment::line(cut.start(), first.0.start());
                    }
                }
                if let Some(last) = kept.last_mut() {
                    *last = (cut, true);
                }
            }
            Some(Sliver::Both) => {
                kept.pop();
                kept.remove(0);
                if kept.len() >= 2
                    && let Some(&(first, _)) = kept.first()
                {
                    if let Some((Segment::Line { start, .. }, _)) = kept.last().copied() {
                        if let Some(last) = kept.last_mut() {
                            last.0 = Segment::line(start, first.start());
                        }
                    } else if let Segment::Line { end, .. } = first {
                        if let Some(&(before, _)) = kept.last()
                            && let Some(first_slot) = kept.first_mut()
                        {
                            first_slot.0 = Segment::line(before.end(), end);
                        }
                    } else if let Some((before, _)) = kept.pop() {
                        let moved = before.moved_to([before.start(), first.start()]);
                        kept.extend(moved.segments().iter().map(|&s| (s, false)));
                    }
                }
                if let Some(before) = kept.last_mut() {
                    before.1 = true;
                }
            }
            None => {
                if let Some(last) = kept.last_mut() {
                    last.1 = false;
                }
            }
        }
    }
    kept.into_iter().map(|(s, _)| s).collect()
}

/// What of two lines running back along each other is left.
enum Sliver {
    /// The first is within `near` of the second: it goes, and the second starts here.
    A(Segment),
    /// The second is within `near` of the first: it goes, and the first ends here.
    B(Segment),
    /// Each is within `near` of the other.
    Both,
}

/// The sliver of the lines `a` then `b` (a joint where a short run was removed): their
/// directions are opposite and the one's ends are within `near` of the other's line.
fn sliver(a: &Segment, b: &Segment, near: f64) -> Option<Sliver> {
    let (Segment::Line { start: a0, end: a1 }, Segment::Line { start: b0, end: b1 }) = (*a, *b)
    else {
        return None;
    };
    let (da, db) = (a1 - a0, b1 - b0);
    let (la, lb) = (da.length(), db.length());
    if !(la > 0.0 && lb > 0.0) {
        return None;
    }
    let (ua, ub) = (da * (1.0 / la), db * (1.0 / lb));
    // opposite, and a hair off parallel over the shorter: `near` at its far end
    if !(ua.dot(ub) < 0.0 && (ua.x * ub.y - ua.y * ub.x).abs() * la.min(lb) <= near * (1.0 + 1e-9))
    {
        return None;
    }
    // the first's start is within `near` of the second's line, and the second's end of the first's
    let off = |p: Point2, q: Point2, u: Vec2| {
        let d = p - q;
        (d.x * u.y - d.y * u.x).abs()
    };
    // (`near` to a rounding: a strip exactly the resolution wide is one)
    let reach = near * (1.0 + 1e-9);
    if off(a0, b0, ub) > reach || off(b1, a0, ua) > reach {
        return None;
    }
    let onto = |p: Point2, q: Point2, u: Vec2| {
        let d = p - q;
        q + u * (d.x * u.x + d.y * u.y)
    };
    if la + near < lb {
        // `b` runs on past where `a` began: it starts there
        Some(Sliver::A(Segment::line(onto(a0, b0, ub), b1)))
    } else if lb + near < la {
        Some(Sliver::B(Segment::line(a0, onto(b1, a0, ua))))
    } else {
        Some(Sliver::Both)
    }
}

impl Region {
    /// [`Region::new`] over loops whose segments no longer than the resolution are merged
    /// away first ([`without_short`] at `res.zone()`; module docs): the reader of a sheet.
    ///
    /// # Errors
    ///
    /// Those of [`Region::new`]; a loop all of whose segments are short is
    /// [`PlanarError::Empty`].
    pub fn new_collapsing(
        outer: Vec<Segment>,
        holes: Vec<Vec<Segment>>,
        res: Resolution,
    ) -> Result<Self, PlanarError> {
        let near = res.zone().mm();
        Self::new(
            without_short(outer, near),
            holes.into_iter().map(|h| without_short(h, near)).collect(),
            res,
        )
    }
}

#[cfg(test)]
#[allow(clippy::expect_used)]
mod tests {
    use super::*;

    fn p(x: f64, y: f64) -> Point2 {
        Point2::new(x, y)
    }

    #[test]
    fn sliver_both_with_diagonal_offset_stays_closed() {
        let res = Resolution::DEFAULT;
        let d = 0.9 * res.zone().mm();
        // Horizontal sliver sticking right from (0,0) to (10,0), short vertical tip `d`,
        // returning slightly longer to (-d, d); main square lies above y = d.
        let outer = vec![
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::line(p(10.0, 0.0), p(10.0, d)),
            Segment::line(p(10.0, d), p(-d, d)),
            Segment::line(p(-d, d), p(-d, 10.0)),
            Segment::line(p(-d, 10.0), p(-10.0, 10.0)),
            Segment::line(p(-10.0, 10.0), p(-10.0, 0.0)),
            Segment::line(p(-10.0, 0.0), p(0.0, 0.0)),
        ];
        let region = Region::new_collapsing(outer, Vec::new(), res).expect("region closes");
        assert!(
            (region.area() - 100.0).abs() < 1e-3,
            "area {}",
            region.area()
        );
    }

    #[test]
    fn sliver_b_followed_by_arc_snaps_arc_start() {
        let res = Resolution::DEFAULT;
        let near = res.zone().mm();
        let y0 = near;
        let y1 = near * (1.0 + 5e-10);
        // `a`: (0,0)->(10,0), short: (10,0)->(10,y0) (length near <= near),
        // `b`: (10,y0)->(4,y1) (lb ≈ 6 < la = 10 -> Sliver::B; off(b1, a0, ua) = y1 > near),
        // followed by a semicircle arc from (4,y1) up to (4, 4+y1), then closing back to (0,0).
        let outer = vec![
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::line(p(10.0, 0.0), p(10.0, y0)),
            Segment::line(p(10.0, y0), p(4.0, y1)),
            Segment::arc(
                p(4.0, 2.0 + y1),
                p(4.0, y1),
                p(4.0, 4.0 + y1),
                Sense::Forward,
            ),
            Segment::line(p(4.0, 4.0 + y1), p(0.0, 4.0 + y1)),
            Segment::line(p(0.0, 4.0 + y1), p(0.0, 0.0)),
        ];
        let region = Region::new_collapsing(outer, Vec::new(), res).expect("region closes");
        assert!(region.area() > 5.0);
    }
}
