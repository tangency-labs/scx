// Written for solidcorex. Apache-2.0.
//! Winding numbers and signed areas of closed loops of lines and arcs.

use core::convert::Infallible;
use core::f64::consts::{PI, TAU};

use scx_num::certified::Verdict;
use scx_num::eft::two_sum;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;

use crate::cert::{IP, Iv, greater};
use crate::segment::Segment;

/// What one piece of a general curve costs [`winding_paid`], in a line's turns about the point.
const PIECE_WORK: u64 = 4;

/// The number of times the closed loop winds about `p` counter-clockwise, for a point more
/// than the resolution from every segment; `None` when it is not decided.
///
/// The angle swept as seen from `p`, summed: a line sweeps the signed angle between its
/// ends, `atan2(cross, dot)`; an arc sweeps the same for its chord, plus a full turn (in
/// its sense) when `p` is in the circular segment between chord and arc. The chord's side
/// is read from the same float `cross` that `atan2` reads, so a point on the chord line
/// gets `pi` or `-pi` with the matching correction and the sum is the same either way.
/// Each term is within a few ulps of its angle for any `p` off the segment, so the sum is
/// rounded to the nearest whole turn when within a quarter turn of it.
#[must_use]
pub fn winding(segments: &[Segment], p: Point2) -> Option<i64> {
    match winding_paid(segments, p, |_| Ok::<(), Infallible>(())) {
        Ok(turns) => turns,
    }
}

/// [`winding`] for a caller that meters its work: `pay` is asked before each segment, with 1 for
/// a line, an arc or a circle and 4 for every piece a general curve is cut into, and its error
/// ends the walk.
///
/// # Errors
///
/// The first one `pay` returns.
pub fn winding_paid<E>(
    segments: &[Segment],
    p: Point2,
    mut pay: impl FnMut(u64) -> Result<(), E>,
) -> Result<Option<i64>, E> {
    let mut sum = 0.0;
    let mut comp = 0.0;
    for seg in segments {
        if seg.is_general() {
            let Some(term) = crate::general::swept(seg, p, || pay(PIECE_WORK))? else {
                return Ok(None);
            };
            let (s, e) = two_sum(sum, term);
            sum = s;
            comp += e;
            continue;
        }
        pay(1)?;
        if let Segment::Circle {
            centre,
            radius,
            sense,
            ..
        } = *seg
        {
            // A whole turn in its sense about a point inside it, none about one outside.
            let r2 = Iv::exact(radius).sq();
            match greater(r2, IP::exact(p).sub(IP::exact(centre)).norm2()) {
                Verdict::Yes => {
                    let (s, e) = two_sum(sum, sense.sign() * TAU);
                    sum = s;
                    comp += e;
                }
                Verdict::No => {}
                Verdict::Undecided => return Ok(None),
            }
            continue;
        }
        let a = seg.start() - p;
        let b = seg.end() - p;
        let cross = a.x * b.y - a.y * b.x;
        let dot = a.x * b.x + a.y * b.y;
        let mut term = fmath::atan2(cross, dot);
        if let Segment::Arc {
            centre,
            start,
            end,
            sense,
        } = *seg
        {
            // A counter-clockwise arc bulges right of its chord, a clockwise one left.
            let arc_side = match sense {
                Sense::Forward => cross.is_sign_negative(),
                Sense::Reversed => !cross.is_sign_negative(),
            };
            if arc_side {
                let ic = IP::exact(centre);
                let r2 = IP::exact(start)
                    .sub(ic)
                    .norm2()
                    .hull(IP::exact(end).sub(ic).norm2());
                match greater(r2, IP::exact(p).sub(ic).norm2()) {
                    Verdict::Yes => term += sense.sign() * TAU,
                    Verdict::No => {}
                    Verdict::Undecided => return Ok(None),
                }
            }
        }
        let (s, e) = two_sum(sum, term);
        sum = s;
        comp += e;
    }
    let turns = (sum + comp) / TAU;
    let k = turns.round();
    Ok(((turns - k).abs() < 0.25).then_some(k as i64))
}

/// The signed area the loop encloses, positive counter-clockwise: the shoelace sum of the
/// chords about the loop's first vertex plus, per arc, the signed circular segment
/// `r^2 (t - sin t) / 2` of its swept angle `t`, and for a whole circle `pi r^2` in its
/// sense; with a bound on the rounding of the sum. The loop need not be simple: a part it goes
/// round twice counts twice.
#[must_use]
pub fn signed_area(segments: &[Segment]) -> (f64, f64) {
    let Some(o) = segments.first().map(Segment::start) else {
        return (0.0, 0.0);
    };
    let mut sum = 0.0;
    let mut comp = 0.0;
    let mut mag = 0.0;
    for seg in segments {
        if let Segment::Circle { radius, sense, .. } = *seg {
            // Alone in its loop (checked first), so no chord term: the disc in its sense.
            let disc = PI * radius * radius;
            let (s, e) = two_sum(sum, sense.sign() * disc);
            sum = s;
            comp += e;
            mag += disc;
            continue;
        }
        if seg.is_general() {
            let (term, m) = crate::general::area_term(seg, o);
            let (s, e) = two_sum(sum, term);
            sum = s;
            comp += e;
            mag += m;
            continue;
        }
        let a = seg.start() - o;
        let b = seg.end() - o;
        let mut term = 0.5 * (a.x * b.y - a.y * b.x);
        mag += 0.5 * (a.x * b.y).abs() + 0.5 * (a.y * b.x).abs();
        if let Segment::Arc {
            centre,
            start,
            end,
            sense,
        } = *seg
        {
            let (u, w) = (start - centre, end - centre);
            let t = arc_sweep(centre, start, end, sense);
            let r2 = 0.5 * (u.length_squared() + w.length_squared());
            let seg_area = 0.5 * r2 * t_minus_sin(t);
            term += seg_area;
            // The swept angle is within a few ulps absolute (atan2 of rounded vectors), so
            // the segment moves by `r^2 (1 - cos t) / 2` per unit of its error; `t - sin t`
            // itself rounds by ulps of `t` off the series.
            let slope = 4.0 * r2 * (1.0 - fmath::cos(t));
            let direct = if t.abs() < 1e-2 { 0.0 } else { r2 * t.abs() };
            mag += seg_area.abs() + slope + direct;
        }
        let (s, e) = two_sum(sum, term);
        sum = s;
        comp += e;
    }
    // Each term carries a few ulps of its parts; 16 per segment is generous.
    let bound = 16.0 * f64::EPSILON * mag;
    (sum + comp, bound)
}

/// The signed angle an arc about `centre` from `start` to `end` sweeps in its sense: in
/// (0, 2 pi] forward, [-2 pi, 0) reversed.
pub(crate) fn arc_sweep(centre: Point2, start: Point2, end: Point2, sense: Sense) -> f64 {
    let (u, w) = (start - centre, end - centre);
    let t0 = fmath::atan2(u.x * w.y - u.y * w.x, u.x * w.x + u.y * w.y);
    match sense {
        Sense::Forward if t0 <= 0.0 => t0 + TAU,
        Sense::Reversed if t0 >= 0.0 => t0 - TAU,
        _ => t0,
    }
}

/// `t - sin t`, by its series where the difference cancels.
fn t_minus_sin(t: f64) -> f64 {
    if t.abs() < 1e-2 {
        let t2 = t * t;
        t * t2 / 6.0 * (1.0 - t2 / 20.0 * (1.0 - t2 / 42.0 * (1.0 - t2 / 72.0)))
    } else {
        t - fmath::sin(t)
    }
}

/// Whether the closed loop `segments` turns counter-clockwise (`true`) or clockwise
/// (`false`): its signed area, with the bound on its rounding, proved positive or negative;
/// `None` where the bound does not decide it.
#[must_use]
pub fn orientation(segments: &[Segment]) -> Option<bool> {
    let (a, bound) = signed_area(segments);
    let iv = Iv(scx_num::interval::Ivl::new(a - bound, a + bound));
    match (iv.pos(), iv.neg_sign()) {
        (Verdict::Yes, _) => Some(true),
        (_, Verdict::Yes) => Some(false),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A square whose top is a cubic: each side is paid for, the curve by its pieces, and a
    /// refusal to pay ends the walk where it is given.
    #[test]
    fn the_walk_is_paid_side_by_side_and_piece_by_piece() {
        let at = |x: f64, y: f64| Point2::new(x, y);
        let shape = [
            Segment::line(at(0.0, 0.0), at(4.0, 0.0)),
            Segment::line(at(4.0, 0.0), at(4.0, 4.0)),
            Segment::Cubic {
                start: at(4.0, 4.0),
                c1: at(3.0, 5.0),
                c2: at(1.0, 5.0),
                end: at(0.0, 4.0),
            },
            Segment::line(at(0.0, 4.0), at(0.0, 0.0)),
        ];
        let paid = |p: Point2, most: u64| {
            let mut work = 0;
            let got = winding_paid(&shape, p, |n| {
                work += n;
                if work > most { Err(work) } else { Ok(()) }
            });
            (got, work)
        };
        // off the curve's box one piece; in it, more
        assert_eq!(paid(at(2.0, 2.0), u64::MAX), (Ok(Some(1)), 3 + PIECE_WORK));
        assert_eq!(paid(at(5.0, 2.0), u64::MAX), (Ok(Some(0)), 3 + PIECE_WORK));
        let (inside, work) = paid(at(2.0, 4.7), u64::MAX);
        assert_eq!(inside, Ok(winding(&shape, at(2.0, 4.7))));
        assert!(work >= 3 + 3 * PIECE_WORK, "{work}");
        assert_eq!(paid(at(2.0, 2.0), 1), (Err(2), 2));
        assert_eq!(paid(at(2.0, 4.7), work - 2), (Err(work - 1), work - 1));
    }
}
