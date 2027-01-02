// Written for solidcorex. Apache-2.0.
//! An edge that leaves the face it lies on over a rim and runs on, within coincidence, along the
//! face beyond the rim to a touch of it (PF8744): a longer boss's seam on the shorter one's wall,
//! over a curvature-continuous foot. The foot leaves the wall so slowly that the touch the
//! edge-face test finds is a point inside the foot, 0.025 past the rim, and nothing names the
//! crossing of the rim itself. The crossing is named only where three things hold:
//! - the touch is the edge's next place past the span ([`Places::touch_past`]);
//! - the edge stays within coincidence of the face's surface up to it ([`runs_on`]);
//! - it stays inside the face's trim up to it, but for a start of a few reaches ([`stays_in`]). That nothing is recorded on the way is
//!   no proof of this: stage 2 is still making such contacts when these are read.

use std::collections::BTreeMap;

use scx_brep::{Edge, EdgeId, EdgeShape, Face, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::interval::{Ivl, round_down, round_up};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::contact::{Contact, On, Scanned, Span};
use crate::error::BooleanError;
use crate::geom::{Operands, Side, recorded};
use crate::returning::rims_clear;

/// The entries read between two looks at the stop.
const BLOCK: usize = 64;

/// A span of an edge: the face, the parameters, and whether only sampled ([`Span::ranged`]).
pub(crate) type Lain = (FaceId, Extent1d, bool);

/// The contacts and spans of stage 2 by the edge they are of: read once, for the ends of spans that
/// need them.
#[derive(Debug, Default)]
pub(crate) struct Places {
    /// Each edge's contacts inside it: the parameter, and the contact's place among stage 2's,
    /// in rising order.
    contacts: BTreeMap<(Side, EdgeId), Vec<(f64, usize)>>,
    /// Each edge's spans.
    spans: BTreeMap<(Side, EdgeId), Vec<Lain>>,
}

impl Places {
    /// Those of stage 2's `contacts` and `spans`.
    ///
    /// # Errors
    ///
    /// [`BooleanError`] where the reading exhausts `budget` or `stop` is set.
    // perf: one pass over the contacts and spans, charged as [`Scanned`], and a sort of each edge's
    // contacts; the stop is read every 64 entries.
    pub(crate) fn of<'f>(
        contacts: impl IntoIterator<Item = &'f Contact>,
        spans: impl IntoIterator<Item = &'f Span>,
        scanned: &mut Scanned,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, BooleanError> {
        let mut out = Self::default();
        for (k, c) in contacts.into_iter().enumerate() {
            if k % BLOCK == 0 {
                stop.check()?;
            }
            scanned.pass(1, budget)?;
            for (side, m) in [Side::A, Side::B].into_iter().zip(c.members) {
                if let On::Edge { edge, t } = m.on {
                    let own = out.contacts.entry((side, edge)).or_default();
                    own.push((t, k));
                }
            }
        }
        for (k, s) in spans.into_iter().enumerate() {
            if k % BLOCK == 0 {
                stop.check()?;
            }
            scanned.pass(1, budget)?;
            let own = out.spans.entry((s.side, s.edge)).or_default();
            own.push((s.face, s.t, s.ranged));
        }
        for places in out.contacts.values_mut() {
            stop.check()?;
            // the sort's comparisons, no more than the entries times the bits of their number
            let bits = places.len().bit_width();
            scanned.pass(places.len().saturating_mul(bits as usize), budget)?;
            places.sort_by(|x, y| x.0.total_cmp(&y.0));
        }
        Ok(out)
    }

    /// Whether `side`'s edge along `curve` lies on `face` at its parameter `t`: a span not only
    /// sampled holds it, or ends within `reach` of its point `at`.
    pub(crate) fn lies(
        &self,
        (side, edge, face): (Side, EdgeId, FaceId),
        (curve, t, at): (&Curve, f64, Point3),
        reach: f64,
        scanned: &mut Scanned,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BooleanError> {
        let own = self.spans.get(&(side, edge));
        for block in own.map_or(&[][..], Vec::as_slice).chunks(BLOCK) {
            stop.check()?;
            scanned.pass(block.len(), budget)?;
            if block.iter().any(|&(on, x, ranged)| {
                let near = |x: f64| curve.point(x).distance(at) <= reach;
                on == face
                    && !ranged
                    && ((x.min() <= t && t <= x.max()) || near(x.min()) || near(x.max()))
            }) {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// The faces `side`'s edge is recorded to lie on somewhere, and the contacts inside it, by their
    /// place among stage 2's.
    pub(crate) fn of_edge(&self, on: (Side, EdgeId)) -> (&[Lain], &[(f64, usize)]) {
        let spans = self.spans.get(&on).map_or(&[][..], Vec::as_slice);
        (spans, self.contacts.get(&on).map_or(&[][..], Vec::as_slice))
    }

    /// The touch the edge of `s`, along `curve` over `interval`, comes to on `face` past the end of `s`
    /// at `end`: its next place on the way out of the span, whatever it is of, where that is a touch
    /// inside `face`. Its parameter, and its place in `contacts`.
    ///
    /// None where
    /// - the span or the way is not inside `interval`: a span may be read whole periods from it
    ///   ([`Span::t`]), and the way must pass no end of the edge, a closed edge's vertex too;
    /// - the place after the touch is not proved farther than `reach` from it: which of them the edge
    ///   comes to first, and on which face, is not told;
    /// - a span of the edge, on any face, sampled or not, runs along part of the way: its ends are
    ///   places too, and need not be contacts.
    #[expect(clippy::too_many_arguments, reason = "one end of one span")]
    pub(crate) fn touch_past(
        &self,
        contacts: &[Contact],
        s: &Span,
        (curve, interval): (&Curve, Extent1d),
        end: f64,
        face: FaceId,
        reach: f64,
        scanned: &mut Scanned,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(f64, usize)>, BooleanError> {
        let (first, last) = (s.t.min(), s.t.max());
        if first < interval.min() || interval.max() < last || first >= last {
            return Ok(None);
        }
        let places = self.contacts.get(&(s.side, s.edge));
        let places = places.map_or(&[][..], Vec::as_slice);
        // the places are in rising order: the next one out is a neighbour of `end` there, and a tie its
        // own neighbour. No distance orders them, as two may round to one far from zero.
        let (next, after) = if end == last {
            let past = places.partition_point(|x| x.0 <= end);
            (Some(past), past.checked_add(1))
        } else if end == first {
            let next = places.partition_point(|x| x.0 < end).checked_sub(1);
            (next, next.and_then(|k| k.checked_sub(1)))
        } else {
            return Ok(None);
        };
        let place = |k: Option<usize>| k.and_then(|k| places.get(k)).copied();
        let Some((t, k)) = place(next) else {
            return Ok(None);
        };
        let at = |t: f64| curve.point_over(Ivl::from(t));
        let apart = |o: (f64, usize)| length(minus(at(o.0), at(t))).lo > reach;
        if !place(after).is_none_or(apart) {
            return Ok(None);
        }
        let Some(c) = contacts.get(k) else {
            return Ok(None);
        };
        let theirs = match s.side {
            Side::A => c.members[1].on,
            Side::B => c.members[0].on,
        };
        let touches = c.tangent && matches!(theirs, On::Face { face: f, .. } if f == face);
        if !(touches && interval.min() <= t && t <= interval.max()) {
            return Ok(None);
        }
        let Some(way) = Extent1d::new(end.min(t), end.max(t)) else {
            return Ok(None);
        };
        // the span itself, and one that starts or ends with the way, may reach in by the reach
        let along = slope(curve, cells(curve, [way.min(), way.max()]), budget, stop)?;
        let slack = along.map_or(f64::NAN, |d| round_down(reach / length(d).hi));
        if !slack.is_finite() {
            return Ok(None);
        }
        let own = self.spans.get(&(s.side, s.edge));
        for block in own.map_or(&[][..], Vec::as_slice).chunks(BLOCK) {
            stop.check()?;
            scanned.pass(block.len(), budget)?;
            if block.iter().any(|x| overlap(curve, x.1, way, slack)) {
                return Ok(None);
            }
        }
        Ok(Some((t, k)))
    }
}

/// Whether `span`, or a turn of it on a periodic curve, may hold more than `slack` of `way`, or lie in it
/// whole. The span is read by its two ends as they are stored; a turn of it by an enclosure of each, so
/// far from zero, where that is wide, the answer is yes.
fn overlap(curve: &Curve, span: Extent1d, way: Extent1d, slack: f64) -> bool {
    let holds = |lo: Ivl, hi: Ivl| {
        let common = Ivl::from(hi.hi.min(way.max())) - Ivl::from(lo.lo.max(way.min()));
        common.hi > slack || (way.min() < lo.hi && hi.lo < way.max())
    };
    if holds(Ivl::from(span.min()), Ivl::from(span.max())) {
        return true;
    }
    let Some(period) = curve.domain().period() else {
        return false;
    };
    // the turns that can reach the way, and one more on either side for the divisions' rounding
    let first = ((way.min() - span.max()) / period).floor() - 1.0;
    let last = ((way.max() - span.min()) / period).ceil() + 1.0;
    // a span is no longer than about one period, and to 2^50 a quotient is within one of its own
    if !(last - first <= 8.0 && first.abs().max(last.abs()) <= 1_125_899_906_842_624.0) {
        return true;
    }
    // the period is a double itself, within half a step of the curve's own
    let period = Ivl::new(period.next_down(), period.next_up());
    (0..=8)
        .map(|k| first + f64::from(k))
        .take_while(|n| *n <= last)
        .filter(|n| *n != 0.0)
        .any(|n| {
            let turn = period * Ivl::from(n);
            holds(Ivl::from(span.min()) + turn, Ivl::from(span.max()) + turn)
        })
}

/// `over` of `curve` in pieces, each with the price of its derivative's enclosure: a NURBS curve is cut
/// at its knots, so many spans a piece as make 256 products of its order, one at least; any other curve
/// is one piece, at a unit.
fn cells(curve: &Curve, [lo, hi]: [f64; 2]) -> impl Iterator<Item = ([f64; 2], u64)> + '_ {
    let (knots, own) = match curve {
        Curve::Nurbs(n) => (n.knots(), (n.degree() + 1).saturating_mul(n.degree() + 1)),
        _ => (&[][..], 1),
    };
    let spans = (256 / own).max(1);
    let mut at = lo;
    std::iter::from_fn(move || {
        let more = at < hi;
        if !more {
            return None;
        }
        // the first knot past `at`, so a cut is always beyond it
        let next = knots.partition_point(|k| *k <= at);
        let to = knots.get(next + spans - 1).map_or(hi, |k| k.min(hi));
        let from = std::mem::replace(&mut at, to);
        Some((
            [from, to],
            if knots.is_empty() {
                1
            } else {
                spans.saturating_mul(own).div_ceil(64) as u64
            },
        ))
    })
}

/// An enclosure of `curve`'s first derivative over `cells`, each paid for and the stop read before it is.
/// `None` for no cell.
///
/// # Errors
///
/// [`BooleanError::Cancelled`] and [`BooleanError::Exhausted`].
fn slope(
    curve: &Curve,
    cells: impl Iterator<Item = ([f64; 2], u64)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3<Ivl>>, BooleanError> {
    let mut all: Option<Vec3<Ivl>> = None;
    for ([a, b], price) in cells {
        stop.check()?;
        budget.charge(price)?;
        let [d] = curve.enclose_jet_over(a, b).d;
        all = Some(all.map_or(d, |x| {
            Vec3::new(x.x.hull(d.x), x.y.hull(d.y), x.z.hull(d.z))
        }));
    }
    Ok(all)
}

/// Whether `curve` is proved within `reach` of `surface` all the way from its parameter `end` to `t`.
/// A search that ends without an answer is no proof.
///
/// # Errors
///
/// [`BooleanError::Cancelled`] and [`BooleanError::Exhausted`].
pub(crate) fn runs_on(
    curve: &Curve,
    [end, t]: [f64; 2],
    surface: &Surface,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let Some(way) = Extent1d::new(end.min(t), end.max(t)) else {
        return Ok(false);
    };
    crate::returning::proved(curve, way, surface, reach, budget, stop)
}

/// Whether `curve` over `[lo, hi]` is proved farther than `within` from `p`: each of its [`cells`] has a box
/// that is, or is halved until each half has. A place that isn't proved farther ends it, and so does a box
/// that is not and is less than a 1024th of `within` wide: no proof.
///
/// Nothing is read beyond the cell asked, which is paid for and the stop read before: no index of the
/// curve and no bound over the whole range, as [`scx_surface::point_curve_gap`] makes before it asks for
/// a unit.
///
/// # Errors
///
/// [`BooleanError::Cancelled`] and [`BooleanError::Exhausted`].
// perf: one box a cell where the curve is far, and about twice the halvings for each place it comes near.
pub(crate) fn apart(
    p: Point3,
    curve: &Curve,
    [lo, hi]: [f64; 2],
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let ranged = lo < hi;
    if !ranged {
        return Ok(false);
    }
    let from = |x: Point3<Ivl>| length(minus(x, point(p))).lo;
    let mut halves = Vec::new();
    for cell in cells(curve, [lo, hi]) {
        halves.push(cell);
        while let Some(([a, b], price)) = halves.pop() {
            stop.check()?;
            budget.charge(price)?;
            let held = curve.enclose_over(a, b);
            if from(held) > within {
                continue;
            }
            let wide = [held.x, held.y, held.z]
                .into_iter()
                .fold(0.0_f64, |w, x| w.max(x.hi - x.lo));
            let mid = a + 0.5 * (b - a);
            let halved = wide > within / 1024.0 && a < mid && mid < b;
            if !(halved && from(curve.point_over(Ivl::from(mid))) > within) {
                return Ok(false);
            }
            halves.extend([([mid, b], price), ([a, mid], price)]);
        }
    }
    Ok(true)
}

/// Whether an edge along `curve` is proved to stay inside the trim of `face` from the touch inside it at
/// its parameter `t` back to `end`, its point `p` within `reach` of `foot`, the place of the face's
/// boundary edge `g` at `t2`. The way itself is within `within` of the face's surface ([`runs_on`]).
///
/// The edge's foot on the face starts inside it, at the touch, and goes out only over a boundary edge.
/// It meets none but at `end`:
/// - The ball about `p` that holds the way, wider by the coincidence, holds no other boundary edge of
///   the face, seams aside, and no vertex but that of a closed `g` ([`rims_clear`]). So a window cut
///   around the way, or beside it, is no way on.
/// - It holds of `g` only the piece about `t2`, on both sides of the vertex of a closed `g` (a seam of
///   the face beside the way): the rest is proved clear of it.
/// - From `p` the edge goes by a chord along a mean `d` of its derivatives, and from `foot` the piece of
///   `g` by one along a mean `e` of its own. Every such pair is proved 30 degrees or more apart. So a
///   point of the edge that has gone the distance `x` from `p` is `x / 2 - reach` or more from the
///   piece. Its foot on the face is on `g` only where that is no more than `within`, so not farther than
///   `2 (reach + within)` from `p`, and the gap between the ends of a closed `g` twice more where the
///   piece goes on over its vertex. The touch must be farther.
///
/// **The start is allowed for, not proved:** over that first distance from `p` the edge's foot may be on
/// `g` or past it, as the crossing itself is only known to the reach. From there to the touch it is inside
/// the trim.
///
/// Doubt is no proof.
///
/// # Errors
///
/// [`BooleanError::Cancelled`] and [`BooleanError::Exhausted`].
// perf: one pass over the face's boundary edges with two distances each, and the boxes of these
// edges and of `g` halved where one comes near. Boxes and derivatives are read in priced cells.
#[expect(clippy::too_many_arguments, reason = "one place of one edge")]
pub(crate) fn stays_in(
    ops: Operands<'_>,
    (side, face): (Side, Face<'_>),
    (curve, [end, t]): (&Curve, [f64; 2]),
    (g, t2, foot): (Edge<'_>, f64, Point3),
    [reach, within]: [f64; 2],
    scanned: &mut Scanned,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let about = about_rim(
        ops,
        (side, face),
        (curve, [end, t]),
        (g, t2),
        [reach, within],
        scanned,
        budget,
        stop,
    )?;
    let Some(About { d, e, near }) = about else {
        return Ok(false);
    };
    let p = curve.point(end);

    let apart = (square(cross(d, e)) * Ivl::from(4.0)).lo;
    let turned = apart >= (square(d) * square(e)).hi;
    // `foot` is the caller's, within `reach` of `p`; asked again, as the bound rests on it
    let starts = chord(foot, p).hi <= round_up(reach);
    let past = chord(curve.point(t), p).lo > round_up(2.0 * near);
    Ok(turned && starts && past)
}

/// The way of an edge from a crossing of a face's rim to a touch inside the face, where that rim alone
/// bounds the face about it ([`about_rim`]).
pub(crate) struct About {
    /// The edge's derivative over the way.
    d: Vec3<Ivl>,
    /// The rim's, over its piece about the crossing.
    e: Vec3<Ivl>,
    /// How far from the edge a point of the rim is that is the edge's foot on the face, and what the
    /// ends of a closed rim stand apart there.
    near: f64,
}

impl About {
    /// Whether the edge and the rim's piece are proved at an angle: they cross once, and the rim parts
    /// the ball about the way in two, one of them the face's.
    pub(crate) fn crosses(&self) -> bool {
        square(cross(self.d, self.e)).lo > 0.0
    }
}

/// What bounds `face` about the way of an edge along `curve` from its parameter `end`, by the boundary
/// edge `g` at `t2`, to `t`: the ball about the point at `end` that holds the way, wider by the
/// coincidence, holds no other boundary edge of the face, seams aside, and no vertex but that of a closed
/// `g`, and of `g` only the piece about `t2`. `None` where that is not proved.
///
/// # Errors
///
/// [`BooleanError::Cancelled`] and [`BooleanError::Exhausted`].
#[expect(clippy::too_many_arguments, reason = "one place of one edge")]
pub(crate) fn about_rim(
    ops: Operands<'_>,
    (side, face): (Side, Face<'_>),
    (curve, [end, t]): (&Curve, [f64; 2]),
    (g, t2): (Edge<'_>, f64),
    [reach, within]: [f64; 2],
    scanned: &mut Scanned,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<About>, BooleanError> {
    let EdgeShape::Curve {
        curve: rim,
        interval,
    } = g.shape()
    else {
        return Ok(None);
    };
    let Some(way) = Extent1d::new(end.min(t), end.max(t)) else {
        return Ok(None);
    };
    scanned.pass(g.fins().len(), budget)?;
    if g.fins().filter(|f| f.face == face.id()).count() != 1 {
        return Ok(None);
    }
    let p = curve.point(end);
    let near = round_up(reach + within);
    let cut = cells(curve, [way.min(), way.max()]);
    let Some(d) = slope(curve, cut, budget, stop)? else {
        return Ok(None);
    };
    let long = (length(d) * (Ivl::from(way.max()) - Ivl::from(way.min()))).hi;
    let ball = round_up(long + near);
    if !ball.is_finite() {
        return Ok(None);
    }
    if !rims_clear(
        ops,
        (side, face),
        Some(g.id()),
        (p, ball),
        scanned,
        budget,
        stop,
    )? {
        return Ok(None);
    }

    // of `g`: an open one's vertices, then all but the pieces about `t2`
    let clear = round_up(ball + recorded(g.accuracy()).map_or(0.0, |a| a.length().mm()));
    let [v0, v1] = g.ends();
    let closed = v0 == v1;
    for v in [v0, v1] {
        let Some(v) = ops.of(side).vertex(v) else {
            return Ok(None);
        };
        let own = recorded(v.accuracy()).map_or(0.0, |a| a.length().mm());
        let aside = chord(v.point(), p).lo > round_up(ball + own);
        // a closed edge goes on over its vertex, which is a place of it where its record is no wider
        if !(aside || closed && own <= near) {
            return Ok(None);
        }
    }
    let (lo, hi) = (interval.min(), interval.max());
    let Some(whole) = slope(rim, cells(rim, [lo, hi]), budget, stop)? else {
        return Ok(None);
    };
    let half = 2.0 * (clear + near) / length(whole).hi;
    let (from, to) = (t2 - half, t2 + half);
    let mut pieces = vec![[from.max(lo), to.min(hi)]];
    let mut rest = vec![[lo, from], [to, hi]];
    // what the two ends of a closed edge stand apart, where a piece goes on over its vertex
    let mut jump = 0.0;
    if closed && (from < lo || hi < to) {
        if to - from >= hi - lo {
            return Ok(None);
        }
        jump = chord(rim.point(lo), rim.point(hi)).hi;
        let (piece, open) = if from < lo {
            ([hi - (lo - from), hi], [to, hi - (lo - from)])
        } else {
            ([lo, lo + (to - hi)], [lo + (to - hi), from])
        };
        pieces.push(piece);
        rest = vec![open];
    }
    for [a, b] in rest {
        let Some(rest) = Extent1d::new(a, b).filter(|r| r.min() < r.max()) else {
            continue;
        };
        if !apart(p, rim, [rest.min(), rest.max()], clear, budget, stop)? {
            return Ok(None);
        }
    }
    if pieces.iter().any(|[a, b]| a >= b) {
        return Ok(None);
    }
    let about = pieces.into_iter().flat_map(|x| cells(rim, x));
    let Some(e) = slope(rim, about, budget, stop)? else {
        return Ok(None);
    };
    let near = round_up(near + jump);
    Ok(Some(About { d, e, near }))
}

/// The distance between two points.
fn chord(a: Point3, b: Point3) -> Ivl {
    length(minus(point(a), point(b)))
}

fn point(p: Point3) -> Point3<Ivl> {
    Point3::new(Ivl::from(p.x), Ivl::from(p.y), Ivl::from(p.z))
}

fn minus(a: Point3<Ivl>, b: Point3<Ivl>) -> Vec3<Ivl> {
    Vec3::new(a.x - b.x, a.y - b.y, a.z - b.z)
}

fn cross(d: Vec3<Ivl>, e: Vec3<Ivl>) -> Vec3<Ivl> {
    Vec3::new(
        d.y * e.z - d.z * e.y,
        d.z * e.x - d.x * e.z,
        d.x * e.y - d.y * e.x,
    )
}

pub(crate) fn square(v: Vec3<Ivl>) -> Ivl {
    v.x.square() + v.y.square() + v.z.square()
}

pub(crate) fn length(v: Vec3<Ivl>) -> Ivl {
    square(v).sqrt()
}

#[cfg(test)]
#[path = "past_rim_tests.rs"]
mod tests;
