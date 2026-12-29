// Written for solidcorex. Apache-2.0.
//! Whether one loop of a face stays clear of another in the face's uv, all along both.
//!
//! One point of an opening says which piece of a face the opening is in only where the whole
//! opening keeps off every piece's boundary: a loop that touches the boundary, or runs over it, has
//! points on both sides, and which of them is read is where its record happens to start. So the two
//! loops' curves are enclosed in boxes, halved while two boxes meet, until no two do. On a closed
//! direction the two may be drawn whole turns apart, and every turn that brings them near is read.

use core::ops::RangeInclusive;

use scx_brep::{LoopRecord, UseGeom};
use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_surface::Surface;

use super::{InsertError, spend};

/// Halvings of a curve's part, or of two parts together, before the two are taken to touch.
const DEEPEST: u32 = 96;
/// Pairs of boxes read for one opening against one loop, on every turn and at every halving, before the
/// two are not told apart. No more turns than this are tried either.
// perf: two lines side by side take about their length over the gap between them
const MOST_PAIRS: u32 = 1 << 18;
/// The most parts one curve is cut in to have a finite box each: a chart's inverse has none over a
/// part whose box in space meets the surface's axis.
const MOST_PARTS: usize = 1024;

/// A box in uv.
type Cell = [Ivl; 2];
/// Where a use starts or ends, enclosed ([`scx_brep::PaidRegion::use_ends`]).
type End = Point2<Ivl>;

/// What a part of a loop runs along.
#[derive(Debug, Clone, Copy)]
enum Along<'a> {
    Curve(&'a Curve2),
    /// The step from where one use ends to where the next starts, over `[0, 1]`, both enclosed.
    Step(End, End),
}

/// A part of a loop: the curve over `[a, b]`, in its box.
#[derive(Debug, Clone, Copy)]
struct Part<'a> {
    along: Along<'a>,
    over: [f64; 2],
    cell: Cell,
}

/// Charges `n` units at once, the stop polled first.
pub(super) fn pay(budget: &mut Budget, stop: &Stop, n: u64) -> Result<(), InsertError> {
    stop.check().map_err(|_| InsertError::Stopped)?;
    Ok(budget.charge(n)?)
}

/// The spans of a spline `[a, b]` reaches, one for any other curve: what one box of it reads.
fn spans(curve: &Curve2, a: f64, b: f64) -> u64 {
    match curve {
        Curve2::Nurbs(n) => {
            let knots = n.knots();
            let past = knots.partition_point(|&k| k <= a);
            1 + knots.partition_point(|&k| k < b).saturating_sub(past) as u64
        }
        Curve2::OnChart(c) => c.spans_over(a, b) as u64,
        _ => 1,
    }
}

impl<'a> Part<'a> {
    /// The part over `[a, b]`; its box may not be finite.
    fn new(
        along: Along<'a>,
        [a, b]: [f64; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, InsertError> {
        let cell = match along {
            Along::Curve(c) => {
                pay(budget, stop, spans(c, a, b))?;
                let p = c.enclose_over(a, b);
                [p.x, p.y]
            }
            Along::Step(p, q) => {
                spend(budget, stop)?;
                // straight, so between where it is at `a` and at `b`, wherever in their boxes it runs
                let at = |p: Ivl, q: Ivl, t: f64| {
                    let t = Ivl::from(t);
                    p * (Ivl::from(1.0) - t) + q * t
                };
                [(p.x, q.x), (p.y, q.y)].map(|(p, q)| at(p, q, a).hull(at(p, q, b)))
            }
        };
        Ok(Self {
            along,
            over: [a, b],
            cell,
        })
    }

    /// The hull of its box and `of`.
    fn with(&self, of: Option<Cell>) -> Cell {
        of.map_or(self.cell, |h| {
            [self.cell[0].hull(h[0]), self.cell[1].hull(h[1])]
        })
    }

    fn is_finite(&self) -> bool {
        self.cell.iter().all(|x| x.is_finite())
    }

    fn width(&self) -> f64 {
        self.cell.iter().map(|x| x.hi - x.lo).fold(0.0, f64::max)
    }

    /// Its two halves; `None` where its parameters are next to each other.
    fn halves(&self, budget: &mut Budget, stop: &Stop) -> Result<Option<[Self; 2]>, InsertError> {
        let [a, b] = self.over;
        let m = 0.5 * (a + b);
        if !(a < m && m < b) {
            return Ok(None);
        }
        Ok(Some([
            Self::new(self.along, [a, m], budget, stop)?,
            Self::new(self.along, [m, b], budget, stop)?,
        ]))
    }
}

/// A loop as parts with finite boxes: `edges` those along its edges, `seams` those along an edge it
/// runs on both sides of, which is no end of the region: past it the region goes on.
#[derive(Debug, Default)]
pub(super) struct Outline<'a> {
    edges: Vec<Part<'a>>,
    seams: Vec<Part<'a>>,
    /// The box of them all; `None` with none.
    hull: Option<Cell>,
}

impl<'a> Outline<'a> {
    /// The outline of `lp`, whose uses start and end in `ends`; `None` where a use has no finite boxes,
    /// or `ends` are not its own.
    ///
    /// # Errors
    ///
    /// [`InsertError::Exhausted`] and [`InsertError::Stopped`]: every box pays for the spans it
    /// reads before it is made.
    pub(super) fn of(
        lp: &'a LoopRecord,
        ends: &[(End, End)],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, InsertError> {
        if ends.len() != lp.uses.len() {
            return Ok(None);
        }
        let mut out = Self::default();
        let mut ids = Vec::with_capacity(lp.uses.len());
        for u in &lp.uses {
            spend(budget, stop)?;
            ids.push(u.edge);
        }
        ids.sort_unstable();
        let next = ends.iter().cycle().skip(1);
        for (u, (&(_, end), &(start, _))) in lp.uses.iter().zip(ends.iter().zip(next)) {
            let first = ids.partition_point(|&e| e < u.edge);
            let twice = ids.get(first + 1) == Some(&u.edge);
            if let UseGeom::Pcurve { curve, interval } = &u.geom {
                let whole = [interval.min(), interval.max()];
                let held = if twice {
                    &mut out.seams
                } else {
                    &mut out.edges
                };
                let mut left = vec![(Part::new(Along::Curve(curve), whole, budget, stop)?, 0)];
                let mut made = 0;
                while let Some((part, deep)) = left.pop() {
                    if part.is_finite() {
                        out.hull = Some(part.with(out.hull));
                        held.push(part);
                        made += 1;
                        continue;
                    }
                    if deep == DEEPEST || made + left.len() >= MOST_PARTS {
                        return Ok(None);
                    }
                    let Some([one, two]) = part.halves(budget, stop)? else {
                        return Ok(None);
                    };
                    left.extend([(two, deep + 1), (one, deep + 1)]);
                }
            }
            // nothing between them only where both are one number
            let one = |a: Ivl, b: Ivl| a.lo == a.hi && b.lo == b.hi && a.lo == b.lo;
            if !(one(end.x, start.x) && one(end.y, start.y)) {
                let step = Part::new(Along::Step(end, start), [0.0, 1.0], budget, stop)?;
                if !step.is_finite() {
                    return Ok(None);
                }
                out.hull = Some(step.with(out.hull));
                out.edges.push(step);
            }
        }
        Ok(Some(out))
    }

    /// Whether the loop, all of it, is proved clear of every end `of` has of its region, on each turn
    /// of `surface`. `false` where they touch, or it is not decided in [`MOST_PAIRS`].
    ///
    /// The answer does not depend on where either loop starts.
    ///
    /// # Errors
    ///
    /// [`InsertError::Exhausted`] and [`InsertError::Stopped`]: a unit for each pair of boxes, and
    /// each new box for the spans it reads.
    pub(super) fn is_clear_of(
        &self,
        of: &Self,
        surface: &Surface,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        let periods = periods(surface);
        let Some(hull) = self.hull else {
            return Ok(false);
        };
        let mut pairs = MOST_PAIRS;
        for theirs in &of.edges {
            spend(budget, stop)?;
            // perf: most edges of a face are nowhere near one opening
            match turns_near(&hull, &theirs.cell, periods) {
                Near::Never => continue,
                Near::Untold => return Ok(false),
                Near::On(..) => {}
            }
            for ours in self.edges.iter().chain(&self.seams) {
                spend(budget, stop)?;
                let (us, vs) = match turns_near(&ours.cell, &theirs.cell, periods) {
                    Near::Never => continue,
                    Near::Untold => return Ok(false),
                    Near::On(us, vs) => (us, vs),
                };
                for u in us {
                    for v in vs.clone() {
                        let by = [(u, periods[0]), (v, periods[1])]
                            .map(|(k, p)| Ivl::from(k as f64) * Ivl::from(p.unwrap_or(0.0)));
                        if !apart((*ours, by), *theirs, &mut pairs, budget, stop)? {
                            return Ok(false);
                        }
                    }
                }
            }
        }
        Ok(true)
    }
}

/// The surface's periods.
fn periods(surface: &Surface) -> [Option<f64>; 2] {
    let d = surface.domain();
    [d.u.period(), d.v.period()]
}

/// The whole turns, in each direction, one box may be moved by to meet another.
#[derive(Debug, Clone, PartialEq, Eq)]
enum Near {
    /// None in one direction: the two never meet.
    Never,
    /// These, and maybe not all of them.
    On(RangeInclusive<i64>, RangeInclusive<i64>),
    /// A number not finite, or so many turns or so far out that they are not told apart.
    Untold,
}

/// The whole turns `a` may be moved by to meet `b`. None is left out: the numbers of turns are
/// enclosed, not rounded, before the whole ones in them are taken.
fn turns_near(a: &Cell, b: &Cell, periods: [Option<f64>; 2]) -> Near {
    /// How far out whole numbers of turns are told apart.
    const FAR: f64 = 4_503_599_627_370_496.0;
    let one = |a: Ivl, b: Ivl, period: Option<f64>| -> Option<RangeInclusive<i64>> {
        let Some(p) = period else {
            let meet = a.lo <= b.hi && b.lo <= a.hi;
            return [a.lo, a.hi, b.lo, b.hi]
                .iter()
                .all(|x| x.is_finite())
                .then_some(0..=if meet { 0 } else { -1 });
        };
        let turns = |to: f64, from: f64| (Ivl::from(to) - Ivl::from(from)) / Ivl::from(p);
        let (lo, hi) = (turns(b.lo, a.hi).lo.ceil(), turns(b.hi, a.lo).hi.floor());
        (lo.abs() < FAR && hi.abs() < FAR).then_some(lo as i64..=hi as i64)
    };
    let [au, av] = *a;
    let [bu, bv] = *b;
    let (us, vs) = (one(au, bu, periods[0]), one(av, bv, periods[1]));
    // either direction alone keeps them apart
    if [&us, &vs]
        .iter()
        .any(|r| r.as_ref().is_some_and(RangeInclusive::is_empty))
    {
        return Near::Never;
    }
    let (Some(us), Some(vs)) = (us, vs) else {
        return Near::Untold;
    };
    let count = |r: &RangeInclusive<i64>| r.end().checked_sub(*r.start()).map(i64::unsigned_abs);
    match (count(&us), count(&vs)) {
        (Some(u), Some(v)) if u < u64::from(MOST_PAIRS) && v < u64::from(MOST_PAIRS) => {
            Near::On(us, vs)
        }
        _ => Near::Untold,
    }
}

/// Whether two boxes in the uv of `surface` are proved to have no place in common, whatever whole turns
/// either is drawn away.
pub(crate) fn boxes_apart(a: Extent2d, b: Extent2d, surface: &Surface) -> bool {
    let [a, b] =
        [a, b].map(|b| [b.x_interval(), b.y_interval()].map(|e| Ivl::new(e.min(), e.max())));
    turns_near(&a, &b, periods(surface)) == Near::Never
}

/// Whether `a`, moved `by`, is proved clear of `b`.
fn apart<'a>(
    (a, by): (Part<'a>, Cell),
    b: Part<'a>,
    pairs: &mut u32,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let mut left = vec![(a, b, 0_u32)];
    while let Some((a, b, deep)) = left.pop() {
        spend(budget, stop)?;
        let clear = (a.cell.iter().zip(&by).zip(&b.cell)).any(|((a, by), b)| {
            let a = *a + *by;
            a.hi < b.lo || b.hi < a.lo
        });
        if *pairs == 0 {
            return Ok(false);
        }
        *pairs -= 1;
        if clear {
            continue;
        }
        if deep == DEEPEST {
            return Ok(false);
        }
        // the wider first; where it cannot be halved, the other
        let ours = a.width() >= b.width();
        let first = if ours { &a } else { &b }.halves(budget, stop)?;
        let (ours, halves) = match first {
            Some(h) => (ours, h),
            None => match if ours { &b } else { &a }.halves(budget, stop)? {
                Some(h) => (!ours, h),
                None => return Ok(false),
            },
        };
        left.extend(halves.map(|h| {
            if ours {
                (h, b, deep + 1)
            } else {
                (a, h, deep + 1)
            }
        }));
    }
    Ok(true)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cell(u: [f64; 2], v: [f64; 2]) -> Cell {
        [Ivl::new(u[0], u[1]), Ivl::new(v[0], v[1])]
    }

    /// On a cylinder two boxes drawn whole turns apart have the places of one another; where `v`, or `u`
    /// whatever the turn, keeps them apart they have none.
    #[test]
    fn boxes_turns_apart_are_one_place() {
        use scx_num::frame::Frame;
        use scx_num::units::Length;
        let bar = scx_surface::Cylinder::new(
            Frame::WORLD,
            Length::from_mm(1.0),
            scx_num::frame::Sense::Forward,
        );
        let bar = Surface::Cylinder(bar.unwrap());
        let at = |u: f64, v: f64| Extent2d::from_bounds(u, v, u + 0.5, v + 0.5).unwrap();
        let far = 3.0 * core::f64::consts::TAU;
        assert!(!boxes_apart(at(0.0, 0.0), at(far + 0.4, 0.0), &bar));
        assert!(!boxes_apart(at(far + 0.4, 0.0), at(0.0, 0.0), &bar));
        assert!(boxes_apart(at(0.0, 0.0), at(far + 0.6, 0.0), &bar));
        assert!(boxes_apart(at(0.0, 0.0), at(far, 0.6), &bar));
    }

    /// Two boxes that touch exactly `k` turns apart, where the rounded number of turns is a little more
    /// than `k`: the turn is read, from either box; and none where they are apart.
    #[test]
    fn a_touch_many_turns_off_is_not_rounded_away() {
        let p = 5.0 * core::f64::consts::TAU;
        let (k, a, b) = (22_001_296, -691_191_098.330_545_1, 0.499_999_941_451_164_9);
        assert!((b - a) / p - 1e-9 > f64::from(k));
        let v = [0.0, 1.0];
        let (low, high) = (cell([a - 0.25, a], v), cell([b, b + 0.25], v));
        let periods = [Some(p), None];
        assert_eq!(
            turns_near(&low, &high, periods),
            Near::On(k.into()..=k.into(), 0..=0)
        );
        let back = Near::On((-k).into()..=(-k).into(), 0..=0);
        assert_eq!(turns_near(&high, &low, periods), back);
        // apart by a thousandth, over by a quarter
        let off = cell([b + 1e-3, b + 0.25], v);
        assert_eq!(turns_near(&low, &off, periods), Near::Never);
        assert_eq!(turns_near(&off, &low, periods), Near::Never);
        let over = cell([b - 0.125, b + 0.125], v);
        assert_eq!(
            turns_near(&low, &over, periods),
            Near::On(k.into()..=k.into(), 0..=0)
        );
        assert_eq!(turns_near(&over, &low, periods), back);
    }

    /// Boxes apart in one direction never meet, however many turns the other has; that many turns are
    /// not gone through where they may meet.
    #[test]
    fn no_turn_is_read_where_the_other_direction_has_none() {
        let wide = |v| cell([-1e300, 1e300], v);
        let small = cell([0.0, 1.0], [0.0, 1.0]);
        for periods in [[Some(1.0), None], [Some(1.0), Some(10.0)]] {
            assert_eq!(turns_near(&wide([2.0, 3.0]), &small, periods), Near::Never);
            assert_eq!(turns_near(&small, &wide([2.0, 3.0]), periods), Near::Never);
            assert_eq!(turns_near(&wide([0.5, 3.0]), &small, periods), Near::Untold);
        }
        let many = cell([0.0, 1e12], [0.0, 1.0]);
        assert_eq!(turns_near(&many, &small, [Some(1.0), None]), Near::Untold);
    }
}
