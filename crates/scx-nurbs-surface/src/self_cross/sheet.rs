// Written for solidcorex. Apache-2.0.
//! A surface as the [proof](super::cross) reads it: its partials enclosed over parts of the domain.

use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;

use super::{Cell, Halt, Range, Work};
use crate::{About, NurbsSurface, ParamAxis, Result};

/// A box in space or of vectors.
pub(super) type Box3 = [Ivl; 3];

/// `a . b`.
pub(super) fn dot(a: Vec3, b: Box3) -> Ivl {
    let [x, y, z] = b;
    x.times_point(a.x) + y.times_point(a.y) + z.times_point(a.z)
}

/// The interval `[-h, h]`.
pub(super) fn about(h: f64) -> Ivl {
    Ivl::new(-h, h)
}

/// The rows `r0`, `r1` in the plane of `a` and `b` with `r0.a = r1.b = 1`, `r0.b = r1.a = 0`, but
/// for rounding.
pub(super) fn dual(a: Vec3, b: Vec3) -> Option<[Vec3; 2]> {
    let (aa, ab, bb) = (a.dot(a), a.dot(b), b.dot(b));
    let det = aa * bb - ab * ab;
    if !(det.is_finite() && det > 1.0e-20 * aa * bb) {
        return None;
    }
    Some([
        (a * bb - b * ab) * (1.0 / det),
        (b * aa - a * ab) * (1.0 / det),
    ])
}

/// Which of `sorted`, each read by `at`, lie strictly inside a range: found by halving.
fn within<T>(
    sorted: &[T],
    [lo, hi]: Range,
    mut at: impl FnMut(&T) -> f64,
) -> core::ops::Range<usize> {
    let from = sorted.partition_point(|t| at(t) <= lo);
    from..sorted.partition_point(|t| at(t) < hi).max(from)
}

/// Whether `t` is one of `sorted`, each read by `at`: found by halving.
pub(super) fn holds<T>(sorted: &[T], t: f64, mut at: impl FnMut(&T) -> f64) -> bool {
    let from = sorted.partition_point(|x| at(x) < t);
    sorted.get(from).is_some_and(|x| at(x) == t)
}

/// The parts `inside` cuts a range in, in order.
fn cut([lo, hi]: Range, inside: &[f64]) -> impl Iterator<Item = Range> {
    let from = core::iter::once(lo).chain(inside.iter().copied());
    let to = inside.iter().copied().chain([hi]);
    from.zip(to).map(|(a, b)| [a, b])
}

/// The surface.
pub(super) struct Sheet<'a> {
    pub(super) net: &'a NurbsSurface<3>,
    pub(super) zone: f64,
    /// The units a point or a piece is charged.
    pub(super) units: usize,
    pub(super) domain: Cell,
    /// The knot lines each way.
    pub(super) breaks: [Vec<f64>; 2],
    /// Those of them the surface may have a corner on.
    pub(super) corners: [Vec<f64>; 2],
    /// Whether it is of degree 1 each way.
    pub(super) straight: [bool; 2],
    /// Whether the surface closes each way.
    pub(super) closed: [bool; 2],
}

impl<'a> Sheet<'a> {
    /// `None` where a weight is not positive.
    pub(super) fn new(
        net: &'a NurbsSurface<3>,
        zone: f64,
        work: &mut Work<'_>,
    ) -> Result<Option<Self>> {
        // The weights and the end rows are walked.
        work.step(net.points().points().len())?;
        if net
            .weights()
            .is_some_and(|w| w.points().iter().any(|&w| w.is_nan() || w <= 0.0))
        {
            return Ok(None);
        }
        let dom = net.domain();
        let axes = [ParamAxis::U, ParamAxis::V];
        let [p, q] = axes.map(|axis| net.degree(axis) + 1);
        Ok(Some(Self {
            net,
            zone,
            units: (p * q).div_ceil(16),
            domain: [[dom.x_min(), dom.x_max()], [dom.y_min(), dom.y_max()]],
            breaks: axes.map(|axis| {
                net.knot_vector(axis)
                    .breakpoints()
                    .map(|(t, _)| t)
                    .collect()
            }),
            straight: axes.map(|axis| net.degree(axis) == 1),
            corners: axes.map(|axis| {
                let degree = net.degree(axis);
                net.knot_vector(axis)
                    .breakpoints()
                    .filter(|&(_, held)| held >= degree)
                    .map(|(t, _)| t)
                    .collect()
            }),
            closed: axes.map(|axis| net.closes(axis)),
        }))
    }

    /// The knot lines strictly inside `range` of the parameter `axis`.
    fn inside(&self, axis: usize, range: Range) -> &[f64] {
        let breaks = self.breaks.get(axis).map_or(&[][..], Vec::as_slice);
        breaks.get(within(breaks, range, |t| *t)).unwrap_or(&[])
    }

    /// `Su` and `Sv` over `cell`, part by part between its knot lines; unproved where they cannot
    /// be enclosed.
    pub(super) fn partials(
        &self,
        cell: Cell,
        work: &mut Work<'_>,
    ) -> core::result::Result<Vec<[Box3; 2]>, Halt> {
        // The first piece, which there always is, is paid for before the knot lines are looked up.
        work.piece(self.units)?;
        let mut paid = true;
        let [us, vs] = [self.inside(0, cell[0]), self.inside(1, cell[1])];
        let over = |[lo, hi]: Range| Ivl::new(lo, hi);
        let one = |u: Range, v: Range| -> Option<[Box3; 2]> {
            let jet = self
                .net
                .partials_over::<1>([over(u), over(v)], 0, About::Middle)
                .ok()?;
            let along = [jet.get(1, 0)?, jet.get(0, 1)?];
            let finite = along.iter().flatten().all(|x| x.is_finite());
            finite.then_some(along)
        };
        let mut out = Vec::new();
        for u in cut(cell[0], us) {
            for v in cut(cell[1], vs) {
                if !core::mem::take(&mut paid) {
                    work.piece(self.units)?;
                }
                out.push(one(u, v).ok_or(Halt::Unproved)?);
            }
        }
        Ok(out)
    }

    /// How far apart `a` and `b` are along the parameter `axis`, round a closed side the short way.
    pub(super) fn between(&self, axis: usize, a: Range, b: Range) -> f64 {
        let straight = (b[0] - a[1]).max(a[0] - b[1]);
        match (self.closed.get(axis), self.domain.get(axis)) {
            (Some(true), Some([lo, hi])) => {
                let round = (hi - a[1].max(b[1])) + (a[0].min(b[0]) - lo);
                straight.min(round)
            }
            _ => straight,
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use scx_num::budget::{Budget, Stop};
    use scx_nurbs::KnotVector;

    use super::super::{PIECES, STEPS, Work, settled};
    use super::{Sheet, holds, within};
    use crate::{Net, NurbsSurface, NurbsSurfaceError};

    /// The spans of a dense side.
    const MANY: u32 = 40_000;

    /// Asked for a line that is not there past almost all of a long list, or for those inside a tiny
    /// range at its end, a few of the list are read.
    #[test]
    fn a_long_list_is_not_walked_for_one_line() {
        let lines: Vec<f64> = (0..=MANY).map(f64::from).collect();
        let last = f64::from(MANY);
        for (t, there) in [(last - 1.5, false), (last - 1.0, true), (last + 1.0, false)] {
            let mut read = 0;
            let found = holds(&lines, t, |x| {
                read += 1;
                *x
            });
            assert_eq!(found, there, "{t}");
            assert!(read <= 18, "{t}: {read}");
        }
        for (range, want) in [
            ([last - 0.5, last - 0.25], 0),
            ([last - 1.5, last - 0.5], 1),
            ([last - 1.0, last], 0),
            ([0.0, last], MANY as usize - 1),
        ] {
            let mut read = 0;
            let found = within(&lines, range, |x| {
                read += 1;
                *x
            });
            assert_eq!(found.len(), want, "{range:?}");
            assert!(read <= 34, "{range:?}: {read}");
        }
    }

    /// The partials over a tiny cell at the end of a side of many corners cost the one piece it is,
    /// and those over the whole side end where the grant or the stop does.
    #[test]
    fn partials_on_a_dense_side_are_paid_piece_by_piece() {
        let mut knots = vec![0.0];
        knots.extend((0..=MANY).map(f64::from));
        knots.push(f64::from(MANY));
        let points = (0..=MANY)
            .flat_map(|k| [0.0, 1.0].map(|y| [f64::from(k), y, f64::from(k % 2)]))
            .collect();
        let net = NurbsSurface::new(
            KnotVector::new(1, knots).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(MANY as usize + 1, 2, points).unwrap(),
            None,
        )
        .unwrap();
        let ask = |from: f64, limit: u64, stopped_at: u64| {
            let (mut open, stop) = (Budget::unlimited(), Stop::new());
            let mut making = Work {
                budget: &mut open,
                stop: &stop,
                steps: 0,
                pieces: PIECES,
                stopped_at: u64::MAX,
            };
            let sheet = Sheet::new(&net, 1.0e-5, &mut making).unwrap().unwrap();
            let mut budget = Budget::new(limit);
            let mut work = Work {
                budget: &mut budget,
                stop: &stop,
                steps: 0,
                pieces: PIECES,
                stopped_at,
            };
            let cell = [[from, f64::from(MANY)], [0.0, 1.0]];
            let made = settled(sheet.partials(cell, &mut work));
            (made.map(|m| m.map(|m| m.len())), budget.used())
        };
        let tiny = f64::from(MANY) - 0.25;
        assert_eq!(ask(tiny, 1, u64::MAX), (Ok(Some(1)), 1));
        assert_eq!(ask(0.0, u64::MAX, u64::MAX).1, u64::from(MANY));
        for from in [tiny, 0.0] {
            let (made, used) = ask(from, 0, u64::MAX);
            assert!(matches!(made, Err(NurbsSurfaceError::Exhausted(_))));
            assert_eq!(used, 1);
            let (made, used) = ask(from, u64::MAX, 0);
            assert!(matches!(made, Err(NurbsSurfaceError::Stopped(_))));
            assert_eq!(used, 0);
        }
        let (made, used) = ask(0.0, 100, u64::MAX);
        assert!(matches!(made, Err(NurbsSurfaceError::Exhausted(_))));
        assert_eq!(used, 101);
        let (made, used) = ask(0.0, u64::MAX, 100);
        assert!(matches!(made, Err(NurbsSurfaceError::Stopped(_))));
        assert_eq!(used, 100);
        // The search of it all is paid for from its first list on.
        let (mut budget, stop) = (Budget::new(u64::from(MANY) / STEPS as u64), Stop::new());
        let e = net.crosses_itself_anywhere(1.0e-5, &mut budget, &stop);
        assert!(matches!(e, Err(NurbsSurfaceError::Exhausted(_))));
    }
}
