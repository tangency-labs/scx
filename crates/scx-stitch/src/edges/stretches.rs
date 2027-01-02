// Written for solidcorex. Apache-2.0.
//! What is still side by side of two edges left open beside each other, once the edges of the
//! sheets are cut ([`Left::OneSided`](crate::Left::OneSided) of a sheet that came so).
//!
//! The pair itself is known: the sheet's own pass proved the two edges within coincidence of each
//! other along all of both. So two edges that are whole are the pair, and an edge that is whole lies
//! beside every piece of the other. Only where both are cut is a place on one looked for on the
//! other: the same vertex is the same place, and any other cut has its foot there. Parameters of the
//! two are never compared with each other: they may run at any speeds.

use std::collections::BTreeMap;

use scx_brep::{EdgeId, EdgeShape, Operand, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_nurbs::Approach;

use super::{UNIT, foot};
use crate::error::{EdgePending, StitchDefect, StitchError, StitchUnsupported};
use crate::own::{SEGMENTS, polygon};
use crate::stitch::Build;

/// A sheet edge that was cut: its pieces in the draft along its curve, and between each two of them
/// the place and the vertex of the cut.
#[derive(Debug)]
pub(crate) struct CutEdge {
    pub(super) pieces: Vec<EdgeId>,
    pub(super) cuts: Vec<(f64, VertexId)>,
}

/// A sheet edge with its pieces in the draft, one of an edge that is whole.
#[derive(Clone, Copy)]
struct Parts<'a> {
    name: (Operand, EdgeId),
    curve: &'a Curve,
    interval: Extent1d,
    pieces: &'a [EdgeId],
    cuts: &'a [(f64, VertexId)],
}

/// Stops, or pays for `n` of anything before it is looked at.
fn pay(n: usize, budget: &mut Budget, stop: &Stop) -> Result<(), StitchError> {
    stop.check()?;
    let n = u64::try_from(n).unwrap_or(u64::MAX);
    Ok(budget.charge(n.saturating_mul(UNIT))?)
}

/// Whether `b` runs against `a`, which lies beside it from end to end: by the places of their ends,
/// and for closed edges, whose ends are one place, by their directions there.
fn against(a: &Parts<'_>, b: &Parts<'_>, zone: f64) -> bool {
    let ends = |p: &Parts<'_>| [p.interval.min(), p.interval.max()].map(|t| p.curve.point(t));
    let ([a0, a1], [b0, b1]) = (ends(a), ends(b));
    if a0.distance(a1) > zone || b0.distance(b1) > zone {
        return a0.distance(b1).max(a1.distance(b0)) < a0.distance(b0).max(a1.distance(b1));
    }
    let along = |p: &Parts<'_>| p.curve.tangent_dir(p.interval.min(), Approach::Above);
    matches!((along(a), along(b)), (Some(x), Some(y)) if x.dot(*y) < 0.0)
}

/// The pieces of `a` and `b` that lie beside each other, each of `a` first, in ascending order.
///
/// Where both are cut the stretch two pieces share is measured on `a` and on `b`: the two curves lie
/// within coincidence of each other, and still one can be longer than the other there. The pieces are a
/// pair where either reaches `zone`, so `a` and `b` can change places. What is compared is
/// [`polygon`], the chords through eleven places on the stretch: a lower estimate of the arc's length,
/// so a stretch that bends within the resolution and is only just as long can count as shorter.
///
/// The work is one unit for each piece, and where both are cut for each of the two ways one unit for each
/// piece, the feet of the cuts of the one that the other is not cut at, and [`SEGMENTS`] for each stretch.
///
/// # Errors
///
/// [`StitchError::Exhausted`] when `budget` runs out and [`StitchError::Cancelled`] when `stop` is set.
fn beside(
    a: &Parts<'_>,
    b: &Parts<'_>,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<[EdgeId; 2]>, StitchError> {
    pay(a.pieces.len() + b.pieces.len(), budget, stop)?;
    let mut out = Vec::new();
    if a.cuts.is_empty() || b.cuts.is_empty() {
        for &x in a.pieces {
            for &y in b.pieces {
                stop.check()?;
                out.push([x, y]);
            }
        }
    } else {
        out = shared(a, b, zone, budget, stop)?;
        for [y, x] in shared(b, a, zone, budget, stop)? {
            stop.check()?;
            out.push([x, y]);
        }
    }
    stop.check()?;
    out.sort_unstable();
    out.dedup();
    Ok(out)
}

/// The pieces of `a` and `b`, both cut, whose common stretch is `zone` or more as measured on `b`
/// ([`beside`]), each of `a` first, in the order of `b`.
fn shared(
    a: &Parts<'_>,
    b: &Parts<'_>,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<[EdgeId; 2]>, StitchError> {
    pay(a.pieces.len() + b.pieces.len(), budget, stop)?;
    let (lo, hi) = (b.interval.min(), b.interval.max());
    // Where each piece of `a` ends on `b`, in the order of `b`.
    let mut places: BTreeMap<VertexId, f64> = BTreeMap::new();
    for &(t, v) in b.cuts {
        stop.check()?;
        places.insert(v, t);
    }
    let mut ends = Vec::with_capacity(a.pieces.len());
    for (t, v) in a.cuts {
        stop.check()?;
        let at = if let Some(&at) = places.get(v) {
            at
        } else {
            let mut all = Budget::new(budget.remaining());
            let p = a.curve.point(*t);
            foot(b.curve, p, &b.interval, &mut all, budget, stop)?
                .map_err(|_| {
                    // (the search found the feet of the cuts of `b` on the same curve)
                    StitchError::Unsupported(StitchUnsupported::Edges {
                        operand: b.name.0,
                        edge: b.name.1,
                        why: EdgePending::NurbsFoot,
                    })
                })?
                .into_foot()
                .at
        };
        ends.push(at.clamp(lo, hi));
    }
    let mut mine = a.pieces.to_vec();
    if against(a, b, zone) {
        mine.reverse();
        ends.reverse();
    }
    ends.push(hi);
    let theirs = b.cuts.iter().map(|c| c.0).chain([hi]);
    let mut mine = mine.into_iter().zip(ends).peekable();
    let mut theirs = b.pieces.iter().copied().zip(theirs).peekable();
    let (mut out, mut from) = (Vec::new(), lo);
    while let (Some(&(x, s)), Some(&(y, t))) = (mine.peek(), theirs.peek()) {
        let to = s.min(t);
        if let Some(on) = Extent1d::new(from, to).filter(|_| from < to) {
            pay(SEGMENTS as usize, budget, stop)?;
            if polygon(b.curve, on) >= zone {
                out.push([x, y]);
            }
            from = to;
        }
        if s <= to {
            mine.next();
        }
        if t <= to {
            theirs.next();
        }
    }
    Ok(out)
}

impl Build<'_> {
    /// Of the edges `pair` of sheet `i`, left open beside each other, the pieces that are open and
    /// beside each other now, the lesser id first and in ascending order.
    ///
    /// # Errors
    ///
    /// [`StitchError::Exhausted`] when `budget` runs out and [`StitchError::Cancelled`] when `stop` is
    /// set.
    pub(crate) fn still_beside(
        &self,
        i: usize,
        pair: [EdgeId; 2],
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<[EdgeId; 2]>, StitchError> {
        let lost = || StitchError::Defect(StitchDefect::Draft);
        let sheet = self.sheet(i)?;
        let operand = Operand::from_raw(u32::try_from(i).map_err(|_| lost())?);
        let whole = [self.edge_of(i, pair[0])?, self.edge_of(i, pair[1])?];
        let parts = |id: EdgeId, whole| {
            let EdgeShape::Curve { curve, interval } = &sheet.edge(id)?.geometry().shape else {
                return None;
            };
            let cut = self.cut_edges.get(&(operand, id));
            Some(Parts {
                name: (operand, id),
                curve,
                interval: *interval,
                pieces: cut.map_or_else(|| std::slice::from_ref(whole), |c| &c.pieces),
                cuts: cut.map_or(&[], |c| &c.cuts),
            })
        };
        let a = parts(pair[0], &whole[0]).ok_or_else(lost)?;
        let b = parts(pair[1], &whole[1]).ok_or_else(lost)?;
        let open = |e: EdgeId| self.draft.edge(e).is_some_and(|x| x.fins().count() == 1);
        let mut out = beside(&a, &b, zone, budget, stop)?;
        out.retain(|p| p.iter().all(|&e| open(e)));
        for p in &mut out {
            p.sort_unstable();
        }
        stop.check()?;
        out.sort_unstable();
        Ok(out)
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use std::f64::consts::TAU;
    use std::sync::Arc;

    use scx_curve::{Circle, Line};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::*;

    const ZONE: f64 = 1e-5;
    const LONG: f64 = 8.0;

    /// An edge with cuts at known fractions of its length, in the order of its curve.
    struct Edge {
        curve: Curve,
        interval: Extent1d,
        pieces: Vec<EdgeId>,
        cuts: Vec<(f64, VertexId)>,
        /// Where each piece lies, as fractions of the length from one end that both edges share.
        spans: Vec<[f64; 2]>,
    }

    impl Edge {
        /// `at` gives the parameter at a fraction; it falls with it where `back`. Piece ids count
        /// from `id`, and `cuts` are fractions, ascending, each with its vertex.
        fn new(
            curve: Curve,
            [lo, hi]: [f64; 2],
            at: impl Fn(f64) -> f64,
            back: bool,
            id: u32,
            cuts: &[(f64, u32)],
        ) -> Self {
            let mut cuts = cuts.to_vec();
            let mut ends = vec![0.0];
            ends.extend(cuts.iter().map(|c| c.0));
            ends.push(1.0);
            let mut spans: Vec<[f64; 2]> = ends.windows(2).map(|w| [w[0], w[1]]).collect();
            if back {
                cuts.reverse();
                spans.reverse();
            }
            Self {
                curve,
                interval: Extent1d::new(lo, hi).unwrap(),
                pieces: (id..).take(spans.len()).map(EdgeId::from_raw).collect(),
                cuts: cuts
                    .iter()
                    .map(|&(s, v)| (at(s), VertexId::from_raw(v)))
                    .collect(),
                spans,
            }
        }

        fn parts(&self) -> Parts<'_> {
            Parts {
                name: (Operand::from_raw(0), EdgeId::from_raw(0)),
                curve: &self.curve,
                interval: self.interval,
                pieces: &self.pieces,
                cuts: &self.cuts,
            }
        }
    }

    /// The segment from 0 to [`LONG`] on x, at `y`, as a line.
    fn line(y: f64, id: u32, cuts: &[(f64, u32)]) -> Edge {
        let l = Line::new(Point3::new(0.0, y, 0.0), Vec3::X * LONG).unwrap();
        Edge::new(Curve::Line(l), [0.0, 1.0], |s| s, false, id, cuts)
    }

    /// The same segment as a cubic with controls at the fractions 0, `u`, 2 `u` and 1, so at an uneven
    /// speed; from the other end where `back`.
    fn cubic(u: f64, back: bool, id: u32, cuts: &[(f64, u32)]) -> Edge {
        let x = |f: f64| if back { LONG * (1.0 - f) } else { LONG * f };
        let net = [0.0, u, 2.0 * u, 1.0].map(|f| [x(f), 0.0, 0.0]).to_vec();
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let c = NurbsCurve::new(knots, net, None).unwrap();
        let at = move |s: f64| {
            let s = if back { 1.0 - s } else { s };
            let (mut lo, mut hi) = (0.0, 1.0);
            for _ in 0..60 {
                let t: f64 = 0.5 * (lo + hi);
                if 3.0 * u * t * (1.0 - t * t) + t * t * t < s {
                    lo = t;
                } else {
                    hi = t;
                }
            }
            0.5 * (lo + hi)
        };
        Edge::new(Curve::Nurbs(Arc::new(c)), [0.0, 1.0], at, back, id, cuts)
    }

    /// A whole circle of radius `r` from +x, turning the other way where `back`.
    fn ring(r: f64, back: bool, id: u32, cuts: &[(f64, u32)]) -> Edge {
        let sense = if back {
            Sense::Reversed
        } else {
            Sense::Forward
        };
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let c = Circle::new(frame, Length::from_mm(r), sense).unwrap();
        let at = move |s: f64| TAU * if back { 1.0 - s } else { s };
        Edge::new(Curve::Circle(c), [0.0, TAU], at, back, id, cuts)
    }

    fn run(a: &Edge, b: &Edge) -> Vec<[EdgeId; 2]> {
        let all = &mut Budget::unlimited();
        beside(&a.parts(), &b.parts(), ZONE, all, &Stop::new()).unwrap()
    }

    /// The pieces whose spans have a stretch in common.
    fn truth(a: &Edge, b: &Edge) -> Vec<[EdgeId; 2]> {
        let mut out = Vec::new();
        for (x, s) in a.pieces.iter().zip(&a.spans) {
            for (y, t) in b.pieces.iter().zip(&b.spans) {
                if s[1].min(t[1]) - s[0].max(t[0]) > 1e-4 {
                    out.push([*x, *y]);
                }
            }
        }
        out.sort_unstable();
        out
    }

    /// The pairs are those that lie beside each other, whatever the speeds, the senses and the order
    /// of the two edges, with cuts at one vertex, at vertices of their own, or of one edge alone.
    #[test]
    fn pieces_are_paired_by_place_at_any_speed() {
        let cuts: [&[(f64, u32)]; 5] = [
            &[],
            &[(0.5, 1)],
            &[(0.25, 2), (0.75, 3)],
            &[(0.1, 4), (0.25, 2), (0.3, 5)],
            &[(0.02, 6), (0.75, 3), (0.9, 7), (0.97, 8)],
        ];
        for (x, y) in cuts.iter().flat_map(|x| cuts.iter().map(move |y| (x, y))) {
            let mut pairs = vec![
                (ring(3.0, false, 0, x), ring(3.0, false, 50, y)),
                (ring(3.0, false, 0, x), ring(3.0, true, 50, y)),
            ];
            for (u, v) in [(0.1, 0.1), (0.12, 0.45), (1.0 / 3.0, 0.1)] {
                for back in [false, true] {
                    pairs.push((cubic(u, false, 0, x), cubic(v, back, 50, y)));
                    pairs.push((line(4e-6, 0, x), cubic(v, back, 50, y)));
                }
            }
            for (k, (a, b)) in pairs.iter().enumerate() {
                let want = truth(a, b);
                assert_eq!(run(a, b), want, "{k}: {x:?} {y:?}");
                let mut turned: Vec<_> = run(b, a).iter().map(|&[p, q]| [q, p]).collect();
                turned.sort_unstable();
                assert_eq!(turned, want, "{k}, the other way: {x:?} {y:?}");
            }
        }
    }

    /// Two cuts at vertices of their own leave a stretch between them where they are the resolution
    /// apart or more, and none where they are nearer.
    #[test]
    fn a_stretch_thinner_than_the_resolution_is_none() {
        for (off, n) in [(0.5 * ZONE, 2), (1.01 * ZONE, 3), (3.0 * ZONE, 3)] {
            let a = line(0.0, 0, &[(0.5, 1)]);
            let b = line(0.0, 50, &[(0.5 + off / LONG, 2)]);
            assert_eq!(run(&a, &b).len(), n, "{off}");
            assert_eq!(run(&b, &a).len(), n, "{off}");
        }
    }

    /// Of two circles 0.000008 apart the outer one's stretch between the cuts is as long as the resolution
    /// and the inner one's is not: it counts, whichever is asked first and however they turn.
    #[test]
    fn a_stretch_long_enough_on_either_edge_counts() {
        for (x, y) in [(false, false), (false, true), (true, false), (true, true)] {
            let a = ring(0.001, x, 0, &[(0.25, 1)]);
            let b = ring(0.001_008, y, 50, &[(0.25 + 0.009_96 / TAU, 2)]);
            let got = run(&a, &b);
            let want = {
                let piece = |e: &Edge, first: bool| {
                    e.pieces[usize::from(e.spans[0][0] > 0.0) ^ usize::from(!first)]
                };
                let mut all = vec![
                    [piece(&a, true), piece(&b, true)],
                    [piece(&a, false), piece(&b, true)],
                    [piece(&a, false), piece(&b, false)],
                ];
                all.sort_unstable();
                all
            };
            assert_eq!(got, want, "{x} {y}");
            let mut turned: Vec<_> = run(&b, &a).iter().map(|&[p, q]| [q, p]).collect();
            turned.sort_unstable();
            assert_eq!(turned, want, "{x} {y}, the other way");
        }
    }

    /// The work is paid for as it is done and grows with the number of pieces: what it took is enough,
    /// one less is not, and a stop that is set is a stop.
    #[test]
    fn the_pairing_is_paid_for_and_can_be_stopped() {
        let many = |n: u32, off: f64, v: u32| -> Vec<(f64, u32)> {
            let at = |k: u32| (f64::from(k) + off) / f64::from(n + 1);
            (1..=n).map(|k| (at(k), v + k)).collect()
        };
        let work = |n: u32| {
            let a = line(0.0, 0, &many(n, 0.0, 0));
            let b = line(0.0, 5000, &many(n, 0.4, 5000));
            let go = |grant: u64, stop: &Stop| {
                let budget = &mut Budget::new(grant);
                let out = beside(&a.parts(), &b.parts(), ZONE, budget, stop);
                (out, budget.used())
            };
            let (out, used) = go(u64::MAX, &Stop::new());
            assert_eq!(out.unwrap().len(), 2 * n as usize + 1);
            assert!(go(used, &Stop::new()).0.is_ok());
            let short = go(used - 1, &Stop::new()).0;
            assert!(
                matches!(short, Err(StitchError::Exhausted { .. })),
                "{short:?}"
            );
            let stop = Stop::new();
            stop.set();
            let (out, paid) = go(u64::MAX, &stop);
            assert!(matches!(out, Err(StitchError::Cancelled)), "{out:?}");
            assert_eq!(paid, 0);
            used
        };
        let (short, long) = (work(50), work(200));
        assert!(long < 5 * short, "{short} and {long}");
    }
}
