// Written for solidcorex. Apache-2.0.
//! The polynomial pieces of a curve, whatever knots and seam it was given: a knot that parts nothing (one
//! put in to cut the curve, or a closed curve's seam between two of its knots) leaves the polynomial on
//! its two sides one. What is read off a piece's Bézier points is then the same for every such copy.
//!
//! That two spans are one polynomial is read to a rounding, and at a high degree or beside a large
//! coordinate much hides in it: a piece's points prove nothing of the curve. They say which spans belong
//! together. What the curve does over a span is proved by the span's own points ([`OfSpan::own`]).

use std::ops::Range;

use crate::NurbsCurve;
use crate::bezier_net::{Hb, at, spans, split_at};

/// The spans of a curve, each with the points of the whole polynomial piece it is a part of.
#[derive(Debug, Clone)]
pub struct WholePieces {
    spans: Vec<Span>,
    nets: Vec<Vec<Hb>>,
}

/// A span of positive length: its ends, its own points, and its piece in [`WholePieces::nets`].
#[derive(Debug, Clone)]
struct Span {
    ends: [f64; 2],
    own: Vec<Hb>,
    piece: usize,
}

/// The Bézier points, homogeneous, that a span of a curve is read by.
#[derive(Debug, Clone, Copy)]
pub struct OfSpan<'a> {
    /// The span's own, with the bounds of their rounding: the span lies in their hull.
    pub own: &'a [Hb],
    /// Those of the whole piece the span is a part of, the same for each of its spans, and how far the
    /// points of each of those spans, carried on over the piece, may be from them. An estimate by
    /// the largest coordinate, no bound.
    pub whole: &'a [Hb],
}

/// A piece: its ends, its points, and its spans.
struct Piece {
    ends: [f64; 2],
    net: Vec<Hb>,
    of: Range<usize>,
}

impl WholePieces {
    /// The pieces of `c`. Two spans that meet are one piece where the polynomial of the longer, carried on
    /// over the shorter, has the points of both to their rounding, weights included; the last span and the
    /// first are asked too, one period apart, so that a closed curve's seam parts no piece. An open curve's
    /// do not meet and stay two.
    ///
    /// The work is a few times the points of the net.
    #[must_use]
    pub fn new(c: &NurbsCurve<3>) -> Self {
        let p = c.degree();
        let none = [0.0; 4];
        let net: Vec<Hb> = match (c.weighted_points(), c.weights()) {
            (Some(points), Some(weights)) => (points.iter().zip(weights))
                .map(|(&[x, y, z], &w)| ([x, y, z, w], none))
                .collect(),
            _ => (c.points().iter())
                .map(|&[x, y, z]| ([x, y, z, 1.0], none))
                .collect(),
        };
        let mut out: Vec<Piece> = Vec::new();
        let mut all: Vec<Span> = Vec::new();
        for (i, (a, b, net)) in spans(c.knots(), p, &net).into_iter().enumerate() {
            all.push(Span {
                ends: [a, b],
                own: net.clone(),
                piece: 0,
            });
            let joined = (out.last()).and_then(|l| Some((joined(p, l, [a, b], &net)?, l.ends[0])));
            match (joined, out.last_mut()) {
                (Some((net, from)), Some(last)) => {
                    last.net = net;
                    last.ends = [from, b];
                    last.of.end = i + 1;
                }
                _ => out.push(Piece {
                    ends: [a, b],
                    net,
                    of: i..i + 1,
                }),
            }
        }
        let mut wrapped = None;
        if let [first, .., last] = out.as_slice() {
            let next = [last.ends[1], last.ends[1] + (first.ends[1] - first.ends[0])];
            wrapped = joined(p, last, next, &first.net);
        }
        for (k, piece) in out.iter().enumerate() {
            for span in all.get_mut(piece.of.clone()).into_iter().flatten() {
                span.piece = k;
            }
        }
        let mut nets: Vec<Vec<Hb>> = out.into_iter().map(|p| p.net).collect();
        if let (Some(net), [first, .., last]) = (wrapped, nets.as_mut_slice()) {
            first.clone_from(&net);
            *last = net;
        }
        Self { spans: all, nets }
    }

    /// The points of the span that holds `[from, to]`. The span is told by `from`, which belongs to the
    /// span it starts: between two knots one step apart no number lies, and a middle taken there is one
    /// of the two. `None` outside the curve, and where `to` is past the span's end.
    #[must_use]
    pub fn over(&self, [from, to]: [f64; 2]) -> Option<OfSpan<'_>> {
        let k = self.spans.partition_point(|s| s.ends[1] <= from);
        let span = self.spans.get(k)?;
        let [a, b] = span.ends;
        (a <= from && from <= to && to <= b).then_some(())?;
        Some(OfSpan {
            own: &span.own,
            whole: self.nets.get(span.piece)?,
        })
    }
}

/// The points over both of the piece `one` and the span `net` over `[b, c]` after it, where the two are one
/// polynomial to their rounding. With each goes how far the points of either part, carried on, may be from
/// it ([`OfSpan::whole`]): what the two may differ by where they are compared, and what is in the parts
/// already, as much larger as a carried point's shares are together.
fn joined(p: usize, one: &Piece, [b, c]: [f64; 2], net: &[Hb]) -> Option<Vec<Hb>> {
    let [a, _] = one.ends;
    let (low, high) = (b - a, c - b);
    let whole = c - a;
    if !(low > 0.0 && high > 0.0 && whole.is_finite()) {
        return None;
    }
    // the points of a polynomial over `[0, 1]`, over `[0, x]`: de Casteljau's levels, `x` past 1
    let carried = |net: &mut dyn Iterator<Item = &Hb>, x: f64| {
        let mut level: Vec<[f64; 4]> = net.map(|(h, _)| *h).collect();
        let mut out = Vec::with_capacity(level.len());
        while let Some(&first) = level.first() {
            out.push((first, [0.0; 4]));
            level = (level.windows(2))
                .filter_map(|w| match w {
                    [q, r] => Some(core::array::from_fn(|k| {
                        let (q, r) = (at(q, k), at(r, k));
                        q + x * (r - q)
                    })),
                    _ => None,
                })
                .collect();
        }
        out
    };
    // the longer is carried on, by no more than its own length: the shorter's rounding would grow
    let mut both = if low >= high {
        carried(&mut one.net.iter(), whole / low)
    } else {
        let mut back = carried(&mut net.iter().rev(), whole / high);
        back.reverse();
        back
    };
    // Each step takes no more than twice one point and once the other: three times the size.
    let steps = i32::try_from(p).ok()?;
    let share = 16.0 * f64::EPSILON * scx_num::fmath::powi(3.0, steps);
    let all = || one.net.iter().chain(net).chain(&both);
    // Each coordinate is carried on by itself: a large one along the curve's plane is no rounding of a small
    // one across it.
    let room: [f64; 4] =
        core::array::from_fn(|k| share * all().map(|(h, _)| at(h, k).abs()).fold(0.0, f64::max));
    let same = |x: &[Hb], y: &[Hb]| {
        x.len() == y.len()
            && x.iter().zip(y).all(|((x, _), (y, _))| {
                (room.iter().enumerate()).all(|(k, room)| (at(x, k) - at(y, k)).abs() <= *room)
            })
    };
    let (x, y) = split_at(&both, (p, 0), true, b, (a, c));
    if !(same(&x, &one.net) && same(&y, net)) {
        return None;
    }
    let grown = scx_num::fmath::powi(2.0 * (whole / low.max(high)) - 1.0, steps);
    let doubt: [f64; 4] = core::array::from_fn(|k| {
        // one number throughout is carried on as it is
        let first = both.first().map_or(f64::NAN, |(h, _)| at(h, k));
        if all().all(|(h, _)| at(h, k) == first) {
            return 0.0;
        }
        let held = (one.net.iter().chain(net)).map(|(_, e)| at(e, k));
        grown * (room.get(k).copied().unwrap_or(f64::NAN) + held.fold(0.0, f64::max))
    });
    if !doubt.iter().all(|e| e.is_finite()) {
        return None;
    }
    for (_, e) in &mut both {
        *e = doubt;
    }
    Some(both)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::KnotVector;

    fn curve(weights: Option<Vec<f64>>) -> NurbsCurve<3> {
        let knots = vec![0.0, 0.0, 0.0, 1.0, 2.5, 4.0, 4.0, 4.0];
        let points = vec![
            [0.0, 0.0, 1.0],
            [1.0, 0.5, 1.0],
            [2.0, 3.0, -1.0],
            [5.0, 1.0, 0.0],
            [6.0, 2.0, 4.0],
        ];
        NurbsCurve::new(KnotVector::new(2, knots).unwrap(), points, weights).unwrap()
    }

    /// The pieces' points of `c`, by a place inside each of its own three spans.
    fn read(c: &NurbsCurve<3>) -> Vec<Vec<Hb>> {
        let pieces = WholePieces::new(c);
        [0.4, 1.9, 2.6]
            .map(|t| pieces.over([t, t]).unwrap().whole.to_vec())
            .to_vec()
    }

    /// Knots put into a curve part no piece, near a knot and far from one, one after the other: each
    /// span has the points it had. The curve's own knots part all.
    #[test]
    fn a_knot_put_in_parts_no_piece() {
        for weights in [None, Some(vec![1.0, 0.7, 2.0, 1.0, 1.3])] {
            let c = curve(weights);
            let want = read(&c);
            let own = WholePieces::new(&c);
            assert_eq!(own.nets.len(), 3);
            for put in [vec![1.7], vec![1.001], vec![0.2, 0.5, 0.9, 1.2, 2.4, 3.0]] {
                let mut cut = c.clone();
                for &t in &put {
                    cut = cut.insert_knot(t, 1).unwrap();
                }
                assert_eq!(WholePieces::new(&cut).nets.len(), 3, "{put:?}");
                for (x, y) in want.iter().zip(&read(&cut)) {
                    for ((x, _), (y, _)) in x.iter().zip(y) {
                        assert!(
                            (0..4).all(|k| (at(x, k) - at(y, k)).abs() <= 1e-12),
                            "{put:?}: {x:?} {y:?}"
                        );
                    }
                }
            }
        }
    }

    /// A bend of 1e-9 across a curve that goes 2000 km along: the rounding of the long coordinate is none of
    /// the small one's, so the knot where the bend starts parts two pieces. Without the bend it parts none.
    #[test]
    fn a_small_bend_beside_a_large_coordinate_parts_two_pieces() {
        let pieces = |bend: f64, far: f64| {
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
            let points = [(0.0, 0.0), (0.5, 0.0), (1.5, 0.0), (2.0, bend)]
                .map(|(x, z)| [far * x, 0.0, z])
                .to_vec();
            WholePieces::new(&NurbsCurve::new(knots, points, None).unwrap())
        };
        for far in [1.0, 1e9] {
            assert_eq!(pieces(0.0, far).nets.len(), 1, "{far}");
            let bent = pieces(1e-9, far);
            assert_eq!(bent.nets.len(), 2, "{far}");
            let heights = |t: f64| bent.over([t, t]).unwrap().whole.iter().map(|(h, _)| h[2]);
            assert!(heights(0.5).all(|z| z == 0.0), "{far}");
            assert!(heights(1.5).any(|z| z == 1e-9), "{far}");
        }
    }

    /// A closed curve whose seam lies inside a piece: the last span and the first have the points of the
    /// whole one.
    #[test]
    fn a_seam_inside_a_piece_parts_it_not() {
        // uniform and closed over six poles, the ends' points by hand: a share `s` into the piece of the
        // poles 0, 1 and 2
        let ring = [
            [4.0, 0.0],
            [4.0, 3.0],
            [0.0, 5.0],
            [-4.0, 3.0],
            [-4.0, -3.0],
            [0.0, -5.0],
        ];
        let pole = |k: usize| ring[k % 6];
        let bezier = |k: usize| {
            let ([ax, ay], [bx, by], [cx, cy]) = (pole(k), pole(k + 1), pole(k + 2));
            [
                [0.5 * (ax + bx), 0.5 * (ay + by)],
                [bx, by],
                [0.5 * (bx + cx), 0.5 * (by + cy)],
            ]
        };
        for s in [0.25_f64, 0.5, 0.9] {
            let [a, b, c] = bezier(0);
            let mix = |p: [f64; 2], q: [f64; 2]| [0, 1].map(|k| p[k] + s * (q[k] - p[k]));
            let (ab, bc) = (mix(a, b), mix(b, c));
            let cut = mix(ab, bc);
            let mut points = vec![cut, bc, c];
            let mut knots = vec![0.0, 0.0, 0.0, 1.0 - s, 1.0 - s];
            for k in 1..6 {
                let [_, m, e] = bezier(k);
                points.extend([m, e]);
                let t = k as f64 + 1.0 - s;
                knots.extend([t, t]);
            }
            points.extend([ab, cut]);
            knots.extend([6.0; 3]);
            let points = points.into_iter().map(|[x, y]| [x, y, 0.0]).collect();
            let curve = NurbsCurve::new(KnotVector::new(2, knots).unwrap(), points, None).unwrap();
            let pieces = WholePieces::new(&curve);
            for t in [0.5 * (1.0 - s), 6.0 - 0.5 * s] {
                let got = pieces.over([t, t]).unwrap().whole;
                assert_eq!(got.len(), 3);
                for ((h, _), w) in got.iter().zip([a, b, c]) {
                    assert!(
                        (at(h, 0) - w[0]).abs() <= 1e-12 && (at(h, 1) - w[1]).abs() <= 1e-12,
                        "{s} {t}: {h:?} {w:?}"
                    );
                }
            }
            assert!(pieces.over([6.5; 2]).is_none() && pieces.over([-0.1; 2]).is_none());
        }
    }

    /// Two spans that are one polynomial to the rounding of a large coordinate alone: the piece says how little
    /// it tells, and each span keeps its own points, exact here. A span is told by its lower end, also
    /// where no number lies between its two.
    #[test]
    fn a_span_keeps_its_own_points_beside_its_pieces() {
        let heights = |i: usize| if i == 18 { 1e6 + 1e-3 } else { 1e6 };
        let mut knots = vec![0.0; 13];
        knots.extend([1.0; 12]);
        knots.extend([2.0; 13]);
        let points = (0..25).map(|i| [i as f64, 0.0, heights(i)]).collect();
        let c = NurbsCurve::new(KnotVector::new(12, knots).unwrap(), points, None).unwrap();
        let pieces = WholePieces::new(&c);
        assert_eq!(pieces.nets.len(), 1);
        for (k, span) in [[0.0, 1.0], [1.0, 2.0], [1.25, 1.5]]
            .into_iter()
            .enumerate()
        {
            let of = pieces.over(span).unwrap();
            let from = if k == 0 { 0 } else { 12 };
            for (i, (h, e)) in of.own.iter().enumerate() {
                assert!(h[2] == heights(from + i) && e[2] <= 1e-8, "{span:?} {i}");
            }
            assert!(of.whole.iter().all(|(h, e)| {
                (h[2] - 1e6).abs() <= e[2] && e[2] > 1e-3 && e[1] == 0.0 && e[3] == 0.0
            }));
        }
        assert!(pieces.over([0.5, 1.5]).is_none() && pieces.over([1.0, 2.5]).is_none());

        let (a, b) = (1.0 + f64::EPSILON, 1.0 + 2.0 * f64::EPSILON);
        let knots = KnotVector::new(1, vec![0.0, 0.0, a, b, 2.0, 2.0]).unwrap();
        let points = [1.0, 1.0, 0.0, 0.0].map(|z| [0.0, 0.0, z]).to_vec();
        let pieces = WholePieces::new(&NurbsCurve::new(knots, points, None).unwrap());
        let own = |span| {
            let of = pieces.over(span).unwrap();
            [0, 1].map(|i| of.own[i].0[2])
        };
        assert_eq!(own([0.0, a]), [1.0, 1.0]);
        assert_eq!(own([a, b]), [1.0, 0.0]);
        assert_eq!(own([b, 2.0]), [0.0, 0.0]);
    }
}
