// Written for solidcorex. Apache-2.0.
//! A pole's grown boxes ([`super::pole_turn`]) read once per knot span (PF2626).
//!
//! A box's turn bound beside a pole reads the net's third-order partials over the box grown
//! to the pole's line. On a face of many knot spans across that line, every box's grown box
//! covers each span between the box and the line, so a grid of `n` spans read about `n²`
//! pieces: SolidCraft's round closed to a point at one end (601 spans) took 41 s to sample one
//! edge, all but 0.2 s of it in those pieces.
//!
//! [`Reach::partials`] is [`NurbsSurface::partials_over`] over the grown box, bit for bit: the
//! partials over the box's own first part along the line's normal direction, hulled with the
//! hull of the whole spans from there to the line. That hull is kept per range along the line,
//! which every box of that row reads, so each span is read once a row.
//!
//! **Why the bits are the same.** `partials_over` hulls its parts in order, each end by
//! `cmin`/`cmax` (`scx_num::interval`), which keep the earlier of two equal ends: the first
//! least of the sequence, the same however the sequence is grouped, as long as no end is NaN
//! (a NaN end is kept or dropped by where it falls). So parts are grouped only where their
//! order is kept, one part along the line, and only where no part has a NaN end; any other box
//! is enclosed whole, as before.

use std::collections::HashMap;
use std::sync::{Mutex, PoisonError};

use scx_base::hash::FixedState;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis};

use super::{Jet3, Pole};

/// The hulls of a row's whole spans, each from its first knot (its bits) to the pole's line;
/// `None` where a span's partials have no enclosure or an end that is NaN.
type Row = HashMap<u64, Option<Jet3>, FixedState>;

/// A grid's memo of its pole's grown boxes: [`Reach`] while the grid is built, nothing after
/// (and in a copy), where each box is enclosed whole.
#[derive(Debug)]
pub(super) struct Memo(Mutex<Option<Reach>>);

impl Memo {
    /// No memo: every box enclosed whole.
    pub(super) const fn none() -> Self {
        Self(Mutex::new(None))
    }

    /// An empty memo for boxes on `net`.
    pub(super) fn of(net: &NurbsSurface<3>) -> Self {
        Self(Mutex::new(Some(Reach::new(net))))
    }

    /// [`Reach::partials`] through the memo, or the grown box `[lo, hi]` enclosed whole.
    pub(super) fn partials(
        &self,
        net: &NurbsSurface<3>,
        lo: Point2,
        hi: Point2,
        pole: Pole,
    ) -> Option<Jet3> {
        let mut memo = self.0.lock().unwrap_or_else(PoisonError::into_inner);
        match memo.as_mut() {
            Some(r) => r.partials(net, lo, hi, pole),
            None => enclose(net, lo, hi),
        }
    }
}

impl Clone for Memo {
    fn clone(&self) -> Self {
        Self::none()
    }
}

/// `net`'s partials to the third order over the box `[lo, hi]`, about its middle, as a grid
/// reads them; `None` where they have no enclosure.
fn enclose(net: &NurbsSurface<3>, lo: Point2, hi: Point2) -> Option<Jet3> {
    net.partials_over::<3>(
        [Ivl::new(lo.x, hi.x), Ivl::new(lo.y, hi.y)],
        0,
        About::Middle,
    )
    .ok()
}

/// The rows read so far for one net, keyed by the pole (its axis and line) and the box's range
/// along the line.
#[derive(Debug)]
pub(super) struct Reach {
    /// The address of the net the rows are of: a box on any other net is enclosed whole.
    net: usize,
    rows: HashMap<(bool, u64, u64, u64), Row, FixedState>,
}

impl Reach {
    /// No rows yet, for `net`.
    pub(super) fn new(net: &NurbsSurface<3>) -> Self {
        Self {
            net: address(net),
            rows: HashMap::with_hasher(FixedState),
        }
    }

    /// `net.partials_over::<3>` over the box `[lo, hi]` grown to `pole`'s line (`lo` or `hi`
    /// lies on it), with `continuity` 0 and about the middle, or `None` where that errs.
    pub(super) fn partials(
        &mut self,
        net: &NurbsSurface<3>,
        lo: Point2,
        hi: Point2,
        pole: Pole,
    ) -> Option<Jet3> {
        let whole = |a: Point2, b: Point2| enclose(net, a, b);
        if address(net) != self.net
            || net.period(ParamAxis::U).is_some()
            || net.period(ParamAxis::V).is_some()
        {
            return whole(lo, hi);
        }
        let along_u = pole.axis == ParamAxis::U;
        let (across, along) = if along_u {
            ((lo.x, hi.x), (lo.y, hi.y))
        } else {
            ((lo.y, hi.y), (lo.x, hi.x))
        };
        let knots = net.knot_vector(pole.axis);
        let d = knots.domain();
        let inner = inside(knots, across.0, across.1);
        if !(across.0 >= d.min() && across.1 <= d.max())
            || inner.is_empty()
            || !one_part(net.knot_vector(pole.axis.opposite()), along)
        {
            return whole(lo, hi);
        }
        // The box from `a` to `b` across the line, at the box's range along it.
        let part = |a: f64, b: f64| {
            if along_u {
                (Point2::new(a, along.0), Point2::new(b, along.1))
            } else {
                (Point2::new(along.0, a), Point2::new(along.1, b))
            }
        };
        let key = (
            along_u,
            pole.at.to_bits(),
            along.0.to_bits(),
            along.1.to_bits(),
        );
        let row = self.rows.entry(key).or_default();
        let one = |a: f64, b: f64| {
            let (p, q) = part(a, b);
            whole(p, q).filter(|j| !has_nan(j))
        };
        let got = match (inner.first(), inner.last()) {
            // The line at the far end: the box's first part, then the spans to the line.
            (Some(&first), _) if pole.at == across.1 => {
                let rest = spans_to(row, knots, first, across.1, &one);
                one(across.0, first).zip(rest).map(|(h, r)| hull(&h, &r))
            }
            // The line at the near end: the spans from the line, then the box's last part.
            (_, Some(&last)) if pole.at == across.0 => {
                let rest = spans_to(row, knots, last, across.0, &one);
                rest.zip(one(last, across.1)).map(|(r, t)| hull(&r, &t))
            }
            _ => None,
        };
        got.or_else(|| whole(lo, hi))
    }
}

/// The hull of the whole spans between the knot `from` and the line at `to`, in the order
/// `partials_over` reads them, from `row` where it holds them and into it where not: each
/// span's hull with the next one's toward the line (the spans from a line at the near end
/// are read from the line, so there the hull grows in order).
fn spans_to(
    row: &mut Row,
    knots: &KnotVector,
    from: f64,
    to: f64,
    one: &impl Fn(f64, f64) -> Option<Jet3>,
) -> Option<Jet3> {
    if let Some(h) = row.get(&from.to_bits()) {
        return *h;
    }
    // The knots from `from` to the line, each window a span; read back from the first one
    // whose hull is kept (or the line).
    let ahead = to > from;
    let mut ks = if ahead {
        inside(knots, from, to)
    } else {
        inside(knots, to, from)
    };
    if !ahead {
        ks.reverse();
    }
    ks.insert(0, from);
    ks.push(to);
    let kept = ks
        .iter()
        .enumerate()
        .skip(1)
        .take(ks.len().saturating_sub(2))
        .find_map(|(k, x)| row.get(&x.to_bits()).map(|h| (k, *h)));
    let (stop, mut acc) = kept.map_or((ks.len() - 1, None), |(k, h)| (k, Some(h)));
    for w in ks.get(..=stop).unwrap_or_default().windows(2).rev() {
        let &[a, b] = w else { continue };
        let piece = if ahead { one(a, b) } else { one(b, a) };
        let h = match acc {
            None => piece,
            Some(rest) => piece
                .zip(rest)
                .map(|(p, r)| if ahead { hull(&p, &r) } else { hull(&r, &p) }),
        };
        row.insert(a.to_bits(), h);
        acc = Some(h);
    }
    acc.flatten()
}

/// The distinct knots strictly inside `(lo, hi)`, ascending.
fn inside(knots: &KnotVector, lo: f64, hi: f64) -> Vec<f64> {
    let k = knots.knots();
    let mut out: Vec<f64> = k
        .get(k.partition_point(|&x| x <= lo)..k.partition_point(|&x| x < hi))
        .unwrap_or_default()
        .to_vec();
    out.dedup();
    out
}

/// Whether `partials_over` reads the range `(a, b)` along `knots` as one part: no knot
/// strictly inside it, and not one point on a knot inside the domain (read from both sides).
fn one_part(knots: &KnotVector, (a, b): (f64, f64)) -> bool {
    let d = knots.domain();
    if a == b {
        return !(d.min() < a && a < d.max() && knots.multiplicity(a) > 0);
    }
    a < b && inside(knots, a, b).is_empty()
}

/// Whether any end of `j` is NaN.
fn has_nan(j: &Jet3) -> bool {
    (0..=3).any(|a| {
        (0..=3 - a).any(|b| {
            j.get(a, b)
                .is_some_and(|v| v.iter().any(|c| c.lo.is_nan() || c.hi.is_nan()))
        })
    })
}

/// The hull of two enclosures, `h`'s ends kept on ties (as `partials_over` hulls its parts).
fn hull(h: &Jet3, p: &Jet3) -> Jet3 {
    Jet3::from_fn(|a, b| match (h.get(a, b), p.get(a, b)) {
        (Some(x), Some(y)) => {
            let mut out = x;
            for (o, c) in out.iter_mut().zip(y) {
                *o = o.hull(c);
            }
            out
        }
        _ => [Ivl::new(0.0, 0.0); 3],
    })
}

fn address(net: &NurbsSurface<3>) -> usize {
    core::ptr::from_ref(net).addr()
}

#[cfg(test)]
mod tests {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    use super::*;

    /// A rational net of degree 3 by 2, `spans` spans along `u` and two along `v`, whose last
    /// row (or column, `along_v`) of control points is one point: a pole on that side.
    fn pole_net(spans: usize, along_v: bool) -> NurbsSurface<3> {
        let (n, m) = (spans + 3, 4);
        let mut points = Vec::new();
        let mut weights = Vec::new();
        for i in 0..n {
            for j in 0..m {
                let (s, t) = (i as f64 / (n - 1) as f64, j as f64 / (m - 1) as f64);
                let r = 1.0 - s;
                let a = 1.3 * t + 0.2 * scx_num::fmath::sin(7.0 * s);
                let p = [
                    r * scx_num::fmath::cos(a),
                    r * scx_num::fmath::sin(a),
                    s * s + 0.1 * t,
                ];
                points.push(p);
                weights.push(1.0 + 0.25 * ((i * 7 + j * 3) % 5) as f64);
            }
        }
        let mut ku = vec![0.0; 4];
        ku.extend((1..spans).map(|k| k as f64 / spans as f64));
        ku.extend([1.0; 4]);
        let kv = vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0];
        let (u, v) = (
            KnotVector::new(3, ku).unwrap(),
            KnotVector::new(2, kv).unwrap(),
        );
        if !along_v {
            return NurbsSurface::new(
                u,
                v,
                Net::new(n, m, points).unwrap(),
                Some(Net::new(n, m, weights).unwrap()),
            )
            .unwrap();
        }
        // The same net with `u` and `v` swapped: the pole on the last column.
        let mut tp = Vec::new();
        let mut tw = Vec::new();
        for j in 0..m {
            for i in 0..n {
                tp.push(points[i * m + j]);
                tw.push(weights[i * m + j]);
            }
        }
        NurbsSurface::new(
            v,
            u,
            Net::new(m, n, tp).unwrap(),
            Some(Net::new(m, n, tw).unwrap()),
        )
        .unwrap()
    }

    fn bits(j: &Jet3) -> Vec<u64> {
        let mut out = Vec::new();
        for a in 0..=3 {
            for b in 0..=3 - a {
                for c in j.get(a, b).unwrap() {
                    out.extend([c.lo.to_bits(), c.hi.to_bits()]);
                }
            }
        }
        out
    }

    /// PF2626: the memo's enclosure of each grown box is the box's own enclosure bit for bit,
    /// with the pole on either end of either axis, for boxes within one span or across many,
    /// one point wide, on a knot along the line (read whole) and repeated (read from the memo).
    #[test]
    fn a_grown_box_read_through_the_memo_is_its_own_enclosure_bit_for_bit() {
        let mut seed = 0x9e37_79b9_7f4a_7c15_u64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        for along_v in [false, true] {
            let net = pole_net(40, along_v);
            let axis = if along_v { ParamAxis::V } else { ParamAxis::U };
            for at in [0.0, 1.0] {
                let pole = Pole { axis, at };
                let mut memo = Reach::new(&net);
                let mut read = 0;
                for k in 0..400 {
                    // Across the line: a box inside one span, or many; along it: an arbitrary
                    // range, one of a few repeated rows, a point, or a point on the knot.
                    let (mut a, mut b) = (next(), next());
                    if k % 3 == 0 {
                        b = a + 0.01 * next();
                    }
                    if a > b {
                        (a, b) = (b, a);
                    }
                    let rows = [(0.0, 0.5), (0.5, 1.0), (0.1, 0.3), (0.5, 0.5), (0.25, 0.25)];
                    let (c, d) = if k % 4 == 0 {
                        rows[(k / 4) % rows.len()]
                    } else {
                        let (c, d) = (next(), next());
                        (c.min(d), c.max(d))
                    };
                    let (lo, hi) = if along_v {
                        (Point2::new(c, a), Point2::new(d, b))
                    } else {
                        (Point2::new(a, c), Point2::new(b, d))
                    };
                    let (glo, ghi) = pole.reach(lo, hi);
                    let own = net
                        .partials_over::<3>(
                            [Ivl::new(glo.x, ghi.x), Ivl::new(glo.y, ghi.y)],
                            0,
                            About::Middle,
                        )
                        .ok();
                    let got = memo.partials(&net, glo, ghi, pole);
                    assert_eq!(
                        own.as_ref().map(bits),
                        got.as_ref().map(bits),
                        "{along_v} {at} {k}"
                    );
                    read += usize::from(own.is_some());
                }
                assert!(read > 300, "{read}");
                let kept = memo
                    .rows
                    .values()
                    .flat_map(|r| r.values())
                    .flatten()
                    .count();
                assert!(kept > 40, "{kept} spans kept");
            }
        }
    }

    /// A box on another net than the memo's is enclosed whole.
    #[test]
    fn a_box_on_another_net_is_enclosed_whole() {
        let (one, two) = (pole_net(8, false), pole_net(9, false));
        let mut memo = Reach::new(&one);
        let pole = Pole {
            axis: ParamAxis::U,
            at: 1.0,
        };
        let (lo, hi) = (Point2::new(0.2, 0.1), Point2::new(1.0, 0.4));
        let own = two
            .partials_over::<3>(
                [Ivl::new(lo.x, hi.x), Ivl::new(lo.y, hi.y)],
                0,
                About::Middle,
            )
            .ok();
        let got = memo.partials(&two, lo, hi, pole);
        assert_eq!(own.as_ref().map(bits), got.as_ref().map(bits));
        assert!(memo.rows.is_empty());
    }
}
