// Written for solidcorex. Apache-2.0.
//! Whether a surface turns across one of its full knot lines: the pin's
//! `fillet_section::station::knot_line_turns` (#25322, #21547).
//!
//! A knot of multiplicity the degree puts the line on a control row `i` (the row before the
//! knot's first place in the knot vector). The surface is G1 across it exactly where
//! `det[R_{i-1}, R_i, R_{i+1}, R_i']` vanishes along the line, `R` the rows as homogeneous
//! curves in the other parameter and `'` along it (rational nets too): on each of the line's
//! spans a polynomial of degree under `4 q`, which `4 q` points decide. The line turns on a
//! span where the determinant, enclosed in interval arithmetic from the stored net, holds no
//! zero at one of them. A knot past the degree's multiplicity parts the surface, and a row
//! the net lacks is taken as turning. A knot under the degree's multiplicity does not turn.

use scx_num::interval::Ivl;
use scx_nurbs::Approach;

use crate::enclose::ders_basis;
use crate::surface::line_on;
use crate::{NurbsSurface, ParamAxis};

impl NurbsSurface<3> {
    /// Whether the surface turns across its knot line at `knot` of `axis` (a line of constant
    /// `axis` parameter), on the span of the line holding `at`, the other parameter (module
    /// docs). A turn is certified: `true` only where the determinant's enclosure holds no
    /// zero at a sample, or the line parts the net (a knot past the degree, or a row the net
    /// lacks). The pin's `knot_line_turns`. The knots are searched, not walked: a net of many knots
    /// is asked at each line a trace crosses.
    #[must_use]
    pub fn turns_across(&self, axis: ParamAxis, knot: f64, at: f64) -> bool {
        let other = match axis {
            ParamAxis::U => ParamAxis::V,
            ParamAxis::V => ParamAxis::U,
        };
        let (kv, p) = (self.knots(axis), self.degree(axis));
        // along a direction with a period the line may be a copy's, or the cut between two copies
        // (row PF7502): there the last row is the first of the next copy
        let own = match self.period(axis) {
            None => knot,
            Some(p) => match self.own_knot(axis, p, knot) {
                Some(own) => own,
                // which knot it is a copy of cannot be told: no turn is certified
                None => return false,
            },
        };
        let cut = self.period(axis).is_some()
            && self.knot_vector(axis).is_clamped()
            && own == self.knot_vector(axis).ends().1;
        let knot = own;
        let first = before(kv, |x| x < knot);
        let m = before(kv, |x| x <= knot) - first;
        if m < p {
            return false;
        }
        if m > p && !cut {
            return true;
        }
        let count = kv.len().saturating_sub(p + 1);
        let Some(i) = first.checked_sub(1).filter(|_| m > 0) else {
            return true;
        };
        if i == 0 || (i + 1 >= count && !cut) || count < 3 {
            return true;
        }
        let next = if cut { 1 } else { i + 1 };
        let (ov, q) = (self.knots(other), self.degree(other));
        // the row's span on the copy `at` is on; where that cannot be told, no turn is certified
        let Some(kk) = self.row_span(other, at, Approach::Above).map(|s| s.span) else {
            return false;
        };
        let (Some(&a), Some(&b)) = (ov.get(kk), ov.get(kk + 1)) else {
            return true;
        };
        if a >= b {
            return false;
        }
        let rational = self.weighted_points().zip(self.weights());
        // the homogeneous control point of row `row` along `axis`, `j` along the other
        let cp = |row: usize, j: usize| -> Option<[Ivl; 4]> {
            let (r, c) = match axis {
                ParamAxis::U => (row, j),
                ParamAxis::V => (j, row),
            };
            let (pt, w) = match rational {
                Some((wp, wn)) => (*wp.get(r, c)?, *wn.get(r, c)?),
                None => (*self.points().get(r, c)?, 1.0),
            };
            Some([pt[0], pt[1], pt[2], w].map(Ivl::from))
        };
        let w = q + 1;
        let mut ders = vec![Ivl::from(0.0); w * w];
        let mut work = vec![Ivl::from(0.0); w * w + 4 * w];
        let samples = 4 * q.max(1);
        let add = |acc: [Ivl; 4], n: Ivl, p: [Ivl; 4]| -> [Ivl; 4] {
            let ([a0, a1, a2, a3], [p0, p1, p2, p3]) = (acc, p);
            [a0 + n * p0, a1 + n * p1, a2 + n * p2, a3 + n * p3]
        };
        for l in 0..samples {
            #[allow(clippy::cast_precision_loss, reason = "a few samples")]
            let t = a + (b - a) * (l as f64 + 0.5) / samples as f64;
            ders_basis(ov, kk, q, 1, Ivl::from(t), &mut ders, &mut work);
            let zero = [Ivl::from(0.0); 4];
            let [mut before, mut on, mut after, mut along] = [zero; 4];
            for jj in 0..w {
                let (Some(&nb), Some(&nd)) = (ders.get(jj), ders.get(w + jj)) else {
                    return true;
                };
                let j = kk + jj - q;
                let (Some(pb), Some(po), Some(pa)) = (cp(i - 1, j), cp(i, j), cp(next, j)) else {
                    return true;
                };
                before = add(before, nb, pb);
                on = add(on, nb, po);
                after = add(after, nb, pa);
                along = add(along, nd, po);
            }
            // det[R_{i-1}, R_i, R_{i+1}, R_i'] = det[R_i, R_i - R_{i-1}, R_{i+1} - R_i, R_i']
            let det = det4(&[on, sub4(on, before), sub4(after, on), along]);
            if !det.is_finite() || det.mig() > 0.0 {
                return true;
            }
        }
        false
    }

    /// The net's own knot whose line on some copy of the surface is at `at`, along `axis` of period `p`,
    /// as [`NurbsSurface::knot_lines`] writes the lines; `at` itself where none is. `None` where the
    /// copy cannot be told ([`NurbsSurface::copies_met`]).
    fn own_knot(&self, axis: ParamAxis, p: f64, at: f64) -> Option<f64> {
        let (a, b) = self.knot_vector(axis).ends();
        let kv = self.knots(axis);
        let inner = kv
            .get(before(kv, |k| k <= a)..before(kv, |k| k < b))
            .unwrap_or_default();
        let own = self
            .copies_met(axis, at.next_down(), at.next_up())?
            .find_map(|m| {
                let line = |k: f64| line_on([a, b], p, k, m as f64);
                let next = inner.get(before(inner, |k| line(k) < at)).copied();
                // the place the copy meets the next is rounded another way, so it is asked by itself
                next.into_iter().chain([b]).find(|&k| line(k) == at)
            });
        Some(own.unwrap_or(at))
    }
}

/// How many of the ordered `knots` come before the first that is not `under`, by halving.
fn before(knots: &[f64], under: impl Fn(f64) -> bool) -> usize {
    knots.partition_point(|&k| {
        #[cfg(test)]
        tests::read_one();
        under(k)
    })
}

/// `a - b`, by components.
fn sub4(a: [Ivl; 4], b: [Ivl; 4]) -> [Ivl; 4] {
    let ([a0, a1, a2, a3], [b0, b1, b2, b3]) = (a, b);
    [a0 - b0, a1 - b1, a2 - b2, a3 - b3]
}

/// The determinant of the 4 x 4 matrix of columns `m`, by cofactors along the first.
fn det4(m: &[[Ivl; 4]; 4]) -> Ivl {
    let [[a0, a1, a2, a3], b, c, d] = *m;
    // the 3 x 3 minor of columns b, c, d without row r
    let minor = |r: usize| -> Ivl {
        let keep = |v: [Ivl; 4]| -> [Ivl; 3] {
            let [v0, v1, v2, v3] = v;
            match r {
                0 => [v1, v2, v3],
                1 => [v0, v2, v3],
                2 => [v0, v1, v3],
                _ => [v0, v1, v2],
            }
        };
        let ([b0, b1, b2], [c0, c1, c2], [d0, d1, d2]) = (keep(b), keep(c), keep(d));
        b0 * (c1 * d2 - c2 * d1) - b1 * (c0 * d2 - c2 * d0) + b2 * (c0 * d1 - c1 * d0)
    };
    a0 * minor(0) - a1 * minor(1) + a2 * minor(2) - a3 * minor(3)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Net;
    use scx_nurbs::KnotVector;
    use std::sync::{Mutex, PoisonError};
    use std::thread::{ThreadId, current};

    /// The knots [`before`] has read on the thread that counts them.
    static READ: Mutex<Option<(ThreadId, usize)>> = Mutex::new(None);

    /// A knot is read.
    pub(super) fn read_one() {
        let mut read = READ.lock().unwrap_or_else(PoisonError::into_inner);
        if let Some((_, n)) = read.as_mut().filter(|r| r.0 == current().id()) {
            *n += 1;
        }
    }

    /// The knots read since the last call on this thread, counted from now on here.
    fn read_since() -> usize {
        let mut read = READ.lock().unwrap_or_else(PoisonError::into_inner);
        read.replace((current().id(), 0)).map_or(0, |r| r.1)
    }

    /// A line of a net of many knots is found by halving, on the net's own copy and on others: 16 times
    /// the knots read four more at each of the few searches, and every simple line answers as a short
    /// net's does.
    #[test]
    fn a_line_among_many_knots_is_found_by_halving() {
        let net = |n: usize, closed: bool| {
            let mut knots = vec![0.0; 3];
            knots.extend((1..n).map(|k| k as f64 / n as f64));
            knots.extend([1.0; 3]);
            let rows = (0..n + 2).map(|k| {
                let x = if closed && k == n + 1 { 0.0 } else { k as f64 };
                vec![[x, 0.0, 0.01 * x * x, 1.0], [x, 1.0, 0.01 * x * x, 1.0]]
            });
            let s = surface(rows.collect(), 2, knots);
            if closed {
                s.with_period(ParamAxis::U).unwrap()
            } else {
                s
            }
        };
        let most = |n: usize, closed: bool| {
            let s = net(n, closed);
            let laps: &[f64] = if closed { &[0.0, 1.0, -2.0] } else { &[0.0] };
            let mut most = 0;
            for lap in laps {
                for k in 1..n {
                    read_since();
                    assert!(!s.turns_across(ParamAxis::U, k as f64 / n as f64 + lap, 0.5));
                    most = most.max(read_since());
                }
            }
            most
        };
        for (closed, searches) in [(false, 2), (true, 10)] {
            let (few, many) = (most(256, closed), most(4096, closed));
            assert!(
                few > 0 && many <= few + 5 * searches,
                "{closed}: {few}, {many}"
            );
        }
    }

    fn surface(rows: Vec<Vec<[f64; 4]>>, degree: usize, knots: Vec<f64>) -> NurbsSurface<3> {
        let (nr, nc) = (rows.len(), rows.first().map_or(0, Vec::len));
        let flat: Vec<[f64; 4]> = rows.into_iter().flatten().collect();
        let rational = flat.iter().any(|p| p[3] != 1.0);
        let u = KnotVector::new(degree, knots).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        if rational {
            let wp = flat.iter().map(|p| [p[0], p[1], p[2]]).collect();
            let wn = flat.iter().map(|p| p[3]).collect();
            NurbsSurface::from_homogeneous(
                u,
                v,
                Net::new(nr, nc, wp).unwrap(),
                Net::new(nr, nc, wn).unwrap(),
            )
            .unwrap()
        } else {
            let pts = flat.iter().map(|p| [p[0], p[1], p[2]]).collect();
            NurbsSurface::new(u, v, Net::new(nr, nc, pts).unwrap(), None).unwrap()
        }
    }

    /// The pin's `a_knot_line_turns_only_where_the_face_does`: a rational cylinder's quarter
    /// knot (multiplicity 2 on degree 2, G1) does not turn, at any v; a roof whose two planes
    /// meet at the knot turns, down to a ridge 1e-9 high (a turn of 4e-9, the order of a
    /// drafted wall fit's, #21547); a flat roof does not; a knot under the degree's
    /// multiplicity never does.
    #[test]
    fn a_knot_line_turns_only_where_the_face_does() {
        let w = core::f64::consts::FRAC_1_SQRT_2;
        // homogeneous (w P, w) columns along v
        let col =
            |x: f64, y: f64, wt: f64| vec![[x * wt, y * wt, 0.0, wt], [x * wt, y * wt, wt, wt]];
        let cylinder = surface(
            vec![
                col(1.0, 0.0, 1.0),
                col(1.0, 1.0, w),
                col(0.0, 1.0, 1.0),
                col(-1.0, 1.0, w),
                col(-1.0, 0.0, 1.0),
            ],
            2,
            vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0],
        );
        for v in [0.0, 0.3, 1.0] {
            assert!(!cylinder.turns_across(ParamAxis::U, 0.5, v), "{v}");
        }
        let roof = |h: f64, degree: usize| {
            let row = |x: f64, z: f64| vec![[x, 0.0, z, 1.0], [x, 1.0, z, 1.0]];
            let (rows, knots) = if degree == 1 {
                (
                    vec![row(0.0, 0.0), row(0.5, h), row(1.0, 0.0)],
                    vec![0.0, 0.0, 0.5, 1.0, 1.0],
                )
            } else {
                (
                    vec![
                        row(0.0, 0.0),
                        row(0.25, 0.5 * h),
                        row(0.5, h),
                        row(0.75, 0.5 * h),
                        row(1.0, 0.0),
                    ],
                    vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0],
                )
            };
            surface(rows, degree, knots)
        };
        for degree in [1, 2] {
            assert!(
                roof(0.5, degree).turns_across(ParamAxis::U, 0.5, 0.5),
                "{degree}"
            );
            assert!(
                roof(1.0e-9, degree).turns_across(ParamAxis::U, 0.5, 0.5),
                "{degree}"
            );
            assert!(
                !roof(0.0, degree).turns_across(ParamAxis::U, 0.5, 0.5),
                "{degree}"
            );
        }
        // a simple knot of a degree-2 net is C1 there
        let smooth = surface(
            [0.0, 0.3, 0.7, 1.0]
                .iter()
                .map(|&x| vec![[x, 0.0, x * x, 1.0], [x, 1.0, x * x, 1.0]])
                .collect(),
            2,
            vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0],
        );
        assert!(!smooth.turns_across(ParamAxis::U, 0.5, 0.5));
        // the cut of a square tube turns, as its corners do on every copy; a tube's whose ends
        // lie in one plane does not, though its corners do (row PF7502)
        let tube = |ring: &[[f64; 2]]| {
            let n = (ring.len() - 1) as f64;
            let mut knots = vec![0.0];
            knots.extend((0..ring.len()).map(|k| k as f64 / n));
            knots.push(1.0);
            let rows = ring
                .iter()
                .map(|&[x, y]| vec![[x, y, 0.0, 1.0], [x, y, 1.0, 1.0]]);
            surface(rows.collect(), 1, knots)
                .with_period(ParamAxis::U)
                .unwrap()
        };
        let corner = tube(&[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]]);
        let flat = tube(&[[0.5, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 0.0], [0.5, 0.0]]);
        for cut in [0.0, 1.0, 2.0, -1.0] {
            assert!(corner.turns_across(ParamAxis::U, cut, 0.5), "{cut}");
            assert!(!flat.turns_across(ParamAxis::U, cut, 0.5), "{cut}");
            assert!(flat.turns_across(ParamAxis::U, cut + 0.25, 0.5), "{cut}");
        }
    }

    /// A net with a period both ways whose line at `0.5` of `u` turns on the first of its two
    /// spans of `v` only: every copy of `v` answers as the net's own does (row PF7502).
    #[test]
    fn a_turn_is_read_on_the_other_directions_copy_too() {
        // rows of u, of which three stand on one line at every place of v but the first span's middle
        let row = |x: f64, y: f64, bump: f64| -> Vec<[f64; 3]> {
            [0.0, 1.0, 2.0, 1.0, 0.0]
                .iter()
                .enumerate()
                .map(|(j, &z)| [x, if j == 1 { y + bump } else { y }, z])
                .collect()
        };
        let rows = [
            row(0.0, 5.0, 0.0),
            row(-1.0, 0.0, 0.0),
            row(0.0, 0.0, 0.5),
            row(1.0, 0.0, 0.0),
            row(0.0, 5.0, 0.0),
        ];
        let s = NurbsSurface::new(
            KnotVector::new(1, vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0]).unwrap(),
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap(),
            Net::new(5, 5, rows.concat()).unwrap(),
            None,
        )
        .unwrap()
        .with_period(ParamAxis::U)
        .unwrap()
        .with_period(ParamAxis::V)
        .unwrap();
        for (s, axis) in [(s.clone(), ParamAxis::U), (s.swapped(), ParamAxis::V)] {
            for lap in [0.0, 1.0, -1.0] {
                for line in [0.5, 1.5, -0.5] {
                    assert!(s.turns_across(axis, line, lap + 0.25), "{lap} {line}");
                    assert!(!s.turns_across(axis, line, lap + 0.75), "{lap} {line}");
                }
            }
            // too many periods out for the copy to be told: neither span is known to turn there
            let far = (1_u64 << 50) as f64 + 1.0;
            for at in [far + 0.25, far + 0.75, 0.75 - far, f64::NAN] {
                assert!(!s.turns_across(axis, 0.5, at), "{at}");
            }
            assert!(!s.turns_across(axis, far + 0.5, 0.25));
        }
    }
}
