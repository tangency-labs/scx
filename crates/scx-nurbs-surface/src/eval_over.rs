// Written for solidcorex. Apache-2.0.
//! The point `S(u, v)` over a scalar ([`Ranged`]): in `f64` the arithmetic of
//! [`NurbsSurface::point`], in an interval an enclosure of the surface over a parameter box.
//! `scx_nurbs::NurbsCurve::point_over` for the tensor product: each direction's parameter is
//! cut at its knots, each pair of pieces evaluated with the parameters clipped to it, and the
//! values joined, so a box crossing a knot never reads one piece's polynomial past its end.

use scx_num::trig::Ranged;
use scx_nurbs::{Approach, KnotVector};

use crate::{NurbsSurface, ParamAxis};

/// The scratch widths of the basis: 8 covers the degrees met in practice, 32 every degree
/// [`scx_nurbs::MAX_DEGREE`] allows.
const SMALL: usize = 8;
const FULL: usize = 32;

impl<const D: usize> NurbsSurface<D> {
    /// `S(u, v)` at `uv = [u, v]` over a scalar, on the pieces `side` picks at a knot of a
    /// point parameter. In `f64` the arithmetic of [`NurbsSurface::point`] (its bits where it
    /// succeeds, the non-finite values themselves where it fails); in an interval an enclosure
    /// of `S` over the box `u × v`, the end pieces continued outside the domain (taken into
    /// it by whole periods along a direction the surface repeats in). A parameter
    /// that is not finite gives [`Ranged::undefined`] in every coordinate.
    #[must_use]
    pub fn point_over<T: Ranged>(&self, uv: [T; 2], side: [Approach; 2]) -> [T; D] {
        self.over_pieces(uv, side, |u, v, wide| {
            if wide {
                self.point_piece::<T, FULL>(u, v)
            } else {
                self.point_piece::<T, SMALL>(u, v)
            }
        })
    }

    /// `S(u, v) - o` over a scalar: the basis sums to one, so it is the sum over the control
    /// points less `o`, each difference taken in `T`: of the stored `w P` less `w o` where there
    /// are weights, the numbers [`NurbsSurface::point`] reads.
    #[must_use]
    pub fn point_less<T: Ranged>(&self, uv: [T; 2], side: [Approach; 2], o: [f64; D]) -> [T; D] {
        self.over_pieces(uv, side, |u, v, wide| {
            if wide {
                self.piece_less::<T, FULL>(u, v, &o)
            } else {
                self.piece_less::<T, SMALL>(u, v, &o)
            }
        })
    }

    /// The join of `piece` over the pieces `uv` meets, each with the parameters clipped to it and
    /// whether a degree asks for the wide scratch; undefined where one of them is.
    fn over_pieces<T: Ranged>(
        &self,
        uv: [T; 2],
        side: [Approach; 2],
        piece: impl Fn((usize, T), (usize, T), bool) -> Option<[T; D]>,
    ) -> [T; D] {
        let undefined = [T::undefined(); D];
        let [u, v] = uv;
        let (Some(us), Some(vs)) = (
            self.parts(ParamAxis::U, u, side[0]),
            self.parts(ParamAxis::V, v, side[1]),
        ) else {
            return undefined;
        };
        let wide = self.degree(ParamAxis::U).max(self.degree(ParamAxis::V)) >= SMALL;
        let mut all: Option<[T; D]> = None;
        for &(su, u) in &us {
            for &(sv, v) in &vs {
                let Some(p) = piece((su, u), (sv, v), wide) else {
                    return undefined;
                };
                all = Some(all.map_or(p, |acc| join(acc, p)));
            }
        }
        all.unwrap_or(undefined)
    }

    /// The pieces of `axis` that `t` meets ([`pieces`]), `t` first taken into the domain by
    /// whole periods where the surface repeats along `axis` (a range across the domain's end
    /// in two parts). `None` for a range too many periods out for its copy to be told
    /// ([`NurbsSurface::copies_met`]).
    fn parts<T: Ranged>(&self, axis: ParamAxis, t: T, side: Approach) -> Option<Vec<(usize, T)>> {
        let kv = self.knot_vector(axis);
        if self.period(axis).is_none() {
            return pieces(kv, t, side);
        }
        let (lo, hi) = t.ends();
        if lo == hi {
            let (h, side) = self.home(axis, lo, side);
            let t = if h == lo { t } else { at_value(t, lo, h) };
            return pieces(kv, t, side);
        }
        if self.read_in_place(axis, lo, hi) {
            return pieces(kv, t, side);
        }
        // So far out that its copy is not told, a range moved by a count of turns can miss the
        // place it stands for: undefined, as `NurbsSurface::own_parts` has it.
        self.copies_met(axis, lo, lo)?;
        let domain = self.param_domain(axis);
        let Some(wrapped) = domain.wrapped(lo, hi) else {
            return pieces(kv, t, side);
        };
        // `t` itself is moved, not its range alone: a ring with derivatives keeps them. By
        // the copies `wrapped` took its parts from (PF2736 review: a floor of its own was a
        // copy off where the quotient rounds, and the parts then met no moved range).
        let (a, b) = kv.ends();
        let p = self.period(axis)?;
        let turns = domain.turns(lo)?;
        let moved = |k: f64| t + T::lift(-k) * T::lift(p);
        let mut out = Vec::new();
        // The part on the knots is read as it is (row PF9314): moved by a period that does not
        // meet the last knot, it misses the last spans.
        if !self.period_meets_knots(axis) && lo <= b && a <= hi {
            out.extend(pieces(kv, t.clip(a, b), side)?);
        }
        if hi - lo >= p {
            let whole = moved(turns).join(moved(turns + 1.0)).clip(a, b);
            out.extend(pieces(kv, whole, side)?);
            return Some(out);
        }
        for (k, (a, b)) in [turns, turns + 1.0].into_iter().zip(wrapped) {
            let part = moved(k);
            let (lo, hi) = part.ends();
            if lo <= b && a <= hi {
                out.extend(pieces(kv, part.clip(a, b), side)?);
            }
        }
        Some(out)
    }

    /// `S` on the pieces `(span u, span v)`, scratch width `N` above both degrees, in
    /// `tensor_point`'s order: per local row `t = Σ_j N_j(v) H[i][j]`, then `S += N_i(u) t`.
    fn point_piece<T: Ranged, const N: usize>(
        &self,
        (su, u): (usize, T),
        (sv, v): (usize, T),
    ) -> Option<[T; D]> {
        let (p, q) = (self.degree(ParamAxis::U), self.degree(ParamAxis::V));
        let nu: [T; N] = self.knot_vector(ParamAxis::U).values_over(su, u)?;
        let nv: [T; N] = self.knot_vector(ParamAxis::V).values_over(sv, v)?;
        let first = (su - p, sv - q);
        let (nu, nv) = (nu.get(..=p)?, nv.get(..=q)?);
        let o = self.origin([u, v], first);
        let Some((wp, w)) = self.weighted_points().zip(self.weights()) else {
            let point = |i, j| {
                let q = self.points().get(i, j)?;
                Some(about(q, 1.0, o))
            };
            return tensor(point, first, nu, nv).map(|s| moved(s, o));
        };
        let point = |i, j| Some(about(wp.get(i, j)?, *w.get(i, j)?, o));
        let s = tensor(point, first, nu, nv)?;
        let [sw] = tensor(|i, j| w.get(i, j).map(|&x| [T::lift(x)]), first, nu, nv)?;
        Some(moved(s.map(|x| x / sw), o))
    }

    /// `S - o` on the pieces `(span u, span v)` ([`NurbsSurface::point_less`]).
    fn piece_less<T: Ranged, const N: usize>(
        &self,
        (su, u): (usize, T),
        (sv, v): (usize, T),
        o: &[f64; D],
    ) -> Option<[T; D]> {
        let (p, q) = (self.degree(ParamAxis::U), self.degree(ParamAxis::V));
        let nu: [T; N] = self.knot_vector(ParamAxis::U).values_over(su, u)?;
        let nv: [T; N] = self.knot_vector(ParamAxis::V).values_over(sv, v)?;
        let first = (su - p, sv - q);
        let (nu, nv) = (nu.get(..=p)?, nv.get(..=q)?);
        let Some((wp, w)) = self.weighted_points().zip(self.weights()) else {
            let less = |i, j| Some(about(self.points().get(i, j)?, 1.0, Some(*o)));
            return tensor(less, first, nu, nv);
        };
        // the stored `w P` less `w o`, as [`NurbsSurface::point`] sums it: a `P` divided out of
        // it is rounded already, by its distance from the world's origin
        let less = |i, j| Some(about(wp.get(i, j)?, *w.get(i, j)?, Some(*o)));
        let s = tensor(less, first, nu, nv)?;
        let [sw] = tensor(|i, j| w.get(i, j).map(|&x| [T::lift(x)]), first, nu, nv)?;
        Some(s.map(|x| x / sw))
    }

    /// The local origin a box `uv` is evaluated about: the first control point of its piece,
    /// or none for a box of one point (an `f64` pair among them), which keeps
    /// [`NurbsSurface::point`]'s arithmetic. As the curve's (`scx_nurbs`, `eval_over`): the
    /// rational basis sums to one, so `S - o = sum R[i][j] (P[i][j] - o)` and every derivative
    /// is unchanged; the terms are then the size of the piece and not of its distance from the
    /// origin. Without it each basis interval's width, and its derivatives', is multiplied by
    /// `|P|`: an offset's rail 2000 mm out was halved for minutes (row PF7151).
    fn origin<T: Ranged>(&self, uv: [T; 2], (i, j): (usize, usize)) -> Option<[f64; D]> {
        let wide = uv.iter().any(|t| {
            let (lo, hi) = t.ends();
            lo < hi
        });
        if wide {
            self.points().get(i, j).copied()
        } else {
            None
        }
    }
}

/// The point `q` (weighted by `w`) less `w o`, taken in `T` (so enclosed); `q` for no `o`.
// perf: one subtraction (and, weighted, one product) a coordinate of each control point of a
// box's piece.
fn about<T: Ranged, const D: usize>(q: &[f64; D], w: f64, o: Option<[f64; D]>) -> [T; D] {
    let mut r = q.map(T::lift);
    if let Some(o) = o {
        for (x, &b) in r.iter_mut().zip(&o) {
            *x = if w == 1.0 {
                *x - T::lift(b)
            } else {
                *x - T::lift(w) * T::lift(b)
            };
        }
    }
    r
}

/// `s + o`, or `s` for no `o`.
fn moved<T: Ranged, const D: usize>(mut s: [T; D], o: Option<[f64; D]>) -> [T; D] {
    if let Some(o) = o {
        for (x, &b) in s.iter_mut().zip(&o) {
            *x = *x + T::lift(b);
        }
    }
    s
}

/// `t`, whose value is the one point `from`, with the value `to` and its own derivatives.
fn at_value<T: Ranged>(t: T, from: f64, to: f64) -> T {
    (T::lift(to) + (t - T::lift(from))).clip(to, to)
}

/// `Σ_i nu[i] Σ_j nv[j] net[first + (i, j)]`, inner sum first.
fn tensor<T: Ranged, const D: usize>(
    net: impl Fn(usize, usize) -> Option<[T; D]>,
    (i0, j0): (usize, usize),
    nu: &[T],
    nv: &[T],
) -> Option<[T; D]> {
    let zero = T::lift(0.0);
    let mut s = [zero; D];
    for (i, &a) in nu.iter().enumerate() {
        let mut t = [zero; D];
        for (j, &b) in nv.iter().enumerate() {
            let q = net(i0 + i, j0 + j)?;
            for (t, x) in t.iter_mut().zip(q) {
                *t = *t + b * x;
            }
        }
        for (s, t) in s.iter_mut().zip(t) {
            *s = *s + a * t;
        }
    }
    Some(s)
}

/// The knot spans `u` meets, each with `u` clipped to it (the end spans unclipped outward);
/// the one span `side` picks for a point. `None` where `u` is not a finite, ordered range.
fn pieces<T: Ranged>(kv: &KnotVector, u: T, side: Approach) -> Option<Vec<(usize, T)>> {
    let (lo, hi) = u.ends();
    if !(lo.is_finite() && hi.is_finite() && lo <= hi) {
        return None;
    }
    let first = kv.span(lo, side).ok()?;
    if lo == hi {
        return Some(vec![(first, u)]);
    }
    let last = kv.span(hi, side).ok()?;
    let (low, high) = kv.ends();
    let knots = kv.knots();
    let mut out = Vec::new();
    for span in first..=last {
        let (&a, &b) = (knots.get(span)?, knots.get(span + 1)?);
        if a >= b {
            continue;
        }
        let a = if a <= low { f64::NEG_INFINITY } else { a };
        let b = if b >= high { f64::INFINITY } else { b };
        out.push((span, u.clip(a, b)));
    }
    Some(out)
}

fn join<T: Ranged, const D: usize>(mut a: [T; D], b: [T; D]) -> [T; D] {
    for (x, y) in a.iter_mut().zip(b) {
        *x = x.join(y);
    }
    a
}

#[cfg(test)]
mod tests {
    use scx_num::interval::Ivl;
    use scx_num::jet::Jet2;
    use scx_nurbs::{Approach, KnotVector};

    use crate::{Net, NurbsSurface};

    /// A biquadratic-by-cubic patch with an interior knot each way, `eval`'s test patch.
    fn patch(rational: bool) -> NurbsSurface<3> {
        let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.25, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let (rows, cols) = (4_u32, 5_u32);
        let mut points = Vec::new();
        let mut weights = Vec::new();
        for i in 0..rows {
            for j in 0..cols {
                let (x, y) = (f64::from(i), f64::from(j));
                points.push([x, y, 0.25 * x * y - 0.5 * y + f64::from((i + j) % 3)]);
                weights.push(1.0 + 0.5 * f64::from((i * 3 + j) % 4));
            }
        }
        let w = rational.then(|| Net::new(4, 5, weights).unwrap());
        NurbsSurface::new(u, v, Net::new(4, 5, points).unwrap(), w).unwrap()
    }

    const SIDES: [[Approach; 2]; 2] = [
        [Approach::Above, Approach::Below],
        [Approach::Below, Approach::Above],
    ];

    /// In `f64`, `point_over` is `point` bit for bit, at knots from each side and outside the
    /// domain.
    #[test]
    fn point_over_is_point_in_f64() {
        for rational in [false, true] {
            let s = patch(rational);
            for k in -2..=18 {
                for l in -2..=18 {
                    let uv = [f64::from(k) / 16.0, f64::from(l) / 16.0];
                    for side in SIDES {
                        let want = s.point(uv, side).unwrap();
                        let got = s.point_over(uv, side);
                        assert_eq!(got.map(f64::to_bits), want.map(f64::to_bits), "{uv:?}");
                    }
                }
            }
        }
    }

    /// In an interval, `point_over` holds every point of the box, boxes crossing knots
    /// included; a box that is not finite gives the whole line.
    #[test]
    fn point_over_encloses_the_box() {
        for rational in [false, true] {
            let s = patch(rational);
            for (u0, u1, v0, v1) in [
                (0.1, 0.2, 0.1, 0.2),
                (0.4, 0.6, 0.2, 0.3),
                (0.0, 1.0, 0.0, 1.0),
                (0.45, 0.5, 0.25, 0.25),
            ] {
                let got = s.point_over([Ivl::new(u0, u1), Ivl::new(v0, v1)], SIDES[0]);
                for a in 0..=10 {
                    for b in 0..=10 {
                        let u = u0 + (u1 - u0) * f64::from(a) / 10.0;
                        let v = v0 + (v1 - v0) * f64::from(b) / 10.0;
                        for side in SIDES {
                            let p = s.point([u, v], side).unwrap();
                            for (g, x) in got.iter().zip(p) {
                                assert!(g.lo <= x && x <= g.hi, "{u} {v}: {g:?} {x}");
                            }
                        }
                    }
                }
            }
            let bad = s.point_over([Ivl::new(0.0, f64::INFINITY), Ivl::from(0.5)], SIDES[0]);
            assert!(bad.iter().all(|g| g.lo == f64::NEG_INFINITY));
            assert!(
                s.point_over([f64::NAN, 0.5], SIDES[0])
                    .iter()
                    .all(|x| x.is_nan())
            );
        }
    }

    /// An enclosure is the patch's size, not its distance from the origin: a box's points and
    /// derivatives 2000 mm out are enclosed as tightly as at the origin, and hold the surface.
    #[test]
    fn enclosures_do_not_grow_with_the_distance_from_the_origin() {
        let o = [2000.0, -1250.0, 600.0];
        for rational in [false, true] {
            let near = patch(rational);
            let kv = |axis| near.knot_vector(axis).clone();
            let points = near.points().points().iter().map(|q| {
                let mut q = *q;
                for (x, d) in q.iter_mut().zip(o) {
                    *x += d;
                }
                q
            });
            let far = NurbsSurface::new(
                kv(crate::ParamAxis::U),
                kv(crate::ParamAxis::V),
                Net::new(4, 5, points.collect()).unwrap(),
                near.weights().cloned(),
            )
            .unwrap();
            for (u, v, h) in [(0.1, 0.4, 1e-4), (0.45, 0.2, 0.1), (0.6, 0.0, 1e-3)] {
                let wide = |s: &NurbsSurface<3>| {
                    let t = Jet2::variable(Ivl::new(u, u + h));
                    let w = Jet2::lift_ivl(Ivl::new(v, v + h));
                    let j = s.point_over([t, w], SIDES[0]);
                    [j.map(|x| x.f), j.map(|x| x.d1), j.map(|x| x.d2)]
                };
                for (n, f) in wide(&near).iter().zip(wide(&far)) {
                    for (n, f) in n.iter().zip(f) {
                        let (n, f) = (n.hi - n.lo, f.hi - f.lo);
                        assert!(f <= 2.0 * n + 1e-8, "{u} {v} {h}: {n} {f}");
                    }
                }
                let got = far.point_over([Ivl::new(u, u + h), Ivl::new(v, v + h)], SIDES[0]);
                for k in 0..=8 {
                    let s = h * f64::from(k) / 8.0;
                    let p = far.point([u + s, v + s], SIDES[0]).unwrap();
                    assert!(got.iter().zip(p).all(|(g, x)| g.lo <= x && x <= g.hi));
                }
            }
        }
    }

    /// A parameter a period away keeps its derivatives: a jet past the cut is the jet of the
    /// same place in the domain, at a point, over a range inside, across the cut and over
    /// more than a period (PF717: they were lost, and an offset there had no normal).
    #[test]
    fn a_jet_past_the_cut_keeps_its_derivatives() {
        let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let ring = [[2.0, 0.0], [2.0, 3.0], [-2.0, 3.0], [-2.0, 0.0], [2.0, 0.0]];
        let points = ring
            .iter()
            .flat_map(|&[x, y]| [0.0, 1.0].map(|z| [x, y, z]))
            .collect();
        let open = NurbsSurface::new(u, v, Net::new(5, 2, points).unwrap(), None).unwrap();
        let closed = open.clone().with_period(crate::ParamAxis::U).unwrap();
        let at = |s: &NurbsSurface<3>, lo: f64, hi: f64| {
            let t = Jet2::variable(Ivl::new(lo, hi));
            s.point_over([t, Jet2::lift_ivl(Ivl::from(0.5))], SIDES[0])
        };
        let within = |got: &[Jet2; 3], want: &[Jet2; 3], what: &str| {
            for (g, w) in got.iter().zip(want) {
                for (g, w) in [(g.f, w.f), (g.d1, w.d1), (g.d2, w.d2)] {
                    assert!(
                        g.lo <= w.lo + 1e-12 && w.hi <= g.hi + 1e-12,
                        "{what}: {g:?} {w:?}"
                    );
                }
            }
        };
        for (lo, hi) in [(0.25, 0.25), (1.5, 1.5), (0.25, 0.5), (1.25, 2.75)] {
            let want = at(&open, lo, hi);
            for turn in [-6.0, -3.0, 3.0] {
                let got = at(&closed, lo + turn, hi + turn);
                within(&got, &want, "moved");
                within(&want, &got, "no wider");
            }
        }
        // A rounding below the start is the start.
        within(
            &at(&closed, -2e-300, -2e-300),
            &at(&open, 0.0, 0.0),
            "start",
        );
        // Across the cut, and round more than once.
        for (lo, hi) in [(-0.5, 0.25), (2.75, 3.5), (-0.5, 3.5)] {
            let got = at(&closed, lo, hi);
            for k in 0..=40 {
                let t = lo + (hi - lo) * f64::from(k) / 40.0;
                let t = t.rem_euclid(3.0);
                within(&got, &at(&open, t, t), "across");
            }
        }
    }

    /// A range across the cut on the furthest copy that is told holds the surface on both
    /// sides of it; a range further out is the whole line, not a box that can miss the surface.
    #[test]
    fn a_range_too_many_periods_out_is_undefined() {
        let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let ring = [[5.0, 0.0], [-1.0, 4.0], [-5.0, -3.0], [5.0, 0.0]];
        let points = (ring.iter())
            .flat_map(|&[x, y]| [0.0, 1.0].map(|z| [x, y, z]))
            .collect();
        let s = NurbsSurface::new(u, v, Net::new(4, 2, points).unwrap(), None)
            .unwrap()
            .with_period(crate::ParamAxis::U)
            .unwrap();
        let over = |lo: f64, hi: f64| s.point_over([Ivl::new(lo, hi), Ivl::from(0.5)], SIDES[0]);
        let furthest = 3.0 * (1_u64 << 50) as f64;
        for start in [furthest, -furthest] {
            let got = over(start + 2.5, start + 3.5);
            for t in [2.5, 3.0, 0.0, 0.5] {
                let p = s.point([t, 0.5], SIDES[0]).unwrap();
                let held = got.iter().zip(p).all(|(g, x)| g.lo <= x && x <= g.hi);
                assert!(held, "{start} {t}: {got:?} {p:?}");
            }
        }
        for start in [2.0 * furthest, -2.0 * furthest, 1e6 * furthest] {
            let got = over(start, start + start.abs() * 1e-15);
            assert!(got.iter().all(|g| g.lo == f64::NEG_INFINITY), "{got:?}");
        }
    }
}
