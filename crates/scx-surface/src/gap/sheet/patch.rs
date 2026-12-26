// Written for solidcorex. Apache-2.0.
//! One polynomial piece of a net, kept for every block that reads it (row `PF9336`).
//!
//! The blocks of a gap between two nets ([`super::difference`]) lie many to a knot cell, and each
//! was taken out of the net's own knots by blossoms, in intervals. Here a knot cell's Bernstein
//! points are found once, about a corner of the cell, and a box in it is read from them: the
//! coefficient `k` of a polynomial of degree `p` over `[a, b]` is its blossom at `p - k` copies of
//! `a` and `k` of `b`, and the blossom of Bernstein coefficients `c_i` at `t_1 .. t_p` is
//! `sum_i c_i e_i`, `e_i` the coefficient of `x^i` in the product of the `(1 - t_j) + t_j x`. The
//! factors `e_i` are a small matrix each way, enclosed in intervals; the points are taken through
//! it in floating point, its width and the rounding carried in one bound a form ([`Bounded`]).

use std::collections::HashMap;

use scx_algo::bernstein::{Bernstein2, Bounded};
use scx_num::certified::gamma;
use scx_num::interval::{Ivl, round_down, round_up};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::super::compose::box_net;
use super::difference::{bounded, paces, positive};
use super::form::raised;

/// Homogeneous forms: `x`, `y` and `z` about some point, and the weight.
pub(super) type Forms = [Bounded; 4];

/// The polynomial of a net on one of its knot cells.
pub(super) struct Patch {
    /// The box its forms are over, the knot cell and what is asked past it.
    over: [(f64, f64); 2],
    /// The point its forms are about.
    origin: [f64; 3],
    forms: Forms,
    /// Bounds of `|T_u|` and `|T_v|` over the box; `None` where a weight is not proved positive.
    pub pace: Option<[f64; 2]>,
}

/// The four forms of degrees `(du, dv)` with these coefficients, row by row.
fn forms(du: usize, dv: usize, c: &[[Ivl; 4]]) -> Option<Forms> {
    let of = |of: fn(&[Ivl; 4]) -> Ivl| {
        let c: Vec<Ivl> = c.iter().map(of).collect();
        bounded(du, dv, &c)
    };
    Some([of(|h| h[0])?, of(|h| h[1])?, of(|h| h[2])?, of(|h| h[3])?])
}

impl Patch {
    /// The polynomial of `n` on the spans `(su, sv)`, over that knot cell and `past` it each way.
    fn of(n: &NurbsSurface<3>, (su, sv): (usize, usize), past: [f64; 2]) -> Option<Self> {
        let span = |axis: ParamAxis, s: usize, past: f64| {
            let k = n.knots(axis);
            let (lo, hi) = (*k.get(s)?, *k.get(s + 1)?);
            Some(if past > 0.0 {
                (round_down(lo - past), round_up(hi + past))
            } else {
                (lo, hi)
            })
        };
        let over = [
            span(ParamAxis::U, su, past[0])?,
            span(ParamAxis::V, sv, past[1])?,
        ];
        let [cu, cv] = over.map(|(a, b)| (Ivl::from(a), Ivl::from(b)));
        let net = box_net(n, (su, sv), (cu, cv))?;
        let &[x, y, z, w] = net.first()?.first()?;
        if !positive(w) {
            return None;
        }
        let origin = [x, y, z].map(|x| (x / w).mid());
        let [ox, oy, oz] = origin.map(Ivl::from);
        let net: Vec<Vec<[Ivl; 4]>> = net
            .iter()
            .map(|r| {
                r.iter()
                    .map(|&[x, y, z, w]| [x - w * ox, y - w * oy, z - w * oz, w])
                    .collect()
            })
            .collect();
        let (du, dv) = (n.degree(ParamAxis::U), n.degree(ParamAxis::V));
        let whole: Vec<[Ivl; 4]> = net.iter().flatten().copied().collect();
        Some(Self {
            over,
            origin,
            forms: forms(du, dv, &whole)?,
            pace: paces(&net, over.map(|(a, b)| b - a).into()),
        })
    }

    /// The parameters `x` of direction `i` in `[0, 1]` over the box.
    pub(super) fn placed<const N: usize>(&self, i: usize, x: [Ivl; N]) -> [Ivl; N] {
        let (lo, hi) = self.over.get(i).copied().unwrap_or((f64::NAN, f64::NAN));
        let (lo, w) = (Ivl::from(lo), Ivl::from(hi) - Ivl::from(lo));
        x.map(|x| x.sub_ulp(lo) / w)
    }

    /// The forms over the part from `u[0]` to `u[1]` and from `v[0]` to `v[1]`, as
    /// [`Self::placed`] reads them (or past the box, the polynomial continued).
    pub(super) fn part(&self, u: [Ivl; 2], v: [Ivl; 2]) -> Option<Forms> {
        let (du, dv) = self.forms[0].f.degrees();
        let (u, v) = (Factors::part(du, u), Factors::part(dv, v));
        let [x, y, z, w] = &self.forms;
        Some([
            taken(x, &u, &v)?,
            taken(y, &u, &v)?,
            taken(z, &u, &v)?,
            taken(w, &u, &v)?,
        ])
    }

    /// The forms over the whole box.
    pub(super) const fn whole(&self) -> &Forms {
        &self.forms
    }

    /// The point `forms` of this patch begin at, in the world, rounded; `None` where their weight
    /// there is not proved positive.
    pub(super) fn begins(&self, forms: &Forms) -> Option<[f64; 3]> {
        let at = |f: &Bounded| f.f.coefficients().first().copied();
        let [x, y, z, w] = forms;
        let of = at(w)?;
        let least = of - w.err;
        if least.is_nan() || least <= 0.0 {
            return None;
        }
        let [ox, oy, oz] = self.origin;
        Some([ox + at(x)? / of, oy + at(y)? / of, oz + at(z)? / of])
    }

    /// `forms` of this patch about the point `to`.
    pub(super) fn about(&self, forms: Forms, to: [f64; 3]) -> Option<Forms> {
        let [x, y, z, w] = forms;
        let most = w.f.max_abs_coefficient() + w.err;
        let one = |f: Bounded, to: f64, from: f64| {
            let d = Ivl::difference(to, from);
            let m = d.mid();
            let wide = round_up(d.hi - m).max(round_up(m - d.lo));
            let mut f = f.plus_scaled(&w, -m).ok()?;
            f.err = raised(f.err + wide * most);
            f.err.is_finite().then_some(f)
        };
        let ([a, b, c], [p, q, r]) = (to, self.origin);
        Some([one(x, a, p)?, one(y, b, q)?, one(z, c, r)?, w])
    }
}

/// A matrix taken to a form's Bernstein coefficients along one direction, a row a new coefficient.
struct Factors {
    degree: usize,
    at: Vec<f64>,
    /// The most a row's magnitudes and the most its half-widths add to.
    sum: f64,
    wide: f64,
}

impl Factors {
    /// From the coefficients of a degree over `[0, 1]` to those over the part from `a` to `b`
    /// (module docs).
    fn part(degree: usize, [a, b]: [Ivl; 2]) -> Self {
        // `((1 - t) + t x)^j` for each `j`, by its coefficients
        let powers = |t: Ivl| {
            let s = Ivl::from(1.0) - t;
            let mut out = vec![vec![Ivl::from(1.0)]];
            for _ in 0..degree {
                let next = out.last().map_or_else(Vec::new, |c| {
                    let mut next: Vec<Ivl> = c.iter().map(|&x| x * s).collect();
                    next.push(Ivl::from(0.0));
                    for (slot, &x) in next.iter_mut().skip(1).zip(c) {
                        *slot = *slot + x * t;
                    }
                    next
                });
                out.push(next);
            }
            out
        };
        let (low, high) = (powers(a), powers(b));
        let mut at = Vec::with_capacity((degree + 1) * (degree + 1));
        let (mut sum, mut wide) = (0.0_f64, 0.0_f64);
        for (x, y) in low.iter().rev().zip(&high) {
            let mut row = vec![Ivl::from(0.0); degree + 1];
            for (i, &x) in x.iter().enumerate() {
                for (slot, &y) in row.iter_mut().skip(i).zip(y) {
                    *slot = *slot + x * y;
                }
            }
            let (mut s, mut w) = (0.0, 0.0);
            for x in row {
                let m = x.mid();
                s = round_up(s + m.abs());
                w = round_up(w + round_up(x.hi - m).max(round_up(m - x.lo)));
                at.push(m);
            }
            sum = sum.max(s);
            wide = if w.is_nan() { w } else { wide.max(w) };
        }
        Self {
            degree,
            at,
            sum,
            wide,
        }
    }

    /// The bound after a form of coefficients at most `most`, known to `err`, is taken through.
    fn carried(&self, most: f64, err: f64) -> f64 {
        let round = gamma(self.degree + 2) * self.sum * most;
        raised(self.sum * err + self.wide * (most + err) + round)
    }
}

/// `f` taken through `u` along its first parameter and `v` along its second.
fn taken(f: &Bounded, u: &Factors, v: &Factors) -> Option<Bounded> {
    let (rows, cols) = (u.degree + 1, v.degree + 1);
    let mut half = vec![0.0; rows * cols];
    for (out, by) in half.chunks_mut(cols).zip(u.at.chunks(rows)) {
        for (&m, row) in by.iter().zip(f.f.coefficients().chunks(cols)) {
            for (slot, &x) in out.iter_mut().zip(row) {
                *slot += m * x;
            }
        }
    }
    let err = u.carried(f.f.max_abs_coefficient(), f.err);
    let most = half.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    let mut c = Vec::with_capacity(rows * cols);
    for row in half.chunks(cols) {
        for by in v.at.chunks(cols) {
            c.push(by.iter().zip(row).map(|(m, x)| m * x).sum());
        }
    }
    let err = v.carried(most, err);
    if !err.is_finite() {
        return None;
    }
    let f = Bernstein2::new_wide(u.degree, v.degree, c).ok()?;
    Some(Bounded { f, err })
}

/// The patches of one net read so far.
#[derive(Default)]
pub(super) struct Patches(HashMap<(usize, usize), Option<Patch>>);

impl Patches {
    /// The patch of `n` on the spans `at`, `past` its knot cell each way: a net's own are asked
    /// with one `past` alone.
    // perf: a patch new to the map costs a few blocks and is not charged for itself. Only a block
    // that is tried asks, for two at the most, and each one tried is charged whether it succeeds or
    // not ([`super::difference::Cut`]), so there are no more than two for each block charged.
    pub(super) fn get(
        &mut self,
        n: &NurbsSurface<3>,
        at: (usize, usize),
        past: [f64; 2],
    ) -> Option<&Patch> {
        self.0
            .entry(at)
            .or_insert_with(|| Patch::of(n, at, past))
            .as_ref()
    }
}
