// Written for solidcorex. Apache-2.0.
//! A certified test that a surface continued past its natural domain does not fold over it
//! (PT66; the pin's `surface/surface/fold_certificate.rs`, the acceptance half of the rule a
//! cover of one surface by a coincident one keeps: a continuation that folds is no cover).
//!
//! The surface here is already continued: [`NurbsSurface::extended`] gives the continued
//! surface, whose domain holds the merge domain; the natural domain is the old one.
//!
//! **What is proved.** A fold is where the normal `N = S_u × S_v` vanishes (the map stops
//! being an immersion), or where `N` reverses across the natural domain's side (the
//! continuation turns back over the face, with `N` zero along that side) or across a knot
//! line where the net is only `C0` (`N` jumps there without vanishing). Below, "`N . d > E`"
//! means every Bernstein coefficient of `N . d`, as computed, is above its running error bound
//! `E` (so the exact `N . d > 0` on the piece), and "`N . d >= -E`" that none is below `-E`
//! (so the exact `N . d >= 0` up to rounding):
//! - every piece of the merge domain outside the closed natural domain has `N . d > E` for
//!   one direction `d`, so `N` never vanishes there;
//! - a piece that touches the natural domain, at the last split, has `N . d >= -E` instead
//!   (a zero of `N` on the natural side, a pole of the surface's own domain, is allowed);
//! - every piece that touches the natural domain has `N . d >= -E` on its mirror across the
//!   sides it touches, inside the natural domain, with the same `d`: `N` does not reverse
//!   across the side;
//! - every piece with a side on a `C0` knot line (a knot of multiplicity at least the
//!   degree) has `N . d >= -E` on the strip of the same width across that line, with the
//!   same `d`: `N` does not reverse across it.
//!
//! The pieces start as the cells of a [`GRID`] by [`GRID`] grid over the merge domain, cut at
//! knot lines and at the natural domain's sides, so each lies in one span; `d` is the normal
//! at a piece's centre (any direction is valid; the choice only makes the proof succeed or
//! not). A piece not proved is quartered, at most [`MAX_SPLITS`] times, each quarter with its
//! own `d`; past that the answer is [`FoldCertificate::NotProved`]. At most [`MAX_PIECES`]
//! normals are formed per call (the pieces', their mirrors' and their strips').
//!
//! **What is not proved.** That the continuation does not come back over the face without
//! folding (a sheet curling round onto itself): the certificate is local.
//!
//! **How.** Each piece is the surface restricted to its box ([`NurbsSurface::bernstein_over`]),
//! homogeneous coordinates `H` and weight `w` in Bernstein form; the normal's direction is
//! that of `H_s × H_t` (polynomial) or `(w H_s − w_s H) × (w H_t − w_t H)` (rational, `w^4 N`;
//! the weight must be shown positive on the piece), with `s`, `t` the box's own parameters
//! (positive multiples of `u`, `v`). `N . d` lies within its coefficients' hull (Farouki and
//! Rajan 1987). The products, derivatives and quarters carry running error bounds
//! (`scx_algo::bernstein::Bounded`). The restriction is knot insertion, convex combinations
//! that do not grow the net's magnitudes: `2 (p + q)` levels of three roundings each, so every
//! extracted coefficient is within `γ(6 (p + q)) M` of the exact piece's, `M` the net's
//! largest homogeneous coefficient; the start error taken is the pin's `γ(16 (p + q)) M`.
//!
//! | solidcore at the pin (`fold_certificate.rs`) | here |
//! |---|---|
//! | `certify_no_fold` on a B-spline net (`FoldCertificate`, `NotProvedReason`) | [`NurbsSurface::certify_no_fold`], [`FoldCertificate`], [`NotProvedReason`] |
//! | its twins `T`, `Te` (absolute-value recomputations) | the running bounds of `Bounded` |
//! | its blossoming past the knot range | none: the surface is continued first ([`NurbsSurface::extended`]), so every piece lies in its domain |
//! | plane, sphere, cone, torus closed forms (`analytic`) | none: `scx_surface::extend` keeps analytic kinds within their own domains (refused past a pole, an apex or a period) |
//! | extrusion and revolution (`swept`, `extruded_net`) | `scx_surface`'s `Procedural::certify_no_fold`; an extrusion's NURBS generator through [`NurbsSurface::certify_no_fold_within`], its net's own rounding the `extra` |
//! | `net_certificate`'s `extra` (a net's distance per coefficient from the exact one) | [`NurbsSurface::certify_no_fold_within`] |

use scx_algo::bernstein::{Bernstein2, Bounded, Bounded3, Poly3};
use scx_num::certified::{above, gamma};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;

use crate::{Net, NurbsSurface, ParamAxis, Result};

/// The cells per side of the merge domain.
pub const GRID: usize = 20;

/// The most times a piece its coefficients do not decide is quartered.
pub const MAX_SPLITS: usize = 4;

/// The most normals formed in one call.
pub const MAX_PIECES: usize = 200_000;

/// The answer of [`NurbsSurface::certify_no_fold`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum FoldCertificate {
    /// The continuation over the merge domain does not fold (see the module).
    Proved,
    /// Not proved: why, and the middle of the piece where the proof stopped.
    NotProved {
        /// Why.
        reason: NotProvedReason,
        /// The `(u, v)` of the piece.
        at: [f64; 2],
    },
}

/// Why a [`FoldCertificate`] was not proved.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum NotProvedReason {
    /// A piece's `N . d` has a coefficient below `−E` at the last split: the normal may
    /// vanish or turn there.
    Fold,
    /// A piece's coefficients all have the right sign, but not by more than their bound.
    Precision,
    /// A rational piece's weight is not shown positive.
    Weight,
    /// The mirror of a piece across a natural side has a coefficient below `−E`: the normal
    /// may reverse across the side.
    Reversal,
    /// The strip across a `C0` knot line has a coefficient below `−E`.
    KnotReversal,
    /// More than [`MAX_PIECES`] normals.
    Budget,
    /// A Bernstein product or restriction was refused (a degree past the limit).
    Construction,
    /// A swept surface's generator is continued, and its continuation's normal is not proved
    /// (a generator other than a line, or a NURBS generator of a revolution).
    Generator,
    /// A swept surface's closed form along a line generator is not finite.
    GeneratorNotFinite,
    /// A revolution's normal along its line generator's continuation may turn back or
    /// vanish.
    GeneratorTurns,
    /// The surface's kind has no fold certificate (a sweep, an offset, a blend, a surface
    /// carried through a volume map, a drafted wall).
    Kind,
}

/// The sign of `N . d` on a piece.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Sign {
    /// `N . d > E`.
    Positive,
    /// All computed coefficients above zero, the least not above `E`.
    Thin,
    /// `N . d >= −E`, some coefficient at or below zero.
    Weak,
    /// Some coefficient below `−E`, or not finite.
    No,
}

impl Sign {
    const fn weak(self) -> bool {
        matches!(self, Self::Positive | Self::Thin | Self::Weak)
    }
}

/// Where a piece lies against the natural domain in one direction.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Side {
    /// Within the natural interval.
    In,
    /// Outside, its end on the natural interval's low end.
    BelowTouching,
    /// Outside, its start on the natural interval's high end.
    AboveTouching,
    /// Outside, apart.
    Apart,
}

fn side(b: Extent1d, n: Extent1d) -> Side {
    if b.min() >= n.min() && b.max() <= n.max() {
        Side::In
    } else if b.max() == n.min() {
        Side::BelowTouching
    } else if b.min() == n.max() {
        Side::AboveTouching
    } else {
        Side::Apart
    }
}

/// The mirror interval of `b` across the touched end of `n`, inside `n`; `b` itself when it is
/// within `n`.
fn mirror(b: Extent1d, n: Extent1d, s: Side) -> Option<Extent1d> {
    let w = b.max() - b.min();
    let (lo, hi) = match s {
        Side::In => (b.min(), b.max()),
        Side::BelowTouching => (n.min(), (n.min() + w).min(n.max())),
        Side::AboveTouching => ((n.max() - w).max(n.min()), n.max()),
        Side::Apart => return None,
    };
    if lo < hi { Extent1d::new(lo, hi) } else { None }
}

/// The cut points of `range`: its ends, every knot inside it, the natural interval's ends
/// inside it, and the `GRID` grid; sorted, distinct.
fn cuts(range: Extent1d, natural: Option<Extent1d>, breaks: &[f64]) -> Vec<f64> {
    let (lo, hi) = (range.min(), range.max());
    let mut out = vec![lo, hi];
    #[allow(clippy::cast_precision_loss)] // at most GRID
    for i in 1..GRID {
        out.push(lo + (hi - lo) * (i as f64 / GRID as f64));
    }
    out.extend(breaks.iter().copied());
    if let Some(n) = natural {
        out.extend([n.min(), n.max()]);
    }
    out.retain(|&x| lo <= x && x <= hi);
    out.sort_by(f64::total_cmp);
    out.dedup();
    out
}

/// The surface's distinct knots in a direction, and those of multiplicity at least the
/// degree (where the net is only `C0`).
fn breaks(s: &NurbsSurface<3>, axis: ParamAxis) -> (Vec<f64>, Vec<f64>) {
    let kv = s.knot_vector(axis);
    let p = kv.degree();
    let all: Vec<(f64, usize)> = kv.breakpoints().collect();
    let knots = all.iter().map(|&(k, _)| k).collect();
    let c0 = all
        .iter()
        .filter(|&&(_, m)| m >= p && p > 0)
        .map(|&(k, _)| k)
        .collect();
    (knots, c0)
}

fn bounded(f: &Bernstein2, err: f64) -> Bounded {
    Bounded { f: f.clone(), err }
}

/// The certificate's state: the surface, its error at extraction, the budget left.
struct Prover<'a> {
    s: &'a NurbsSurface<3>,
    natural: Extent2d,
    e0: f64,
    left: usize,
    knots: [Vec<f64>; 2],
    c0: [Vec<f64>; 2],
}

/// A refusal at `at`.
const fn not(reason: NotProvedReason, at: [f64; 2]) -> FoldCertificate {
    FoldCertificate::NotProved { reason, at }
}

/// The middle of a box.
fn mid(b: Extent2d) -> [f64; 2] {
    let m = b.mid();
    [m.x, m.y]
}

impl Prover<'_> {
    /// One more normal from the budget.
    fn take(&mut self) -> bool {
        self.left.checked_sub(1).is_some_and(|l| {
            self.left = l;
            true
        })
    }

    /// The bounded normal direction over `b` (one span each way), or why there is none.
    fn normal(&mut self, b: Extent2d) -> Result<core::result::Result<Bounded3, NotProvedReason>> {
        if !self.take() {
            return Ok(Err(NotProvedReason::Budget));
        }
        let form = self.s.bernstein_over(&b)?;
        let c = form.coordinates();
        let (Some(x), Some(y), Some(z)) = (c.first(), c.get(1), c.get(2)) else {
            return Ok(Err(NotProvedReason::Construction));
        };
        let h = Poly3::new(
            bounded(x, self.e0),
            bounded(y, self.e0),
            bounded(z, self.e0),
        );
        let n = match form.weight() {
            None => h.deriv_u().cross(&h.deriv_v()),
            Some(w) => {
                let w = bounded(w, self.e0);
                if !above(w.f.min_coefficient(), w.err) {
                    return Ok(Err(NotProvedReason::Weight));
                }
                let (wu, wv) = (w.deriv_u(), w.deriv_v());
                let a = h
                    .deriv_u()
                    .mul_each(&w)
                    .and_then(|hw| hw.sub(&h.mul_each(&wu)?));
                let b = h
                    .deriv_v()
                    .mul_each(&w)
                    .and_then(|hw| hw.sub(&h.mul_each(&wv)?));
                a.and_then(|a| a.cross(&b?))
            }
        };
        Ok(n.map_err(|_| NotProvedReason::Construction))
    }

    /// The sign of `n . d`.
    fn sign(n: &Bounded3, d: [f64; 3]) -> core::result::Result<Sign, NotProvedReason> {
        let k = |x: f64| Bounded::exact(Bernstein2::constant(x));
        let dot = n
            .dot(&Poly3::new(k(d[0]), k(d[1]), k(d[2])))
            .map_err(|_| NotProvedReason::Construction)?;
        if !dot.is_finite() {
            return Ok(Sign::No);
        }
        let least = dot.f.min_coefficient();
        Ok(if above(least, dot.err) {
            Sign::Positive
        } else if above(least, 0.0) {
            Sign::Thin
        } else if least >= -dot.err {
            Sign::Weak
        } else {
            Sign::No
        })
    }

    /// Whether `N . d >= −E` over `b`, cut at the knots into spans.
    fn weak_over(
        &mut self,
        b: Extent2d,
        d: [f64; 3],
    ) -> Result<core::result::Result<bool, NotProvedReason>> {
        let us = cuts_only(b.x_interval(), &self.knots[0]);
        let vs = cuts_only(b.y_interval(), &self.knots[1]);
        for u in us.windows(2) {
            for v in vs.windows(2) {
                let (&[u0, u1], &[v0, v1]) = (u, v) else {
                    continue;
                };
                let Some(cell) = Extent2d::from_bounds(u0, v0, u1, v1) else {
                    continue;
                };
                let n = match self.normal(cell)? {
                    Ok(n) => n,
                    Err(r) => return Ok(Err(r)),
                };
                match Self::sign(&n, d) {
                    Ok(s) if s.weak() => {}
                    Ok(_) => return Ok(Ok(false)),
                    Err(r) => return Ok(Err(r)),
                }
            }
        }
        Ok(Ok(true))
    }

    /// The mirror and knot-strip checks of a proved piece `b` with its `d`.
    fn neighbours(&mut self, b: Extent2d, d: [f64; 3]) -> Result<Option<FoldCertificate>> {
        let at = mid(b);
        let (nu, nv) = (self.natural.x_interval(), self.natural.y_interval());
        let (su, sv) = (side(b.x_interval(), nu), side(b.y_interval(), nv));
        if su != Side::Apart
            && sv != Side::Apart
            && let (Some(mu), Some(mv)) = (
                mirror(b.x_interval(), nu, su),
                mirror(b.y_interval(), nv, sv),
            )
        {
            match self.weak_over(Extent2d::from_intervals(mu, mv), d)? {
                Ok(true) => {}
                Ok(false) => return Ok(Some(not(NotProvedReason::Reversal, at))),
                Err(r) => return Ok(Some(not(r, at))),
            }
        }
        let domain = self.s.domain();
        for axis in [ParamAxis::U, ParamAxis::V] {
            let (along, across, dom) = match axis {
                ParamAxis::U => (b.x_interval(), b.y_interval(), domain.x_interval()),
                ParamAxis::V => (b.y_interval(), b.x_interval(), domain.y_interval()),
            };
            let w = along.max() - along.min();
            let lines = match axis {
                ParamAxis::U => self.c0[0].clone(),
                ParamAxis::V => self.c0[1].clone(),
            };
            for k in lines {
                let strip = if along.min() == k {
                    ((k - w).max(dom.min()), k)
                } else if along.max() == k {
                    (k, (k + w).min(dom.max()))
                } else {
                    continue;
                };
                let Some(s) = Extent1d::new(strip.0, strip.1).filter(|_| strip.0 < strip.1) else {
                    continue;
                };
                let bx = match axis {
                    ParamAxis::U => Extent2d::from_intervals(s, across),
                    ParamAxis::V => Extent2d::from_intervals(across, s),
                };
                match self.weak_over(bx, d)? {
                    Ok(true) => {}
                    Ok(false) => return Ok(Some(not(NotProvedReason::KnotReversal, at))),
                    Err(r) => return Ok(Some(not(r, at))),
                }
            }
        }
        Ok(None)
    }
}

/// The cut points of `range` at the knots inside it, and its ends.
fn cuts_only(range: Extent1d, knots: &[f64]) -> Vec<f64> {
    let (lo, hi) = (range.min(), range.max());
    let mut out = vec![lo, hi];
    out.extend(knots.iter().copied().filter(|&k| lo < k && k < hi));
    out.sort_by(f64::total_cmp);
    out.dedup();
    out
}

/// The four quarters of a box, those with no width left out: a box a few ulps across (a grid
/// cut next to a knot or a natural side) has a middle on one of its ends, and the quarters
/// that remain cover it.
fn quarters(b: Extent2d) -> [Option<Extent2d>; 4] {
    let m = b.mid();
    [
        Extent2d::from_bounds(b.x_min(), b.y_min(), m.x, m.y),
        Extent2d::from_bounds(m.x, b.y_min(), b.x_max(), m.y),
        Extent2d::from_bounds(b.x_min(), m.y, m.x, b.y_max()),
        Extent2d::from_bounds(m.x, m.y, b.x_max(), b.y_max()),
    ]
    .map(|q| q.filter(|q| q.x_min() < q.x_max() && q.y_min() < q.y_max()))
}

/// The unit direction of the normal at the middle of its form, when it is finite and not
/// zero.
fn centre(n: &Bounded3) -> Option<[f64; 3]> {
    let v = n.x.f.eval(0.5, 0.5);
    let w = n.y.f.eval(0.5, 0.5);
    let z = n.z.f.eval(0.5, 0.5);
    let len = (v * v + w * w + z * z).sqrt();
    (len.is_finite() && above(len, 0.0)).then(|| [v / len, w / len, z / len])
}

impl NurbsSurface<3> {
    /// Whether the surface over `merge` outside the closed `natural` domain folds (see the
    /// module): [`FoldCertificate::Proved`] when it does not, else the reason and the piece.
    /// The surface is the continued one ([`NurbsSurface::extended`]); `merge` lies in its
    /// domain, `natural` is the domain before the continuation.
    ///
    /// # Errors
    ///
    /// [`NurbsSurfaceError::Restrict`](crate::NurbsSurfaceError::Restrict) when `merge` (or a
    /// mirror inside `natural`) is not inside the domain; those of
    /// [`NurbsSurface::bernstein_over`].
    pub fn certify_no_fold(&self, natural: Extent2d, merge: Extent2d) -> Result<FoldCertificate> {
        self.certify_no_fold_within(natural, merge, 0.0)
    }

    /// [`NurbsSurface::certify_no_fold`] for the exact surface whose homogeneous net (its
    /// weighted points and weights) is within `extra` per coefficient of this one's: `extra`
    /// is added to the extraction's error (the pin's `net_certificate`; knot insertion takes
    /// convex combinations, so it moves no coefficient by more than the largest input
    /// error). A net built from a definition with rounding passes that rounding here.
    ///
    /// # Errors
    ///
    /// As [`NurbsSurface::certify_no_fold`].
    pub fn certify_no_fold_within(
        &self,
        natural: Extent2d,
        merge: Extent2d,
        extra: f64,
    ) -> Result<FoldCertificate> {
        let (ku, cu) = breaks(self, ParamAxis::U);
        let (kv, cv) = breaks(self, ParamAxis::V);
        let (p, q) = (self.degree(ParamAxis::U), self.degree(ParamAxis::V));
        let size = self
            .weighted_points()
            .unwrap_or_else(|| self.points())
            .points()
            .iter()
            .flatten()
            .chain(self.weights().map_or(&[][..], Net::points))
            .fold(0.0_f64, |m, x| m.max(x.abs()));
        let mut pr = Prover {
            s: self,
            natural,
            // the extra and the sum, rounded up by the sum's own rounding
            e0: if extra > 0.0 {
                (gamma(16 * (p + q)) * size + extra) * (1.0 + gamma(1))
            } else {
                gamma(16 * (p + q)) * size
            },
            left: MAX_PIECES,
            knots: [ku, kv],
            c0: [cu, cv],
        };
        let us = cuts(merge.x_interval(), Some(natural.x_interval()), &pr.knots[0]);
        let vs = cuts(merge.y_interval(), Some(natural.y_interval()), &pr.knots[1]);
        let mut stack: Vec<(Extent2d, usize)> = Vec::new();
        for u in us.windows(2) {
            for v in vs.windows(2) {
                let (&[u0, u1], &[v0, v1]) = (u, v) else {
                    continue;
                };
                let Some(b) = Extent2d::from_bounds(u0, v0, u1, v1) else {
                    continue;
                };
                let inside = side(b.x_interval(), natural.x_interval()) == Side::In
                    && side(b.y_interval(), natural.y_interval()) == Side::In;
                if u0 < u1 && v0 < v1 && !inside {
                    stack.push((b, 0));
                }
            }
        }
        while let Some((b, level)) = stack.pop() {
            let at = mid(b);
            let touches = side(b.x_interval(), natural.x_interval()) != Side::Apart
                && side(b.y_interval(), natural.y_interval()) != Side::Apart;
            let n = match pr.normal(b)? {
                Ok(n) => Some(n),
                Err(NotProvedReason::Weight) if level < MAX_SPLITS => None,
                Err(r) => return Ok(not(r, at)),
            };
            let verdict = match n.as_ref().and_then(|n| centre(n).map(|d| (n, d))) {
                Some((n, d)) => match Prover::sign(n, d) {
                    Ok(s) => Some((s, d)),
                    Err(r) => return Ok(not(r, at)),
                },
                None => None,
            };
            let proved = match verdict {
                Some((Sign::Positive, d)) => Some(d),
                _ if level < MAX_SPLITS => {
                    stack.extend(quarters(b).into_iter().flatten().map(|q| (q, level + 1)));
                    None
                }
                Some((s, d)) if touches && s.weak() => Some(d),
                Some((Sign::Thin, _)) => return Ok(not(NotProvedReason::Precision, at)),
                // A weight not shown positive past the last split was refused above.
                _ => return Ok(not(NotProvedReason::Fold, at)),
            };
            if let Some(d) = proved
                && let Some(refused) = pr.neighbours(b, d)?
            {
                return Ok(refused);
            }
        }
        Ok(FoldCertificate::Proved)
    }
}

mod cell;
mod curved;
mod local;
mod overlap;
mod planar;
mod regular;
mod steps;
pub use curved::CurvedFold;
pub use planar::{PlanarFold, TrimSide};
pub use regular::{MAX_REGULARITY_PATCHES, Regularity};

#[cfg(test)]
mod tests;
