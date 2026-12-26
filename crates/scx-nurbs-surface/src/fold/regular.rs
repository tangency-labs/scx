// Written for solidcorex. Apache-2.0.
// After solidcore at 08ddd4cd09: `solidcore-kernel/src/offset/construction/sheets.rs`
// (`certify_regular` at distance 0: `RegularityForms`, `own_frame`, `reduced_normal_bounded`,
// `certify_regular_on`'s subdivision), as `solidcore-kernel/src/sweep/skin_ends.rs`'s
// `leave_regular` calls it.
// Upstream record (verbatim from the first): Offset-sheet construction for B-spline faces:
// certified offset nets and their regularity.
// Changes: only distance 0, where the forms are the squared reduced normal `X'^2` and its
// square (the curvature terms carry the factor `d` and vanish); the pole factor is the
// surface's ([`crate::PoleFactor`], found once on the net, not on each Bezier patch); no fold
// witness (at distance 0 the middle of `Q` is never below 0, so the pin never looks for one).

//! A certified test that a surface has no zero normal (the pin's `certify_regular` at
//! distance 0, which a loft whose ends turn or stretch must pass: `leave_regular`).
//!
//! **What is proved.** Over every Bezier patch of the surface (its knot spans) the reduced
//! normal `N'` (`P_u × P_v`, or `w P_u × P_v − w_v P_u × P − w_u P × P_v` for a rational
//! patch, `A_u × A_v = w N'`) does not vanish: every Bernstein coefficient of
//! `X'^2 = N' · N'`, less its running error bound, is above 0, and so is every coefficient of
//! `X'^4` past `gamma(8)` of itself. A patch not proved whole is quartered (its forms split,
//! not formed again), the quarter with the least middle first, until [`MAX_REGULARITY_PATCHES`]
//! patches past the surface's own have been examined (each of those is examined whole, however
//! many: the pin's #33464); past that the answer is [`Regularity::NotCertified`].
//!
//! **One side of a plane (row PF6265, beyond the pin).** A patch the squared forms do not
//! prove whole is also proved when one direction `d` has every Bernstein coefficient of
//! `d . N'`, less its running error bound, above 0: the tensor Bernstein basis is nonnegative
//! and sums to 1 over the closed patch, its sides and corners included, so `d . N' > 0` and
//! `N'` vanishes nowhere there. Each patch may take its own direction. `X'^2` has coefficients
//! far below its values wherever `N'` turns across the patch (the corner cells of a loft
//! leaving a near-cusp square, PF6128), so the squared test needs many quarters, or more
//! than the budget, where one projection proves the patch whole. The directions are chosen
//! up front from `N'` at the patch's corners (a choice of certificate, not a retry): each
//! axis with the sign of their unit sum along it, then that sum itself (`Forms::separated`).
//! A patch neither test proves is quartered as before, both forms split, not formed again.
//!
//! **Beside a pole.** On a smooth pole's band ([`crate::PoleFactor`]) `N'` vanishes on the
//! side, so the patch there is read from the factor: with `H = (P_x, P_y, λ Z)` the factor's
//! numerators in its frame (`R = H / W`), `W^3 m~ = λ N'_H + W (λ_v H_u x H + λ_u H x H_v)`,
//! `N'_H` the reduced normal of `H` with the weights `W`, and `X'^2 = M . M` for that `M`.
//! `λ > 0` inside the band and `W > 0`, so `M` vanishes nowhere exactly where `S_u x S_v`
//! does not inside the band and its limit on the side is not zero. The factor's numerators
//! carry [`crate::PoleFactor::residual`] in their bounds. A collapsed side that is not smooth
//! has no factor, and its patch is not certified, as before.
//!
//! **Beside a point (row PF8632, beyond the pin).** [`NurbsSurface::certify_unfolded_to_points`]
//! is told which sides are one point `P0`, smooth or not. There the numerators are
//! `w (P - P0) = λ Q`, `λ` 0 on the side and 1 at the patch's other end, `Q` one degree lower,
//! and `N' = λ M` with `M = λ N'_Q + w (λ_v Q_u x Q + λ_u Q x Q_v)`, the pole's formula with `Q`
//! for `H`. `M` vanishing nowhere on the closed patch, the side included, is a normal that
//! vanishes nowhere but at the point, and a fan of directions out of the point that turns one
//! way. The side must be one point as numbers ([`NurbsSurface::one_point_exactly`]): a side off
//! one point by a rounding may turn back beside it, so it is not certified. The proof is of every
//! net within `within` whose side is one point, that point moved too.
//!
//! **Rounding is never a sign (row PF7028, beyond the pin).** Each patch is taken about a point
//! of its own with the rounding of its extraction counted (`super::local`; the pin counts
//! neither), so every coefficient's bound holds for the surface of the stored net. That is not
//! enough to say that a surface does not turn back: where a flat sheet folds, its normal runs
//! through zero, and a net flat to `1e-15` has there a normal of `1e-15`, along the plane, which
//! is not zero and is proved not to be. The caller therefore says how closely the net stands for
//! its shape: with `within` `e`, the proof is of every surface whose control points are within
//! `e` along each axis of these (on a pole's band, of the factor's). A sheet that folds back on
//! itself inside a slab thinner than `2 e` is within `e` of one that folds in the slab's middle
//! plane, whose normal does vanish, so with half the zone for `e` no such sheet is certified. The
//! forms are of the stored `w P`; how far those stand off the control points is added to `e`.
//!
//! | solidcore at the pin (`sheets.rs`) | here |
//! |---|---|
//! | `certify_regular(k, s, 0.0, None)`, `Regularity::{Regular, NotCertified}` | [`NurbsSurface::certify_regular`], [`Regularity`] |
//! | `RegularityForms::{new, certified, middle, quarters}` at `d = 0` | `Forms` |
//! | `own_frame`, `reduced_normal_bounded` | `super::local`, `reduced_normal` |
//! | `MAX_REGULARITY_PATCHES` | [`MAX_REGULARITY_PATCHES`] |
//! | `detect_pole`, `RegularityForms::new_pole` at `d = 0` | [`NurbsSurface::pole_factors`], `Forms::new_pole` |

use scx_algo::bernstein::{Bernstein2, Bounded, Bounded3, Half, MAX_DEGREE, Poly3};
use scx_num::budget::{Stop, Stopped};
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;

use super::local::LocalPatch;
use crate::{BernsteinForm, NurbsSurface, NurbsSurfaceError, ParamAxis, PoleFactor, Result};

/// The most patches [`NurbsSurface::certify_regular`] examines past the surface's own Bezier
/// patches (each examined whole, however many: the pin's #33464).
pub const MAX_REGULARITY_PATCHES: usize = 20_000;

/// The most halvings of one Bezier patch before a piece still not certified ends the test,
/// [`Regularity::NotCertified`]: the 52 that take a patch's parameters to single steps, and the
/// pin's `MAX_COLLAPSED_SPLITS` (32) past them. **A limit on the work, not a proof**: a piece
/// still undecided there is given up, though a later halving might have certified it, so a
/// surface that was [`Regularity::Regular`] before the limit may be
/// [`Regularity::NotCertified`] with it, in the offset's search too. A form's bound is that of
/// the whole patch however often it is split, about `2^-53` of its largest coefficient or more,
/// while a piece's coefficients close on one value by about half at each halving, so little is
/// left to gain. Beside a point where the normal vanishes no piece is certified, and the search
/// went on halving until its budget was spent (the pin's #35632; it goes on past such a piece to
/// look for a fold, which this test does not name).
const MAX_HALVINGS: u32 = 52 + 32;

/// The answer of [`NurbsSurface::certify_regular`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Regularity {
    /// The normal vanishes nowhere on the surface.
    Regular,
    /// Not proved within [`MAX_REGULARITY_PATCHES`] patches and 84 halvings of a patch, or a
    /// patch's forms are not finite.
    NotCertified,
}

/// `x > 0` (false for NaN).
fn positive(x: f64) -> bool {
    x > 0.0
}

/// The forms of one patch at distance 0: `x2 = X'^2` and `q0 = X'^4`, and `n = N'` (`M`
/// beside a pole) for the projection test.
struct Forms {
    q0: Bounded,
    x2: Bounded,
    n: Bounded3,
}

impl Forms {
    /// The forms of `patch`, for every net within `within` of its own.
    fn new(patch: &LocalPatch, within: f64) -> Option<Self> {
        let (p, w) = widened(patch, within)?;
        let n = reduced_normal(&p, w.as_ref())?;
        let x2 = n.dot_wide(&n).ok()?;
        let q0 = x2.mul_wide(&x2).ok()?;
        Some(Self { q0, x2, n })
    }

    /// The forms of a patch on `pole`'s band from the factor's form over it, `M` for `N'`
    /// (module docs), for every factor within `within` of it.
    fn new_pole(form: &BernsteinForm<3>, pole: &PoleFactor, within: f64) -> Option<Self> {
        let [x, y, z] = form.coordinates() else {
            return None;
        };
        // the factor's own net goes into the restriction, so its largest value bounds what
        // the insertions round
        let factor = pole.factor();
        let size = factor
            .weighted_points()
            .unwrap_or_else(|| factor.points())
            .points()
            .iter()
            .flatten()
            .fold(0.0_f64, |m, x| m.max(x.abs()));
        let levels = 16 * (factor.degree(ParamAxis::U) + factor.degree(ParamAxis::V));
        let heaviest = form.weight().map_or(1.0, Bernstein2::max_coefficient);
        let moved = (gamma(levels) * size + within * heaviest) * (1.0 + gamma(4));
        let bounded = |f: &Bernstein2| -> Option<Bounded> {
            let err = moved + pole.residual() + f64::MIN_POSITIVE;
            err.is_finite().then(|| Bounded { f: f.clone(), err })
        };
        // `λ` over the patch: 0 on the side, 1 at the band's other end, `λ_c = g`.
        let high = pole.end() == pole.band().1;
        let (lam, _) = fading(pole.across(), high)?;
        let h = Poly3::new(bounded(x)?, bounded(y)?, bounded(z)?.mul(&lam).ok()?);
        let w = form.weight().cloned().map(Bounded::exact);
        Self::beside(&h, w.as_ref(), pole.across(), high)
    }

    /// The forms of a patch whose side `high` (else low) across `across` is one point, from the
    /// numerators `h` with that side's `λ` divided out: `M` for `N'` (module docs).
    fn beside(h: &Bounded3, w: Option<&Bounded>, across: ParamAxis, high: bool) -> Option<Self> {
        let (lam, g) = fading(across, high)?;
        let n = reduced_normal(h, w)?;
        let turn = match across {
            ParamAxis::V => h.deriv_u().cross(h).ok()?,
            ParamAxis::U => h.cross(&h.deriv_v()).ok()?,
        };
        let turn = match w {
            Some(w) => turn.mul_each(w).ok()?,
            None => turn,
        };
        let m = n.mul_each(&lam).ok()?.add(&turn.scale(g)).ok()?;
        let x2 = m.dot_wide(&m).ok()?;
        let q0 = x2.mul_wide(&x2).ok()?;
        Some(Self { q0, x2, n: m })
    }

    /// `N'` vanishes nowhere on the patch: from the squared forms, else from one direction
    /// (module docs).
    fn certified(&self) -> bool {
        self.squared_certified() || self.separated()
    }

    /// `X'^2 > 0` and `X'^4 > 0` over the whole patch, from their coefficients.
    fn squared_certified(&self) -> bool {
        if !(self.q0.is_finite() && self.x2.is_finite()) {
            return false;
        }
        if !positive(self.x2.f.min_coefficient() - self.x2.err) {
            return false;
        }
        let q0_min = self.q0.f.min_coefficient() - self.q0.err;
        q0_min > gamma(8) * q0_min.abs() + f64::MIN_POSITIVE
    }

    /// `d . N' > 0` over the whole patch for one direction `d` (module docs). The candidate
    /// is `g`, the sum of `N'` at the patch's four corners (its corner coefficients), each
    /// scaled to unit length: the bisector of the normals a turning patch spans. First each
    /// axis with `g`'s sign along it (every coefficient of that component past its bound: an
    /// axis that separates has all its coefficients of one sign, the corners' too, and `g`'s
    /// is theirs), then `g` itself, `g . N'` formed with its rounding counted.
    fn separated(&self) -> bool {
        let n = &self.n;
        if !(n.x.is_finite() && n.y.is_finite() && n.z.is_finite()) {
            return false;
        }
        let (cx, cy, cz) = (
            n.x.f.coefficients(),
            n.y.f.coefficients(),
            n.z.f.coefficients(),
        );
        let (du, dv) = n.x.f.degrees();
        let mut g = [0.0_f64; 3];
        for i in [0, dv, du * (dv + 1), du * (dv + 1) + dv] {
            let (Some(&x), Some(&y), Some(&z)) = (cx.get(i), cy.get(i), cz.get(i)) else {
                return false;
            };
            let size = x.abs().max(y.abs()).max(z.abs());
            if size > 0.0 {
                let (x, y, z) = (x / size, y / size, z / size);
                let length = (x * x + y * y + z * z).sqrt();
                g = [g[0] + x / length, g[1] + y / length, g[2] + z / length];
            }
        }
        // `s f > 0` over the patch, from `f`'s coefficients and bound
        let one_side = |f: &Bounded, s: f64| {
            if s > 0.0 {
                positive(f.f.min_coefficient() - f.err)
            } else if s < 0.0 {
                positive(-(f.f.max_coefficient() + f.err))
            } else {
                false
            }
        };
        if [&n.x, &n.y, &n.z]
            .into_iter()
            .zip(g)
            .any(|(f, s)| one_side(f, s))
        {
            return true;
        }
        if !g.iter().all(|x| x.is_finite()) {
            return false;
        }
        let [dx, dy, dz] = g;
        n.x.scale(dx)
            .add_scaled(&n.y, dy)
            .and_then(|p| p.add_scaled(&n.z, dz))
            .is_ok_and(|p| p.is_finite() && one_side(&p, 1.0))
    }

    /// `X'^4` at the patch's middle.
    fn middle(&self) -> f64 {
        self.q0.f.eval(0.5, 0.5)
    }

    fn quarters(&self) -> [Self; 4] {
        let r = |u: Half, v: Half| Self {
            q0: self.q0.quarter(u, v),
            x2: self.x2.quarter(u, v),
            n: self.n.map(|f| f.quarter(u, v)),
        };
        [
            r(Half::Lower, Half::Lower),
            r(Half::Upper, Half::Lower),
            r(Half::Lower, Half::Upper),
            r(Half::Upper, Half::Upper),
        ]
    }
}

/// The forms of one patch of the offset by `d` (the pin's `RegularityForms::new`):
/// `Q = q0 - X q1` with `X = sqrt(x2)`, `x2 = X'^2`, `q0 = X'^4 + d^2 w^2 K'` and
/// `q1 = d H'`, where `H' = E' n'' + G' l'' - 2 F' m''`, `K' = l'' n'' - m''^2`,
/// `E' = A_u . A_u`, ..., `l'' = (P_uu w - w_uu P) . N'`, ... (module docs of the pin's
/// `sheets.rs`: `Q` has the sign of `(1 - k1 d)(1 - k2 d)`).
struct OffsetForms {
    q0: Bounded,
    q1: Bounded,
    x2: Bounded,
}

impl OffsetForms {
    /// The forms of `patch` offset by `d` along `S_u x S_v`.
    fn new(patch: &LocalPatch, d: f64) -> Option<Self> {
        let (p, w) = widened(patch, 0.0)?;
        let w = w.as_ref();
        let (pu, pv) = (p.deriv_u(), p.deriv_v());
        let (au, av) = match w {
            None => (pu, pv),
            Some(w) => (
                pu.mul_each(w)
                    .ok()?
                    .sub(&p.mul_each(&w.deriv_u()).ok()?)
                    .ok()?,
                pv.mul_each(w)
                    .ok()?
                    .sub(&p.mul_each(&w.deriv_v()).ok()?)
                    .ok()?,
            ),
        };
        let ax = reduced_normal(&p, w)?;
        let x2 = ax.dot(&ax).ok()?;
        let second = |pdd: Bounded3, wdd: Option<Bounded>| -> Option<Bounded> {
            let v = match (w, wdd) {
                (Some(w), Some(wdd)) => pdd.mul_each(w).ok()?.sub(&p.mul_each(&wdd).ok()?).ok()?,
                _ => pdd,
            };
            v.dot(&ax).ok()
        };
        let l = second(p.deriv_u().deriv_u(), w.map(|w| w.deriv_u().deriv_u()))?;
        let m = second(p.deriv_u().deriv_v(), w.map(|w| w.deriv_u().deriv_v()))?;
        let n = second(p.deriv_v().deriv_v(), w.map(|w| w.deriv_v().deriv_v()))?;
        let e1 = au.dot(&au).ok()?;
        let f1 = au.dot(&av).ok()?;
        let g1 = av.dot(&av).ok()?;
        let h = e1
            .mul(&n)
            .ok()?
            .add(&g1.mul(&l).ok()?)
            .ok()?
            .add_scaled(&f1.mul(&m).ok()?, -2.0)
            .ok()?;
        let k = l.mul(&n).ok()?.sub(&m.mul(&m).ok()?).ok()?;
        let w2 = match w {
            Some(w) => w.mul(w).ok()?,
            None => Bounded::exact(Bernstein2::constant(1.0)),
        };
        // `d^2 w^2 K'` as `d (d w^2 K')`, each product with `d` counted.
        let q0 = x2
            .mul(&x2)
            .ok()?
            .add_scaled(&w2.mul(&k).ok()?.scale(d), d)
            .ok()?;
        let q1 = h.scale(d);
        Some(Self { q0, q1, x2 })
    }

    /// `Q > 0` over the whole patch (the pin's `RegularityForms::certified`): from the
    /// forms' ranges, else from the tangent bound of the root.
    fn certified(&self) -> bool {
        if !(self.q0.is_finite() && self.q1.is_finite() && self.x2.is_finite()) {
            return false;
        }
        let x2_min = self.x2.f.min_coefficient() - self.x2.err;
        if !positive(x2_min) {
            return false;
        }
        let x_max = (self.x2.f.max_coefficient() + self.x2.err).sqrt();
        let x_min = x2_min.sqrt();
        let q1_max = self.q1.f.max_coefficient() + self.q1.err;
        // `- X q1 >= - X_max q1_max` where `q1` may be positive, `- X_min q1_max` where not.
        let worst = if q1_max > 0.0 {
            x_max * q1_max
        } else {
            x_min * q1_max
        };
        let q0_min = self.q0.f.min_coefficient() - self.q0.err;
        if q0_min - worst > gamma(8) * (q0_min.abs() + worst.abs()) + f64::MIN_POSITIVE {
            return true;
        }
        self.tangent_certified()
    }

    /// `Q > 0` from one polynomial where `q1 >= 0` (the pin's `tangent_certified`): the
    /// root lies under its tangent at `c^2`, `X <= (x2 + c^2) / (2c)`, so
    /// `Q >= R = q0 - q1 (x2 + c^2) / (2c)`, `c` the root at the patch's middle; `R`'s least
    /// coefficient, less its rounding bound and the tangent's rounding slack, above 0.
    fn tangent_certified(&self) -> bool {
        if self.q1.f.min_coefficient() - self.q1.err < 0.0 {
            return false;
        }
        if self.middle() <= self.q0.err {
            return false;
        }
        let ((pu, pv), (xu, xv)) = (self.q1.f.degrees(), self.x2.f.degrees());
        if pu + xu > MAX_DEGREE || pv + xv > MAX_DEGREE {
            return false;
        }
        let c = self.x2.f.eval(0.5, 0.5).sqrt();
        if !positive(c) || !c.is_finite() {
            return false;
        }
        let scale = 0.5 / c;
        let Ok(up) = self
            .x2
            .add_scaled(&Bounded::exact(Bernstein2::constant(1.0)), c * c)
        else {
            return false;
        };
        let Ok(t) = self.q1.mul(&up) else {
            return false;
        };
        let Ok(r) = self.q0.add_scaled(&t, -scale) else {
            return false;
        };
        if !(r.f.coefficients().iter().all(|x| x.is_finite()) && r.err.is_finite()) {
            return false;
        }
        let slack = gamma(2) * scale * (t.f.max_abs_coefficient() + t.err);
        let least = r.f.min_coefficient();
        least - r.err - slack > gamma(4) * (least.abs() + r.err + slack) + f64::MIN_POSITIVE
    }

    /// `Q` at the patch's middle.
    fn middle(&self) -> f64 {
        let x = self.x2.f.eval(0.5, 0.5).max(0.0).sqrt();
        self.q0.f.eval(0.5, 0.5) - x * self.q1.f.eval(0.5, 0.5)
    }

    /// Whether `Q` at the patch's middle, or `X'^2` or `Q` at one of its corners (a corner
    /// coefficient is the form's value there), is not above 0: a point where no piece
    /// holding it is certified ([`NurbsSurface::certify_offset_regular`]; `X'^2` must be
    /// above 0 for [`Self::certified`], and at 0 the reduced normal vanishes).
    fn not_above_zero_at_a_point(&self) -> bool {
        // `x > 0.0` is false for NaN too.
        let above = |x: f64| x > 0.0;
        if !above(self.middle()) {
            return true;
        }
        let corners = |f: &Bernstein2| -> [f64; 4] {
            let ((du, dv), c) = (f.degrees(), f.coefficients());
            let at = |i: usize| c.get(i).copied().unwrap_or(f64::NAN);
            [at(0), at(dv), at(du * (dv + 1)), at(du * (dv + 1) + dv)]
        };
        let (q0, q1, x2) = (
            corners(&self.q0.f),
            corners(&self.q1.f),
            corners(&self.x2.f),
        );
        q0.into_iter()
            .zip(q1)
            .zip(x2)
            .any(|((q0, q1), x2)| !above(x2) || !above(q0 - x2.sqrt() * q1))
    }

    fn quarters(&self) -> [Self; 4] {
        let r = |u: Half, v: Half| Self {
            q0: self.q0.quarter(u, v),
            q1: self.q1.quarter(u, v),
            x2: self.x2.quarter(u, v),
        };
        [
            r(Half::Lower, Half::Lower),
            r(Half::Upper, Half::Lower),
            r(Half::Lower, Half::Upper),
            r(Half::Upper, Half::Upper),
        ]
    }
}

/// `λ` over a patch whose side `high` (else low) across `across` is one point, 0 on that side and
/// 1 on the other, and its derivative across.
fn fading(across: ParamAxis, high: bool) -> Option<(Bounded, f64)> {
    let (ends, g) = if high {
        (vec![1.0, 0.0], -1.0)
    } else {
        (vec![0.0, 1.0], 1.0)
    };
    let lam = match across {
        ParamAxis::U => Bernstein2::new(1, 0, ends),
        ParamAxis::V => Bernstein2::new(0, 1, ends),
    };
    Some((Bounded::exact(lam.ok()?), g))
}

/// `Q` and the weight of a patch whose side `high` (else low) across `across` is one point `P0`:
/// `w (P - P0) = λ Q` (module docs), for every net within `within` of `patch`'s whose side is one
/// point, wherever within `within` of `P0` that is. The surface's own side is one point, which the
/// caller has shown: its coefficients here, all rounding, are therefore 0.
fn point_divided_out(
    patch: &LocalPatch,
    (across, high): (ParamAxis, bool),
    within: f64,
) -> Option<(Bounded3, Option<Bounded>)> {
    let (p, w) = widened(patch, within)?;
    // the point about the patch's own, and how far one of these nets' may stand from it
    let first = |f: &Bounded| side(f, across, high)?.f.coefficients().first().copied();
    let (weight, off, heaviest) = match &w {
        None => (1.0, 0.0, 1.0),
        Some(w) => (first(w)?, w.err, w.f.max_coefficient() + w.err),
    };
    let one = Bounded::exact(Bernstein2::constant(1.0));
    let divided = |f: &Bounded| -> Option<Bounded> {
        let at = first(f)? / weight;
        let apart = (f.err + at.abs() * off) / (weight - off) * (1.0 + gamma(8));
        let mut about = w.as_ref().unwrap_or(&one).scale(at);
        about.err = (about.err + (apart + gamma(2) * at.abs()) * heaviest) * (1.0 + gamma(8));
        let f = f.sub(&about).ok()?;
        // with the side as the last row of the second parameter, `λ = 1 - v`
        let turned = |f: Bounded| match across {
            ParamAxis::U => f.transpose_uv(),
            ParamAxis::V => f,
        };
        let flipped = |f: Bounded| if high { f } else { f.flip_v() };
        let f = flipped(turned(f));
        let (du, dv) = f.f.degrees();
        let mut c = f.f.coefficients().to_vec();
        for x in c.iter_mut().skip(dv).step_by(dv + 1) {
            *x = 0.0;
        }
        let f = Bounded {
            f: Bernstein2::new(du, dv, c).ok()?,
            err: f.err,
        };
        Some(turned(flipped(f.div_v1()?)))
    };
    let q = Poly3::new(divided(&p.x)?, divided(&p.y)?, divided(&p.z)?);
    let finite = q.x.is_finite() && q.y.is_finite() && q.z.is_finite();
    finite.then_some((q, w))
}

/// The forms of `patch` with `within` more in the bound of each coordinate of each control
/// point, times the weight. `None` for a weight not shown positive or a form not finite.
fn widened(patch: &LocalPatch, within: f64) -> Option<(Bounded3, Option<Bounded>)> {
    let heaviest = match &patch.w {
        None => 1.0,
        Some(w) if positive(w.f.min_coefficient() - w.err) => w.f.max_coefficient() + w.err,
        Some(_) => return None,
    };
    // of the control points, which the stored `w P` the forms are of stand off by the gap
    let more = if within > 0.0 {
        within * heaviest + patch.gap
    } else {
        0.0
    };
    let p = patch.p.map(|c| Bounded {
        f: c.f.clone(),
        err: if more > 0.0 {
            (c.err + more) * (1.0 + gamma(4))
        } else {
            c.err
        },
    });
    let finite = p.x.is_finite() && p.y.is_finite() && p.z.is_finite();
    finite.then(|| (p, patch.w.clone()))
}

/// The reduced normal `N'` of the net `p` with weights `w`, with error bounds.
pub(super) fn reduced_normal(p: &Bounded3, w: Option<&Bounded>) -> Option<Bounded3> {
    let (pu, pv) = (p.deriv_u(), p.deriv_v());
    let n = pu.cross(&pv).ok()?;
    match w {
        None => Some(n),
        Some(w) => {
            let a = n.mul_each(w).ok()?;
            let b = pu.cross(p).ok()?.mul_each(&w.deriv_v()).ok()?;
            let c = p.cross(&pv).ok()?.mul_each(&w.deriv_u()).ok()?;
            a.sub(&b).ok()?.sub(&c).ok()
        }
    }
}

impl NurbsSurface<3> {
    /// Whether the normal vanishes nowhere (see the module), on this surface and on every one
    /// whose control points are within `within` (mm) of its own along each axis: 0 asks it of the
    /// surface alone; half the zone asks also that it nowhere folds back on itself within the
    /// zone. [`Regularity::NotCertified`] where that is not proved.
    ///
    /// # Errors
    ///
    /// Those of [`NurbsSurface::bernstein_over`]; [`NurbsSurfaceError::Stopped`] once `stop`
    /// is set, read at every patch as the pin's `certify_regular_on` asks its cancel
    /// (`k.check_cancelled`) at every box it forms or examines (PF4625: a loft whose ends fold
    /// spends seconds here before it is refused).
    pub fn certify_regular(&self, within: f64, stop: &Stop) -> Result<Regularity> {
        Ok(self
            .regular_over(&self.local_patches()?, |_| None, within, stop)?
            .0)
    }

    /// [`Self::certify_regular`] over `patches`, the surface's [`Self::local_patches`],
    /// with the number of patches examined. A patch on no smooth pole's band is read beside the
    /// side `point` gives for its span, one point (module docs).
    fn regular_over(
        &self,
        patches: &[LocalPatch],
        point: impl Fn([usize; 2]) -> Option<(ParamAxis, bool)>,
        within: f64,
        stop: &Stop,
    ) -> Result<(Regularity, usize)> {
        let stopped = || {
            if stop.is_set() {
                Err(NurbsSurfaceError::Stopped(Stopped))
            } else {
                Ok(())
            }
        };
        let poles = self.pole_factors();
        let mut stack: Vec<(f64, u32, Forms)> = Vec::new();
        for patch in patches {
            stopped()?;
            let b = &patch.uv;
            let (u0, u1, v0, v1) = (b.x_min(), b.x_max(), b.y_min(), b.y_max());
            let on_band = |p: &&PoleFactor| match p.across() {
                ParamAxis::U => p.band() == (u0, u1),
                ParamAxis::V => p.band() == (v0, v1),
            };
            // a side the caller names as a point is read as one, smooth pole or not
            let forms = if let Some((across, high)) = point(patch.span) {
                point_divided_out(patch, (across, high), within)
                    .and_then(|(q, w)| Forms::beside(&q, w.as_ref(), across, high))
            } else if let Some(p) = poles.iter().find(on_band) {
                Forms::new_pole(&p.factor().bernstein_over(b)?, p, within)
            } else {
                Forms::new(patch, within)
            };
            let Some(forms) = forms else {
                return Ok((Regularity::NotCertified, 0));
            };
            stack.push((forms.middle(), 0, forms));
        }
        // The search's budget: each of the surface's patches whole, and the splits past them
        // (the pin's #33464: an imported loft of 869 x 515 points has 446,152 patches).
        let budget = stack.len().saturating_add(MAX_REGULARITY_PATCHES);
        let mut examined = 0usize;
        while let Some((_, halvings, forms)) = stack.pop() {
            stopped()?;
            examined += 1;
            if forms.certified() {
                continue;
            }
            if examined > budget || halvings >= MAX_HALVINGS {
                return Ok((Regularity::NotCertified, examined));
            }
            let mut quarters: Vec<(f64, u32, Forms)> = forms
                .quarters()
                .into_iter()
                .map(|q| (q.middle(), halvings + 1, q))
                .collect();
            // The least middle first: a zero is met before the budget runs out along it.
            quarters.sort_by(|a, b| b.0.total_cmp(&a.0));
            stack.extend(quarters);
        }
        Ok((Regularity::Regular, examined))
    }
}

impl NurbsSurface<3> {
    /// Whether the offset of the surface by `d` along `S_u x S_v` is regular over `over`
    /// (the pin's `certify_regular(k, s, d, Some(box))`): `(1 - k1 d)(1 - k2 d) > 0` proved
    /// on every Bezier patch of the box, quartering a patch not proved, the least middle
    /// first, up to [`MAX_REGULARITY_PATCHES`] patches. [`Regularity::NotCertified`] past
    /// that, for a patch on a pole's band (the pin's factored forms at a distance are not
    /// ported: the offset's own fold check reads the band from the factor), and for forms
    /// that are not finite. No fold is proved, but a patch not certified with a point where
    /// `Q` (its middle or a corner) or `X'^2` (a corner) is not above 0 ends the test at once,
    /// [`Regularity::NotCertified`]: the gate of the pin's fold witness (`middle < 0` in
    /// `certify_regular_on`), widened to a zero and to the corners, where a reduced normal
    /// that vanishes shows first. No piece holding that point is certified (its least
    /// coefficient, less its bound, would have to rise above the form's value there), so
    /// quartering on only spends the patches (row PF4399: a fold of a shell 12 into its
    /// walls, a sculpted form's collapsed corner, 20,000 patches each, seconds).
    ///
    /// # Errors
    ///
    /// Those of [`NurbsSurface::bernstein_over`].
    pub fn certify_offset_regular(&self, d: f64, over: Extent2d) -> Result<Regularity> {
        Ok(self.offset_regular_counted(d, over)?.0)
    }

    /// [`Self::certify_offset_regular`], with the number of patches examined.
    fn offset_regular_counted(&self, d: f64, over: Extent2d) -> Result<(Regularity, usize)> {
        let spans = |axis, lo: f64, hi: f64| -> Vec<f64> {
            let mut c = vec![lo];
            c.extend(
                self.knot_vector(axis)
                    .breakpoints()
                    .map(|(k, _)| k)
                    .filter(|&k| lo < k && k < hi),
            );
            c.push(hi);
            c
        };
        let (lo, hi) = (over.min(), over.max());
        let (us, vs) = (
            spans(ParamAxis::U, lo.x, hi.x),
            spans(ParamAxis::V, lo.y, hi.y),
        );
        let poles = self.pole_factors();
        let mut stack: Vec<(f64, u32, OffsetForms)> = Vec::new();
        for u in us.windows(2) {
            for v in vs.windows(2) {
                let (&[u0, u1], &[v0, v1]) = (u, v) else {
                    continue;
                };
                if !(u0 < u1 && v0 < v1) {
                    continue;
                }
                let Some(b) = Extent2d::from_bounds(u0, v0, u1, v1) else {
                    continue;
                };
                let on_band = |p: &PoleFactor| {
                    let (a, z) = p.band();
                    match p.across() {
                        ParamAxis::U => u0 < z && a < u1,
                        ParamAxis::V => v0 < z && a < v1,
                    }
                };
                if poles.iter().any(on_band) {
                    return Ok((Regularity::NotCertified, 0));
                }
                let patch = self.local_patch_over(&b)?;
                let Some(forms) = OffsetForms::new(&patch, d) else {
                    return Ok((Regularity::NotCertified, 0));
                };
                stack.push((forms.middle(), 0, forms));
            }
        }
        // The search's budget: each patch whole, and the splits past them (the pin's #33464).
        let budget = stack.len().saturating_add(MAX_REGULARITY_PATCHES);
        let mut examined = 0usize;
        while let Some((_, halvings, forms)) = stack.pop() {
            examined += 1;
            if forms.certified() {
                continue;
            }
            // Not above 0 at a point: never certified (see above).
            if forms.not_above_zero_at_a_point() || examined > budget || halvings >= MAX_HALVINGS {
                return Ok((Regularity::NotCertified, examined));
            }
            let mut quarters: Vec<(f64, u32, OffsetForms)> = forms
                .quarters()
                .into_iter()
                .map(|q| (q.middle(), halvings + 1, q))
                .collect();
            quarters.sort_by(|a, b| b.0.total_cmp(&a.0));
            stack.extend(quarters);
        }
        Ok((Regularity::Regular, examined))
    }
}

/// The most halvings of a join's line whose dot product its coefficients do not decide
/// ([`NurbsSurface::certify_unfolded`]). A limit on the work, not a proof. A line that runs from a
/// ring of radius `R` to one of `r` asks about `log2(R / r)` of them beside the small ring, 10
/// for the round of 9.99 on a rim of 10 (row PF7564).
const MAX_JOIN_SPLITS: usize = 16;

/// The reduced partial across `axis` of the numerators `p` with weight `w`:
/// `P_a`, or `w P_a - w_a P` for a rational patch (`w^2 S_a`, a positive multiple of the
/// partial wherever the weight is not zero). The patch's own point leaves it unchanged:
/// `w (P - c w)_a - w_a (P - c w) = w P_a - w_a P`.
///
/// Beside a point the `Q` of [`point_divided_out`] gives, along the lines that run to the point,
/// that partial over `λ`.
fn reduced_partial(p: &Bounded3, w: Option<&Bounded>, axis: ParamAxis) -> Option<Bounded3> {
    let along = |f: &Bounded3| match axis {
        ParamAxis::U => f.deriv_u(),
        ParamAxis::V => f.deriv_v(),
    };
    match w {
        None => Some(along(p)),
        Some(w) => {
            let wa = match axis {
                ParamAxis::U => w.deriv_u(),
                ParamAxis::V => w.deriv_v(),
            };
            along(p).mul_each(w).ok()?.sub(&p.mul_each(&wa).ok()?).ok()
        }
    }
}

/// The side `high` (else low) across `axis` of the form `f`: its last (first) row of
/// coefficients across `axis`, the restriction of `f` to that side, with `f`'s bound.
fn side(f: &Bounded, axis: ParamAxis, high: bool) -> Option<Bounded> {
    let (du, dv) = f.f.degrees();
    let c = f.f.coefficients();
    let (rows, cols) = (du + 1, dv + 1);
    let (coefficients, degrees): (Vec<f64>, _) = match axis {
        ParamAxis::U => {
            let i = if high { du } else { 0 };
            (c.get(i * cols..(i + 1) * cols)?.to_vec(), (0, dv))
        }
        ParamAxis::V => {
            let j = if high { dv } else { 0 };
            (
                (0..rows)
                    .map(|i| c.get(i * cols + j).copied())
                    .collect::<Option<_>>()?,
                (du, 0),
            )
        }
    };
    let f2 = Bernstein2::new(degrees.0, degrees.1, coefficients).ok()?;
    Some(Bounded { f: f2, err: f.err })
}

/// Whether the dot product of `a` and `b`, two partials along one line (degree 0 in the other
/// parameter), is above its bound on the whole line: every coefficient less the bound positive,
/// halving the line where not, at most [`MAX_JOIN_SPLITS`] times along each branch.
///
/// The partials are halved and their product formed on each piece, not the product halved: its
/// bound is their own times the largest of their coefficients, so on a line from a wide ring to
/// a narrow one the whole line's is the wide ring's, and stays above the narrow ring's product
/// however often that is halved (row PF7564).
// perf: a product per piece where one product was halved; a line decided whole costs the same.
fn turn_acute(a: Bounded3, b: Bounded3) -> bool {
    let mut stack = vec![(a, b, 0usize)];
    while let Some((a, b, depth)) = stack.pop() {
        let Ok(d) = a.dot(&b) else {
            return false;
        };
        if !d.is_finite() {
            return false;
        }
        if positive(d.f.min_coefficient() - d.err) {
            continue;
        }
        // a coefficient's bound below 0 at a line's middle: the exact form is below 0 there
        if depth >= MAX_JOIN_SPLITS || d.f.eval(0.5, 0.5) + d.err < 0.0 {
            return false;
        }
        let (du, _) = d.f.degrees();
        let halves = if du == 0 {
            [(Half::Lower, Half::Lower), (Half::Lower, Half::Upper)]
        } else {
            [(Half::Lower, Half::Lower), (Half::Upper, Half::Lower)]
        };
        stack.extend(halves.map(|(u, v)| {
            let of = |p: &Bounded3| p.map(|f| f.quarter(u, v));
            (of(&a), of(&b), depth + 1)
        }));
    }
    true
}

impl NurbsSurface<3> {
    /// Whether the surface turns back nowhere: its normal vanishes nowhere
    /// ([`Self::certify_regular`], so no control line of it reverses through a cusp inside a
    /// patch), and across each line where it may be only `C0` its two one-sided partials
    /// across the line make an acute angle (it does not turn back across the line). Those
    /// lines are the interior knots of multiplicity at least the degree, and the seam of
    /// each direction in `seams` (a direction in which the surface closes: its last span
    /// meets its first). The angle is proved as every Bernstein coefficient of the
    /// dot product of the two reduced partials (`w P_a - w_a P`, a positive multiple of
    /// `S_a`) along the line, less its running error bound, above 0; a line not proved is
    /// halved, at most `MAX_JOIN_SPLITS` times. [`Regularity::NotCertified`] where any of
    /// this is not proved, or a weight is not positive. All of it is proved of every surface
    /// whose control points are within `within` of these ([`Self::certify_regular`]).
    ///
    /// This certifies what `SmBSplineSurface` test 5 reads off the net ("a planar control
    /// net that doubles back on itself"): a control net may turn back where the surface does
    /// not, as the off-surface corner rows of a rational circle swept round a bend tighter
    /// than their reach do (PF1532).
    ///
    /// # Errors
    ///
    /// Those of [`NurbsSurface::bernstein_over`]; [`NurbsSurfaceError::Stopped`] as
    /// [`Self::certify_regular`].
    pub fn certify_unfolded(
        &self,
        seams: &[ParamAxis],
        within: f64,
        stop: &Stop,
    ) -> Result<Regularity> {
        self.certify_unfolded_to_points(seams, &[], within, stop)
    }

    /// [`Self::certify_unfolded`] of a surface that runs out to a point on each side in `points`,
    /// a direction and its low end or, where true, its high one (row `PF8632`): the normal
    /// vanishes on such a side, folded or not, so what is asked beside it is the normal with that
    /// zero divided out (module docs), the point included. Every line is asked as before, one that
    /// runs to a point with the same zero divided out. [`Regularity::NotCertified`] too where a
    /// side given is not one point as numbers ([`Self::one_point_exactly`]), or one patch has two
    /// of them.
    ///
    /// # Errors
    ///
    /// Those of [`Self::certify_unfolded`].
    pub fn certify_unfolded_to_points(
        &self,
        seams: &[ParamAxis],
        points: &[(ParamAxis, bool)],
        within: f64,
        stop: &Stop,
    ) -> Result<Regularity> {
        let one_point = |&(axis, high): &(ParamAxis, bool)| {
            let ends = self.knot_vector(axis).domain();
            let along = match axis {
                ParamAxis::U => ParamAxis::V,
                ParamAxis::V => ParamAxis::U,
            };
            self.one_point_exactly(along, if high { ends.max() } else { ends.min() })
        };
        if !points.iter().all(one_point) {
            return Ok(Regularity::NotCertified);
        }
        let patches = self.local_patches()?;
        let counts = [ParamAxis::U, ParamAxis::V].map(|a| {
            let breaks = self.knot_vector(a).breakpoints().count();
            breaks.saturating_sub(1)
        });
        // the sides in `points` of the patch on these spans
        let beside = |[iu, iv]: [usize; 2]| {
            points.iter().copied().filter(move |&(axis, high)| {
                let (i, n) = match axis {
                    ParamAxis::U => (iu, counts[0]),
                    ParamAxis::V => (iv, counts[1]),
                };
                if high { i + 1 == n } else { i == 0 }
            })
        };
        if patches.iter().any(|p| beside(p.span).nth(1).is_some()) {
            return Ok(Regularity::NotCertified);
        }
        let point = |span| beside(span).next();
        if self.regular_over(&patches, point, within, stop)?.0 != Regularity::Regular {
            return Ok(Regularity::NotCertified);
        }
        // the spans along each direction, as `local_patches` orders its patches (U-major)
        let spans = |axis: ParamAxis| -> Vec<(f64, usize)> {
            let breaks: Vec<(f64, usize)> = self.knot_vector(axis).breakpoints().collect();
            breaks
                .windows(2)
                .filter_map(|w| match *w {
                    [(a, _), (b, m)] if a < b => Some((b, m)),
                    _ => None,
                })
                .collect()
        };
        // each span's upper end and that end's multiplicity
        let (us, vs) = (spans(ParamAxis::U), spans(ParamAxis::V));
        if patches.len() != us.len() * vs.len() {
            return Ok(Regularity::NotCertified);
        }
        let form = |iu: usize, iv: usize| patches.get(iu * vs.len() + iv);
        for (axis, along, count_across) in
            [(ParamAxis::U, &us, vs.len()), (ParamAxis::V, &vs, us.len())]
        {
            let degree = self.degree(axis);
            let n = along.len();
            // each join: the span below the line and the span above it
            let mut joins: Vec<(usize, usize)> = along
                .iter()
                .enumerate()
                .take(n.saturating_sub(1))
                .filter(|&(_, &(_, m))| m >= degree)
                .map(|(i, _)| (i, i + 1))
                .collect();
            if seams.contains(&axis) && n > 0 {
                joins.push((n - 1, 0));
            }
            for &(lo, hi) in &joins {
                for k in 0..count_across {
                    let pair = match axis {
                        ParamAxis::U => (form(lo, k), form(hi, k)),
                        ParamAxis::V => (form(k, lo), form(k, hi)),
                    };
                    let (Some(below), Some(above)) = pair else {
                        return Ok(Regularity::NotCertified);
                    };
                    let edge = |patch: &LocalPatch, high: bool| -> Option<Bounded3> {
                        let (p, w) = match point(patch.span) {
                            Some(at) if at.0 != axis => point_divided_out(patch, at, within)?,
                            _ => widened(patch, within)?,
                        };
                        let d = reduced_partial(&p, w.as_ref(), axis)?;
                        Some(Poly3::new(
                            side(&d.x, axis, high)?,
                            side(&d.y, axis, high)?,
                            side(&d.z, axis, high)?,
                        ))
                    };
                    let sides = edge(below, true).zip(edge(above, false));
                    if !sides.is_some_and(|(b, a)| turn_acute(b, a)) {
                        return Ok(Regularity::NotCertified);
                    }
                }
            }
        }
        Ok(Regularity::Regular)
    }
}

#[cfg(test)]
mod tests {
    use core::f64::consts::FRAC_1_SQRT_2;

    use super::*;
    use scx_nurbs::KnotVector;

    use crate::Net;

    /// A bilinear patch: the square `[0, 1]²` scaled by `a` along `x`.
    fn square(a: f64, z: [f64; 4]) -> NurbsSurface<3> {
        let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(
            2,
            2,
            vec![
                [0.0, 0.0, z[0]],
                [0.0, 1.0, z[1]],
                [a, 0.0, z[2]],
                [a, 1.0, z[3]],
            ],
        )
        .unwrap();
        NurbsSurface::new(k.clone(), k, net, None).unwrap()
    }

    /// A set stop ends the proof at its first patch (PF4625, the pin's cancel check in
    /// `certify_regular_on`); a clear one leaves the answer as it was.
    #[test]
    fn a_set_stop_ends_the_regularity_proof() {
        let stop = Stop::new();
        stop.set();
        let s = square(2.0, [0.0, 1.0, 1.0, 0.0]);
        assert_eq!(
            s.certify_regular(0.0, &stop),
            Err(NurbsSurfaceError::Stopped(Stopped))
        );
        assert_eq!(
            s.certify_unfolded(&[], 0.0, &stop),
            Err(NurbsSurfaceError::Stopped(Stopped))
        );
        assert_eq!(
            s.certify_regular(0.0, &Stop::new()).unwrap(),
            Regularity::Regular
        );
    }

    #[test]
    fn a_flat_square_and_a_saddle_are_regular() {
        assert_eq!(
            square(1.0, [0.0; 4])
                .certify_regular(0.0, &Stop::new())
                .unwrap(),
            Regularity::Regular
        );
        assert_eq!(
            square(2.0, [0.0, 1.0, 1.0, 0.0])
                .certify_regular(0.0, &Stop::new())
                .unwrap(),
            Regularity::Regular
        );
    }

    /// Row `PF8632` (t2 1279Y): `S = (35 + u, v (1 - u - d u), 0)`, whose far side is a point at
    /// `d = 0` and else a line of length `d`, before which the normal `1 - u - d u` changes sign.
    /// From either end, in either direction.
    #[test]
    fn a_side_a_rounding_off_one_point_is_not_certified_as_one() {
        let of = |d: f64, high: bool, turned: bool| {
            let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let at = |i: usize, j: usize| {
                let (i, j) = if turned { (j, i) } else { (i, j) };
                let far = (i == 1) == high;
                let y = if j == 0 {
                    0.0
                } else if far {
                    -d
                } else {
                    1.0
                };
                [if far { 36.0 } else { 35.0 }, y, 0.0]
            };
            let net = vec![at(0, 0), at(0, 1), at(1, 0), at(1, 1)];
            let s = NurbsSurface::new(k.clone(), k, Net::new(2, 2, net).unwrap(), None).unwrap();
            let axis = if turned { ParamAxis::V } else { ParamAxis::U };
            s.certify_unfolded_to_points(&[], &[(axis, high)], 5e-6, &Stop::new())
                .unwrap()
        };
        for (high, turned) in [(true, false), (false, false), (true, true), (false, true)] {
            assert_eq!(
                of(0.0, high, turned),
                Regularity::Regular,
                "{high} {turned}"
            );
            for d in [16.0 * f64::EPSILON, -16.0 * f64::EPSILON, 1e-6] {
                let r = of(d, high, turned);
                assert_eq!(r, Regularity::NotCertified, "{d:e} {high} {turned}");
            }
        }
    }

    /// A patch collapsed to a line (its `x` scale 0) has no normal anywhere.
    #[test]
    fn a_patch_with_no_normal_is_not_certified() {
        assert_eq!(
            square(0.0, [0.0; 4])
                .certify_regular(0.0, &Stop::new())
                .unwrap(),
            Regularity::NotCertified
        );
    }

    /// A bowtie (the corners `(1, 0)` and `(1, 1)` swapped) turns over along a line: its
    /// normal vanishes there and the budget runs out along it.
    #[test]
    fn a_patch_that_turns_over_is_not_certified() {
        let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(
            2,
            2,
            vec![
                [0.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [1.0, 1.0, 0.0],
                [1.0, 0.0, 0.0],
            ],
        )
        .unwrap();
        let s = NurbsSurface::new(k.clone(), k, net, None).unwrap();
        assert_eq!(
            s.certify_regular(0.0, &Stop::new()).unwrap(),
            Regularity::NotCertified
        );
    }

    /// A strip swept along `z` from the parabola leaving the origin along `a` and arriving
    /// along `b` (its tangent `(1 - u) a + u b`), each point moved by `at`.
    fn strip(a: [f64; 2], b: [f64; 2], at: impl Fn([f64; 3]) -> [f64; 3]) -> NurbsSurface<3> {
        let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let c1 = [0.5 * a[0], 0.5 * a[1]];
        let c2 = [c1[0] + 0.5 * b[0], c1[1] + 0.5 * b[1]];
        let pts = [[0.0, 0.0], c1, c2]
            .into_iter()
            .flat_map(|[x, y]| [at([x, y, 0.0]), at([x, y, 1.0])])
            .collect();
        NurbsSurface::new(ku, kv, Net::new(3, 2, pts).unwrap(), None).unwrap()
    }

    /// The forms of the surface's only Bezier patch.
    fn only_patch(s: &NurbsSurface<3>) -> Forms {
        let patches = s.local_patches().unwrap();
        let [patch] = patches.as_slice() else {
            panic!("one patch");
        };
        Forms::new(patch, 0.0).unwrap()
    }

    /// Row PF6265: the strip whose section leaves along `a = (1, e)` and arrives along
    /// `b = (-2, e)`, turning through all but about `3e/2` of a half turn, is regular: its
    /// normal `(e, 3u - 1, 0)` is never 0 (least length `e`, at `u = 1/3`). `X'^2` has the
    /// coefficient `a . b = e^2 - 2 < 0` at its middle, and a piece straddling `u = 1/3` is
    /// positive only once it is about `e` wide: at `e = 1e-3` the squared forms alone ran out
    /// of patches ([`Regularity::NotCertified`] before this row). `N'_x = e > 0` proves the
    /// patch whole. Turned about a skew axis (each component of the normal then changes sign;
    /// the bisector of the corner normals separates) and moved far from the origin, it still
    /// does.
    #[test]
    fn a_turning_strip_is_proved_from_one_direction() {
        let e = 1e-3;
        let s = strip([1.0, e], [-2.0, e], |p| p);
        let forms = only_patch(&s);
        assert!(!forms.squared_certified());
        assert!(forms.separated());
        assert_eq!(
            s.certify_regular(0.0, &Stop::new()).unwrap(),
            Regularity::Regular
        );
        // a turn about `(1, 2, 3) / |.|` by 0.7 radians, then a move by `(1e3, -2e3, 5e2)`
        let (k, t) = ([1.0, 2.0, 3.0].map(|x: f64| x / 14.0_f64.sqrt()), 0.7_f64);
        let turned = |p: [f64; 3]| {
            let (c, sn) = (scx_num::fmath::cos(t), scx_num::fmath::sin(t));
            let kp = k[0] * p[0] + k[1] * p[1] + k[2] * p[2];
            let x = [
                k[1] * p[2] - k[2] * p[1],
                k[2] * p[0] - k[0] * p[2],
                k[0] * p[1] - k[1] * p[0],
            ];
            let r: [f64; 3] =
                core::array::from_fn(|i| p[i] * c + x[i] * sn + k[i] * kp * (1.0 - c));
            [r[0] + 1e3, r[1] - 2e3, r[2] + 5e2]
        };
        let s = strip([1.0, e], [-2.0, e], turned);
        assert!(only_patch(&s).separated());
        assert_eq!(
            s.certify_regular(0.0, &Stop::new()).unwrap(),
            Regularity::Regular
        );
    }

    /// Row PF7028: the top of a box 2 by 3 as a bicubic of one span, its inner control point moved
    /// by `(-s, 0, h)`. Its normal is `(-3 h B_u, -2 h B_v, 6 - 3 s B_u)`, `B = B1(u) B1(v)`, which is
    /// 0 nowhere for any `h` but 0: `B_u = 2 / s` where the last part is. So the surface is
    /// proved regular, at `h = 1e-15` too, though it folds back over itself from `s = 1.5` as
    /// the flat one does. Asked to within half the zone it is not, wherever `h` is within it.
    #[test]
    fn a_fold_flat_to_rounding_is_not_certified_within_the_zone() {
        let net = |s: f64, h: f64| {
            let k = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
            let points = (0..4)
                .flat_map(|i| (0..4).map(move |j| (i, j)))
                .map(|(i, j)| {
                    let on = if (i, j) == (1, 1) { 1.0 } else { 0.0 };
                    [
                        2.0 * f64::from(i) / 3.0 - s * on,
                        f64::from(j),
                        1.0 + h * on,
                    ]
                })
                .collect();
            NurbsSurface::new(k(), k(), Net::new(4, 4, points).unwrap(), None).unwrap()
        };
        let zone = 1e-5;
        for h in [4.0 * f64::EPSILON, 1e-12, 1e-8, 1e-5] {
            for s in [1.6, 2.0, 3.0] {
                let n = net(s, h);
                assert_eq!(
                    n.certify_regular(0.0, &Stop::new()).unwrap(),
                    Regularity::Regular,
                    "s {s} h {h}"
                );
                for got in [
                    n.certify_regular(0.5 * zone, &Stop::new()).unwrap(),
                    n.certify_unfolded(&[], 0.5 * zone, &Stop::new()).unwrap(),
                ] {
                    assert_eq!(got, Regularity::NotCertified, "s {s} h {h}");
                }
            }
        }
        // no fold, or a bend with room in it
        for (s, h) in [
            (0.0, 0.0),
            (1.0, 0.0),
            (1.4, 0.0),
            (1.6, 0.02),
            (2.0, 0.02),
            (3.0, 1.1),
        ] {
            assert_eq!(
                net(s, h)
                    .certify_unfolded(&[], 0.5 * zone, &Stop::new())
                    .unwrap(),
                Regularity::Regular,
                "s {s} h {h}"
            );
        }
    }

    /// Row PF7564: a cone from a ring of 10 to one of 0.01, its circle four exact arcs, turns back
    /// nowhere, and is proved so within half the zone: at each joint of two arcs the partials
    /// along the circle agree, in proportion to the radius, so the narrow ring's product is a
    /// millionth of the wide ring's. With one arc's side turned back at the joint it is not
    /// proved, nor with the narrow ring no wider than the zone.
    #[test]
    fn a_wide_ring_run_to_a_narrow_one_is_proved_unfolded_at_its_joints() {
        let cone = |r: f64, back: bool| {
            let ku = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
            let kv = vec![0.0, 0.0, 1.0, 1.0];
            let ring = [
                [1.0, 0.0],
                [1.0, 1.0],
                [0.0, 1.0],
                [-1.0, 1.0],
                [-1.0, 0.0],
                [-1.0, -1.0],
                [0.0, -1.0],
                [1.0, -1.0],
                [1.0, 0.0],
            ];
            let mut points = Vec::new();
            let mut weights = Vec::new();
            for (i, [x, y]) in ring.into_iter().enumerate() {
                // the second arc leaves the joint at (0, 1) the way the first came
                let x = if back && i == 3 { 1.0 } else { x };
                let w = if i % 2 == 0 { 1.0 } else { FRAC_1_SQRT_2 };
                points.extend([[10.0 * x, 10.0 * y, 0.0], [r * x, r * y, 10.0]]);
                weights.extend([w, w]);
            }
            NurbsSurface::new(
                KnotVector::new(2, ku).unwrap(),
                KnotVector::new(1, kv).unwrap(),
                Net::new(9, 2, points).unwrap(),
                Some(Net::new(9, 2, weights).unwrap()),
            )
            .unwrap()
        };
        let asked = |s: &NurbsSurface<3>| {
            s.certify_unfolded(&[ParamAxis::U], 5e-6, &Stop::new())
                .unwrap()
        };
        assert_eq!(asked(&cone(0.01, false)), Regularity::Regular);
        assert_eq!(asked(&cone(5.0, false)), Regularity::Regular);
        assert_eq!(asked(&cone(0.01, true)), Regularity::NotCertified);
        assert_eq!(asked(&cone(5.0, true)), Regularity::NotCertified);
        assert_eq!(asked(&cone(1e-6, false)), Regularity::NotCertified);
    }

    /// A strip whose section turns back on itself (`b = -a`) has a cusp along `u = 1/2`
    /// (`N' = 0` there): no direction separates it and it is not certified.
    #[test]
    fn a_strip_with_a_cusp_is_not_certified() {
        let s = strip([1.0, 0.0], [-1.0, 0.0], |p| p);
        assert!(!only_patch(&s).separated());
        assert_eq!(
            s.certify_regular(0.0, &Stop::new()).unwrap(),
            Regularity::NotCertified
        );
    }

    /// Row PF4399: a patch not certified with a point where `Q` or `X'^2` is not above 0
    /// ends the offset's test at once. The quarter cylinder of radius 5 offset 6 in folds
    /// everywhere (`Q < 0`), the square collapsed to a line has no normal, and a flat
    /// bilinear patch whose sides leave its first corner along one line has none at that
    /// corner: each is
    /// [`Regularity::NotCertified`] at its first patch, where the quartering ran to
    /// [`MAX_REGULARITY_PATCHES`] before. The cylinder offset short of its axis is still
    /// proved.
    #[test]
    fn a_point_not_above_zero_ends_the_offset_test() {
        use crate::pole_factor::tests::rational;
        let h = FRAC_1_SQRT_2;
        let quarter = rational(
            2,
            1,
            &[
                &[([5.0, 0.0, 0.0], 1.0), ([5.0, 0.0, 10.0], 1.0)],
                &[([5.0, 5.0, 0.0], h), ([5.0, 5.0, 10.0], h)],
                &[([0.0, 5.0, 0.0], 1.0), ([0.0, 5.0, 10.0], 1.0)],
            ],
        );
        let all = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        assert_eq!(
            quarter.offset_regular_counted(-6.0, all).unwrap(),
            (Regularity::NotCertified, 1)
        );
        assert_eq!(
            square(0.0, [0.0; 4])
                .offset_regular_counted(1.0, all)
                .unwrap(),
            (Regularity::NotCertified, 1)
        );
        let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let pts = vec![
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 2.0, 0.0],
            [1.0, 1.0, 0.0],
        ];
        let pinched = NurbsSurface::new(k.clone(), k, Net::new(2, 2, pts).unwrap(), None).unwrap();
        assert_eq!(
            pinched.offset_regular_counted(0.5, all).unwrap(),
            (Regularity::NotCertified, 1)
        );
        assert_eq!(
            quarter.offset_regular_counted(-4.0, all).unwrap().0,
            Regularity::Regular
        );
    }

    /// The pin's #35632, `a_vanishing_normal_inside_the_domain_is_not_searched_down_to_single_steps`,
    /// with the point inside too: the flat patch `((u-a)^2 - (v-a)^2, 2 (u-a)(v-a), 0)` has the
    /// normal `4 ((u-a)^2 + (v-a)^2)`, 0 at `(a, a)` alone. Both tests end after a few hundred
    /// patches where they ran to [`MAX_REGULARITY_PATCHES`].
    #[test]
    fn a_vanishing_normal_ends_the_search_early() {
        let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let all = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        for a in [0.0, 1.0 / 3.0, 0.7] {
            // the Bernstein coefficients of (t-a)^2 and t-a
            let sq = [a * a, a * a - a, (1.0 - a) * (1.0 - a)];
            let li = [-a, 0.5 - a, 1.0 - a];
            let pts = (0..9)
                .map(|n| (n / 3, n % 3))
                .map(|(i, j)| [sq[i] - sq[j], 2.0 * li[i] * li[j], 0.0])
                .collect();
            let net = Net::new(3, 3, pts).unwrap();
            let s = NurbsSurface::new(k.clone(), k.clone(), net, None).unwrap();
            let plain = s
                .regular_over(&s.local_patches().unwrap(), |_| None, 0.0, &Stop::new())
                .unwrap();
            let offset = s.offset_regular_counted(0.5, all).unwrap();
            for (what, (got, examined)) in [("plain", plain), ("offset", offset)] {
                assert_eq!(got, Regularity::NotCertified, "{what} {a}");
                assert!(examined < 400, "{what} {a}: {examined}");
            }
        }
    }

    /// A quarter of the cylinder of radius 5 about `z` (its normal `S_u x S_v` outward):
    /// moved out by any distance, or in by less than its radius, it is regular; in by more
    /// it folds, and is not certified. A plane is regular at any distance.
    #[test]
    fn a_cylinder_offset_is_regular_short_of_its_axis() {
        use crate::pole_factor::tests::rational;
        let h = FRAC_1_SQRT_2;
        let quarter = rational(
            2,
            1,
            &[
                &[([5.0, 0.0, 0.0], 1.0), ([5.0, 0.0, 10.0], 1.0)],
                &[([5.0, 5.0, 0.0], h), ([5.0, 5.0, 10.0], h)],
                &[([0.0, 5.0, 0.0], 1.0), ([0.0, 5.0, 10.0], 1.0)],
            ],
        );
        let all = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let part = Extent2d::from_bounds(0.25, 0.1, 0.75, 0.6).unwrap();
        for d in [4.9, 4.0, 1.0, -4.0, -4.9, -40.0] {
            for over in [all, part] {
                assert_eq!(
                    quarter.certify_offset_regular(-d, over).unwrap(),
                    Regularity::Regular,
                    "in by {d}"
                );
            }
        }
        for d in [5.1, 6.0, 50.0] {
            assert_eq!(
                quarter.certify_offset_regular(-d, all).unwrap(),
                Regularity::NotCertified,
                "in by {d}"
            );
        }
        for d in [-100.0, 3.0, 100.0] {
            assert_eq!(
                square(1.0, [0.0; 4])
                    .certify_offset_regular(d, all)
                    .unwrap(),
                Regularity::Regular
            );
        }
    }

    /// The pin's smooth polar cap is regular up to its pole (its normal there is the limit),
    /// also turned over (`u` and `v` swapped, the pole across `u`); a cone's apex is not
    /// (the pin's `sharp_cone_pole_is_not_falsely_certified`).
    #[test]
    fn a_smooth_pole_is_regular_and_a_sharp_one_is_not() {
        use crate::pole_factor::tests::{cone, polar_cap, rational};
        let cap = polar_cap();
        assert_eq!(
            cap.certify_regular(0.0, &Stop::new()).unwrap(),
            Regularity::Regular
        );
        let (pts, ws) = (cap.points(), cap.weights().unwrap());
        let rows: Vec<Vec<([f64; 3], f64)>> = (0..3)
            .map(|j| {
                (0..3)
                    .map(|i| (*pts.get(i, j).unwrap(), *ws.get(i, j).unwrap()))
                    .collect()
            })
            .collect();
        let rows: Vec<&[([f64; 3], f64)]> = rows.iter().map(Vec::as_slice).collect();
        assert_eq!(
            rational(2, 2, &rows)
                .certify_regular(0.0, &Stop::new())
                .unwrap(),
            Regularity::Regular
        );
        assert_eq!(
            cone().certify_regular(0.0, &Stop::new()).unwrap(),
            Regularity::NotCertified
        );
    }
}
