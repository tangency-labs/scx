// Written for solidcorex. Apache-2.0.
//! The survey path's rim answer for two NURBS patches on one basis whose four rims are
//! shared (research 73 §36, row `SM6f`).
//!
//! Two patches with the same degrees, knots and weights, whose boundary control rows agree
//! within `e`, meet along their four rims: by partition of unity each rim of the first is
//! within `e` of the second's. The survey cannot answer them: every solve that reaches a
//! rim is non-isolated there, and where two rims meet the surfaces are tangent. This module
//! proves instead that the rims are the whole intersection, to within a strip `δ`, and
//! answers the four rims as branches.
//!
//! # The proof (73 §36.1)
//!
//! Write `E(p) = S_A(p) - S_B(p) = Σ ΔP_ij R_ij(p)` on the common rational basis `R_ij`,
//! split into the rim rows' part `E_K` (`|E_K| <= e`) and the interior's `E_I`. A point of
//! both surfaces is `S_A(p) = S_B(q)`; then, by the mean value theorem along the segment
//! from `p` to `q`, `J d = E(p)` with `d = q - p` and `J` a mean of `S_B`'s Jacobian on the
//! segment. Over a pair of boxes `P`, `Q` (`p` in `P`, `q` in `Q`) the segment lies in
//! their hull `H`, so `J`'s columns lie in the enclosures of `S_B`'s partials over `H`, and
//! `ν = J_u x J_v` in their cross product. `ν . J d = 0`, so `ν . E_I(p) = -ν . E_K(p)`.
//! When `ν . ΔP_ij` has one sign and magnitude at least `m` for every interior control
//! point whose basis function reaches `P`, `ν . E_I(p)` is at least `m W(p)` in magnitude,
//! where `W = Σ_interior R_ij`, so `W(p) <= e |ν| / m`.
//!
//! `W >= (w_min / w_max) f(u) g(v)` with `f`, `g` the sums of each direction's interior
//! B-splines, which are bounded below off a strip of width `ρ` along each end of a clamped
//! knot vector in closed form. The widest strip with `δ = ρ |S_u|` (or `|S_v|`) at most
//! `tol / 4` in space is taken first, giving a floor `w` on `W` off it. Then box pairs from
//! the whole domain against itself: a pair whose boxes are apart holds no common point, a
//! pair whose bound `e |ν| / m` is under `w` holds none off the strip, and the others are
//! split (or the proof is given up). So every common point lies within `δ` of a rim.
//!
//! Anything the proof does not reach answers `None`: the survey runs as before.

use std::sync::Arc;

use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{About, EnclosureCause, NurbsSurface, NurbsSurfaceError, ParamAxis};
use scx_surface::Surface;
use scx_surface::no_width::{WEIGHT_SPLITS, weight_halves};

use super::net::up;
use super::traced::{Branch, Certificate, CurveBound, End, Ends, OnSurface, Rim, Traced};
use crate::error::SsiError;

/// The most box pairs the proof tests before it gives up and leaves the pair to the survey.
const MAX_PAIRS: usize = 1 << 14;

/// Two patches on one basis, with their control points' differences.
struct Shared<'s> {
    /// The two operands, as the survey orders them.
    s: [&'s Surface; 2],
    a: &'s NurbsSurface<3>,
    b: &'s NurbsSurface<3>,
    /// `P_A - P_B` per control point, row `i` (u) by column `j` (v), enclosed.
    diff: Vec<Vec3<Ivl>>,
    /// The control point counts along u and v.
    counts: [usize; 2],
    /// The largest rim row difference, an upper bound.
    e: f64,
}

/// The rims of `s[0]` over `e[0]` as the whole intersection with `s[1]` over `e[1]` (module
/// docs), in the caller's order when `swap` (the operands were swapped for the survey);
/// `None` when the patches are not on one basis, their rims are not shared within
/// `tol / 8`, or the proof does not close. Each box pair tested is charged to `budget`.
///
/// # Errors
///
/// [`SsiError::Budget`] when `budget` runs out, [`SsiError::Stopped`] when `stop` is set.
pub(super) fn shared_rims(
    s: [&Surface; 2],
    e: [&Extent2d; 2],
    tol: f64,
    swap: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Traced>, SsiError> {
    let Some(sh) = Shared::of(s, e) else {
        return Ok(None);
    };
    if sh.e.is_nan() || sh.e > 0.125 * tol {
        return Ok(None);
    }
    let Some((w, delta)) = sh.strip(tol) else {
        return Ok(None);
    };
    if !sh.pairs(w, budget, stop)? {
        return Ok(None);
    }
    Ok(sh.branches(delta, swap).map(|branches| Traced {
        branches,
        ..Traced::default()
    }))
}

impl<'s> Shared<'s> {
    /// The two patches when they are NURBS over their whole domains with the same clamped
    /// knots (at least three control points each way) and the same weights.
    fn of(s: [&'s Surface; 2], e: [&Extent2d; 2]) -> Option<Self> {
        let [Surface::Nurbs(a), Surface::Nurbs(b)] = s else {
            return None;
        };
        let domain = a.domain();
        if *e[0] != domain || *e[1] != domain {
            return None;
        }
        for axis in [ParamAxis::U, ParamAxis::V] {
            let (ka, kb) = (a.knot_vector(axis), b.knot_vector(axis));
            if ka.degree() != kb.degree()
                || ka.knots() != kb.knots()
                || !ka.is_clamped()
                || ka.point_count() < 3
            {
                return None;
            }
        }
        match (a.weights(), b.weights()) {
            (None, None) => {}
            (Some(wa), Some(wb)) if wa.points() == wb.points() => {}
            _ => return None,
        }
        let counts = [
            a.knot_vector(ParamAxis::U).point_count(),
            a.knot_vector(ParamAxis::V).point_count(),
        ];
        let (pa, pb) = (a.points().points(), b.points().points());
        if pa.len() != counts[0] * counts[1] || pb.len() != pa.len() {
            return None;
        }
        let diff: Vec<Vec3<Ivl>> = pa
            .iter()
            .zip(pb)
            .map(|(&[px, py, pz], &[qx, qy, qz])| {
                // Equal coordinates differ by exactly 0: shared rims give `e = 0`, and the
                // strip shrinks to the rims (the interval difference would widen it to `ulp`).
                let d = |p: f64, q: f64| {
                    if p == q {
                        Ivl::from(0.0)
                    } else {
                        Ivl::from(p) - Ivl::from(q)
                    }
                };
                Vec3::new(d(px, qx), d(py, qy), d(pz, qz))
            })
            .collect();
        let mut e = 0.0_f64;
        for (k, d) in diff.iter().enumerate() {
            let (i, j) = (k / counts[1], k % counts[1]);
            if i == 0 || j == 0 || i + 1 == counts[0] || j + 1 == counts[1] {
                e = e.max(d.norm().hi);
            }
        }
        Some(Self {
            s,
            a: a.as_ref(),
            b: b.as_ref(),
            diff,
            counts,
            e,
        })
    }

    /// Whether `W < w` at every common point of both surfaces (module docs), by box pairs
    /// from the whole domain against itself: `false` when a pair neither is apart nor
    /// passes the test with a bound under `w` within [`MAX_PAIRS`].
    fn pairs(&self, w: f64, budget: &mut Budget, stop: &Stop) -> Result<bool, SsiError> {
        let domain = self.a.domain();
        let [sa, sb] = self.s;
        let mut stack = vec![(domain, domain)];
        let mut tested = 0_usize;
        while let Some((p, q)) = stack.pop() {
            tested += 1;
            if tested > MAX_PAIRS {
                return Ok(false);
            }
            budget.charge(1)?;
            stop.check()?;
            let (Some(bp), Some(bq)) = (sa.box_over(p), sb.box_over(q)) else {
                return Ok(false);
            };
            if bp.intersect(bq).is_none() {
                continue;
            }
            if self.cone(&p, &q).is_some_and(|wp| wp < w) {
                continue;
            }
            // Split the larger box of the pair at its middle, four ways.
            let area = |x: &Extent2d| (x.x_max() - x.x_min()) * (x.y_max() - x.y_min());
            let quarter = |x: &Extent2d| {
                let m = x.mid();
                [
                    Extent2d::from_bounds(x.x_min(), x.y_min(), m.x, m.y),
                    Extent2d::from_bounds(m.x, x.y_min(), x.x_max(), m.y),
                    Extent2d::from_bounds(x.x_min(), m.y, m.x, x.y_max()),
                    Extent2d::from_bounds(m.x, m.y, x.x_max(), x.y_max()),
                ]
            };
            let split_p = area(&p) >= area(&q);
            let parts = quarter(if split_p { &p } else { &q });
            for part in parts.into_iter().rev() {
                let Some(part) = part else {
                    return Ok(false);
                };
                stack.push(if split_p { (part, q) } else { (p, part) });
            }
        }
        Ok(true)
    }

    /// The test of one pair (module docs): `e |ν| / m`, an upper bound on `W` at any point
    /// of `P` that is a point of the second surface over `Q`, or `None` when `ν . ΔP_ij`
    /// does not keep one sign.
    fn cone(&self, p: &Extent2d, q: &Extent2d) -> Option<f64> {
        let h = p.union(*q);
        let jet = self
            .b
            .partials_over::<1>(
                [
                    Ivl::new(h.x_min(), h.x_max()),
                    Ivl::new(h.y_min(), h.y_max()),
                ],
                0,
                About::Middle,
            )
            .ok()?;
        let vec = |v: [Ivl; 3]| Vec3::new(v[0], v[1], v[2]);
        let nu = vec(jet.get(1, 0)?).cross(vec(jet.get(0, 1)?));
        let reach = |kv: &KnotVector, lo: f64, hi: f64| {
            let (deg, k) = (kv.degree(), kv.knots());
            (1..kv.point_count() - 1)
                .filter(|&i| {
                    let (Some(&s0), Some(&s1)) = (k.get(i), k.get(i + deg + 1)) else {
                        return false;
                    };
                    s0 <= hi && s1 >= lo
                })
                .collect::<Vec<_>>()
        };
        let is = reach(self.a.knot_vector(ParamAxis::U), p.x_min(), p.x_max());
        let js = reach(self.a.knot_vector(ParamAxis::V), p.y_min(), p.y_max());
        let mut sign = 0.0_f64;
        let mut m = f64::INFINITY;
        for &i in &is {
            for &j in &js {
                let d = nu.dot(*self.diff.get(i * self.counts[1] + j)?);
                let (s, mag) = if d.lo > 0.0 {
                    (1.0, d.lo)
                } else if d.hi < 0.0 {
                    (-1.0, -d.hi)
                } else {
                    return None;
                };
                if sign != 0.0 && s != sign {
                    return None;
                }
                sign = s;
                m = m.min(mag);
            }
        }
        if sign == 0.0 || m.is_nan() || m <= 0.0 {
            return None;
        }
        let w = (Ivl::from(self.e) * Ivl::from(nu.norm().hi) / Ivl::from(m)).hi;
        w.is_finite().then_some(w)
    }

    /// The widest strip along the rims within `tol / 4` in space, as `(w, δ)`: every point
    /// where `W < w` lies within `δ <= tol / 4` of a rim (module docs). `None` when no strip
    /// of at least `2^-40` of the end spans is that narrow.
    fn strip(&self, tol: f64) -> Option<(f64, f64)> {
        let ratio = match self.a.weights() {
            None => 1.0,
            Some(ws) => {
                let lo = ws.points().iter().copied().fold(f64::INFINITY, f64::min);
                let hi = ws.points().iter().copied().fold(0.0_f64, f64::max);
                (Ivl::from(lo) / Ivl::from(hi)).lo
            }
        };
        let (ku, kv) = (
            self.a.knot_vector(ParamAxis::U),
            self.a.knot_vector(ParamAxis::V),
        );
        let d = self.a.domain();
        let jet = self
            .a
            .partials_over::<1>(
                [
                    Ivl::new(d.x_min(), d.x_max()),
                    Ivl::new(d.y_min(), d.y_max()),
                ],
                0,
                About::Middle,
            )
            .ok()?;
        let norm = |v: [Ivl; 3]| Vec3::new(v[0], v[1], v[2]).norm().hi;
        let (lu, lv) = (norm(jet.get(1, 0)?), norm(jet.get(0, 1)?));
        // The widest `x` first: the largest `w`, so the fewest pairs to split.
        for k in 2..=40 {
            let x = scx_num::fmath::powi(0.5, k);
            let (Some((ru, fu)), Some((rv, fv))) = (inner_floor(ku, x), inner_floor(kv, x)) else {
                return None;
            };
            let delta = up((ru * lu).max(rv * lv));
            let w = (Ivl::from(ratio) * Ivl::from(fu) * Ivl::from(fv)).lo;
            if delta <= 0.25 * tol && w > 0.0 {
                return Some((w, delta));
            }
        }
        None
    }

    /// The four rims of the first patch as branches, in the caller's order of the
    /// operands; a rim whose control row is one point is no curve and is left out.
    fn branches(&self, delta: f64, swap: bool) -> Option<Vec<Branch>> {
        let s = self.s;
        let d = self.a.domain();
        let reach = self
            .a
            .points()
            .points()
            .iter()
            .chain(self.b.points().points())
            .fold(0.0_f64, |r, p| {
                r.max(p[0].abs()).max(p[1].abs()).max(p[2].abs())
            });
        let span = d
            .x_min()
            .abs()
            .max(d.x_max().abs())
            .max(d.y_min().abs())
            .max(d.y_max().abs());
        let round = up(gamma(64) * (reach + slope(self.a, &d)? * span));
        let on_a = OnSurface::Within(Length::from_mm(round));
        let on_b = OnSurface::Within(Length::from_mm(up(self.e + round)));
        let dist = Length::from_mm(up(delta + self.e + round));
        let mut out = Vec::new();
        for (axis, t) in [
            (ParamAxis::U, d.x_min()),
            (ParamAxis::U, d.x_max()),
            (ParamAxis::V, d.y_min()),
            (ParamAxis::V, d.y_max()),
        ] {
            let curve = self.a.iso(axis, t).ok()?;
            let first = *curve.points().first()?;
            if curve.points().iter().all(|p| *p == first) {
                continue;
            }
            let kv = curve.knot_vector().clone();
            let at = |g: f64| match axis {
                ParamAxis::U => Point2::new(t, g),
                ParamAxis::V => Point2::new(g, t),
            };
            let pcurve = line_on(&kv, at)?;
            let (mut curve, mut pcurve) = (curve, pcurve);
            // Along `n_a x n_b` in the caller's order, at the middle of the rim.
            let (lo, hi) = curve.knot_vector().ends();
            let mid = 0.5 * (lo + hi);
            let step = 1.0e-3 * (hi - lo);
            let tangent = s[0].point(at(mid + step)) - s[0].point(at(mid - step));
            let side = [Approach::Above; 2];
            if let (Some(na), Some(nb)) = (s[0].normal(at(mid), side), s[1].normal(at(mid), side)) {
                let along = tangent.dot(na.as_vec().cross(nb.as_vec()));
                if (along < 0.0) != swap {
                    curve = curve.reversed();
                    pcurve = pcurve.reversed();
                }
            }
            let pc = Curve2::Nurbs(Arc::new(pcurve));
            out.push(Branch {
                curve: Arc::new(curve),
                pcurves: [pc.clone(), pc],
                ends: Ends::Open {
                    start: End::Rim(Rim::Both),
                    end: End::Rim(Rim::Both),
                },
                certificate: Certificate {
                    curve: CurveBound::ToIntersection(dist),
                    on_surface: if swap { [on_b, on_a] } else { [on_a, on_b] },
                    away: None,
                    definitions: None,
                    walls: None,
                    read: None,
                    displaced: false,
                    at_cut: false,
                    stretch: None,
                },
            });
        }
        Some(out)
    }
}

/// An upper bound on the sum of the lengths of `n`'s two partials over `d`.
///
/// A rational surface whose weights the enclosure cannot prove positive over the whole box is
/// bisected as [`scx_surface::no_width::partial_bounds`] bisects it, and the
/// halves' bounds joined.
pub(super) fn slope(n: &NurbsSurface<3>, d: &Extent2d) -> Option<f64> {
    let whole = [
        Ivl::new(d.x_min(), d.x_max()),
        Ivl::new(d.y_min(), d.y_max()),
    ];
    let [u, v] = partial_norms(n, whole, whole, WEIGHT_SPLITS)?;
    Some(u + v)
}

/// The lengths of `n`'s two partials over `b`, upper bounds, halving `b` `depth` times at most
/// where its weights are not proved positive ([`slope`]).
fn partial_norms(
    n: &NurbsSurface<3>,
    b: [Ivl; 2],
    whole: [Ivl; 2],
    depth: u32,
) -> Option<[f64; 2]> {
    match n.partials_over::<1>(b, 0, About::Middle) {
        Ok(jet) => {
            let norm = |v: [Ivl; 3]| Vec3::new(v[0], v[1], v[2]).norm().hi;
            Some([norm(jet.get(1, 0)?), norm(jet.get(0, 1)?)])
        }
        Err(NurbsSurfaceError::Enclosure(EnclosureCause::WeightsNotPositive { .. }))
            if depth > 0 =>
        {
            let [h0, h1] = weight_halves(b, whole);
            let [au, av] = partial_norms(n, h0, whole, depth - 1)?;
            let [bu, bv] = partial_norms(n, h1, whole, depth - 1)?;
            Some([au.max(bu), av.max(bv)])
        }
        Err(_) => None,
    }
}

/// The straight pcurve `at`, linear in its parameter, as a B-spline on the knots `kv`: its
/// control points are its values at the knots' averages, so the two are equal to rounding.
pub(super) fn line_on(kv: &KnotVector, at: impl Fn(f64) -> Point2) -> Option<NurbsCurve<2>> {
    let (deg, k) = (kv.degree(), kv.knots());
    let points = (0..kv.point_count())
        .map(|j| {
            let g = k.get(j + 1..=j + deg).map_or(0.0, |w| {
                w.iter().sum::<f64>() / f64::from(u32::try_from(deg).unwrap_or(1))
            });
            let p = at(g);
            [p.x, p.y]
        })
        .collect();
    NurbsCurve::new(kv.clone(), points, None).ok()
}

/// For a clamped knot vector, `ρ` (rounded up, at least `x` times the longer end span) and
/// a lower bound on the sum of its interior B-splines (all but the first and the last) over
/// the domain less `ρ` at each end; `None` for a span not positive or `x` above a quarter.
///
/// The first B-spline is `((k_{p+1} - u) / s_1)^p` on the first span and zero past it,
/// the last its mirror; the interior sum is one less both. With more than one span their
/// supports do not overlap, so the sum is at least `1 - (1 - x)^p`; on one span it is
/// `1 - (1 - y)^p - y^p` at `y = (u - k_p) / s`, least at the ends, `y = x`.
fn inner_floor(kv: &KnotVector, x: f64) -> Option<(f64, f64)> {
    let (p, k) = (kv.degree(), kv.knots());
    let n = k.len();
    let first = k.get(p + 1)? - k.get(p)?;
    let last = k.get(n.checked_sub(p + 1)?)? - k.get(n.checked_sub(p + 2)?)?;
    if !(first > 0.0 && last > 0.0 && x > 0.0 && x <= 0.25) {
        return None;
    }
    let single = kv.point_count() == p + 1;
    // `ρ` at least `x` times the longer end span, so `ρ` is at least `x` of each: the first
    // B-spline at `k_p + ρ` is at most `(1 - x)^p`, and zero past its span, the last alike.
    let s = first.max(last);
    let rho = up(x * s);
    let pow = |b: Ivl| (0..p).fold(Ivl::from(1.0), |acc, _| acc * b);
    let one = Ivl::from(1.0);
    let xi = Ivl::from(x);
    let f = if single {
        one - pow(one - xi) - pow(xi)
    } else {
        one - pow(one - xi)
    };
    Some((rho, f.lo))
}
