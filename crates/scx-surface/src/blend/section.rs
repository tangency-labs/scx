// Written for solidcorex. Apache-2.0.
//! The section generator (row BL2): a station's cross-section as a rational Bézier curve in
//! closed form, in the plane of the station.
//!
//! - [`Section::Chord`]: the line between the feet.
//! - [`Section::Circle`]: the ball's arc, a rational quadratic through the feet with its
//!   apex where the tangents meet (two arcs past 120°).
//! - [`Section::Conic`]: the quadratic with the same ends and apex and the middle weight
//!   `rho / (1 - rho)`.
//! - [`Section::Smooth`]: the Gⁿ section of the pin's generator (`super::section::form`), of
//!   degree `3n + 1`, from the feet's jets to order `n` (`super::section::feet`), so that it
//!   meets each support with contact of order `n + 1`. Its weight is the equal-area root
//!   (`super::section::area`), proved, or the one giving the middle radius asked for, or a
//!   lead-in's closed form (`super::section::lead_in`).
//!
//! The weight is solved per (order, half angle) with no table and no cache in the
//! definition; a [`SectionMemo`] the caller owns keeps one call's answers (R15).

// `!(x < 0.0)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use std::collections::BTreeMap;

use scx_num::interval::Ivl;
use scx_num::ring::acos_clamped;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

use super::{Blend, FeetNear, Fullness, Section, SectionError, SmoothOrder, Station};

mod area;
mod cells;
mod feet;
pub(super) mod form;
pub(super) mod lead_in;
pub(crate) mod tay;
#[cfg(test)]
mod tests;
mod unimodal;
pub(crate) use area::{GAUSS_NODES, GAUSS_WEIGHTS};

/// A station's section: the curve from foot 0 to foot 1, and for a Gⁿ section its weight.
#[derive(Debug, Clone, PartialEq)]
pub struct SectionCurve {
    curve: NurbsCurve<3>,
    weight: Option<f64>,
    proved: Option<Ivl>,
}

impl SectionCurve {
    /// The curve, on `[0, 1]`, from foot 0 to foot 1.
    #[must_use]
    pub const fn curve(&self) -> &NurbsCurve<3> {
        &self.curve
    }

    /// A Gⁿ section's weight (the pin's thumbweight), `None` for the other sections.
    #[must_use]
    pub const fn weight(&self) -> Option<f64> {
        self.weight
    }

    /// For a section whose weight follows from its wedge ([`Fullness::EqualArea`],
    /// [`Fullness::Unimodal`], [`Fullness::LeadIn`]), the interval proved to hold the exact weight
    /// (R16); [`SectionCurve::weight`] lies in it.
    #[must_use]
    pub const fn proved_weight(&self) -> Option<Ivl> {
        self.proved
    }
}

/// The absolute tolerance of the coefficients of `I`'s series in `w` (the integrals are of
/// order 1).
const DERIVATIVE_TOLERANCE: f64 = 1.0e-9;

/// The equal-area weights one call has solved, by order and half angle: owned by the
/// caller and dropped with it (R15). A weight found here is the same as a fresh solve's.
#[derive(Debug, Clone, Default)]
pub struct SectionMemo {
    roots: BTreeMap<(usize, u64), (f64, Ivl)>,
    spans: BTreeMap<(usize, u64, u64), Option<Ivl>>,
    derivs: BTreeMap<(usize, u64, u64), Option<tay::Tay<Ivl, { cells::SERIES }>>>,
}

impl SectionMemo {
    /// An empty memo.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// The weights kept.
    #[must_use]
    pub fn len(&self) -> usize {
        self.roots.len()
    }

    /// No weight is kept.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.roots.is_empty()
    }

    /// The series of the weight of order `n` and `fullness` along the variable `s` the cosine
    /// `x` between the radii is a series of: every coefficient encloses the exact one at each
    /// point `x` covers. `None` where the fullness has no series, the cosine leaves `(-1, 1)`,
    /// a weight or an integral is not decided, or a coefficient is not finite.
    pub(super) fn weight_series(
        &mut self,
        fullness: Fullness,
        n: usize,
        x: [Ivl; cells::SERIES],
    ) -> Option<[Ivl; cells::SERIES]> {
        match fullness {
            Fullness::Unimodal => return unimodal::weight_series(n, x),
            Fullness::LeadIn(l) => return lead_in::weight_series(l.get(), x),
            Fullness::EqualArea => {}
            Fullness::MiddleRadius(_) => return None,
        }
        let u = tay::half_angle(&tay::Tay { c: x });
        let target = tay::target(&u);
        let u0 = u.at(0);
        let key = (n, u0.lo.to_bits(), u0.hi.to_bits());
        let proved = if let Some(&hit) = self.spans.get(&key) {
            hit
        } else {
            let p = area::equal_area_weight_over(n, u0).ok().map(|w| w.proved);
            self.spans.insert(key, p);
            p
        }?;
        // `I`'s coefficients in `w` over the proved root, widened outward to a grid of
        // 2^-36 so that the roots of the stations of one run (the same wedge, up to
        // rounding) share one integral
        let grid = 68_719_476_736.0_f64; // 2^36
        let wide = Ivl::new(
            (proved.lo * grid).floor() / grid,
            (proved.hi * grid).ceil() / grid,
        );
        let key = (n, wide.lo.to_bits(), wide.hi.to_bits());
        let d = if let Some(&hit) = self.derivs.get(&key) {
            hit
        } else {
            let d = area::derivatives::<{ cells::SERIES }>(n, wide, DERIVATIVE_TOLERANCE);
            self.derivs.insert(key, d);
            d
        }?;
        if !(d.at(1).hi < 0.0) {
            return None;
        }
        let ws = tay::invert(&target, &d, wide);
        ws.c.iter().all(|c| c.is_finite()).then_some(ws.c)
    }

    /// The equal-area weight of order `n` at half angle `u`, kept or solved.
    fn weight(&mut self, n: usize, u: f64) -> Result<(f64, Ivl), area::WeightFailure> {
        let key = (n, u.to_bits());
        if let Some(&hit) = self.roots.get(&key) {
            return Ok(hit);
        }
        let w = area::equal_area_weight(n, u)?;
        self.roots.insert(key, (w.w, w.proved));
        Ok((w.w, w.proved))
    }
}

/// How a Gⁿ section of `fullness` crosses between its supports.
pub(crate) fn crossing_of(fullness: Fullness) -> form::Crossing {
    match fullness {
        Fullness::LeadIn(l) => lead_in::crossing(l.get()),
        Fullness::EqualArea | Fullness::Unimodal | Fullness::MiddleRadius(_) => {
            form::Crossing::Plain
        }
    }
}

/// The order `n` of a Gⁿ section.
pub(crate) const fn order_of(o: SmoothOrder) -> usize {
    match o {
        SmoothOrder::G2 => 2,
        SmoothOrder::G3 => 3,
        SmoothOrder::G4 => 4,
    }
}

fn vec(p: Point3) -> Vec3 {
    p - Point3::ORIGIN
}

fn finite(v: Vec3) -> bool {
    v.x.is_finite() && v.y.is_finite() && v.z.is_finite()
}

/// A Bézier curve of degree `points.len() - 1` on `[0, 1]`, rational with `weights`.
fn bezier(points: &[Vec3], weights: Option<Vec<f64>>) -> Result<NurbsCurve<3>, SectionError> {
    let degree = points.len().saturating_sub(1);
    let mut knots = vec![0.0; degree + 1];
    knots.extend(core::iter::repeat_n(1.0, degree + 1));
    curve(degree, knots, points, weights)
}

fn curve(
    degree: usize,
    knots: Vec<f64>,
    points: &[Vec3],
    weights: Option<Vec<f64>>,
) -> Result<NurbsCurve<3>, SectionError> {
    if !points.iter().all(|&p| finite(p)) {
        return Err(SectionError::NotFinite);
    }
    let kv = KnotVector::new(degree, knots).map_err(|_| SectionError::NotFinite)?;
    let pts = points.iter().map(|p| [p.x, p.y, p.z]).collect();
    NurbsCurve::new(kv, pts, weights).map_err(|_| SectionError::NotFinite)
}

/// The wedge of a station: the centre, the radii to the feet and the radius.
struct Wedge {
    c: Vec3,
    a: Vec3,
    b: Vec3,
    r: f64,
}

impl Wedge {
    fn of(station: &FeetNear) -> Self {
        let c = vec(station.centre);
        let [f1, f2] = station.feet;
        let [r, _] = station.offsets;
        Self {
            c,
            a: vec(f1) - c,
            b: vec(f2) - c,
            r,
        }
    }

    /// The cosine of the angle between the radii.
    fn cos(&self) -> f64 {
        self.a.dot(self.b) / (self.r * self.r)
    }

    /// Where the tangents at the ends of the radii `a` and `b` meet, and `cos(theta/2)` of
    /// the angle `theta` between them, from `m = a + b`: `|m| = 2 r cos(theta/2)` and the
    /// apex `c + 2 r^2 m / |m|^2`.
    fn apex(&self, a: Vec3, b: Vec3) -> Result<(Vec3, f64), SectionError> {
        let m = a + b;
        let mm = m.dot(m);
        let half = sqrt(mm) / (2.0 * self.r);
        if !(half > 1.0e-12 && half < 1.0 - 1.0e-15) {
            return Err(SectionError::NoWedge { cos: self.cos() });
        }
        Ok((self.c + m * (2.0 * self.r * self.r / mm), half))
    }

    /// Where the tangents at the feet meet, square to the radii `a` and `b` whatever their
    /// lengths (two unequal offsets, row `PF1391`): `c + a + t ((b - a) . b) / (t . b)`
    /// with `t = (a x b) x a` (the pin's `tangent_conic`). Refused as [`Wedge::apex`] is,
    /// by the cosine of the angle between the radii.
    fn apex_of_tangents(&self) -> Result<Vec3, SectionError> {
        let (a, b) = (self.a, self.b);
        let cos = a.dot(b) / sqrt(a.dot(a) * b.dot(b));
        let half = sqrt(0.5 * (1.0 + cos));
        if !(half > 1.0e-12 && half < 1.0 - 1.0e-15) {
            return Err(SectionError::NoWedge { cos });
        }
        let t = a.cross(b).cross(a);
        Ok(self.c + a + t * ((b - a).dot(b) / t.dot(b)))
    }
}

impl Blend {
    /// The section at `station` (a station of this blend): the curve between its feet of
    /// [`Blend::section`]'s shape, using `memo` for the equal-area weights of this call.
    ///
    /// # Errors
    ///
    /// - [`SectionError::NoWedge`] where the radii to the feet coincide or are opposite (no
    ///   apex) for a circle, conic or Gⁿ section.
    /// - [`SectionError::WeightUndecided`] where the equal-area weight is not proved.
    /// - [`SectionError::MiddleRadiusUnreachable`] where no weight gives the middle radius.
    /// - [`SectionError::NoJet`] where a support's jet at its foot is missing or not finite,
    ///   or the station's Jacobian is singular.
    /// - [`SectionError::NotFinite`] where a control point is not finite.
    pub fn section_at(
        &self,
        station: &Station,
        memo: &mut SectionMemo,
    ) -> Result<SectionCurve, SectionError> {
        self.section_near(&station.near(), memo)
    }

    /// [`Blend::section_at`] at feet Newton left unproved ([`Blend::feet_from`]): the same
    /// curve from the same values, for a caller that samples (the pin's sampled fit solves
    /// its stations in `f64` and proves none, row `PF3856`).
    ///
    /// # Errors
    ///
    /// As [`Blend::section_at`].
    pub fn section_near(
        &self,
        station: &FeetNear,
        memo: &mut SectionMemo,
    ) -> Result<SectionCurve, SectionError> {
        let [f1, f2] = station.feet;
        let plain = |curve| SectionCurve {
            curve,
            weight: None,
            proved: None,
        };
        match self.section() {
            Section::Chord => Ok(plain(bezier(&[vec(f1), vec(f2)], None)?)),
            Section::Circle => circle(&Wedge::of(station)).map(plain),
            Section::Conic(rho) => {
                let wedge = Wedge::of(station);
                let apex = match station.offsets {
                    [r1, r2] if r1 != r2 => wedge.apex_of_tangents()?,
                    _ => wedge.apex(wedge.a, wedge.b)?.0,
                };
                let k = rho.get() / (1.0 - rho.get());
                let points = [vec(f1), apex, vec(f2)];
                Ok(plain(bezier(&points, Some(vec![1.0, k, 1.0]))?))
            }
            Section::Smooth { order, fullness } => smooth(self, station, order, fullness, memo),
        }
    }
}

/// The ball's arc: one rational quadratic up to 120°, else two.
fn circle(wedge: &Wedge) -> Result<NurbsCurve<3>, SectionError> {
    let (c, a, b) = (wedge.c, wedge.a, wedge.b);
    let (apex, half) = wedge.apex(a, b)?;
    if half >= 0.5 {
        return bezier(&[c + a, apex, c + b], Some(vec![1.0, half, 1.0]));
    }
    let m = a + b;
    let mid = m * (wedge.r / sqrt(m.dot(m)));
    let (apex1, h1) = wedge.apex(a, mid)?;
    let (apex2, h2) = wedge.apex(mid, b)?;
    let points = [c + a, apex1, c + mid, apex2, c + b];
    let knots = vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0];
    curve(2, knots, &points, Some(vec![1.0, h1, 1.0, h2, 1.0]))
}

/// The Gⁿ section of order `n` and `crossing` at weight `w` from the feet's jets.
fn smooth_curve(
    n: usize,
    crossing: form::Crossing,
    w: f64,
    jets: &[[Vec3; feet::JETS]; 2],
) -> Result<NurbsCurve<3>, SectionError> {
    let form = form::form_in(n, crossing, w);
    let [c1, c2] = jets;
    let [g1, g2] = &form.g;
    let points: Vec<Vec3> = form
        .w
        .iter()
        .enumerate()
        .map(|(j, &wj)| {
            let mut p = Vec3::new(0.0, 0.0, 0.0);
            for (gk, ck) in g1.iter().zip(c1).chain(g2.iter().zip(c2)) {
                p += *ck * gk.get(j).copied().unwrap_or(0.0);
            }
            p * (1.0 / wj)
        })
        .collect();
    bezier(&points, Some(form.w))
}

/// The radius of curvature of `curve` at its middle, `|P'|^3 / |P' x P''|`.
fn middle_radius(curve: &NurbsCurve<3>) -> Option<f64> {
    let [_, d1, d2] = curve.derivs::<3>(0.5, Approach::Above).ok()?;
    let (d1, d2) = (Vec3::from(d1), Vec3::from(d2));
    let s = sqrt(d1.dot(d1));
    let k = d1.cross(d2);
    let r = s * s * s / sqrt(k.dot(k));
    r.is_finite().then_some(r)
}

/// The top of the weights a middle radius is sought in (the section shrinks into the
/// corner as `w` rises to 1).
const MIDDLE_TOP: f64 = 1.0 - 1.0e-9;
/// The bottom (the section flattens towards the chord as `w` falls).
const MIDDLE_BOTTOM: f64 = -1.0e6;
/// The middle radius solve's steps at most.
const MIDDLE_STEPS: usize = 200;

/// The jets of order `n` at each foot taken along that foot's unit normal only (row BL56).
///
/// The form's end controls are the feet's jets up to order `n`. The jets below `n` fix the
/// contact of order `n` and are kept whole. The order-`n` jet's part along the support
/// carries the feet's own order-`n` travel, which the wedge's frame does not see. Kept, it
/// bends the section at the foot away from the support's normal section (Meusnier), so the
/// pin keeps only the normal part `m (m · c_n)`. Between planes `c_n` is zero for `n >= 2`,
/// so nothing changes there.
pub(super) fn onto_normal(n: usize, jets: &mut [[Vec3; feet::JETS]; 2], normals: [Vec3; 2]) {
    for (c, m) in jets.iter_mut().zip(normals) {
        if let Some(top) = c.get_mut(n) {
            *top = m * m.dot(*top);
        }
    }
}

fn smooth(
    blend: &Blend,
    station: &FeetNear,
    order: SmoothOrder,
    fullness: Fullness,
    memo: &mut SectionMemo,
) -> Result<SectionCurve, SectionError> {
    let n = order_of(order);
    let wedge = Wedge::of(station);
    let x = wedge.cos();
    if !(x > -1.0 && x < 1.0) {
        return Err(SectionError::NoWedge { cos: x });
    }
    let (mut jets, normals) = feet::feet_jets(blend, station)
        .map_err(|feet::NoJets(s)| SectionError::NoJet { support: s })?;
    onto_normal(n, &mut jets, normals);
    let crossing = crossing_of(fullness);
    match fullness {
        Fullness::EqualArea => {
            let u = 0.5 * acos_clamped(x);
            let (w, proved) = memo.weight(n, u).map_err(|f| match f {
                area::WeightFailure::NoWedge => SectionError::NoWedge { cos: x },
                area::WeightFailure::Undecided => SectionError::WeightUndecided {
                    order,
                    half_angle: u,
                },
            })?;
            Ok(SectionCurve {
                curve: smooth_curve(n, crossing, w, &jets)?,
                weight: Some(w),
                proved: Some(proved),
            })
        }
        Fullness::Unimodal => {
            let (w, proved) = unimodal::unimodal_weight(n, x).map_err(|f| match f {
                area::WeightFailure::NoWedge => SectionError::NoWedge { cos: x },
                area::WeightFailure::Undecided => SectionError::WeightUndecided {
                    order,
                    half_angle: 0.5 * acos_clamped(x),
                },
            })?;
            Ok(SectionCurve {
                curve: smooth_curve(n, crossing, w, &jets)?,
                weight: Some(w),
                proved: Some(proved),
            })
        }
        Fullness::LeadIn(l) => {
            let (w, proved) = lead_in::lead_in_weight(l.get(), x).map_err(|f| match f {
                area::WeightFailure::NoWedge => SectionError::NoWedge { cos: x },
                area::WeightFailure::Undecided => SectionError::WeightUndecided {
                    order,
                    half_angle: 0.5 * acos_clamped(x),
                },
            })?;
            Ok(SectionCurve {
                curve: smooth_curve(n, crossing, w, &jets)?,
                weight: Some(w),
                proved: Some(proved),
            })
        }
        Fullness::MiddleRadius(radius) => {
            let w = middle_weight(n, radius, &jets)?;
            Ok(SectionCurve {
                curve: smooth_curve(n, crossing, w, &jets)?,
                weight: Some(w),
                proved: None,
            })
        }
    }
}

/// The weight whose section has the middle radius `radius`: the radius falls as the weight
/// rises, so a bracket grown below `-1` holds it, and the Illinois method (regula falsi that
/// halves a kept end's value when the same end moves twice) narrows it, bisecting a step
/// that falls outside.
fn middle_weight(
    n: usize,
    radius: Length,
    jets: &[[Vec3; feet::JETS]; 2],
) -> Result<f64, SectionError> {
    let want = radius.mm();
    let unreachable = SectionError::MiddleRadiusUnreachable { radius };
    if !(want.is_finite() && want > 0.0) {
        return Err(unreachable);
    }
    // the radius less the one asked for, at w
    let gap = |w: f64| -> Result<f64, SectionError> {
        let curve = smooth_curve(n, form::Crossing::Plain, w, jets)?;
        let r = middle_radius(&curve).ok_or(unreachable)?;
        Ok(r - want)
    };
    let mut hi = MIDDLE_TOP;
    let mut fhi = gap(hi)?;
    if fhi > 0.0 {
        return Err(unreachable);
    }
    let mut lo = -1.0_f64;
    let mut flo = gap(lo)?;
    while flo < 0.0 {
        (hi, fhi) = (lo, flo);
        lo = 2.0 * lo - 1.0;
        if lo < MIDDLE_BOTTOM {
            return Err(unreachable);
        }
        flo = gap(lo)?;
    }
    // which end moved last: 1 the low, -1 the high
    let mut moved = 0_i8;
    for _ in 0..MIDDLE_STEPS {
        if hi - lo <= 1.0e-15 * (1.0 - lo) || flo == 0.0 || fhi == 0.0 {
            break;
        }
        let mut mid = (lo * fhi - hi * flo) / (fhi - flo);
        if !(mid > lo && mid < hi) {
            mid = 0.5 * (lo + hi);
        }
        let f = gap(mid)?;
        if f > 0.0 {
            (lo, flo) = (mid, f);
            if moved == 1 {
                fhi *= 0.5;
            }
            moved = 1;
        } else {
            (hi, fhi) = (mid, f);
            if moved == -1 {
                flo *= 0.5;
            }
            moved = -1;
        }
    }
    Ok(if flo == 0.0 {
        lo
    } else if fhi == 0.0 {
        hi
    } else {
        0.5 * (lo + hi)
    })
}
