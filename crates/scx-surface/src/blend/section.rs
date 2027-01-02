// Written for solidcorex. Apache-2.0.
//! The section generator (row BL2): a station's cross-section as a rational Bézier curve in
//! closed form, in the plane of the station.
//!
//! - [`Section::Chord`]: the line between the feet.
//! - [`Section::Circle`]: the ball's arc, a rational quadratic through the feet with its
//!   apex where the tangents meet (two arcs past 120°).
//! - [`Section::Conic`]: the quadratic with the same ends and apex and the middle weight
//!   `rho / (1 - rho)`. Between feet held from the edge ([`Size::Chords`]) the apex is where the
//!   faces' tangents in the station's plane meet.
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

use super::{
    Blend, FeetNear, Fullness, SavedFullness, Section, SectionError, SmoothOrder, Station, station,
};

mod absorbed;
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
            Fullness::Unimodal | Fullness::Saved(SavedFullness::Unimodal) => {
                return unimodal::weight_series(n, x);
            }
            Fullness::LeadIn(l) => return lead_in::weight_series(l.get(), x),
            Fullness::EqualArea | Fullness::Saved(SavedFullness::EqualArea) => {}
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
        Fullness::EqualArea
        | Fullness::Unimodal
        | Fullness::MiddleRadius(_)
        | Fullness::Saved(_) => form::Crossing::Plain,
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
    /// - [`SectionError::MiddleRadiusUnreachable`] where no weight gives the middle radius, and
    ///   [`SectionError::MiddleRadiusUndecided`] where the search ends before that is told.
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
                    _ if self.size().from_edge() => self.held_apex(station)?,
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

impl Blend {
    /// Where the faces' tangents in the station's plane at feet held from the edge meet
    /// ([`Size::Chords`](super::Size::Chords)). No centre stands off both faces there, and a face's
    /// normal may lean out of the plane. [`SectionError::NoWedge`] where the two do not meet ahead
    /// of both feet, on the way back to the edge: a conic between them would leave a face backwards.
    fn held_apex(&self, station: &FeetNear) -> Result<Vec3, SectionError> {
        let (c, d, [m1, m2]) = station::edge_section(self, station.t, station.uv)
            .ok_or(SectionError::NoJet { support: None })?;
        let [f1, f2] = station.feet.map(vec);
        // along the face's section at the foot, towards the edge
        let back = |f: Vec3, m: Vec3| {
            let t = d.cross(m);
            if t.dot(c - f) < 0.0 { -t } else { t }
        };
        let (t1, t2) = (back(f1, m1), back(f2, m2));
        let ahead = |from: Vec3, t: Vec3, to: Vec3, other: Vec3| {
            let across = d.cross(other);
            (to - from).dot(across) / t.dot(across)
        };
        let (s1, s2) = (ahead(f1, t1, f2, t2), ahead(f2, t2, f1, t1));
        if s1 > 0.0 && s2 > 0.0 && s1.is_finite() && s2.is_finite() {
            Ok(f1 + t1 * s1)
        } else {
            Err(SectionError::NoWedge { cos: m1.dot(m2) })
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

/// The top of the weights a middle radius is sought in (between planes the section
/// shrinks into the corner as `w` rises to 1).
const MIDDLE_TOP: f64 = 1.0 - 1.0e-9;
/// The bottom (the section flattens towards the chord as `w` falls).
const MIDDLE_BOTTOM: f64 = -1.0e6;
/// The middle radius solve's steps at most.
const MIDDLE_STEPS: usize = 200;

/// The order-`n` jet at each foot, less what of it runs along the support and does not help (row
/// `BL56`, issue #3382).
///
/// The form's end controls are the feet's jets up to order `n`. The jets below `n` are kept whole. Of
/// the order-`n` one the part along the foot's unit normal `m` gives the section its contact of order
/// `n`, and is kept as it is. The part across the section's plane, along `m_1 x m_2`, would turn the
/// section at the foot out of the support's normal section (Meusnier), and is dropped: it lies in both
/// supports' tangent planes. The part in the plane and along the support changes no curvature at the
/// foot, only how fast the section leaves it, and is kept by [`share`]: where a wall bends towards the
/// ball it slows the section down on its way to the corner, and without it the section runs out
/// through the walls; where the walls bend away it would speed the section up, and is dropped. The
/// pin drops it everywhere, as scx did up to 0.6.0: a section of such a record (`Fullness::Saved`) and a
/// lead-in do (`holds` is `false`). Between straight walls `c_n` is zero for `n >= 2`, so nothing
/// changes there.
fn held_in(n: usize, holds: bool, jets: &mut [[Vec3; feet::JETS]; 2], normals: [Vec3; 2]) {
    let across = normals[0].cross(normals[1]);
    for (c, m) in jets.iter_mut().zip(normals) {
        // along the support in the section's plane, as long as `across`
        let along = m.cross(across);
        let first = c.get(1).map_or(0.0, |c| along.dot(*c));
        if let Some(top) = c.get_mut(n) {
            let own = along.dot(*top);
            let kept = if holds {
                share(slowing(n, own / first))
            } else {
                0.0
            };
            *top = m * m.dot(*top);
            if kept > 0.0 {
                *top += along * (kept * own / along.dot(along));
            }
        }
    }
}

/// Whether the section of `fullness` of `blend` keeps what of the feet's jets along the supports slows
/// it down ([`held_in`]). Not where both supports are straight across it: there is none, and an
/// enclosure of it is only as narrow as its span, which a certificate would halve for nothing.
pub(super) fn holds(blend: &Blend, fullness: Fullness) -> bool {
    fullness.held_in() && !super::exact::straight_across(blend)
}

/// `ratio`, the order-`n` jet's part along the support over the first's, signed so that it is above
/// zero where it slows the section down on its way from the foot: the jet of order `k` enters it times
/// `(-p)^k`.
pub(in crate::blend) fn slowing<R: scx_num::ring::Ring>(n: usize, ratio: R) -> R {
    if n.is_multiple_of(2) {
        ratio
    } else {
        R::lift(0.0) - ratio
    }
}

/// Where [`share`] comes to 1. A bar 24 times as thick as the ball gives 1/64; below 1/256 a section
/// without the part leaves the walls by less than a hundred-millionth of the ball's radius.
pub(in crate::blend) const WHOLE_AT: f64 = 1.0 / 256.0;

/// The coefficients of [`share`] from the fifth power to the ninth.
pub(in crate::blend) const SHARE: [f64; 5] = [126.0, -420.0, 540.0, -315.0, 70.0];

/// The argument of [`share`]'s polynomial, 1 at [`WHOLE_AT`], up to which it is under the rounding of 1.
pub(in crate::blend) const RESTS: f64 = 1.0 / 8192.0;

/// How much of an order-`n` jet's part along the support is kept, by its [`slowing`]: none up to 0, all
/// from [`WHOLE_AT`] on, and between them the polynomial of degree 9 that joins the two with four
/// continuous derivatives, so that a wall that turns from hollow to round leaves no crease in the
/// surface. A share under the rounding of 1 is none.
fn share(slowing: f64) -> f64 {
    let x = slowing / WHOLE_AT;
    if !(x > RESTS) {
        0.0
    } else if x >= 1.0 {
        1.0
    } else {
        let [a, b, c, d, e] = SHARE;
        let x5 = x * x * x * x * x;
        x5 * (a + x * (b + x * (c + x * (d + x * e))))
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
    held_in(n, holds(blend, fullness), &mut jets, normals);
    let crossing = crossing_of(fullness);
    match fullness {
        Fullness::EqualArea | Fullness::Saved(SavedFullness::EqualArea) => {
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
        Fullness::Unimodal | Fullness::Saved(SavedFullness::Unimodal) => {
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

/// For u = 1/(2-w), enclose the middle radius equation and its u derivative.
/// At t = 1/2 the left share in the plain form has jet (1/2, -m, 0), m = n+1,
/// and e = -t/(1-w+wt) has jet (-u, -4u(1-u), 16u(1-u)(2u-1)). The right
/// foot uses 1-t. Differentiating gives the tangent A and acceleration B below.
/// F = |A|^6 - want² |A × B|² has the sign of the gap wherever regular. It
/// stays polynomial even at zero speed, which by itself is not a solution.
fn middle_equation(
    n: usize,
    want: f64,
    [left, right]: &[[Vec3; feet::JETS]; 2],
    u: Ivl,
) -> [Ivl; 2] {
    use scx_num::ring::Ring;
    type T = tay::Tay<Ivl, 2>;
    let u = T::of_terms(u, Ivl::from(1.0));
    let v = T::lift(1.0) - u;
    let m = (n + 1) as f64;
    let (mut a, mut b) = (Vec3::splat(T::zero()), Vec3::splat(T::zero()));
    for (k, (l, r)) in left.iter().zip(right).take(n + 1).enumerate().rev() {
        let k = k as f64;
        let (l, r) = (l.map(T::lift), r.map(T::lift));
        a = (l - r) * (T::lift(2.0 * k) * v - T::lift(m)) - a * u;
        b = (l + r) * (T::lift(k) * (T::lift(m - k) + T::lift(k + 1.0) * u)) - b * u;
    }
    let speed2 = a.dot(a);
    let cross = a.cross(b * (T::lift(-8.0) * v));
    (speed2 * speed2 * speed2 - T::lift(want) * T::lift(want) * cross.dot(cross)).c
}

/// The jets of both feet with the first foot as the origin.
fn about_the_first(jets: &[[Vec3; feet::JETS]; 2]) -> [[Vec3; feet::JETS]; 2] {
    let [[origin, ..], _] = *jets;
    jets.map(|mut foot| {
        let [at, ..] = &mut foot;
        *at -= origin;
        foot
    })
}

/// The spans of weights looked at for one middle radius at most.
const MIDDLE_SPANS: usize = 4096;

/// Visit smaller weights first. Only pass a falling bracket to Illinois once
/// F' excludes a second crossing there. A touch needs no sign change.
///
/// Unreachable only where every span is ruled out; a span left open, or the last one paid for,
/// is [`SectionError::MiddleRadiusUndecided`], since a weight may lie in it or past it.
// perf: up to MIDDLE_SPANS spans for one section, where walls between planes read none.
fn middle_bracket(
    n: usize,
    radius: Length,
    jets: &[[Vec3; feet::JETS]; 2],
    gap: &impl Fn(f64) -> Result<f64, SectionError>,
) -> Result<(f64, f64), SectionError> {
    let want = radius.mm();
    let undecided = Err(SectionError::MiddleRadiusUndecided { radius });
    let mut pending = vec![Ivl::new(MIDDLE_BOTTOM, MIDDLE_TOP)];
    // Bound the work on degenerate data. Never jump over an unresolved span.
    for _ in 0..MIDDLE_SPANS {
        let Some(Ivl { lo, hi }) = pending.pop() else {
            return Err(SectionError::MiddleRadiusUnreachable { radius });
        };
        let u = Ivl::from(1.0) / (Ivl::from(2.0) - Ivl::new(lo, hi));
        let [f, df] = middle_equation(n, want, jets, u);
        if f.mig() > 0.0 || df.lo > 0.0 {
            continue;
        }
        if df.hi < 0.0 {
            if gap(lo)? >= 0.0 && gap(hi)? <= 0.0 {
                return Ok((lo, hi));
            }
            continue;
        }
        let mid = 2.0 - 1.0 / u.mid();
        // At the solver's resolution, keep only a touch on the actual curve.
        if !(lo < mid && mid < hi) || hi - lo <= 1.0e-15 * (1.0 - lo) {
            let w = 0.5 * (lo + hi);
            if gap(w)? == 0.0 {
                return Ok((w, w));
            }
            return undecided;
        }
        pending.push(Ivl::new(mid, hi));
        pending.push(Ivl::new(lo, mid));
    }
    undecided
}

/// The smaller weight giving the middle radius. Between planes the radius falls all
/// the way to the top weight, so keep the cheap bracket there.
///
/// Beside a round wall the radius is flat about its least value, where the rounding of a place far
/// out would choose the weight (at 1e8 it moved the section's middle by 2.4e-5). There the trial
/// curves are drawn about the first foot.
/// The Illinois method halves a kept end's value when the same end moves twice.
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
    let flat = jets.iter().all(|foot| {
        foot.iter()
            .take(n + 1)
            .skip(2)
            .all(|c| *c == Vec3::splat(0.0))
    });
    let near = if flat { *jets } else { about_the_first(jets) };
    let jets = &near;
    // the radius less the one asked for, at w
    let gap = |w: f64| -> Result<f64, SectionError> {
        let curve = smooth_curve(n, form::Crossing::Plain, w, jets)?;
        let r = middle_radius(&curve).ok_or(unreachable)?;
        Ok(r - want)
    };
    let (mut lo, mut hi) = if flat {
        (-1.0, MIDDLE_TOP)
    } else {
        middle_bracket(n, radius, jets, &gap)?
    };
    if lo == hi {
        return Ok(lo);
    }
    let (mut flo, mut fhi) = (gap(lo)?, gap(hi)?);
    if fhi > 0.0 {
        return Err(unreachable);
    }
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
