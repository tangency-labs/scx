// Written for solidcorex. Apache-2.0.
//! A screw wall's meridian section: its profile carried back by the screw into the
//! half-plane through the axis along a radial direction, the generator of a wall the motion
//! runs along (a disc square to the axis, whose own chart `(w, theta)` folds where the
//! profile's tangent is the motion's direction).
//!
//! With `e` the unit radial direction, `f = k x e`, and for the profile point `P(w)`:
//! `x = (P - o).e`, `y = (P - o).f`, `zeta = (P - o).k`, `r = hypot(x, y)`, `a = atan2(y, x)`,
//!
//! `M(w) = o + r e + (zeta - lambda a) k`, `lambda = pitch / 2 pi`:
//!
//! `P(w)` turned by `-a(w)`. The screw of `M` over the turn `theta` is the screw of `P` over
//! `theta - a(w)`: the same surface in the chart `(theta + a, w)`, whose `S_w` lies in a
//! half-plane through the axis, so the chart is regular wherever the wall is. The definition
//! is `M` itself, evaluated in any [`Trig`] scalar.
//!
//! The net's generator `M_B` is the C1 cubic Hermite interpolant of `M` and `M'` at nodes in
//! `w`: the stretch's ends and the source's knots inside it (a triple knot where the source is
//! only C0 there), each span halved until its certified distance from `M` meets the aim. The
//! distance is a cell enclosure: on a cell of half width `h` about `c`, with `g = M_B - M`,
//! `|g| <= |g(c)| + |g'(c)| h + (K_B + K_M) h^2 / 2`, `K_B` and `K_M` enclosures of `|M_B''|`
//! and `|M''|` over the cell in rounded interval arithmetic, `M''` from the source's enclosed
//! derivatives by the quotient rule on `r` and `a`. Never sampled.
//!
//! Deviations: the pin has no meridian section (written for solidcorex). No
//! recursion: spans and cells are halved on explicit stacks, at most [`MAX_FIT_SPANS`] spans
//! and [`MAX_CELLS`] cells [`MAX_DEPTH`] deep.

use core::f64::consts::TAU;
use core::fmt;
use std::sync::Arc;

use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::jet::CurveJet;
use scx_num::trig::{Ranged, Trig};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

use super::dual::D1;
use super::series::{self, Ser, SeriesPoint};
use super::{ProceduralError, Screw};

/// The most spans a fit takes: far above a smooth profile's need (a cubic Hermite span's error
/// falls as the fourth power of its width).
pub const MAX_FIT_SPANS: usize = 4096;

/// The most cells one enclosure reads.
const MAX_CELLS: usize = 400_000;

/// The most halvings of one cell.
const MAX_DEPTH: u32 = 40;

/// The share of the aim a cell's second-order remainder may take before the cell is halved:
/// the first-order terms then carry the bound, which is then within a small factor of the
/// distance the cell holds.
const REMAINDER_SHARE: f64 = 16.0;

/// The roundings within which the radial direction is square to the axis: the dot product of
/// two unit vectors (3 products, 2 sums) and their own rounding.
const SQUARE_ROUNDINGS: f64 = 8.0;

/// Why a meridian section is refused.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum SectionFault {
    /// The radial direction is not square to the screw's axis.
    Radial,
    /// The stretch is not inside the source's domain.
    Stretch,
    /// A point of the stretch is not proved in the section's half-plane (`x > 0`).
    HalfPlane,
    /// The section's tangent is not proved non-zero: the motion runs exactly along the
    /// profile there, and the wall has a cusp edge.
    Cusp,
    /// The fit stopped past its aim.
    NotWithin {
        /// The certified bound reached.
        bound: f64,
        /// The aim.
        aim: f64,
    },
    /// The screw moves the profile by a radial law, which carries no section onto itself.
    Law,
    /// The section is not continued past its stretch by its reach: a reach not finite and
    /// non-negative, or the profile's continuation leaves its own form (a weight not positive).
    Reach,
}

impl SectionFault {
    /// The kind: `Exhausted` where the fit stopped past its aim, else `Refused`.
    #[must_use]
    pub const fn kind(self) -> ErrorKind {
        match self {
            Self::NotWithin { .. } => ErrorKind::Exhausted,
            _ => ErrorKind::Refused,
        }
    }

    /// The stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Radial => "section_radial",
            Self::Stretch => "section_stretch",
            Self::HalfPlane => "section_half_plane",
            Self::Cusp => "section_cusp",
            Self::NotWithin { .. } => "section_not_within",
            Self::Law => "section_law",
            Self::Reach => "section_reach",
        }
    }
}

impl fmt::Display for SectionFault {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::Radial => f.write_str("the section's radial direction is not square to the axis"),
            Self::Stretch => f.write_str("the section's stretch is not inside its profile"),
            Self::HalfPlane => {
                f.write_str("a point of the profile is not proved in the section's half-plane")
            }
            Self::Cusp => f.write_str(
                "the motion runs exactly along the profile: the section's tangent vanishes (a cusp edge)",
            ),
            Self::NotWithin { bound, aim } => write!(
                f,
                "the section's fit stopped at {bound}, past its aim {aim}"
            ),
            Self::Law => f.write_str("a radial law carries no meridian section onto itself"),
            Self::Reach => f.write_str("the section is not continued past its stretch by its reach"),
        }
    }
}

fn fault(f: SectionFault) -> ProceduralError {
    ProceduralError::Section(f)
}

/// A screw wall's meridian section (module docs): the profile `source` over its stretch, the
/// screw's frame, the radial direction, and the fitted generator with its certified distance.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Meridian {
    source: Arc<NurbsCurve<3>>,
    origin: Point3,
    axis: UnitVec3,
    radial: UnitVec3,
    lambda: f64,
    /// The distance the fit was asked to meet, which also sets where the certificate's cells
    /// stop halving (so a record's fit certifies again to the same bound).
    aim: f64,
    fit: Arc<NurbsCurve<3>>,
    bound: f64,
}

/// `M` and its partials read in series, `u` unused ([`Meridian::jet`]).
struct At<'a> {
    m: &'a Meridian,
    side: Approach,
}

impl SeriesPoint for At<'_> {
    fn point<const W: usize>(&self, _u: Ser<f64, W>, v: Ser<f64, W>) -> Point3<Ser<f64, W>> {
        self.m.point(v, self.side)
    }
}

/// A vector of intervals.
type IVec = Vec3<Ivl>;

fn lift(v: Vec3) -> IVec {
    v.map(Ivl::from)
}

/// `|v|`'s upper end.
fn norm_hi(v: IVec) -> f64 {
    v.dot(v).sqrt().hi
}

impl Meridian {
    /// The section of `source` over `stretch` (its own parameter) for `screw`, about the
    /// unit `radial` direction, continued past each end of `stretch` until it stands `reach`
    /// from that end's point ([`Meridian::grown`]), fitted within `aim`. The stretch's ends
    /// are nodes of the fit, so its rows there are the section's points.
    ///
    /// # Errors
    ///
    /// [`ProceduralError::Section`]: [`SectionFault::Law`] for a screw with a radial law,
    /// [`SectionFault::Radial`], [`SectionFault::Stretch`], [`SectionFault::Reach`],
    /// [`SectionFault::HalfPlane`], [`SectionFault::Cusp`], and [`SectionFault::NotWithin`]
    /// where the spans' budget ends first; [`ProceduralError::NotFinite`] for an aim not
    /// finite and positive.
    pub(crate) fn new(
        source: &NurbsCurve<3>,
        stretch: Extent1d,
        screw: &Screw,
        radial: UnitVec3,
        aim: f64,
        reach: f64,
    ) -> Result<Self, ProceduralError> {
        let grown = Self::framed(Arc::new(source.clone()), stretch, screw, radial, aim)?
            .grown(stretch, reach)?;
        // the source's own breaks: its continuation's joints are smooth to every order
        let mut breaks = breaks(source);
        breaks.extend([(stretch.min(), false), (stretch.max(), false)]);
        let source = Arc::new(
            source
                .extended(grown)
                .map_err(|_| fault(SectionFault::Reach))?,
        );
        let mut m = Self::framed(source, grown, screw, radial, aim)?;
        let nodes = Self::halved(grown, &breaks, aim, |piece| {
            let piece = m.hermite(piece)?;
            m.enclose(&piece, aim)
        })?;
        m.fit = Arc::new(m.hermite(&nodes)?);
        m.bound = m.certify()?;
        if m.bound.is_nan() || m.bound > aim {
            return Err(fault(SectionFault::NotWithin {
                bound: m.bound,
                aim,
            }));
        }
        Ok(m)
    }

    /// The section of `source` over `stretch` for `screw` about `radial` with the fitted
    /// generator `fit` given (a record's) for `aim`, its distance certified again before it
    /// is kept (whatever it is: the aim only sets the certificate's cells).
    ///
    /// # Errors
    ///
    /// As [`Meridian::new`]; [`ProceduralError::Range`] for a fit that is not a polynomial
    /// cubic over the stretch; [`ProceduralError::NotFinite`] for a distance not certified
    /// finite.
    pub(crate) fn restored(
        source: Arc<NurbsCurve<3>>,
        stretch: Extent1d,
        screw: &Screw,
        radial: UnitVec3,
        fit: Arc<NurbsCurve<3>>,
        aim: f64,
    ) -> Result<Self, ProceduralError> {
        let mut m = Self::framed(source, stretch, screw, radial, aim)?;
        if fit.weights().is_some() || fit.degree() != 3 || !fit.domain().are_same(&stretch) {
            return Err(ProceduralError::Range {
                min: fit.domain().min(),
                max: fit.domain().max(),
            });
        }
        m.fit = fit;
        m.bound = m.certify()?;
        Ok(m)
    }

    /// The section's frame checked, its fit the stretch's chord (replaced by the caller).
    fn framed(
        source: Arc<NurbsCurve<3>>,
        stretch: Extent1d,
        screw: &Screw,
        radial: UnitVec3,
        aim: f64,
    ) -> Result<Self, ProceduralError> {
        if !(aim.is_finite() && aim > 0.0) {
            return Err(ProceduralError::NotFinite);
        }
        if screw.law().is_some_and(|l| !l.is_nought()) {
            return Err(fault(SectionFault::Law));
        }
        let axis = screw.axis();
        if radial.as_vec().dot(axis.as_vec()).abs() > SQUARE_ROUNDINGS * f64::EPSILON {
            return Err(fault(SectionFault::Radial));
        }
        let d = source.domain();
        let (w0, w1) = (stretch.min(), stretch.max());
        if !(w0.is_finite() && w1.is_finite() && w0 < w1 && d.min() <= w0 && w1 <= d.max()) {
            return Err(fault(SectionFault::Stretch));
        }
        let origin = screw.origin();
        let chord = {
            let p = |w: f64| source.point(w, Approach::Above);
            let (a, b) = (p(w0), p(w1));
            match (a, b) {
                (Ok(a), Ok(b)) => NurbsCurve::new(
                    KnotVector::new(1, vec![w0, w0, w1, w1])
                        .map_err(|_| ProceduralError::NotFinite)?,
                    vec![a, b],
                    None,
                )
                .map_err(|_| ProceduralError::NotFinite)?,
                _ => return Err(ProceduralError::NotFinite),
            }
        };
        Ok(Self {
            source,
            origin,
            axis,
            radial,
            lambda: screw.pitch() / TAU,
            aim,
            fit: Arc::new(chord),
            bound: f64::INFINITY,
        })
    }

    /// `stretch` grown past each end to the first parameter found, by doubling then halving
    /// from the first-order guess `reach / |M'|`, where the section stands `reach` from the
    /// end's point; past the source's domain the source is its end piece's polynomial (the
    /// exact continuation, [`NurbsCurve::extended`]). A wall's face ends at its stretch, its
    /// surface reaches on, so a point near the face's side has its foot inside the surface.
    fn grown(&self, stretch: Extent1d, reach: f64) -> Result<Extent1d, ProceduralError> {
        if !(reach.is_finite() && reach >= 0.0) {
            return Err(fault(SectionFault::Reach));
        }
        if reach == 0.0 {
            return Ok(stretch);
        }
        let past = |end: f64, out: f64, side: Approach| -> Result<f64, ProceduralError> {
            let (p0, d0) = self.point_and_tangent(end, side)?;
            let far = |s: f64| {
                self.point_and_tangent(end + out * s, side)
                    .map(|(p, _)| (p - p0).length() >= reach)
            };
            let (mut lo, mut hi) = (0.0, reach / d0.length());
            if !(hi.is_finite() && hi > 0.0) {
                return Err(fault(SectionFault::Cusp));
            }
            let mut doublings = 0_u32;
            while !far(hi)? {
                doublings += 1;
                if doublings > MAX_DEPTH {
                    return Err(fault(SectionFault::Reach));
                }
                (lo, hi) = (hi, 2.0 * hi);
            }
            loop {
                let mid = 0.5 * (lo + hi);
                if !(lo < mid && mid < hi) {
                    break;
                }
                if far(mid)? {
                    hi = mid;
                } else {
                    lo = mid;
                }
            }
            Ok(end + out * hi)
        };
        let lo = past(stretch.min(), -1.0, Approach::Below)?;
        let hi = past(stretch.max(), 1.0, Approach::Above)?;
        Extent1d::new(lo, hi).ok_or_else(|| fault(SectionFault::Reach))
    }

    /// The profile curve.
    pub(crate) fn source(&self) -> &Arc<NurbsCurve<3>> {
        &self.source
    }

    /// The radial direction of the section's half-plane.
    pub(crate) const fn radial(&self) -> UnitVec3 {
        self.radial
    }

    /// The fitted generator, the net's.
    pub(crate) fn fit(&self) -> &Arc<NurbsCurve<3>> {
        &self.fit
    }

    /// The certified distance of the fit from the section.
    pub(crate) const fn bound(&self) -> f64 {
        self.bound
    }

    /// The distance the fit was asked to meet.
    pub(crate) const fn aim(&self) -> f64 {
        self.aim
    }

    /// Where the section or its fit may fail to be twice differentiable: the source's knots
    /// and the fit's, ascending.
    pub(crate) fn knots(&self) -> Vec<f64> {
        let mut out: Vec<f64> = self
            .source
            .knots()
            .iter()
            .chain(self.fit.knots())
            .copied()
            .collect();
        out.sort_by(f64::total_cmp);
        out.dedup();
        out
    }

    /// `M` and `M'` enclosed over `w` (an interval of the stretch).
    pub(crate) fn over(&self, w: Ivl) -> (Point3<Ivl>, Vec3<Ivl>) {
        let p = self.point(D1::u(w), Approach::Above);
        (p.map(|c| c.v), p.map(|c| c.du).to_vec())
    }

    /// `(e, f, k)`: the radial direction, `k x e` and the axis.
    fn frame(&self) -> (Vec3, Vec3, Vec3) {
        let (e, k) = (self.radial.as_vec(), self.axis.as_vec());
        (e, k.cross(e), k)
    }

    /// `M` at `w` in any [`Trig`] scalar, the source read on the piece `side` picks at a knot.
    pub(crate) fn point<T: Trig>(&self, w: T, side: Approach) -> Point3<T> {
        let p = Point3::from_array(self.source.point_over(w, side));
        let (e, f, k) = self.frame();
        let d = p - self.origin.map(T::lift);
        let (e, f, k) = (e.map(T::lift), f.map(T::lift), k.map(T::lift));
        let (x, y, z) = (d.dot(e), d.dot(f), d.dot(k));
        let r = (x * x + y * y).sqrt();
        let a = T::atan2(y, x);
        self.origin.map(T::lift) + e * r + k * (z - T::lift(self.lambda) * a)
    }

    /// `M` and its derivatives to order `D` at `w` (`side` picks a knot's piece).
    pub(crate) fn jet<const D: usize>(&self, w: f64, side: Approach) -> CurveJet<D> {
        let j = series::jet::<D>(&At { m: self, side }, Point2::new(0.0, w));
        let at = |k: usize| j.get(0, k).unwrap_or_else(|| Vec3::splat(f64::NAN));
        CurveJet {
            point: at(0).to_point(),
            d: core::array::from_fn(|k| at(k + 1)),
        }
    }

    /// `M` and `M'` at `w` in `f64`, the source read on the piece `side` picks.
    fn point_and_tangent(&self, w: f64, side: Approach) -> Result<(Point3, Vec3), ProceduralError> {
        let (p, [d1]) = self
            .source
            .jet::<1>(w, side)
            .map_err(|_| ProceduralError::NotFinite)?;
        let (e, f, k) = self.frame();
        let q = Point3::from_array(p) - self.origin;
        let d1 = Vec3::from_array(d1);
        let (x, y, z) = (q.dot(e), q.dot(f), q.dot(k));
        let (x1, y1, z1) = (d1.dot(e), d1.dot(f), d1.dot(k));
        if x.is_nan() || x <= 0.0 {
            return Err(fault(SectionFault::HalfPlane));
        }
        let r = fmath::hypot(x, y);
        let a = fmath::atan2(y, x);
        let r1 = (x * x1 + y * y1) / r;
        let a1 = (x * y1 - y * x1) / (r * r);
        let point = self.origin + e * r + k * (z - self.lambda * a);
        Ok((point, e * r1 + k * (z1 - self.lambda * a1)))
    }

    /// The nodes of a C1 cubic Hermite fit over `stretch`: its ends and the `breaks` inside
    /// it (flagged where the section is only C0 there, a triple knot), each span halved while
    /// `gap` of the fit over its two nodes is past `aim`, at most [`MAX_FIT_SPANS`].
    fn halved(
        stretch: Extent1d,
        breaks: &[(f64, bool)],
        aim: f64,
        gap: impl Fn(&[(f64, bool)]) -> Result<f64, ProceduralError>,
    ) -> Result<Vec<(f64, bool)>, ProceduralError> {
        let (w0, w1) = (stretch.min(), stretch.max());
        let mut nodes: Vec<(f64, bool)> = vec![(w0, true)];
        nodes.extend(breaks.iter().filter(|b| b.0 > w0 && b.0 < w1));
        nodes.sort_by(|x, y| x.0.total_cmp(&y.0));
        nodes.dedup_by(|x, y| {
            let same = x.0 == y.0;
            if same {
                y.1 |= x.1;
            }
            same
        });
        nodes.push((w1, true));
        let triple: Vec<f64> = nodes.iter().filter(|n| n.1).map(|n| n.0).collect();
        let mut stack: Vec<(f64, f64)> = nodes
            .windows(2)
            .filter_map(|p| match p {
                [(a, _), (b, _)] => Some((*a, *b)),
                _ => None,
            })
            .rev()
            .collect();
        let mut done: Vec<(f64, f64)> = Vec::new();
        while let Some((a, b)) = stack.pop() {
            let g = gap(&[(a, true), (b, true)])?;
            let mid = 0.5 * (a + b);
            let room = done.len() + stack.len() + 2 <= MAX_FIT_SPANS && a < mid && mid < b;
            if g > aim && room {
                stack.push((mid, b));
                stack.push((a, mid));
            } else {
                done.push((a, b));
            }
        }
        done.sort_by(|x, y| x.0.total_cmp(&y.0));
        let mut fitted: Vec<(f64, bool)> = done.iter().map(|&(a, _)| (a, false)).collect();
        fitted.push((w1, true));
        for node in &mut fitted {
            node.1 = triple.contains(&node.0);
        }
        Ok(fitted)
    }

    /// The C1 cubic Hermite interpolant of `M` at `nodes` ([`hermite`]).
    fn hermite(&self, nodes: &[(f64, bool)]) -> Result<NurbsCurve<3>, ProceduralError> {
        hermite(nodes, |w, side| {
            let (p, d) = self.point_and_tangent(w, side)?;
            Ok((p.to_array(), d.to_array()))
        })
    }

    /// The certified distance of the fit from `M` over the stretch ([`Meridian::enclose`]),
    /// its cells halved against the aim.
    fn certify(&self) -> Result<f64, ProceduralError> {
        let fit = Arc::clone(&self.fit);
        let bound = self.enclose(&fit, self.aim)?;
        if bound.is_finite() {
            Ok(bound)
        } else {
            Err(ProceduralError::NotFinite)
        }
    }

    /// The largest `|fit - M|` over the fit's domain, enclosed by cells within its knot
    /// spans and the source's, each halved while its remainder takes more than its share of
    /// `goal` or the section's tangent is not proved non-zero on it.
    fn enclose(&self, fit: &NurbsCurve<3>, goal: f64) -> Result<f64, ProceduralError> {
        let domain = fit.domain();
        let mut cuts: Vec<f64> = fit
            .knots()
            .iter()
            .chain(self.source.knots())
            .copied()
            .filter(|&u| u >= domain.min() && u <= domain.max())
            .collect();
        cuts.push(domain.min());
        cuts.push(domain.max());
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        let mut worst = 0.0_f64;
        let mut cells = 0_usize;
        for pair in cuts.windows(2) {
            let &[a, b] = pair else { continue };
            if b.is_nan() || b <= a {
                continue;
            }
            let mut stack: Vec<(f64, f64, u32)> = vec![(a, b, 0)];
            while let Some((lo, hi, depth)) = stack.pop() {
                cells += 1;
                let c = 0.5 * (lo + hi);
                let h = (Ivl::from(hi) - Ivl::from(c))
                    .hi
                    .max((Ivl::from(c) - Ivl::from(lo)).hi);
                let cell = Ivl::new(lo, hi);
                let (k_m, proved) = self.second_and_speed(cell);
                let (_, [_, fit2]) = fit.jet_centred_over::<Ivl, 2>(cell, Approach::Above);
                let k_b = norm_hi(Vec3::from_array(fit2));
                let hh = Ivl::from(h);
                let remainder = (Ivl::from(0.5) * (Ivl::from(k_b) + Ivl::from(k_m)) * hh * hh).hi;
                let can_split =
                    depth < MAX_DEPTH && cells + stack.len() < MAX_CELLS && lo < c && c < hi;
                if (remainder > goal / REMAINDER_SHARE || proved.is_err()) && can_split {
                    stack.push((c, hi, depth + 1));
                    stack.push((lo, c, depth + 1));
                    continue;
                }
                proved.map_err(fault)?;
                let at = Ivl::from(c);
                let (b0, [b1]) = fit.jet_over::<Ivl, 1>(at, Approach::Above);
                let [m0, m1] = self.section_over(at)?;
                let g0 = norm_hi(Vec3::from_array(b0) - m0);
                let g1 = norm_hi(Vec3::from_array(b1) - m1);
                let bound = (Ivl::from(g0) + Ivl::from(g1) * hh + Ivl::from(remainder)).hi;
                worst = worst.max(bound);
            }
        }
        Ok(worst)
    }

    /// `(x, y, zeta)` and their first `K` derivatives over `s`, enclosed from the source.
    fn coordinates_over<const K: usize>(&self, s: Ivl) -> ([Ivl; 3], [[Ivl; 3]; K]) {
        let (e, f, k) = self.frame();
        let (e, f, k) = (lift(e), lift(f), lift(k));
        let (p, d) = self.source.jet_centred_over::<Ivl, K>(s, Approach::Above);
        let p = Vec3::from_array(p) - lift(self.origin.to_vec());
        let along = |v: IVec| [v.dot(e), v.dot(f), v.dot(k)];
        (along(p), d.map(|v| along(Vec3::from_array(v))))
    }

    /// `M - o` and `M'` over `s`, enclosed: `M - o = r e + (zeta - lambda a) k`,
    /// `M' = r' e + (zeta' - lambda a') k`.
    fn section_over(&self, s: Ivl) -> Result<[IVec; 2], ProceduralError> {
        let ([x, y, z], [[x1, y1, z1]]) = self.coordinates_over::<1>(s);
        if !x.is_positive() {
            return Err(fault(SectionFault::HalfPlane));
        }
        let lambda = Ivl::from(self.lambda);
        let r2 = x * x + y * y;
        let r = r2.sqrt();
        let a = <Ivl as Trig>::atan2(y, x);
        let r1 = (x * x1 + y * y1) / r;
        let a1 = (x * y1 - y * x1) / r2;
        let (e, _, k) = self.frame();
        let (e, k) = (lift(e), lift(k));
        Ok([
            lift(self.origin.to_vec()) + e * r + k * (z - lambda * a),
            e * r1 + k * (z1 - lambda * a1),
        ])
    }

    /// An upper bound of `|M''|` over `s` (the quotient rule on `r` and `a`), and whether
    /// the cell is proved in the half-plane with `|M'|` positive: the fault where not.
    fn second_and_speed(&self, s: Ivl) -> (f64, Result<(), SectionFault>) {
        let ([x, y, _], [[x1, y1, z1], [x2, y2, z2]]) = self.coordinates_over::<2>(s);
        if !x.is_positive() {
            return (f64::INFINITY, Err(SectionFault::HalfPlane));
        }
        let lambda = Ivl::from(self.lambda);
        let two = Ivl::from(2.0);
        let r2 = x * x + y * y;
        let r = r2.sqrt();
        let r1 = (x * x1 + y * y1) / r;
        let a1 = (x * y1 - y * x1) / r2;
        let r_2 = (x1 * x1 + y1 * y1 + x * x2 + y * y2 - r1 * r1) / r;
        let a_2 = (x * y2 - y * x2) / r2 - two * r1 * a1 / r;
        let (e, _, k) = self.frame();
        let (e, k) = (lift(e), lift(k));
        let second = e * r_2 + k * (z2 - lambda * a_2);
        let tangent = e * r1 + k * (z1 - lambda * a1);
        let moving = if tangent.dot(tangent).is_positive() {
            Ok(())
        } else {
            Err(SectionFault::Cusp)
        };
        (norm_hi(second), moving)
    }

    /// The pcurve over `over` (a part of the fit's domain), in its sweep's chart (`u` the
    /// screw's net parameter, `v = w`), of the profile placed at the turn `phase`, and the
    /// certified distance of its image from that placed profile. The placed point `P(w)` turned by `phase` is the screw of `M(w)` at
    /// `theta = phase + a(w)`, so the pcurve is `(U(w), w)`, `U` the net's parameter at
    /// `theta` (on its span, `U = m + tan((theta - m) / 2) / s`). The curve is the C1 cubic
    /// Hermite fit of `(U, w)` at nodes halved until within `aim`; its distance
    /// `|S(U~, V~) - P|` is at most `|U~ - U| theta'_max |S_theta| + |V~ - w| |M'| +
    /// |lambda_S - lambda| |a|` (`S_theta` of length `hypot(lambda, r)`, `M'` over the
    /// stretch, the last the two lifts' rounding), each part enclosed on cells as
    /// [`Meridian::enclose`] does, first order with the derivative enclosed over the cell (`U`
    /// is only C0 where `theta` crosses a station).
    ///
    /// # Errors
    ///
    /// [`ProceduralError::Section`]: [`SectionFault::Stretch`] for `over` past the fit's
    /// domain, [`SectionFault::HalfPlane`], and
    /// [`SectionFault::NotWithin`] where the spans' budget ends first;
    /// [`ProceduralError::NotFinite`] for an aim or phase not finite, or a distance not
    /// certified finite.
    pub(crate) fn placed(
        &self,
        screw: &Screw,
        phase: f64,
        over: Extent1d,
        aim: f64,
    ) -> Result<(NurbsCurve<2>, f64), ProceduralError> {
        if !(aim.is_finite() && aim > 0.0 && phase.is_finite()) {
            return Err(ProceduralError::NotFinite);
        }
        let d = self.fit.domain();
        if !(d.min() <= over.min() && over.max() <= d.max()) {
            return Err(fault(SectionFault::Stretch));
        }
        let place = Placing::new(self, screw, phase);
        let nodes = Self::halved(over, &breaks(&self.source), aim, |piece| {
            let piece = hermite(piece, |w, side| place.at(w, side))?;
            place.enclose(&piece, aim, true)
        })?;
        let curve = hermite(&nodes, |w, side| place.at(w, side))?;
        let bound = place.enclose(&curve, aim, false)?;
        if !bound.is_finite() {
            return Err(ProceduralError::NotFinite);
        }
        if bound > aim {
            return Err(fault(SectionFault::NotWithin { bound, aim }));
        }
        Ok((curve, bound))
    }

    /// The same section run the other way (`M'(-w) = M(w)`): the source and the fit reversed
    /// exactly, the bound kept.
    pub(crate) fn reversed(&self) -> Self {
        Self {
            source: Arc::new(self.source.reversed()),
            fit: Arc::new(self.fit.reversed()),
            ..self.clone()
        }
    }

    /// The image under the similarity `map` of the section of `screw` (the image's screw):
    /// the source and the fit mapped, the radial direction the map's image of it, the
    /// distance certified again.
    ///
    /// # Errors
    ///
    /// As [`Meridian::restored`]; [`ProceduralError::NotFinite`] for a map that flattens the
    /// radial direction.
    pub(crate) fn transformed(
        &self,
        map: impl Fn(Point3) -> Point3,
        map_vec: impl Fn(Vec3) -> Vec3,
        scale: f64,
        screw: &Screw,
    ) -> Result<Self, ProceduralError> {
        let moved = |c: &NurbsCurve<3>| {
            let pts = c
                .points()
                .iter()
                .map(|&p| map(Point3::from_array(p)).to_array())
                .collect();
            NurbsCurve::new(
                c.knot_vector().clone(),
                pts,
                c.weights().map(<[f64]>::to_vec),
            )
            .map_err(|_| ProceduralError::NotFinite)
        };
        // the image made square to the image's axis again (the map's rounding moves it)
        let k = screw.axis().as_vec();
        let m = map_vec(self.radial.as_vec());
        let radial = (m - k * m.dot(k))
            .normalized()
            .ok_or(ProceduralError::NotFinite)?;
        let source = Arc::new(moved(&self.source)?);
        let fit = Arc::new(moved(&self.fit)?);
        Self::restored(
            source,
            self.fit.domain(),
            screw,
            radial,
            fit,
            self.aim * scale,
        )
    }
}

/// A section's profile placed at a turn, read in its sweep's chart ([`Meridian::placed`]).
struct Placing<'a> {
    m: &'a Meridian,
    screw: &'a Screw,
    phase: f64,
    /// The largest `theta'` of the net's parameter on any span (`2 s`, enclosed).
    rate: f64,
    /// The screw's rise per radian, enclosed.
    lambda: Ivl,
}

impl<'a> Placing<'a> {
    fn new(m: &'a Meridian, screw: &'a Screw, phase: f64) -> Self {
        let rate = (0..screw.spans())
            .map(|i| scale_over(screw.span(i)).hi * 2.0)
            .fold(0.0_f64, f64::max);
        Self {
            m,
            screw,
            phase,
            rate,
            lambda: Ivl::from(screw.pitch()) / Ivl::checked(TAU, TAU),
        }
    }

    /// `(U, w)` and its derivative `(U', 1)` at `w`, `side` the source's piece at a knot.
    fn at(&self, w: f64, side: Approach) -> Result<([f64; 2], [f64; 2]), ProceduralError> {
        let (p, [d1]) = self
            .m
            .source
            .jet::<1>(w, side)
            .map_err(|_| ProceduralError::NotFinite)?;
        let (e, f, _) = self.m.frame();
        let q = Point3::from_array(p) - self.m.origin;
        let d1 = Vec3::from_array(d1);
        let (x, y) = (q.dot(e), q.dot(f));
        if x.is_nan() || x <= 0.0 {
            return Err(fault(SectionFault::HalfPlane));
        }
        let a = fmath::atan2(y, x);
        let a1 = (x * d1.dot(f) - y * d1.dot(e)) / (x * x + y * y);
        let theta = self.phase + a;
        let (m, s) = self
            .screw
            .span(self.screw.span_of(theta, Approach::Above))
            .middle_scale();
        let t = fmath::tan(0.5 * (theta - m));
        Ok(([m + t / s, w], [a1 * (1.0 + t * t) / (2.0 * s), 1.0]))
    }

    /// `U` and `U'` over `w` (an interval of the stretch), each span of the screw `theta`
    /// meets joined, with `a` and `r` over it.
    fn over(&self, w: Ivl) -> Result<(Ivl, Ivl, Ivl, Ivl), ProceduralError> {
        let ([x, y, _], [[x1, y1, _]]) = self.m.coordinates_over::<1>(w);
        if !x.is_positive() {
            return Err(fault(SectionFault::HalfPlane));
        }
        let r2 = x * x + y * y;
        let a = <Ivl as Trig>::atan2(y, x);
        let a1 = (x * y1 - y * x1) / r2;
        let theta = Ivl::from(self.phase) + a;
        let i0 = self.screw.span_of(theta.lo, Approach::Above);
        let i1 = self.screw.span_of(theta.hi, Approach::Below).max(i0);
        let last = self.screw.spans().saturating_sub(1);
        let (mut u, mut u1): (Option<Ivl>, Option<Ivl>) = (None, None);
        for i in i0..=i1 {
            let sp = self.screw.span(i);
            let lo = if i == 0 { f64::NEG_INFINITY } else { sp.t0 };
            let hi = if i >= last { f64::INFINITY } else { sp.t1 };
            let th = if i0 == i1 { theta } else { theta.clip(lo, hi) };
            let m = (Ivl::from(sp.t0) + Ivl::from(sp.t1)) * Ivl::from(0.5);
            let s = scale_over(sp);
            let (sn, cs) = ((th - m) * Ivl::from(0.5)).sin_cos();
            let t = sn / cs;
            let ui = m + t / s;
            let ui1 = a1 * (Ivl::from(1.0) + t * t) / (Ivl::from(2.0) * s);
            u = Some(u.map_or(ui, |v| v.hull(ui)));
            u1 = Some(u1.map_or(ui1, |v| v.hull(ui1)));
        }
        match (u, u1) {
            (Some(u), Some(u1)) => Ok((u, u1, a, r2.sqrt())),
            _ => Err(ProceduralError::NotFinite),
        }
    }

    /// The certified distance of the image of `curve` (a pcurve over the stretch, or a
    /// part of it) from the placed profile ([`Meridian::placed`]): cells within its knot
    /// spans and the source's, each halved while its first-order term takes more than its
    /// share of `goal`. With `early`, once one cell's value is past `goal` that value is
    /// returned (not a bound: the curve is then only known to be past `goal`).
    fn enclose(
        &self,
        curve: &NurbsCurve<2>,
        goal: f64,
        early: bool,
    ) -> Result<f64, ProceduralError> {
        let domain = curve.domain();
        let mut cuts: Vec<f64> = curve
            .knots()
            .iter()
            .chain(self.m.source.knots())
            .copied()
            .filter(|&u| u >= domain.min() && u <= domain.max())
            .collect();
        cuts.push(domain.min());
        cuts.push(domain.max());
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        let lambda_gap = (self.lambda - Ivl::from(self.m.lambda)).mag();
        // `v` reproduces `w` where its control values are the knots' Greville abscissae (a
        // spline's linear precision), so it is off `w` by at most their largest rounding
        let off_v = curve
            .points()
            .iter()
            .zip(curve.knots().windows(3).skip(1))
            .map(|(q, k)| match (q, k) {
                ([_, v], [a, b, c]) => {
                    let g = (Ivl::from(*a) + Ivl::from(*b) + Ivl::from(*c)) / Ivl::from(3.0);
                    (Ivl::from(*v) - g).mag()
                }
                _ => f64::INFINITY,
            })
            .fold(0.0_f64, f64::max);
        let (mut worst, mut speed) = (0.0_f64, 0.0_f64);
        let mut cells = 0_usize;
        for pair in cuts.windows(2) {
            let &[a, b] = pair else { continue };
            if b.is_nan() || b <= a {
                continue;
            }
            let mut stack: Vec<(f64, f64, u32)> = vec![(a, b, 0)];
            while let Some((lo, hi, depth)) = stack.pop() {
                cells += 1;
                let c = 0.5 * (lo + hi);
                let h = Ivl::from(
                    (Ivl::from(hi) - Ivl::from(c))
                        .hi
                        .max((Ivl::from(c) - Ivl::from(lo)).hi),
                );
                let cell = Ivl::new(lo, hi);
                let can_split =
                    depth < MAX_DEPTH && cells + stack.len() < MAX_CELLS && lo < c && c < hi;
                let (_, u1, turn, r) = match self.over(cell) {
                    Ok(got) => got,
                    // a cell too wide to prove in the half-plane
                    Err(_) if can_split => {
                        stack.push((c, hi, depth + 1));
                        stack.push((lo, c, depth + 1));
                        continue;
                    }
                    Err(e) => return Err(e),
                };
                let (uc, _, _, _) = self.over(Ivl::from(c))?;
                let (p, _) = curve.jet_over::<Ivl, 0>(Ivl::from(c), Approach::Above);
                // to the third order, which is constant on a cubic's span: the first is then
                // centred on the exact second, not widened by the knots' blends
                let (_, [d, _, _]) = curve.jet_centred_over::<Ivl, 3>(cell, Approach::Above);
                let [pu, _] = p;
                let [du, _] = d;
                let su = Ivl::from(self.rate) * (self.lambda * self.lambda + r * r).sqrt();
                let value = (Ivl::from((pu - uc).mag()) * su
                    + Ivl::from(lambda_gap) * Ivl::from(turn.mag()))
                .hi;
                let first = (Ivl::from((du - u1).mag()) * h * su).hi;
                if early && value > goal {
                    return Ok(value);
                }
                if first > goal / REMAINDER_SHARE && can_split {
                    stack.push((c, hi, depth + 1));
                    stack.push((lo, c, depth + 1));
                    continue;
                }
                worst = worst.max((Ivl::from(value) + Ivl::from(first)).hi);
                let [_, m1] = self.m.section_over(cell)?;
                speed = speed.max(norm_hi(m1));
            }
        }
        Ok((Ivl::from(worst) + Ivl::from(off_v) * Ivl::from(speed)).hi)
    }
}

/// The breakpoints of `c` inside its domain, flagged where it is only C0 there.
fn breaks(c: &NurbsCurve<3>) -> Vec<(f64, bool)> {
    let (d, degree) = (c.domain(), c.degree());
    c.knot_vector()
        .breakpoints()
        .filter(|&(u, _)| u > d.min() && u < d.max())
        .map(|(u, mult)| (u, mult >= degree))
        .collect()
}

/// A span's `x` scale `2 tan(w / 4) / w`, enclosed.
fn scale_over(sp: super::screw::Span) -> Ivl {
    let (t0, t1) = (Ivl::from(sp.t0), Ivl::from(sp.t1));
    let (s, c) = ((t1 - t0) * Ivl::from(0.25)).sin_cos();
    s / c * Ivl::from(2.0) / (t1 - t0)
}

/// The C1 cubic Hermite interpolant of the curve whose value and derivative at `w` are
/// `at(w, side)` (`side` the piece read at a knot), at `nodes` (ascending): a node flagged
/// takes a triple knot (its derivative read from each side), any other a double one.
fn hermite<const D: usize>(
    nodes: &[(f64, bool)],
    at: impl Fn(f64, Approach) -> Result<([f64; D], [f64; D]), ProceduralError>,
) -> Result<NurbsCurve<D>, ProceduralError> {
    let last = nodes.len().saturating_sub(1);
    if last == 0 {
        return Err(fault(SectionFault::Stretch));
    }
    let mut points: Vec<[f64; D]> = Vec::new();
    let mut knots: Vec<f64> = Vec::new();
    for (i, pair) in nodes.windows(2).enumerate() {
        let &[(a, _), (b, b_triple)] = pair else {
            continue;
        };
        let third = (b - a) / 3.0;
        let (pa, da) = at(a, Approach::Above)?;
        let (pb, db) = at(b, Approach::Below)?;
        if i == 0 {
            points.push(pa);
            knots.extend([a; 4]);
        }
        let step = |p: [f64; D], d: [f64; D], by: f64| {
            let mut q = p;
            for (q, d) in q.iter_mut().zip(d) {
                *q += d * by;
            }
            q
        };
        points.push(step(pa, da, third));
        points.push(step(pb, db, -third));
        let end = i + 1 == last;
        if b_triple || end {
            points.push(pb);
        }
        let mult = if end {
            4
        } else if b_triple {
            3
        } else {
            2
        };
        knots.extend(core::iter::repeat_n(b, mult));
    }
    let kv = KnotVector::new(3, knots).map_err(|_| ProceduralError::NotFinite)?;
    NurbsCurve::new(kv, points, None).map_err(|_| ProceduralError::NotFinite)
}

#[cfg(test)]
mod tests;
